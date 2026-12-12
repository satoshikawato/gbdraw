// @ts-check
/** @import { InputFileRef, InputFileStore } from './history-files.js' */
/** @import { ArtifactSlot, FeatureEditorStatus, ShownSetLegend } from './artifact-slot.js' */
/** @import { FeatureCatalog } from './feature-catalog.js' */
/** @import { DrawnInputSummary } from './input-summary.js' */
/** @import { ExtractedFeature } from './feature-metadata-extraction.js' */
/** @import { AlignmentResetCanonical, AlignmentResetReceipt } from './session-active-config-contract.js' */
/** @import { DrawingId, DrawingIdentity, DrawingView } from './drawing-view.js' */
/** @import { LoadedSourceName } from './linear-comparisons.js' */
import { INPUTS_SLICE, bindDrawingCanonicalComparisons, boundInputFileIds, installBoundInputs } from './drawing/inputs.js';
import { isInputFileRef } from './history-files.js';
import { loadedSourceNameField, restoreComparisonEdgeFile } from './linear-comparisons.js';
import { captureLinearCardOrientation } from './record-display-model.js';
import { restoreLinearCardOrientation } from './linear-card-windows.js';
/** @import { BoundFileValue, DrawingInputFiles, InputBindings, InputsData, InputType } from './drawing/inputs.js' */
import { validateSimilarityAlignmentResetReceipt } from './session-active-config-contract.js';
import { DEFAULT_PNG_DPI } from '../contracts/schema.generated.js';
import { normalizeFeatureVisibilityRule } from './feature-visibility.js';
import { featureStateFromCatalog } from './feature-catalog.js';
/** @import { FeatureCatalogFeatureState } from './feature-catalog.js' */
import { logicalResultsOf } from './result-normalization.js';
import { cloneJsonData } from './json-clone.js';
import { diagnosticError } from '../utils/error-normalization.js';
import { normalizeLayoutPreferences } from './layout-preferences.js';
import { recordStructuralMetric } from './runtime-test-hooks.js';
import {
  ARTIFACT_SLOT_ALIGNMENT_KEYS, ARTIFACT_SLOT_EMPTY, ARTIFACT_SLOT_KEYS, ARTIFACT_SLOT_PALETTE_KEYS, FEATURE_EDITOR_STATUS_IDLE,
  createArtifactSlot, createArtifactSlotStore, installShownSetLegend
} from './artifact-slot.js';
import { toRaw } from '../utils/vue-raw.js';
import { LOSAT_EVIDENCE_EMPTY, LOSAT_EVIDENCE_KEYS, emptyLosatEvidence } from './losat-cache.js';
/** @import { LosatEvidence, LosatCacheInfoEntry } from './losat-cache.js' */
import { CANVAS_SLICE } from './drawing/canvas.js';
/** @import { CanvasPadding, CanvasSlice } from './drawing/canvas.js' */
import { GROUP_NAMES_SLICE } from './drawing/group-names.js';
import { VISIBILITY_RULES_SLICE } from './drawing/visibility-rules.js';
import { COLOR_RULES_SLICE } from './drawing/color-rules.js';
import { PALETTE_SLICE, queuedPaletteData, restoreArtifactQueuedPalette } from './drawing/palette.js';
import { LABEL_TABLES_SLICE, labelTextEditsData } from './drawing/label-tables.js';
import { FEATURE_EDITS_SLICE } from './drawing/feature-edits.js';
import { PAINT_SLICE, captureFeatureFills, captureLegendPaint } from './drawing/paint.js';
import { SETTINGS_SLICE } from './drawing/settings.js';
/** @import { FeatureFill, KeptLegendEntry, LegendEntry } from './drawing/paint.js' */
/** @import { StrokeOverride } from './style-overrides.js' */
/** @import { StoredLabelOverrideRow } from './label-override-table.js' */
/** @import { FeatureOverrideDraft } from './feature-placement.js' */
/** @import { PaletteColors, PaletteSlice } from './drawing/palette.js' */
/** @import { GroupNamesData } from './drawing/group-names.js' */
/** @import { HeldFigure, HeldFigurePort, HistoryArtifactHandle } from './history.js' */
/** @import { WebState } from '../state.js' */

export { cloneJsonData };

// Where an intent holds the composition offsets, keyed by Result identity (B17).
const COMPOSITION_INTENT_PATH = Object.freeze(['ui', 'compositionUserDeltas']);
// Where an intent lists the Legend rows (`editorIntentOf`). A row's `xPos`
// and `yPos` are where the drawn figure lays it out; a redraw moves them,
// which is no edit of the list (OV-1655).
const LEGEND_ROWS_INTENT_PATH = Object.freeze(['editorState', 'legend', 'entries']);
/**
 * The part of an intent value that an edit changes (History's `editedPartOf`):
 * a Legend row list without its rows' layout; any other value whole.
 * @param {readonly string[]} path
 * @param {unknown} value
 * @returns {unknown}
 */
const editedIntentPartOf = (path, value) => (
  Array.isArray(value) && path.length === LEGEND_ROWS_INTENT_PATH.length
    && path.every((key, index) => key === LEGEND_ROWS_INTENT_PATH[index])
    ? value.map((row) => {
        if (!row || typeof row !== 'object') return row;
        const { xPos: _x, yPos: _y, ...edited } = /** @type {Record<string, unknown>} */ (row);
        return edited;
      })
    : value
);

/**
 * The per-feature edits a History intent, checkpoint, or generated artifact holds.
 * @typedef {{
 *   selectedFeatureRecordIdx?: unknown,
 *   featureColorOverrides?: unknown,
 *   featureVisibilityManualRules?: unknown,
 *   featureOverrides?: unknown,
 *   labelOverrideRows?: unknown,
 *   labelTextBulkOverrides?: unknown
 * }} FeatureEditsData
 */
/**
 * The Legend entries and stroke overrides the editor intent holds.
 * @typedef {{
 *   legend?: {
 *     entries?: unknown,
 *     orderEdited?: unknown,
 *     deletedEntries?: unknown,
 *     dormantEntries?: unknown,
 *     colorOverrides?: unknown,
 *     strokeOverrides?: unknown,
 *     addedCaptions?: unknown
 *   } | null,
 *   featureStrokes?: { overrides?: unknown } | null
 * }} EditorIntentData
 */
/**
 * The Legend of an editor state: the drawing's Legend paint (its rows and
 * their edits) and the shown set's generated Legend (`ShownSetLegend`).
 * @typedef {ShownSetLegend & {
 *   entries: LegendEntry[],
 *   orderEdited: boolean,
 *   deletedEntries: KeptLegendEntry[],
 *   dormantEntries: KeptLegendEntry[],
 *   colorOverrides: Record<string, string>,
 *   strokeOverrides: Record<string, StrokeOverride>,
 *   addedCaptions: string[]
 * }} EditorStateLegend
 */
/**
 * The editor state that a capture writes (`buildEditorStateData` in config.js,
 * a generated artifact handle here) and a restore installs as it is
 * (`applyEditorStateData`): the drawing's Legend and stroke edits, and the
 * shown set's generated Legend, stroke defaults, alignment Reset receipt and
 * feature catalog.
 * @typedef {object} EditorStateData
 * @property {EditorStateLegend} legend
 * @property {{ overrides: Record<string, StrokeOverride> }} featureStrokes
 * @property {{ color: string | null, width: number | null }} originalSvgStroke
 * @property {AlignmentResetReceipt | null} alignmentResetReceipt
 * @property {FeatureCatalog | null} featureCatalog
 */
/**
 * A checkpoint's editor state: the checkpoint keeps the catalog beside it (`checkpointFeatureCatalogs`).
 * @typedef {Omit<EditorStateData, 'featureCatalog'>} CheckpointEditorState
 */
/**
 * A generated artifact handle's editor state: its owner set holds the receipt and the catalog.
 * @typedef {Omit<EditorStateData, 'alignmentResetReceipt' | 'featureCatalog'>} HandleEditorState
 */
/** @typedef {{ selectedOrthogroupId?: unknown, selectedOrthogroupAlignmentFeature?: unknown }} OrthogroupIntentData */
/** @typedef {{ orthogroupNameOverrides?: unknown, orthogroupDescriptionOverrides?: unknown, orthogroupDormantOverrides?: unknown }} GroupNameIntentData */
/** @typedef {{ mode?: unknown, defaultSource?: unknown, edges?: unknown }} LinearComparisonPlanData */
/** @typedef {{ x?: unknown, y?: unknown }} OffsetData */
/**
 * The app state members the snapshot service reads and writes (state.js `WebState`): the artifact slot values
 * (`ARTIFACT_SLOT_KEYS`) and the members below.
 * @typedef {(typeof ARTIFACT_SLOT_KEYS)[number] | 'activeDrawingId' | 'autoLabelReflowEnabled' | 'clickedFeature'
 *   | 'clickedPairwiseMatch' | 'diagramOffset' | 'downloadDpi' | 'errorLog' | 'failedGeneratePreservedResult'
 *   | 'featureExtractionPending' | 'featurePopupDrag' | 'featurePopupResize' | 'featureStyleScopeDialog'
 *   | 'featureVisibilityScopeDialog' | 'generatedDrawingId' | 'hiddenLabelTextDialog' | 'labelTextScopeDialog'
 *   | 'legendCurrentOffset' | 'legendRenameDialog' | 'lengthBarUserOffset' | 'mode' | 'newColorFeat' | 'newColorVal'
 *   | 'newFeatureToAdd' | 'newPriorityRule' | 'newSpecRule' | 'originalLegendColors' | 'originalLegendOrder'
 *   | 'pairwiseMatchPopupDrag' | 'pairwiseMatchPopupResize' | 'paletteInstantPreviewEnabled' | 'plotTitleUserOffset'
 *   | 'resetColorDialog' | 'resultGenerationKey' | 'resultPanelTab' | 'selectedAnnotation' | 'selectedFeatureRecordIdx'
 *   | 'selectedOrthogroupAlignmentFeature' | 'selectedOrthogroupId' | 'selectedSpecificPreset'
 *   | 'semanticFileWatchersSuppressed' | 'sessionTitle' | 'skipCaptureBaseConfig' | 'skipExtractOnSvgChange'
 *   | 'trustedArtifactRestoreInProgress'} HistorySnapshotStateKey
 */
/**
 * The app state the snapshot service is given: the members it reads and writes, and the drawing lookups, which
 * return the composition root's drawing type `D` (state.js `DrawingState`).
 * @template {DrawingView} [D=DrawingView]
 * @typedef {Pick<WebState, HistorySnapshotStateKey> & { drawingOf: (id: DrawingId) => D, drawingList: () => readonly D[] }} HistorySnapshotState
 */
/** @import { CurrentResultsPort, SvgResultEntry } from './svg-result-ingestion.js' */
/** @typedef {{ receipt?: AlignmentResetReceipt | null, plan?: unknown, recordTranslations?: unknown }} AlignmentStateData */
/** @import { LinearCardOrientation } from './record-display-model.js' */
/** @import { LinearSeqWindow } from './drawing/inputs.js' */
/**
 * A Linear File card's orientation fields as a Result keeps them, named by the card's uid.
 * @typedef {{ recordKey: string, card: LinearCardOrientation<LinearSeqWindow> }} LinearRecordOrientation
 */
/**
 * The `ui` values of an intent, checkpoint, or generated artifact: the fallback fields, the shown
 * mode (a checkpoint's and a handle's only), and the keys the owners of `ui` add.
 * @typedef {FallbackUiData & Record<string, unknown> & { mode?: string, selectedFeatureRecordIdx?: unknown }} IntentUiData
 */
/**
 * A History intent: one drawing's settings and edits, the file bindings of its
 * slots, and the shared selections its steps record (PD-OI-090); no
 * Session-level value (R15-23).
 * @typedef {object} HistoryIntentData
 * @property {HistorySnapshotData} [config] The Settings capture.
 * @property {IntentUiData} [ui]
 * @property {FeatureEditsData} [features]
 * @property {EditorIntentData} [editorState]
 * @property {GroupNameIntentData} [groupNames]
 * @property {FilesData} [files]
 * @property {AlignmentStateData} [alignmentState] A Linear drawing's.
 * @property {OrthogroupIntentData} [orthogroupState]
 */
/**
 * The steps of an intent that `applyHistoryIntent` is told changed.
 * @typedef {{ changes?: { path?: unknown }[], [key: string]: unknown }} HistoryIntentContext
 */
/**
 * An artifact checkpoint: the shown drawing's intent and the generated Result domains.
 * @typedef {object} ArtifactCheckpointData
 * @property {HistorySnapshotData} [config]
 * @property {FilesData} [files]
 * @property {AlignmentStateData} [alignmentState]
 * @property {IntentUiData} [ui]
 * @property {HistorySnapshotData[]} [results]
 * @property {FeatureEditsData & { extractedFeatures?: unknown, featureRecordIds?: unknown }} [features]
 * @property {CheckpointEditorState} [editorState] Absent without the editor capture port.
 * @property {OrthogroupIntentData & GroupNameIntentData & { groups?: unknown }} [orthogroupState]
 * @property {{ lastRunInfo?: unknown, pairwiseMatchFactors?: unknown }} [runState]
 */
/**
 * The presentation values a generated artifact handle keeps with its intent.
 * @typedef {{
 *   resultGenerationKey?: unknown, resultPanelTab?: unknown, errorLog?: unknown, labelTextScopeDialog?: unknown,
 *   featureEditorStatus?: FeatureEditorStatus, featureExtractionPending?: unknown
 * }} PresentationData
 */
/**
 * The mutable intent of a generated artifact handle.
 * @typedef {object} GeneratedArtifactIntent
 * @property {IntentUiData} ui
 * @property {FeatureEditsData} features
 * @property {HandleEditorState} editorState
 * @property {OrthogroupIntentData & GroupNameIntentData} orthogroupState
 * @property {unknown} alignmentState
 * @property {PresentationData} presentation
 * @property {InputType} [inputType] The drawing's input type (its inputs slice).
 */
/**
 * The file of one comparison-plan edge in an intent or checkpoint, and the name its loaded request stored for it
 * while the edge holds that file (`LoadedSourceName`, OV-3592).
 * @typedef {{ id: string, file: BoundFileValue, loadedSourceName?: LoadedSourceName }} ComparisonFileData
 */
/**
 * The files of an intent or checkpoint: the drawing's inputs slice capture
 * (`INPUTS_SLICE.capture`), its `files` flattened beside its rows and input
 * type, without the comparisons a Generate wrote (a Linear checkpoint adds
 * them), and the comparison plan's files by edge ID.
 * @typedef {Omit<DrawingInputFiles, 'linearCanonicalComparisons'> & Partial<Pick<DrawingInputFiles, 'linearCanonicalComparisons'>>
 *   & Pick<InputsData, 'linearSeqs' | 'circularSources' | 'inputType'> & { linearComparisons: ComparisonFileData[] }} FilesData
 */
/**
 * The `ui` values that belong to a drawing (Session 46 `modes.<m>.ui`, and its LOSAT program).
 * @typedef {{
 *   canvasPadding?: Record<string, unknown> | null,
 *   layoutPreferences?: unknown,
 *   linearTypographyLinked?: unknown,
 *   pendingPaletteName?: unknown,
 *   pendingPaletteColors?: unknown,
 *   losatProgram?: unknown
 * }} DrawingUiData
 */
/**
 * The UI state the fallback restore reads when the service has no UI owner.
 * @typedef {DrawingUiData & {
 *   title?: unknown,
 *   cInputType?: unknown,
 *   lInputType?: unknown,
 *   downloadDpi?: unknown,
 *   generatedLegendPosition?: unknown,
 *   generatedMultiRecordCanvas?: unknown,
 *   generatedCircularPlotTitlePosition?: unknown,
 *   autoLabelReflow?: unknown,
 *   paletteInstantPreviewEnabled?: unknown,
 *   appliedPaletteName?: unknown,
 *   appliedPaletteColors?: unknown,
 *   legendCurrentOffset?: OffsetData | null,
 *   diagramOffset?: OffsetData | null,
 *   lengthBarUserOffset?: OffsetData | null,
 *   plotTitleUserOffset?: OffsetData | null,
 *   selectedResultIndex?: number
 * }} FallbackUiData
 * @typedef {{
 *   title?: unknown, downloadDpi?: unknown, autoLabelReflow?: unknown, paletteInstantPreviewEnabled?: unknown,
 *   losatExecution?: unknown, featurePanelTab?: unknown
 * }} SessionUiData
 *   The Session-level `ui` values (`SESSION_UI_KEYS`), which the History router's project stream records.
 */
/**
 * The draft inputs (annotation, preset, and rule forms) a History intent holds.
 * @typedef {{
 *   selectedAnnotation?: unknown,
 *   selectedSpecificPreset?: unknown,
 *   newSpecRule?: unknown,
 *   newPriorityRule?: unknown,
 *   newColorFeat?: unknown,
 *   newColorVal?: unknown,
 *   newFeatureToAdd?: unknown
 * }} DraftIntentData
 */

/**
 * @param {unknown} value
 * @returns {Record<string, unknown>}
 */
const clonePlainObject = (value) => {
  if (!value || typeof value !== 'object' || Array.isArray(value)) return {};
  // A non-null, non-array object that survives the JSON clone is a plain JSON object.
  return /** @type {Record<string, unknown>} */ (cloneJsonData(value));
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

// A checkpoint keeps the catalog of its captured editor state beside it.
/** @param {EditorStateData} editorState @returns {CheckpointEditorState} */
const withoutCatalog = ({ featureCatalog: _catalog, ...editorState }) => editorState;

/** @param {FeatureEditsData} [features] */
const buildFeatureIntentData = (features = {}) => ({
  featureColorOverrides: clonePlainObject(features.featureColorOverrides),
  featureVisibilityManualRules: cloneFeatureVisibilityRules(features.featureVisibilityManualRules),
  featureOverrides: clonePlainObject(features.featureOverrides),
  labelOverrideRows: cloneLabelOverrideRows(features.labelOverrideRows),
  labelTextBulkOverrides: clonePlainObject(features.labelTextBulkOverrides)
});

// A drawing's Legend paint as a History step holds it (`editorState`).
/** @param {ReturnType<typeof captureLegendPaint>} paint A capture (a copy). */
const editorIntentOf = (paint) => ({
  legend: {
    entries: paint.legendEntries,
    orderEdited: paint.legendOrderEdited,
    deletedEntries: paint.deletedLegendEntries,
    dormantEntries: paint.dormantLegendEntries,
    colorOverrides: paint.legendColorOverrides,
    strokeOverrides: paint.legendStrokeOverrides,
    addedCaptions: paint.addedLegendCaptions
  },
  featureStrokes: {
    overrides: paint.featureStrokeOverrides
  }
});

/** @param {OrthogroupIntentData} [orthogroupState] */
const buildOrthogroupIntentData = (orthogroupState = {}) => ({
  selectedOrthogroupId: String(orthogroupState.selectedOrthogroupId || ''),
  selectedOrthogroupAlignmentFeature: String(orthogroupState.selectedOrthogroupAlignmentFeature || '')
});

// A drawing's group names (its Session 46 `config.webEdits`).
/** @param {DrawingView} drawing */
const buildGroupNameIntentData = (drawing) => GROUP_NAMES_SLICE.capture(drawing.slices.groupNames);

// The `ui` values of the Session and the app, which no drawing owns
// (tests/web/helpers/drawing-state.mjs PROJECT_KEYS, UI_KEYS, TRANSIENT_KEYS):
// the router's project stream records them with the drafts (R15-23), and a
// drawing's intent and checkpoint hold none of them.
const SESSION_UI_KEYS = Object.freeze([
  'title', 'downloadDpi', 'autoLabelReflow', 'paletteInstantPreviewEnabled', 'losatExecution', 'featurePanelTab'
]);
/** @param {Record<string, unknown>} ui */
const withoutSessionUi = (ui) => {
  const drawingUi = { ...ui };
  SESSION_UI_KEYS.forEach((key) => { delete drawingUi[key]; });
  return drawingUi;
};

// Neither the selected Result nor the offsets read from its mounted root is
// an edit, so neither is intent; composition offsets are recorded per Result
// in `compositionUserDeltas` (B17).
// A drawing switch is no step (PD-OI-090), so the intent holds no `mode`; a
// drawing's input type is in its `files` (its inputs slice), not in `ui`.
/**
 * @param {Record<string, unknown>} ui
 */
const buildUiIntentData = (ui) => {
  const intent = withoutSessionUi(clonePlainObject(ui));
  delete intent.mode;
  delete intent.generatedLegendPosition;
  delete intent.generatedDrawingId;
  delete intent.generatedMultiRecordCanvas;
  delete intent.generatedCircularPlotTitlePosition;
  delete intent.selectedResultIndex;
  delete intent.legendCurrentOffset;
  delete intent.diagramOffset;
  delete intent.plotTitleUserOffset;
  return intent;
};

/**
 * The Features-list record index a step holds: an integer, else the first record.
 * @param {unknown} value
 * @returns {number}
 */
const recordIndexOf = (value) => (typeof value === 'number' && Number.isInteger(value) ? value : 0);

// A generated artifact's features hold the Features-list record it showed;
// an intent's per-mode features do not (the intent's `ui` holds it).
/**
 * @param {Pick<WebState, 'selectedFeatureRecordIdx'>} state
 * @param {DrawingView} drawing
 * @param {FeatureEditsData} [features]
 */
const applyFeatureIntentData = (state, drawing, features = {}) => {
  if (Object.hasOwn(features, 'selectedFeatureRecordIdx')) {
    state.selectedFeatureRecordIdx.value = recordIndexOf(features.selectedFeatureRecordIdx);
  }
  PAINT_SLICE.install(drawing.slices.paint, { featureColorOverrides: capturedFills(features) });
  replaceFeatureEditState(drawing, features);
};

// A captured step's feature color edits (History installs its copy as is, R11;
// the cast: a captured copy of the drawing's fills is fills).
/** @param {FeatureEditsData} features */
const capturedFills = (features) => /** @type {Record<string, FeatureFill>} */ (clonePlainObject(features.featureColorOverrides));

/** @param {unknown} rows @returns {KeptLegendEntry[]} A captured list of Legend rows (the cast), else none. */
const capturedRows = (rows) => (Array.isArray(rows) ? /** @type {KeptLegendEntry[]} */ (rows) : []);

/**
 * @param {DrawingView} drawing
 * @param {EditorIntentData} [editorState]
 */
const applyEditorIntentData = (drawing, editorState = {}) => {
  const legend = editorState.legend || {};
  // A captured copy of the drawing's paint is its paint (the casts).
  PAINT_SLICE.install(drawing.slices.paint, {
    legendEntries: /** @type {LegendEntry[]} */ (capturedRows(legend.entries)),
    legendOrderEdited: legend.orderEdited === true,
    deletedLegendEntries: capturedRows(legend.deletedEntries),
    dormantLegendEntries: capturedRows(legend.dormantEntries),
    legendColorOverrides: /** @type {Record<string, string>} */ (clonePlainObject(legend.colorOverrides)),
    legendStrokeOverrides: /** @type {Record<string, StrokeOverride>} */ (clonePlainObject(legend.strokeOverrides)),
    addedLegendCaptions: Array.isArray(legend.addedCaptions) ? legend.addedCaptions.map((entry) => String(entry || '')) : [],
    featureStrokeOverrides: /** @type {Record<string, StrokeOverride>} */ (clonePlainObject(editorState?.featureStrokes?.overrides))
  });
};

/**
 * A generated artifact handle's editor state as captured, with its owner
 * set's receipt and catalog, installed as it is.
 * @template {DrawingView} D
 * @param {D} drawing
 * @param {HandleEditorState | undefined} editorState
 * @param {{ readonly similarityAlignmentResetReceipt?: AlignmentResetReceipt | null,
 *   readonly featureCatalog?: FeatureCatalog | null } | null | undefined} ownerSet
 * @param {{ state: Pick<WebState, 'featureCatalog'>, applyEditorStateData: ((drawing: D, editorState: EditorStateData) => unknown) | null }} restore
 */
const restoreHandleEditorState = (drawing, editorState, ownerSet, { state, applyEditorStateData }) => {
  if (!editorState) return;
  /** @type {EditorStateData} */
  const trusted = {
    ...cloneJsonData(editorState),
    alignmentResetReceipt: ownerSet?.similarityAlignmentResetReceipt ?? null,
    featureCatalog: ownerSet?.featureCatalog || null
  };
  if (typeof applyEditorStateData === 'function') {
    applyEditorStateData(drawing, trusted);
    return;
  }
  applyEditorIntentData(drawing, trusted);
  state.featureCatalog.value = trusted.featureCatalog;
};

/**
 * @param {Pick<WebState, 'selectedOrthogroupId' | 'selectedOrthogroupAlignmentFeature'>} state
 * @param {OrthogroupIntentData} [orthogroupState]
 */
const applyOrthogroupIntentData = (state, orthogroupState = {}) => {
  state.selectedOrthogroupId.value = String(orthogroupState.selectedOrthogroupId || '');
  state.selectedOrthogroupAlignmentFeature.value = String(orthogroupState.selectedOrthogroupAlignmentFeature || '');
};

/**
 * @param {DrawingView} drawing
 * @param {GroupNameIntentData} [names]
 */
const applyGroupNameIntentData = (drawing, names = {}) => {
  // An intent, checkpoint, or generated artifact holds what the slice captured; a missing map is empty.
  GROUP_NAMES_SLICE.install(drawing.slices.groupNames, /** @type {GroupNamesData} */ ({
    orthogroupNameOverrides: clonePlainObject(names?.orthogroupNameOverrides),
    orthogroupDescriptionOverrides: clonePlainObject(names?.orthogroupDescriptionOverrides),
    orthogroupDormantOverrides: clonePlainObject(names?.orthogroupDormantOverrides)
  }));
};

/** @param {LinearComparisonPlanData | null} [plan] */
const cloneLinearComparisonPlanMetadata = (plan = {}) => ({
  mode: String(plan?.mode || 'none'),
  defaultSource: String(plan?.defaultSource || 'losat'),
  edges: (Array.isArray(plan?.edges) ? plan.edges : []).map((edge) => ({
    id: String(edge?.id || ''),
    queryUid: String(edge?.queryUid || ''),
    subjectUid: String(edge?.subjectUid || ''),
    included: edge?.included === true,
    fileActive: edge?.fileActive === true,
    losatFilenameActive: edge?.losatFilenameActive === true,
    source: String(edge?.source || 'upload'),
    losatFilename: String(edge?.losatFilename || ''),
    // Only an edge with window-pair names holds the field (`WindowLosatFilenames`).
    ...(edge?.windowLosatFilenames ? { windowLosatFilenames: { ...edge.windowLosatFilenames } } : {})
  }))
});

// A History step restores a comparison plan without its files (a later
// files restore or the retained files give them back).
/**
 * @param {DrawingView} drawing
 * @param {LinearComparisonPlanData} [plan]
 */
const installComparisonPlan = (drawing, plan = {}) => {
  const cloned = cloneLinearComparisonPlanMetadata(plan);
  SETTINGS_SLICE.install(drawing.slices.settings, {
    linearComparisonPlan: { ...cloned, edges: cloned.edges.map((edge) => ({ ...edge, file: null })) }
  });
};

/** @param {unknown} rows The saved label table (`canonicalLabelOverrideRows`). */
const cloneLabelOverrideRows = (rows) => (Array.isArray(rows) ? cloneJsonData(rows) : []);

/** @param {unknown} rules */
const cloneFeatureVisibilityRules = (rules) => (
  Array.isArray(rules) ? rules.map((rule) => normalizeFeatureVisibilityRule(rule)) : []
);

// Manual visibility rules, identity-keyed per-feature edits, and bulk label
// edits with the saved label table they replace (OV-1102): the feature edit
// intent History restores as captured (R11).
/**
 * @param {DrawingView} drawing
 * @param {FeatureEditsData} [features]
 */
const replaceFeatureEditState = (drawing, features = {}) => {
  VISIBILITY_RULES_SLICE.install(drawing.slices.visibilityRules, {
    featureVisibilityManualRules: cloneFeatureVisibilityRules(features.featureVisibilityManualRules)
  });
  // A History step holds the draft the slice captured (the cast).
  FEATURE_EDITS_SLICE.install(drawing.slices.featureEdits, {
    featureOverrides: /** @type {FeatureOverrideDraft} */ (clonePlainObject(features.featureOverrides))
  });
  LABEL_TABLES_SLICE.install(drawing.slices.labelTables, {
    // A History step holds the rows the slice captured (the cast).
    canonicalLabelOverrideRows: /** @type {StoredLabelOverrideRow[]} */ (cloneLabelOverrideRows(features.labelOverrideRows)),
    labelTextBulkOverrides: /** @type {Record<string, string>} */ (clonePlainObject(features.labelTextBulkOverrides))
  });
};

/**
 * @param {unknown} target A Vue ref, or any other value (a non-ref is left as it is).
 * @param {unknown} value
 */
const setRef = (target, value) => {
  if (target && typeof target === 'object' && 'value' in target) {
    target.value = value;
  }
};

/**
 * @template T, F
 * @param {{ value: T } | null | undefined} target A Vue ref (the fallback is returned for a non-ref).
 * @param {F} fallback The value for a target that is not a ref.
 * @returns {T | F}
 */
const getRef = (target, fallback) => (
  target && typeof target === 'object' && 'value' in target
    ? target.value
    : fallback
);

/**
 * The shown drawing's LOSAT evidence for an artifact owner set, by reference, key by key: the keys of
 * `LOSAT_EVIDENCE_KEYS`, which the owner set's install, the artifact slot and Clear read too.
 * @param {(key: (typeof LOSAT_EVIDENCE_KEYS)[number]) => unknown} valueOf The app state's value of a key.
 * @returns {{ [K in keyof LosatEvidence]: LosatEvidence[K] | null }}
 */
const capturedLosatEvidence = (valueOf) => /** @type {{ [K in keyof LosatEvidence]: LosatEvidence[K] | null }} */ (
  Object.fromEntries(LOSAT_EVIDENCE_KEYS.map((key) => [key, toRaw(valueOf(key))]))
);

/**
 * The draft members of the app state (`DraftIntentData`).
 * @typedef {Pick<WebState, 'selectedAnnotation' | 'selectedSpecificPreset' | 'newSpecRule' | 'newPriorityRule'
 *   | 'newColorFeat' | 'newColorVal' | 'newFeatureToAdd'>} DraftState
 */
/** @param {DraftState} state */
const buildDraftIntentData = (state) => ({
  selectedAnnotation: cloneJsonData(getRef(state.selectedAnnotation, null)),
  selectedSpecificPreset: state.selectedSpecificPreset.value,
  newSpecRule: clonePlainObject(state.newSpecRule),
  newPriorityRule: clonePlainObject(state.newPriorityRule),
  newColorFeat: state.newColorFeat.value,
  newColorVal: state.newColorVal.value,
  newFeatureToAdd: state.newFeatureToAdd.value
});

/**
 * @param {DraftState} state
 * @param {DraftIntentData} [drafts]
 */
const applyDraftIntentData = (state, drafts = {}) => {
  setRef(state.selectedAnnotation, cloneJsonData(drafts.selectedAnnotation) || null);
  state.selectedSpecificPreset.value = String(drafts.selectedSpecificPreset || '');
  replacePlainObject(state.newSpecRule, clonePlainObject(drafts.newSpecRule));
  replacePlainObject(state.newPriorityRule, clonePlainObject(drafts.newPriorityRule));
  state.newColorFeat.value = String(drafts.newColorFeat || '');
  state.newColorVal.value = String(drafts.newColorVal || '');
  state.newFeatureToAdd.value = String(drafts.newFeatureToAdd || '');
};

// A History step holds the padding the canvas slice captured (the cast).
/**
 * @param {{ readonly slices: { readonly canvas: CanvasSlice } }} drawing
 * @param {DrawingUiData} ui
 */
const installCanvasPadding = (drawing, ui) => {
  if (!ui.canvasPadding || typeof ui.canvasPadding !== 'object') return;
  CANVAS_SLICE.install(drawing.slices.canvas, { canvasPadding: /** @type {CanvasPadding} */ (clonePlainObject(ui.canvasPadding)) });
};
// A History step holds the queued palette the palette slice captured (the cast).
/**
 * @param {{ readonly slices: { readonly palette: PaletteSlice } }} drawing
 * @param {{ pendingPaletteName?: unknown, pendingPaletteColors?: unknown }} ui
 */
const installQueuedPalette = (drawing, { pendingPaletteName, pendingPaletteColors }) => PALETTE_SLICE.install(drawing.slices.palette, {
  pendingPaletteName: pendingPaletteName === undefined ? undefined : String(pendingPaletteName || ''),
  pendingPaletteColors: pendingPaletteColors && typeof pendingPaletteColors === 'object'
    ? /** @type {PaletteColors} */ (clonePlainObject(pendingPaletteColors)) : undefined
});
const nextFrame = () => /** @type {Promise<void>} */ (new Promise((resolve) => {
  if (typeof window !== 'undefined' && typeof window.requestAnimationFrame === 'function') {
    window.requestAnimationFrame(() => resolve());
  } else {
    setTimeout(resolve, 0);
  }
}));

/**
 * @param {Pick<WebState, 'clickedFeature' | 'clickedPairwiseMatch' | 'featureStyleScopeDialog' | 'resetColorDialog'
 *   | 'legendRenameDialog' | 'labelTextScopeDialog' | 'featureVisibilityScopeDialog' | 'hiddenLabelTextDialog'
 *   | 'featurePopupDrag' | 'featurePopupResize' | 'pairwiseMatchPopupDrag' | 'pairwiseMatchPopupResize'>} state
 */
const closeTransientState = (state) => {
  state.clickedFeature.value = null;
  state.clickedPairwiseMatch.value = null;
  state.featureStyleScopeDialog.show = false;
  state.resetColorDialog.show = false;
  state.legendRenameDialog.show = false;
  state.labelTextScopeDialog.show = false;
  state.featureVisibilityScopeDialog.show = false;
  state.hiddenLabelTextDialog.show = false;
  if (state.featurePopupDrag) state.featurePopupDrag.active = false;
  if (state.featurePopupResize) state.featurePopupResize.active = false;
  if (state.pairwiseMatchPopupDrag) state.pairwiseMatchPopupDrag.active = false;
  if (state.pairwiseMatchPopupResize) state.pairwiseMatchPopupResize.active = false;
};

/**
 * The app state members of the fallback UI capture and restore.
 * @typedef {Pick<WebState, 'sessionTitle' | 'mode' | 'selectedResultIndex' | 'downloadDpi' | 'generatedLegendPosition'
 *   | 'generatedMultiRecordCanvas' | 'generatedCircularPlotTitlePosition' | 'autoLabelReflowEnabled'
 *   | 'paletteInstantPreviewEnabled' | 'appliedPaletteName' | 'appliedPaletteColors' | 'legendCurrentOffset'
 *   | 'diagramOffset' | 'lengthBarUserOffset' | 'plotTitleUserOffset' | 'results'>} FallbackUiState
 */
/**
 * @param {FallbackUiState} state
 * @param {DrawingView} drawing
 */
const buildFallbackUiStateData = (state, drawing) => ({
  title: getRef(state.sessionTitle, ''),
  mode: state.mode.value,
  ...SETTINGS_SLICE.capture(drawing.slices.settings, ['losatProgram', 'layoutPreferences']),
  selectedResultIndex: state.selectedResultIndex.value,
  downloadDpi: getRef(state.downloadDpi, DEFAULT_PNG_DPI),
  canvasPadding: CANVAS_SLICE.capture(drawing.slices.canvas).canvasPadding,
  generatedLegendPosition: state.generatedLegendPosition.value,
  generatedMultiRecordCanvas: Boolean(getRef(state.generatedMultiRecordCanvas, false)),
  generatedCircularPlotTitlePosition: getRef(state.generatedCircularPlotTitlePosition, 'none'),
  autoLabelReflow: Boolean(state.autoLabelReflowEnabled.value),
  paletteInstantPreviewEnabled: Boolean(getRef(state.paletteInstantPreviewEnabled, false)),
  appliedPaletteName: state.appliedPaletteName.value,
  appliedPaletteColors: clonePlainObject(state.appliedPaletteColors.value),
  ...queuedPaletteData(drawing.slices.palette),
  legendCurrentOffset: { ...state.legendCurrentOffset },
  diagramOffset: { ...state.diagramOffset },
  lengthBarUserOffset: { ...state.lengthBarUserOffset },
  plotTitleUserOffset: { ...state.plotTitleUserOffset }
});

// The fallback's Session-level values (R15-23).
/**
 * @param {Pick<WebState, 'sessionTitle' | 'downloadDpi' | 'autoLabelReflowEnabled' | 'paletteInstantPreviewEnabled'>} state
 * @param {SessionUiData} ui
 */
const applyFallbackSessionUiData = (state, ui) => {
  if (typeof ui.title === 'string') setRef(state.sessionTitle, ui.title);
  if (ui.downloadDpi) setRef(state.downloadDpi, ui.downloadDpi);
  if (Object.hasOwn(ui, 'autoLabelReflow')) state.autoLabelReflowEnabled.value = Boolean(ui.autoLabelReflow);
  if (Object.hasOwn(ui, 'paletteInstantPreviewEnabled')) {
    setRef(state.paletteInstantPreviewEnabled, Boolean(ui.paletteInstantPreviewEnabled));
  }
};

// `mode` is not restored: a drawing switch is no History step (PD-OI-090).
/**
 * @param {FallbackUiState} state
 * @param {DrawingView} drawing
 * @param {FallbackUiData} [ui]
 */
const applyFallbackUiStateData = (state, drawing, ui = {}) => {
  applyFallbackSessionUiData(state, ui);
  SETTINGS_SLICE.install(drawing.slices.settings, {
    losatProgram: ui.losatProgram || undefined, layoutPreferences: normalizeLayoutPreferences(ui.layoutPreferences)
  });
  if (ui.generatedLegendPosition) setRef(state.generatedLegendPosition, ui.generatedLegendPosition);
  if (Object.prototype.hasOwnProperty.call(ui, 'generatedMultiRecordCanvas')) {
    setRef(state.generatedMultiRecordCanvas, Boolean(ui.generatedMultiRecordCanvas));
  }
  if (ui.generatedCircularPlotTitlePosition) {
    setRef(state.generatedCircularPlotTitlePosition, ui.generatedCircularPlotTitlePosition);
  }
  installCanvasPadding(drawing, ui);
  if (ui.appliedPaletteName !== undefined) state.appliedPaletteName.value = String(ui.appliedPaletteName || 'default');
  if (ui.appliedPaletteColors) setRef(state.appliedPaletteColors, clonePlainObject(ui.appliedPaletteColors));
  installQueuedPalette(drawing, ui);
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
  if (Number.isInteger(ui.selectedResultIndex)) {
    const count = state.results.value.length;
    // The guard above passes only integers; `Number.isInteger` does not narrow the type.
    state.selectedResultIndex.value = count > 0 ? Math.max(0, Math.min(/** @type {number} */ (ui.selectedResultIndex), count - 1)) : 0;
  }
};

/** @typedef {Pick<WebState, 'extractedFeatures' | 'featureRecordIds' | 'selectedFeatureRecordIdx'>} FallbackFeatureState */
/**
 * @param {FallbackFeatureState} state
 * @param {DrawingView} drawing
 */
const buildFallbackFeatureStateData = (state, drawing) => ({
  extractedFeatures: cloneJsonData(state.extractedFeatures.value),
  featureRecordIds: cloneJsonData(getRef(state.featureRecordIds, [])) || [],
  selectedFeatureRecordIdx: state.selectedFeatureRecordIdx.value,
  featureColorOverrides: captureFeatureFills(drawing.slices.paint),
  featureVisibilityManualRules: cloneFeatureVisibilityRules(VISIBILITY_RULES_SLICE.capture(drawing.slices.visibilityRules).featureVisibilityManualRules),
  featureOverrides: FEATURE_EDITS_SLICE.capture(drawing.slices.featureEdits).featureOverrides,
  ...labelTextEditsData(drawing.slices.labelTables)
});

/**
 * @param {FallbackFeatureState} state
 * @param {DrawingView} drawing
 * @param {FeatureEditsData & { extractedFeatures?: unknown, featureRecordIds?: unknown }} [features]
 */
const applyFallbackFeatureStateData = (state, drawing, features = {}) => {
  setRef(state.extractedFeatures, cloneJsonData(features.extractedFeatures) || []);
  setRef(state.featureRecordIds, cloneJsonData(features.featureRecordIds) || []);
  state.selectedFeatureRecordIdx.value = recordIndexOf(features.selectedFeatureRecordIdx);
  PAINT_SLICE.install(drawing.slices.paint, { featureColorOverrides: capturedFills(features) });
  replaceFeatureEditState(drawing, features);
};

/** @typedef {Pick<WebState, 'orthogroups' | 'selectedOrthogroupId' | 'selectedOrthogroupAlignmentFeature'>} FallbackOrthogroupState */
/**
 * @param {FallbackOrthogroupState} state
 * @param {DrawingView} drawing
 */
const buildFallbackOrthogroupStateData = (state, drawing) => ({
  groups: cloneJsonData(state.orthogroups.value),
  selectedOrthogroupId: state.selectedOrthogroupId.value,
  selectedOrthogroupAlignmentFeature: state.selectedOrthogroupAlignmentFeature.value,
  ...buildGroupNameIntentData(drawing)
});

/**
 * @param {FallbackOrthogroupState} state
 * @param {DrawingView} drawing
 * @param {OrthogroupIntentData & GroupNameIntentData & { groups?: unknown }} [data]
 */
const applyFallbackOrthogroupStateData = (state, drawing, data = {}) => {
  setRef(state.orthogroups, cloneJsonData(data.groups) || []);
  state.selectedOrthogroupId.value = String(data.selectedOrthogroupId || '');
  state.selectedOrthogroupAlignmentFeature.value = String(data.selectedOrthogroupAlignmentFeature || '');
  applyGroupNameIntentData(drawing, data);
};

/**
 * @param {Pick<WebState, 'results'>} state
 * @param {unknown} [results]
 */
const applyFallbackResultsData = (state, results = []) => {
  setRef(
    state.results,
    Array.isArray(results)
      ? results.map((result, index) => ({
          name: result?.name || `Result ${index + 1}`,
          content: String(result?.content || '')
        }))
      : []
  );
};

// A drawing's intent holds the file bindings of its slots by reference
// (PD-OI-090): its inputs slice capture (S-1, DESIGN §2) — Circular's source cards and `c_*`
// inputs, including the BLAST rows and comparison sequences of a LOSAT-cache
// replay (its ring rows and managed track slots name those rows, so Undo
// restores them together, B23), Linear's record rows, its input type, and its
// five card files (R16-4) — and the files of its Linear comparison plan, which
// the plan (settings slice) binds. It leaves out what is not an edit: the
// comparisons a Generate writes (the artifact checkpoint keeps them) and the
// Circular record list and discovery, derived status that History must not see
// as an edit.
/**
 * A binding's refs as a step holds them: each list copied, each ref as is.
 * @param {unknown} value
 * @returns {BoundFileValue}
 */
const refsOf = (value) => (
  Array.isArray(value) ? value.map(refsOf) : (isInputFileRef(value) ? value : null)
);

/**
 * A drawing's files as a step holds them: its inputs slice capture, the
 * comparisons a Generate wrote only when `generated` (a Linear artifact
 * checkpoint's; an intent leaves them out), and the plan edges' files.
 * @param {DrawingView} drawing
 * @param {boolean} generated
 * @returns {FilesData}
 */
const filesDataOf = (drawing, generated) => {
  const { files: { linearCanonicalComparisons, ...bound }, linearSeqs, circularSources, inputType } = INPUTS_SLICE.capture(drawing.slices.inputs);
  return {
    ...bound,
    ...(generated ? { linearCanonicalComparisons } : {}),
    inputType,
    linearSeqs,
    circularSources,
    linearComparisons: drawing.linearComparisonPlan.edges.map((edge) => ({
      id: edge.id, file: refsOf(edge.file), ...loadedSourceNameField(edge.loadedSourceName)
    }))
  };
};
/** @param {DrawingView} drawing */
const buildIntentFilesData = (drawing) => filesDataOf(drawing, false);
/** @param {DrawingView} drawing */
const buildFilesData = (drawing) => filesDataOf(drawing, drawing.mode === 'linear');

/**
 * The input bindings of the app state.
 * @param {HistorySnapshotState} state
 * @returns {InputBindings}
 */
const inputBindingsOf = (state) => ({ drawingList: state.drawingList });

/**
 * @param {DrawingView} drawing
 * @param {Partial<FilesData>} filesData a step's (a field it leaves out binds nothing)
 * @param {InputFileStore['registerFile']} registerFile
 */
const applyFilesData = (drawing, filesData, registerFile) => {
  // The drawing's inputs slice installs the step's capture: a binding holds
  // the step's refs, which History keeps stored (a ref whose file was released
  // binds nothing). An intent leaves out the comparisons a Generate wrote; a
  // Linear checkpoint holds them.
  const { linearSeqs = [], circularSources = [], inputType, linearComparisons: _planFiles, ...files } = filesData;
  installBoundInputs({ registerFile }, drawing.slices.inputs, { files, linearSeqs, circularSources, inputType }, {
    keep: Object.hasOwn(filesData, 'linearCanonicalComparisons') ? [] : ['linearCanonicalComparisons']
  });
  if (drawing.linearComparisonPlan && Array.isArray(drawing.linearComparisonPlan.edges)) {
    const comparisonFiles = new Map(
      (filesData.linearComparisons ?? []).map((comparison) => [comparison.id, {
        file: registerFile(isInputFileRef(comparison.file) ? comparison.file : null),
        loadedSourceName: comparison.loadedSourceName
      }])
    );
    drawing.linearComparisonPlan.edges.forEach((edge) => {
      const { file = null, loadedSourceName = undefined } = comparisonFiles.get(String(edge?.id || '')) || {};
      restoreComparisonEdgeFile(edge, file, loadedSourceName);
    });
  }
};

/**
 * @typedef {object} HistorySnapshotRuntimeOwner
 *   The generated-artifact runtime owner that the composition root registers (`app/app-setup.js`).
 * @property {() => Record<string, any>} capture The runtime state, with its canonical session.
 * @property {(snapshot: any, options?: any) => unknown} restore Installs a captured runtime state.
 *
 * @typedef {object} HistorySnapshotTransportIdentity
 *   The frozen identity of the generated artifact that a transport carries.
 * @property {1} schema
 * @property {'SHA-256'} algorithm
 * @property {string} fingerprint
 * @property {Readonly<Record<string, any>>} ownerReferences
 *
 * @typedef {Record<string, any>} HistorySnapshotData
 *   A domain payload that the snapshot service holds by value (config, ui, features, editor state,
 *   orthogroup state, run state): the owner that builds it declares its shape.
 */

/**
 * The ports take the drawing type `D` the composition root's drawings have
 * (state.js `DrawingState`); the service reads them as a `DrawingView`. `P`
 * is the Result paint record's paint type, which the service only carries
 * from `heldResultPaint.capture` to its `arrive`.
 * @template {DrawingView} [D=DrawingView]
 * @template [P=unknown]
 * @typedef {object} HistorySnapshotServiceOptions
 * @property {HistorySnapshotState<D>} state
 * @property {InputFileStore['registerFile']} registerFile
 *   The input file store's (`state.inputFiles`) registration of a file an intent or a checkpoint names: a step's ref,
 *   while its file is stored; `null` once released.
 * @property {() => Promise<unknown>} [nextTick] Vue `nextTick`, awaited between restore steps.
 * @property {((drawing: D) => HistorySnapshotData) | null} [buildConfigData] The Settings capture.
 * @property {((drawing: D, config: HistorySnapshotData, options: { resolveTrackPlacements: boolean }) => unknown) | null} [applyConfigData]
 *   The Settings restore.
 * @property {((drawing: D, options: { includePreviewNavigation: boolean }) => HistorySnapshotData) | null} [buildUiStateData]
 *   The UI capture; `includePreviewNavigation` adds pan, zoom, and tab state.
 * @property {((drawing: D, ui: HistorySnapshotData, options?: { restorePreviewNavigation: boolean, artifact?: boolean }) => unknown) | null} [applyUiStateData]
 *   The UI restore.
 * @property {((ui: SessionUiData) => unknown) | null} [applySessionUiData]
 *   The restore of the Session-level `ui` values, which writes each one present.
 * @property {((drawing: D) => HistorySnapshotData) | null} [buildFeatureStateData] The feature-override capture.
 * @property {((drawing: D, features: HistorySnapshotData) => unknown) | null} [applyFeatureStateData]
 *   The feature-override restore.
 * @property {((drawing: D) => EditorStateData) | null} [buildEditorStateData] The legend and stroke editor capture.
 * @property {((drawing: D, editorState: EditorStateData) => unknown) | null} [applyEditorStateData]
 *   The editor restore, which installs a captured state as it is.
 * @property {((drawing: D) => HistorySnapshotData) | null} [buildOrthogroupStateData] The orthogroup capture.
 * @property {((drawing: D, orthogroupState: HistorySnapshotData,
 *   options: { catalogFeatureState: FeatureCatalogFeatureState | null }) => unknown) | null} [applyOrthogroupStateData]
 *   The orthogroup restore; `catalogFeatureState`: the restored catalog's features, which already carry its groups.
 * @property {CurrentResultsPort} currentResults Every capture of the Results reads them through it.
 * @property {((results: HistorySnapshotData[], ui: HistorySnapshotData) => unknown) | null} [applyResultsData]
 *   The generated Results' restore, with the checkpoint's UI state.
 * @property {(() => HistorySnapshotData) | null} [buildRunStateData] The last-run capture.
 * @property {((runState: HistorySnapshotData) => unknown) | null} [applyRunStateData] The last-run restore.
 * @property {(() => void) | null} [clearSimilarityGroupCopyFeedback]
 * @property {((drawing: D) => unknown) | null} [discoverDrawingRecords] The record discovery of a drawing whose
 *   inputs a restore installed (R10, R11): the restore installs the files and input type as they were, and the
 *   discovery derived from them reads them again, or keeps a read that still matches them.
 *   Clears the Similarity groups "Copied!" feedback when a Generate's artifact replaces the shown
 *   Results (D-37): a reused feature catalog keeps the groups array, so its watcher would not fire.
 * @property {() => void} [onArtifactSlotsChanged] Called when the kept artifact slots change (D-221: the LOSAT hint
 *   reads the drawings not shown).
 * @property {HeldResultPaint<P> | null} [heldResultPaint] What the Results of a figure History holds show (the Result
 *   paint record's); without it no figure is held.
 */
/**
 * The Result paint record's part in a figure History holds (OV-2436): what each Result's bytes show as the figure is
 * held (`P`, the record owner's paint type, which the snapshot service carries without reading it), and their
 * records made to say so when it shows again: `arrive` takes only what `capture` gave.
 * @template P
 * @typedef {{
 *   capture: (results: readonly SvgResultEntry[], drawing: boolean) => readonly P[],
 *   arrive: (results: readonly SvgResultEntry[], paints: readonly P[]) => void
 * }} HeldResultPaint
 */

/**
 * @typedef {Readonly<{ featureCatalog: unknown, extractedFeatures: readonly ExtractedFeature[],
 *   biologicalFeatures: readonly ExtractedFeature[], results: SvgResultEntry[], labelFitReports: readonly unknown[],
 *   inputSummaries: readonly DrawnInputSummary[], trackSlotResolvedGeometry: unknown }>} RedrawnArtifact
 *   What a label rerender draws again of its Result's drawing (OV-111). The track-slot geometry is the run
 *   metadata's `trackSlotGeometry`: it also carries the size the Result drew an Auto Circular definition at, which a
 *   live Default font size edit changes (PD-OI-078).
 */

// SE-01/N-20 (R11): a checkpoint never copies or signs the Generate-owned
// feature catalog. It keeps the admitted catalog by reference, and History
// retains each checkpoint object as captured.
/** @type {WeakMap<ArtifactCheckpointData, FeatureCatalog | null>} */
const checkpointFeatureCatalogs = new WeakMap();
// The catalog's features are its admission's (`featureStateFromCatalog`),
// the objects Generate and Load install and the rule matches are recorded on
// (OV-3285): a checkpoint with a catalog holds no copies of them, and its
// restore installs the catalog's own. A Result without a catalog keeps its
// features in the checkpoint.
const CATALOG_FEATURE_FIELDS = Object.freeze(/** @type {const} */ (['extractedFeatures', 'biologicalFeatures', 'featureRecordIds']));
/**
 * The features a checkpoint copies: none of its catalog's.
 * @param {HistorySnapshotData} features
 * @param {unknown} featureCatalog
 * @returns {HistorySnapshotData}
 */
const checkpointFeatureCopy = (features, featureCatalog) => (featureCatalog
  ? Object.fromEntries(Object.entries(features).filter(([field]) => !CATALOG_FEATURE_FIELDS.some((name) => name === field)))
  : features);
/**
 * A checkpoint's catalog, its admission's features, and the features its restore installs.
 * @param {ArtifactCheckpointData} snapshot
 */
const checkpointCatalogFeatures = (snapshot) => {
  const featureCatalog = checkpointFeatureCatalogs.get(snapshot) ?? null;
  /** @type {FeatureCatalogFeatureState | null} */
  const catalogFeatureState = featureCatalog && typeof featureCatalog === 'object' ? featureStateFromCatalog(featureCatalog) : null;
  const features = catalogFeatureState
    ? { ...snapshot.features, ...Object.fromEntries(CATALOG_FEATURE_FIELDS.map((field) => [field, catalogFeatureState[field]])) }
    : snapshot.features || {};
  return { featureCatalog, catalogFeatureState, features };
};

/**
 * The values of a drawing that **Clear LOSAT results** writes (D-221, OV-3826): its LOSAT evidence, and the comparisons
 * of its draft (`linearCanonicalComparisons`, History's capture of them), which a Linear Generate adopts from the
 * request it committed: the stored protein results a later Generate reuses with no search
 * (`canReuseResolvedProteinArtifacts`).
 * @typedef {object} LosatClearValues
 * @property {LosatEvidence} evidence
 * @property {DrawingInputFiles['linearCanonicalComparisons']} comparisons
 */
/**
 * A drawing's LOSAT evidence where its artifact is (D-221): the displayed values while it is shown, else its kept
 * slot's. Reads and one writer of its rows; nothing here counts holders or reaches a drawing History holds.
 * @param {{ shownDrawingId: () => DrawingId,
 *   artifactSlots: { kept: () => readonly Readonly<ArtifactSlot>[] },
 *   readSlotValues: (drawingId: DrawingId, keys: typeof LOSAT_EVIDENCE_KEYS) => Readonly<LosatEvidence>,
 *   writeArtifactValues: (drawingId: DrawingId, values: Readonly<Partial<LosatEvidence>>) => void,
 *   drawingOf: (drawingId: DrawingId) => Pick<DrawingView, 'slices'>,
 *   registerFile: InputFileStore['registerFile'] }} owner
 */
const createLosatEvidenceAccess = ({ shownDrawingId, artifactSlots, readSlotValues, writeArtifactValues, drawingOf, registerFile }) => {
  // A drawing's seven values where its artifact is: the shown drawing's state, a kept slot (every key filled).
  /** @type {(drawingId: DrawingId) => LosatEvidence} */
  const losatEvidenceOf = (drawingId) => {
    const values = readSlotValues(drawingId, LOSAT_EVIDENCE_KEYS);
    return {
      losatCacheInfo: values.losatCacheInfo, losatCache: values.losatCache, losatDerivedCache: values.losatDerivedCache,
      proteinIdentityManifest: values.proteinIdentityManifest, legacyProteinRawCandidates: values.legacyProteinRawCandidates,
      legacyProteinDerivedEvidence: values.legacyProteinDerivedEvidence, losatNamedKeys: values.losatNamedKeys
    };
  };
  return {
    losatEvidenceOf,
    /**
     * What Clear LOSAT results takes from drawing `drawingId` (`held`) and what it leaves (`cleared`, new values every
     * call): empty evidence, and of its draft's comparisons only those a CLI or Python request gave as its own input
     * (`canonicalInput`), which no LOSAT search made. So the drawing's next Generate searches again, or reuses only a
     * search another drawing names (PD-OI-022 Revision #2101).
     * @param {DrawingId} drawingId
     * @returns {{ held: LosatClearValues, cleared: LosatClearValues }}
     */
    losatClearOf: (drawingId) => {
      // The draft's comparisons as History's checkpoint captures them (`filesDataOf`).
      const comparisons = INPUTS_SLICE.capture(drawingOf(drawingId).slices.inputs).files.linearCanonicalComparisons;
      return {
        held: { evidence: losatEvidenceOf(drawingId), comparisons },
        cleared: { evidence: emptyLosatEvidence(), comparisons: comparisons.filter(({ canonicalInput }) => canonicalInput === true) }
      };
    },
    /**
     * Writes Clear's values into drawing `drawingId`: its evidence where its artifact is, its draft's comparisons
     * through the inputs slice's writer (a released file binds nothing).
     * @param {DrawingId} drawingId
     * @param {LosatClearValues} values
     */
    writeLosatClear: (drawingId, { evidence, comparisons }) => {
      writeArtifactValues(drawingId, evidence);
      bindDrawingCanonicalComparisons({ registerFile }, drawingOf(drawingId).slices.inputs, comparisons);
    },
    /**
     * The LOSAT evidence of every drawing of the project: the shown drawing's and each kept slot's. A drawing History
     * holds out of the project (a Delete, an undone New or Duplicate) is none of them (D-224).
     * @returns {LosatEvidence[]}
     */
    projectLosatEvidence: () => [losatEvidenceOf(shownDrawingId()), ...artifactSlots.kept()
      .filter((slot) => slot.drawingId !== shownDrawingId()).map(({ drawingId }) => losatEvidenceOf(drawingId))],
    /**
     * Rewrites drawing `drawingId`'s LOSAT result rows (a ring edit, a Linear comparison edit, a file name): only its
     * own (OV-3470). Rows equal one by one keep the array, so the History owner-set capture keeps it (OV-2210).
     * @param {DrawingId} drawingId
     * @param {(rows: readonly LosatCacheInfoEntry[]) => LosatCacheInfoEntry[]} edit
     */
    editLosatRows: (drawingId, edit) => {
      const rows = losatEvidenceOf(drawingId).losatCacheInfo ?? [];
      const next = edit(rows);
      if (next.length === rows.length && next.every((row, index) => row === rows[index])) return;
      writeArtifactValues(drawingId, { losatCacheInfo: next });
    }
  };
};

/** @param {ArtifactSlot['runtimeState']} runtimeState @returns {unknown} */
const committedSessionOf = (runtimeState) => runtimeState?.canonical?.committedCanonicalSession ?? null;
/** @typedef {(slot: Readonly<ArtifactSlot>, restoreIntent: () => Promise<unknown>) => Promise<void>} HeldFigureDisplay */
/**
 * What the snapshot service keeps of a figure History holds (`HeldFigure.slot`): the shown artifact by reference,
 * and what each of its Results' bytes show (`HeldResultPaint.capture`).
 * @template P
 * @typedef {{ artifact: Readonly<ArtifactSlot>, shown: readonly P[] }} HeldFigureCapture
 */
/**
 * The figures History holds on the sides of a drawing's intent steps (OV-2436) are its shown artifact, by reference
 * (`captureArtifactSlot`), with what their Results' bytes show; the display owner shows one again (`setDisplay`, the
 * drawing switch's `showHeldFigure`), and as it arrives its Results' records say what those bytes show, whatever
 * the records said since. A figure shows only in its own drawing while it is shown, while the committed Session it
 * was drawn from is the current one (compared by reference), and only when it is not the figure shown (its Result
 * array is not the shown one). It shows with the LOSAT evidence it was held with (D-221): those are the drawing's
 * values at its History position, since every change of them is a step of that History (Clear LOSAT results is one,
 * C5 (a)), so a step back to the figure has undone every later change first.
 * @template P
 * @param {{ captureArtifactSlot: () => Readonly<ArtifactSlot>, paint: HeldResultPaint<P> | null }} ports
 */
export const createHeldFigurePorts = ({ captureArtifactSlot, paint }) => {
  /** @type {HeldFigureDisplay | null} */
  let display = null;
  /** @param {HeldFigure} figure @returns {HeldFigureCapture<P>} The snapshot service's own capture. */
  const captureOf = (figure) => /** @type {HeldFigureCapture<P>} */ (figure.slot);
  /** @param {Readonly<ArtifactSlot>} slot @returns {readonly SvgResultEntry[]} */
  const resultsOf = (slot) => slot.values.results;
  return {
    /** @param {HeldFigureDisplay} next */
    setDisplay: (next) => { display = next; },
    /** @param {DrawingId} drawingId @returns {HeldFigurePort} */
    of: (drawingId) => ({
      capture: (role) => {
        const artifact = captureArtifactSlot();
        const results = resultsOf(artifact);
        /** @type {HeldFigureCapture<P>} */
        const slot = { artifact, shown: paint ? paint.capture(results, role === 'drawn') : [] };
        return {
          slot,
          key: results,
          committed: committedSessionOf(artifact.runtimeState),
          // The slot's bytes and the Results' text, which the slot does not count (UTF-16).
          retainedBytes: results.reduce((bytes, result) => bytes + String(result.content ?? '').length * 2, artifact.retainedBytes)
        };
      },
      usable: (figure) => {
        const shown = captureArtifactSlot();
        const { artifact } = captureOf(figure);
        return display !== null && paint !== null && artifact.drawingId === drawingId && shown.drawingId === drawingId
          && figure.committed === committedSessionOf(shown.runtimeState) && figure.key !== resultsOf(shown);
      },
      // `usable` asks for the display owner, so a figure without one is not shown.
      show: async (figure, restoreIntent) => {
        const { artifact, shown } = captureOf(figure);
        if (!display || !paint) return void await restoreIntent();
        const arriving = paint;
        await display(artifact, async () => {
          await restoreIntent();
          arriving.arrive(resultsOf(artifact), shown);
        });
      }
    })
  };
};

/**
 * What a rerender reports of the Results it drew, installed after them (OV-111): the label fit reports, the input
 * summaries, and the track-slot geometry with the size an Auto Circular definition was drawn at (PD-OI-078).
 * @param {{ labelFitReports: unknown, inputSummaries: unknown, trackSlotResolvedGeometry: unknown }} refs
 * @param {RedrawnArtifact} redrawn
 */
const installRedrawnRunMetadata = (refs, redrawn) => {
  setRef(refs.labelFitReports, redrawn.labelFitReports);
  setRef(refs.inputSummaries, redrawn.inputSummaries);
  setRef(refs.trackSlotResolvedGeometry, redrawn.trackSlotResolvedGeometry);
};

/**
 * @template {DrawingView} D
 * @template [P=unknown]
 * @param {HistorySnapshotServiceOptions<D, P>} options
 */
export const createHistorySnapshotService = ({
  state,
  registerFile,
  nextTick = async () => {},
  buildConfigData = null,
  applyConfigData = null,
  buildUiStateData = null,
  applyUiStateData = null,
  applySessionUiData = null,
  buildFeatureStateData = null,
  applyFeatureStateData = null,
  buildEditorStateData = null,
  applyEditorStateData = null,
  buildOrthogroupStateData = null,
  applyOrthogroupStateData = null,
  currentResults,
  applyResultsData = null,
  buildRunStateData = null,
  applyRunStateData = null,
  clearSimilarityGroupCopyFeedback = null,
  discoverDrawingRecords = null,
  heldResultPaint = null,
  onArtifactSlotsChanged = () => {}
}) => {
  if (!state || typeof registerFile !== 'function' || typeof currentResults !== 'function') {
    throw new Error('createHistorySnapshotService requires state, registerFile, and currentResults.');
  }

  // The drawing the displayed artifact belongs to, by ID (S6,
  // `state.generatedDrawingId`): each install of an artifact writes it (a slot,
  // a History handle, a Generate commit, Load). Every capture of the
  // displayed artifact names its drawing so.
  /** @returns {D} */
  const displayedArtifactDrawing = () => state.drawingOf(state.generatedDrawingId.value);

  /** @type {((intent: HistorySnapshotData, context: Record<string, any>) => unknown) | null} */
  let afterApplyHistoryIntent = null;
  /** @type {HistorySnapshotRuntimeOwner | null} */
  let generatedArtifactRuntimeOwner = null;
  /** @type {HistorySnapshotTransportIdentity | null} */
  let currentGeneratedArtifactIdentity = null;
  let currentGeneratedArtifactRetainedBytes = 0;
  let generatedArtifactRestoreDepth = 0;
  let restoreSemanticSuppressionBaseline = false;
  let restoreTrustedStateBaseline = false;

  /** @param {typeof afterApplyHistoryIntent} callback */
  const setAfterApplyHistoryIntent = (callback) => {
    afterApplyHistoryIntent = typeof callback === 'function' ? callback : null;
  };

  // Intent captures of owners created after this service (R13): the
  // composition root registers each once its owner exists. An unregistered
  // capture adds nothing to the intent, as for a service without that owner.
  /** @type {Record<string, ((drawingId: DrawingId) => unknown) | null>} */
  const captures = { composition: null };
  /**
   * @param {string} name The capture's name; an unknown name throws.
   * @param {((drawingId: DrawingId) => unknown) | null} capture The capture of one drawing's part.
   */
  const registerCapture = (name, capture) => {
    if (!Object.hasOwn(captures, name)) throw new Error(`Unknown History intent capture: ${name}`);
    captures[name] = typeof capture === 'function' ? capture : null;
  };

  /** @param {HistorySnapshotRuntimeOwner | null} owner */
  const setGeneratedArtifactRuntimeOwner = (owner) => {
    generatedArtifactRuntimeOwner = (
      owner
      && typeof owner.capture === 'function'
      && typeof owner.restore === 'function'
    ) ? owner : null;
  };

  // The orientation fields of the cards of `drawing`, the drawing a step captures, as each card holds them
  // (`captureLinearCardOrientation`): each window keeps its own orientation.
  /** @param {D} drawing @returns {LinearRecordOrientation[]} */
  const captureLinearRecordOrientations = (drawing) => (
    drawing.linearSeqs.map((sequence) => ({
      recordKey: String(sequence?.uid || ''),
      card: captureLinearCardOrientation(sequence)
    })).filter(({ recordKey }) => recordKey)
  );

  /** @param {D} drawing @param {LinearRecordOrientation[] | undefined} orientations */
  const installLinearRecordOrientations = (drawing, orientations) => {
    const byRecord = new Map((orientations || []).map((entry) => [entry.recordKey, entry.card]));
    drawing.linearSeqs.forEach((sequence) => {
      const saved = byRecord.get(String(sequence?.uid || ''));
      if (saved) restoreLinearCardOrientation(sequence, saved);
    });
  };

  /** @typedef {ReturnType<typeof captureGeneratedArtifactOwnerSet>} GeneratedArtifactOwnerSet The owners' values, by reference, key by key. */
  /**
   * With the color rules and queued palette of `drawing`: the drawing whose
   * Generate or History step captures them, given by the caller.
   * @param {D} drawing
   */
  const captureGeneratedArtifactOwnerSet = (drawing) => {
    const results = toRaw(currentResults());
    const colorRules = COLOR_RULES_SLICE.capture(drawing.slices.colorRules);
    return Object.freeze({
      results,
      featureCatalog: toRaw(state.featureCatalog.value),
      extractedFeatures: toRaw(state.extractedFeatures.value),
      biologicalFeatures: toRaw(state.biologicalFeatures.value),
      featureRecordIds: toRaw(getRef(state.featureRecordIds, null)),
      orthogroups: toRaw(state.orthogroups.value),
      featureOrthogroupIndex: toRaw(
        getRef(state.featureOrthogroupIndex, null)
      ),
      collinearGroups: toRaw(getRef(state.collinearGroups, null)),
      similarityAlignmentResetReceipt: toRaw(state.similarityAlignmentResetReceipt.value),
      similarityAlignmentPlan: toRaw(state.similarityAlignmentPlan.value),
      linearRecordTranslations: toRaw(state.linearRecordTranslations.value),
      linearRecordOrientations: toRaw(captureLinearRecordOrientations(drawing)),
      annotationWarnings: toRaw(getRef(state.annotationWarnings, null)),
      featureIdentityNotices: toRaw(
        getRef(state.featureIdentityNotices, null)
      ),
      comparisonWarnings: toRaw(getRef(state.comparisonWarnings, null)),
      labelFitReports: toRaw(getRef(state.labelFitReports, null)),
      inputSummaries: toRaw(getRef(state.inputSummaries, null)),
      specificRules: colorRules.manualSpecificRules,
      trackSlotResolvedGeometry: toRaw(
        getRef(state.trackSlotResolvedGeometry, null)
      ),
      ...capturedLosatEvidence((key) => getRef(state[key], null)),
      lastRunInfo: toRaw(getRef(state.lastRunInfo, null)),
      pairwiseMatchFactors: toRaw(state.pairwiseMatchFactors.value),
      editableLabels: toRaw(state.editableLabels.value),
      generatedLegendPosition: state.generatedLegendPosition.value,
      generatedMultiRecordCanvas: getRef(
        state.generatedMultiRecordCanvas,
        false
      ),
      generatedCircularPlotTitlePosition: getRef(
        state.generatedCircularPlotTitlePosition,
        null
      ),
      appliedPaletteName: state.appliedPaletteName.value,
      appliedPaletteColors: toRaw(state.appliedPaletteColors.value),
      // By reference, as every artifact value (`restoreArtifactQueuedPalette`).
      pendingPaletteName: drawing.pendingPaletteName.value,
      pendingPaletteColors: toRaw(drawing.pendingPaletteColors.value)
    });
  };

  const installGeneratedArtifactOwnerSet = (
    /** @type {Partial<GeneratedArtifactOwnerSet> | null | undefined} */
    ownerSet,
    /**
     * `drawing` receives the owner set's color rules and queued palette: the
     * drawing whose Generate commits it or whose History handle restores it.
     * @type {{ drawing: D, selectedResultIndex?: number, installResults?: ((results: SvgResultEntry[]) => unknown) | null }}
     */
    { drawing, selectedResultIndex = 0, installResults = null }
  ) => {
    if (!ownerSet || typeof ownerSet !== 'object') {
      throw new Error('A generated artifact owner set is required.');
    }
    const results = Array.isArray(ownerSet.results) ? ownerSet.results : [];
    const replacesShownResults = toRaw(results)
      !== toRaw(getRef(state.results, []));
    if (typeof installResults === 'function') installResults(results);
    else setRef(state.results, results);
    state.selectedResultIndex.value = results.length > 0
      ? Math.max(0, Math.min(Number(selectedResultIndex) || 0, results.length - 1))
      : 0;
    state.featureCatalog.value = ownerSet.featureCatalog ?? null;
    state.extractedFeatures.value = ownerSet.extractedFeatures || [];
    state.biologicalFeatures.value = ownerSet.biologicalFeatures || [];
    setRef(state.featureRecordIds, ownerSet.featureRecordIds || []);
    state.orthogroups.value = ownerSet.orthogroups || [];
    setRef(
      state.featureOrthogroupIndex,
      ownerSet.featureOrthogroupIndex || new Map()
    );
    setRef(state.collinearGroups, ownerSet.collinearGroups || []);
    state.similarityAlignmentResetReceipt.value = ownerSet.similarityAlignmentResetReceipt ?? null;
    state.similarityAlignmentPlan.value = ownerSet.similarityAlignmentPlan ?? null;
    state.linearRecordTranslations.value = ownerSet.linearRecordTranslations || [];
    installLinearRecordOrientations(drawing, ownerSet.linearRecordOrientations);
    setRef(state.annotationWarnings, ownerSet.annotationWarnings || []);
    setRef(state.featureIdentityNotices, ownerSet.featureIdentityNotices || []);
    setRef(state.comparisonWarnings, ownerSet.comparisonWarnings || []);
    setRef(state.labelFitReports, ownerSet.labelFitReports || []);
    setRef(state.inputSummaries, ownerSet.inputSummaries || []);
    COLOR_RULES_SLICE.install(drawing.slices.colorRules, { manualSpecificRules: ownerSet.specificRules });
    setRef(
      state.trackSlotResolvedGeometry,
      ownerSet.trackSlotResolvedGeometry ?? null
    );
    // The drawing's LOSAT evidence is the owner set's, as every artifact value (D-221).
    LOSAT_EVIDENCE_KEYS.forEach((key) => setRef(state[key], ownerSet[key] ?? LOSAT_EVIDENCE_EMPTY[key]()));
    setRef(state.lastRunInfo, ownerSet.lastRunInfo ?? null);
    state.pairwiseMatchFactors.value = ownerSet.pairwiseMatchFactors || {};
    state.editableLabels.value = ownerSet.editableLabels || [];
    setRef(state.generatedLegendPosition, ownerSet.generatedLegendPosition);
    state.generatedDrawingId.value = drawing.id;
    setRef(
      state.generatedMultiRecordCanvas,
      Boolean(ownerSet.generatedMultiRecordCanvas)
    );
    setRef(
      state.generatedCircularPlotTitlePosition,
      ownerSet.generatedCircularPlotTitlePosition
    );
    state.appliedPaletteName.value = ownerSet.appliedPaletteName || '';
    state.appliedPaletteColors.value = ownerSet.appliedPaletteColors || {};
    restoreArtifactQueuedPalette(drawing.slices.palette, ownerSet.pendingPaletteName || '', ownerSet.pendingPaletteColors || {});
    if (replacesShownResults) clearSimilarityGroupCopyFeedback?.();
  };

  // OV-111: a label rerender's Results and the catalog that describes them
  // install into the artifact of `drawingId`, the drawing whose Result they
  // draw again. A rerender draws the displayed artifact (a switch waits for
  // it, OIPC-C07), so the artifact a slot keeps is refused. The caller commits
  // the Results (R1).
  /**
   * @param {DrawingId} drawingId
   * @param {RedrawnArtifact} redrawn
   * @param {{ installResults: (results: SvgResultEntry[]) => void }} options
   */
  const installRedrawnArtifact = (drawingId, redrawn, { installResults }) => {
    const displayed = displayedArtifactDrawing();
    if (displayed.id !== drawingId) {
      throw diagnosticError('RESULT_INVALID', { reason: 'DRAWING_MISMATCH', drawingId, artifactDrawingId: displayed.id }, { stage: 'result-admission', operation: 'installRedrawnArtifact' });
    }
    setRef(state.featureCatalog, redrawn.featureCatalog);
    setRef(state.extractedFeatures, redrawn.extractedFeatures);
    setRef(state.biologicalFeatures, redrawn.biologicalFeatures);
    installResults(redrawn.results);
    installRedrawnRunMetadata(state, redrawn);
  };

  // E1: the displayed artifact, by reference, key by key, as the artifact of
  // the drawing it belongs to (`displayedArtifactDrawing`).
  const captureArtifactSlot = () => {
    const results = toRaw(currentResults());
    return createArtifactSlot({
      drawing: displayedArtifactDrawing(),
      values: Object.fromEntries(ARTIFACT_SLOT_KEYS.map((key) => [
        key, key === 'results' ? results : toRaw(getRef(state[key], null))
      ])),
      legend: {
        originalOrder: state.originalLegendOrder.value,
        originalColors: toRaw(state.originalLegendColors.value)
      },
      runtimeState: generatedArtifactRuntimeOwner?.capture?.() || null,
      transportIdentity: currentGeneratedArtifactIdentity,
      retainedBytes: currentGeneratedArtifactRetainedBytes
    });
  };

  // Installs `drawing`'s slot as the displayed artifact (a slot made with no
  // values is its empty slot: no Result, no committed Session, the defaults of
  // the drawing's mode); a null value of the slot installs the empty slot's.
  // Its Legend inventory and colors install through their one install
  // (`installShownSetLegend`), after its Results. Nothing
  // outside the slot changes: the draft and the editor intent are the
  // drawing's own and follow the shown drawing, and the drawing's LOSAT
  // evidence is part of its slot.
  /**
   * @param {Readonly<ArtifactSlot>} slot
   * @param {{ drawing: DrawingIdentity, ui?: { canvasPan?: { x: number, y: number } } }} options
   *   `ui.canvasPan` is the pan the runtime owner's viewport reset keeps.
   */
  const installArtifactSlot = (slot, { drawing, ui = {} }) => {
    if (slot.drawingId !== drawing.id) {
      throw diagnosticError('RESULT_INVALID', { reason: 'DRAWING_MISMATCH', drawingId: drawing.id, artifactDrawingId: slot.drawingId }, { stage: 'result-admission', operation: 'installArtifactSlot' });
    }
    ARTIFACT_SLOT_KEYS.forEach((key) => {
      setRef(state[key], slot.values[key]
        ?? ARTIFACT_SLOT_EMPTY[key](drawing.mode, getRef(state[key], null)));
    });
    installShownSetLegend(state, slot.legend);
    state.generatedDrawingId.value = drawing.id;
    generatedArtifactRuntimeOwner?.restore?.(slot.runtimeState, { ui });
    currentGeneratedArtifactIdentity = /** @type {HistorySnapshotTransportIdentity | null} */ (slot.transportIdentity);
    currentGeneratedArtifactRetainedBytes = slot.retainedBytes;
  };

  // OV-2212: the shown artifact is still the one the fingerprint names while
  // the drawing's own artifact values are the ones its Generate committed: these
  // artifact slot values, by reference. The drawing's LOSAT evidence is left
  // out (Clear empties it and keeps the Result), and a record move or a
  // clearing edit changes its alignment plan and record translations without
  // a Generate: the fingerprint covers what of them the Result drew, and the
  // compact signature covers the plan and translations, by value.
  /** @type {readonly (typeof ARTIFACT_SLOT_KEYS)[number][]} */
  const TRANSPORT_IDENTITY_SLOT_KEYS = Object.freeze([
    'results',
    'featureCatalog',
    'extractedFeatures',
    'biologicalFeatures',
    'featureRecordIds',
    'orthogroups',
    'featureOrthogroupIndex',
    'collinearGroups',
    'similarityAlignmentResetReceipt',
    'trackSlotResolvedGeometry',
    'annotationWarnings',
    'featureIdentityNotices',
    'comparisonWarnings',
    'labelFitReports',
    'inputSummaries',
    'lastRunInfo',
    'pairwiseMatchFactors',
    'editableLabels',
    'generatedLegendPosition',
    'generatedMultiRecordCanvas',
    'generatedCircularPlotTitlePosition'
  ]);
  /**
   * The references the transport identity holds and compares: only these, so it
   * keeps no project cache alive.
   * @param {Readonly<Record<string, unknown>>} ownerSet
   */
  const transportIdentityReferences = (ownerSet) => Object.freeze(Object.fromEntries(
    TRANSPORT_IDENTITY_SLOT_KEYS.map((key) => [key, ownerSet[key]])
  ));

  /**
   * @param {any} identity
   * @param {{ results?: any[] | null }} [options]
   */
  const setGeneratedArtifactIdentity = (identity, { results = null } = {}) => {
    const fingerprint = String(identity?.fingerprint || '').toLowerCase();
    if (
      identity?.schema !== 1
      || identity?.algorithm !== 'SHA-256'
      || !/^[0-9a-f]{64}$/.test(fingerprint)
    ) {
      currentGeneratedArtifactIdentity = null;
      currentGeneratedArtifactRetainedBytes = 0;
      return false;
    }
    const ownerReferences = captureGeneratedArtifactOwnerSet(displayedArtifactDrawing());
    const committedResults = Array.isArray(results) ? results : ownerReferences.results;
    currentGeneratedArtifactIdentity = Object.freeze({
      schema: 1,
      algorithm: 'SHA-256',
      fingerprint,
      ownerReferences: transportIdentityReferences({
        ...ownerReferences,
        results: toRaw(committedResults)
      })
    });
    currentGeneratedArtifactRetainedBytes = Math.max(
      0,
      (Number(identity.retainedBytes) || 0) + (Number(identity.resultBytes) || 0)
    );
    return true;
  };

  const clearGeneratedArtifactIdentity = ({ retainedBytes = 0 } = {}) => {
    currentGeneratedArtifactIdentity = null;
    currentGeneratedArtifactRetainedBytes = Math.max(0, Number(retainedBytes) || 0);
  };

  /**
   * @param {Readonly<Record<string, unknown>>} ownerSet
   * @param {HistorySnapshotTransportIdentity | null} identity
   */
  const currentArtifactMatchesIdentity = (ownerSet, identity) => {
    const expected = identity?.ownerReferences;
    if (!expected) return false;
    const current = transportIdentityReferences(ownerSet);
    return Object.keys(current).every((key) => expected[key] === current[key]);
  };

  /** @param {GeneratedArtifactIntent} mutableIntent */
  const compactGeneratedArtifactSignature = (mutableIntent) => {
    const {
      zoom: _zoom,
      canvasPan: _canvasPan,
      generatedLegendPosition: _generatedLegendPosition,
      generatedDrawingId: _generatedDrawingId,
      generatedMultiRecordCanvas: _generatedMultiRecordCanvas,
      generatedCircularPlotTitlePosition: _generatedCircularPlotTitlePosition,
      ...ui
    } = mutableIntent.ui || {};
    return JSON.stringify({
      ui,
      featureEdits: {
        selectedFeatureRecordIdx: mutableIntent.features.selectedFeatureRecordIdx,
        featureColorOverrides: mutableIntent.features.featureColorOverrides,
        featureVisibilityManualRules: mutableIntent.features.featureVisibilityManualRules,
        featureOverrides: mutableIntent.features.featureOverrides,
        labelOverrideRows: mutableIntent.features.labelOverrideRows,
        labelTextBulkOverrides: mutableIntent.features.labelTextBulkOverrides
      },
      editor: {
        legend: mutableIntent.editorState.legend,
        featureStrokes: mutableIntent.editorState.featureStrokes,
        originalSvgStroke: mutableIntent.editorState.originalSvgStroke
      },
      orthogroupEdits: {
        selectedOrthogroupId: mutableIntent.orthogroupState.selectedOrthogroupId,
        selectedOrthogroupAlignmentFeature:
          mutableIntent.orthogroupState.selectedOrthogroupAlignmentFeature,
        orthogroupNameOverrides: mutableIntent.orthogroupState.orthogroupNameOverrides,
        orthogroupDescriptionOverrides:
          mutableIntent.orthogroupState.orthogroupDescriptionOverrides,
        orthogroupDormantOverrides: mutableIntent.orthogroupState.orthogroupDormantOverrides
      },
      alignmentState: mutableIntent.alignmentState,
      presentation: {
        resultPanelTab: mutableIntent.presentation.resultPanelTab
      }
    });
  };

  // The handle holds the edits of the drawing whose step or Generate captures
  // it (the shown one), and its restore installs them in that drawing.
  /** @param {D} drawing */
  const captureGeneratedArtifactHandle = (drawing) => {
    recordStructuralMetric('generatedArtifactFullSignatureCount', 0);
    recordStructuralMetric('generatedArtifactHeavyTraversalCount', 0);
    recordStructuralMetric('generatedArtifactMutableIntentSnapshotCount', 1);
    const ownerSet = captureGeneratedArtifactOwnerSet(drawing);
    const ui = typeof buildUiStateData === 'function'
      ? buildUiStateData(drawing, { includePreviewNavigation: true })
      : buildFallbackUiStateData(state, drawing);
    const features = {
      selectedFeatureRecordIdx: state.selectedFeatureRecordIdx.value,
      featureColorOverrides: captureFeatureFills(drawing.slices.paint),
      featureVisibilityManualRules: cloneFeatureVisibilityRules(
        VISIBILITY_RULES_SLICE.capture(drawing.slices.visibilityRules).featureVisibilityManualRules
      ),
      featureOverrides: FEATURE_EDITS_SLICE.capture(drawing.slices.featureEdits).featureOverrides,
      ...labelTextEditsData(drawing.slices.labelTables)
    };
    const paint = captureLegendPaint(drawing.slices.paint);
    /** @type {HandleEditorState} */
    const editorState = {
      legend: {
        entries: paint.legendEntries,
        orderEdited: paint.legendOrderEdited,
        deletedEntries: paint.deletedLegendEntries,
        dormantEntries: paint.dormantLegendEntries,
        originalOrder: [...state.originalLegendOrder.value],
        originalColors: { ...state.originalLegendColors.value },
        colorOverrides: paint.legendColorOverrides,
        strokeOverrides: paint.legendStrokeOverrides,
        addedCaptions: paint.addedLegendCaptions
      },
      featureStrokes: { overrides: paint.featureStrokeOverrides },
      originalSvgStroke: cloneJsonData(
        getRef(state.originalSvgStroke, null)
      ) || {
        color: null,
        width: null
      }
    };
    const orthogroupState = {
      selectedOrthogroupId: state.selectedOrthogroupId.value,
      selectedOrthogroupAlignmentFeature: state.selectedOrthogroupAlignmentFeature.value,
      ...buildGroupNameIntentData(drawing)
    };
    const mutableIntent = Object.freeze({
      ui,
      inputType: drawing.inputType.value,
      features,
      editorState,
      orthogroupState,
      alignmentState: Object.freeze({
        receipt: cloneJsonData(state.similarityAlignmentResetReceipt.value),
        plan: cloneJsonData(state.similarityAlignmentPlan.value),
        recordTranslations: cloneJsonData(state.linearRecordTranslations.value),
        recordOrientations: captureLinearRecordOrientations(drawing)
      }),
      presentation: Object.freeze({
        resultGenerationKey: state.resultGenerationKey.value,
        resultPanelTab: state.resultPanelTab.value,
        errorLog: cloneJsonData(state.errorLog.value),
        labelTextScopeDialog: cloneJsonData(state.labelTextScopeDialog),
        featureEditorStatus: getRef(state.featureEditorStatus, FEATURE_EDITOR_STATUS_IDLE),
        featureExtractionPending: Boolean(
          getRef(state.featureExtractionPending, false)
        )
      })
    });
    const runtimeState = generatedArtifactRuntimeOwner?.capture?.() || null;
    const compactSignature = compactGeneratedArtifactSignature(mutableIntent);
    const transportIdentity = currentArtifactMatchesIdentity(
      ownerSet,
      currentGeneratedArtifactIdentity
    ) ? currentGeneratedArtifactIdentity : null;
    return Object.freeze({
      kind: 'GeneratedArtifactHandle',
      drawingId: drawing.id,
      ownerSet,
      mutableIntent,
      runtimeState,
      transportIdentity,
      baseRetainedBytes: currentGeneratedArtifactRetainedBytes,
      fileIds: Object.freeze([...boundInputFileIds(inputBindingsOf(state))]),
      identity: Object.freeze({
        fingerprint: transportIdentity?.fingerprint || '',
        compactSignature
      }),
      retainedBytes: currentGeneratedArtifactRetainedBytes
        + Math.max(0, Number(runtimeState?.retainedBytes) || 0)
        + compactSignature.length * 2
    });
  };

  /**
   * The handle History stored and passes back: History's own type names the fields History reads; these are
   * the fields `captureGeneratedArtifactHandle` wrote beside them, as a restore reads them.
   * @typedef {Pick<HistoryArtifactHandle, 'retainedBytes' | 'fileIds' | 'identity'> & {
   *   kind?: unknown,
   *   drawingId?: DrawingId,
   *   ownerSet?: GeneratedArtifactOwnerSet | null,
   *   mutableIntent?: Partial<GeneratedArtifactIntent>,
   *   runtimeState?: { canonical?: { committedCanonicalSession?: AlignmentResetCanonical | null } | null } | null,
   *   transportIdentity?: HistorySnapshotTransportIdentity | null,
   *   baseRetainedBytes?: unknown
   * }} StoredGeneratedArtifactHandle
   */
  const restoreGeneratedArtifactHandle = async (
    /** @type {StoredGeneratedArtifactHandle | null | undefined} */
    handle,
    { clearFailedGeneratePresentation = false } = {}
  ) => {
    if (!handle || handle.kind !== 'GeneratedArtifactHandle' || !handle.drawingId) return false;
    const { drawingId } = handle;
    await validateSimilarityAlignmentResetReceipt(
      handle.ownerSet?.similarityAlignmentResetReceipt,
      handle.runtimeState?.canonical?.committedCanonicalSession
    );
    if (clearFailedGeneratePresentation && state.failedGeneratePreservedResult) {
      state.failedGeneratePreservedResult.value = false;
    }
    if (generatedArtifactRestoreDepth === 0) {
      restoreSemanticSuppressionBaseline = Boolean(state.semanticFileWatchersSuppressed.value);
      restoreTrustedStateBaseline = Boolean(state.trustedArtifactRestoreInProgress.value);
    }
    generatedArtifactRestoreDepth += 1;
    state.semanticFileWatchersSuppressed.value = true;
    state.trustedArtifactRestoreInProgress.value = true;
    try {
      closeTransientState(state);
      const mutableIntent = handle.mutableIntent || {};
      const ui = mutableIntent.ui || {};
      const drawing = state.drawingOf(drawingId);
      if (mutableIntent.inputType) INPUTS_SLICE.install(drawing.slices.inputs, { inputType: mutableIntent.inputType });
      await nextTick();

      state.skipCaptureBaseConfig.value = true;
      installGeneratedArtifactOwnerSet(handle.ownerSet, {
        drawing,
        selectedResultIndex: ui.selectedResultIndex
      });
      applyFeatureIntentData(state, drawing, mutableIntent.features || {});
      state.selectedOrthogroupId.value = String(mutableIntent.orthogroupState?.selectedOrthogroupId || '');
      state.selectedOrthogroupAlignmentFeature.value = String(mutableIntent.orthogroupState?.selectedOrthogroupAlignmentFeature || '');
      applyGroupNameIntentData(drawing, mutableIntent.orthogroupState);

      restoreHandleEditorState(drawing, mutableIntent.editorState, handle.ownerSet, { state, applyEditorStateData });
      const presentation = mutableIntent.presentation || {};
      setRef(state.resultGenerationKey, presentation.resultGenerationKey ?? 0);
      setRef(state.resultPanelTab, presentation.resultPanelTab || 'preview');
      setRef(state.errorLog, cloneJsonData(presentation.errorLog));
      Object.assign(state.labelTextScopeDialog, cloneJsonData(presentation.labelTextScopeDialog) || {});
      setRef(state.featureEditorStatus, presentation.featureEditorStatus ?? FEATURE_EDITOR_STATUS_IDLE);
      setRef(
        state.featureExtractionPending,
        Boolean(presentation.featureExtractionPending)
      );

      // A Generate step restores no Session-level value (R15-23).
      const boundedUi = withoutSessionUi(ui);
      [
        'generatedLegendPosition',
        'generatedDrawingId',
        'generatedMultiRecordCanvas',
        'generatedCircularPlotTitlePosition',
        'appliedPaletteName',
        'appliedPaletteColors',
        'pendingPaletteName',
        'pendingPaletteColors'
      ].forEach((key) => delete boundedUi[key]);
      if (typeof applyUiStateData === 'function') {
        applyUiStateData(drawing, boundedUi);
      } else {
        applyFallbackUiStateData(state, drawing, boundedUi);
      }
      await generatedArtifactRuntimeOwner?.restore?.(handle.runtimeState, { ui });
      currentGeneratedArtifactIdentity = handle.transportIdentity || null;
      currentGeneratedArtifactRetainedBytes = Number(handle.baseRetainedBytes) || 0;
      await nextTick();
      // The SVG watcher schedules its trusted mount work on a nested nextTick.
      await nextTick();
      return true;
    } finally {
      generatedArtifactRestoreDepth = Math.max(0, generatedArtifactRestoreDepth - 1);
      if (generatedArtifactRestoreDepth === 0) {
        state.trustedArtifactRestoreInProgress.value = restoreTrustedStateBaseline;
        state.semanticFileWatchersSuppressed.value = restoreSemanticSuppressionBaseline;
      }
    }
  };

  // The alignment plan, its Reset receipt, and record translations of
  // drawing `drawingId`; intents and checkpoints capture and restore them
  // together. They are artifact slot values, the drawing's own
  // (`readSlotValues`, OV-1195, OV-3532).
  /** @param {DrawingId} drawingId */
  const captureAlignmentState = (drawingId) => {
    const values = readSlotValues(drawingId, ARTIFACT_SLOT_ALIGNMENT_KEYS);
    return { receipt: values.similarityAlignmentResetReceipt, plan: values.similarityAlignmentPlan,
      recordTranslations: values.linearRecordTranslations ?? [] };
  };
  /** @param {AlignmentStateData | null | undefined} alignmentState @param {DrawingId} drawingId */
  const installAlignmentState = (alignmentState, drawingId) => writeArtifactValues(drawingId, {
    similarityAlignmentResetReceipt: cloneJsonData(alignmentState?.receipt) || null,
    similarityAlignmentPlan: cloneJsonData(alignmentState?.plan) || null,
    linearRecordTranslations: cloneJsonData(alignmentState?.recordTranslations) || []
  });

  /** @param {D} drawing */
  const buildGeneratedArtifactSnapshot = (drawing) => {
    const ui = typeof buildUiStateData === 'function'
      ? buildUiStateData(drawing, { includePreviewNavigation: false })
      : buildFallbackUiStateData(state, drawing);
    const features = typeof buildFeatureStateData === 'function'
      ? buildFeatureStateData(drawing)
      : buildFallbackFeatureStateData(state, drawing);
    const editorState = typeof buildEditorStateData === 'function'
      ? buildEditorStateData(drawing)
      : null;
    const orthogroupState = typeof buildOrthogroupStateData === 'function'
      ? buildOrthogroupStateData(drawing)
      : buildFallbackOrthogroupStateData(state, drawing);
    const results = logicalResultsOf(currentResults());
    const runState = typeof buildRunStateData === 'function'
      ? buildRunStateData()
      : {
          lastRunInfo: cloneJsonData(getRef(state.lastRunInfo, null)),
          pairwiseMatchFactors: clonePlainObject(state.pairwiseMatchFactors.value)
        };

    return { ui, results, features, editorState, orthogroupState, runState };
  };

  /**
   * @param {D} drawing
   * @param {ArtifactCheckpointData} snapshot
   */
  const applyArtifactDomains = (drawing, snapshot) => {
    const ui = snapshot?.ui || {};
    const { featureCatalog, catalogFeatureState, features } = checkpointCatalogFeatures(snapshot);
    if (typeof applyResultsData === 'function') {
      applyResultsData(snapshot?.results || [], ui);
    } else {
      applyFallbackResultsData(state, snapshot?.results || []);
      applyFallbackUiStateData(state, drawing, { selectedResultIndex: ui.selectedResultIndex });
    }

    if (typeof applyFeatureStateData === 'function') {
      applyFeatureStateData(drawing, features);
    } else {
      applyFallbackFeatureStateData(state, drawing, features);
    }

    if (typeof applyOrthogroupStateData === 'function') {
      applyOrthogroupStateData(drawing, snapshot?.orthogroupState || {}, { catalogFeatureState });
    } else {
      applyFallbackOrthogroupStateData(state, drawing, snapshot?.orthogroupState || {});
    }

    if (typeof applyEditorStateData === 'function' && snapshot.editorState) {
      // The checkpoint holds the editor state as captured: install a copy as
      // is, so a value such as the Result's named stroke color stays unchanged.
      applyEditorStateData(drawing, { ...cloneJsonData(snapshot.editorState), featureCatalog });
    }

    if (typeof applyRunStateData === 'function') {
      applyRunStateData(snapshot?.runState || {});
    } else {
      setRef(state.lastRunInfo, cloneJsonData(snapshot?.runState?.lastRunInfo) || null);
      setRef(state.pairwiseMatchFactors, clonePlainObject(snapshot?.runState?.pairwiseMatchFactors));
    }
  };

  // PD-OI-090: each drawing has its own History, so an intent and a checkpoint
  // hold one drawing: its settings and edits, the bindings of its slots
  // (`buildIntentFilesData`), and the shared selections; the Session-level
  // values are the router's project stream's (R15-23). Undo and Redo walk the
  // shown drawing's History and the project stream.
  /** @param {D} drawing */
  const buildDrawingConfig = (drawing) => (typeof buildConfigData === 'function'
    ? buildConfigData(drawing)
    : {
        form: drawing.form,
        adv: drawing.adv,
        linearComparisonPlan: cloneLinearComparisonPlanMetadata(drawing.linearComparisonPlan)
      });

  /** @param {DrawingId} drawingId */
  const isShown = (drawingId) => drawingId === state.activeDrawingId.value;
  // E1: the artifacts of the drawings not shown (the slot store). History
  // writes a hidden drawing's slot values (`writeArtifactValues`); the mode
  // transition and Session Load (with its rollback) use its other named
  // operations through the service's `artifactSlots`.
  const artifactSlots = createArtifactSlotStore({ changed: onArtifactSlotsChanged });
  // OV-1168, OV-1195: the artifact slot values in a drawing's intent (the
  // applied palette in `ui`, the alignment Reset receipt) are its own
  // artifact's: the displayed one's while it is shown, else the slot that
  // keeps it. A drawing with no slot has the empty slot's (null: it takes
  // the displayed palette when it is shown).
  /** @param {DrawingId} drawingId @param {readonly (keyof typeof ARTIFACT_SLOT_EMPTY)[]} keys */
  const readSlotValues = (drawingId, keys) => Object.fromEntries(keys.map((key) => [key, artifactSlots.readOfDrawing(
    drawingId, state.activeDrawingId.value,
    () => getRef(state[key], null), (slot) => slot.values[key]
  ) ?? null]));
  /**
   * Writes slot values of drawing `drawingId`: into the displayed artifact
   * while it is shown, else into its slot.
   * @param {DrawingId} drawingId
   * @param {Readonly<Partial<Record<keyof typeof ARTIFACT_SLOT_EMPTY, unknown>>>} values
   */
  const writeArtifactValues = (drawingId, values) => {
    if (isShown(drawingId)) {
      // In the order the values were given; each key names its slot key.
      Object.keys(values).forEach((name) => {
        const key = ARTIFACT_SLOT_KEYS.find((slotKey) => slotKey === name);
        if (key) setRef(state[key], values[key]);
      });
      return;
    }
    artifactSlots.writeValues(state.drawingOf(drawingId), values);
  };
  const losatEvidence = createLosatEvidenceAccess({
    shownDrawingId: () => state.activeDrawingId.value, artifactSlots, writeArtifactValues, drawingOf: state.drawingOf, registerFile,
    // readSlotValues fills every key it is given; its `any`-valued result is read as the seven LOSAT values here.
    readSlotValues: (drawingId, keys) => /** @type {LosatEvidence} */ (readSlotValues(drawingId, keys))
  });

  // Synchronous: History captures it without an await (OV-922).
  /** @param {DrawingId} drawingId */
  const buildHistoryIntent = (drawingId) => {
    const drawing = state.drawingOf(drawingId);
    const ui = typeof buildUiStateData === 'function'
      ? buildUiStateData(drawing, { includePreviewNavigation: false })
      : buildFallbackUiStateData(state, drawing);
    const uiIntent = buildUiIntentData({ ...ui, ...readSlotValues(drawingId, ARTIFACT_SLOT_PALETTE_KEYS) });
    uiIntent.selectedFeatureRecordIdx = state.selectedFeatureRecordIdx.value;
    // B17, D-15-50: the composition offsets of this drawing's Results.
    const compositionDeltas = captures.composition ? cloneJsonData(captures.composition(drawingId)) : null;
    if (compositionDeltas) uiIntent.compositionUserDeltas = compositionDeltas;

    return cloneJsonData({
      config: buildDrawingConfig(drawing),
      ui: uiIntent,
      features: buildFeatureIntentData({
        featureColorOverrides: captureFeatureFills(drawing.slices.paint),
        featureVisibilityManualRules: VISIBILITY_RULES_SLICE.capture(drawing.slices.visibilityRules).featureVisibilityManualRules,
        featureOverrides: FEATURE_EDITS_SLICE.capture(drawing.slices.featureEdits).featureOverrides,
        ...labelTextEditsData(drawing.slices.labelTables)
      }),
      editorState: editorIntentOf(captureLegendPaint(drawing.slices.paint)),
      groupNames: buildGroupNameIntentData(drawing),
      files: buildIntentFilesData(drawing),
      ...(drawing.mode === 'linear' ? { alignmentState: captureAlignmentState(drawingId) } : {}),
      orthogroupState: buildOrthogroupIntentData({
        selectedOrthogroupId: state.selectedOrthogroupId.value,
        selectedOrthogroupAlignmentFeature: state.selectedOrthogroupAlignmentFeature.value
      })
    });
  };

  const INTENT_DOMAINS = Object.freeze([
    'config', 'ui', 'features', 'editorState', 'groupNames', 'files', 'alignmentState', 'orthogroupState'
  ]);
  // The domains a step changed: the first key of each change path.
  /** @param {HistoryIntentContext} context */
  const intentDomains = (context) => {
    const changes = Array.isArray(context.changes) && context.changes.length > 0 ? context.changes : null;
    if (!changes) return new Set(INTENT_DOMAINS);
    /** @type {Set<string>} */
    const domains = new Set();
    changes.forEach((change) => {
      const path = Array.isArray(change?.path) ? change.path : [];
      if (path[0]) domains.add(String(path[0]));
    });
    return domains;
  };

  /**
   * @param {DrawingId} drawingId
   * @param {HistoryIntentData | null | undefined} intent
   * @param {HistoryIntentContext} [context]
   */
  const applyHistoryIntent = async (drawingId, intent, context = {}) => {
    if (!intent || typeof intent !== 'object') return;
    const drawing = state.drawingOf(drawingId);
    closeTransientState(state);

    const domains = intentDomains(context);
    // The alignment receipt is read against the committed Session of the
    // shown drawing's artifact before anything is applied.
    if (domains.has('alignmentState') && isShown(drawingId)) {
      const canonical = generatedArtifactRuntimeOwner?.capture?.()?.canonical?.committedCanonicalSession;
      await validateSimilarityAlignmentResetReceipt(intent.alignmentState?.receipt, canonical && {
        ...canonical,
        renderRequest: { ...canonical.renderRequest, layout: {
          ...canonical.renderRequest.layout, similarityAlignment: intent.alignmentState?.plan
        } }
      });
    }
    const retainedComparisonFiles = domains.has('config') && !domains.has('files')
      ? new Map(
          (Array.isArray(drawing.linearComparisonPlan?.edges)
            ? drawing.linearComparisonPlan.edges
            : []
          )
            // The name a loaded request stored for the file goes back with it (OV-3592).
            .map((edge) => /** @type {[string, { file: InputFileRef | null, loadedSourceName: unknown }]} */ ([
              String(edge?.id || ''), { file: edge?.file ?? null, loadedSourceName: edge?.loadedSourceName }
            ]))
            .filter(([edgeId]) => edgeId)
        )
      : null;
    const suppressRef = state.semanticFileWatchersSuppressed;
    const previousSuppressed = suppressRef.value;
    if (domains.has('files')) suppressRef.value = true;
    try {
      // A drawing that is not shown takes its slot values in its slot.
      const { appliedPaletteName, appliedPaletteColors, ...drawingUi } = intent.ui || {};
      const shown = isShown(drawingId);
      const ui = shown ? intent.ui || {} : drawingUi;
      if (domains.has('config')) {
        const config = intent.config;
        if (typeof applyConfigData === 'function' && config) {
          // The alignmentState domain below owns the plan and translations (OV-383).
          applyConfigData(drawing, config, { resolveTrackPlacements: false });
        } else if (config?.linearComparisonPlan) {
          installComparisonPlan(drawing, config.linearComparisonPlan);
        }
      }
      if (retainedComparisonFiles) {
        (drawing.linearComparisonPlan?.edges || []).forEach((edge) => {
          const edgeId = String(edge?.id || '');
          const retained = edgeId ? retainedComparisonFiles.get(edgeId) : undefined;
          if (retained) restoreComparisonEdgeFile(edge, retained.file, retained.loadedSourceName);
        });
      }

      if (domains.has('ui')) {
        if (typeof applyUiStateData === 'function') {
          // A null applied palette (a drawing that had no slot) keeps the displayed one, shown or not (L1).
          applyUiStateData(drawing, ui, {
            restorePreviewNavigation: false, artifact: shown && intent.ui?.appliedPaletteName != null
          });
        } else {
          applyFallbackUiStateData(state, drawing, ui);
        }
        if (!shown && intent.ui && Object.hasOwn(intent.ui, 'appliedPaletteName')) {
          writeArtifactValues(drawingId, { appliedPaletteName, appliedPaletteColors });
        }
        if (Object.hasOwn(ui, 'selectedFeatureRecordIdx')) {
          state.selectedFeatureRecordIdx.value = recordIndexOf(ui.selectedFeatureRecordIdx);
        }
      }

      if (domains.has('files')) {
        applyFilesData(drawing, intent.files || {}, registerFile);
      }
      if (domains.has('alignmentState')) installAlignmentState(intent.alignmentState, drawingId);
      if (domains.has('features')) applyFeatureIntentData(state, drawing, intent.features || {});
      if (domains.has('editorState')) applyEditorIntentData(drawing, intent.editorState || {});
      if (domains.has('groupNames')) applyGroupNameIntentData(drawing, intent.groupNames || {});
      if (domains.has('orthogroupState')) applyOrthogroupIntentData(state, intent.orthogroupState || {});
      await nextTick();
      // The mounted Result is the shown drawing's: a drawing that is not shown
      // takes the restored intent when it is shown again (D-15-51).
      if (afterApplyHistoryIntent && shown) {
        await afterApplyHistoryIntent(intent, { ...context, domains });
      }
    } finally {
      if (domains.has('files')) suppressRef.value = previousSuppressed;
    }
    if (domains.has('files') || domains.has('ui')) discoverDrawingRecords?.(drawing);
  };

  // A checkpoint holds the shown drawing's artifact with the drawing.
  /** @param {DrawingId} drawingId */
  const buildArtifactCheckpoint = (drawingId) => {
    const drawing = state.drawingOf(drawingId);
    const { editorState: captured, ...generated } = buildGeneratedArtifactSnapshot(drawing);
    const featureCatalog = captured ? captured.featureCatalog : null;
    const checkpoint = cloneJsonData({
      config: buildDrawingConfig(drawing),
      files: buildFilesData(drawing),
      ...(drawing.mode === 'linear' ? { alignmentState: captureAlignmentState(drawingId) } : {}),
      ...generated,
      features: checkpointFeatureCopy(generated.features, featureCatalog),
      ...(generated.ui ? { ui: withoutSessionUi(generated.ui) } : {}),
      ...(captured ? { editorState: withoutCatalog(captured) } : {})
    });
    checkpointFeatureCatalogs.set(checkpoint, featureCatalog);
    return checkpoint;
  };

  /**
   * @param {DrawingId} drawingId
   * @param {ArtifactCheckpointData | null | undefined} snapshot
   */
  const applyArtifactCheckpoint = async (drawingId, snapshot) => {
    if (!snapshot || typeof snapshot !== 'object') return;
    const drawing = state.drawingOf(drawingId);
    const suppressRef = state.semanticFileWatchersSuppressed;
    const previousSuppressed = suppressRef.value;
    suppressRef.value = true;
    try {
      closeTransientState(state);

      // A3 review M1: the checkpoint restores what its drawing owns (it holds
      // no Session-level value, R15-23); its input type is in its files.
      const ui = { ...(snapshot.ui || {}) };

      if (typeof applyConfigData === 'function' && snapshot.config) {
        applyConfigData(drawing, snapshot.config, { resolveTrackPlacements: false });
      } else if (snapshot.config?.linearComparisonPlan) {
        installComparisonPlan(drawing, snapshot.config.linearComparisonPlan);
      }

      if (typeof applyUiStateData === 'function') {
        applyUiStateData(drawing, ui, { restorePreviewNavigation: false });
      } else {
        applyFallbackUiStateData(state, drawing, ui);
      }
      await nextTick();

      applyFilesData(drawing, snapshot.files || {}, registerFile);
      if (Object.hasOwn(snapshot, 'alignmentState')) installAlignmentState(snapshot.alignmentState, drawingId);

      state.skipCaptureBaseConfig.value = true;
      state.skipExtractOnSvgChange.value = false;

      applyArtifactDomains(drawing, snapshot);

      await nextTick();
      await nextFrame();
      if (typeof applyUiStateData === 'function') {
        applyUiStateData(drawing, ui, { restorePreviewNavigation: false });
      } else {
        applyFallbackUiStateData(state, drawing, ui);
      }
    } finally {
      suppressRef.value = previousSuppressed;
    }
    discoverDrawingRecords?.(drawing);
  };

  const heldFigures = createHeldFigurePorts({
    captureArtifactSlot, paint: heldResultPaint
  });

  // The History ports of one drawing (`createHistoryRouter`'s managers).
  /** @param {DrawingId} drawingId */
  const drawingHistory = (drawingId) => ({
    heldFigures: heldFigures.of(drawingId),
    buildIntent: () => buildHistoryIntent(drawingId),
    /** @param {HistoryIntentData | null | undefined} intent @param {HistoryIntentContext} [context] */
    applyIntent: (intent, context) => applyHistoryIntent(drawingId, intent, context),
    buildCheckpoint: () => buildArtifactCheckpoint(drawingId),
    /** @param {ArtifactCheckpointData | null | undefined} snapshot */
    applyCheckpoint: (snapshot) => applyArtifactCheckpoint(drawingId, snapshot),
    // OV-110: the intent's composition offsets are keyed by Result identity.
    identityMapPath: COMPOSITION_INTENT_PATH,
    editedPartOf: editedIntentPartOf
  });

  // R15-23: the History ports of the Session-level values (the router's
  // project stream): the `ui` values no drawing owns and the drafts. They do
  // not depend on the drawing that `buildUiStateData` reads them with.
  const sessionHistory = () => ({
    buildIntent: () => {
      const drawing = state.drawingList()[0];
      const ui = /** @type {Record<string, unknown>} */ (typeof buildUiStateData === 'function'
        ? buildUiStateData(drawing, { includePreviewNavigation: false })
        : buildFallbackUiStateData(state, drawing));
      return cloneJsonData({
        ui: Object.fromEntries(SESSION_UI_KEYS.filter((key) => Object.hasOwn(ui, key)).map((key) => [key, ui[key]])),
        drafts: buildDraftIntentData(state)
      });
    },
    /** @param {{ ui?: SessionUiData, drafts?: DraftIntentData }} intent */
    applyIntent: async (intent) => {
      closeTransientState(state);
      if (typeof applySessionUiData === 'function') applySessionUiData(intent.ui || {});
      else applyFallbackSessionUiData(state, intent.ui || {});
      applyDraftIntentData(state, intent.drafts || {});
      await nextTick();
    }
  });

  return {
    captureGeneratedArtifactHandle,
    captureGeneratedArtifactOwnerSet,
    clearGeneratedArtifactIdentity,
    collectCurrentFileIds: () => boundInputFileIds(inputBindingsOf(state)),
    drawingHistory,
    sessionHistory,
    artifactSlots,
    captureArtifactSlot,
    installArtifactSlot,
    writeArtifactValues,
    installGeneratedArtifactOwnerSet,
    installRedrawnArtifact,
    displayedArtifactDrawing,
    registerCapture,
    restoreGeneratedArtifactHandle,
    setGeneratedArtifactIdentity,
    setGeneratedArtifactRuntimeOwner,
    losatEvidenceOf: losatEvidence.losatEvidenceOf,
    projectLosatEvidence: losatEvidence.projectLosatEvidence,
    losatClearOf: losatEvidence.losatClearOf,
    writeLosatClear: losatEvidence.writeLosatClear,
    editLosatRows: losatEvidence.editLosatRows,
    setAfterApplyHistoryIntent,
    setHeldFigureDisplay: heldFigures.setDisplay,
    /** @param {unknown} snapshot */
    snapshotSignature: (snapshot) => JSON.stringify(snapshot)
  };
};
