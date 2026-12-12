// @ts-check
/** @import { CommittedCanonicalSession } from '../services/session-request.js' */
/** @import { FeatureOverrideTableHelperPayload } from '../services/diagram-worker-protocol.js' */
/** @import { RulePreparation, RulePreparationOptions } from './rule-matching.js' */
/** @import { EditDefaultColorsPort, PreparedFileLegend, RevealSetting, RuleActionsPorts } from './feature-editor/rule-actions.js' */
/** @import { VisibilityActionsPorts } from './feature-editor/visibility-actions.js' */
/** @import { CancelMarqueePointerPort, ClearFeatureSelectionPort, CommitMarqueePointerPort, ConsumeSuppressNextClickPort, IsPreviewTransformActivePort, MarkPlainFeatureClickPort, MoveMarqueePointerPort, PrepareDrawnFeatureMatchesPort, SelectFeatureByClickPort, ShowElementSettings, ShownAxisRecordsPort, ShownLegendNamePort, StartMarqueePointerPort, SubscribePreviewTransformChangesPort } from './feature-editor/svg-actions.js' */
/** @import { FindLegendRowNamedPort, KeepBothNamesPort, LegendEntryNamePort, LegendRowIsNamedPort, LegendRowNamePort, ReadDrawnTracksPort, ReadUserDefaultColorPort, SetDefaultColorPort, WriteLegendRowColorPort } from './feature-editor/color-actions.js' */
/** @import { AskChoice, ShowNotice } from './app-messages.js' */
/** @import { CurrentResultsPort } from '../services/svg-result-ingestion.js' */
/** @import { DisplayedDrawnLabelVisibilityPort, ResultIdentityPort } from './feature-editor/label-actions.js' */
/** @import { RecordKeyedFeature } from '../services/feature-identity.js' */
/** @import { WebState } from '../state.js' */
import { createFeatureColorActions } from './feature-editor/color-actions.js';
import { createFeatureLabelActions } from './feature-editor/label-actions.js';
import { createLabelTableActions } from './feature-editor/label-table.js';
import { createFeatureRuleActions } from './feature-editor/rule-actions.js';
import { createFeatureSvgActions } from './feature-editor/svg-actions.js';
import { createFeatureVisibilityActions } from './feature-editor/visibility-actions.js';
import { createFeaturePlacementActions } from './feature-editor/placement-actions.js';
import { createFeatureEditTableActions } from './feature-editor/feature-edit-table.js';

/**
 * The reactions registered in `editorPorts` once their owner exists (the label
 * owner's, and the visibility owner's preparation); the owners created before
 * it call them through the bag only.
 * @typedef {RuleActionsPorts & VisibilityActionsPorts & {
 *   syncLabelEditor: (options?: Record<string, any>) => void,
 *   prepareDrawnFeatureMatches: PrepareDrawnFeatureMatchesPort
 * }} FeatureEditorPorts
 */

/**
 * @typedef {object} FeatureEditorOptions
 * @property {WebState} state The app state; this root passes it to the feature editor's owners.
 * @property {RulePreparation} rulePreparation
 * @property {(label: string, fn: () => any, options?: Record<string, any>) => any} runUndoable History's undoable step.
 * @property {(label: string, fn: () => any, options?: Record<string, any>) => any} runUndoableCheckpoint
 *   History's undoable step that stores a checkpoint of the Result.
 * @property {(close: () => unknown) => void} [closeAfterDialogChoice]
 *   Closes a choice dialog once the History step of its choice ends (D-12).
 * @property {() => ({ mode?: string, diagramOptions?: Record<string, any> } | null)} getCommittedRequest
 *   The committed canonical request (Python owns the option fields, R7).
 * @property {ReadDrawnTracksPort} readDrawnTracks
 * @property {() => CommittedCanonicalSession | null} [getCommittedSession] The committed canonical Session.
 * @property {((resourceId: string, kind: 'genbank' | 'fasta') => number | Promise<number>) | null} [readResourceRecordCount]
 *   Counts the records of a committed resource.
 * @property {((payload: FeatureOverrideTableHelperPayload) => Promise<{ result?: any }>) | null} [readFeatureOverrideTable]
 *   The diagram helper that reads a Feature Edits TSV (R7).
 * @property {(feature: RecordKeyedFeature) => boolean} isCurrentFeature Whether the feature belongs to the displayed Result.
 * @property {(callback?: () => void) => Promise<void>} nextTick Vue `nextTick`
 * @property {(intents: Record<string, any>[], options?: { previousFileIntents?: Record<string, any>[], isCurrent?: () => boolean }) => Promise<PreparedFileLegend | false>} prepareFileLegendEntries
 *   The Legend owner's preparation of the rows the rules draw.
 * @property {import('./feature-editor/rule-actions.js').MoveLegendRecordsPort} moveLegendRecords
 *   The Legend owner's move of a drawing's Legend records (Delete settings' take-back of rule rows).
 * @property {import('./candidate-render.js').ReadLegendRowColorsPort} readLegendRowColors
 *   The root's colors of a drawing's Legend rows as they show (OV-282), which the rule owner's commit owns rows by.
 * @property {ConsumeSuppressNextClickPort} consumeSuppressNextClick
 * @property {SelectFeatureByClickPort} selectFeatureByClick
 * @property {MarkPlainFeatureClickPort} markPlainFeatureClick
 * @property {ClearFeatureSelectionPort} clearFeatureSelection
 * @property {StartMarqueePointerPort} startMarqueePointer
 * @property {MoveMarqueePointerPort} moveMarqueePointer
 * @property {CommitMarqueePointerPort} commitMarqueePointer
 * @property {CancelMarqueePointerPort} cancelMarqueePointer
 * @property {((reason: string) => boolean) | null} [commitActiveResultEdit]
 *   The preview owner's commit of an edit to the displayed Result (R1, R13).
 * @property {CurrentResultsPort} currentResults
 *   The preview owner's reader of the Results with the displayed Result's edits written (R1, R13).
 * @property {ResultIdentityPort} getResultIdentity The preview owner's identity of a Result.
 * @property {DisplayedDrawnLabelVisibilityPort} displayedDrawnLabelVisibility
 *   The Result paint record's Label visibility On and Off the displayed Result was drawn with.
 * @property {(options: { domains: readonly string[] }) => boolean} showEditorIntent
 *   The root's port of the editor intent onto the displayed Result (R3, R13).
 * @property {(index: number) => any} selectResult The preview owner's selection of a Result.
 * @property {() => boolean} [isPatternEditAvailable] False while a Session import is pending.
 * @property {IsPreviewTransformActivePort} isPreviewTransformActive
 * @property {SubscribePreviewTransformChangesPort} subscribePreviewTransformChanges
 * @property {() => boolean} [previewPopupsHeld] The root's hold of the popups while a review hides them.
 * @property {ShownAxisRecordsPort} [shownAxisRecords]
 * @property {(options?: { recolor?: Record<string, any>, prepareRules?: boolean, legendRows?: import('./candidate-render.js').RuleLegendRows | null }) => boolean | Promise<boolean>} projectPaletteAndRules
 *   The root's projection of the palette and the rules (R3).
 * @property {() => any} projectFeatureEdits
 *   The root's projection of loaded feature edits onto the displayed Result (R3).
 * @property {RulePreparationOptions['evaluate']} evaluateLabelRules
 *   The root's Python evaluation of Label TSV rows against the displayed labels (R7).
 * @property {ReadUserDefaultColorPort} readUserDefaultColor
 * @property {SetDefaultColorPort} setDefaultColor
 * @property {EditDefaultColorsPort} editDefaultColors
 * @property {LegendRowIsNamedPort} [legendRowIsNamed]
 * @property {LegendRowNamePort} [legendRowName]
 * @property {FindLegendRowNamedPort} [findLegendRowNamed]
 * @property {KeepBothNamesPort} [keepBothNamesOf]
 * @property {LegendEntryNamePort} [legendEntryName]
 * @property {WriteLegendRowColorPort} writeLegendRowColor
 * @property {ShownLegendNamePort} [shownLegendName]
 * @property {AskChoice} askChoice The root's choice dialog.
 * @property {ShowNotice} showNotice The root's notice banner: a table import or export reports there.
 * @property {RevealSetting} revealSetting The root's way to bring a setting of the settings pane into view.
 * @property {ShowElementSettings} showElementSettings The pane's popup of the settings section of a drawn element.
 * @property {() => unknown} closeElementSettings The pane's closing of that popup.
 */

/** @param {FeatureEditorOptions} options */
export const createFeatureEditor = ({
  state,
  rulePreparation,
  // R13: History's undoable steps, the preview owner's commit and Result
  // selection, and the root's editor intent port arrive as ports.
  runUndoable,
  runUndoableCheckpoint,
  closeAfterDialogChoice,
  getCommittedRequest,
  readDrawnTracks,
  getCommittedSession = () => null,
  readResourceRecordCount = null,
  readFeatureOverrideTable = null,
  isCurrentFeature,
  nextTick,
  prepareFileLegendEntries,
  moveLegendRecords,
  readLegendRowColors,
  consumeSuppressNextClick, selectFeatureByClick, markPlainFeatureClick, clearFeatureSelection, startMarqueePointer, moveMarqueePointer, commitMarqueePointer, cancelMarqueePointer,
  commitActiveResultEdit = null,
  currentResults,
  getResultIdentity,
  displayedDrawnLabelVisibility,
  showEditorIntent,
  selectResult,
  isPatternEditAvailable = () => true,
  isPreviewTransformActive, subscribePreviewTransformChanges,
  previewPopupsHeld = () => false, shownAxisRecords = () => [],
  projectPaletteAndRules,
  projectFeatureEdits,
  evaluateLabelRules,
  readUserDefaultColor,
  setDefaultColor,
  editDefaultColors,
  legendRowIsNamed,
  legendRowName,
  findLegendRowNamed,
  keepBothNamesOf,
  legendEntryName,
  writeLegendRowColor,
  shownLegendName,
  askChoice,
  showNotice,
  revealSetting,
  showElementSettings,
  closeElementSettings
}) => {
  const { ref, computed, watch, reactive } = window.Vue;
  // R13: the label owner's reactions, registered once it exists; the owners
  // created before it call them through this object only.
  const editorPorts = /** @type {FeatureEditorPorts} */ ({});
  const ruleActions = createFeatureRuleActions({
    state, prepareFileLegendEntries, moveLegendRecords, readLegendRowColors, runUndoable, runUndoableCheckpoint, projectPaletteAndRules,
    isRuleInputCurrent: rulePreparation.isCurrent, snapshotRuleInputs: rulePreparation.snapshot, isRulePrepared: rulePreparation.isPrepared, prepareRuleCandidate: rulePreparation.prepareCandidate, synthesizeGroupRules: rulePreparation.synthesizeGroup, ports: editorPorts, editDefaultColors, getCommittedRequest, ref, computed, watch, isPatternEditAvailable, askChoice, showNotice, revealSetting
  });
  const { commitSpecificRules, countFeaturesMatchingRule, findExistingColorForCaption, findFeaturesWithSameDisplayedLabel, findFeaturesWithSameIndividualLabel, findFeaturesWithSameLegendItem,
    findMatchingRegexRule, getDisplayedFeatureLabel, effectiveLegendCaptions, getIndividualFeatureLabel, getFeatureQualifier, getLegendRowRules, otherLegendRowType, groupColorRules, reviseColorRules, runWithRuleMatches } = ruleActions;
  const featureSvgActions = createFeatureSvgActions({
    state,
    getFeatureColor: ruleActions.getFeatureColor,
    getEffectiveLegendCaption: ruleActions.getEffectiveLegendCaption,
    shownLegendName,
    // R13: the visibility owner prepares the matches the popup reads; it is
    // created after this owner, so the port registers in `editorPorts`.
    prepareDrawnFeatureMatches: (...args) => editorPorts.prepareDrawnFeatureMatches(...args),
    // OV-923: an unchanged Result keeps its label binding.
    onFeaturePopupOpened: () => editorPorts.syncLabelEditor({ reuseCurrentBinding: true }),
    consumeSuppressNextClick, selectFeatureByClick, markPlainFeatureClick, clearFeatureSelection, startMarqueePointer, moveMarqueePointer, commitMarqueePointer, cancelMarqueePointer,
    isPreviewTransformActive, subscribePreviewTransformChanges,
    previewPopupsHeld, shownAxisRecords,
    showElementSettings,
    closeElementSettings, getCommittedSession
  });
  const colorActions = createFeatureColorActions({
    state, showEditorIntent,
    commitSpecificRules, countFeaturesMatchingRule, findExistingColorForCaption, findFeaturesWithSameDisplayedLabel, findFeaturesWithSameIndividualLabel, findFeaturesWithSameLegendItem,
    findMatchingRegexRule, getDisplayedFeatureLabel, effectiveLegendCaptions, getIndividualFeatureLabel, getFeatureQualifier, getLegendRowRules, otherLegendRowType, groupColorRules, reviseColorRules, runWithRuleMatches,
    getFeatureElements: featureSvgActions.getFeatureElements,
    getFeatureFillElements: featureSvgActions.getFeatureFillElements,
    closeAfterDialogChoice,
    readUserDefaultColor,
    setDefaultColor,
    readDrawnTracks,
    legendRowIsNamed,
    legendRowName,
    findLegendRowNamed,
    keepBothNamesOf,
    legendEntryName,
    writeLegendRowColor,
    runUndoableCheckpoint
  });
  // The visibility owner comes before the label owner, which receives its
  // transition as a port: Show feature and label (Owner Q2) sets Feature
  // visibility through it.
  const visibilityActions = createFeatureVisibilityActions({
    state,
    showEditorIntent,
    ports: editorPorts,
    selectResult,
    prepareDrawnRuleMatches: rulePreparation.prepareDrawn,
    getCommittedRequest,
    showNotice
  });
  const labelActions = createFeatureLabelActions({
    state, commitActiveResultEdit, currentResults, getResultIdentity, computed, watch, nextTick, getCommittedRequest,
    setFeatureVisibility: visibilityActions.setFeatureVisibility,
    prepareDrawnFeatureMatches: visibilityActions.prepareDrawnFeatureMatches,
    displayedDrawnLabelVisibility
  });
  // Load and Export Label TSV; the label owner writes the label edits a load makes.
  const labelTableActions = createLabelTableActions({
    state, ref, computed, isRuleInputCurrent: rulePreparation.isCurrent, snapshotRuleInputs: rulePreparation.snapshot, evaluateLabelRules, showNotice,
    labelTargetsOf: labelActions.labelTargetsOf,
    applyLabelTable: labelActions.applyLabelTable, rememberLabelImportNotice: labelActions.rememberLabelImportNotice
  });
  editorPorts.prepareDrawnFeatureMatches = visibilityActions.prepareDrawnFeatureMatches;
  editorPorts.applyFeatureVisibilityToLabels = labelActions.applyFeatureVisibilityToLabels;
  editorPorts.requestAutomaticRerender = labelActions.requestAutomaticRerender;
  editorPorts.syncLabelEditor = labelActions.syncLabelEditor;
  // A loaded table shows on the displayed Result as a History apply does (R3):
  // the root's projection (`projectFeatureEdits`) projects it.
  const featureEditTableActions = createFeatureEditTableActions({
    state, ref, computed, getCommittedSession, readResourceRecordCount, readFeatureOverrideTable,
    projectFeatureEdits, showNotice
  });
  /** @param {Record<string, any>} feat
   *  @param {import('../utils/popup-bounds.js').PopupOrigin | null} [eventLike] */
  const openFeatureEditorForFeature = (feat, eventLike = null) => {
    return featureSvgActions.openFeatureEditorForFeature(feat, eventLike);
  };

  return {
    // O-2: the root asks Python for a Legend row a restore returns that the displayed Result's bytes lack.
    requestAutomaticRerender: labelActions.requestAutomaticRerender,
    // D-36: the root says when a shown rerender drew the current paint; History reads and restores it (D-174).
    redrawShown: labelActions.redrawShown,
    isRedrawOwed: labelActions.isRedrawOwed,
    // OV-2412: a Restore reads Python's Legend row facts once the committed Results carry those of the drawing's edits.
    whenLegendFactsDrawn: labelActions.whenLegendFactsDrawn,
    startLegendFactsDraw: labelActions.startLegendFactsDraw,
    redrawRestored: labelActions.redrawRestored,
    specificRulePattern: ruleActions.specificRulePattern,
    specificRulePatternDraft: ruleActions.specificRulePatternDraft,
    specificRulePatternFieldId: ruleActions.specificRulePatternFieldId,
    editSpecificRulePattern: ruleActions.editSpecificRulePattern,
    retrySpecificRulePattern: ruleActions.retrySpecificRulePattern,
    revertSpecificRulePattern: ruleActions.revertSpecificRulePattern,
    suspendSpecificRulePatternDrafts: ruleActions.suspendSpecificRulePatternDrafts,
    clearSpecificRulePatternDrafts: ruleActions.clearSpecificRulePatternDrafts,
    captureSpecificRulePatternDrafts: ruleActions.captureSpecificRulePatternDrafts,
    restoreSpecificRulePatternDrafts: ruleActions.restoreSpecificRulePatternDrafts,
    placementActions: createFeaturePlacementActions({ state, runUndoable, getCommittedRequest, isCurrentFeature, reactive, nextTick }),
    canRetrySpecificRuleFailure: ruleActions.canRetrySpecificRuleFailure,
    canEditSpecificRuleFailure: ruleActions.canEditSpecificRuleFailure,
    retrySpecificRuleFailure: ruleActions.retrySpecificRuleFailure,
    editSpecificRuleFailure: ruleActions.editSpecificRuleFailure,
    addCustomColor: ruleActions.addCustomColor,
    addPriorityRule: ruleActions.addPriorityRule,
    setLabelFilterMode: ruleActions.setLabelFilterMode,
    setBlacklistText: ruleActions.setBlacklistText,
    addWhitelistRule: ruleActions.addWhitelistRule,
    setWhitelistRuleField: ruleActions.setWhitelistRuleField,
    removeWhitelistRule: ruleActions.removeWhitelistRule,
    removePriorityRule: ruleActions.removePriorityRule,
    addFeature: ruleActions.addFeature,
    removeFeature: ruleActions.removeFeature,
    getFeatureShape: ruleActions.getFeatureShape,
    setFeatureShape: ruleActions.setFeatureShape,
    addSpecificRule: ruleActions.addSpecificRule, commitSpecificRules,
    ruleWritePending: ruleActions.ruleWritePending,
    importSpecificRules: ruleActions.importSpecificRules,
    removeImportedSpecificRules: ruleActions.removeImportedSpecificRules,
    takeBackRuleRows: ruleActions.takeBackRuleRows,
    followRestoredSpecificRules: ruleActions.followRestoredRules,
    applySpecificRulePreset: ruleActions.applySpecificRulePreset,
    clearAllSpecificRules: ruleActions.clearAllSpecificRules,
    downloadSpecificRulesTsv: ruleActions.downloadSpecificRulesTsv,
    moveSpecificRuleDown: ruleActions.moveSpecificRuleDown,
    moveSpecificRuleUp: ruleActions.moveSpecificRuleUp,
    removeSpecificRule: ruleActions.removeSpecificRule,
    setSpecificRuleField: ruleActions.setSpecificRuleField,
    getFeatureColor: ruleActions.getFeatureColor,
    getFeatureColorValue: ruleActions.getFeatureColorValue,
    addFeatureVisibilityRule: visibilityActions.addFeatureVisibilityRule,
    downloadFeatureVisibilityRulesTsv: visibilityActions.downloadFeatureVisibilityRulesTsv,
    featureVisibilityQualifierSuggestions: visibilityActions.featureVisibilityQualifierSuggestions,
    featureVisibilityRuleDetail: visibilityActions.featureVisibilityRuleDetail,
    projectFeatureVisibility: visibilityActions.projectFeatureVisibility,
    handleFeatureVisibilityScopeChoice: visibilityActions.handleFeatureVisibilityScopeChoice,
    moveFeatureVisibilityRuleDown: visibilityActions.moveFeatureVisibilityRuleDown,
    moveFeatureVisibilityRuleUp: visibilityActions.moveFeatureVisibilityRuleUp,
    removeFeatureVisibilityRule: visibilityActions.removeFeatureVisibilityRule,
    setFeatureVisibility: visibilityActions.setFeatureVisibility,
    setSelectedFeaturesVisibility: visibilityActions.setSelectedFeaturesVisibility,
    buildSelectedFeaturesVisibilityCommand: visibilityActions.buildSelectedFeaturesVisibilityCommand,
    setFeatureVisibilityRuleField: visibilityActions.setFeatureVisibilityRuleField,
    updateClickedFeatureVisibility: visibilityActions.updateClickedFeatureVisibility,
    requestFeatureColorChange: colorActions.requestFeatureColorChange,
    setFeatureColorValue: colorActions.setFeatureColorValue,
    updateClickedFeatureColor: colorActions.updateClickedFeatureColor,
    cancelFeatureStyleScope: colorActions.cancelFeatureStyleScope,
    cancelLegendRename: colorActions.cancelLegendRename,
    cancelResetColor: colorActions.cancelResetColor,
    handleColorScopeChoice: colorActions.handleColorScopeChoice,
    handleFeatureStyleScopeChoice: colorActions.handleFeatureStyleScopeChoice,
    handleLegendNameCommit: colorActions.handleLegendNameCommit,
    handleLegendRenameChoice: colorActions.handleLegendRenameChoice,
    joinLegendGroup: colorActions.joinLegendGroup,
    renameLegendEntry: colorActions.renameLegendEntry,
    handleResetColorChoice: colorActions.handleResetColorChoice,
    resetClickedFeatureFillColor: colorActions.resetClickedFeatureFillColor,
    getFeatureStrokeColorValue: colorActions.getFeatureStrokeColorValue,
    setClickedFeatureStrokeColorValue: colorActions.setClickedFeatureStrokeColorValue,
    setClickedFeatureStrokeWidthValue: colorActions.setClickedFeatureStrokeWidthValue,
    updateClickedFeatureStroke: colorActions.updateClickedFeatureStroke,
    resetClickedFeatureStroke: colorActions.resetClickedFeatureStroke,
    applyColorToSelectedFeatures: colorActions.applyColorToSelectedFeatures,
    applyStrokeToSelectedFeatures: colorActions.applyStrokeToSelectedFeatures,
    setFeatureColor: colorActions.setFeatureColor,
    legendRowDefaultColorType: colorActions.legendRowDefaultColorType,
    preparedLegendRowDefaultColorType: colorActions.preparedLegendRowDefaultColorType,
    setLegendRowDefaultColor: colorActions.setLegendRowDefaultColor,
    attachSvgFeatureHandlers: featureSvgActions.attachSvgFeatureHandlers,
    preparePairwiseInteractionAffordances:
      featureSvgActions.preparePairwiseInteractionAffordances,
    preparePreviewItemAffordances: featureSvgActions.preparePreviewItemAffordances,
    openPreviewItemPopup: featureSvgActions.openPreviewItemPopup,
    // The legend-entry popup's feature count: the features a Legend row colors.
    /** @param {string} caption */
    countLegendCaptionFeatures: (caption) => findFeaturesWithSameLegendItem({ svg_id: null }, caption).length,
    previewAlignmentCandidate: featureSvgActions.previewAlignmentCandidate,
    clearAlignmentCandidatePreview: featureSvgActions.clearAlignmentCandidatePreview,
    showAlignmentOverlay: featureSvgActions.showAlignmentOverlay,
    clearAlignmentOverlay: featureSvgActions.clearAlignmentOverlay,
    markSelectedPairwiseMatch: featureSvgActions.markSelectedPairwiseMatch,
    showFeaturePopupAtFeature: featureSvgActions.showFeaturePopupAtFeature,
    dispose: featureSvgActions.dispose,
    openFeatureEditorForFeature,
    getEditableLabelByFeatureId: labelActions.getEditableLabelByFeatureId,
    syncLabelEditor: labelActions.syncLabelEditor,
    // R13: label owner ports the root hands Generate and the watchers.
    closeLabelTextScopeDialog: labelActions.closeLabelTextScopeDialog,
    closeHiddenLabelTextDialog: labelActions.closeHiddenLabelTextDialog,
    clearLabelBuildNotices: labelActions.clearLabelBuildNotices,
    ...featureEditTableActions,
    downloadLabelOverrideTable: labelTableActions.downloadLabelOverrideTable,
    loadLabelOverrideTable: labelTableActions.loadLabelOverrideTable,
    canRetryLabelImportFailure: labelTableActions.canRetryLabelImportFailure,
    retryLabelImportFailure: labelTableActions.retryLabelImportFailure,
    editLabelImportFailure: labelTableActions.editLabelImportFailure,
    updateClickedFeatureLabelText: labelActions.updateClickedFeatureLabelText,
    handleLabelTextScopeChoice: labelActions.handleLabelTextScopeChoice,
    handleHiddenLabelTextChoice: labelActions.handleHiddenLabelTextChoice,
    handleLabelOnChoice: labelActions.handleLabelOnChoice,
    clickedFeatureLabelHint: labelActions.clickedFeatureLabelHint,
    hiddenLabelTextMessage: labelActions.hiddenLabelTextMessage,
    requestLabelTextChangeByFeatureId: labelActions.requestLabelTextChangeByFeatureId,
    requestLabelTextChangeByKey: labelActions.requestLabelTextChangeByKey,
    reconcileLabelOverrides: labelActions.reconcileLabelOverrides,
    resetAllLabelTextOverrides: labelActions.resetAllLabelTextOverrides
  };
};
