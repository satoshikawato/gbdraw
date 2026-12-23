// @ts-check
/** @import { DrawingState, WebState } from '../state.js' */
/** @import { MountedResultContext, MountedResultContextOptions } from './preview-runtime.js' */
/** @import { RulePreparation, RulePreparationOptions } from './rule-matching.js' */
/** @import { UserFacingError } from '../utils/error-normalization.js' */
import { diagnosticError, normalizeUserFacingError } from '../utils/error-normalization.js';
import {
  importPriorityRows,
  isCardRow,
  markedRows,
  parseBlacklistWords,
  parseColorTable,
  parsePriorityRules,
  parseWhitelistRules,
  removeImportedPriorityRows,
  withImportedBlacklistWords,
  withoutImportedBlacklistWords,
  withoutImportedRows
} from '../services/file-imports.js';
import { cloneJsonData } from '../services/json-clone.js';
import { endStaleRetryCopies, holdFileCopy, readFileText } from '../services/file-content-cache.js';
import { isCommittedSvgResultMounted } from '../services/svg-result-ingestion.js';
import {
  replacePriorityRules, replaceWhitelistRules, setBlacklistText
} from '../services/drawing/label-tables.js';
import { bindInputFile } from '../services/drawing/inputs.js';
/** @import { FileImportCard } from '../services/file-imports.js' */
/** @import { InputFileCandidate, InputFileRef, InputFileStore } from '../services/history-files.js' */

/**
 * The auxiliary file imports still applying (OV-1193). The file watchers
 * track them; Save and Load read whether one is pending, and Generate waits
 * for them. The composition root creates it before all of them.
 * @typedef {object} AuxiliaryFileImports
 * @property {(file: InputFileRef, pending: Promise<boolean>) => void} track Holds the import of the card's bound file until it settles.
 * @property {(file: InputFileCandidate) => Promise<boolean> | undefined} wait The import of `file` (the File the card's
 *   input chose, or the ref it removed), or its removal (OV-1280), while it applies.
 * @property {() => boolean} isPending
 * @property {() => Promise<void>} settle Waits until no import is pending, including one that starts meanwhile.
 */

/**
 * @param {<T extends object>(target: T) => T} reactive Vue `reactive`, so the readers' computeds follow the imports.
 * @param {Pick<InputFileStore, 'registerFile'>} store The input file store; an import is held by its file's ref.
 * @returns {AuxiliaryFileImports}
 */
export const createAuxiliaryFileImports = (reactive, store) => {
  /** @type {Map<InputFileRef, Promise<boolean>>} */
  const pending = reactive(new Map());
  return {
    track: (file, promise) => {
      pending.set(file, promise);
      void promise.finally(() => {
        if (pending.get(file) === promise) pending.delete(file);
      });
    },
    wait: (file) => {
      const ref = store.registerFile(file);
      return ref ? pending.get(ref) : undefined;
    },
    isPending: () => pending.size > 0,
    settle: async () => {
      while (pending.size > 0) await Promise.allSettled([...pending.values()]);
    }
  };
};

/**
 * The members of the preview owner's runtime (app/preview-runtime.js) that the
 * mounted-Result watcher reads.
 * @typedef {object} WatchersPreviewRuntime
 * @property {() => void} clearActiveRuntime
 * @property {(options: MountedResultContextOptions) => MountedResultContext} createMountedResultContext
 * @property {(context: MountedResultContext) => Promise<unknown>} bindMountedResult
 */

/**
 * @typedef {object} WatchersOptions
 * @property {Pick<WebState, 'activeDrawing' | 'autoLabelReflowEnabled' | 'clickedPairwiseMatch' | 'drawingList' |
 *   'drawingTabs' | 'errorLog' | 'featureCatalog' | 'featurePanelTab' | 'inputFiles' | 'isFeatureDrawerMounted' |
 *   'labelReflowForceRequestSeq' | 'labelReflowRequestSeq' | 'labelSearch' | 'layoutRepositionMode' |
 *   'linearReorderNotice' | 'orthogroupSearch' | 'results' | 'selectedFeatureRecordIdx' |
 *   'selectedOrthogroupAlignmentFeature' | 'selectedOrthogroupId' | 'selectedResultIndex' |
 *   'semanticFileWatchersSuppressed' | 'sessionOperationAvailability' | 'skipCaptureBaseConfig' |
 *   'skipExtractOnSvgChange' | 'svgContainer' | 'svgContent' |
 *   'trustedArtifactRestoreInProgress'>} state App state (state.js): the members the watchers read.
 * @property {RulePreparation['isCurrent']} isRuleInputCurrent
 *   Whether a snapshot of the rule inputs is still the current inputs (the rule preparation's reader).
 * @property {RulePreparation['snapshot']} snapshotRuleInputs
 *   The rule inputs now (the rule preparation's reader).
 * @property {AuxiliaryFileImports['track']} trackAuxiliaryFileImport Holds an import until it settles (`createAuxiliaryFileImports`).
 * @property {<T>(value: T) => { value: T }} ref Vue `ref`.
 * @property {<T>(getter: () => T) => { readonly value: T }} computed Vue `computed`.
 * @property {(
 *   source: unknown,
 *   callback: (value: unknown, previous: unknown) => unknown,
 *   options?: { flush?: 'pre' | 'post' | 'sync' }
 * ) => unknown} watch Vue `watch`.
 * @property {(callback?: () => void) => Promise<void>} nextTick Vue `nextTick`.
 * @property {(callback: () => unknown) => void} onMounted Vue `onMounted`.
 * @property {{ refreshLegendDragAffordances: () => void }} legendActions
 *   The Legend owner's reaction to a rebuilt Legend.
 * @property {{
 *   syncLabelEditor: (options?: { reuseCurrentBinding?: boolean }) => void,
 *   importSpecificRules: (text: string, options?: { drawing?: DrawingState, isCurrent?: () => boolean }) => Promise<number | false>,
 *   removeImportedSpecificRules: (drawing: DrawingState) => Promise<unknown>
 * }} featureActions The feature editor's label reaction and the rule owner's import of a rules TSV and its Remove.
 * @property {RulePreparationOptions['evaluate']} evaluateRules Python's rule evaluation (R7), which decides the
 *   keyword regexes of a Whitelist file at its import.
 * @property {{ refreshDiagramDragAffordances: () => void }} legendLayout
 *   The Legend layout owner's drag affordances.
 * @property {{
 *   importDefaultColors: (drawing: DrawingState, colors: Record<string, string>) => void,
 *   removeImportedDefaultColors: (drawing: DrawingState) => void
 * }} resultsManager The Results owner's Default colors file's colors and their Remove (OV-1280).
 * @property {(() => Promise<unknown>) | null} [runLabelReflow] Generate's label reflow.
 * @property {() => void} [resetPreviewViewport] The preview owner's viewport reset.
 * @property {() => void} resetRightDrawer The right drawer owner's reset.
 * @property {() => void} closeLabelTextScopeDialog The label owner's port (app/feature-editor/label-actions.js).
 * @property {() => void} closeHiddenLabelTextDialog The label owner's port: closes the Label Not Shown dialog as Cancel.
 * @property {(options?: { rerender?: boolean }) => void} clearLabelBuildNotices The label owner's port.
 * @property {WatchersPreviewRuntime} previewRuntime The preview owner's mounted-Result binding.
 * @property {(() => Promise<unknown>) | null} [preparePaletteDefinitions] The palette loader's load of the browser palette definitions.
 */

/**
 * @typedef {object} AuxiliaryImportFailure
 * @property {UserFacingError | null} error the error the failure showed
 * @property {FileImportCard} key
 * @property {DrawingState} drawing the drawing whose card failed
 * @property {InputFileRef | null} selection the card's file when it failed
 * @property {ReturnType<RulePreparation['snapshot']> | null} snapshot the rule inputs a Specific rules failure was found on
 * @property {() => Promise<boolean> | false} retry
 * @property {() => void} releaseCopy ends the failure's use of its file's copy (PD-OI-121)
 */

/**
 * The card failures with `failure` as `drawing`'s, and without those of drawings a Load or History restore
 * replaced. A failure dropped here ends its use of its file's copy.
 * @param {Readonly<Record<string, AuxiliaryImportFailure>>} failures
 * @param {DrawingState | null} drawing null when only the replaced drawings' failures go
 * @param {AuxiliaryImportFailure | null} failure
 * @param {readonly DrawingState[]} drawings The drawings now.
 * @returns {Readonly<Record<string, AuxiliaryImportFailure>>}
 */
const withImportFailure = (failures, drawing, failure, drawings) => {
  const kept = Object.entries(failures).filter(([id, held]) => id !== drawing?.id && drawings.includes(held.drawing));
  for (const held of Object.values(failures)) if (held !== failure && !kept.some(([, other]) => other === held)) held.releaseCopy();
  return Object.freeze(Object.fromEntries(failure && drawing ? [...kept, [drawing.id, failure]] : kept));
};

/**
 * Applies the text of an auxiliary file to the drawing it was chosen in;
 * false rejects the file.
 * @callback FileImportApply
 * @param {DrawingState} drawing
 * @param {string} text
 * @param {() => boolean} isCurrent
 * @returns {unknown}
 */

/**
 * Shows Python's refusal of an auxiliary file (an `evaluateRules` error)
 * while the file's import is still current; false rejects the file.
 * @param {WebState['errorLog']} errorLog
 * @param {() => boolean} isCurrent
 * @param {Parameters<typeof normalizeUserFacingError>[0]} error
 * @returns {false}
 */
const refuseImport = (errorLog, isCurrent, error) => {
  if (isCurrent()) errorLog.value = normalizeUserFacingError(error, { operation: 'evaluateRules', stage: 'rule-validation' });
  return false;
};

/**
 * The import of a parsed table, as its slice writer takes it; a parse error
 * rejects the file. With `check` (Python's check of the parsed table), the
 * write waits for it, and a refusal rejects the file with Python's error.
 * @param {WebState['errorLog']} errorLog
 */
const tableImports = (errorLog) =>
  /**
   * @template T
   * @param {(text: string) => T} parse
   * @param {(drawing: DrawingState, table: T) => void} write
   * @param {((table: T) => Promise<unknown>) | null} [check]
   * @returns {FileImportApply}
   */
  (parse, write, check = null) => (drawing, text, isCurrent) => {
    /** @type {T} */
    let table;
    try {
      table = parse(text);
      if (!check) return write(drawing, table);
    } catch (e) {
      errorLog.value = normalizeUserFacingError(e, { stage: 'request-validation' });
      return false;
    }
    return check(table).then(() => (isCurrent() ? write(drawing, table) : false), (e) => refuseImport(errorLog, isCurrent, e));
  };

/** @param {WatchersOptions} options */
export const setupWatchers = ({
  state,
  isRuleInputCurrent, snapshotRuleInputs,
  trackAuxiliaryFileImport,
  ref, computed, watch,
  nextTick,
  onMounted,
  legendActions,
  featureActions,
  evaluateRules,
  legendLayout,
  resultsManager,
  runLabelReflow,
  resetPreviewViewport,
  resetRightDrawer,
  // R13: the label owner's ports (app/feature-editor/label-actions.js).
  closeLabelTextScopeDialog,
  closeHiddenLabelTextDialog,
  clearLabelBuildNotices,
  previewRuntime,
  preparePaletteDefinitions = null
}) => {
  const {
    layoutRepositionMode,
    results,
    svgContent,
    selectedResultIndex,
    skipCaptureBaseConfig,
    skipExtractOnSvgChange,
    trustedArtifactRestoreInProgress,
    svgContainer,
    selectedFeatureRecordIdx,
    featurePanelTab,
    labelSearch,
    selectedOrthogroupAlignmentFeature,
    selectedOrthogroupId,
    orthogroupSearch,
    isFeatureDrawerMounted,
    clickedPairwiseMatch,
    semanticFileWatchersSuppressed,
    linearReorderNotice,
    autoLabelReflowEnabled,
    labelReflowRequestSeq,
    labelReflowForceRequestSeq,
    errorLog
  } = state;

  const { refreshLegendDragAffordances } = legendActions;

  const { syncLabelEditor } = featureActions;
  const { refreshDiagramDragAffordances } = legendLayout;

  watch(
    () => layoutRepositionMode.value,
    () => {
      nextTick(() => {
        refreshLegendDragAffordances();
        refreshDiagramDragAffordances();
      });
    }
  );

  // Batch Result and template-ref changes after the replacement root is mounted.
  watch([svgContent, svgContainer, () => results.value[selectedResultIndex.value]], () => {
    const isIncrementalEdit = Boolean(skipCaptureBaseConfig.value);
    skipCaptureBaseConfig.value = false;

    nextTick(async () => {
      const root = svgContainer.value?.querySelector('svg') || null;
      if (!root) {
        previewRuntime.clearActiveRuntime();
        return;
      }
      const resultIndex = Number(selectedResultIndex.value) || 0;
      const result = results.value[resultIndex] || null;
      try {
        const context = previewRuntime.createMountedResultContext({
          root,
          result,
          resultIndex,
          catalogState: state.featureCatalog.value,
          bindingOptions: {
            isIncrementalEdit,
            skipLegendExtraction: Boolean(skipExtractOnSvgChange.value),
            trustedRestore: Boolean(trustedArtifactRestoreInProgress.value)
          }
        });
        await previewRuntime.bindMountedResult(context);
      } catch (error) {
        if ([
          'PREVIEW_BIND_STALE',
          'PREVIEW_BIND_SUPERSEDED',
          'PREVIEW_ROOT_MISMATCH'
        ].includes(error?.code)) return;
        errorLog.value = normalizeUserFacingError(error, { operation: 'generate', stage: 'result-admission' });
      }
    });
  }, { flush: 'post' });

  // Persisting the current live DOM changes Result text but deliberately leaves the
  // mounted root in place. Consume the old remount-only flags at that boundary.
  watch(
    () => results.value[selectedResultIndex.value]?.content,
    () => {
      const result = results.value[selectedResultIndex.value];
      if (!isCommittedSvgResultMounted(result)) return;
      skipCaptureBaseConfig.value = false;
    }
  );

  watch(
    () => labelReflowRequestSeq.value,
    async (nextSeq, prevSeq) => {
      if (nextSeq === prevSeq) return;
      if (!autoLabelReflowEnabled.value) return;
      if (typeof runLabelReflow !== 'function') return;
      await runLabelReflow();
    }
  );

  watch(
    () => labelReflowForceRequestSeq.value,
    async (nextSeq, prevSeq) => {
      if (nextSeq === prevSeq) return;
      if (typeof runLabelReflow !== 'function') return;
      await runLabelReflow();
    }
  );

  // E1: the transient UI of the departing mode. The mode transition in the
  // composition root calls it after it installed the arriving mode's artifact
  // (R10); durable label and visibility intent stays (R2).
  const resetModeTransientUi = () => {
    if (typeof resetPreviewViewport === 'function') resetPreviewViewport();
    selectedFeatureRecordIdx.value = 0;
    selectedOrthogroupAlignmentFeature.value = '';
    selectedOrthogroupId.value = '';
    orthogroupSearch.value = '';
    clearLabelBuildNotices();
    labelSearch.value = '';
    featurePanelTab.value = 'colors';
    clickedPairwiseMatch.value = null;
    closeLabelTextScopeDialog();
    closeHiddenLabelTextDialog();
    resetRightDrawer();
    linearReorderNotice.value = '';
  };

  // A card's failed import, with Retry, is the card state of the drawing whose
  // card it was chosen in (D-15-126): its message shows while that drawing is
  // shown and on no other drawing, and Retry is that drawing's step (R16-4).
  // One failure per drawing ID. A Load or History restore builds new drawing
  // objects, so a failure of a replaced drawing is never shown again.
  const auxiliaryImportFailures = ref(/** @type {Readonly<Record<string, AuxiliaryImportFailure>>} */ ({}));
  /** @param {DrawingState} drawing */
  const auxiliaryImportFailureOf = (drawing) => {
    const failure = auxiliaryImportFailures.value[drawing.id];
    return failure !== undefined && failure.drawing === drawing ? failure : null;
  };
  /** @param {DrawingState} drawing @param {AuxiliaryImportFailure | null} failure */
  const setAuxiliaryImportFailure = (drawing, failure) => {
    auxiliaryImportFailures.value = withImportFailure(auxiliaryImportFailures.value, drawing, failure, state.drawingList());
  };
  // A Load or History restore replaces drawings, and a shown error is cleared or replaced: the failures whose
  // Retry can no longer be offered end then, with the copies they keep. Every write of the drawing store writes
  // new tabs, and a switch of the shown drawing writes none.
  watch([() => state.drawingTabs.value, () => errorLog.value], () => {
    const drawings = state.drawingList();
    auxiliaryImportFailures.value = withImportFailure(auxiliaryImportFailures.value, null, null, drawings);
    endStaleRetryCopies(errorLog.value, drawings);
  });
  /** @param {DrawingState} drawing */
  const retryableAuxiliaryImportFailure = (drawing) => {
    const failure = auxiliaryImportFailureOf(drawing);
    return failure
      && errorLog.value === failure.error
      && drawing.files[failure.key] === failure.selection
      && (!failure.snapshot || isRuleInputCurrent(failure.snapshot))
      ? failure : null;
  };
  const canRetryAuxiliaryImportFailure = computed(() => {
    const drawing = state.activeDrawing();
    return retryableAuxiliaryImportFailure(drawing) !== null;
  });
  const retryAuxiliaryImportFailure = () => {
    const busy = state.sessionOperationAvailability();
    if (busy) return busy;
    const drawing = state.activeDrawing();
    const failure = retryableAuxiliaryImportFailure(drawing);
    return failure ? failure.retry() : false;
  };
  /**
   * The shown drawing changes. The departing drawing keeps its card failure
   * while its message was still shown (a dismissed or replaced message ends
   * it); the arriving drawing's failure, while its card still holds the failed
   * selection, is the message the switch shows again.
   * @param {DrawingState} departing
   * @param {DrawingState} arriving
   * @returns {UserFacingError | null} the arriving drawing's card failure error, or null
   */
  const auxiliaryImportFailureOnArrival = (departing, arriving) => {
    const left = auxiliaryImportFailureOf(departing);
    if (left && errorLog.value !== left.error) setAuxiliaryImportFailure(departing, null);
    const waiting = auxiliaryImportFailureOf(arriving);
    if (!waiting) return null;
    if (arriving.files[waiting.key] === waiting.selection) return waiting.error;
    setAuxiliaryImportFailure(arriving, null);
    return null;
  };
  /**
   * The one writer of a card's binding: the drawing's inputs slice (R16-4).
   * @param {DrawingState} drawing
   * @param {FileImportCard} key
   * @param {InputFileCandidate} file
   */
  const bindCard = (drawing, key, file) => bindInputFile(state.inputFiles, drawing.slices.inputs, key, file);
  /** @type {Promise<unknown>} */
  let fileImportApplications = Promise.resolve();
  const tableImport = tableImports(errorLog);
  // OV-1280 (D-19), R16-4: Remove on a card, and a file that replaces the
  // card's file, take back what the card's file put into its drawing, through
  // that drawing's slices; `fileImports` is a setting its owners write.
  /** @type {Record<Exclude<FileImportCard, 't_color'>, (drawing: DrawingState) => void>} */
  const removeImport = {
    d_color: (drawing) => resultsManager.removeImportedDefaultColors(drawing),
    blacklist: (drawing) => {
      const imported = drawing.fileImports.blacklist;
      if (!imported) return;
      setBlacklistText(drawing.slices.labelTables, withoutImportedBlacklistWords(drawing.manualBlacklist.value, imported));
      delete drawing.fileImports.blacklist;
    },
    whitelist: (drawing) => {
      if (!drawing.manualWhitelist.some((rule) => isCardRow(rule, 'whitelist'))) return;
      replaceWhitelistRules(drawing.slices.labelTables, withoutImportedRows(drawing.manualWhitelist, 'whitelist'));
    },
    qualifier_priority: (drawing) => {
      if (!drawing.manualPriorityRules.some((rule) => isCardRow(rule, 'qualifier_priority'))) return;
      const rows = cloneJsonData([...drawing.manualPriorityRules]);
      removeImportedPriorityRows(rows);
      replacePriorityRules(drawing.slices.labelTables, rows);
    }
  };
  // Each import replaces the rows the drawing's earlier file of the card
  // added (the Specific rules owner replaces its own).
  /** @type {Record<FileImportCard, FileImportApply>} */
  const AUXILIARY_TABLE_IMPORTS = {
    d_color: tableImport(parseColorTable, (drawing, { colors }) => {
      removeImport.d_color(drawing);
      resultsManager.importDefaultColors(drawing, colors);
    }),
    t_color: async (drawing, text, isCurrent) => {
      try {
        const importedCount = await featureActions.importSpecificRules(text, { drawing, isCurrent });
        if (importedCount === false) return false;
      } catch (e) {
        return refuseImport(errorLog, isCurrent, e);
      }
    },
    qualifier_priority: tableImport(parsePriorityRules, (drawing, { rules }) => {
      removeImport.qualifier_priority(drawing);
      const rows = cloneJsonData([...drawing.manualPriorityRules]);
      importPriorityRows(rows, rules);
      replacePriorityRules(drawing.slices.labelTables, rows);
    }),
    // Python reads the keyword regexes (OV-4622): the file is taken only when
    // Python's check of its rows takes it, and a refusal names the file line.
    whitelist: tableImport(parseWhitelistRules, (drawing, { rules }) => {
      removeImport.whitelist(drawing);
      replaceWhitelistRules(drawing.slices.labelTables, [...drawing.manualWhitelist, ...markedRows(rules, 'whitelist')]);
    }, ({ checked }) => evaluateRules({ canonicalRequest: null, kind: 'whitelist', rules: checked })),
    blacklist: tableImport(parseBlacklistWords, (drawing, { words }) => {
      removeImport.blacklist(drawing);
      const { text, imported } = withImportedBlacklistWords(drawing.manualBlacklist.value, words);
      setBlacklistText(drawing.slices.labelTables, text);
      if (imported) drawing.fileImports.blacklist = imported;
    })
  };
  /**
   * Takes back what the card's file put into the drawing; false when the
   * drawing refuses (the Specific rules owner's matching failed).
   * @param {FileImportCard} key
   * @param {DrawingState} drawing
   * @returns {Promise<boolean>}
   */
  const removeFileImport = async (key, drawing) => {
    if (key === 't_color') return await featureActions.removeImportedSpecificRules(drawing) === true;
    removeImport[key](drawing);
    return true;
  };
  /**
   * The removal waits for the imports still applying, as they wait for each
   * other; a removal that cannot apply brings the card back.
   * @param {DrawingState} drawing The drawing whose card was cleared.
   * @param {FileImportCard} key
   * @param {InputFileRef} file The removed file.
   * @returns {Promise<boolean>}
   */
  const startFileRemoval = (drawing, key, file) => {
    const pending = fileImportApplications.then(async () => {
      try {
        if (await removeFileImport(key, drawing)) return true;
      } catch (e) {
        // A refused removal (the rule matching failed, a Legend row conflict)
        // is reported as the import's would be (REVIEW-1 N1).
        errorLog.value = normalizeUserFacingError(e, { operation: 'evaluateRules', stage: 'rule-validation' });
      }
      if (drawing.files[key] === null) bindCard(drawing, key, file);
      return false;
    });
    fileImportApplications = pending.catch(() => {});
    trackAuxiliaryFileImport(file, pending);
    return pending;
  };
  /**
   * @param {DrawingState} drawing The drawing whose card holds the file.
   * @param {FileImportCard} key
   * @param {InputFileRef} file
   * @param {InputFileRef | null} previousFile
   * @returns {Promise<boolean>}
   */
  const startFileImport = (drawing, key, file, previousFile) => {
    const apply = AUXILIARY_TABLE_IMPORTS[key];
    // OV-1205, OV-1206: the import is current while its file stays selected.
    // The Specific rules owner (`runSpecificRuleWrite`) prepares and retries
    // the rules on the inputs current when it runs; one it gives up on comes
    // back as false with no error, and is reported here with Retry.
    const isCurrent = () => drawing.files[key] === file && !semanticFileWatchersSuppressed.value
      && !state.sessionOperationAvailability();
    const previousError = errorLog.value;
    // The card names its file by ref; the bytes are the store's. A failure
    // unbinds the card, and the store may then release the file (OV-1674), so
    // Retry keeps the file itself and binds it again.
    const source = state.inputFiles.fileOf(file);
    const releaseSourceCopy = holdFileCopy(source);
    // A Specific rules failure found on given inputs offers Retry while they
    // stay; one about inputs that kept changing offers it on any inputs, since
    // Retry is meant to run on the new ones.
    const retainFailure = (inputsBound = key === 't_color') => {
      setAuxiliaryImportFailure(drawing, {
        error: errorLog.value, key, drawing, selection: drawing.files[key], releaseCopy: holdFileCopy(source),
        snapshot: inputsBound ? snapshotRuleInputs() : null,
        retry: () => {
          const retried = bindCard(drawing, key, source);
          if (!retried) return false;
          return startFileImport(drawing, key, retried, previousFile);
        }
      });
    };
    const pending = readFileText(source).then((text) => {
      // Reads may finish out of order; serialize only their live application.
      const application = fileImportApplications.then(async () => {
        if (!isCurrent()) return false;
        if (await apply(drawing, text, isCurrent) === false && isCurrent()) {
          const gaveUp = key === 't_color' && errorLog.value === previousError;
          if (gaveUp) {
            errorLog.value = normalizeUserFacingError(diagnosticError('RULE_INPUTS_CHANGED', {},
              { operation: 'evaluateRules', stage: 'rule-validation' }));
          }
          bindCard(drawing, key, previousFile);
          if (errorLog.value !== previousError) retainFailure(key === 't_color' && !gaveUp);
          return false;
        } else if (drawing.files[key] === file && errorLog.value === auxiliaryImportFailureOf(drawing)?.error) {
          errorLog.value = null;
          setAuxiliaryImportFailure(drawing, null);
        }
        return true;
      });
      fileImportApplications = application.catch(() => {});
      return application;
    }).catch((error) => {
      if (isCurrent() && errorLog.value === previousError) {
        errorLog.value = normalizeUserFacingError(error, { operation: key === 't_color' ? 'evaluateRules' : 'unknown', stage: 'resource-staging' });
        bindCard(drawing, key, previousFile);
        retainFailure();
      }
      return false;
    }).finally(releaseSourceCopy);
    trackAuxiliaryFileImport(file, pending);
    return pending;
  };
  // The file input of an auxiliary table (Default colors, Specific rules,
  // Priority, Whitelist, Blacklist): it binds the file in the shown drawing's
  // card and imports it into that drawing (R16-4). The `file-uploader` owns
  // the drawing's History step and waits for the import
  // (`waitForAuxiliaryFileImport`, R11). A Load or a History restore binds
  // the card without importing. The card holds the file's ref.
  /**
   * @param {FileImportCard} key
   * @param {InputFileCandidate} file
   * @returns {Promise<boolean> | undefined}
   */
  const importAuxiliaryTable = (key, file) => {
    const drawing = state.activeDrawing();
    const previousFile = drawing.files[key];
    const ref = bindCard(drawing, key, file);
    if (semanticFileWatchersSuppressed.value) return undefined;
    if (!ref) return previousFile ? startFileRemoval(drawing, key, previousFile) : undefined;
    return startFileImport(drawing, key, ref, previousFile);
  };

  watch(
    () => isFeatureDrawerMounted.value,
    (visible) => {
      if (!visible) return;
      // OV-923: an unchanged Result keeps its label binding.
      nextTick(() => {
        syncLabelEditor({ reuseCurrentBinding: true });
      });
    }
  );

  onMounted(async () => {
    await nextTick();
    if (typeof preparePaletteDefinitions !== 'function') return;
    try {
      await preparePaletteDefinitions();
    } catch (error) {
      console.warn('Could not load browser palette definitions.', normalizeUserFacingError(error, { stage: 'initialization' }));
    }
  });
  return {
    importAuxiliaryTable, canRetryAuxiliaryImportFailure, retryAuxiliaryImportFailure, auxiliaryImportFailureOnArrival,
    resetModeTransientUi
  };
};
