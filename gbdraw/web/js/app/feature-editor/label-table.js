// @ts-check
// Load and Export Label TSV (the bulk label table): the file read, the
// declines of a load whose inputs changed while it waited, the failure and
// its Retry, and the export. The label owner (`label-actions.js`) lists the
// labels a row selects in every Result of a batch, writes the label edits a
// load makes, and keeps the notice of the last load; this owner reaches it
// through the ports the composition root (`feature-editor.js`) passes (R13).
/** @import { NoticeHandle, ShowNotice } from '../app-messages.js' */
/** @import { DrawingState, WebState } from '../../state.js' */
/** @import { RulePreparation } from '../rule-matching.js' */
/** @import { UserFacingError } from '../../utils/error-normalization.js' */
/** @import { LabelImportEdit, LabelImportOutcome, LabelImportTarget } from '../../services/label-import-plan.js' */
import { normalizeUserFacingError } from '../../utils/error-normalization.js';
import { parseLabelOverrideTsv } from '../../services/label-override-table.js';
import { labelImportNotice, labelIntentSignature, labelTableExportLines, planLabelImport } from '../../services/label-import-plan.js';
import { downloadTextFile } from '../../services/text-download.js';
import { createRetryCopyHold, holdFileCopy, readFileText } from '../../services/file-content-cache.js';
import { t } from '../../utils/i18n.js';

/**
 * The input a Label TSV change reads: a file input, or the object the retry
 * passes in its place. Edit opens a file input's picker again.
 * @typedef {{ files: ArrayLike<File> | null, value: string, click?: () => void }} LabelTableInput
 */
/**
 * A failed load that offers Retry while its error shows and the inputs it
 * read are current.
 * @typedef {object} LabelImportFailure
 * @property {UserFacingError} error The error it shows.
 * @property {ReturnType<RulePreparation['snapshot']>} snapshot The rule inputs the load read.
 * @property {string} intent The label intent the load read (`labelIntentSignature`).
 * @property {number} revision The load's revision; a newer load ends the offer.
 * @property {LabelTableInput} input The input Edit opens again.
 * @property {() => Promise<unknown>} retry
 */

/**
 * @typedef {object} LabelTableActionsOptions
 * @property {Pick<WebState, 'activeDrawing' | 'errorLog' | 'results' | 'selectedResultIndex'
 *   | 'sessionOperationAvailability' | 'svgContainer'>} state
 *   The members of the app state (state.js) this owner reads.
 * @property {<T>(value: T) => { value: T }} ref Vue `ref`
 * @property {<T>(getter: () => T) => { value: T }} computed Vue `computed`
 * @property {RulePreparation['isCurrent']} isRuleInputCurrent Whether a snapshot of the rule inputs is still the current inputs.
 * @property {RulePreparation['snapshot']} snapshotRuleInputs The inputs the rule matches depend on.
 * @property {RulePreparation['labelWinners']} labelRuleWinners
 *   The root's Python evaluation of Label TSV rows against the displayed labels, over the rows of the committed
 *   request (R7): the row that wins each label, or null for a Result without its request.
 * @property {ShowNotice} showNotice The root's notice banner: a table import or export reports there.
 * @property {(drawing: DrawingState, svg: SVGSVGElement) => LabelImportTarget[]} labelTargetsOf
 *   The label owner's labels of every Result of the batch: each label, its feature, and its source text.
 * @property {(drawing: DrawingState, applicable: readonly LabelImportEdit[]) => void} applyLabelTable
 *   The label owner's replacement of the drawing's label edits by those a loaded table makes.
 * @property {(drawing: DrawingState, notice: NoticeHandle | void) => void} rememberLabelImportNotice
 *   Hands the label owner the notice of the load that applied, which Reset label edits ends.
 */

/** @param {unknown} name @param {string} [fallback] */
const makeSafeFilename = (name, fallback = 'gbdraw') => {
  const cleaned = String(name || '')
    .replace(/[^\w.-]+/g, '_')
    .replace(/^_+|_+$/g, '');
  return cleaned || fallback;
};

/** @param {LabelTableActionsOptions} options */
export const createLabelTableActions = ({
  state, ref, computed, isRuleInputCurrent, snapshotRuleInputs, labelRuleWinners, showNotice,
  labelTargetsOf, applyLabelTable, rememberLabelImportNotice
}) => {
  const shownSvg = () => state.svgContainer.value?.querySelector('svg') || null;

  let labelImportRevision = 0;
  const labelImportFailure = ref(/** @type {LabelImportFailure | null} */ (null));
  const keepRetryCopy = createRetryCopyHold();
  const canRetryLabelImportFailure = computed(() => {
    const drawing = state.activeDrawing();
    const failure = labelImportFailure.value;
    return Boolean(failure
      && state.errorLog.value === failure.error
      && failure.revision === labelImportRevision
      && isRuleInputCurrent(failure.snapshot)
      && failure.intent === labelIntentSignature(drawing));
  });
  const retryLabelImportFailure = () => (canRetryLabelImportFailure.value && labelImportFailure.value
    ? labelImportFailure.value.retry() : false);
  const editLabelImportFailure = () => {
    if (canRetryLabelImportFailure.value) labelImportFailure.value?.input.click?.();
  };
  /** @param {{ target: LabelTableInput | null, sourceInput?: LabelTableInput }} event A file input's change event, or the retry's stand-in for it. */
  const loadLabelOverrideTable = async (event) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    const input = event.target;
    const file = input?.files?.[0];
    if (!input || !file) return;
    const sourceSvg = shownSvg();
    const before = snapshotRuleInputs();
    const labelIntent = labelIntentSignature(drawing);
    const revision = ++labelImportRevision;
    const previousError = state.errorLog.value;
    const endRead = holdFileCopy(file);

    try {
      const text = await readFileText(file);
      if (input.files?.[0] !== file || shownSvg() !== sourceSvg) return;
      if (state.sessionOperationAvailability()) return state.sessionOperationAvailability();
      const rows = parseLabelOverrideTsv(text);
      const labels = sourceSvg ? labelTargetsOf(drawing, sourceSvg) : [];
      const winners = await labelRuleWinners(rows, labels);
      if (state.sessionOperationAvailability()) return state.sessionOperationAvailability();
      if (revision !== labelImportRevision || input.files?.[0] !== file) return;
      const declined = labelIntent !== labelIntentSignature(drawing) ? 'label-intent'
        : shownSvg() !== sourceSvg ? 'diagram'
          : !isRuleInputCurrent(before) ? 'rule-inputs' : !sourceSvg || !winners ? 'no-diagram' : null;
      /** @type {LabelImportOutcome} */
      const outcome = declined ? { declined } : { plan: planLabelImport(labels, rows, /** @type {number[]} */ (winners)) };
      if ('declined' in outcome || outcome.plan.applicable.length === 0) {
        showNotice(labelImportNotice(rows.length, outcome));
        return;
      }
      applyLabelTable(drawing, outcome.plan.applicable);
      if (state.errorLog.value === labelImportFailure.value?.error) state.errorLog.value = null;
      labelImportFailure.value = null;
      keepRetryCopy(null);
      rememberLabelImportNotice(drawing, showNotice(labelImportNotice(rows.length, outcome)));
    } catch (error) {
      if (revision !== labelImportRevision || input.files?.[0] !== file || !isRuleInputCurrent(before)
        || state.errorLog.value !== previousError) return;
      // Everything in the try throws an Error object, and `normalizeUserFacingError` returns null only for a falsy value.
      const model = /** @type {UserFacingError} */ (normalizeUserFacingError(error, { operation: 'evaluateRules', stage: 'resource-staging' }));
      state.errorLog.value = model;
      const retryInput = event.sourceInput || input;
      labelImportFailure.value = { error: model, snapshot: before, intent: labelIntent, revision, input: retryInput,
        retry: () => loadLabelOverrideTable({ target: { files: [file], value: '' }, sourceInput: retryInput }) };
      keepRetryCopy(file, { error: model, drawing });
    } finally {
      endRead();
      if (input.files?.[0] === file) input.value = '';
    }
  };

  const downloadLabelOverrideTable = () => {
    const drawing = state.activeDrawing();
    const rows = labelTableExportLines(drawing.canonicalLabelOverrideRows.value, drawing.labelTextBulkOverrides);
    if (rows.length === 0) {
      showNotice({ text: () => t('There are no label rules to export.') });
      return;
    }
    const selectedIdx = state.selectedResultIndex.value;
    const resultName = selectedIdx >= 0 && selectedIdx < state.results.value.length
      ? String(state.results.value[selectedIdx]?.name || '') : '';
    downloadTextFile(`${makeSafeFilename(resultName, 'gbdraw')}.label_table.tsv`, `${rows.join('\n')}\n`, 'text/tab-separated-values');
  };

  return { loadLabelOverrideTable, downloadLabelOverrideTable, canRetryLabelImportFailure, retryLabelImportFailure, editLabelImportFailure };
};
