// @ts-check
// The "Labels do not fit" dialog (LP-D43, LP-D45 SHOW-ALL, LP-D48
// WARN-NOTICE): the rows of Python's label fit report in its order, each with
// the settings it changes and the canvas size, or disabled with its reason. A
// row that leaves crossing leaders or a region label warning says so and draws
// with the notice (LP-D57, OV-3105); the first row that fits is selected before
// it, until the user chooses a row.
// A Generate that drew nothing opens it; crossing leaders or labels over the
// definition text open it from the notice bar over the drawn figure. Rows a
// bounded search did not reach are computed here, one after another, by the
// Worker (OD-F14, the font scan bound), each for at most Python's row bound
// (LP-D60). Apply and Cancel first let the row being computed finish, which
// starts no further row. Apply writes the row's settings as one History step
// (PD-OI-088) and runs Generate; Cancel ("Keep as drawn" over a drawn figure)
// writes nothing. A Circular centre definition over a track of a drawn figure
// also offers "Edit Species / Strain…" (PD-OI-097): it closes the dialog as
// Cancel does and shows the field that writes that record's name lines, found
// by the record's drawn index; it applies nothing. Labels that need much more
// room than the map has were not placed (CAPACITY-STOP): the dialog has no rows
// and lists the ways to make room Python names, with Close only; it words the
// room they need from Python's values (`labelCapacityText`, OV-2179), and each
// other record's line from its kind and counts (`labelFitRecordText`, OV-3515). When every
// row is known not to fit, it lists the same ways under the rows (NO-ROW-WAYS,
// OV-2180).
import {
  labelCapacityRemedyText, labelFitRecordText, labelFitRowNoteText, labelFitRowOffered, labelFitRowRank, labelFitRowReasonText, labelFitSettingsText,
  normalizeLabelFitRow
} from '../services/label-fit.js';
import { diagnosticError } from '../utils/error-normalization.js';
import { msg } from '../utils/i18n.js';

/**
 * @import {
 *   LabelFitReport, LabelFitRow, LabelFitRowKind, LabelFitRowToken, ConfigPath, LabelFitTrackOptions,
 *   LabelFitValue, LabelFitLabelKind, LabelCapacityRemedy, LabelCapacityRemedyText, LargerFigure
 * } from '../services/label-fit.js'
 */

/**
 * @typedef {object} LabelFitDialogRow What a row of the dialog shows.
 * @property {LabelFitRowKind} kind
 * @property {string} title
 * @property {'found' | 'found_with_notice' | 'not_found' | 'not_computed' | 'computing' | 'failed'} status
 * @property {boolean} offered Apply can choose it (`found`, or `found_with_notice`).
 * @property {() => string} settingsText Words the settings it changes, as one list in the shown language
 *   (`labelFitSettingsText`), when the dialog shows them.
 * @property {{ width: number, height: number } | null} canvasSize
 * @property {(() => string) | null} reason Words why the row has no value in the shown language, when shown (a failed
 *   computation: the error's summary); null when it has a value or is not computed yet.
 * @property {(() => string) | null} note Words what the row leaves (crossing leaders, labels over the definition text,
 *   region label warnings) in the shown language, when shown; null when it leaves nothing.
 */
/**
 * @typedef {object} LabelFitDialogState
 * @property {boolean} show
 * @property {boolean} drawn True over a drawn figure (crossing leaders or labels over the definition text).
 * @property {boolean} capacity True when a record was not placed for lack of room (CAPACITY-STOP).
 * @property {LabelCapacityRemedyText[]} remedies The ways to make room, as the Web words them, in Python's order; listed
 *   over labels not placed (CAPACITY-STOP) or once every row is known not to fit (NO-ROW-WAYS), else empty.
 * @property {LabelFitDialogRecord[]} records The report's records, in its order.
 * @property {LabelFitDialogRow[]} rows
 * @property {LabelFitRowKind | ''} selectedKind
 * @property {boolean} finishing Apply or Cancel waits for the row being computed.
 * @property {LabelFitDefinitionRecord[]} definitionRecords The drawn records whose centre definition text overlaps
 *   a track; none when nothing was drawn.
 */
/**
 * @typedef {object} LabelFitDialogRecord What the dialog shows of a report record.
 * @property {string} recordId Shown in bold at the line's `{record}` slot.
 * @property {number | null} recordIndex
 * @property {LabelFitLabelKind} labelKind With the record's identity, the item's key.
 * @property {() => string} line Words the record's line in the shown language when shown, with `{record}` left for
 *   the slot (`labelFitRecordText`): its counts, why radial labels were refused (OV-699), or the room labels not placed
 *   need.
 */
/**
 * @typedef {object} LabelFitDefinitionRecord A drawn record whose name lines "Edit Species / Strain…" shows.
 * @property {number} recordIndex The index of its drawn definition group (`data-gbdraw-record-index`), its identity.
 * @property {string} recordId Shown on the button when several records have one.
 */
/**
 * @typedef {object} LabelFitRowSettings What Apply writes of an offered row.
 * @property {Readonly<Record<ConfigPath, LabelFitValue>>} values The config overrides, by config path.
 * @property {Readonly<LabelFitTrackOptions>} trackOptions The request track options, by request name.
 */
/** @import { DrawingState } from '../state.js' */
/** @import { SimilarityAlignmentPorts } from './similarity-alignment.js' */
/**
 * @typedef {object} LabelFitDialogPorts
 * @property {(value: LabelFitDialogState) => LabelFitDialogState} reactive Vue `reactive`.
 * @property {(rowToken: LabelFitRowToken, kind: LabelFitRowKind) => Promise<unknown>} computeRow
 *   The Worker's `computeLabelFitRow` reply for one row.
 * @property {(settings: LabelFitRowSettings, drawing: DrawingState) => void} writeRowSettings
 *   Writes a row's settings into `drawing` (the request mapping's draft fields).
 * @property {(label: () => string, handler: (choice: string) => unknown, cancel: () => unknown) =>
 *   (choice: string) => unknown} withHistory The modal choice's one History step (`createDialogChoice`).
 * @property {(close: () => unknown) => void} closeAfterChoice
 * @property {() => boolean} choicePending
 * @property {() => Promise<unknown>} runAnalysis Generate.
 * @property {Pick<SimilarityAlignmentPorts, 'busy'>} alignment The Similarity alignment owner's
 *   work in flight: Apply and Generate waits for it, as Generate does, and changes nothing meanwhile.
 * @property {(error: unknown) => string} errorSummary The user-facing summary of a failure.
 * @property {(recordIndex: number) => boolean} showRecordText Shows and focuses the field that writes the name
 *   lines of the drawn record with this index (the record-definition popup's owner); false when no field does.
 */

/**
 * A row as the dialog shows it: its settings, reason and note worded in the shown language from Python's data
 * (OV-3109) each time the dialog shows them, so a language that arrives while the dialog is open words them too (the
 * header menu waits for its catalog; a Generate that finishes meanwhile opens the dialog).
 * @param {LabelFitRow} row
 * @returns {LabelFitDialogRow}
 */
const displayRow = (row) => {
  const { reason, remaining } = row;
  return {
    kind: row.kind,
    title: row.title,
    status: row.status,
    offered: labelFitRowOffered(row.status),
    settingsText: () => labelFitSettingsText(row.settings),
    canvasSize: row.canvasSize,
    reason: reason ? () => labelFitRowReasonText(reason) : null,
    note: remaining.length ? () => labelFitRowNoteText(remaining) ?? '' : null
  };
};

/**
 * A row whose computation failed: its reason is the error's summary, worded when shown.
 * @param {(error: unknown) => string} errorSummary
 * @param {unknown} error
 * @returns {Partial<LabelFitDialogRow>}
 */
const failedRow = (errorSummary, error) => ({ status: 'failed', reason: () => errorSummary(error) });

/**
 * Each report record as the dialog shows it, in report order: its line worded in the shown language when shown
 * (OV-3515).
 * @param {LabelFitReport} report
 * @returns {LabelFitDialogState['records']}
 */
const dialogRecords = (report) => report.records.map((record) => ({
  recordId: record.recordId,
  recordIndex: record.recordIndex,
  labelKind: record.labelKind,
  line: () => labelFitRecordText(record)
}));

/**
 * The records whose name lines "Edit Species / Strain…" shows. Only a drawn
 * figure has the definition to edit: after a Generate that drew nothing the
 * preview may show an older figure. One per drawn record, by its index (two
 * records may share an ID).
 * @param {LabelFitReport} report
 * @returns {LabelFitDefinitionRecord[]}
 */
const definitionRecordsOf = (report) => {
  if (!report.drawn) return [];
  /** @type {Map<number, LabelFitDefinitionRecord>} */
  const records = new Map();
  for (const { labelKind, recordIndex, recordId } of report.records) {
    if (labelKind === 'circular_definition' && recordIndex !== null && !records.has(recordIndex)) {
      records.set(recordIndex, { recordIndex, recordId });
    }
  }
  return [...records.values()];
};

/**
 * The row to select: the first offered row of Python's preferred status (`labelFitRowRank`: a row that fits, else
 * one that draws with the notice, OV-3105). The dialog keeps the report's order, and the rows it computes arrive one
 * by one, so a row that fits may come after a selected row with the notice: the selection moves to it unless the
 * selected row is `kept` (the user chose it, or Apply or Cancel waits for the row being computed).
 * @param {readonly LabelFitDialogRow[]} rows
 * @param {LabelFitRowKind | ''} selectedKind
 * @param {boolean} kept
 * @returns {LabelFitRowKind | ''}
 */
const rowToSelect = (rows, selectedKind, kept) => {
  const selected = rows.find((row) => row.kind === selectedKind && row.offered);
  if (selected && (kept || labelFitRowRank(selected.status) === 0)) return selected.kind;
  const offered = rows.filter((row) => row.offered).sort((a, b) => labelFitRowRank(a.status) - labelFitRowRank(b.status));
  return offered[0]?.kind || '';
};

/**
 * The dialog's row selection (OV-3105): the row `rowToSelect` prefers, until the user chooses a row in this opening
 * or Apply or Cancel waits for the row being computed (the row shown selected is the one applied).
 * @param {LabelFitDialogState} dialog
 */
const createRowSelection = (dialog) => {
  /** True once the user chose a row in this opening of the dialog. */
  let chosen = false;
  const select = () => {
    dialog.selectedKind = rowToSelect(dialog.rows, dialog.selectedKind, chosen || dialog.finishing);
  };
  return {
    select,
    /** A new opening: no row is chosen yet. */
    open: () => {
      dialog.selectedKind = '';
      chosen = false;
      select();
    },
    /** The user's choice (a row's radio button), which no row computed later replaces. @param {LabelFitRowKind} kind */
    choose: (kind) => {
      dialog.selectedKind = kind;
      chosen = true;
    }
  };
};

/** @param {LabelFitDialogPorts} ports */
export const createLabelFitDialog = ({
  reactive, computeRow, writeRowSettings, withHistory, closeAfterChoice, choicePending, runAnalysis, errorSummary,
  showRecordText, alignment
}) => {
  const dialog = reactive({
    show: false, drawn: false, capacity: false, remedies: [], records: [], rows: [], selectedKind: '', finishing: false,
    definitionRecords: []
  });
  // The rows' values stay with the report, out of the reactive display state.
  /** @type {Map<LabelFitRowKind, LabelFitRow>} */
  let rowsByKind = new Map();
  /** @type {DrawingState | null} */
  let dialogDrawing = null;
  /** @type {LabelFitRowToken | null} */
  let dialogRowToken = null;
  let openCount = 0;
  /** @type {Promise<unknown> | null} The Worker's reply for the row being computed. */
  let runningRow = null;
  /** @type {readonly LabelCapacityRemedy[]} The ways to make room the report names. */
  let reportRemedies = [];
  /** @type {LargerFigure | null} The requested sides the report's `figure_size` remedy names. */
  let reportLargerFigure = null;
  const selection = createRowSelection(dialog);

  const close = () => { dialog.show = false; openCount += 1; };
  // Python names the ways for a stop and for a report whose rows have no value; a row still to compute may fit, so
  // they are listed once every row is known not to fit.
  const listRemedies = () => {
    const listed = dialog.capacity || (dialog.rows.length > 0 && dialog.rows.every((row) => row.status === 'not_found'));
    dialog.remedies = listed ? reportRemedies.map((remedy) => labelCapacityRemedyText(remedy, reportLargerFigure)) : [];
  };
  /** @param {LabelFitRowKind} kind @param {Partial<LabelFitDialogRow>} update */
  const updateRow = (kind, update) => {
    const index = dialog.rows.findIndex((row) => row.kind === kind);
    if (index >= 0) dialog.rows[index] = { ...dialog.rows[index], ...update };
    listRemedies();
  };

  /**
   * @param {number} opened
   * @param {LabelFitRowToken | null} rowToken
   */
  const computeMissingRows = async (opened, rowToken) => {
    for (const row of [...rowsByKind.values()]) {
      if (row.status !== 'not_computed') continue;
      if (opened !== openCount || dialog.finishing) return;
      if (!rowToken) continue;
      updateRow(row.kind, { status: 'computing' });
      const computing = runningRow = computeRow(rowToken, row.kind);
      try {
        const reply = /** @type {{ row?: unknown } | null} */ (await computing);
        const computed = normalizeLabelFitRow(reply?.row);
        if (opened !== openCount) return;
        if (computed.kind !== row.kind) throw diagnosticError('RESULT_INVALID', {}, { stage: 'result-admission' });
        rowsByKind.set(row.kind, computed);
        updateRow(row.kind, displayRow(computed));
        selection.select();
      } catch (error) {
        if (opened !== openCount) return;
        updateRow(row.kind, failedRow(errorSummary, error));
      } finally {
        if (runningRow === computing) runningRow = null;
      }
    }
  };

  /**
   * Opens the dialog on a report; with a row token, computes the rows the
   * report did not search, one after another.
   * @param {LabelFitReport} report
   * @param {{ rowToken?: LabelFitRowToken | null, drawing: DrawingState }} options
   */
  const openLabelFitDialog = (report, { rowToken = null, drawing }) => {
    openCount += 1;
    const opened = openCount;
    dialogDrawing = drawing;
    dialogRowToken = rowToken;
    rowsByKind = new Map(report.rows.map((row) => [row.kind, row]));
    dialog.drawn = report.drawn;
    dialog.capacity = report.records.some((record) => record.capacity !== null);
    reportRemedies = report.remedies;
    reportLargerFigure = report.largerFigure;
    dialog.records = dialogRecords(report);
    dialog.definitionRecords = definitionRecordsOf(report);
    dialog.rows = report.rows.map(displayRow);
    listRemedies();
    dialog.finishing = false;
    selection.open();
    dialog.show = true;
    return computeMissingRows(opened, rowToken);
  };

  const applyRow = withHistory(
    () => msg('Fit labels'),
    () => {
      const row = rowsByKind.get(/** @type {LabelFitRowKind} */ (dialog.selectedKind));
      if (!row || !labelFitRowOffered(row.status) || !row.values || !dialogDrawing) return false;
      writeRowSettings({ values: row.values, trackOptions: row.trackOptions }, dialogDrawing);
      closeAfterChoice(close);
      return true;
    },
    close
  );

  /**
   * Waits for the row being computed (the Worker runs one call at a time, and
   * a setting that has started runs to its end), then applies the choice.
   * @param {'apply' | 'cancel'} choice
   */
  const resolveLabelFitChoice = async (choice) => {
    if (dialog.finishing || choicePending()) return undefined;
    if (choice === 'apply' && alignment.busy()) return alignment.busy();
    const opened = openCount;
    const running = runningRow;
    if (running) {
      dialog.finishing = true;
      await running.then(() => undefined, () => undefined);
      dialog.finishing = false;
      if (opened !== openCount) return undefined;
    }
    const chosen = await applyRow(choice);
    // A choice History refused leaves the dialog open: the rows the wait stopped go on.
    if (running && opened === openCount) void computeMissingRows(opened, dialogRowToken);
    return choice === 'apply' && chosen === true ? runAnalysis() : undefined;
  };

  /**
   * "Edit Species / Strain…": closes the dialog as Cancel does, then shows the
   * record's name field (no Apply, no Generate).
   * @param {number} recordIndex The record's drawn index (`LabelFitDefinitionRecord`).
   */
  const editLabelFitRecordText = async (recordIndex) => {
    await resolveLabelFitChoice('cancel');
    return dialog.show ? false : showRecordText(recordIndex);
  };

  return {
    labelFitDialog: dialog, openLabelFitDialog, chooseLabelFitRow: selection.choose, resolveLabelFitChoice,
    editLabelFitRecordText
  };
};
