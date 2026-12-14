// @ts-check
// Comparison table rows whose sequence IDs match no displayed record are drawn by
// position (PD-OI-074). The Worker carries the warning the CLI logs.
import { COMPARISON_WARNING_CODES, COMPARISON_WARNING_FIELDS } from '../contracts/schema.generated.js';
import { tn } from '../utils/i18n.js';
/** @import { SessionComparisonWarning } from '../contracts/session.generated.js' */

/** @type {ReadonlySet<unknown>} */
const CODES = new Set(COMPARISON_WARNING_CODES);

/**
 * @param {unknown} warnings
 * @param {{ readonly [index: number]: { readonly name?: unknown } | null | undefined } | null | undefined} results Read by index: an unvalidated value too.
 * @returns {SessionComparisonWarning[]}
 */
export const validateComparisonWarnings = (warnings, results) => {
  if (warnings === undefined) return [];
  const fields = COMPARISON_WARNING_FIELDS;
  if (!Array.isArray(warnings) || warnings.some((warning) => (
    (warning === null || typeof warning !== 'object' || Array.isArray(warning))
    || Object.keys(warning).length !== fields.length
    || fields.some((field) => !Object.prototype.hasOwnProperty.call(warning, field))
    || !CODES.has(warning.code)
    || ['queryRecordId', 'subjectRecordId', 'message', 'resultName']
      .some((field) => typeof warning[field] !== 'string')
    || !warning.message
    || !Array.isArray(warning.exampleIds)
    || warning.exampleIds.some((/** @type {unknown} */ id) => typeof id !== 'string')
    || ['queryRecordIndex', 'subjectRecordIndex', 'resultIndex']
      .some((field) => !Number.isSafeInteger(warning[field]) || warning[field] < 0)
    || !Number.isSafeInteger(warning.rowCount) || warning.rowCount < 1
    || results?.[warning.resultIndex]?.name !== warning.resultName
  ))) throw new Error('Comparison warnings do not match the successful Result metadata schema.');
  return warnings;
};

/**
 * The notice line of one warning, worded from its fields (OV-4225, OV-4172): Python's `message` counts the request's
 * units, so the Web names each record as its card's pair rows name it. With every card drawn and no windows it says
 * what the command line logs, with the row count's plural worded for the UI language (OV-1475) where the log writes
 * "row(s)".
 * @param {SessionComparisonWarning} warning
 * @param {(unit: number) => string} recordNumber A request index (Python's) as the Web numbers the record after `#`.
 * @returns {string}
 */
export const comparisonWarningText = (warning, recordNumber) => tn(
  warning.rowCount,
  "Comparison between query record #{query} '{queryId}' and subject record #{subject} '{subjectId}': {count} row uses sequence IDs that match no displayed record ({ids}); this row is drawn on the records assigned by position.",
  "Comparison between query record #{query} '{queryId}' and subject record #{subject} '{subjectId}': {count} rows use sequence IDs that match no displayed record ({ids}); these rows are drawn on the records assigned by position.",
  {
    query: recordNumber(warning.queryRecordIndex), queryId: warning.queryRecordId,
    subject: recordNumber(warning.subjectRecordIndex), subjectId: warning.subjectRecordId,
    ids: warning.exampleIds.map((id) => `'${id}'`).join(', ')
  }
);
