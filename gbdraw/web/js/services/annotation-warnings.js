// @ts-check
// The notice line of an annotation warning of the shown Result: Python's warning names its record by its request
// index, so the Web names it as its own lists do. services/session-feature-metadata.js validates the warnings.
import { t } from '../utils/i18n.js';
/** @import { SessionAnnotationWarning } from '../contracts/session.generated.js' */

/**
 * The notice line of one annotation warning: the record as the Circular Record Order list names it when
 * `recordLabel` gives its name (OV-4371), else by its number after `#` and its ID, or by its ID only when
 * `recordNumber` gives null too (a record that cannot be read: never the number of another list, OV-4225).
 * @param {SessionAnnotationWarning} warning
 * @param {(unit: number) => string | null} recordNumber The warning's request index (Python's) as the Web numbers the
 *   record after `#` (a Linear card), or null.
 * @param {(unit: Pick<SessionAnnotationWarning, 'resultIndex' | 'recordIndex'>) => string | null} recordLabel The
 *   record's whole name (a Circular Record Order row), or null.
 * @returns {string}
 */
export const annotationWarningText = (warning, recordNumber, recordLabel) => {
  const label = recordLabel(warning);
  const n = label === null ? recordNumber(warning.recordIndex) : null;
  const params = { set: warning.setId, annotation: warning.annotationId, record: label ?? warning.recordId, message: warning.message };
  return n === null ? t('{set}/{annotation} · record {record}: {message}', params)
    : t('{set}/{annotation} · record #{n} ({record}): {message}', { n, ...params });
};
