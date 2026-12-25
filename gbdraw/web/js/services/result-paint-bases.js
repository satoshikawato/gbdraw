// @ts-check
// The Result executor records Python's value of each paint attribute the
// first time it changes it on an element, in `data-gbdraw-base-<attribute>`
// (empty: Python drew none), so a later reconcile can return the element to
// it; a change back to that value drops the record. A Legend row keeps Python's key the same way when it is renamed and
// Python's `display` when it is deleted (hidden), and a feature Legend group
// keeps Python's row order when it is reordered (`LEGEND_ORDER_RECORD`). The
// records travel with the Result through History and Sessions; exports strip
// them and the hidden rows. The names are Python's (gbdraw/svg/result_records.py),
// which writes the Legend records when it draws a request's Legend row edits.
import { LEGEND_ORDER_RECORD, RESULT_BASE_ATTRIBUTES, RESULT_BASE_ATTRIBUTE_PREFIX } from './result-records.generated.js';

export { LEGEND_ORDER_RECORD };
/** @param {string} attribute */
export const resultBaseAttribute = (attribute) => `${RESULT_BASE_ATTRIBUTE_PREFIX}${attribute}`;
export const RESULT_BASE_SELECTOR = RESULT_BASE_ATTRIBUTES
  .map((attribute) => `[${resultBaseAttribute(attribute)}]`).join(', ');

// The similarity-group highlight (app/orthogroups.js) strokes a mounted
// Result's feature paths with these values until it is cleared, and keeps the
// value each path showed before it in `data-og-original-<attribute>`
// ('' : none), which the clear puts back. The highlight is no value of the
// drawing: the reader of drawn values below reads through its record while the
// path still shows the highlight's value, and the highlight moves no revision.
/** @type {ReadonlyMap<string, string>} The highlight's value of each attribute it strokes. */
export const HIGHLIGHT_VALUES = new Map([['stroke', '#2563eb'], ['stroke-width', '2.4']]);
export const HIGHLIGHT_ATTRIBUTES = Object.freeze([...HIGHLIGHT_VALUES.keys()]);
/** @param {string} attribute */
export const highlightRecordAttribute = (attribute) => `data-og-original-${attribute}`;
export const HIGHLIGHT_RECORD_SELECTOR = HIGHLIGHT_ATTRIBUTES
  .map((attribute) => `[${highlightRecordAttribute(attribute)}]`).join(', ');

// The value Python drew for `attribute` on an element: its record, else the
// value it showed before a similarity-group highlight while it still shows the
// highlight's value (an edit withdrawn during the highlight writes Python's
// value over it), else the attribute as it is (null: none).
/**
 * @param {Element | null | undefined} element
 * @param {string} attribute
 * @returns {string | null}
 */
export const pythonDrawnAttribute = (element, attribute) => {
  const shown = element?.getAttribute?.(attribute) ?? null;
  const records = [resultBaseAttribute(attribute)];
  if (shown !== null && shown === HIGHLIGHT_VALUES.get(attribute)) records.push(highlightRecordAttribute(attribute));
  const record = records.map((name) => element?.getAttribute?.(name) ?? null).find((value) => value !== null);
  if (record !== undefined) return record === '' ? null : record;
  return shown;
};

/** @param {Element | null | undefined} root */
export const stripResultBaseAttributes = (root) => {
  if (!root) return;
  root.querySelectorAll('g[data-legend-key][display="none"]').forEach((row) => row.remove());
  root.querySelectorAll(`[${LEGEND_ORDER_RECORD}]`).forEach((group) => group.removeAttribute(LEGEND_ORDER_RECORD));
  [root, ...Array.from(root.querySelectorAll(RESULT_BASE_SELECTOR))].forEach((element) => {
    RESULT_BASE_ATTRIBUTES.forEach((attribute) => element.removeAttribute(resultBaseAttribute(attribute)));
  });
};
