// @ts-check
// The Result executor records Python's value of each paint attribute the
// first time it changes it on an element, in `data-gbdraw-base-<attribute>`
// (empty: Python drew none), so a later reconcile can return the element to
// it; a change back to that value drops the record. A Legend row keeps Python's key the same way when it is renamed,
// Python's name (`data-legend-name`) when a rename keeps its key (a rule row named by its rule's caption), and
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

// The value Python drew for `attribute` on an element: its record, else the
// attribute as it is (null: none).
/**
 * @param {Element | null | undefined} element
 * @param {string} attribute
 * @returns {string | null}
 */
export const pythonDrawnAttribute = (element, attribute) => {
  const base = element?.getAttribute?.(resultBaseAttribute(attribute));
  if (base !== null && base !== undefined) return base === '' ? null : base;
  return element?.getAttribute?.(attribute) ?? null;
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
