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
// drawing: while it is on, its record holds the drawing's value (the Result
// executor writes each value it sets there too), the readers below read
// through it, and the highlight moves no revision.
/** @type {ReadonlyMap<string, string>} The highlight's value of each attribute it strokes. */
export const HIGHLIGHT_VALUES = new Map([['stroke', '#2563eb'], ['stroke-width', '2.4']]);
export const HIGHLIGHT_ATTRIBUTES = Object.freeze([...HIGHLIGHT_VALUES.keys()]);
/** @param {string} attribute */
export const highlightRecordAttribute = (attribute) => `data-og-original-${attribute}`;
export const HIGHLIGHT_RECORD_SELECTOR = HIGHLIGHT_ATTRIBUTES
  .map((attribute) => `[${highlightRecordAttribute(attribute)}]`).join(', ');

/**
 * The first of `names` an element has ('' and none: null), else its `attribute`.
 * @param {Element | null | undefined} element
 * @param {string} attribute
 * @param {readonly string[]} names
 * @returns {string | null}
 */
const recordedAttribute = (element, attribute, names) => {
  const record = names.map((name) => element?.getAttribute?.(name) ?? null).find((value) => value !== null);
  if (record !== undefined) return record === '' ? null : record;
  return element?.getAttribute?.(attribute) ?? null;
};

// The drawing's value of `attribute` on an element: the value it showed before
// a similarity-group highlight while one is on, else the attribute as it is
// (null: none).
/**
 * @param {Element | null | undefined} element
 * @param {string} attribute
 * @returns {string | null}
 */
export const unhighlightedAttribute = (element, attribute) => (
  recordedAttribute(element, attribute, [highlightRecordAttribute(attribute)])
);

// The value Python drew for `attribute` on an element: the executor's record,
// else the drawing's value (`unhighlightedAttribute`).
/**
 * @param {Element | null | undefined} element
 * @param {string} attribute
 * @returns {string | null}
 */
export const pythonDrawnAttribute = (element, attribute) => (
  recordedAttribute(element, attribute, [resultBaseAttribute(attribute), highlightRecordAttribute(attribute)])
);

/** @param {Element | null | undefined} root */
export const stripResultBaseAttributes = (root) => {
  if (!root) return;
  root.querySelectorAll('g[data-legend-key][display="none"]').forEach((row) => row.remove());
  root.querySelectorAll(`[${LEGEND_ORDER_RECORD}]`).forEach((group) => group.removeAttribute(LEGEND_ORDER_RECORD));
  [root, ...Array.from(root.querySelectorAll(RESULT_BASE_SELECTOR))].forEach((element) => {
    RESULT_BASE_ATTRIBUTES.forEach((attribute) => element.removeAttribute(resultBaseAttribute(attribute)));
  });
};
