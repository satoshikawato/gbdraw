// @ts-check
import { parseTransform } from './svg-transform.js';
import { drawnBlockStrokeElement } from './feature-dom.js';
import { drawnLegendNames, legendSwatch, sameLegendLine } from './legend-row-names.js';
/** @import { DrawnLegendName, LegendRowName, LegendSwatchIdentity } from './legend-row-names.js' */
/** @import { UserLegendColor } from './drawing/paint.js' */
/** @import { SvgResultRoot } from './svg-result-ingestion.js' */
import { LEGEND_ORDER_RECORD, pythonDrawnAttribute, resultBaseAttribute } from './result-paint-bases.js';
import { LEGEND_MERGED_ROW } from './result-records.generated.js';
import { legendEntryKey } from './drawing/paint.js';
import { legendCaptionRuns } from './legend-layout.js';
import { normalizeStrokeWidth } from './style-overrides.js';

export { parseTransform };

const SVG_NAMESPACE = 'http://www.w3.org/2000/svg';

/**
 * The `<svg>` root of a Result's SVG text, or null for a text that has none: a root of another name or letter case,
 * an `svg` root outside the SVG namespace (in Chromium a plain element, without getElementById; OV-4562), or a
 * document with a `parsererror`. The rule of what a Result root is wherever a Result's text is parsed to be admitted,
 * read for Python's Legend rows or edited: admission (`parseSanitizedSvg` in svg-result-ingestion.js), the Legend
 * reader (`pythonLegendRowKeys` and `resultSvgReader` in legend-draft-rows.js), and the edit of a Result that is not
 * displayed (`commitResultEdit` in app/preview-runtime.js). The other parses of a live Result's text (Label TSV
 * targets and the label reflow check in label-actions.js, the decoration snapshot in decoration-continuity.js) only
 * read an admitted Result.
 * @param {string} content
 * @param {typeof DOMParser} parser
 * @returns {SvgResultRoot | null}
 */
export const resultSvgRoot = (content, parser) => {
  const document = new parser().parseFromString(content, 'image/svg+xml');
  const root = document.documentElement;
  // The root's name and namespace first: a refused text needs no walk for `parsererror`.
  return root.localName === 'svg' && root.namespaceURI === SVG_NAMESPACE && !document.querySelector('parsererror')
    ? /** @type {SvgResultRoot} */ (/** @type {Element} */ (root)) : null;
};

// The rules of a Legend row's color that the Legend owner, its readers and
// Load share (OV-282, D-26, V-OD22). They read and build values only, so they
// live outside the paint slice (services/drawing/paint.js), whose exports
// write a drawing.

// The own color a row of key `key` shows (OV-282, D-26): the user's Legend
// color of its key, else, for an editor row, its own `color`; a row of
// Python's (`python`) has no other, since the Result owns its swatch. The
// readers' rule; '' when it has none.
/**
 * @param {PythonLegendKey} key
 * @param {{ python: boolean, overrides: Readonly<Record<string, string>>, color?: unknown }} row
 * @returns {UserLegendColor | ''}
 */
export const ownLegendColor = (key, { python, overrides, color }) => {
  const own = Object.hasOwn(overrides, key) ? overrides[key] : python ? '' : color;
  // A color a user or an editor row owns is a user color (the cast).
  return typeof own === 'string' ? /** @type {UserLegendColor | ''} */ (own.trim()) : '';
};

// The color a row record of key `key` holds (V-OD22): an editor row's own
// color (`ownLegendColor`); a row of Python's none, since its user color has
// one owner, `legendColorOverrides`. The one rule of the writers of a row's
// color and of Load; '' when it holds none.
/**
 * @param {PythonLegendKey} key
 * @param {{ python: boolean, overrides: Readonly<Record<string, string>>, color?: unknown }} row
 * @returns {UserLegendColor | ''}
 */
export const recordedLegendColor = (key, row) => (row.python ? '' : ownLegendColor(key, row));

/**
 * `entry` holding the color `recordedLegendColor` gives it, and no `color` field when it holds none.
 * @template {{ readonly color?: unknown }} T
 * @param {T} entry
 * @param {PythonLegendKey} key
 * @param {{ python: boolean, overrides: Readonly<Record<string, string>> }} row
 * @returns {Omit<T, 'color'> & { color?: UserLegendColor }}
 */
export const withOwnLegendColor = (entry, key, { python, overrides }) => {
  const { color, ...rest } = entry;
  const own = recordedLegendColor(key, { python, overrides, color });
  return own ? { ...rest, color: own } : rest;
};

/**
 * @param {Element | null | undefined} parent
 * @param {string} id
 * @returns {Element | null}
 */
export const getLegendChildById = (parent, id) => {
  if (!parent) return null;
  for (const child of parent.children || []) {
    if (child.id === id) return child;
    if (
      id === 'pairwise_legend' &&
      (
        child.getAttribute?.('data-gbdraw-role') === 'comparison-legend' ||
        /^pairwise_legend_(?:h|v)$/.test(String(child.id || ''))
      )
    ) {
      return child;
    }
  }
  return null;
};

export const PAIRWISE_LEGEND_SELECTOR =
  '[data-gbdraw-role="comparison-legend"][data-gbdraw-orientation="h"], [data-gbdraw-role="comparison-legend"][data-gbdraw-orientation="v"], #pairwise_legend, #pairwise_legend_h, #pairwise_legend_v';

export const COMPARISON_LEGEND_SELECTOR =
  `[data-gbdraw-role="comparison-legend"], ${PAIRWISE_LEGEND_SELECTOR}, #conservation_identity_legend`;

/** @param {Element | null | undefined} parent */
export const getComparisonLegendGroup = (parent) =>
  getLegendChildById(parent, 'pairwise_legend') ||
  getLegendChildById(parent, 'conservation_identity_legend');

/** @param {Element | null | undefined} el */
export const isInsideComparisonLegend = (el) =>
  Boolean(el?.closest?.(COMPARISON_LEGEND_SELECTOR));

/** @param {string | null | undefined} transform */
export const parseTransformXY = (transform) => {
  if (!transform) return { x: 0, y: 0 };
  const number = '([+-]?(?:\\d+(?:\\.\\d*)?|\\.\\d+)(?:[eE][+-]?\\d+)?)';
  const match = String(transform).match(
    new RegExp(`translate\\(\\s*${number}(?:\\s*,\\s*|\\s+)${number}\\s*\\)`)
  );
  return match ? { x: parseFloat(match[1]), y: parseFloat(match[2]) } : { x: 0, y: 0 };
};

/**
 * @param {SVGSVGElement | null | undefined} svg
 * @returns {Element[]}
 */
export const getAllFeatureLegendGroups = (svg) => {
  if (!svg) return [];

  const legendGroup = svg.getElementById('legend');
  if (!legendGroup) return [];

  const horizontalLegend = legendGroup.querySelector('#legend_horizontal');
  const verticalLegend = legendGroup.querySelector('#legend_vertical');

  /** @type {Element[]} */
  const groups = [];

  if (horizontalLegend && verticalLegend) {
    const hFeatureLegend = horizontalLegend.querySelector('#feature_legend_h');
    const vFeatureLegend = verticalLegend.querySelector('#feature_legend_v');
    if (hFeatureLegend) groups.push(hFeatureLegend);
    if (vFeatureLegend) groups.push(vFeatureLegend);
    return groups;
  }

  const featureLegendGroup = legendGroup.querySelector('#feature_legend');
  return featureLegendGroup ? [featureLegendGroup] : [legendGroup];
};

// The owner mark of a Legend row a rule commit shows before Python draws it
// (the executor's `ifAbsent` addition); the rules own it, not the editor.
export const SPECIFIC_COLOR_FILE_OWNER = 'specific-color-file';
// D-28: the marker of a Legend row the naming pass hides because an earlier
// row has its name and its swatch (svg-result-ingestion.js `nameLegendRows`);
// its value is the key of that earlier row, which the Legend draws for both.
// Python's name (gbdraw/svg/result_records.py), which it writes on such a row too.
export { LEGEND_MERGED_ROW };

// The one absence predicate of a Legend row: a row is absent when the Result
// lacks it or a Legend delete hid it (the executor keeps a deleted row of
// Python's, hidden, so a reconcile without the delete shows it again).
/** @param {Element | null | undefined} row */
export const legendRowShown = (row) => Boolean(row) && row?.getAttribute('display') !== 'none';

/** @param {SVGSVGElement | null | undefined} svg @returns {Element[]} */
const featureLegendRows = (svg) => getAllFeatureLegendGroups(svg).flatMap((group) => Array.from(group.querySelectorAll('g[data-legend-key]')));

/**
 * The rows a Result's Legend draws: for the key of each row it shows or merged, the key of the row that draws it.
 * @typedef {ReadonlyMap<PythonLegendKey, PythonLegendKey>} DrawnLegendRows
 */

// THE reader of where each row is drawn, from the naming pass's merge record
// (D-28; Python's last step of `apply_legend_row_edits` writes the same): for
// each row the Legend shows, its own key; for each row the pass merged, the
// key of the row it merged it into (after the Legend edits). A row a Legend
// delete hid draws in no row.
// `drawnLegendRowsOf`: the same over the rows of the Result's feature Legend groups (`featureLegendRows`), where the
// reader read them (`parsePythonLegendRows`).
/** @param {SVGSVGElement | null | undefined} svg @returns {DrawnLegendRows} */
export const drawnLegendRows = (svg) => drawnLegendRowsOf(featureLegendRows(svg));
/** @param {readonly Element[]} rows @returns {DrawnLegendRows} */
export const drawnLegendRowsOf = (rows) => {
  /** @type {Map<PythonLegendKey, PythonLegendKey>} */
  const drawn = new Map();
  for (const row of rows) {
    const key = pythonLegendKey(row);
    const into = row.getAttribute(LEGEND_MERGED_ROW);
    if (into) drawn.set(key, /** @type {PythonLegendKey} */ (into));
    else if (legendRowShown(row) && !drawn.has(key)) drawn.set(key, key);
  }
  return drawn;
};

// The key of the Legend row that draws the row of `key`: the row the naming
// pass merged it into (D-28), else its own. A feature of a merged row names
// its own row's key (its popup), which stands for the drawn row.
/** @param {SVGSVGElement | null | undefined} svg @param {PythonLegendKey} key @returns {PythonLegendKey} */
export const drawnLegendRowKey = (svg, key) => drawnLegendRows(svg).get(key) ?? key;

// D-35: the keys of the rows a Legend row of a Result stands for: its own key,
// then the keys of the rows the naming pass merged into it. A Legend color,
// stroke, delete or rename of the row edits each of them, so it stays one row
// (D-43).
/** @param {SVGSVGElement | null | undefined} svg @param {PythonLegendKey} key @returns {PythonLegendKey[]} */
export const legendRowKeys = (svg, key) => [...new Set([key, ...featureLegendRows(svg)
  .filter((row) => row.getAttribute(LEGEND_MERGED_ROW) === key).map(pythonLegendKey)])];

// The features drawn in the Legend rows of `rows` (a key, or the keys a merged
// row stands for, `legendRowKeys`), in the order of `rows`, read in one pass
// over the features (OV-193: a merged row of K rule rows over K features is
// read in O(K)). `rowOf` gives a feature's row key; keys are compared as
// written (a rule row's selector is case-sensitive). `except` is left out, and
// an empty key (or `rows` null) is its row; without it an empty key is no row.
// The one reader of a Legend row's features: the color and rule actions bind it.
/**
 * @template {{ svg_id?: string | null }} F
 * @param {readonly F[]} features @param {(feature: F) => string} rowOf
 * @param {string | readonly string[] | null} rows @param {F | null} [except]
 * @returns {F[]}
 */
export const featuresOfLegendRows = (features, rowOf, rows, except = null) => {
  /** @param {unknown} key */
  const matchKey = (key) => String(key || '').trim();
  /** @type {Map<string, F[]>} */
  const byRow = new Map();
  for (const key of rows === null || typeof rows === 'string' ? [rows] : rows) {
    const target = matchKey(key || (except ? rowOf(except) : ''));
    if (target && !byRow.has(target)) byRow.set(target, []);
  }
  if (byRow.size === 0) return [];
  for (const feature of features) {
    if (except && feature.svg_id === except.svg_id) continue;
    byRow.get(matchKey(rowOf(feature)))?.push(feature);
  }
  return [...byRow.values()].flat();
};

// The keys of the feature Legend rows a Result shows (a renamed row's key,
// not the name it shows).
/** @param {SVGSVGElement | null | undefined} svg @returns {Set<string>} */
export const shownLegendKeys = (svg) => new Set(getAllFeatureLegendGroups(svg).flatMap((group) => (
  Array.from(group.querySelectorAll('g[data-legend-key]')).filter(legendRowShown).map(pythonLegendKey)
)));

// The order a feature Legend group recorded as Python's (its Python keys,
// recorded when the rows were first reordered), else null.
/** @param {Element} group @returns {PythonLegendKey[] | null} */
export const recordedGroupOrder = (group) => {
  const recorded = group.getAttribute(LEGEND_ORDER_RECORD);
  if (!recorded) return null;
  try {
    const order = JSON.parse(recorded);
    return Array.isArray(order) ? order.map((key) => /** @type {PythonLegendKey} */ (String(key))) : null;
  } catch {
    return null;
  }
};

// The one owner of Python's order of a feature Legend group: its rows Python
// stands for (every row but an editor row; a rule commit's row stands for the
// rule row Python draws next, as the order record has always counted it), in
// the order the group recorded as Python's when its rows were first
// reordered (only the rows of recorded keys), else in the drawn order. The
// executor writes the record from it and copies a new row from its first row
// (OV-2188); `legendRowTakesPlace` compares the shown rows with it.
/** @param {Element} group @returns {Element[]} */
export const pythonOrderedLegendRows = (group) => {
  const rows = Array.from(group.querySelectorAll('g[data-legend-key]'))
    .filter((row) => row.getAttribute('data-legend-owner') !== 'direct-editor');
  const recorded = recordedGroupOrder(group);
  if (!recorded) return rows;
  const at = (/** @type {Element} */ row) => recorded.indexOf(pythonLegendKey(row));
  return rows.filter((row) => at(row) >= 0).sort((left, right) => at(left) - at(right));
};

// The rows of a key each feature Legend group of a Result holds, shown or hidden.
/** @param {Element} group @param {string} key */
const rowsOfKey = (group, key) => Array.from(group.querySelectorAll('g[data-legend-key]'))
  .filter((row) => pythonLegendKey(row) === key);

// Whether a Result shows Python's own row of a key: neither an editor row nor
// a row a rule commit showed before Python drew it.
/** @param {SVGSVGElement | null | undefined} svg @param {string} key */
export const shownPythonLegendRow = (svg, key) => getAllFeatureLegendGroups(svg).some((group) => (
  rowsOfKey(group, key).some((row) => legendRowShown(row) && !row.getAttribute('data-legend-owner'))
));

// Whether a Result shows the row of `nextKey` where Python's row of `key`
// was, as Python keeps a relabeled row in its place: the Result has no row of
// Python's `key` (Python drew the change), or its shown rows follow Python's
// order (recorded when the rows were first reordered, else the drawn order)
// with `nextKey` in the place of `key`. A commit's row appended before the
// rerender does not (U3a review M1).
/** @param {SVGSVGElement | null | undefined} svg @param {string} key @param {string} nextKey */
export const legendRowTakesPlace = (svg, key, nextKey) => getAllFeatureLegendGroups(svg).every((group) => {
  const rows = Array.from(group.querySelectorAll('g[data-legend-key]'))
    .filter((row) => row.getAttribute('data-legend-owner') !== 'direct-editor');
  if (!rows.some((row) => pythonLegendKey(row) === key)) return true;
  const relabeled = (/** @type {string[]} */ keys) => [...new Set(keys.map((each) => (each === key ? nextKey : each)))];
  const python = relabeled(pythonOrderedLegendRows(group).map(pythonLegendKey));
  const shown = relabeled(rows.filter(legendRowShown).map(pythonLegendKey));
  const inOrder = python.filter((each) => shown.includes(each));
  return shown.filter((each) => python.includes(each)).every((each, at) => each === inOrder[at]);
});

// Python's key of a Legend row: the key it drew, which a rename keeps as a
// record; the row of an editor addition has its own key.
/** @param {Element} row @returns {PythonLegendKey} */
export const pythonLegendKey = (row) => /** @type {PythonLegendKey} */ (String(pythonDrawnAttribute(row, 'data-legend-key') ?? '').trim());

// Whether a Result's bytes hold Python's row of a Legend key (shown or hidden):
// a Session saved before the executor kept deleted rows lacks it (O-2).
/** @param {SVGSVGElement | null | undefined} svg @param {string} key */
export const drawsPythonLegendRow = (svg, key) => getAllFeatureLegendGroups(svg).some((group) => (
  Array.from(group.querySelectorAll('g[data-legend-key]'))
    .some((row) => row.getAttribute('data-legend-owner') !== 'direct-editor' && pythonLegendKey(row) === key)
));

// Python's order of a Result's feature Legend rows as their Python keys: the
// order recorded when the rows were first reordered, else null.
/** @param {SVGSVGElement | null | undefined} svg @returns {PythonLegendKey[] | null} */
export const recordedLegendOrder = (svg) => {
  const group = getAllFeatureLegendGroups(svg).find((each) => each.getAttribute(LEGEND_ORDER_RECORD));
  return group ? recordedGroupOrder(group) : null;
};

// Whether a Result shows Legend structure edits (a renamed, deleted, or added
// row, or another order), read from its records: an editor row, Python's key
// or name of a renamed row (a rename that keeps the key records the name,
// D-113), Python's display of a deleted row, or the order record. A Result the
// renderer drew is then laid out as Python lays the edited rows out, and a
// projection with no operation returns such a Result to Python's rows.
/** @param {SVGSVGElement | null | undefined} svg */
export const legendStructureEdited = (svg) => getAllFeatureLegendGroups(svg).some((group) => (
  group.hasAttribute(LEGEND_ORDER_RECORD)
  || Boolean(group.querySelector([
    'g[data-legend-owner="direct-editor"]',
    `g[${resultBaseAttribute('data-legend-key')}]`,
    `g[data-legend-key][${resultBaseAttribute('data-legend-name')}]`,
    `g[data-legend-key][${resultBaseAttribute('display')}]`
  ].join(', ')))
));

/**
 * @param {SVGSVGElement | null | undefined} svg
 * @returns {Element | null}
 */
export const getVisibleFeatureLegendGroup = (svg) => {
  if (!svg) return null;

  const legendGroup = svg.getElementById('legend');
  if (!legendGroup) return null;

  // The two layout groups of a Legend are SVG groups, which carry `style`.
  const horizontalLegend = /** @type {SVGElement | null} */ (legendGroup.querySelector('#legend_horizontal'));
  const verticalLegend = /** @type {SVGElement | null} */ (legendGroup.querySelector('#legend_vertical'));

  if (horizontalLegend && verticalLegend) {
    const hVisible =
      horizontalLegend.style.display !== 'none' &&
      horizontalLegend.getAttribute('display') !== 'none';
    const targetLegend = hVisible ? horizontalLegend : verticalLegend;
    const featureGroup = hVisible
      ? targetLegend.querySelector('#feature_legend_h')
      : targetLegend.querySelector('#feature_legend_v');
    return featureGroup || targetLegend;
  }

  const featureLegendGroup = legendGroup.querySelector('#feature_legend');
  return featureLegendGroup || legendGroup;
};

/** @param {SVGSVGElement | null | undefined} svg */
export const isCurrentLegendHorizontal = (svg) => {
  const legendGroup = svg?.getElementById('legend');
  if (!legendGroup) return false;

  // The two layout groups of a Legend are SVG groups, which carry `style`.
  const horizontalLegend = /** @type {SVGElement | null} */ (legendGroup.querySelector('#legend_horizontal'));
  const verticalLegend = /** @type {SVGElement | null} */ (legendGroup.querySelector('#legend_vertical'));

  if (horizontalLegend && verticalLegend) {
    const hVisible =
      horizontalLegend.style.display !== 'none' &&
      horizontalLegend.getAttribute('display') !== 'none';
    return hVisible;
  }

  return false;
};

// The solid swatch of a Legend row: the path Python draws in the row's group,
// found by that structure, never by the fill it shows now (a row of color
// `none` has a swatch of fill `none`, OV-1385). A row Python draws with a
// paint server (a gradient bar, a hatch pattern) has none.
/**
 * @param {Element | null | undefined} entryGroup
 * @returns {Element | null}
 */
export const getLegendEntrySwatch = (entryGroup) => {
  const swatch = Array.from(entryGroup?.children || []).find((child) => child.localName === 'path') || null;
  return String(pythonDrawnAttribute(swatch, 'fill') ?? '').startsWith('url(') ? null : swatch;
};

// The stroke Python drew on the swatch of the Legend row of `key`, shown or
// merged into a shown row (D-35), which a row stroke edit keeps as
// `originalStroke*`.
/**
 * @param {SVGSVGElement | null | undefined} svg
 * @param {string} key
 * @returns {{ originalStrokeColor: string | null, originalStrokeWidth: number | null }}
 */
export const drawnLegendRowStroke = (svg, key) => {
  const swatch = getAllFeatureLegendGroups(svg)
    .map((group) => getLegendEntrySwatch(Array.from(group.querySelectorAll('g[data-legend-key]'))
      .find((entry) => pythonLegendKey(entry) === key && (legendRowShown(entry) || entry.hasAttribute(LEGEND_MERGED_ROW))) || null))
    .find(Boolean) || null;
  const width = Number.parseFloat(String(pythonDrawnAttribute(swatch, 'stroke-width') ?? ''));
  return {
    originalStrokeColor: pythonDrawnAttribute(swatch, 'stroke'),
    originalStrokeWidth: Number.isFinite(width) ? width : null
  };
};

// The stroke Python drew on the Result's first feature block
// (`drawnBlockStrokeElement`): the Result's block-stroke default, which the
// Session format keeps as `originalSvgStroke`; null without one.
/**
 * @param {SVGSVGElement | null | undefined} svg
 * @returns {{ color: string | null, width: number | null } | null}
 */
export const drawnBlockStroke = (svg) => {
  const block = drawnBlockStrokeElement(svg?.querySelectorAll?.('path[id^="f"]'));
  if (!block) return null;
  const width = Number.parseFloat(String(pythonDrawnAttribute(block, 'stroke-width') ?? ''));
  return { color: pythonDrawnAttribute(block, 'stroke'), width: Number.isFinite(width) ? width : null };
};

/**
 * The fields a stroke edit sets.
 * @typedef {{ readonly color: boolean, readonly width: boolean }} StrokeFieldsSet
 */

/**
 * The fields a stroke edit (the feature popup's, a Legend row's, or a compiled one) sets: a color, a width.
 * @param {unknown} override
 * @returns {StrokeFieldsSet}
 */
export const strokeFieldsSet = (override) => {
  if (!override || typeof override !== 'object') return { color: false, width: false };
  const { strokeColor, strokeWidth } = /** @type {Record<string, unknown>} */ (override);
  return { color: Boolean(String(strokeColor ?? '').trim()), width: strokeWidth !== undefined && strokeWidth !== null && strokeWidth !== '' };
};

/**
 * Whether a feature stroke edit (the feature popup) sets a stroke color or width.
 * @param {unknown} override
 */
export const setsFeatureStroke = (override) => {
  const { color, width } = strokeFieldsSet(override);
  return color || width;
};

// The identities and display values of a Legend row and a drawn feature,
// each a distinct name, so tsc flags a value of one passed or compared as
// another (D-15-22). Each is cast once, at the reader that produces it.
/** @typedef {string & { readonly __brand: 'PythonLegendKey' }} PythonLegendKey Python's key of a Legend row: the caption it drew, which a rename keeps as a record. */
/** @typedef {string & { readonly __brand: 'ShownLegendKey' }} ShownLegendKey The key a Result's Legend row shows (`data-legend-key`); a rename rewrites it. */
/** @typedef {string & { readonly __brand: 'SwatchColor' }} SwatchColor The fill of a Legend row's swatch. */
/** @typedef {string & { readonly __brand: 'RenderedFeatureId' }} RenderedFeatureId A drawn feature's rendered ID. */

/**
 * Python's row of a Result's Legend: its key and the color the renderer gives
 * the row's features, its swatch fill as Python drew it (a Legend color edit
 * keeps it as a record), and the names a Legend edit's key reads it by
 * (`landedLegendRowKeys`).
 * @typedef {object} PythonLegendRow
 * @property {PythonLegendKey} key
 * @property {SwatchColor | null} color Null when the row has no swatch fill.
 * @property {LegendRowName | null} name The name Python wrote the row with (a rule row's caption); null for a row
 *   Python did not draw (the Legend editor's).
 * @property {DrawnLegendName | null} drawnName The name Python drew the row with before the Legend edits
 *   (`LegendTable.names` of the table the edits apply to: ``Hits (2)``); null where `name` is.
 * @property {boolean} [ruleLine] False when Python drew the swatch with another line than a color-rule
 *   row's (the Result's block stroke): a rule named like the row then draws a row of its own (D-13).
 *   `pythonLegendRows` gives it.
 */


/**
 * A drawing's Legend records stored under a row's key, in the form Load reads
 * and a commit writes them. Each is optional.
 * @typedef {object} LegendKeyedRecords
 * @property {readonly { caption?: unknown, originalCaption?: unknown }[]} [entries]
 * @property {readonly { caption?: unknown, originalCaption?: unknown }[]} [deletedEntries]
 * @property {readonly { caption?: unknown, originalCaption?: unknown }[]} [dormantEntries]
 * @property {readonly string[]} [originalOrder] The generated inventory.
 * @property {Readonly<Record<string, unknown>>} [originalColors]
 * @property {Readonly<Record<string, unknown>>} [colorOverrides]
 * @property {Readonly<Record<string, unknown>>} [strokeOverrides]
 * @property {readonly string[]} [addedCaptions]
 * @property {readonly string[]} [strokeOptionsOpen] The rows whose Stroke options are open.
 */

// The one move of a Legend row's records from its old key to its new key (F2,
// OV-660), for the rows a re-key map names: a rule row whose key the
// allocation changes (a rule commit). Every collection is moved at once, so a
// swap of two keys moves both; a record the new key already has stays, and
// the old one is dropped. Returns new collections: none is written in place
// (History and the artifact slot hold them). A Session 46-50's rule rows move
// at Load by `legendEditsByRuleRowId` (session-drawings-upgrade.js).
// The copy form (`copy`) keeps each record under its old key too and gives
// the new key the old key's keyed records (a Legend color, a stroke), in place
// of its own, or none where the old key has none; the lists (the rows, the
// inventory, the captions) stay as they are: a row a join writes takes the
// joined row's Legend-only records (D-105, D-110).
/**
 * @template {LegendKeyedRecords} Records
 * @param {Records} records
 * @param {ReadonlyMap<PythonLegendKey, PythonLegendKey>} rekeyed
 * @param {{ copy?: boolean }} [options]
 * @returns {Records}
 */
export const rekeyLegendRecords = (records, rekeyed, { copy = false } = {}) => {
  if (rekeyed.size === 0) return records;
  const lookup = /** @type {ReadonlyMap<string, string>} */ (rekeyed);
  /** @param {unknown} key */
  const moved = (key) => lookup.get(String(key ?? '').trim());
  /**
   * @template {{ caption?: unknown, originalCaption?: unknown }} Entry
   * @param {readonly Entry[]} list @returns {Entry[]}
   */
  const entries = (list) => {
    if (copy) return [...list];
    /** @type {Set<string>} */
    const held = new Set(list.map((entry) => legendEntryKey(entry)).filter((key) => !lookup.has(key)));
    return list.flatMap((entry) => {
      const key = moved(legendEntryKey(entry));
      if (key && held.has(key)) return [];
      const caption = moved(entry.caption);
      const originalCaption = moved(entry.originalCaption);
      return [caption || originalCaption ? { ...entry, ...(caption ? { caption } : {}), ...(originalCaption ? { originalCaption } : {}) } : entry];
    });
  };
  /**
   * @param {Readonly<Record<string, unknown>>} record
   * @returns {Record<string, unknown>}
   */
  const keyed = (record) => {
    if (copy) {
      const copied = { ...record };
      lookup.forEach((to, from) => { if (Object.hasOwn(record, from)) copied[to] = record[from]; else delete copied[to]; });
      return copied;
    }
    const kept = Object.entries(record).filter(([key]) => !lookup.has(key));
    const result = Object.fromEntries(kept);
    Object.entries(record).forEach(([key, value]) => {
      const to = lookup.get(key);
      if (to === undefined) return;
      if (!Object.hasOwn(result, to)) result[to] = value;
    });
    return result;
  };
  /** @param {readonly string[]} list @returns {string[]} */
  const keys = (list) => (copy ? [...list] : [...new Set(list.map((key) => lookup.get(key) ?? key))]);
  /** @type {LegendKeyedRecords} */
  const next = { ...records };
  if (records.entries) next.entries = entries(records.entries);
  if (records.deletedEntries) next.deletedEntries = entries(records.deletedEntries);
  if (records.dormantEntries) next.dormantEntries = entries(records.dormantEntries);
  if (records.originalOrder) next.originalOrder = keys(records.originalOrder);
  if (records.originalColors) next.originalColors = keyed(records.originalColors);
  if (records.colorOverrides) next.colorOverrides = keyed(records.colorOverrides);
  if (records.strokeOverrides) next.strokeOverrides = keyed(records.strokeOverrides);
  if (records.addedCaptions) next.addedCaptions = keys(records.addedCaptions);
  if (records.strokeOptionsOpen) next.strokeOptionsOpen = keys(records.strokeOptionsOpen);
  return /** @type {Records} */ (next);
};

// `swatch`: the row's swatch (`getLegendEntrySwatch`), where the reader holds it.
/** @param {Element} row @param {Element | null} [swatch] @returns {Pick<PythonLegendRow, 'key' | 'color'>} */
export const pythonLegendRow = (row, swatch = getLegendEntrySwatch(row)) => {
  const color = String(pythonDrawnAttribute(swatch, 'fill') ?? '').trim();
  return {
    key: pythonLegendKey(row),
    color: color ? /** @type {SwatchColor} */ (color) : null
  };
};

// Whether Python drew a row of a Result shown, merged or not: a row a rule commit retired is not.
/** @param {Element} row */
const pythonShowsLegendRow = (row) => row.hasAttribute(LEGEND_MERGED_ROW) || pythonDrawnAttribute(row, 'display') !== 'none';

// What the naming rule reads of Python's rows of one feature Legend group (`addPythonLegendRowNames`): Python's shown
// rows in Python's order, the solid rows first (`LegendTable.names`), each with its key, the name Python wrote it with
// (Python's `data-legend-name`, its record where a rename wrote another, else its key) and the swatch Python drew.
/** @param {Element} group @returns {PythonNamingRow[]} */
const pythonNamingRows = (group) => {
  const rows = pythonOrderedLegendRows(group).filter(pythonShowsLegendRow).map((row) => {
    const key = pythonLegendKey(row);
    const swatch = legendRowSwatch(row, pythonDrawnAttribute);
    return { key, name: /** @type {LegendRowName} */ (pythonDrawnAttribute(row, 'data-legend-name') ?? key), swatch, solid: isSolidSwatch(swatch) };
  });
  return [...rows.filter(({ solid }) => solid), ...rows.filter(({ solid }) => !solid)].map(({ solid, ...row }) => row);
};

// The names of Python's rows of one feature Legend group as Python wrote and drew them before the Legend edits, by
// Python's key: each row's written name (`pythonNamingRows`; `written` names a row as the next Generate writes it: a
// rule row by its rule's caption, D-106), and the naming rule's answer for them.
/**
 * @param {readonly PythonNamingRow[]} group @param {Map<PythonLegendKey, Pick<PythonLegendRow, 'name' | 'drawnName'>>} names
 * @param {ReadonlyMap<PythonLegendKey, LegendRowName>} written
 */
const addPythonLegendRowNames = (group, names, written) => {
  const named = group.map((row) => ({ ...row, name: written.get(row.key) ?? row.name }));
  drawnLegendNames(named).forEach((drawnName, at) => {
    const { key, name } = named[at];
    if (!names.has(key)) names.set(key, { name, drawnName });
  });
};

/** @param {LegendSwatchIdentity} swatch */
const isSolidSwatch = (swatch) => JSON.parse(swatch)[0] === 'solid';

/**
 * A shown row of a feature Legend group as the naming rule reads it, by Python's key.
 * @typedef {{ key: PythonLegendKey, name: LegendRowName, swatch: LegendSwatchIdentity }} PythonNamingRow
 */
/**
 * One parse of a mounted Result's feature Legend: Python's rows by key without their names, and each feature Legend
 * group's rows the naming rule reads (`pythonNamingRows`), which `namedPythonLegendRows` names.
 * @typedef {object} PythonLegendParse
 * @property {ReadonlyMap<PythonLegendKey, Omit<PythonLegendRow, 'name' | 'drawnName'>>} rows
 * @property {readonly (readonly PythonNamingRow[])[]} groups
 * @property {readonly Element[]} elements The rows of the feature Legend groups (`featureLegendRows`) it read.
 */

// The parse of Python's rows of a mounted Result's feature Legend, by Python's key; a Python row wins over an editor
// row of the same key, as the executor finds them. Its one reading of the rows' elements is named by
// `namedPythonLegendRows`, once or, for the names the next Generate writes, again (`nextGenerateLegendRows`).
/** @param {SVGSVGElement | null | undefined} svg @returns {PythonLegendParse} */
export const parsePythonLegendRows = (svg) => {
  /** @type {Map<PythonLegendKey, Omit<PythonLegendRow, 'name' | 'drawnName'>>} */
  const rows = new Map();
  const groups = getAllFeatureLegendGroups(svg);
  const elements = groups.flatMap((group) => Array.from(group.querySelectorAll('g[data-legend-key]')));
  const drawn = elements.map((row) => ({ row, editor: row.getAttribute('data-legend-owner') === 'direct-editor' }));
  const block = drawnBlockStroke(svg);
  const ruleLine = { stroke: block?.color, width: block?.width };
  [...drawn.filter(({ editor }) => !editor), ...drawn.filter(({ editor }) => editor)].forEach(({ row: element }) => {
    const swatch = getLegendEntrySwatch(element);
    const row = pythonLegendRow(element, swatch);
    if (!row.key || rows.has(row.key)) return;
    rows.set(row.key, {
      ...row,
      ruleLine: sameLegendLine({ stroke: pythonDrawnAttribute(swatch, 'stroke'), width: pythonDrawnAttribute(swatch, 'stroke-width') }, ruleLine)
    });
  });
  return { rows, groups: groups.map(pythonNamingRows), elements };
};

// Python's rows of one parse (`parsePythonLegendRows`) with their names (`addPythonLegendRowNames`). `written`: the
// rows the next Generate writes with another name than this Result's, by key (a rule row whose rule's caption changed,
// D-106), so an edit's key reads them by the names Generate gives them (OV-4940). A second naming of one parse reads
// no element.
/**
 * @param {PythonLegendParse} parse
 * @param {ReadonlyMap<PythonLegendKey, LegendRowName>} [written]
 * @returns {Map<PythonLegendKey, PythonLegendRow>}
 */
export const namedPythonLegendRows = ({ rows, groups }, written = new Map()) => {
  /** @type {Map<PythonLegendKey, Pick<PythonLegendRow, 'name' | 'drawnName'>>} */
  const names = new Map();
  groups.forEach((group) => addPythonLegendRowNames(group, names, written));
  return new Map([...rows].map(([key, { ruleLine, ...row }]) => [key, { ...row, ...(names.get(key) ?? { name: null, drawnName: null }), ruleLine }]));
};

// Python's rows of a mounted Result's feature Legend, by Python's key, named (`namedPythonLegendRows`) by `written`.
/**
 * @param {SVGSVGElement | null | undefined} svg
 * @param {ReadonlyMap<PythonLegendKey, LegendRowName>} [written]
 * @returns {Map<PythonLegendKey, PythonLegendRow>}
 */
export const pythonLegendRows = (svg, written) => namedPythonLegendRows(parsePythonLegendRows(svg), written);

// The three facts of a Legend row the naming rule reads and writes (D-09,
// legend-row-names.js), each read from the row at one place. Its name is what
// the user or Python wrote: the key a rename shows, else `data-legend-name`,
// which Python, a rule row's addition and a rename that keeps the key (a rule
// row named by its rule's caption) write where the name is not the key, else
// the key. Its swatch is what the row shows. Its drawn name is its text,
// which the executor writes (services/svg-result-ingestion.js) with
// `writeDrawnLegendRowName`.
/** @param {Element} row @returns {LegendRowName} */
export const legendRowName = (row) => /** @type {LegendRowName} */ (
  (row.hasAttribute(resultBaseAttribute('data-legend-key')) ? null : row.getAttribute('data-legend-name'))
    ?? String(row.getAttribute('data-legend-key') || '')
);
// `read`: how a paint is read; Python's swatch with `pythonDrawnAttribute`.
/**
 * @param {Element} row
 * @param {(element: Element | null | undefined, attribute: string) => string | null | undefined} [read]
 * @returns {LegendSwatchIdentity}
 */
export const legendRowSwatch = (row, read = (element, attribute) => element?.getAttribute(attribute)) => {
  const trackIndex = row.getAttribute('data-track-index');
  if (trackIndex !== null) return legendSwatch({ type: 'ring', trackIndex: Number(trackIndex) });
  const stops = Array.from(row.querySelectorAll('stop'));
  if (stops.length > 1) {
    return legendSwatch({ type: 'gradient', minColor: read(stops[0], 'stop-color'), maxColor: read(stops[stops.length - 1], 'stop-color') });
  }
  const swatch = getLegendEntrySwatch(row) || row.querySelector('path');
  return legendSwatch({ fill: read(swatch, 'fill'), stroke: read(swatch, 'stroke'), width: read(swatch, 'stroke-width') });
};
// A caption written with `<i>` is drawn as one tspan per run, italic runs with
// `font-style="italic"`, as Python draws it (`italic_markup_runs`, OV-2760);
// its drawn name reads back as that markup, so the naming pass and the Legend
// layout see the name Python drew.
/** @param {Element} row @returns {DrawnLegendName} */
export const drawnLegendRowName = (row) => {
  const label = row.querySelector('text');
  const runs = Array.from(label?.children || []);
  return /** @type {DrawnLegendName} */ (runs.length === 0
    ? String(label?.textContent ?? '')
    : runs.map((run) => (run.getAttribute('font-style') === 'italic' ? `<i>${run.textContent}</i>` : String(run.textContent ?? ''))).join(''));
};
/**
 * Draw `name` as the row's caption: a plain text, or one tspan per run of a caption written with `<i>`.
 * @param {Element} label The row's `<text>`.
 * @param {DrawnLegendName} name
 */
export const writeDrawnLegendRowName = (label, name) => {
  const runs = legendCaptionRuns(name);
  if (runs.length === 1 && !runs[0].italic) {
    label.textContent = runs[0].text;
    return;
  }
  label.textContent = '';
  runs.forEach((run) => {
    const span = label.ownerDocument.createElementNS('http://www.w3.org/2000/svg', 'tspan');
    if (run.italic) span.setAttribute('font-style', 'italic');
    span.textContent = run.text;
    label.appendChild(span);
  });
};

// The Legends a Result names its rows in: one, or the horizontal and the
// vertical copy of a Result that holds both. The rows of one are named
// together, in document order, as Python names the rows of its Legend table.
/** @param {{ querySelector: (selector: string) => Element | null } | null | undefined} svg @returns {Element[]} */
export const namedLegends = (svg) => {
  const legend = svg?.querySelector('#legend');
  if (!legend) return [];
  const copies = [legend.querySelector('#legend_horizontal'), legend.querySelector('#legend_vertical')];
  return copies[0] && copies[1] ? [copies[0], copies[1]] : [legend];
};

/**
 * What the editor intent says of the features a stroked Legend row reaches in
 * one Result; the row each feature is in gives the rest (`legendRowFeatureIds`).
 * @typedef {object} LegendRowReach
 * @property {readonly RenderedFeatureId[]} listedIds The features the row lists (`featureIds`, kept by older
 *   Sessions); when there are any, the row reaches only them.
 * @property {readonly RenderedFeatureId[]} namedIds The features a feature color edit names into the row.
 * @property {ReadonlyMap<RenderedFeatureId, StrokeFieldsSet>} ownStrokes The fields each feature's own stroke
 *   edits set (`ownStrokeFieldsOf`).
 */

/**
 * A stroke on a Legend row, or the part of it one feature shows.
 * @typedef {object} RowStroke
 * @property {string} strokeColor Empty: it sets no color.
 * @property {number | null} strokeWidth Null: it sets no width.
 */

/**
 * The part of a Legend row's stroke one feature shows.
 * @typedef {RowStroke & { renderedId: RenderedFeatureId }} RowFeatureStroke
 */

/**
 * The key of the Legend row each feature a Result draws is in (`drawnFeatureRowKeys` in
 * specific-color-rules.js): null for none, undefined while it is not known.
 * @typedef {Iterable<readonly [RenderedFeatureId, PythonLegendKey | null | undefined]>} FeatureRowKeys
 */

// The features a stroke on a Legend row reaches in one Result (R3, PD-OI-066,
// OV-123, OV-288): the features the row lists, else the features a feature
// color edit names into the row and the features in the row, by the key of
// the row each feature is in (`featureRows`), never by a color: two rows of
// one color keep their own features (Owner 2026-11-14). A row the Result does
// not draw (`rowKey` null) reaches no feature by its row, as Generate draws it
// (OV-1987). A feature whose row is not known yet is `pending`: the executor
// keeps what it shows (services/svg-result-ingestion.js). What the rows give
// each feature they reach is `legendRowsFeatureStrokes`'.
// The key a stroke on the Legend row `key` reaches features by in one Result
// (`legendRowFeatureIds`): the key where the Result shows the row, a row
// Python drew or one the editor added (a rule committed live), as
// `pythonLegendRows` reads the Result's rows; else null. The executor reads it
// on the Result it styles, the feature popup on the displayed Result.
/**
 * @param {ReadonlyMap<PythonLegendKey, PythonLegendRow>} rows The Result's rows (`pythonLegendRows`).
 * @param {PythonLegendKey} key
 * @returns {PythonLegendKey | null}
 */
export const legendStrokeRowKey = (rows, key) => (rows.has(key) ? key : null);

/**
 * @param {Pick<LegendRowReach, 'listedIds' | 'namedIds'>} reach
 * @param {PythonLegendKey | null} rowKey The row's key where this Result shows the row (`legendStrokeRowKey`),
 *   else null.
 * @param {FeatureRowKeys} featureRows
 * @returns {{ reached: RenderedFeatureId[], pending: RenderedFeatureId[] }}
 */
export const legendRowFeatureIds = ({ listedIds, namedIds }, rowKey, featureRows) => {
  const listed = new Set(listedIds);
  const named = new Set(namedIds);
  /** @type {Set<RenderedFeatureId>} */
  const reached = new Set();
  /** @type {Set<RenderedFeatureId>} */
  const pending = new Set();
  for (const [id, key] of featureRows) {
    if (!id) continue;
    if (listed.size > 0 ? listed.has(id) : named.has(id) || (rowKey !== null && key === rowKey)) reached.add(id);
    else if (listed.size === 0 && rowKey !== null && key === undefined) pending.add(id);
  }
  return { reached: [...reached], pending: [...pending] };
};

// The fields each feature's own stroke edits set, from (feature, edit) pairs:
// a field any edit of a feature sets is its own. The compile reads it from the
// Result's feature stroke operations, Load from the saved feature stroke edits.
/**
 * @param {Iterable<readonly [RenderedFeatureId, unknown]>} edits
 * @returns {Map<RenderedFeatureId, StrokeFieldsSet>}
 */
export const ownStrokeFieldsOf = (edits) => {
  /** @type {Map<RenderedFeatureId, StrokeFieldsSet>} */
  const own = new Map();
  for (const [id, edit] of edits) own.set(id, eitherFieldsSet(own.get(id) || NO_STROKE_FIELDS, strokeFieldsSet(edit)));
  return own;
};

/** @type {StrokeFieldsSet} */
const NO_STROKE_FIELDS = Object.freeze({ color: false, width: false });

/** @param {StrokeFieldsSet} left @param {StrokeFieldsSet} right @returns {StrokeFieldsSet} */
const eitherFieldsSet = (left, right) => ({ color: left.color || right.color, width: left.width || right.width });

// A Legend row's saved stroke edit (`legendStrokeOverrides`) as the row's
// stroke; Load and the feature popup read a row's stroke by it.
/**
 * @param {unknown} edit
 * @returns {RowStroke}
 */
export const savedRowStroke = (edit) => {
  const { strokeColor, strokeWidth } = /** @type {{ strokeColor?: unknown, strokeWidth?: unknown }} */ (edit && typeof edit === 'object' ? edit : {});
  return { strokeColor: String(strokeColor ?? '').trim(), strokeWidth: normalizeStrokeWidth(strokeWidth) };
};

// The order the compile styles Legend rows in: the rows with a Legend color,
// then the other stroked rows. The executor strokes features in this order,
// and Load and the feature popup read the rows in it
// (`legendRowsFeatureStrokes`).
/**
 * @param {readonly string[]} colored The keys of the rows with a Legend color (`legendColorOverrides`).
 * @param {readonly string[]} stroked The keys of the rows with a Legend stroke (`legendStrokeOverrides`).
 * @returns {Set<string>}
 */
export const styledLegendCaptions = (colored, stroked) => new Set([...colored, ...stroked]);

/**
 * A stroke on a Legend row and what it reaches in one Result (`legendRowFeatureIds`).
 * @typedef {object} RowStrokeReach
 * @property {LegendRowReach} reach
 * @property {RowStroke} stroke
 * @property {PythonLegendKey | null} rowKey The row's key where this Result shows the row (`legendStrokeRowKey`).
 * @property {FeatureRowKeys} featureRows
 */

// The one rule of the stroke a feature shows from its Legend rows (D-62,
// OV-4370, OV-4372; the Owner's GUI rule that the explicit per-element
// setting wins): the rows that reach the feature, in the compile's order
// (`styledLegendCaptions`), each give the fields they set, a later row's field
// winning; a field the feature's own stroke edit sets stays the feature's; a
// field neither sets is Python's. A feature whose row is not known yet is
// `pending` and gets the same from the rows it may be in: the executor keeps
// what it shows. A feature given no field is left out. The executor strokes
// by it, Load records by it, and the feature popup shows by it.
/**
 * @param {Iterable<RowStrokeReach>} rows In the compile's order.
 * @returns {{ reached: RowFeatureStroke[], pending: RowFeatureStroke[] }}
 */
export const legendRowsFeatureStrokes = (rows) => {
  /** @typedef {{ own: StrokeFieldsSet, shown: RowStroke }} Layered */
  /** @type {Map<RenderedFeatureId, Layered>} */
  const reached = new Map();
  /** @type {Map<RenderedFeatureId, Layered>} */
  const pending = new Map();
  /** @param {Map<RenderedFeatureId, Layered>} byId @param {RenderedFeatureId} id @param {RowStroke} stroke @param {StrokeFieldsSet | undefined} own */
  const layer = (byId, id, stroke, own) => {
    const known = byId.get(id);
    byId.set(id, {
      own: eitherFieldsSet(known?.own || NO_STROKE_FIELDS, own || NO_STROKE_FIELDS),
      shown: { strokeColor: stroke.strokeColor || known?.shown.strokeColor || '', strokeWidth: stroke.strokeWidth ?? known?.shown.strokeWidth ?? null }
    });
  };
  for (const { reach, stroke, rowKey, featureRows } of rows) {
    const ids = legendRowFeatureIds(reach, rowKey, featureRows);
    ids.reached.forEach((id) => layer(reached, id, stroke, reach.ownStrokes.get(id)));
    ids.pending.forEach((id) => layer(pending, id, stroke, reach.ownStrokes.get(id)));
  }
  /** @param {Map<RenderedFeatureId, Layered>} byId @returns {RowFeatureStroke[]} */
  const left = (byId) => [...byId].flatMap(([renderedId, { own, shown }]) => {
    const strokeColor = own.color ? '' : shown.strokeColor;
    const strokeWidth = own.width ? null : shown.strokeWidth;
    return strokeColor || strokeWidth !== null ? [{ renderedId, strokeColor, strokeWidth }] : [];
  });
  return { reached: left(reached), pending: left(pending) };
};

/**
 * The anchor of a Legend entry: its text position, else its swatch position.
 * @param {Element | null | undefined} entryGroup
 */
export const legendEntryAnchor = (entryGroup) => {
  const groupOffset = parseTransformXY(entryGroup?.getAttribute?.('transform'));
  const target = entryGroup?.querySelector?.('text') || getLegendEntrySwatch(entryGroup);
  const targetOffset = parseTransformXY(target?.getAttribute?.('transform'));
  return { x: groupOffset.x + targetOffset.x, y: groupOffset.y + targetOffset.y };
};

/**
 * A row of a Result's shown feature Legend group, as the Result holds it.
 * @typedef {object} ResultLegendRow
 * @property {PythonLegendKey} key The row's key: Python's (the record a rename keeps), else an editor row's own.
 * @property {ShownLegendKey} shownKey The key the row shows.
 * @property {LegendRowName} name The row's name (`legendRowName`).
 * @property {DrawnLegendName} drawnName The name the Legend draws for it.
 * @property {LegendSwatchIdentity} swatch The swatch it shows (`legendRowSwatch`).
 * @property {PythonLegendKey | null} recordedKey Python's key that a rename keeps as a record; null without one.
 * @property {boolean} editor A row the Legend editor added.
 * @property {boolean} pythonShown Python drew it shown, merged or not: a row a rule commit retired is not.
 * @property {boolean} shown The row shows.
 * @property {boolean} merged The naming pass hides it: an earlier row has its name and its swatch (D-28).
 * @property {SwatchColor} color The fill its swatch shows.
 * @property {SwatchColor | null} pythonColor The fill Python drew on its swatch (`pythonLegendRow`).
 * @property {number} xPos
 * @property {number} yPos
 */

// The rows of a Result's shown feature Legend group in their visual order
// (row-major anchors); null without a Legend. The Legend entry owner lists
// and names them from the drawing's intent.
/** @param {SVGSVGElement | null | undefined} svg @returns {ResultLegendRow[] | null} */
export const resultLegendRows = (svg) => {
  const group = getVisibleFeatureLegendGroup(svg);
  if (!group) return null;
  return Array.from(group.querySelectorAll('g[data-legend-key]')).flatMap((row) => {
    const shownKey = /** @type {ShownLegendKey} */ (String(row.getAttribute('data-legend-key') || ''));
    if (!shownKey) return [];
    const anchor = legendEntryAnchor(row);
    const recordedKey = row.getAttribute(resultBaseAttribute('data-legend-key'));
    return [{
      key: pythonLegendKey(row),
      shownKey,
      name: legendRowName(row),
      swatch: legendRowSwatch(row),
      drawnName: drawnLegendRowName(row),
      recordedKey: recordedKey === null ? null : /** @type {PythonLegendKey} */ (recordedKey),
      editor: row.getAttribute('data-legend-owner') === 'direct-editor',
      // A merged row is Python's shown row the naming pass hides (D-35).
      pythonShown: pythonShowsLegendRow(row),
      shown: legendRowShown(row),
      merged: row.hasAttribute(LEGEND_MERGED_ROW),
      color: /** @type {SwatchColor} */ (getLegendEntrySwatch(row)?.getAttribute('fill') || '#cccccc'),
      pythonColor: pythonLegendRow(row).color,
      xPos: anchor.x,
      yPos: anchor.y
    }];
  }).sort((a, b) => {
    const yDelta = a.yPos - b.yPos;
    if (Math.abs(yDelta) >= 1) return yDelta;
    const xDelta = a.xPos - b.xPos;
    return Math.abs(xDelta) >= 1 ? xDelta : a.shownKey.localeCompare(b.shownKey, undefined, { sensitivity: 'base' });
  });
};

/**
 * What the editor shows for a Legend row instead of its key: the row's name,
 * and the name the Legend draws for it (its name while the row is hidden);
 * and what a typed name is matched with: whether the row shows, and its
 * swatch and fill.
 * @typedef {{ name: LegendRowName, drawnName: DrawnLegendName, shown: boolean, merged: boolean, swatch: LegendSwatchIdentity, color: SwatchColor }} ShownLegendRowNames
 */

// The names of the rows of a Result's shown feature Legend group, by each
// row's key, in legend order. The Legend tab, the popups, and the dialogs show
// a row by its drawn name, never by its key (PD-OI-042 scenario revision 2).
/** @param {SVGSVGElement | null | undefined} svg @returns {Map<PythonLegendKey, ShownLegendRowNames>} */
export const shownLegendRowNames = (svg) => new Map((resultLegendRows(svg) || []).map((row) => [
  row.key,
  {
    name: row.name,
    drawnName: row.shown && row.drawnName ? row.drawnName : /** @type {DrawnLegendName} */ (/** @type {string} */ (row.name)),
    shown: row.shown,
    merged: row.merged,
    swatch: row.swatch,
    color: row.color
  }
]));

/**
 * @param {Element} entryGroup
 * @param {number} xPos
 * @param {number} yPos
 */
export const moveLegendEntryToAnchor = (entryGroup, xPos, yPos) => {
  if (!Number.isFinite(xPos) || !Number.isFinite(yPos)) return false;
  const current = legendEntryAnchor(entryGroup);
  const deltaX = xPos - current.x;
  const deltaY = yPos - current.y;
  if (Math.abs(deltaX) < 1e-6 && Math.abs(deltaY) < 1e-6) return false;
  if (entryGroup.hasAttribute?.('transform')) {
    const groupOffset = parseTransformXY(entryGroup.getAttribute('transform'));
    entryGroup.setAttribute(
      'transform',
      `translate(${groupOffset.x + deltaX}, ${groupOffset.y + deltaY})`
    );
    return true;
  }
  const transformedChildren = Array.from(entryGroup.querySelectorAll?.('[transform]') || []);
  if (transformedChildren.length === 0) {
    entryGroup.setAttribute('transform', `translate(${deltaX}, ${deltaY})`);
    return true;
  }
  transformedChildren.forEach((node) => {
    const position = parseTransformXY(node.getAttribute('transform'));
    node.setAttribute('transform', `translate(${position.x + deltaX}, ${position.y + deltaY})`);
  });
  return true;
};

/**
 * Legend entries in the default order (D-08): the generated entries ranked by
 * the generated order (a renamed entry ranks by its generated caption),
 * followed by the other entries in their current order. Without a generated
 * order, null.
 * @template {{ caption?: unknown, originalCaption?: unknown }} T
 * @param {readonly T[] | null | undefined} entries
 * @param {readonly unknown[] | null | undefined} generatedOrder
 * @returns {T[] | null}
 */
export const defaultLegendEntryOrder = (entries, generatedOrder) => {
  /** @type {Map<string, number>} */
  const rank = new Map();
  (Array.isArray(generatedOrder) ? generatedOrder : []).forEach((caption) => {
    const key = String(caption ?? '').trim();
    if (key && !rank.has(key)) rank.set(key, rank.size);
  });
  if (rank.size === 0) return null;
  const list = Array.isArray(entries) ? entries : [];
  return [
    ...list.filter((entry) => rank.has(legendEntryKey(entry)))
      // Both ranks exist: the filter above keeps the ranked entries.
      .sort((left, right) => /** @type {number} */ (rank.get(legendEntryKey(left))) - /** @type {number} */ (rank.get(legendEntryKey(right)))),
    ...list.filter((entry) => !rank.has(legendEntryKey(entry)))
  ];
};

/**
 * The row keys of a Result's default order (D-08, OV-47): its generated
 * inventory, followed by the keys of the other entries in their current
 * order. A Result applies it through `orderLegendEntries`, which skips the
 * keys it does not draw.
 * @param {readonly { caption?: unknown, originalCaption?: unknown }[]} entries
 * @param {readonly string[]} inventory
 * @returns {PythonLegendKey[]}
 */
export const defaultLegendKeyOrder = (entries, inventory) => {
  const generated = new Set(inventory);
  return /** @type {PythonLegendKey[]} */ ([...new Set([
    ...inventory,
    ...entries.map(legendEntryKey).filter((key) => !generated.has(key))
  ])].filter(Boolean));
};

/**
 * Whether Legend entries are in an edited order, not the default order (D-08).
 * Generate replays an edited order; the extraction of a Generate keeps the
 * generated order only while an edited order is replayed.
 * @template {{ caption?: unknown, originalCaption?: unknown }} T
 * @param {readonly T[]} entries
 * @param {readonly unknown[] | null | undefined} generatedOrder
 */
export const isLegendOrderEdited = (entries, generatedOrder) => {
  const defaultOrder = defaultLegendEntryOrder(entries, generatedOrder);
  return defaultOrder !== null && defaultOrder.some((entry, index) => entry !== entries[index]);
};

/**
 * @param {Element | null | undefined} targetGroup
 * @returns {Element[]}
 */
const legendEntryGroups = (targetGroup) => {
  const direct = Array.from(targetGroup?.children || []).filter(
    (child) => String(child.tagName || '').toLowerCase() === 'g' && child.hasAttribute?.('data-legend-key')
  );
  return direct.length > 0
    ? direct
    : Array.from(targetGroup?.querySelectorAll?.('g[data-legend-key]') || []);
};


// One Legend group's entries in slot order (row-major anchor order).
/** @param {Element | null | undefined} targetGroup */
const legendEntriesInSlotOrder = (targetGroup) => legendEntryGroups(targetGroup)
  .map((entryGroup, index) => ({ entryGroup, index, anchor: legendEntryAnchor(entryGroup) }))
  .sort((left, right) => {
    const yDelta = left.anchor.y - right.anchor.y;
    if (Math.abs(yDelta) >= 1) return yDelta;
    return left.anchor.x - right.anchor.x || left.index - right.index;
  });

// Whether the group's entries listed in the order already follow it.
/**
 * @param {readonly { entryGroup: Element }[]} positioned
 * @param {ReadonlyMap<string, number>} rank
 */
const followsOrder = (positioned, rank) => {
  const listed = positioned
    .map(({ entryGroup }) => rank.get(pythonLegendKey(entryGroup)))
    .filter((value) => value !== undefined);
  return listed.every((value, index) => index === 0 || listed[index - 1] < value);
};

/**
 * Put one Legend group's entries in the requested order of row keys (a
 * renamed row ranks by its key, as two rows may show one name). The shown
 * entries keep the group's shown slots (row-major anchor order) and receive
 * them in the new order; a hidden entry takes no slot and stays where it is
 * (OV-3607). Keys missing from the order follow in their current order.
 * Live Sort and Move and the Generate replay of the order (D-08) share this.
 * With `keepFollowed`, a group whose listed entries already follow the order
 * keeps its order, so the entries the order does not list keep their places:
 * a displayed batch Result draws entries that the order, read from another
 * Result, does not list (D-07, B18).
 * Returns whether any entry moved or changed document order.
 * @param {Element} targetGroup
 * @param {readonly unknown[] | null | undefined} captionOrder
 * @param {{ keepFollowed?: boolean }} [options]
 */
export const orderLegendEntries = (targetGroup, captionOrder, { keepFollowed = false } = {}) => {
  const entryGroups = legendEntryGroups(targetGroup);
  if (entryGroups.length < 2) return false;
  /** @type {Map<string, number>} */
  const rank = new Map();
  (Array.isArray(captionOrder) ? captionOrder : []).forEach((caption) => {
    const key = String(caption ?? '').trim();
    if (key && !rank.has(key)) rank.set(key, rank.size);
  });
  const caption = pythonLegendKey;
  const positioned = legendEntriesInSlotOrder(targetGroup);
  if (keepFollowed && followsOrder(positioned, rank)) return false;
  const ordered = positioned
    .map((item, slot) => ({ ...item, slot }))
    .sort((left, right) => {
      // `rank.has` holds in the branch that reads `rank.get`.
      const leftRank = rank.has(caption(left.entryGroup)) ? /** @type {number} */ (rank.get(caption(left.entryGroup))) : Infinity;
      const rightRank = rank.has(caption(right.entryGroup)) ? /** @type {number} */ (rank.get(caption(right.entryGroup))) : Infinity;
      return leftRank === rightRank ? left.slot - right.slot : leftRank - rightRank;
    });
  const slots = positioned.filter(({ entryGroup }) => legendRowShown(entryGroup)).map(({ anchor }) => anchor);
  let changed = false;
  ordered.filter(({ entryGroup }) => legendRowShown(entryGroup)).forEach(({ entryGroup }, slot) => {
    const { x, y } = slots[slot];
    changed = moveLegendEntryToAnchor(entryGroup, x, y) || changed;
  });
  ordered.forEach(({ entryGroup }, index) => {
    if (entryGroups[index] !== entryGroup) changed = true;
    targetGroup.appendChild(entryGroup);
  });
  return changed;
};
