// @ts-check
// A drawing's Legend draft as Python's rows: the listed and dormant entries, Python's keys of the generated and the
// deleted rows, and the row a style addresses by its key. The Generate compiler (`compilePlanBundle` in
// app/candidate-render.js) and the feature popup read the rows through `draftLegendRows`, and the request projection
// reads the edits Python draws from the same rows (`legendEditConfigLeaves`): the renames, deletions, and order of
// the rows Python draws, and the canvas padding, as the config leaves `objects.legends.row_names`,
// `objects.legends.hidden_rows`, `objects.legends.row_order`, and `canvas.padding` (gbdraw/config/models/objects.py
// and canvas.py read them; issue #1427, PD-OI-114 scenario revision 2).
import {
  getVisibleFeatureLegendGroup, pythonLegendKey, pythonLegendRows, pythonOrderedLegendRows, resultLegendRows
} from './legend-svg.js';
import { resultLegendRowContexts, resultsRuleRowKeys } from './specific-color-rules.js';
import { legendEntryKey } from './drawing/paint.js';
import { refitFieldsBeforeStep } from './setting-application.js';
/** @import { PythonLegendKey, PythonLegendRow } from './legend-svg.js' */
/** @import { DrawingResults, SpecificColorRule } from './specific-color-rules.js' */
/** @import { CanvasPadding } from './drawing/canvas.js' */
/** @import { HistoryChangeLike, RefitField } from './setting-application.js' */

/**
 * A Legend entry as the compile reads it: a listed, deleted, or dormant row
 * (`LegendEntry`), or one a Session saved. Every field is unvalidated.
 * @typedef {{ caption?: unknown, originalCaption?: unknown, color?: unknown, xPos?: unknown, yPos?: unknown, featureIds?: unknown }} LegendEntryInput
 */

/**
 * A Legend entry after `normalizedLegendEntries`.
 * @typedef {{ caption: string, originalCaption: string, color: string, xPos: number | null, yPos: number | null, featureIds: readonly string[] }} NormalizedLegendEntry
 */

/**
 * The Legend lists of a draft, as the compile and the request projection read them.
 * @typedef {object} DraftLegendLists
 * @property {readonly (LegendEntryInput | null | undefined)[]} [legendEntries]
 * @property {readonly (LegendEntryInput | null | undefined)[]} [deletedLegendEntries]
 * @property {readonly (LegendEntryInput | null | undefined)[]} [dormantLegendEntries]
 * @property {readonly string[]} [originalLegendOrder] The shown Result's generated inventory (Python's keys).
 */

/** @param {unknown} value */
const text = (value) => String(value ?? '').trim();

/** @typedef {string & { readonly __brand: 'LegendRowId' }} LegendRowId A Legend list row's identity on this page. */

// The identity of a Legend list row on this page (OV-3070), which the Legend list keys its rows by: the id of the
// row's key. A rename that keeps the key (a row of Python's) keeps it; a rule commit that gives a row a new key (a
// rule row's rename, OV-645, OV-660) moves it to the new key (`rekeyLegendRowIds`), and the old key keeps it too, so
// a restore that brings the old key back (Undo, Load) finds the row's id again. An id belongs to the key it was last
// moved to while that key is listed. Never the row's caption, which a rename writes, or its place, which a rename
// can change. Not saved: a Session and a History step name rows by their keys.
// The Legend list reads `legendRowIds` in a computed (app/legend.js), so these maps are written inside it. The writes
// are deterministic: the maps are not reactive (no dependency, no new run), and a new id a read gives a key is that
// key's id from then on, so reading the same keys again gives the same ids.
/** @type {Map<PythonLegendKey, LegendRowId>} */
const rowIdOfKey = new Map();
/** @type {Map<LegendRowId, PythonLegendKey>} The key each id belongs to. */
const keyOfRowId = new Map();
let rowIdCount = 0;

/** @param {PythonLegendKey} key @param {LegendRowId} id */
const giveRowId = (key, id) => {
  rowIdOfKey.set(key, id);
  keyOfRowId.set(id, key);
  return id;
};
/** @param {PythonLegendKey} key */
const newRowId = (key) => giveRowId(key, /** @type {LegendRowId} */ (`legend-row-${++rowIdCount}`));

/**
 * The ids of a Legend list's rows, given their keys (`legendEntryKey`) in the list's order. A key whose id belongs
 * to another listed key gets a new id; a second row of one key (no writer lists one) gets its first row's id with
 * its count.
 * @param {readonly PythonLegendKey[]} keys
 * @returns {LegendRowId[]}
 */
export const legendRowIds = (keys) => {
  const listed = new Set(keys);
  /** @type {Map<LegendRowId, number>} */
  const seen = new Map();
  return keys.map((key) => {
    const known = rowIdOfKey.get(key);
    const owner = known && keyOfRowId.get(known);
    const id = !known || (owner !== key && owner && listed.has(owner)) ? newRowId(key) : giveRowId(key, known);
    const count = seen.get(id) ?? 0;
    seen.set(id, count + 1);
    return count === 0 ? id : /** @type {LegendRowId} */ (`${id}-${count}`);
  });
};

/**
 * Moves the ids of re-keyed rows to their new keys (old key to new key, all at once).
 * @param {ReadonlyMap<PythonLegendKey, PythonLegendKey>} moves
 */
export const rekeyLegendRowIds = (moves) => {
  const ids = [...moves].map(([from, to]) => /** @type {const} */ ([to, rowIdOfKey.get(from) ?? newRowId(from)]));
  ids.forEach(([to, id]) => giveRowId(to, id));
};

/**
 * @param {readonly (LegendEntryInput | null | undefined)[] | null | undefined} entries
 * @returns {NormalizedLegendEntry[]}
 */
export const normalizedLegendEntries = (entries) => (
  Array.isArray(entries)
    ? entries.map((entry) => ({
        caption: text(entry?.caption),
        originalCaption: entry ? legendEntryKey(entry) : '',
        color: text(entry?.color),
        xPos: Number.isFinite(Number(entry?.xPos)) ? Number(entry.xPos) : null,
        yPos: Number.isFinite(Number(entry?.yPos)) ? Number(entry.yPos) : null,
        featureIds: Object.freeze([
          ...new Set((Array.isArray(entry?.featureIds) ? entry.featureIds : []).map(text).filter(Boolean))
        ])
      })).filter((entry) => entry.caption)
    : []
);

// The draft's Legend rows: the listed and the dormant entries, Python's keys
// of the generated and the deleted rows, and the row a style addresses by its
// row key (a key of `legendColorOverrides` or `legendStrokeOverrides`, never
// the name the row shows: two rows may show one name); null for a deleted row.
// The compile and the feature popup read the rows through it, so a deleted
// row's stroke reaches no feature in either.
/** @param {DraftLegendLists} legend */
export const draftLegendRows = ({
  legendEntries = [], deletedLegendEntries = [], dormantLegendEntries = [], originalLegendOrder = []
}) => {
  const currentEntries = normalizedLegendEntries(legendEntries);
  const originalCaptions = new Set(
    (Array.isArray(originalLegendOrder) ? originalLegendOrder : []).map(text).filter(Boolean)
  );
  /** @type {ReadonlySet<string>} */
  const deletedCaptions = new Set(
    (Array.isArray(deletedLegendEntries) ? deletedLegendEntries : [])
      .flatMap((entry) => (entry ? [legendEntryKey(entry)] : []))
      .filter((caption) => originalCaptions.has(caption))
  );
  // OV-120: a renamed row an earlier Generate hid (GC off, Show Depth off)
  // waits in the drawing; this Result may draw it again or still leave it out.
  // A type named by its own key waits too (V-OD27): Python gives that name to
  // the type's "other" row while it draws no row of the type.
  const shownOriginals = new Set(currentEntries.map((entry) => entry.originalCaption));
  const dormantEntries = normalizedLegendEntries(dormantLegendEntries)
    .filter((entry) => !shownOriginals.has(entry.originalCaption) && !deletedCaptions.has(entry.originalCaption));
  const dormantOriginals = new Set(dormantEntries.map((entry) => entry.originalCaption));
  const entriesByKey = new Map([...dormantEntries, ...currentEntries].map(entry => [entry.originalCaption, entry]));
  /** @param {string} key */
  const styledRow = (key) => {
    if (deletedCaptions.has(key)) return null;
    const dormant = dormantOriginals.has(key);
    return {
      entry: entriesByKey.get(key), dormant, isOriginal: dormant || originalCaptions.has(key), targetCaption: /** @type {PythonLegendKey} */ (key)
    };
  };
  return { currentEntries, originalCaptions, deletedCaptions, dormantEntries, styledRow };
};

/** The config leaves of the Legend row edits and the canvas padding (gbdraw/config/models). */
export const LEGEND_EDIT_CONFIG_PATHS = Object.freeze(/** @type {const} */ ({
  rowNames: 'objects.legends.row_names',
  hiddenRows: 'objects.legends.hidden_rows',
  rowOrder: 'objects.legends.row_order',
  canvasPadding: 'canvas.padding'
}));

/**
 * The config leaves a request carries for a drawing's Legend row edits and canvas padding. A leaf is present only
 * when it is not empty, so a drawing without these edits sends the request it sent before them: the renamed rows
 * Python draws and the dormant renames (`[key, name]`), the deleted rows Python draws, the rows Python draws in their
 * edited order (only when the order is edited), all by key, and the padding (top, right, bottom, left, px; only when
 * a side is not 0).
 * @typedef {{
 *   'objects.legends.row_names'?: Array<[PythonLegendKey, string]>,
 *   'objects.legends.hidden_rows'?: PythonLegendKey[],
 *   'objects.legends.row_order'?: PythonLegendKey[],
 *   'canvas.padding'?: [number, number, number, number]
 * }} LegendEditConfigLeaves
 */

/**
 * The draft a request projects into `LegendEditConfigLeaves`. `pythonRowKeys`: the keys of the rows Python drew, by
 * which a row is Python's and not the editor's, in the order the drawing's Results show them (`pythonLegendRowKeys`);
 * `orderEdited`: whether the listed order is the user's own, as the
 * order acts recorded it (`legendOrderEdited` of the paint slice). `results`: what the drawing holds of its Results, in
 * which their rule rows are keyed (`DrawingResults`: each Result's features, its type colors, and Python's rows of it,
 * `pythonRowsOfResults`); the rule rows are those of any Result (`resultsRuleRowKeys`). With a catalog they do not
 * change with the shown Result. Without one (`drawingDrawnResults`: a Session older than 40 until its first Generate)
 * `results` holds the shown Result alone, so the rule rows, and the leaves, are the shown Result's keys (OV-3807).
 * @typedef {DraftLegendLists & { rules: readonly Partial<SpecificColorRule>[], results: DrawingResults,
 *   canvasPadding: Readonly<CanvasPadding>, pythonRowKeys: readonly string[], orderEdited: boolean }} LegendEditDraft
 */

/**
 * What one Result's SVG text holds of Python's Legend rows: their keys (`resultLegendRows`; the editor's own rows left
 * out) and Python's rows by key with the fill Python drew (`pythonLegendRows`, as the live draft reads the mounted
 * Result).
 * @typedef {{ keys: readonly PythonLegendKey[], rows: ReadonlyMap<PythonLegendKey, PythonLegendRow> }} ResultPythonRows
 */

/**
 * A Result's SVG text parsed: its `<svg>` root, or null for a text that has none (a parser error).
 * @param {string} content
 * @param {typeof DOMParser} parser
 * @returns {SVGSVGElement | null}
 */
const svgOfText = (content, parser) => {
  const root = new parser().parseFromString(content, 'image/svg+xml').documentElement;
  // An `image/svg+xml` document's root element is the Result's `<svg>`.
  return root.localName === 'svg' ? /** @type {SVGSVGElement} */ (/** @type {Element} */ (root)) : null;
};

/**
 * @param {SVGSVGElement | null} svg
 * @returns {ResultPythonRows}
 */
const pythonRowsOfSvg = (svg) => ({
  keys: (resultLegendRows(svg) ?? []).filter((row) => !row.editor).map((row) => row.key), rows: pythonLegendRows(svg)
});

// The rows of the Results the last call read, by their text: a Result is parsed again only when its text changed
// (a six-Result batch of 2.7 MB took about 60 ms to parse in Chromium).
/** @type {Map<string, ResultPythonRows>} */
let rowsByResultText = new Map();

/**
 * Python's rows of each Result of a drawing, by index (none for a Result without text).
 * @param {readonly { content?: unknown }[]} results
 * @param {typeof DOMParser} [parser]
 * @returns {ResultPythonRows[]}
 */
const resultPythonRows = (results, parser = globalThis.DOMParser) => {
  /** @type {Map<string, ResultPythonRows>} */
  const read = new Map();
  const rows = results.map(({ content }) => {
    if (typeof content !== 'string') return { keys: [], rows: new Map() };
    const known = read.get(content) ?? rowsByResultText.get(content) ?? pythonRowsOfSvg(svgOfText(content, parser));
    read.set(content, known);
    return known;
  });
  rowsByResultText = read;
  return rows;
};

/**
 * Python's rows of each Result of a drawing, by key with the fill Python drew, in which a request keys the rule rows
 * of that Result (`DrawingResults.pythonRowsByResult`).
 * @param {readonly { content?: unknown }[]} results
 * @param {typeof DOMParser} [parser]
 * @returns {ReadonlyMap<PythonLegendKey, PythonLegendRow>[]}
 */
export const pythonRowsOfResults = (results, parser) => resultPythonRows(results, parser).map(({ rows }) => rows);

/**
 * Python's rows of one Result, read from its SVG when a reader first reads them (`ResultSvgReader.rowsOf`).
 * @implements {ReadonlyMap<PythonLegendKey, PythonLegendRow>}
 */
class PythonRowsOnRead {
  /** @type {() => ReadonlyMap<PythonLegendKey, PythonLegendRow>} */
  #read;
  /** @type {ReadonlyMap<PythonLegendKey, PythonLegendRow> | null} */
  #rows = null;

  /** @param {() => ReadonlyMap<PythonLegendKey, PythonLegendRow>} read */
  constructor(read) {
    this.#read = read;
  }

  /** @returns {ReadonlyMap<PythonLegendKey, PythonLegendRow>} */
  get #held() {
    this.#rows ??= this.#read();
    return this.#rows;
  }

  get size() { return this.#held.size; }

  /** @param {PythonLegendKey} key */
  get(key) { return this.#held.get(key); }

  /** @param {PythonLegendKey} key */
  has(key) { return this.#held.has(key); }

  keys() { return this.#held.keys(); }

  values() { return this.#held.values(); }

  entries() { return this.#held.entries(); }

  [Symbol.iterator]() { return this.#held[Symbol.iterator](); }

  /**
   * @param {(value: PythonLegendRow, key: PythonLegendKey, map: ReadonlyMap<PythonLegendKey, PythonLegendRow>) => void} callback
   * @param {unknown} [thisArg]
   */
  forEach(callback, thisArg) { this.#held.forEach(callback, thisArg); }
}

/**
 * One Load's reader of its Results' SVG texts. Each text is parsed once, when a reader of that Load first needs it,
 * and every reader shares the parse: the request's Legend edits read the shown Result (`svgOf`), and the rule rows
 * read Python's rows of each Result (`rowsOf`), which a Load whose rules key no row never parses.
 * @typedef {{
 *   svgOf: (content: string) => SVGSVGElement | null,
 *   rowsOf: (results: readonly { content?: unknown }[]) => ReadonlyMap<PythonLegendKey, PythonLegendRow>[]
 * }} ResultSvgReader
 */

/**
 * @param {typeof DOMParser} [parser]
 * @returns {ResultSvgReader}
 */
export const resultSvgReader = (parser = globalThis.DOMParser) => {
  /** @type {Map<string, SVGSVGElement | null>} */
  const parsed = new Map();
  /** @param {string} content */
  const svgOf = (content) => {
    if (!parsed.has(content)) parsed.set(content, svgOfText(content, parser));
    return /** @type {SVGSVGElement | null} */ (parsed.get(content));
  };
  /** @type {Map<string, ReadonlyMap<PythonLegendKey, PythonLegendRow>>} */
  const rowsByText = new Map();
  /** @param {string} content */
  const rowsOfText = (content) => {
    const known = rowsByText.get(content) ?? pythonRowsOfSvg(svgOf(content)).rows;
    rowsByText.set(content, known);
    return known;
  };
  return {
    svgOf,
    rowsOf: (results) => results.map(({ content }) => (typeof content === 'string'
      ? new PythonRowsOnRead(() => rowsOfText(content)) : new Map()))
  };
};

/**
 * `keys` with each key of `placed` that it lacks (and `skip` does not hold) right after the key `placed` lists before
 * it, first when none: a row keeps its place among the rows it is shown with.
 * @template {string} K
 * @param {readonly K[]} keys
 * @param {readonly K[]} placed
 * @param {ReadonlySet<string>} [skip]
 * @returns {K[]}
 */
const withPlacedKeys = (keys, placed, skip = new Set()) => {
  const merged = [...keys];
  let at = 0;
  placed.forEach((key) => {
    const index = merged.indexOf(key);
    if (index >= 0) at = index + 1;
    else if (!skip.has(key)) merged.splice(at++, 0, key);
  });
  return merged;
};

/**
 * The edited order of a drawing's Legend rows, by key: the one order a request sends Python (`legendEditConfigLeaves`)
 * and the executor replays on each Result of the next draw (`compileDirectEditorMutationPlan`), so the two draw every
 * Result of a batch alike (OV-4482). `listed`: the keys of the listed rows in the user's order. A row only another
 * Result draws (a key of `pythonRowKeys` that the shown Result's inventory and the deleted rows lack) stays where that
 * Result shows it (`withPlacedKeys`); the shown Result's rows and the deleted ones are the editor's to place. When
 * every key of `pythonRowKeys` is in the shown Result's inventory or deleted (a single Result, or a live edit of the
 * shown Result, whose compile passes no keys) the order is `listed`.
 * @template {string} K
 * @param {readonly K[]} listed
 * @param {Pick<DraftLegendLists, 'originalLegendOrder' | 'deletedLegendEntries'> & { pythonRowKeys: readonly string[] }} drawing
 * @returns {K[]}
 */
export const editedLegendRowOrder = (listed, { pythonRowKeys, originalLegendOrder = [], deletedLegendEntries = [] }) => {
  const editorPlaced = new Set([...originalLegendOrder, ...deletedLegendEntries.flatMap((entry) => (entry ? [legendEntryKey(entry)] : []))]);
  return withPlacedKeys(listed, /** @type {readonly K[]} */ (pythonRowKeys), editorPlaced);
};

/**
 * The keys of the Legend rows Python drew in a drawing: the shown Result's inventory and the rows Python drew in every
 * Result of the drawing, so that a request, and the check whether a step changed what Python draws, name the same rows
 * whichever Result of a batch is shown. A Result's text may lag behind edits on its mounted root (R1); the keys are
 * the recorded Python keys, which edits do not change, and the shown Result's inventory covers its rows. A row the
 * inventory lacks stands where its Result shows it (`withPlacedKeys`): a Result's text holds the order its rows were
 * last shown in, which the edited order keeps for the rows the shown Result does not draw (`editedLegendRowOrder`).
 * @param {readonly string[]} inventory The shown Result's inventory (`originalLegendOrder`).
 * @param {readonly { content?: unknown }[]} results The drawing's Results.
 * @param {typeof DOMParser} [parser]
 * @returns {PythonLegendKey[]}
 */
export const pythonLegendRowKeys = (inventory, results, parser) => resultPythonRows(results, parser).reduce(
  (keys, { keys: drawn }) => withPlacedKeys(keys, drawn), [...new Set(/** @type {readonly PythonLegendKey[]} */ (inventory))]
);

/**
 * The one projection of a drawing's Legend row edits and canvas padding into the config leaves Python draws them
 * from (Generate's request and the automatic rerender's). A row is named by its Python key (`originalCaption`),
 * never by its caption. Only rows Python drew (`pythonRowKeys`) are Python's: an editor row stays the Web's.
 * A rule's row is renamed through its rule's caption, which the color table carries, so its name is not sent. The
 * canvas padding is sent as the slice holds it (R7): its writer keeps only sides the canvas draws (D-59).
 * @param {LegendEditDraft} draft
 * @returns {LegendEditConfigLeaves}
 */
export const legendEditConfigLeaves = ({ rules, results, canvasPadding, pythonRowKeys, orderEdited, ...legend }) => {
  const rows = draftLegendRows({ ...legend, originalLegendOrder: pythonRowKeys });
  const ruleRowKeys = resultsRuleRowKeys(resultLegendRowContexts({ rules: [...rules], originalLegendOrder: [...rows.originalCaptions] }, results));
  const pythonRows = rows.currentEntries.filter((entry) => rows.originalCaptions.has(entry.originalCaption));
  const key = (/** @type {NormalizedLegendEntry} */ entry) => /** @type {PythonLegendKey} */ (entry.originalCaption);
  // A dormant rename (OV-120) is sent too: Python names the row when it draws it, and a type's name names its
  // "other" row while a captioned rule draws some of its features (`apply_legend_row_edits`).
  const names = [...pythonRows.filter((entry) => entry.caption !== entry.originalCaption), ...rows.dormantEntries]
    .filter((entry) => !ruleRowKeys.has(key(entry)))
    .map((entry) => /** @type {[PythonLegendKey, string]} */ ([key(entry), entry.caption]));
  const hidden = /** @type {PythonLegendKey[]} */ ([...rows.deletedCaptions]);
  const order = orderEdited ? editedLegendRowOrder(pythonRows.map(key), { ...legend, pythonRowKeys }) : [];
  const sides = /** @type {[number, number, number, number]} */ ([canvasPadding.top, canvasPadding.right, canvasPadding.bottom, canvasPadding.left]);
  /** @type {LegendEditConfigLeaves} */
  const leaves = {};
  if (names.length) leaves[LEGEND_EDIT_CONFIG_PATHS.rowNames] = names;
  if (hidden.length) leaves[LEGEND_EDIT_CONFIG_PATHS.hiddenRows] = hidden;
  if (order.length) leaves[LEGEND_EDIT_CONFIG_PATHS.rowOrder] = order;
  if (sides.some((side) => side !== 0)) leaves[LEGEND_EDIT_CONFIG_PATHS.canvasPadding] = sides;
  return leaves;
};

// A drawing whose Results the leaves read nothing of.
/** @type {DrawingResults} */
const NO_RESULTS = Object.freeze({ renderedFeaturesByResult: [], palette: {} });

/**
 * What Python draws and sizes of a Legend draft and its canvas padding, as the request's config leaves carry it
 * (`legendEditConfigLeaves`), with a rule row's name too: without rules the projection names every renamed row
 * Python draws, and a rule row's name reaches Python through its rule. The color rules' captions and what they match
 * are part of it (OV-2556: a Legend rename of a feature type row can write rules of the new name, which Python draws as
 * a row the request's leaves do not name). Colors, strokes, and the rows only the Web draws are not part of it.
 * @param {Readonly<Record<RefitField, unknown>> & DrawnRowsOfDrawing} draft
 * @returns {string}
 */
const drawnLegendKey = ({ legendEntries, deletedLegendEntries, dormantLegendEntries, legendOrderEdited, rules, originalLegendOrder, pythonRowKeys, canvasPadding }) => {
  // The paint lists reach `legendEditConfigLeaves` under these local names, and it only reads them. The paint intent
  // writer guard does not follow a local name, so this read-only use is not in its reader list (`SLICE_READERS`).
  /** @type {readonly (LegendEntryInput | null | undefined)[]} */
  const listed = Array.isArray(legendEntries) ? legendEntries : [];
  /** @type {readonly (LegendEntryInput | null | undefined)[]} */
  const deleted = Array.isArray(deletedLegendEntries) ? deletedLegendEntries : [];
  /** @type {readonly (LegendEntryInput | null | undefined)[]} */
  const dormant = Array.isArray(dormantLegendEntries) ? dormantLegendEntries : [];
  // History captures the canvas slice (`CANVAS_SLICE.capture`), four numbers; a step without it holds none.
  const padding = /** @type {Readonly<CanvasPadding>} */ (
    canvasPadding && typeof canvasPadding === 'object' ? canvasPadding : { top: 0, right: 0, bottom: 0, left: 0 });
  /** @type {readonly (Partial<SpecificColorRule> | null | undefined)[]} */
  const ruleRows = Array.isArray(rules) ? rules : [];
  // No rules, so no rule row is keyed: no Result's state is read.
  return JSON.stringify([legendEditConfigLeaves({
    rules: [], results: NO_RESULTS, canvasPadding: padding,
    legendEntries: listed, deletedLegendEntries: deleted, dormantLegendEntries: dormant,
    originalLegendOrder, pythonRowKeys, orderEdited: legendOrderEdited === true
  }), ruleRows.map((rule) => [rule?.feat, rule?.qual, rule?.val, rule?.cap])]);
};

/**
 * The rows of a drawing a step is compared by, as its request names them: the shown Result's inventory, and Python's
 * rows of every Result of the drawing (`pythonLegendRowKeys`).
 * @typedef {{ originalLegendOrder: readonly string[], pythonRowKeys: readonly string[] }} DrawnRowsOfDrawing
 */

/**
 * Whether a History step of the shown drawing changed what Python draws and sizes of its Legend rows or its canvas
 * padding (`drawnLegendKey`): a rename (a rule row's too), a deletion, a Restore, a Move, a Sort, or a padding change,
 * and the Undo or Redo of one; not a color or stroke edit. On a figure drawn to a requested size such a step asks the
 * automatic rerender to fit the figure again (PD-OI-114 rev 2, Q-D1 A).
 * @param {readonly HistoryChangeLike[] | null | undefined} changes The step's changes.
 * @param {'undo' | 'redo' | undefined} direction Undefined for the step's commit.
 * @param {Readonly<Record<RefitField, unknown>> & DrawnRowsOfDrawing} current The drawing's values as the step left
 *   them, and its rows as its request names them.
 */
export const stepRefitsDrawnLegend = (changes, direction, current) => {
  const other = refitFieldsBeforeStep(changes, current, direction === 'undo');
  return other !== null && drawnLegendKey(current) !== drawnLegendKey({
    ...other, originalLegendOrder: current.originalLegendOrder, pythonRowKeys: current.pythonRowKeys
  });
};

/** @param {unknown} value @returns {value is string} */
const isRowText = (value) => typeof value === 'string' && value.trim() !== '';

/**
 * The Legend row edit and canvas padding leaves a request carries, by path: its `configOverrides` leaf (a Web
 * request), else its full `config`'s (a CLI or Python Session's request holds the whole config). The one reader of
 * the leaves in a stored request. A leaf of another shape is no edit: Python refuses it, so no Result drew it.
 * @param {unknown} renderRequest
 * @returns {LegendEditConfigLeaves}
 */
export const readLegendEditLeaves = (renderRequest) => {
  const options = /** @type {{ diagramOptions?: { configOverrides?: unknown, config?: unknown } } | null} */ (
    renderRequest && typeof renderRequest === 'object' ? renderRequest : null
  )?.diagramOptions;
  const overrides = options?.configOverrides && typeof options.configOverrides === 'object' ? options.configOverrides : {};
  /** @param {string} path @returns {unknown} */
  const leaf = (path) => {
    if (Object.hasOwn(overrides, path)) return /** @type {Record<string, unknown>} */ (overrides)[path];
    /** @type {unknown} */
    let value = options?.config;
    for (const segment of path.split('.')) {
      value = value && typeof value === 'object' && !Array.isArray(value) && Object.hasOwn(value, segment)
        ? /** @type {Record<string, unknown>} */ (value)[segment] : undefined;
    }
    return value;
  };
  /** @param {unknown} value @returns {PythonLegendKey[]} */
  const keys = (value) => (Array.isArray(value) && value.every(isRowText) ? /** @type {PythonLegendKey[]} */ ([...value]) : []);
  const names = leaf(LEGEND_EDIT_CONFIG_PATHS.rowNames);
  const padding = leaf(LEGEND_EDIT_CONFIG_PATHS.canvasPadding);
  /** @type {LegendEditConfigLeaves} */
  const leaves = {};
  if (Array.isArray(names) && names.length
    && names.every((pair) => Array.isArray(pair) && pair.length === 2 && isRowText(pair[0]) && isRowText(pair[1]))) {
    leaves[LEGEND_EDIT_CONFIG_PATHS.rowNames] = names.map(([key, name]) => /** @type {[PythonLegendKey, string]} */ ([key, name]));
  }
  const hidden = keys(leaf(LEGEND_EDIT_CONFIG_PATHS.hiddenRows));
  if (hidden.length) leaves[LEGEND_EDIT_CONFIG_PATHS.hiddenRows] = hidden;
  const order = keys(leaf(LEGEND_EDIT_CONFIG_PATHS.rowOrder));
  if (order.length) leaves[LEGEND_EDIT_CONFIG_PATHS.rowOrder] = order;
  if (Array.isArray(padding) && padding.length === 4
    && padding.every((side) => typeof side === 'number' && Number.isFinite(side) && side >= 0) && padding.some((side) => side !== 0)) {
    leaves[LEGEND_EDIT_CONFIG_PATHS.canvasPadding] = /** @type {[number, number, number, number]} */ ([...padding]);
  }
  return leaves;
};

/**
 * A row of Python's as a Session's `editorState.legend` lists it: no color, since the Result owns its
 * swatch (`LegendEntry` of services/drawing/paint.js, OV-282).
 * @typedef {{ caption: string, originalCaption: PythonLegendKey, xPos: number, yPos: number, featureIds: string[] }} LeafLegendEntry
 */

/**
 * The Web editor state of a drawing whose Session holds its Legend row edits and canvas padding only as request
 * leaves (a CLI or Python Session): the Legend lists (`editorState.legend`: the rows Python shows, in their order,
 * with their names; the hidden rows; Python's order of its rows) when a Legend leaf is set and the shown Result has
 * a Legend, and the padding (`ui.canvasPadding`) when it is set. Python drew the leaves into the Result, so the
 * rows and order are read from it, and the names and hidden rows from the leaves.
 * @typedef {object} LeafEditorState
 * @property {{ entries: LeafLegendEntry[], deletedEntries: LeafLegendEntry[], originalOrder: PythonLegendKey[] } | null} legend
 * @property {CanvasPadding | null} canvasPadding
 */

/**
 * @param {LegendEditConfigLeaves} leaves `readLegendEditLeaves` of the drawing's request.
 * @param {SVGSVGElement | null} svg The drawing's shown Result.
 * @returns {LeafEditorState}
 */
export const editorStateOfLegendEditLeaves = (leaves, svg) => {
  const sides = leaves[LEGEND_EDIT_CONFIG_PATHS.canvasPadding];
  const canvasPadding = sides ? { top: sides[0], right: sides[1], bottom: sides[2], left: sides[3] } : null;
  const names = new Map(leaves[LEGEND_EDIT_CONFIG_PATHS.rowNames] ?? []);
  const hidden = leaves[LEGEND_EDIT_CONFIG_PATHS.hiddenRows] ?? [];
  const group = getVisibleFeatureLegendGroup(svg);
  const rows = (resultLegendRows(svg) ?? []).filter((row) => !row.editor);
  if (!group || rows.length === 0 || (names.size === 0 && hidden.length === 0 && !leaves[LEGEND_EDIT_CONFIG_PATHS.rowOrder])) {
    return { legend: null, canvasPadding };
  }
  const hiddenKeys = new Set(hidden);
  /** @param {typeof rows[number]} row @returns {LeafLegendEntry} */
  const entryOf = (row) => ({
    caption: names.get(row.key) ?? row.key, originalCaption: row.key, xPos: row.xPos, yPos: row.yPos, featureIds: []
  });
  const rowOf = new Map(rows.map((row) => [row.key, row]));
  return {
    legend: {
      entries: rows.filter((row) => row.pythonShown && !hiddenKeys.has(row.key)).map(entryOf),
      deletedEntries: [...hiddenKeys].flatMap((key) => { const row = rowOf.get(key); return row ? [entryOf(row)] : []; }),
      originalOrder: [...new Set(pythonOrderedLegendRows(group).map(pythonLegendKey))]
    },
    canvasPadding
  };
};
