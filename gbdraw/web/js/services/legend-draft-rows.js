// @ts-check
// A drawing's Legend draft as Python's rows: the listed and dormant entries, Python's keys of the generated and the
// deleted rows, and the row a style addresses by its key. The Generate compiler (`compilePlanBundle` in
// app/candidate-render.js) and the feature popup read the rows through `draftLegendRows`, and the request projection
// reads the edits Python draws from the same rows (`legendEditConfigLeaves`): the renames, deletions, and order of
// the rows Python draws, and the canvas padding, as the config leaves `objects.legends.row_names`,
// `objects.legends.hidden_rows`, `objects.legends.row_order`, and `canvas.padding` (gbdraw/config/models/objects.py
// and canvas.py read them; issue #1427, PD-OI-114 scenario revision 2).
import {
  getVisibleFeatureLegendGroup, pythonLegendKey, pythonLegendRows, pythonOrderedLegendRows, resultLegendRows, resultSvgRoot
} from './legend-svg.js';
import {
  isRuleRowKey, landedLegendRowKeys, legendRowRules, legendRowRulesByKey, resultLegendRowContexts, resultsRuleRowKeys, resultsRuleRows, reviseLegendRowRules, rulesWrittenAs,
  writtenLegendCaption
} from './specific-color-rules.js';
import { legendEntryKey } from './drawing/paint.js';
import { refitFieldsBeforeStep } from './setting-application.js';
/** @import { PythonLegendKey, PythonLegendRow, ResultLegendRow } from './legend-svg.js' */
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
 * @property {LegendRowsByKey | readonly LegendRowsByKey[]} [pythonRows] Python's rows of the drawing's Results by key,
 *   with the names a Legend edit's key reads them by (`pythonLegendRows`), where the reader has them; a row of the
 *   inventory without one is read by its key alone. A reader of every Result of a batch gives each Result's rows apart,
 *   since one row may be drawn under another name in each ("X (2)" beside a second row named X, "X" alone), and Python
 *   lands an edit's key in each Result alone (`apply_legend_row_edits`).
 */
/** @typedef {ReadonlyMap<PythonLegendKey, Pick<PythonLegendRow, 'name' | 'drawnName'>>} LegendRowsByKey */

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
        // The caption as the Result writes it (`writtenLegendCaption`): a rename's name and an editor row's name, live
        // and in the request, also where a Session saved it raw (OV-4626).
        caption: writtenLegendCaption(entry?.caption),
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
// row's stroke reaches no feature in either. A deleted row is kept under the
// key it was deleted by while that key lands on a row the drawing draws
// (`deletedRowKeys`), so the compile hides the row it lands on and the request
// sends it.
/** @param {DraftLegendLists} legend */
export const draftLegendRows = ({
  legendEntries = [], deletedLegendEntries = [], dormantLegendEntries = [], originalLegendOrder = [], pythonRows
}) => {
  const currentEntries = normalizedLegendEntries(legendEntries);
  const originalCaptions = new Set(
    (Array.isArray(originalLegendOrder) ? originalLegendOrder : []).map(text).filter(Boolean)
  );
  // Every deleted row's key: a stroke lands on none of the rows they land on, also on a Result whose rows no longer
  // have the key (a type key deleted before a captioned rule split the type; OV-293, OV-4670).
  const deletedKeys = Object.freeze((Array.isArray(deletedLegendEntries) ? deletedLegendEntries : [])
    .flatMap((entry) => (entry ? [legendEntryKey(entry)] : [])));
  const deletedCaptions = deletedRowKeys(deletedKeys, originalCaptions, pythonRows);
  // OV-120: a renamed row an earlier Generate hid (GC off, Show Depth off)
  // waits in the drawing; this Result may draw it again or still leave it out.
  // A type named by its own key waits too (V-OD27): Python gives that name to
  // the type's "other" row while it draws no row of the type.
  const shownOriginals = new Set(currentEntries.map((entry) => entry.originalCaption));
  const dormantEntries = normalizedLegendEntries(dormantLegendEntries)
    .filter((entry) => !shownOriginals.has(entry.originalCaption) && !deletedCaptions.has(entry.originalCaption));
  const dormantOriginals = new Set(dormantEntries.map((entry) => entry.originalCaption));
  // The renames the compile sends, in the order the executor lands them (`legendEditRows`): a listed row of the
  // inventory under another name, then the dormant renames. The Legend tab names a row by the last one of its own key.
  const nameEdits = Object.freeze([
    ...currentEntries.filter((entry) => originalCaptions.has(entry.originalCaption) && entry.caption !== entry.originalCaption),
    ...dormantEntries
  ]);
  const entriesByKey = new Map([...dormantEntries, ...currentEntries].map(entry => [entry.originalCaption, entry]));
  /** @param {string} key */
  const styledRow = (key) => {
    if (deletedCaptions.has(key)) return null;
    const dormant = dormantOriginals.has(key);
    return {
      entry: entriesByKey.get(key), dormant, isOriginal: dormant || originalCaptions.has(key), targetCaption: /** @type {PythonLegendKey} */ (key)
    };
  };
  return { currentEntries, originalCaptions, deletedCaptions, deletedKeys, dormantEntries, nameEdits, styledRow };
};

// Whether a reader gave each Result's rows apart (a batch's Results) or one Result's (`DraftLegendLists.pythonRows`).
/**
 * @param {DraftLegendLists['pythonRows']} pythonRows
 * @returns {pythonRows is readonly LegendRowsByKey[]}
 */
const rowsOfEachResult = (pythonRows) => Array.isArray(pythonRows);

// The keys of the deleted rows that land on a row the drawing draws, read by Python's landing (`landedLegendRowKeys`,
// D-76, D-77), the one reading of a Legend edit's key: a key of a drawn row, a row's name, or a type key on its
// "other" row while the drawing draws no row of the type key. The rows are the inventory's, by key, with Python's
// rows of each Result where the reader has them; a key is read in each Result alone, and kept when it lands on a row
// of any. A key that lands on no row is no edit Python draws.
/**
 * @param {readonly string[]} deletedKeys the keys of the deleted entries
 * @param {ReadonlySet<string>} inventory
 * @param {DraftLegendLists['pythonRows']} pythonRows
 * @returns {ReadonlySet<string>}
 */
const deletedRowKeys = (deletedKeys, inventory, pythonRows) => {
  const keys = [...new Set(deletedKeys)];
  const byResult = rowsOfEachResult(pythonRows) ? pythonRows : [pythonRows ?? new Map()];
  const landed = (byResult.length > 0 ? byResult : [new Map()]).map((rowsOfResult) => {
    /** @type {Map<PythonLegendKey, Pick<PythonLegendRow, 'name' | 'drawnName'>>} */
    const rows = new Map([...inventory].map((key) => [/** @type {PythonLegendKey} */ (key), { name: null, drawnName: null }]));
    rowsOfResult.forEach((row, key) => rows.set(key, row));
    return landedLegendRowKeys(rows, keys);
  });
  return new Set(keys.filter((_, at) => landed.some((each) => each[at].length > 0)));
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
    const known = read.get(content) ?? rowsByResultText.get(content) ?? pythonRowsOfSvg(resultSvgRoot(content, parser));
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
    if (!parsed.has(content)) parsed.set(content, resultSvgRoot(content, parser));
    return /** @type {SVGSVGElement | null} */ (parsed.get(content));
  };
  /** @param {string} content */
  const rowsOfText = (content) => pythonRowsOfSvg(svgOf(content)).rows;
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
  // Python's rows of each Result, in which a deleted row's key lands (`deletedRowKeys`).
  const rows = draftLegendRows({ ...legend, originalLegendOrder: pythonRowKeys, pythonRows: results.pythonRowsByResult ?? [] });
  const ruleRowKeys = resultsRuleRowKeys(resultLegendRowContexts({ rules: [...rules], originalLegendOrder: [...rows.originalCaptions] }, results));
  const pythonRows = rows.currentEntries.filter((entry) => rows.originalCaptions.has(entry.originalCaption));
  const key = (/** @type {NormalizedLegendEntry} */ entry) => /** @type {PythonLegendKey} */ (entry.originalCaption);
  // A dormant rename (OV-120) is sent too: Python names the row when it draws it, and a type's name names its
  // "other" row while a captioned rule draws some of its features (`apply_legend_row_edits`).
  const names = rows.nameEdits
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
 * swatch (`LegendEntry` of services/drawing/paint.js, OV-282); `dormant` marks a rename of a row by another key, as
 * Save writes it (`buildModeSliceData`).
 * @typedef {{ caption: string, originalCaption: PythonLegendKey, xPos: number, yPos: number, featureIds: string[],
 *   dormant?: true }} LeafLegendEntry
 */

/**
 * The Web editor state of a drawing whose Session holds its Legend row edits and canvas padding only as request
 * leaves (a CLI or Python Session): the Legend lists (`editorState.legend`: the rows Python shows, in their order,
 * with their names, then the renames of rows by another key; the hidden rows; Python's order of its rows; whether the
 * order is the user's) when a Legend leaf is set and a Result of the drawing draws a feature Legend row (the shown one
 * may draw none), and the padding (`ui.canvasPadding`) when it is set. Python drew the
 * leaves into the Results, so the rows and order are read from them, and the names and hidden rows from the leaves.
 * Each name and hidden row is kept under the key it was written with, as the editor keeps a Web edit, and lands on
 * the rows Python's reading of that key lands on in each Result of the drawing (`landedLegendRowKeys`, D-76, D-77):
 * a key of no drawn row (a type key while a captioned rule draws some of its features) hides or names the rows it
 * lands on, so the next Generate sends Python the same leaf and the executor draws what Python drew. A key that
 * lands on no row of any Result is dropped, as Python ignores it; a key numbered by the name Python drew on rule rows
 * ("X (2)") is held under those rows' ids, as Python lands it on them in every Result of a batch (D-118); one that
 * lands only on rows another Result of a batch draws is kept as that Result shows it (a hidden row, or a rename of a
 * row the shown Result does not list), so a Load keeps the names and hides of every Result (D-106 addendum 4 (2)).
 * The shown Result's rows and order are listed as it shows them; an order leaf that lands on a row of any Result marks the order the user's
 * (`orderEdited`), so the next request sends the order of every Result's rows as Python drew them
 * (`editedLegendRowOrder`).
 * @typedef {object} LeafEditorState
 * @property {{ entries: LeafLegendEntry[], deletedEntries: LeafLegendEntry[], originalOrder: PythonLegendKey[],
 *   orderEdited: boolean } | null} legend
 * @property {CanvasPadding | null} canvasPadding
 */

/**
 * @param {LegendEditConfigLeaves} leaves `readLegendEditLeaves` of the drawing's request.
 * @param {SVGSVGElement | null} svg The drawing's shown Result.
 * @param {readonly (SVGSVGElement | null)[]} [otherSvgs] The drawing's other Results, in their order.
 * @returns {LeafEditorState}
 */
export const editorStateOfLegendEditLeaves = (leaves, svg, otherSvgs = []) => {
  const sides = leaves[LEGEND_EDIT_CONFIG_PATHS.canvasPadding];
  const canvasPadding = sides ? { top: sides[0], right: sides[1], bottom: sides[2], left: sides[3] } : null;
  const names = new Map(leaves[LEGEND_EDIT_CONFIG_PATHS.rowNames] ?? []);
  const hidden = [...new Set(leaves[LEGEND_EDIT_CONFIG_PATHS.hiddenRows] ?? [])];
  const order = leaves[LEGEND_EDIT_CONFIG_PATHS.rowOrder] ?? [];
  // Python's rows of each Result, the shown one first: a row of a key is read where the shown Result draws it. The
  // shown Result may draw no feature Legend (a record without features) while another Result draws the edited rows.
  const results = [svg, ...otherSvgs].flatMap((each, at) => (at > 0 && !each ? [] : [{
    rows: (resultLegendRows(each) ?? []).filter((row) => !row.editor), pythonRows: each ? pythonLegendRows(each) : new Map()
  }]));
  const rows = results[0].rows;
  if (results.every((each) => each.rows.length === 0) || (names.size === 0 && hidden.length === 0 && order.length === 0)) {
    return { legend: null, canvasPadding };
  }
  const group = getVisibleFeatureLegendGroup(svg);
  const landed = landedLeafRows(results);
  /** @param {PythonLegendKey} rowKey */
  const pythonRowOf = (rowKey) => results.map(({ pythonRows }) => pythonRows.get(rowKey)).find(Boolean);
  /** @param {PythonLegendKey} rowKey The first drawn row of the key, the shown Result's first. */
  const drawnRowOf = (rowKey) => results.map((each) => each.rows.find((drawn) => drawn.key === rowKey)).find(Boolean);
  // A key that lands on rule rows only by the name they were drawn with ("X (2)", whose number differs between the
  // Results of a batch) is those rows' edit: Python lands it on them in every Result (`batch_legend_row_edits`, D-118),
  // so it is held under their ids, as an edit keyed by their ids is. One that lands on them by the name their rules
  // write stays the key's, as it reaches every row of those rules in every Result (Python's reading).
  const numbered = (/** @type {{ key: PythonLegendKey, keys: readonly PythonLegendKey[] }} */ { key, keys }) => keys
    .every((rowKey) => isRuleRowKey(rowKey) && /** @type {string | null | undefined} */ (pythonRowOf(rowKey)?.name) !== key);
  const deleted = [...new Map(landed(hidden).flatMap((each) => (numbered(each)
    ? each.keys.flatMap((rowKey) => {
      const row = drawnRowOf(rowKey);
      return row ? [{ key: rowKey, keys: [rowKey], row }] : [];
    })
    : [each])).map((each) => [each.key, each])).values()];
  const hiddenKeys = new Set(deleted.flatMap(({ keys }) => keys));
  // A name of a key that is not a drawn row's, nor hidden, is a dormant rename (OV-120) on the rows it lands on; a
  // numbered one names those rows by their ids. Load folds both into the rules' captions (`ruleRowNamesFolded`, D-106).
  const renamed = landed([...names.keys()].filter((key) => !rows.some((row) => row.key === key) && !hidden.includes(key)));
  const namedRuleRows = new Set(renamed.filter(numbered).flatMap(({ keys }) => keys));
  const dormant = renamed.filter((each) => !numbered(each));
  // The rows a numbered name or hide is held under: each takes the name Python drew on it (`entryOf`).
  const rowIdKeys = new Set([...namedRuleRows, ...deleted.map(({ key }) => key).filter((key) => !hidden.includes(key))]);
  // The name Python drew on each row: every name lands by the rows' names before the edits, the later one of the
  // list winning on a row (`apply_legend_row_edits`), so a row's own name, or a numbered name's, that a later name of
  // another key reaches (`rule:A -> Y` or `X (1) -> Y`, then `X -> Z` on the rows written X) is the later one; the
  // shown Result's reading wins on a row every Result draws.
  const nameLeaves = leaves[LEGEND_EDIT_CONFIG_PATHS.rowNames] ?? [];
  /** @type {Map<string, string>} */
  const drawnNames = new Map([...results].reverse().flatMap(({ pythonRows }) => landedLegendRowKeys(pythonRows, nameLeaves.map(([key]) => key))
    .flatMap((rowKeys, at) => rowKeys.map((rowKey) => /** @type {[string, string]} */ ([rowKey, nameLeaves[at][1]])))));
  /** @param {ResultLegendRow} row @param {PythonLegendKey} key @returns {LeafLegendEntry} */
  const entryOf = (row, key = row.key) => ({
    caption: (names.has(key) || rowIdKeys.has(key) ? drawnNames.get(key) ?? names.get(key) : undefined) ?? key,
    originalCaption: key, xPos: row.xPos, yPos: row.yPos, featureIds: []
  });
  const listed = rows.filter((row) => row.pythonShown && !hiddenKeys.has(row.key));
  // A rule row's name of a row the shown Result does not list (one only another Result draws), and a name keyed by a
  // drawn row's own key that another key hides (`X` hidden, `rule:A -> Y`), is a rename of that row by its id, which
  // Load folds into its rules as the listed row's.
  const listedKeys = new Set([...listed, ...deleted.map(({ key }) => ({ key }))].map(({ key }) => key));
  const unlisted = [...new Set([...namedRuleRows, ...[...names.keys()].filter((key) => hiddenKeys.has(key))])]
    .filter((rowKey) => !listedKeys.has(rowKey)).flatMap((rowKey) => {
      const row = drawnRowOf(rowKey);
      return row ? [{ key: rowKey, row }] : [];
    });
  return {
    legend: {
      entries: [
        ...listed.map((row) => entryOf(row)),
        ...[...dormant, ...unlisted].map(({ key, row }) => ({ ...entryOf(row, key), dormant: /** @type {const} */ (true) }))
      ],
      deletedEntries: deleted.map(({ key, row }) => entryOf(row, key)),
      // A hidden key on the rows of another key keeps its place in Python's order, before the first row it hides, as
      // a Web delete keeps its place in the inventory (`drawnInventory`), so the next request sends it.
      originalOrder: [...new Set((group ? pythonOrderedLegendRows(group) : []).map(pythonLegendKey).flatMap((rowKey) => [
        ...deleted.filter(({ key, row }) => row.key === rowKey && key !== rowKey).map(({ key }) => key), rowKey
      ]))],
      // Python drew the order leaf into every Result it lands in: the order is the user's own also where the shown
      // Result lists its rows in Python's order (rows only another Result draws), so the next request sends it.
      orderEdited: landed(order).length > 0
    },
    canvasPadding
  };
};

/**
 * A drawing's listed, hidden and dormant Legend rows and its row colors and strokes, as Load reads them
 * (`normalizeEditorStateData`).
 * @template {LegendEntryInput} E
 * @template S
 * @typedef {{ entries: readonly E[], deletedEntries: readonly E[], dormantEntries: readonly E[],
 *   colorOverrides: Readonly<Record<string, string>>, strokeOverrides: Readonly<Record<string, S>> }} SavedLegendLists
 */
/**
 * What Load holds of a drawing's saved Results: each Result's rendered features and the type colors they were drawn
 * in, in which its rule rows are keyed, and Python's rows of each Result (`ResultSvgReader.rowsOf`: read only when a
 * fold changes a row's name), on which each Legend edit landed at Load.
 * @typedef {Pick<DrawingResults, 'renderedFeaturesByResult' | 'palette'>
 *   & { pythonRowsByResult: readonly ReadonlyMap<PythonLegendKey, PythonLegendRow>[] }} SavedDrawnResults
 */
/**
 * The Legend edits of each kind that Load reads under the rows they landed on at Load, by their keys: the listed rows
 * (their order), the names (listed and dormant), the hidden rows, the colors and the strokes.
 * @typedef {{ listed: ReadonlyMap<string, readonly PythonLegendKey[]>, names: ReadonlyMap<string, readonly PythonLegendKey[]>,
 *   hidden: ReadonlyMap<string, readonly PythonLegendKey[]>, colors: ReadonlyMap<string, readonly PythonLegendKey[]>,
 *   strokes: ReadonlyMap<string, readonly PythonLegendKey[]> }} LandedLegendEditKeys
 */
/**
 * What the fold moved (`legendOfFoldedRuleRows`): the keys whose name moved to their rules; the rule rows the fold
 * gave new ids (`ids`, old id to new ids: a named `*` rule's row read into a copy for its type); and the other edits
 * read under the rows they landed on at Load, each edit under a moved id read under the new ids.
 * @typedef {{ keys: ReadonlySet<PythonLegendKey>, ids: ReadonlyMap<PythonLegendKey, readonly PythonLegendKey[]>,
 *   rekeys: LandedLegendEditKeys }} FoldedRuleRowNames
 */
/**
 * A drawing's saved rules with each rule row's name in its rule's caption (D-106).
 * @typedef {object} RuleRowNamesFolded
 * @property {Partial<SpecificColorRule>[]} rules The rules, each rule row's name in its caption.
 * @property {FoldedRuleRowNames} folded
 */
/**
 * A rule row's Legend name has one carrier, its rule's caption, as a rename made in the Web writes it
 * (`reviseLegendRowRules`: one copy per type for a named rule for every type of the type color value, the type its
 * row's id names while no match is known). Load reads into the rules, once, with the drawing's saved Results (in which
 * its rule rows are keyed, `resultsRuleRowKeys`), each name a listed, hidden or dormant row holds under a rule row's
 * key, and each name under a name rules write (`rulesWrittenAs`: every rule of that name, also one that draws no row
 * yet) that lands on rule rows only, in Python's rows of the saved Results (`landedLegendRowKeys` of every name's key,
 * by the rows' names before the edits, D-77). Every rule a written name lands on is read from the rules as saved, and all
 * these names are applied at once, so a name never lands on a caption another name of the same Load wrote; a later
 * name of the lists wins on a rule, and the names under a written name go first, so a row's own name wins (a CLI
 * Session's listed name already holds the name Python drew last on its row, `editorStateOfLegendEditLeaves`). A name
 * whose key lands on a type's or an "other" row, in any Result, stays that row's edit, which Python lands as before.
 * The request sends no name for a rule row (`legendEditConfigLeaves`). A row whose rules take no change keeps its
 * listed name. Every other edit keyed by a name a row was written with before or after the fold (a hide, color or
 * stroke under the old name, a dormant name that landed on another row under the new one, a numbered name Python drew
 * on a row of such a name) is read under the rows it landed on at Load, in Python's rows of each Result
 * (`landedLegendRowKeys`), so the fold moves no edit (D-106 addendum 6). A row the fold gives a new id (a copy of a
 * named `*` rule for its row's type now draws the row) takes every edit and the place of its old id (`ids`), and the
 * saved Results' row with it (`savedResultEdits`).
 * @param {{ rules: readonly Partial<SpecificColorRule>[], legend: SavedLegendLists<LegendEntryInput, unknown>,
 *   originalLegendOrder: readonly string[] }} saved
 * @param {SavedDrawnResults} drawn
 * @returns {RuleRowNamesFolded}
 */
export const ruleRowNamesFolded = ({ rules, legend, originalLegendOrder }, { renderedFeaturesByResult, palette, pythonRowsByResult }) => {
  const table = { originalLegendOrder: [...originalLegendOrder] };
  const contexts = resultLegendRowContexts({ ...table, rules: [...rules] }, { renderedFeaturesByResult, palette });
  const ruleRows = resultsRuleRows(contexts);
  const ruleRowKeys = new Set(ruleRows.map((row) => row.key));
  const keyOf = (/** @type {LegendEntryInput} */ entry) => /** @type {PythonLegendKey} */ (text(entry.originalCaption));
  const named = [...legend.entries, ...legend.deletedEntries, ...legend.dormantEntries]
    .filter((entry) => text(entry.caption) && text(entry.caption) !== keyOf(entry));
  /** @type {Set<PythonLegendKey>} */
  const keys = new Set();
  /** @type {Map<PythonLegendKey, PythonLegendKey[]>} */
  const ids = new Map();
  // The names under a written name, each on the rules as saved that write it, where its key lands on rule rows only;
  // a key that lands on a type's or an "other" row (in any Result) stays that row's edit, which Python lands as
  // before. Python's rows are read only when a rule writes such a key.
  const written = named.filter((entry) => !ruleRowKeys.has(keyOf(entry)) && rulesWrittenAs(rules, keyOf(entry)).length > 0);
  const landed = written.length === 0 ? [] : pythonRowsByResult.map((rows) => landedLegendRowKeys(rows, named.map(keyOf)));
  /** @type {Map<Partial<SpecificColorRule>, string>} */
  const captions = new Map();
  for (const entry of written) {
    const rows = landed.flatMap((byKey) => byKey[named.indexOf(entry)]);
    if (rows.length === 0 || !rows.every(isRuleRowKey)) continue;
    rulesWrittenAs(rules, keyOf(entry)).forEach((rule) => captions.set(rule, text(entry.caption)));
    keys.add(keyOf(entry));
  }
  const byWrittenName = rules.map((rule) => (captions.has(rule) ? { ...rule, cap: captions.get(rule) } : rule));
  // The names under a rule row's key, each on the rules its row draws (keyed by their selectors, never a caption).
  const folded = named.filter((entry) => ruleRowKeys.has(keyOf(entry))).reduce((current, entry) => {
    const key = keyOf(entry);
    const context = contexts.find((each) => legendRowRules(key, each).length > 0);
    if (!context) return current;
    const next = reviseLegendRowRules(/** @type {SpecificColorRule[]} */ (current), legendRowRules(key, { ...context, rules: current }), [key],
      () => ({ ...context, rules: current }), { cap: text(entry.caption) }, (row, patch) => ({ ...row, ...patch }));
    if (next.length === current.length && next.every((rule, at) => rule === current[at])) return current;
    keys.add(key);
    // The row's ids after the revision: those of the rules it wrote (a copy for the row's type draws the row now).
    /** @type {Set<Partial<SpecificColorRule>>} */
    const added = new Set(next.filter((rule) => !current.includes(rule)));
    const moved = [...legendRowRulesByKey({ ...context, rules: next })].filter(([, drawing]) => drawing.some((rule) => added.has(rule)))
      .map(([id]) => id);
    if (moved.length > 0 && !(moved.length === 1 && moved[0] === key)) ids.set(key, moved);
    return next;
  }, byWrittenName);
  return { rules: folded, folded: { keys, ids, rekeys: keys.size === 0 ? NO_LANDED_EDIT_KEYS : landedEditKeysOfFold(
    ruleRows, resultsRuleRows(resultLegendRowContexts({ ...table, rules: folded }, { renderedFeaturesByResult, palette })), ids, legend,
    pythonRowsByResult
  ) } };
};

/** @type {LandedLegendEditKeys} */
const NO_LANDED_EDIT_KEYS = Object.freeze({ listed: new Map(), names: new Map(), hidden: new Map(), colors: new Map(), strokes: new Map() });

// The edits under a name some rule row was written with before the fold and not after, or after and not before
// (`ruleRowNamesFolded`), or under a numbered name Python drew on a row written with such a name (`X (2)`, which the
// fold may leave unnumbered), each with the rows it landed on at Load, where those are not its own key: Python's
// landing (`landedLegendRowKeys`) of the edits of its kind over Python's rows of each Result. An edit under a rule
// row's id the fold changed (`ids`) is read under the new ids, the listed row too, and so is a row of such an id that
// an edit landed on by name.
/**
 * @param {readonly { key: PythonLegendKey, name: string }[]} before @param {readonly { key: PythonLegendKey, name: string }[]} after
 * @param {ReadonlyMap<PythonLegendKey, readonly PythonLegendKey[]>} ids
 * @param {SavedLegendLists<LegendEntryInput, unknown>} legend
 * @param {readonly ReadonlyMap<PythonLegendKey, PythonLegendRow>[]} pythonRowsByResult
 * @returns {LandedLegendEditKeys}
 */
const landedEditKeysOfFold = (before, after, ids, legend, pythonRowsByResult) => {
  const pair = (/** @type {{ key: PythonLegendKey, name: string }} */ row) => JSON.stringify([row.key, row.name]);
  const [beforePairs, afterPairs] = [before, after].map((rows) => new Set(rows.map(pair)));
  /** @type {Set<string>} */
  const changed = new Set([...before.filter((row) => !afterPairs.has(pair(row))), ...after.filter((row) => !beforePairs.has(pair(row)))]
    .map((row) => row.name));
  const names = new Set([...changed, ...pythonRowsByResult.flatMap((rows) => [...rows.values()])
    .flatMap((row) => (row.name !== null && row.drawnName !== null && changed.has(row.name) ? [row.drawnName] : []))]);
  const keyOf = (/** @type {LegendEntryInput} */ entry) => text(entry.originalCaption);
  /** @param {readonly string[]} editKeys The keys of the edits of one kind. @returns {[string, readonly PythonLegendKey[]][]} */
  const movedIds = (editKeys) => editKeys.flatMap((key) => {
    const moved = ids.get(/** @type {PythonLegendKey} */ (key));
    return moved ? [[key, moved]] : [];
  });
  /** @param {readonly string[]} editKeys The keys of the edits of one kind. @returns {Map<string, readonly PythonLegendKey[]>} */
  const landed = (editKeys) => {
    if (!editKeys.some((key) => names.has(key))) return new Map(movedIds(editKeys));
    const byResult = pythonRowsByResult.map((rows) => landedLegendRowKeys(rows, editKeys));
    return new Map([...editKeys.flatMap((key, at) => {
      const rows = [...new Set(byResult.flatMap((each) => each[at]).flatMap((row) => ids.get(row) ?? [row]))];
      return names.has(key) && rows.length > 0 && !(rows.length === 1 && rows[0] === key) ? [/** @type {[string, PythonLegendKey[]]} */ ([key, rows])] : [];
    }), ...movedIds(editKeys)]);
  };
  return {
    listed: new Map(movedIds(legend.entries.map(keyOf))),
    names: landed([...legend.entries.filter((entry) => text(entry.caption) !== keyOf(entry)), ...legend.dormantEntries].map(keyOf)),
    hidden: landed(legend.deletedEntries.map(keyOf)),
    colors: landed(Object.keys(legend.colorOverrides)),
    strokes: landed(Object.keys(legend.strokeOverrides))
  };
};

// The listed, hidden and dormant rows and the row colors and strokes after the fold (`ruleRowNamesFolded`): a listed or
// hidden row whose name moved to its rules named by its key, such a dormant name left out, so the rule's caption is
// the one carrier; each other edit the fold read under the rows it landed on at Load moved there (a listed row of a
// moved id to its place), a row's own edit of that kind kept (a dormant name moves onto the listed or hidden row of its
// row's key, but not onto a rule row: the rule's caption is that row's one name (D-106), and a dormant name keyed by the
// caption Python drew the row with stays dormant, which names the row by its rule's caption live and in the request).
/**
 * @template {LegendEntryInput} E
 * @template S
 * @param {SavedLegendLists<E, S>} legend @param {FoldedRuleRowNames} folded
 * @returns {{ entries: E[], deletedEntries: E[], dormantEntries: E[], colorOverrides: Record<string, string>, strokeOverrides: Record<string, S> }}
 */
export const legendOfFoldedRuleRows = (legend, { keys, rekeys }) => {
  const keyOf = (/** @type {E} */ entry) => /** @type {PythonLegendKey} */ (text(entry.originalCaption));
  /** @param {readonly E[]} entries */
  const named = (entries) => entries.map((entry) => (keys.has(keyOf(entry)) ? { ...entry, caption: entry.originalCaption } : entry));
  /** @param {E} entry @param {PythonLegendKey} row @returns {E} */
  const movedTo = (entry, row) => ({ ...entry, caption: text(entry.caption) === keyOf(entry) ? row : entry.caption, originalCaption: row });
  /**
   * @param {readonly E[]} rows @param {ReadonlyMap<string, readonly PythonLegendKey[]>} byKey
   * @param {ReadonlySet<string>} held The rows that keep their own entry of the kind.
   * @returns {E[]} Each entry at its place under the rows it landed on, a held row's own entry kept.
   */
  const movedEntries = (rows, byKey, held) => rows.flatMap((entry) => (byKey.get(keyOf(entry)) ?? [keyOf(entry)])
    .filter((row) => row === keyOf(entry) || !held.has(row)).map((row) => (row === keyOf(entry) ? entry : movedTo(entry, row))));
  const hidden = named(legend.deletedEntries);
  const deletedEntries = movedEntries(hidden, rekeys.hidden, new Set(hidden.map(keyOf)));
  const dormant = legend.dormantEntries.filter((entry) => !keys.has(keyOf(entry)));
  /** @param {readonly E[]} rows @returns {E[]} The rows, each unnamed one of a dormant name's row but a rule row named by it. */
  const takingDormantNames = (rows) => rows.map((entry) => {
    const name = text(entry.caption) === keyOf(entry) && !keys.has(keyOf(entry)) && !isRuleRowKey(keyOf(entry))
      && dormant.find((each) => (rekeys.names.get(keyOf(each)) ?? []).includes(keyOf(entry)));
    return name ? { ...entry, caption: name.caption } : entry;
  });
  const listed = named(legend.entries);
  const entries = takingDormantNames(movedEntries(listed, rekeys.listed, new Set(listed.map(keyOf))));
  const held = new Set([...entries, ...deletedEntries].map(keyOf));
  /**
   * @template V
   * @param {Readonly<Record<string, V>>} overrides @param {ReadonlyMap<string, readonly PythonLegendKey[]>} byKey
   * @returns {Record<string, V>}
   */
  const movedOverrides = (overrides, byKey) => Object.fromEntries(Object.entries(overrides).flatMap(([key, value]) => (byKey.get(key) ?? [key])
    .filter((row) => row === key || !Object.hasOwn(overrides, row)).map((row) => [row, value])));
  return {
    entries,
    deletedEntries: takingDormantNames(deletedEntries),
    dormantEntries: movedEntries(dormant, rekeys.names, held),
    colorOverrides: movedOverrides(legend.colorOverrides, rekeys.colors),
    strokeOverrides: movedOverrides(legend.strokeOverrides, rekeys.strokes)
  };
};

// The Legend inventory (`originalLegendOrder`) after the fold (`ruleRowNamesFolded`): a hidden key the fold read under
// the rows it landed on at Load, and a rule row's id the fold changed, stands as those rows, at its place, each key
// once, so the inventory a Save writes and a Restore places rows by names no key that no row or edit holds any more
// (D-106 addendum 6).
/**
 * @template {string} K
 * @param {readonly K[]} inventory @param {FoldedRuleRowNames} folded
 * @returns {K[]}
 */
export const inventoryOfFoldedRuleRows = (inventory, { rekeys, ids }) => [...new Set(inventory
  .flatMap((key) => /** @type {readonly K[]} */ (rekeys.hidden.get(key) ?? ids.get(/** @type {PythonLegendKey} */ (/** @type {string} */ (key))) ?? [key])))];

// An editor state whose Legend inventory is read through the fold (`inventoryOfFoldedRuleRows`): what a Load installs
// for a saved Result set, the slot's and the shown set's alike.
/**
 * @template {{ legend: { originalOrder: string[] } }} S
 * @param {S} editorState @param {FoldedRuleRowNames} folded
 * @returns {S}
 */
export const editorStateOfFoldedInventory = (editorState, folded) => ({
  ...editorState, legend: { ...editorState.legend, originalOrder: inventoryOfFoldedRuleRows(editorState.legend.originalOrder, folded) }
});

// The leaf keys of a Legend edit read by Python's landing (`landedLegendRowKeys`, D-76, D-77) in each Result, each
// with the rows it lands on in every Result and the first of them a Result draws, the shown Result's first; a key that
// lands on no drawn row of any Result is dropped, as Python ignores it.
/** @param {readonly { rows: readonly ResultLegendRow[], pythonRows: Map<PythonLegendKey, PythonLegendRow> }[]} results */
const landedLeafRows = (results) => (/** @type {readonly PythonLegendKey[]} */ keys) => {
  const byResult = results.map(({ rows, pythonRows }) => ({ rows, landed: landedLegendRowKeys(pythonRows, keys) }));
  return keys.flatMap((key, at) => {
    const row = byResult.map(({ rows, landed }) => rows.find((each) => landed[at].includes(each.key))).find(Boolean);
    return row ? [{ key, keys: [...new Set(byResult.flatMap(({ landed }) => landed[at]))], row }] : [];
  });
};
