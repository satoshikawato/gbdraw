// @ts-check
/** @import { DrawingState, WebState } from '../../state.js' */
/** @import { LegendRowName } from '../../services/legend-row-names.js' */
/** @import { PythonLegendKey, PythonLegendRow, ResultLegendRow, ShownLegendRowNames, SwatchColor } from '../../services/legend-svg.js' */
/** @import { KeepBothNames, KeepBothNamesPort } from '../feature-editor/color-actions.js' */
/** @import { LegendRowContext } from '../../services/specific-color-rules.js' */
/**
 * A Legend row record as the editor lists, restores, and compares it.
 * @typedef {{ readonly caption?: string, readonly originalCaption?: string, readonly color?: string,
 *   readonly featureIds?: readonly unknown[], readonly xPos?: number, readonly yPos?: number }} EntryRecord
 */
/** @typedef {EntryRecord & { caption: string, originalCaption: PythonLegendKey }} ListedEntry A row a Result lists, under its caption and its key. */
/**
 * A live redraw's Legend inventory rule: the rows of the inventory it keeps though it stops drawing them
 * (`liveRedrawLegend`, read when the redraw is requested).
 * @typedef {{ readonly keep: readonly PythonLegendKey[] }} LiveRedrawLegend
 */
/**
 * Where a rule commit puts a row it splits off: right after the row of key
 * `after` (D-29), or right before the row of key `before` (OV-2194).
 * @typedef {{ caption: PythonLegendKey, after: PythonLegendKey }} LegendRowPlacement
 */
/**
 * The rows a Result lists (`listLegendRows`), the keys of those that are Python's, and Python's swatch of each of
 * them as the Result draws it (`swatches`), which no listed row holds (OV-282).
 * @typedef {{ entries: ListedEntry[], generatedCaptions: Set<PythonLegendKey>, swatches: Map<PythonLegendKey, SwatchColor | null> }} LegendRowListing
 */
import { normalizeOptionalHexColor, paintKey, samePaint } from '../../utils/color-utils.js';
import { diagnosticError } from '../../utils/error-normalization.js';
import { keepBothNames, legendRowIdentity, legendSwatch } from '../../services/legend-row-names.js';
import {
  defaultLegendKeyOrder,
  drawnBlockStroke,
  getAllFeatureLegendGroups,
  legendRowKeys,
  ownLegendColor,
  recordedLegendOrder,
  rekeyLegendRecords,
  resultLegendRows,
  shownLegendRowNames,
  withOwnLegendColor
} from '../../services/legend-svg.js';
import {
  deleteLegendRows,
  legendEntryKey,
  orderLegendRows,
  recolorLegendRows,
  rekeyLegendPaint,
  replaceDormantLegendRows,
  replaceAddedLegendCaptions,
  replaceLegendRows,
  restoreLegendRows,
  retireRuleRowRecords,
  setLegendColor
} from '../../services/drawing/paint.js';
/** @import { KeptLegendRow, LegendRow } from '../../services/drawing/paint.js' */
import {
  diffLegendIntents, legendRowEditKeys, legendRowRules, legendRowRulesByKey, otherFeatureRowKey, rulesOfLegendRow, writtenLegendCaption
} from '../../services/specific-color-rules.js';
import { draftLegendRows, rekeyLegendRowIds } from '../../services/legend-draft-rows.js';
import { displayedDrawnState, displayedLegendRowContext, displayedNextGenerateRows } from '../../services/feature-visibility.js';
import { computed } from '../../utils/reactivity.js';

// A row's caption as the Result writes it (`writtenLegendCaption`, the one caption reading): a caption a Session saved
// before it, with a character XML forbids, reads as the Result shows it (OV-4626).
/** @param {EntryRecord | null | undefined} entry @returns {string} */
const legendCaption = (entry) => writtenLegendCaption(entry?.caption);

// The deletes and the Legend colors that land on each row of a Result, and each row's own name: the edits the
// compile sends (`draftLegendRows` over the inventory and Python's rows), the deletes and colors where the executor
// lands them (`legendRowEditKeys`, D-73, D-76, D-77). The compile's fills are those of rows not deleted
// (`styledRow`). A row's name is the last rename the compile sends of its own key, as the executor writes the names
// in their order; a name that lands on the row from another key (a type key's on its "other" row) stays that key's
// edit, and the name field shows it as the Result draws it (`shownLegendEntryName`). `rows`: the Result's rows by the
// names the next Generate writes them with, by which the compile and the executor land the edits
// (`displayedNextGenerateRows`, D-117).
/**
 * @param {ReadonlyMap<PythonLegendKey, PythonLegendRow>} rows
 * @param {{ entries: readonly EntryRecord[], dormant: readonly EntryRecord[], deleted: readonly EntryRecord[],
 *   inventory: readonly string[] }} intent The drawing's Legend intent.
 * @param {Readonly<Record<string, string>>} overrides The drawing's `legendColorOverrides`.
 */
const landedRowEdits = (rows, { entries, dormant, deleted, inventory }, overrides) => {
  const draft = draftLegendRows({
    legendEntries: entries, dormantLegendEntries: dormant, deletedLegendEntries: deleted, originalLegendOrder: inventory, pythonRows: rows
  });
  /** @type {ReadonlyMap<string, string>} */
  const nameOf = new Map(draft.nameEdits.map((entry) => [entry.originalCaption, entry.caption]));
  return {
    deletedOn: legendRowEditKeys(rows, [...draft.deletedCaptions]),
    nameOf,
    colorOn: legendRowEditKeys(rows, Object.keys(overrides).filter((key) => !draft.deletedCaptions.has(key)))
  };
};
// The rows of `inherit` and the keys of every Legend color that lands on one of them (`legendRowEditKeys`, D-73), over
// the Result's rows by the names the next Generate writes them with (`displayedNextGenerateRows`).
/**
 * @param {ReadonlyMap<PythonLegendKey, PythonLegendRow>} rows @param {Readonly<Record<string, string>>} overrides
 * @param {readonly PythonLegendKey[]} inherit
 * @returns {PythonLegendKey[]}
 */
const inheritedColorKeys = (rows, overrides, inherit) => {
  const colorOn = legendRowEditKeys(rows, Object.keys(overrides));
  return inherit.flatMap((key) => [key, ...(colorOn.get(key) || [])]);
};

// Python's swatch of a row it drew (OV-1725): a Legend color edit keeps it as a record (`pythonColor`); a swatch
// that shows the user's color `own` without one shows the edit (a Result saved before the records): null.
/** @param {ResultLegendRow} row @param {string} own @returns {SwatchColor | null} */
const pythonSwatch = (row, own) => (
  own && row.pythonColor === row.color && samePaint(own, row.color) ? null : row.pythonColor
);

// `colors` (the drawing's `originalLegendColors`) with Python's swatches of the rows a Result draws: the same
// object when none changes, else a new one, as a held figure keeps the old one; a batch's other Results' rows
// keep theirs (OV-1725).
/**
 * @param {Record<string, string>} colors
 * @param {ReadonlyMap<PythonLegendKey, SwatchColor | null>} swatches
 * @returns {Record<string, string>}
 */
const withDrawnSwatches = (colors, swatches) => {
  const drawn = [...swatches].flatMap(([key, swatch]) => {
    const color = normalizeOptionalHexColor(swatch);
    return color && colors[key] !== color ? [/** @type {[string, string]} */ ([key, color])] : [];
  });
  return drawn.length > 0 ? { ...colors, ...Object.fromEntries(drawn) } : colors;
};

// A deleted row as Restore returns it (OV-282): a row of Python's holding no color (V-OD22), so it
// shows the color Generate gives it (`displayedLegendRowColors`); an editor row its rule's current color (a rule
// commit recolors only the listed rows), else its own.
/**
 * @param {EntryRecord} entry
 * @param {{ inventory: readonly string[], overrides: Readonly<Record<string, string>>, context: LegendRowContext }} returns
 */
const restoredEntry = (entry, { inventory, overrides, context }) => {
  const key = legendEntryKey(entry);
  const python = inventory.includes(key);
  const ruleColor = python ? '' : legendRowRules(key, context)[0]?.color;
  return withOwnLegendColor(ruleColor ? { ...entry, color: ruleColor } : entry, key, { python, overrides });
};
// The returning rows Restore lists: an editor row, and a row of Python's (the
// inventory's) that a committed Result of the drawing still reports; a stale one
// (`legendKeyIsStale`, svg-result-ingestion.js) leaves the deleted list unlisted
// (OV-2412, OV-3851).
/**
 * @param {readonly EntryRecord[]} returning
 * @param {readonly string[]} inventory
 * @param {(key: string) => boolean} isStale
 */
const listedOnRestore = (returning, inventory, isStale) => returning.filter((entry) => {
  const key = legendEntryKey(entry);
  return !inventory.includes(key) || !isStale(key);
});
// D-43: the indexes of the listed rows the listed row at `index` stands for on
// the displayed Result: its own, then each row merged into it (`legendRowKeys`).
/**
 * @param {readonly EntryRecord[]} listed
 * @param {number} index
 * @param {SVGSVGElement | null | undefined} svg
 * @returns {number[]}
 */
const rowsStoodFor = (listed, index, svg) => {
  const entry = listed[index];
  if (!entry) return [];
  return [index, ...legendRowKeys(svg, legendEntryKey(entry)).slice(1)
    .map((key) => listed.findIndex((each) => legendEntryKey(each) === key)).filter((at) => at >= 0)];
};
// D-43: each deleted row of `drawing` as Restore groups it: rows the displayed
// Result holds (hidden) of one name and one swatch would be one row (D-28,
// `legendRowIdentity`); a row the Result does not hold is its own (null).
/**
 * @param {DrawingState} drawing
 * @param {ReadonlyMap<PythonLegendKey, ShownLegendRowNames>} names The displayed Result's rows (`shownLegendRowNames`).
 * @returns {(string | null)[]}
 */
const deletedRowIdentities = (drawing, names) => drawing.deletedLegendEntries.value.map((/** @type {EntryRecord} */ entry) => {
  const row = names.get(legendEntryKey(entry));
  return row ? legendRowIdentity(row) : null;
});
// Whether the deleted row at `index` would be drawn as one row with an earlier
// one: Restore lists that earlier row for both.
/** @param {readonly (string | null)[]} identities @param {number} index */
const mergedIntoEarlier = (identities, index) => {
  const identity = identities[index] ?? null;
  return identity !== null && identities.indexOf(identity) < index;
};
// The chosen deleted rows and every deleted row that would be one row with one of them: a Restore returns them together.
/** @param {readonly (string | null)[]} identities @param {readonly number[]} chosen @returns {Set<number>} */
const withRowsTogether = (identities, chosen) => {
  const together = new Set(chosen.map((index) => identities[index] ?? null).filter((identity) => identity !== null));
  return new Set([...chosen, ...identities.flatMap((identity, index) => (identity !== null && together.has(identity) ? [index] : []))]);
};
// The rows this owner builds from a Result's rows (`listLegendRows`), the
// rows of the drawing's lists, and rows made from them are Legend rows (the
// casts: `EntryRecord` is their shape as this owner reads it).
/** @param {readonly EntryRecord[]} rows @returns {readonly LegendRow[]} */
const listedRowsOf = (rows) => /** @type {readonly LegendRow[]} */ (rows);
/** @param {readonly EntryRecord[]} rows @returns {readonly KeptLegendRow[]} */
const keptRowsOf = (rows) => /** @type {readonly KeptLegendRow[]} */ (rows);

// The entries in an order of row keys: entries the order does not list follow
// in their order; with `keepFollowed`, entries whose listed ones already
// follow the order keep it (B18), as `orderLegendEntries` orders a Legend group.
/**
 * @param {EntryRecord[]} entries
 * @param {readonly string[]} keys
 * @param {{ keepFollowed?: boolean }} [options]
 */
const entriesInOrder = (entries, keys, { keepFollowed = false } = {}) => {
  /** @type {Map<string, number>} */
  const rank = new Map();
  keys.forEach((key) => { if (key && !rank.has(key)) rank.set(key, rank.size); });
  const listed = entries.map((entry) => rank.get(legendEntryKey(entry))).filter((value) => value !== undefined);
  if (keepFollowed && listed.every((value, index) => index === 0 || listed[index - 1] < value)) return entries;
  /** @param {EntryRecord} entry */
  const at = (entry) => rank.get(legendEntryKey(entry)) ?? Infinity;
  return entries.map((entry, index) => ({ entry, index }))
    .sort((left, right) => (at(left.entry) - at(right.entry)) || (left.index - right.index))
    .map(({ entry }) => entry);
};

// A row of Python's that the Result does not show has no place on it: it goes
// before the first placed row that follows it in the Result's inventory, else
// last, so a returning row takes the place Python gives it (OV-154, OV-1198).
/**
 * @template T
 * @param {readonly T[]} placed In order.
 * @param {readonly T[]} unplaced In inventory order.
 * @param {readonly string[]} inventory
 * @param {(item: T) => string} keyOf
 * @returns {T[]}
 */
const placeByInventory = (placed, unplaced, inventory, keyOf) => {
  const order = [...placed];
  unplaced.forEach((item) => {
    const keys = order.map(keyOf);
    const next = inventory.slice(inventory.indexOf(keyOf(item)) + 1).find((later) => keys.includes(later));
    order.splice(next === undefined ? order.length : keys.indexOf(next), 0, item);
  });
  return order;
};

/**
 * @typedef {object} LegendEntryActionsOptions
 * @property {Pick<WebState, 'activeDrawing' | 'sessionOperationAvailability' | 'svgContainer' | 'results'
 *   | 'originalLegendOrder' | 'originalLegendColors' | 'legendStrokeOptionsOpen' | 'extractedFeatures'
 *   | 'displayedResultMetadata' | 'legendKeyIsStale' | 'ruleMatchingPending'>} state
 * @property {(() => string | undefined) | null} [readActiveResultIdentity]
 *   The preview owner's runtime identity of the mounted Result.
 * @property {import('../candidate-render.js').ReadLegendRowColorsPort} readLegendRowColors
 *   The colors a drawing's listed and deleted rows show (`displayedLegendRowColors`, OV-282), read
 *   from the composition root's derivation the Legend panel shows; never the color a row records.
 * @property {{ value: ReadonlyMap<PythonLegendKey, import('../../services/legend-svg.js').ShownLegendRowNames> }} [legendRowNames]
 *   The root's reactive holder of the names the displayed Result shows for its rows;
 *   this owner is its one writer.
 * @property {(drawing: DrawingState) => readonly string[]} [readHiddenTrackRows]
 *   The keys of the displayed Result's rows whose drawn track the drawing hides (OV-1198, OV-1215),
 *   which the Legend list leaves out as the live compile deletes them.
 */

/**
 * The renamed rows a draw leaves out (OV-120): each listed row keeps its
 * generated caption and its rename, and each dormant entry stays, unless the
 * row is drawn or deleted. A dormant entry may name a type by its own key
 * (V-OD27): Python gives that name to the type's "other" row while it draws
 * no row of the type.
 * @param {DrawingState} drawing
 * @param {{ previous: EntryRecord[], dormant: EntryRecord[], drawn: EntryRecord[] }} rows
 * @returns {EntryRecord[]}
 */
const dormantAfterDraw = (drawing, { previous, dormant, drawn }) => {
  /** @type {ReadonlySet<string>} */
  const drawnOriginals = new Set(drawn.map((entry) => legendEntryKey(entry)));
  /** @type {ReadonlySet<string>} */
  const deleted = new Set(drawing.deletedLegendEntries.value.map((entry) => legendEntryKey(entry)));
  /** @type {Set<string>} */
  const seen = new Set();
  /** @param {boolean} waits @returns {(entry: EntryRecord) => EntryRecord[]} */
  const keptOf = (waits) => (entry) => {
    const caption = legendCaption(entry);
    const originalCaption = String(entry?.originalCaption || '').trim();
    if (!caption || !originalCaption || (caption === originalCaption && !waits) || drawnOriginals.has(originalCaption)
      || deleted.has(originalCaption) || seen.has(originalCaption)) return [];
    seen.add(originalCaption);
    // A dormant row is Python's: it holds no color (V-OD22).
    return [{ caption, originalCaption, featureIds: [] }];
  };
  return [...previous.flatMap(keptOf(false)), ...dormant.flatMap(keptOf(true))];
};

// The order of the list B19 writes (`adoptRestoredLegend`): a Result already in
// the order keeps its own entries' places (B18); a returned entry takes its
// place in the order, and own entries follow. A step that leaves the default
// order of the Result it was made on gives this Result its own default order
// (OV-47).
/**
 * @param {EntryRecord[]} entries The displayed Result's adopted entries, returning ones last.
 * @param {{ before: ReadonlyMap<string, EntryRecord>, after: ReadonlyMap<string, EntryRecord>,
 *   returning: readonly EntryRecord[], generated: readonly EntryRecord[], inventories: readonly (readonly string[])[],
 *   inventory: readonly string[], orderEdited: boolean }} step The step's two sides by key (`from`, the restored
 *   list), its returning entries, the restored list's rows of Python's, each Result's inventory, the displayed
 *   Result's inventory, and whether the order is the user's own.
 * @returns {EntryRecord[]}
 */
const adoptedEntryOrder = (entries, { before, after, returning, generated, inventories, inventory, orderEdited }) => {
  const orderChanged = [...before.keys()].join('\u0000') !== [...after.keys()].join('\u0000');
  if (!orderChanged && returning.length === 0) return entries;
  const restoresDefault = !orderEdited && inventories.some((each) => (
    generated.every((entry) => each.includes(legendEntryKey(entry)))
  ));
  const order = inventory.length > 0 && restoresDefault ? defaultLegendKeyOrder(entries, [...inventory]) : [...after.keys()];
  return entriesInOrder(entries, order, { keepFollowed: returning.length === 0 });
};

/**
 * The key of a type's default row after a rule commit (the rule owner's `featureLegendRows(...).typeRow` of the next
 * rule table): its own row, its "other" row, or null when it has none.
 * @typedef {(type: string) => PythonLegendKey | null} DefaultRowOf
 */
/** @type {DefaultRowOf} A commit that names no next table: no type keeps a default row. */
const NO_DEFAULT_ROW = () => null;
/** @type {ReadonlySet<PythonLegendKey>} A preparation that names no owned rows: the rules own no listed row. */
const NO_OWNED_KEYS = Object.freeze(new Set());
/**
 * The type whose row a listed row is before a rule commit: K for K's own row and for K's "other" row (the rule owner's
 * `featureLegendRows(...).otherRowType` of the current rule table), else the row's key.
 * @typedef {(key: PythonLegendKey) => string} RowTypeOf
 */
/** @type {RowTypeOf} A commit that names no rows of a type: each row is its own type. */
const OWN_ROW_TYPE = (key) => key;

// The listed rows a rule commit keeps, without the rows it removes (`removed`, by key). A renamed row of a type it
// stops drawing keeps its rename, as a draw keeps it (OV-120), while the type still has a default row
// (`defaultRowOf`): its "other" row, where a captioned rule took some of the type's features (V-OD26); `keepDormant`
// takes the dormant renames then. A Merge of the whole row (the type's own row or its "other" row, `rowTypeOf`) into
// another row's rules leaves the type no default row, and its names retire (V-OD27): the removed row's, and the
// dormant ones on the type's key and on its "other" row's key.
/**
 * @param {DrawingState} drawing @param {EntryRecord[]} entries @param {ReadonlySet<string>} removed
 * @param {{ defaultRowOf: DefaultRowOf, rowTypeOf: RowTypeOf }} types
 * @param {(rows: readonly KeptLegendRow[]) => void} keepDormant
 * @returns {EntryRecord[]}
 */
const withoutRemovedRows = (drawing, entries, removed, { defaultRowOf, rowTypeOf }, keepDormant) => {
  const kept = entries.filter((entry) => !removed.has(legendEntryKey(entry)));
  const removedRows = entries.filter((entry) => removed.has(legendEntryKey(entry)));
  const retired = new Set(removedRows.map((entry) => rowTypeOf(/** @type {PythonLegendKey} */ (legendEntryKey(entry))))
    .filter((type) => defaultRowOf(type) === null).flatMap((type) => [type, otherFeatureRowKey(type)]));
  const leaving = removedRows.filter((entry) => legendCaption(entry) !== legendEntryKey(entry) && !retired.has(legendEntryKey(entry)));
  const dormant = drawing.dormantLegendEntries.value.filter((entry) => !retired.has(legendEntryKey(entry)));
  if (leaving.length > 0 || dormant.length !== drawing.dormantLegendEntries.value.length) {
    keepDormant(keptRowsOf(dormantAfterDraw(drawing, { previous: leaving, dormant, drawn: kept })));
  }
  return kept;
};


// A deletion hides a row by its key (OV-4130). A rule row's key is its rule's selector, so a rule commit re-keys a
// row only when it changes the selector (`rekeyed`, old key to new key) or a rename takes a row whole: a deleted row
// it re-keys stays deleted under its new key (`moves`) unless a listed row has that key, whose records stay
// (`deletedKeys` are the keys deleted after the commit, which the commit lists no row of).
/**
 * @param {ReadonlyMap<PythonLegendKey, PythonLegendKey>} rekeyed
 * @param {{ deleted: ReadonlySet<PythonLegendKey>, listed: ReadonlySet<PythonLegendKey> }} rows
 * @returns {{ moves: Map<PythonLegendKey, PythonLegendKey>, deletedKeys: Set<PythonLegendKey> }}
 */
const deletionHandover = (rekeyed, { deleted, listed }) => {
  const moves = new Map([...rekeyed].filter(([from, to]) => deleted.has(from) && !listed.has(to)));
  const kept = [...deleted].filter((key) => !moves.has(key));
  return { moves, deletedKeys: new Set([...kept, ...moves.values()]) };
};

// The rows a rule commit reads: the listed rows the rules own (`ownedKeys`), the deletions it hands over
// (`deletionHandover`), and the rows it draws (`ruleIntents`) without the keys deleted after it.
/**
 * @template {EntryRecord} Intent
 * @param {readonly Intent[]} ruleIntents @param {readonly { caption: PythonLegendKey, color: string }[]} listed
 * @param {ReadonlySet<PythonLegendKey>} deleted The keys of the drawing's deleted rows.
 * @param {{ ownedKeys: ReadonlySet<PythonLegendKey>, rekeyed: ReadonlyMap<PythonLegendKey, PythonLegendKey> }} commit
 */
const ruleCommitRows = (ruleIntents, listed, deleted, { ownedKeys, rekeyed }) => {
  const owned = listed.filter((entry) => ownedKeys.has(entry.caption));
  const handover = deletionHandover(rekeyed, { deleted, listed: new Set(listed.map(({ caption }) => caption)) });
  return { owned, handover, intents: ruleIntents.filter((intent) => !handover.deletedKeys.has(legendEntryKey(intent))) };
};

// The rows a rule commit moves to their new keys (`rekeyed`, old key to new key): a row it removes whose new key it
// adds. Any other listed row a pair names, such as the row a rename joins (OV-2193), stays with its records. The
// deleted rows `handover` moves join them.
/**
 * @param {ReadonlyMap<PythonLegendKey, PythonLegendKey>} rekeyed @param {ReadonlySet<string>} removed
 * @param {ReadonlyMap<string, unknown>} added @param {{ moves: ReadonlyMap<PythonLegendKey, PythonLegendKey> }} handover
 * @returns {Map<PythonLegendKey, PythonLegendKey>}
 */
const rekeyedRowMoves = (rekeyed, removed, added, handover) => new Map([
  ...[...rekeyed].filter(([from, to]) => removed.has(from) && added.has(to)), ...handover.moves
]);

// OV-2194, OV-2247, OV-2248 (Owner 2026-10-29): `items` (listed rows, or the
// keys of an inventory) where Generate draws them from the next rule table,
// by Python's answer (`legendOrder`, the keys of its feature rows in Legend
// order). An added item goes right before the first item the answer puts
// after it, else right after the last one it puts before it; one with neither
// stays out (`placed` names those placed). With `reorder` (the default order,
// which follows Python's), the items of the answer also take their places in
// its order, among the places they hold (an old row Python moves); the other
// items keep theirs. In an edited order, which Generate replays (PD-OI-063),
// the old rows stay.
/**
 * @template T
 * @param {readonly T[]} items
 * @param {ReadonlyMap<string, T>} added The items the commit adds, by key.
 * @param {readonly PythonLegendKey[]} legendOrder
 * @param {(item: T) => string} keyOf
 * @param {boolean} reorder
 * @returns {{ items: T[], placed: PythonLegendKey[] }}
 */
const inAnsweredLegendOrder = (items, added, legendOrder, keyOf, reorder) => {
  /** @type {Map<string, number>} */
  const rank = new Map();
  legendOrder.forEach((key, index) => { if (!rank.has(key)) rank.set(key, index); });
  /** @param {T} item */
  const rankOf = (item) => rank.get(keyOf(item)) ?? -1;
  let rows = [...items];
  /** @type {PythonLegendKey[]} */
  const placed = [];
  for (const [key, row] of [...added].filter(([key]) => rank.has(key)).sort(([a], [b]) => (rank.get(a) ?? 0) - (rank.get(b) ?? 0))) {
    const at = rank.get(key) ?? 0;
    const next = rows.findIndex((item) => rankOf(item) > at);
    const previous = rows.findLastIndex((item) => rankOf(item) >= 0 && rankOf(item) < at);
    const index = next >= 0 ? next : previous >= 0 ? previous + 1 : -1;
    if (index < 0) continue;
    rows = [...rows.slice(0, index), row, ...rows.slice(index)];
    placed.push(/** @type {PythonLegendKey} */ (key));
  }
  if (!reorder) return { items: rows, placed };
  const slots = rows.flatMap((item, index) => (rankOf(item) >= 0 ? [index] : []));
  const ordered = slots.map((index) => rows[index]).sort((a, b) => rankOf(a) - rankOf(b));
  slots.forEach((slot, index) => { rows[slot] = ordered[index]; });
  return { items: rows, placed };
};

/**
 * What Keep both gives over the Legend row names `rowNames` (the Legend owner's `keepBothNamesOf`): the
 * names, whether it restores the deleted target first, and `joinsTarget` (PD-OI-061 scenario revision 6):
 * after Keep both the renamed row and the target are one Legend item, as they have one name and one swatch:
 * a drawn target whose drawn name the renamed row takes, a deleted one restored as having its swatch and
 * name, or the color rule `rule` whose name no row draws, whose row would be drawn in its color with the
 * block stroke.
 * @param {ReadonlyMap<PythonLegendKey, ShownLegendRowNames>} rowNames
 * @param {(fill: string) => ReturnType<typeof legendSwatch>} blockSwatch The swatch of a row drawn in `fill`
 *   with the drawn block stroke; read only when needed.
 * @param {Parameters<KeepBothNamesPort>[0]} rename
 * @returns {KeepBothNames}
 */
const keepBothOutcome = (rowNames, blockSwatch, { name, renamedKey, targetKey, color, deletedKey = null, rule = null }) => {
  const rows = [...rowNames].filter(([, names]) => names.shown)
    .map(([key, names]) => ({ key, name: names.name, swatch: names.swatch }));
  const renamed = rows.find((row) => row.key === renamedKey);
  const swatch = renamed?.swatch ?? blockSwatch(color);
  const names = keepBothNames(rows, { name: /** @type {LegendRowName} */ (name), swatch, renamedKey: renamed ? renamed.key : null, targetKey });
  const target = targetKey === null ? undefined : rowNames.get(targetKey);
  const deleted = deletedKey === null ? undefined : rowNames.get(deletedKey);
  const restores = deleted?.swatch === swatch;
  const joinsTarget = target?.shown ? (names.targetNameAfter ?? target.drawnName) === names.keepBothName
    : deleted ? restores && deleted.name === name
      : rule !== null && rule.name === name && blockSwatch(rule.color) === swatch;
  return { ...names, restores, joinsTarget };
};

// The rules of each row of the displayed Legend state (`legendRowRulesByKey`), read once per state: the Legend
// tab names its rows on every render (OV-4201). A rule's row is keyed by its selector (`ruleRowId`), so the
// reading reads the drawing's rules and its drawn state (`displayedDrawnState`: the features the displayed
// Result draws and the type colors), never a row of the mounted root. Vue tracks the rules, the settings, the
// features and the displayed Result. The one input it does not track has a signal: the rule preparation records
// Python's Feature visibility matches, which decide the drawn features and so the rows of a rule for every type
// of the type color value, while `ruleMatchingPending` holds (OV-307), so the reading follows its fall.
/**
 * @param {LegendEntryActionsOptions['state']} state
 * @returns {(key: PythonLegendKey) => ReturnType<typeof rulesOfLegendRow>} The rules of a row of the shown state.
 */
const shownLegendRowRules = (state) => {
  const rulesByKey = computed(() => {
    void state.ruleMatchingPending.value;
    const drawing = state.activeDrawing();
    return legendRowRulesByKey({ rules: drawing.manualSpecificRules, ...displayedDrawnState(state, drawing) });
  });
  return (key) => rulesOfLegendRow(rulesByKey.value, key);
};

// The Legend entry owner (U3a, R1): its writers edit the drawing's Legend
// intent (`legendEntries`, `deletedLegendEntries`, the override stores) and
// write no row; the editor intent shows the intent on the displayed Result
// through the port (`showEditorIntent` in app/editor-intent.js), whose
// executor writes the rows.
/** @param {LegendEntryActionsOptions} options */
export const createLegendEntryActions = ({
  state,
  readActiveResultIdentity = null,
  readLegendRowColors,
  legendRowNames = { value: new Map() },
  readHiddenTrackRows = () => []
}) => {
  const {
    results,
    svgContainer,
    originalLegendOrder,
    originalLegendColors
  } = state;

  /** @type {((options?: { commit?: boolean }) => unknown) | null} */
  let legendGeometryChangedHandler = null;

  // The generated inventory of Legend captions in Python's order, per Result
  // (OV-47): each Result has its own order, so the displayed Result's order is
  // `originalLegendOrder`, and the others wait here under their runtime
  // identity until they are displayed. `replayedInventoryResults` are the
  // Results a draw replayed an edited order onto: their drawing no longer shows
  // Python's order.
  /** @type {Map<string, PythonLegendKey[]>} */
  const inventoryByResult = new Map();
  /** @type {Set<string>} */
  const replayedInventoryResults = new Set();
  // The rows a live redraw stopped drawing (a track it hides), kept for each
  // Result it drew while another was displayed and that has no inventory yet:
  // that Result keeps them when it is first displayed, as the displayed one did.
  /** @type {Map<string, PythonLegendKey[]>} */
  const undrawnByResult = new Map();

  // The names the displayed Result shows for its Legend rows, by each row's
  // key: read when the rows are listed and after the executor named them. A
  // row's key is never shown; every surface shows `shownLegendName` of it.
  /** @returns {SVGSVGElement | null} The root the displayed Result is mounted at. */
  const mountedRoot = () => svgContainer.value?.querySelector?.('svg') || null;
  const readLegendRowNames = () => {
    legendRowNames.value = shownLegendRowNames(mountedRoot());
  };
  const shownRulesOf = shownLegendRowRules(state);
  // The name a caption stands for (D-15): the name of the row it is the key
  // of, as the displayed Result shows it, else as the color rules that draw the
  // row are captioned (a deleted or dormant row the Result does not hold),
  // else the caption itself (a row whose key is its name, or a typed name).
  // Every write of a caption that was read as a row takes this name (OV-640).
  /** @param {unknown} caption @returns {LegendRowName} */
  const legendRowName = (caption) => {
    const key = /** @type {PythonLegendKey} */ (String(caption ?? ''));
    return /** @type {LegendRowName} */ (legendRowNames.value.get(key)?.name
      ?? shownRulesOf(key)[0]?.cap
      ?? key);
  };
  /** @param {unknown} caption A row's key. @returns {string} The name the Legend draws for it. */
  const shownLegendName = (caption) => legendRowNames.value.get(/** @type {PythonLegendKey} */ (String(caption ?? '')))?.drawnName
    ?? legendRowName(caption);
  // The name of a row of the drawing's lists: the displayed Result's name of
  // its key, else its caption where a rename gave it one, else the name of
  // its key (a deleted editor row, or a row the Result does not hold).
  /** @param {EntryRecord} entry @returns {LegendRowName} */
  const legendEntryName = (entry) => {
    const key = legendEntryKey(entry);
    const caption = legendCaption(entry);
    return legendRowNames.value.get(key)?.name ?? (caption && caption !== key ? /** @type {LegendRowName} */ (caption) : legendRowName(key));
  };
  // Whether the Legend tab leaves out a row of the drawing's lists: the
  // displayed Result shows it as one row with an earlier row of its name and
  // swatch (D-28). Its entry stays, so its rename and edits stay.
  /** @param {EntryRecord} entry */
  const legendEntryMerged = (entry) => legendRowNames.value.get(legendEntryKey(entry))?.merged === true;
  // The name the Legend tab shows for a row of the drawing's lists.
  /** @param {EntryRecord} entry @returns {string} */
  const shownLegendEntryName = (entry) => legendRowNames.value.get(legendEntryKey(entry))?.drawnName ?? legendEntryName(entry);
  // Whether `typed` names the row of the key `caption`: its key, its name, or
  // its drawn name. Typing one of them into the row's name field is no rename.
  /** @param {unknown} caption @param {unknown} typed */
  const legendRowIsNamed = (caption, typed) => {
    const key = /** @type {PythonLegendKey} */ (String(caption ?? '').trim());
    const text = String(typed ?? '').trim();
    const names = legendRowNames.value.get(key);
    return text === key || (Boolean(names) && (text === names?.name || text === names?.drawnName));
  };
  // PD-OI-061 scenario revision 5: the row a typed name names, by its key. A
  // listed row the Legend draws whose drawn name is the text, exactly, then
  // ignoring case (a shown numbered name such as `CDS (2)` names that row);
  // else a listed or deleted row whose name is the text ignoring case, the one
  // in `color` first, else the first in legend order. Null when no row has
  // the name (a color rule's name that no row shows is the rule owner's).
  /** @param {unknown} typed @param {unknown} color @returns {PythonLegendKey | null} */
  const findLegendRowNamed = (typed, color) => {
    const text = String(typed ?? '').trim();
    if (!text) return null;
    const lower = text.toLowerCase();
    const drawing = state.activeDrawing();
    /** @type {readonly EntryRecord[]} */
    const listed = drawing.legendEntries.value;
    /** @type {readonly EntryRecord[]} */
    const deleted = drawing.deletedLegendEntries.value;
    const drawn = listed.flatMap((entry) => {
      const names = legendRowNames.value.get(legendEntryKey(entry));
      return names?.shown ? [{ key: legendEntryKey(entry), drawnName: String(names.drawnName) }] : [];
    });
    const byDrawn = drawn.find((row) => row.drawnName === text) || drawn.find((row) => row.drawnName.toLowerCase() === lower);
    if (byDrawn) return byDrawn.key;
    const shown = readLegendRowColors(drawing);
    const named = [
      ...listed.map((entry) => ({ entry, color: shown.listed(entry) })),
      ...deleted.map((entry) => ({ entry, color: shown.deleted(entry) }))
    ].filter(({ entry }) => String(legendEntryName(entry)).toLowerCase() === lower);
    const found = named.find((row) => samePaint(row.color, color)) || named[0];
    return found ? legendEntryKey(found.entry) : null;
  };

  // PD-OI-061 scenario revision 5: the names "Keep both" gives, for the rows
  // the displayed Result draws. The row renamed whole keeps its place and its
  // swatch; features split off their row (`renamedKey` null) are a row placed
  // right after the target row (D-29), drawn in `color` with the Result's
  // block stroke, as Python draws a color rule's row. A deleted target
  // (`deletedKey`) is restored first when the two would be one row (D-28):
  // the swatch its hidden row holds is the renamed row's (review L-1). The
  // swatches are those the Result shows now: a palette recolor changes them
  // and no Legend row, so the names read at the last row change may hold
  // older ones (OV-4135). `joinsTarget`: `keepBothOutcome`.
  /** @type {KeepBothNamesPort} */
  const keepBothNamesOf = (rename) => {
    readLegendRowNames();
    return keepBothOutcome(legendRowNames.value, (fill) => {
      const block = drawnBlockStroke(mountedRoot());
      return legendSwatch({ fill, stroke: block?.color, width: block?.width });
    }, rename);
  };

  /** @param {(options?: { commit?: boolean }) => unknown} handler The root's refresh of the Legend geometry. */
  const setLegendGeometryChangedHandler = (handler) => {
    legendGeometryChangedHandler = typeof handler === 'function' ? handler : null;
  };

  /** @param {{ commit?: boolean }} [options] */
  const onLegendGeometryChanged = (options) => legendGeometryChangedHandler?.(options);

  // B19 (D-07, D-08): a History step made on another batch Result. Its
  // restored list describes that Result, so the displayed Result's list is
  // written from the rows it shows and the step's shared Legend intent, from
  // its other side `from` to the restored list: captions, colors, deletions,
  // returning rows, and the order. The rows it shows are listed from `from`,
  // the list the Result was drawn from: each under its own key's name, never
  // a name another key's edit lands on it. An entry only another Result draws
  // is never listed here; its rename stays, as a draw keeps the rename of a
  // row it does not draw (OV-120), and an entry only this Result draws stays;
  // the port then shows the list. Outside a batch, or when `from` lists the
  // rows this Result shows, the restored list describes this Result and
  // stays. Returns whether the list was rewritten.
  /** @param {{ from?: EntryRecord[] | null }} [options] */
  const adoptRestoredLegend = ({ from = null } = {}) => {
    const drawing = state.activeDrawing();
    const svg = svgContainer.value?.querySelector?.('svg');
    /** @type {readonly EntryRecord[]} */
    const restored = drawing.legendEntries.value;
    if (!svg || results.value.length < 2 || !Array.isArray(from)) return false;
    const mounted = listLegendRows(svg, {
      entries: from, dormant: drawing.dormantLegendEntries.value, overrides: drawing.legendColorOverrides, asShown: true,
      inventory: originalLegendOrder.value
    });
    if (!mounted) return false;
    // A row is its key and the name it shows: two rows may show one name.
    /** @param {EntryRecord} entry */
    const shown = (entry) => `${legendEntryKey(entry)}\u0000${legendCaption(entry)}`;
    const fromRows = new Set(from.map(shown));
    if (mounted.entries.length === fromRows.size && mounted.entries.every((entry) => fromRows.has(shown(entry)))) {
      return false;
    }
    /** @param {readonly EntryRecord[]} list */
    const byKey = (list) => new Map(list.filter(legendCaption).map((entry) => [/** @type {string} */ (legendEntryKey(entry)), entry]));
    const before = byKey(from);
    const after = byKey(restored);
    // A row no Result's inventory lists is an editor row; a returning row is
    // this Result's own or an editor row.
    const inventories = [...inventoryByResult.values(), originalLegendOrder.value];
    /** @param {EntryRecord} entry */
    const editorRow = (entry) => !inventories.some((inventory) => inventory.includes(legendEntryKey(entry)));
    const mountedKeys = new Set(mounted.entries.map(legendEntryKey));
    const returning = [...after.values()].filter((entry) => (
      !before.has(legendEntryKey(entry)) && !mountedKeys.has(legendEntryKey(entry))
      && (originalLegendOrder.value.includes(legendEntryKey(entry)) || editorRow(entry))
    ));
    /** @param {EntryRecord} entry @param {EntryRecord} next */
    const stepColor = (entry, next) => {
      const previous = before.get(legendEntryKey(next));
      return !previous || !samePaint(previous.color, next.color) ? next.color : entry.color;
    };
    /** @type {EntryRecord[]} */
    let entries = mounted.entries.flatMap((entry) => {
      const next = after.get(legendEntryKey(entry));
      if (!next) return before.has(legendEntryKey(entry)) ? [] : [entry];
      return [{ ...entry, caption: legendCaption(next), color: stepColor(entry, next), featureIds: next.featureIds || [] }];
    });
    entries = [...entries, ...returning];
    entries = adoptedEntryOrder(entries, {
      before, after, returning, generated: restored.filter((entry) => !editorRow(entry)),
      inventories: [...inventoryByResult.values()], inventory: originalLegendOrder.value, orderEdited: drawing.legendOrderEdited.value
    });
    replaceDormantLegendRows(drawing.slices.paint, keptRowsOf(dormantAfterDraw(drawing, {
      previous: [...restored], dormant: [...drawing.dormantLegendEntries.value], drawn: entries
    })));
    replaceLegendRows(drawing.slices.paint, listedRowsOf(entries));
    return true;
  };

  // The displayed Result's inventory (`originalLegendOrder`, Python's order
  // of its rows) and its stored copy, which `adoptResultInventory` adopts
  // when the Result is displayed again.
  /** @param {readonly PythonLegendKey[]} inventory */
  const writeDisplayedInventory = (inventory) => {
    originalLegendOrder.value = [...inventory];
    const identity = readActiveResultIdentity?.() || '';
    if (identity) inventoryByResult.set(identity, [...inventory]);
  };

  // The Legend rows the specific-color rules draw (`ruleIntents`, without the
  // keys deleted after the commit, `deletionHandover`), computed on the listed rows
  // (R1, R13): the rows the rules own (by key, `ownedKeys`, which the rule
  // owner names) and the listed rows of a wanted key and the color they show
  // are diffed with the wanted rows; a listed row the rules do not own with a
  // wanted key in another color stops the commit (OV-644). The rule owner runs its transition and
  // then `apply` in one History step, while `isCurrent` holds; `apply` writes
  // the rows into the intent, a row the commit splits off right after the row
  // `placement.after` (D-29), the rows of `legendOrder` where it puts them
  // (`inAnsweredLegendOrder`), and returns the rows the displayed Result shows
  // at once until Python draws them (gaps 1 and 2; null when the rows only
  // change color). A row of `rekeyed` (old key to new key) is one row whose
  // key the commit changes: a rule row the rule table change re-allocates
  // (OV-645), or a whole row a rename gives a new key (OV-158). The row the
  // commit adds under the new key takes the place of the row it removes under
  // the old one, with every record stored under the old key, in the list and
  // in the generated inventory, so the order stays the default order or the
  // user's. A renamed type row the commit removes keeps its name dormant
  // while `defaultRowOf` gives its type (`rowTypeOf`) a default row (V-OD27). Resolves to
  // false when the Result or the caller became stale.
  /**
   * @param {(EntryRecord & { name?: string })[]} ruleIntents
   * @param {{ drawing?: DrawingState, ownedKeys?: ReadonlySet<PythonLegendKey>, isCurrent?: () => boolean,
   *   placement?: LegendRowPlacement | null, rekeyed?: ReadonlyMap<PythonLegendKey, PythonLegendKey>,
   *   legendOrder?: readonly PythonLegendKey[] | null, defaultRowOf?: DefaultRowOf, rowTypeOf?: RowTypeOf }} [options]
   */
  const prepareFileLegendEntries = async (ruleIntents, {
    drawing = state.activeDrawing(), ownedKeys = NO_OWNED_KEYS, isCurrent = () => true, placement = null, rekeyed = new Map(),
    legendOrder = null, defaultRowOf = NO_DEFAULT_ROW,
    rowTypeOf = OWN_ROW_TYPE
  } = {}) => {
    const mountedSvg = svgContainer.value?.querySelector('svg');
    if (getAllFeatureLegendGroups(mountedSvg).length === 0) {
      return { diff: { add: [], update: [], remove: [], unchanged: [] }, reorders: false, isCurrent: () => true, apply: () => null };
    }
    // A listed row is its key: an intent's `caption` is its row's key, and
    // its color the one it shows (OV-282: the palette's for a palette row).
    const shown = readLegendRowColors(drawing);
    /** @type {{ caption: PythonLegendKey, color: string }[]} */
    const listed = drawing.legendEntries.value
      .map((/** @type {EntryRecord} */ entry) => ({ caption: legendEntryKey(entry), color: paintKey(shown.listed(entry)) }));
    const { owned, handover, intents } = ruleCommitRows(ruleIntents, listed, new Set(drawing.deletedLegendEntries.value.map(legendEntryKey)), {
      ownedKeys, rekeyed
    });
    const desiredByCaption = new Map(intents.map((intent) => [intent.caption, paintKey(intent.color)]));
    for (const intent of intents) {
      const existing = listed.find((entry) => entry.caption === intent.caption);
      if (existing && !owned.includes(existing) && existing.color !== paintKey(intent.color)) {
        // OV-644: a typed refusal; its context names no row key.
        throw diagnosticError('LEGEND_ROW_CONFLICT', {}, { stage: 'rule-validation', operation: 'evaluateRules' });
      }
    }
    const reusable = listed.filter((entry) => !owned.includes(entry) && desiredByCaption.get(entry.caption) === entry.color);
    const diff = diffLegendIntents([...owned, ...reusable], intents);
    if (!isCurrent() || svgContainer.value?.querySelector('svg') !== mountedSvg) return false;
    const removedKeys = new Set(diff.remove.map(({ caption }) => caption));
    const inDefaultOrder = () => !drawing.legendOrderEdited.value;
    /** @param {EntryRecord} entry */
    const keyOf = (entry) => legendEntryKey(entry);
    // Whether Python's answer, in the default order, moves a listed row the
    // commit keeps: the displayed Result shows the answer's order at once
    // (`order`), which no later live compile keeps, so the commit asks for
    // the automatic rerender (`reorders`).
    /** @template T @param {readonly T[]} kept @param {readonly T[]} answered */
    const movesKeptRow = (kept, answered) => answered.filter((entry) => kept.includes(entry)).some((entry, index) => entry !== kept[index]);
    // The re-keyed rows the commit keeps in place under their new keys (`rekeyedRowMoves`): a kept row too, so a
    // re-keyed row the answer moves (its first drawing rule changes, OV-2264) is shown and recorded there (OV-4375).
    const moves = rekeyedRowMoves(rekeyed, removedKeys, new Map(diff.add.map((row) => [row.caption, row])), handover);
    /** @type {PythonLegendKey[]} */
    const listedKept = drawing.legendEntries.value.map(keyOf).flatMap((/** @type {PythonLegendKey} */ key) => (
      moves.has(key) ? [/** @type {PythonLegendKey} */ (moves.get(key))] : removedKeys.has(key) ? [] : [key]));
    const reorders = Boolean(legendOrder) && inDefaultOrder()
      && movesKeptRow(listedKept, inAnsweredLegendOrder(listedKept, new Map(), legendOrder || [], String, true).items);
    return {
      diff,
      reorders,
      isCurrent: () => svgContainer.value?.querySelector('svg') === mountedSvg,
      apply: () => {
        const inDefault = inDefaultOrder();
        const removed = removedKeys;
        // An intent's `caption` is its row's key; its `name` is the rule's caption.
        const names = new Map(intents.map((intent) => [legendCaption(intent), intent.name]));
        // A row the rules draw shows their color (`displayedLegendRowColors`): a row the
        // commit adds, or an editor row it recolors (one an earlier commit added before
        // a Generate drew it), holds it, as no other owner does (OV-282).
        const colors = new Map([...diff.update, ...diff.unchanged].map(({ caption, color }) => [caption, color]));
        const added = new Map(diff.add.map(({ caption, color }) => [caption, { caption, originalCaption: caption, color, featureIds: [] }]));
        /** @type {EntryRecord[]} */
        let entries = drawing.legendEntries.value.map((/** @type {EntryRecord} */ entry) => (
          colors.has(legendEntryKey(entry)) && !originalLegendOrder.value.includes(legendEntryKey(entry))
            ? { ...entry, color: colors.get(legendEntryKey(entry)) } : entry
        ));
        // A re-keyed row (OV-645) is the row the commit removes, added under
        // its new key: the row and every record stored under its key move to
        // the new key in place (OV-660), so it keeps its place, its rank in
        // the inventory, and its edits; the Result shows it before the row it
        // replaces. A deleted row moves with its deletion (`deletionHandover`).
        /** @type {Map<string, string>} A row the commit adds, and the row it is shown before. */
        const before = new Map([...moves].map(([from, to]) => [to, from]));
        if (moves.size > 0) {
          // The moved row is the added one: it shows the name of its rules.
          const movedTo = new Set(moves.values());
          entries = moveLegendRecords(drawing, entries, moves).map((entry) => (
            movedTo.has(legendEntryKey(entry)) ? { ...entry, caption: legendEntryKey(entry) } : entry
          ));
          moves.forEach((to) => added.delete(to));
        }
        // D-29: a row a commit splits off a row goes right after the row of
        // its name, and the Result shows it there. That place is the user's
        // order: the commit records it as a Move does (`orderLegendRows`), in
        // its History step, so the redraw and Generate replay it (PD-OI-063).
        /** @type {PythonLegendKey[]} The added rows placed in the list. */
        const placed = [];
        const split = placement && added.get(placement.caption);
        const target = split ? entries.findIndex((entry) => legendEntryKey(entry) === placement.after) : -1;
        if (placement && split && target >= 0) {
          entries = [...entries.slice(0, target + 1), split, ...entries.slice(target + 1)];
          added.delete(placement.caption);
          placed.push(placement.caption);
        }
        entries = withoutRemovedRows(drawing, entries, removed, { defaultRowOf, rowTypeOf }, (rows) => replaceDormantLegendRows(drawing.slices.paint, rows));
        /** @type {PythonLegendKey[] | null} */
        let order = null;
        if (legendOrder) {
          const kept = entries;
          const answered = inAnsweredLegendOrder(entries, added, legendOrder, keyOf, inDefault);
          entries = answered.items;
          answered.placed.forEach((key) => { added.delete(key); placed.push(key); });
          // Rows in Python's order are no edit (D-08): in the default order,
          // the inventory takes the answer's order and the rows placed, so
          // the list stays the default order, Generate replays no order on
          // another Result, and a Session saves none. Only a commit that adds
          // a row or moves one (`reorders`) writes it: the rule owner runs
          // those as checkpoint steps, which record the inventory.
          if (inDefault && (answered.placed.length > 0 || reorders)) {
            const inventory = originalLegendOrder.value;
            const keys = new Map(answered.placed.filter((key) => !inventory.includes(key)).map((key) => [key, key]));
            writeDisplayedInventory(inAnsweredLegendOrder(inventory, keys, legendOrder, String, true).items);
            if (reorders && movesKeptRow(kept, entries)) order = [...entries, ...added.values()].map(keyOf);
          }
        }
        for (const key of placed) {
          const next = entries[entries.findIndex((entry) => legendEntryKey(entry) === key) + 1];
          if (next) before.set(key, legendEntryKey(next));
        }
        // The record of the user's order (as a Move writes it): a split row
        // placed right after its target row makes the order the user's own
        // (Owner 2026-10-30: a Keep both row stays right after its target
        // row), even where that place is last, which the default order also
        // puts last but Python draws a new rule row first (OV-4244); an
        // edited order stays edited, and a commit that places none keeps it.
        orderLegendRows(drawing.slices.paint, listedRowsOf([...entries, ...added.values()]), !inDefault || target >= 0);
        const rows = {
          add: diff.add.map(({ caption, color }) => ({
            caption, color, ...(names.get(caption) ? { name: names.get(caption) } : {}),
            ...(before.has(caption) ? { before: before.get(caption) } : {})
          })),
          retire: [...removed],
          ...(order ? { order } : {})
        };
        return rows.add.length > 0 || rows.retire.length > 0 || order ? rows : null;
      }
    };
  };

  // Moves the drawing's Legend records, the generated inventory and colors, the open Stroke options, and the list
  // identity (`rekeyLegendRowIds`) of each re-keyed row to its new key (`rekeyLegendRecords`, OV-660); returns
  // `entries`, the list being written, moved. With `takenBack` (Delete settings takes back the rule rows that name a
  // feature instance of a turned-off record, which no Result draws), which moves no row, the `removed` rule rows
  // leave the list and the added captions, and their records retire as a rule commit retires them
  // (`retireRuleRowRecords`, V7); the inventory, colors, and Stroke options, which are the Result's, stay.
  /**
   * @param {DrawingState} drawing
   * @param {readonly EntryRecord[]} entries
   * @param {ReadonlyMap<PythonLegendKey, PythonLegendKey>} moves
   * @param {{ removed: ReadonlySet<PythonLegendKey> } | null} [takenBack] The ids of the removed rule rows.
   * @returns {EntryRecord[]}
   */
  const moveLegendRecords = (drawing, entries, moves, takenBack = null) => {
    if (takenBack) {
      const { removed } = takenBack;
      const listed = entries.filter((entry) => !removed.has(legendEntryKey(entry)));
      retireRuleRowRecords(drawing.slices.paint, removed);
      replaceLegendRows(drawing.slices.paint, listedRowsOf(listed));
      replaceAddedLegendCaptions(drawing.slices.paint,
        [...drawing.addedLegendCaptions.value].filter((caption) => !removed.has(/** @type {PythonLegendKey} */ (caption))));
      return listed;
    }
    const strokeOptionsOpen = state.legendStrokeOptionsOpen || new Set();
    rekeyLegendRowIds(moves);
    const moved = rekeyLegendRecords({
      entries: [...entries],
      deletedEntries: drawing.deletedLegendEntries.value,
      dormantEntries: drawing.dormantLegendEntries.value,
      colorOverrides: { ...drawing.legendColorOverrides },
      strokeOverrides: { ...drawing.legendStrokeOverrides },
      addedCaptions: [...drawing.addedLegendCaptions.value],
      originalOrder: originalLegendOrder.value,
      originalColors: originalLegendColors.value,
      strokeOptionsOpen: [...strokeOptionsOpen]
    }, moves);
    rekeyLegendPaint(drawing.slices.paint, {
      ...moved, deletedEntries: keptRowsOf(moved.deletedEntries), dormantEntries: keptRowsOf(moved.dormantEntries)
    });
    originalLegendOrder.value = moved.originalOrder;
    originalLegendColors.value = moved.originalColors;
    strokeOptionsOpen.clear();
    moved.strokeOptionsOpen.forEach((caption) => strokeOptionsOpen.add(caption));
    return moved.entries;
  };

  // The drawing's Legend intent that names a Result's rows.
  /** @param {DrawingState} drawing */
  const legendIntentOf = (drawing) => ({
    entries: drawing.legendEntries.value,
    dormant: drawing.dormantLegendEntries.value,
    deleted: drawing.deletedLegendEntries.value,
    inventory: originalLegendOrder.value,
    hidden: readHiddenTrackRows(drawing),
    overrides: drawing.legendColorOverrides
  });

  /**
   * The drawing's Legend list on the rows of a Result (U3b: one direction,
   * intent to shown rows). A row of Python's is Python's key: the record a
   * rename keeps, else the key of the intent entry that names the row (a
   * Result saved before U3a has no record). It is listed unless a delete the
   * compile sends lands on it, named by the rename the compile sends of its
   * own key (a listed one, else a dormant one, OV-120; `landedRowEdits`), and
   * keeps that entry's feature ids. An editor row is listed when
   * the intent lists it. The Result gives the rows' order and the paint the
   * executor showed from the intent; a row of Python's it does not show takes
   * its place in the inventory (`placeByInventory`). `asShown` lists the rows the Result shows,
   * its deleted and hidden rows and editor rows included, each row of Python's
   * named as a listed one (B19 reads the list a Result showed). Also the
   * generated captions: the keys of the listed rows of Python's. A row of a
   * drawn track the intent hides (`hidden`) is not listed, as the live
   * compile deletes it (OV-1198). A listed row of Python's holds no color: its
   * user's Legend color is its key's in `overrides` (V-OD22), which also tells
   * an edited swatch from Python's; an editor row holds the color it shows (OV-282).
   * @param {SVGSVGElement} svg
   * @param {{ entries: readonly EntryRecord[], dormant?: readonly EntryRecord[], deleted?: readonly EntryRecord[],
   *   inventory?: string[], hidden?: readonly string[], overrides: Readonly<Record<string, string>>, asShown?: boolean }} intent
   * @returns {LegendRowListing | null}
   */
  const listLegendRows = (svg, { entries, dormant = [], deleted = [], inventory = [], hidden = [], overrides, asShown = false }) => {
    const rows = resultLegendRows(svg);
    if (!rows) return null;
    const known = new Set(inventory);
    const { deletedOn, nameOf, colorOn } = landedRowEdits(displayedNextGenerateRows(state, state.activeDrawing(), svg),
      { entries, dormant, deleted, inventory }, overrides);
    const hiddenKeys = new Set(hidden);
    /** @param {(entry: EntryRecord) => boolean} test */
    const intentEntry = (test) => entries.find(test) || dormant.find(test);
    /** @type {ListedEntry[]} */
    const listed = [];
    // Python's rows the Result does not show, e.g. those of a track shown again.
    /** @type {Set<ListedEntry>} */
    const unshown = new Set();
    /** @type {Set<PythonLegendKey>} */
    const generatedCaptions = new Set();
    /** @type {Map<PythonLegendKey, SwatchColor | null>} */
    const swatches = new Map();
    // A row without a key record (a rename saved before U3a) is the intent
    // entry with its caption, unless another row of the Result is Python's
    // row of that entry's key: then it is Python's own row, e.g. a deleted
    // row hidden under the caption a rename took (review M1).
    /** @param {typeof rows[number]} row */
    const namedBy = (row) => {
      // An editor row shows its key; a row of Python's that shows the key of
      // an intent entry is that entry's row.
      const keyed = intentEntry((each) => legendEntryKey(each) === row.key);
      if (row.editor || keyed) return row.editor ? keyed || null : null;
      const entry = intentEntry((each) => legendCaption(each) === row.shownKey);
      return entry && (row.editor || !rows.some((other) => (
        other !== row && other.key === legendEntryKey(entry)
      ))) ? entry : null;
    };
    rows.forEach((row) => {
      if (asShown ? !row.shown : !row.pythonShown) return;
      const named = row.recordedKey === null ? namedBy(row) : null;
      if (row.editor) {
        if (!named && !asShown) return;
      } else {
        const key = named ? legendEntryKey(named) : row.key;
        swatches.set(key, pythonSwatch(row, ownLegendColor((colorOn.get(key) || [key])[0], { python: true, overrides })));
        if (!asShown && deletedOn.has(key)) return;
        // Python drew the row of a hidden track: it stays in the inventory.
        if (!asShown && hiddenKeys.has(key)) {
          generatedCaptions.add(key);
          return;
        }
        const caption = nameOf.get(key) || legendCaption(named) || key;
        const entry = intentEntry((each) => legendEntryKey(each) === key && legendCaption(each) === caption)
          || intentEntry((each) => legendEntryKey(each) === key);
        generatedCaptions.add(key);
        const item = {
          caption, originalCaption: key, xPos: row.xPos, yPos: row.yPos, featureIds: entry?.featureIds || []
        };
        listed.push(item);
        if (!asShown && !row.shown && !row.merged && known.has(key)) unshown.add(item);
        return;
      }
      listed.push({
        caption: asShown ? row.name : legendCaption(named) || row.name,
        originalCaption: row.key,
        color: row.color,
        xPos: row.xPos,
        yPos: row.yPos,
        featureIds: named?.featureIds || []
      });
    });
    /** @param {ListedEntry} item */
    const keyOf = (item) => item.originalCaption;
    const placed = placeByInventory(listed.filter((item) => !unshown.has(item)),
      [...unshown].sort((a, b) => inventory.indexOf(keyOf(a)) - inventory.indexOf(keyOf(b))), inventory, keyOf);
    return { entries: placed, generatedCaptions, swatches };
  };

  // The inventory after a draw: while an edited order is replayed, the
  // surviving categories keep their default order and new ones follow it;
  // otherwise the Result shows the renderer's order, which becomes the default
  // order. Deleted entries keep their place.
  /**
   * @param {DrawingState} drawing
   * @param {{ inventory: readonly PythonLegendKey[], orderEdited: boolean, generatedCaptions: Set<PythonLegendKey>,
   *   rendered: PythonLegendKey[], keep: readonly PythonLegendKey[] }} drawn
   */
  const drawnInventory = (drawing, { inventory: previous, orderEdited, generatedCaptions, rendered, keep }) => {
    const inventory = [...previous, ...keep.filter((caption) => !previous.includes(caption))];
    const retainedCaptions = new Set([
      ...generatedCaptions,
      // A live redraw keeps the rows it stops drawing (a track it hides): an Undo
      // lists them again, and the redraw that shows them again draws them as Python's
      // rows, never as rows the editor adds.
      ...keep,
      ...drawing.deletedLegendEntries.value.map(entry => entry.originalCaption || entry.caption)
    ]);
    const surviving = inventory.filter(caption => retainedCaptions.has(caption));
    if (orderEdited) return [...new Set([...surviving, ...rendered])];
    // A deleted entry the renderer no longer shows keeps its place, so a
    // Restore returns it there (OV-154).
    const order = [...new Set(rendered)];
    return placeByInventory(order, surviving.filter(caption => !order.includes(caption)), inventory, (caption) => caption);
  };
  /** @param {LegendRowListing} listing */
  const renderedCaptions = ({ entries, generatedCaptions }) => entries
    .map(entry => entry.originalCaption)
    .filter(caption => generatedCaptions.has(caption));


  // A drawn Result's inventory (OV-1486). Python's order of its rows is the
  // order the executor recorded when it replayed an edited order over them
  // (`recordedLegendOrder`), else the order the Result shows. The rows a
  // reorder moved are never Python's order: a row Python placed first that an
  // edited order put last would become a default the edited order then equals.
  /**
   * @param {DrawingState} drawing
   * @param {SVGSVGElement} svg
   * @param {LegendRowListing} listing The rows the Result lists.
   * @param {{ inventory: readonly PythonLegendKey[], orderEdited: boolean, keep?: readonly PythonLegendKey[] }} previous The inventory before
   *   the draw, whether the draw replayed an edited order (read when nothing is recorded), and the rows it
   *   keeps though the draw does not draw them.
   * @returns {PythonLegendKey[]}
   */
  const resultInventory = (drawing, svg, listing, { inventory, orderEdited, keep = [] }) => {
    const recorded = recordedLegendOrder(svg);
    return drawnInventory(drawing, {
      inventory,
      keep,
      orderEdited: !recorded && orderEdited,
      generatedCaptions: recorded ? new Set(recorded) : listing.generatedCaptions,
      rendered: recorded || renderedCaptions(listing)
    });
  };
  // The rows of an inventory a Result does not draw.
  /** @param {readonly PythonLegendKey[]} inventory @param {SVGSVGElement} svg @param {LegendRowListing} listing */
  const undrawnRows = (inventory, svg, listing) => {
    const drawn = new Set(recordedLegendOrder(svg) || listing.generatedCaptions);
    return inventory.filter((caption) => !drawn.has(caption));
  };

  /** @param {string[]} liveResultIdentities */
  const pruneResultInventories = (liveResultIdentities) => {
    const live = new Set(liveResultIdentities);
    [...inventoryByResult.keys()].forEach((key) => {
      if (!live.has(key)) inventoryByResult.delete(key);
    });
    [...replayedInventoryResults].forEach((key) => {
      if (!live.has(key)) replayedInventoryResults.delete(key);
    });
    [...undrawnByResult.keys()].forEach((key) => {
      if (!live.has(key)) undrawnByResult.delete(key);
    });
  };

  // A Result about to be displayed has no inventory yet: the Python keys of
  // the rows the drawing lists on it, as the renderer drew them. The stored SVG of a Result changes
  // only through edits made while it is displayed, so this runs before the
  // editor intent is projected onto it. The displayed Result keeps its own
  // inventory in `originalLegendOrder` until `adoptResultInventory`.
  /**
   * @param {SVGSVGElement} svg
   * @param {{ resultIdentity?: string, liveResultIdentities?: string[] }} [options]
   * @returns {PythonLegendKey[]} The Result's inventory.
   */
  const captureResultInventory = (svg, { resultIdentity: identity = '', liveResultIdentities = [] } = {}) => {
    const drawing = state.activeDrawing();
    pruneResultInventories(liveResultIdentities);
    const stored = inventoryByResult.get(identity);
    if (!identity || stored) return stored || [];
    const mounted = listLegendRows(svg, legendIntentOf(drawing));
    const inventory = mounted
      ? resultInventory(drawing, svg, mounted, {
        inventory: originalLegendOrder.value, orderEdited: replayedInventoryResults.has(identity),
        keep: undrawnByResult.get(identity) || []
      })
      : [];
    inventoryByResult.set(identity, inventory);
    replayedInventoryResults.delete(identity);
    undrawnByResult.delete(identity);
    return inventory;
  };

  // E1: a Result of another drawing keeps the inventory it was drawn with; a
  // loaded one arrives with its saved one. It arrives with the one it left
  // with, which followed its live edits (OV-348), so it replaces the stored
  // copy; `adoptResultInventory` adopts it when the Result is displayed.
  /** @param {string | undefined} identity @param {readonly PythonLegendKey[]} inventory */
  const rememberResultInventory = (identity, inventory) => {
    if (!identity || !Array.isArray(inventory)) return;
    inventoryByResult.set(identity, [...inventory]);
  };

  // `originalLegendOrder` is the displayed Result's inventory: after a Result
  // is displayed and after a History restore wrote another Result's value.
  // `restored` marks a restore (Session Load, checkpoint) that installed the
  // displayed Result's own inventory.
  /** @param {string | undefined} identity @param {{ restored?: boolean }} [options] */
  const adoptResultInventory = (identity, { restored = false } = {}) => {
    if (!identity) return;
    const stored = inventoryByResult.get(identity);
    if (stored && !restored) originalLegendOrder.value = [...stored];
    else inventoryByResult.set(identity, [...originalLegendOrder.value]);
  };

  // The rows of the displayed Result's inventory that a live redraw requested
  // now keeps though it stops drawing them: the rows of a drawn track the
  // draft hides (`readHiddenTrackRows`, read while the request that drew them
  // is committed), and those an earlier live redraw kept, which the Result
  // does not draw. Any other row it stops drawing leaves the inventory, so a
  // row the editor adds under that caption is the editor's (review M1).
  /** @param {DrawingState} drawing @returns {LiveRedrawLegend} */
  const liveRedrawLegend = (drawing) => {
    const inventory = originalLegendOrder.value;
    const hidden = new Set(readHiddenTrackRows(drawing));
    const svg = svgContainer.value?.querySelector('svg');
    const listing = svg ? listLegendRows(svg, legendIntentOf(drawing)) : null;
    const undrawn = new Set(svg && listing ? undrawnRows(inventory, svg, listing) : []);
    return { keep: inventory.filter((caption) => hidden.has(caption) || undrawn.has(caption)) };
  };

  // The drawing's Legend list on the displayed Result (`listLegendRows`), the
  // dormant renames a draw or a Result selection leaves, and after a draw the
  // inventory.
  /**
   * @param {{ replaceGeneratedInventory?: boolean, resultSelection?: boolean, liveRedraw?: LiveRedrawLegend | null, liveResultIdentities?: string[] }} [options]
   *   `resultSelection`: another Result of the drawing is shown, whose rows replace those of the Result shown before.
   *   `liveRedraw`: the draw is a live redraw, which keeps these rows of the inventory though it stops drawing them.
   */
  const extractLegendEntries = ({ replaceGeneratedInventory = false, resultSelection = false, liveRedraw = null, liveResultIdentities = [] } = {}) => {
    const drawing = state.activeDrawing();
    readLegendRowNames();
    if (!svgContainer.value) {
      replaceLegendRows(drawing.slices.paint, []);
      return;
    }

    const svg = svgContainer.value.querySelector('svg');
    if (!svg) {
      replaceLegendRows(drawing.slices.paint, []);
      return;
    }

    const previousEntries = drawing.legendEntries.value;
    const previousDormant = drawing.dormantLegendEntries.value;
    const mounted = listLegendRows(svg, legendIntentOf(drawing));
    // OV-120, OV-4816: a draw keeps the rename of each row it does not draw, also when it draws no Legend; the
    // rename applies again when a later Generate draws the row. A Result selection keeps it the same way
    // (OV-4941): the drawing's Legend edits are the drawing's, so the rename of a row only another Result draws
    // stays for the next Generate, a Save, and that Result shown again.
    if (replaceGeneratedInventory || resultSelection) {
      replaceDormantLegendRows(drawing.slices.paint, keptRowsOf(dormantAfterDraw(drawing, {
        previous: [...previousEntries], dormant: [...previousDormant], drawn: mounted ? mounted.entries : []
      })));
    }
    if (!mounted) {
      replaceLegendRows(drawing.slices.paint, []);
      return;
    }
    const visuallySortedEntries = mounted.entries;

    // The recorded order (`legendOrderEdited`, written by the order acts)
    // decides, as in Generate, whether the displayed Result replays an edited
    // order (D-08).
    const orderEdited = drawing.legendOrderEdited.value;
    replaceLegendRows(drawing.slices.paint, listedRowsOf(visuallySortedEntries));

    const identity = readActiveResultIdentity?.() || '';
    if (replaceGeneratedInventory || originalLegendOrder.value.length === 0) {
      // Keep deletion intent; live editor extraction alone must not advance
      // the accepted generated inventory.
      const previous = originalLegendOrder.value;
      originalLegendOrder.value = resultInventory(drawing, svg, mounted, {
        inventory: previous, orderEdited, keep: liveRedraw ? liveRedraw.keep.filter((caption) => previous.includes(caption)) : []
      });
      if (identity && liveRedraw) {
        // The other Results the redraw drew stop drawing the same rows.
        const undrawn = undrawnRows(originalLegendOrder.value, svg, mounted);
        liveResultIdentities.filter((key) => key !== identity && !inventoryByResult.has(key)).forEach((key) => {
          undrawnByResult.set(key, [...new Set([...(undrawnByResult.get(key) || []), ...undrawn])]);
        });
      }
      if (identity) {
        // A draw that replays an edited order shows it on every Result.
        if (replaceGeneratedInventory && orderEdited) {
          liveResultIdentities.filter((key) => key !== identity).forEach((key) => {
            inventoryByResult.delete(key);
            replayedInventoryResults.add(key);
          });
        }
        inventoryByResult.set(identity, [...originalLegendOrder.value]);
      }
    } else if (identity && !inventoryByResult.has(identity)) {
      inventoryByResult.set(identity, [...originalLegendOrder.value]);
    }

    // Python's swatch of each of its rows, the one owner of it (OV-282): each extraction writes those of the rows
    // the Result draws (OV-1725), into a new object, as a held figure keeps the old one; the rows of a batch's
    // other Results keep theirs. Kept as a Session holds them, so a Save and Load round trip keeps them (B24).
    originalLegendColors.value = withDrawnSwatches(originalLegendColors.value, mounted.swatches);
  };

  // The Legend color of the rows of `keys`: the drawing's override of each key
  // and the color of each listed row of them (D-35: the keys a merged row
  // stands for, `legendRowKeys`).
  /** @param {DrawingState} drawing @param {readonly PythonLegendKey[]} keys @param {string} color @param {{ inherit?: readonly PythonLegendKey[] }} [options] */
  const writeLegendRowColor = (drawing, keys, color, { inherit = [] } = {}) => {
    recolorLegendRows(drawing.slices.paint, keys, color, originalLegendOrder.value);
    // The rows of `inherit` follow their type's default color again: no Legend color lands on them, their own or
    // their type key's (`legendRowEditKeys`, D-73).
    inheritedColorKeys(displayedNextGenerateRows(state, drawing, mountedRoot()), drawing.legendColorOverrides, inherit).forEach((key) => setLegendColor(drawing.slices.paint, key, null));
  };

  // A Legend row color writes the editor intent only; app/editor-intent.js
  // shows it on the Result through the executor (`editEditorIntent`). A color
  // the row already shows is no edit (OV-282: the palette's, for a row the
  // palette colors). It colors every row the shown row stands for (D-35).
  /** @param {number} idx @param {string} newColor */
  const updateLegendEntryColor = (idx, newColor) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    const entry = drawing.legendEntries.value[idx];
    if (!entry?.caption) return false;
    if (samePaint(readLegendRowColors(drawing).listed(entry), newColor)) return false;
    writeLegendRowColor(drawing, legendRowKeys(svgContainer.value?.querySelector?.('svg'), legendEntryKey(entry)), newColor);
    return true;
  };

  // Delete a Legend row: the deleted list keeps it for Restore and Generate.
  // It deletes every row the shown row stands for (D-43: the keys a merged row
  // stands for, `legendRowKeys`), so neither is drawn, and each stays deleted
  // when a recolor splits them.
  /** @param {number} idx */
  const deleteLegendEntry = (idx) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    return deleteLegendRows(drawing.slices.paint, rowsStoodFor(drawing.legendEntries.value, idx, svgContainer.value?.querySelector?.('svg')));
  };

  // The editor list with `entry` at its place in the default order: before the
  // first entry the generated inventory ranks after it, else after the last
  // ranked entry; an entry the inventory does not rank goes last, as the
  // default order puts the editor's own rows (`defaultLegendEntryOrder`).
  /**
   * @param {EntryRecord[]} entries
   * @param {EntryRecord} entry
   * @param {string[]} inventory
   */
  const withEntryAtDefaultPlace = (entries, entry, inventory) => {
    /** @param {EntryRecord} item */
    const rank = (item) => inventory.indexOf(legendEntryKey(item));
    const own = rank(entry);
    if (own < 0) return [...entries, entry];
    const next = entries.findIndex((item) => rank(item) > own);
    const at = next >= 0 ? next : entries.reduce((last, item, index) => (rank(item) >= 0 ? index + 1 : last), 0);
    return [...entries.slice(0, at), entry, ...entries.slice(at)];
  };

  // OV-154: Restore and Restore all in the Legend editor. A restored row
  // leaves the deleted list, so Generate draws it again, and the editor list
  // takes it at its place in the default order (PD-OI-063), in the color
  // Generate gives it. Returns the Python keys of the restored rows, which the
  // composition root shows through the port (Python's row returns as Python
  // drew it, its stroke included) and asks Python for when the Result lacks
  // them (O-2); false when no row returned. A stale row of Python's leaves the
  // deleted list unlisted (`listedOnRestore`), as Generate lists no row for it;
  // its Legend stroke and color stay under its key.
  /** @param {number[] | null} [indexes] Indexes into the deleted list; every row when omitted. */
  const restoreDeletedLegendEntries = (indexes = null) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    /** @type {readonly EntryRecord[]} */
    const deleted = drawing.deletedLegendEntries.value;
    const picked = withRowsTogether(deletedRowIdentities(drawing, legendRowNames.value),
      indexes ?? deleted.map((/** @type {unknown} */ _, /** @type {number} */ index) => index));
    const returning = deleted.filter((/** @type {unknown} */ _, /** @type {number} */ index) => picked.has(index));
    if (!svgContainer.value?.querySelector?.('svg') || returning.length === 0) return false;
    const inventory = originalLegendOrder.value.map((/** @type {unknown} */ caption) => String(caption || '').trim());
    const listed = listedOnRestore(returning, inventory, state.legendKeyIsStale);
    const returns = { inventory, overrides: drawing.legendColorOverrides, context: displayedLegendRowContext(state, drawing) };
    const entries = listed.reduce((/** @type {EntryRecord[]} */ list, entry) => (
      withEntryAtDefaultPlace(list, restoredEntry(entry, returns), inventory)), [...drawing.legendEntries.value]);
    restoreLegendRows(drawing.slices.paint, picked, listedRowsOf(entries));
    return listed.map(legendEntryKey).filter((key) => inventory.includes(key));
  };

  return {
    adoptRestoredLegend,
    adoptResultInventory,
    captureResultInventory,
    deleteLegendEntry,
    // Whether Restore leaves out the deleted row at `index` (D-43, `mergedIntoEarlier`).
    deletedLegendEntryMerged: (/** @type {number} */ index) => (
      mergedIntoEarlier(deletedRowIdentities(state.activeDrawing(), legendRowNames.value), index)),
    extractLegendEntries,
    findLegendRowNamed,
    keepBothNamesOf,
    legendEntryMerged,
    legendEntryName,
    legendRowIsNamed,
    legendRowName,
    liveRedrawLegend,
    moveLegendRecords,
    onLegendGeometryChanged,
    prepareFileLegendEntries,
    readLegendRowNames,
    rememberResultInventory,
    restoreDeletedLegendEntries,
    setLegendGeometryChangedHandler,
    shownLegendEntryName,
    shownLegendName,
    updateLegendEntryColor,
    writeLegendRowColor
  };
};
