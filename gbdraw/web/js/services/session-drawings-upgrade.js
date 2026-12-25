// @ts-check
// The Web's move of a Session 46-50 to the drawings of a Session 51 (the
// 46-50 fast path, DESIGN §4.2; Python twin `drawings_document_from_mode_scoped`
// in gbdraw/session_drawings.py, pinned by
// tests/fixtures/sessions/drawings-vectors.json). A state-free module: every
// function reads only the document it is given and two generated modules,
// `SESSION_DRAWINGS_LAYOUT` (the Python layout's field sets,
// tools/generate_web_contracts.py) and `MODE_SLICE_DEFAULTS` (the Web's
// packaged per-mode defaults, tools/generate_mode_slice_defaults.mjs).
//
// It owns the Session 46 Legend rekey (Session 47 keys a Legend's edits by
// row key): `legendEditsByRowKey` and `sessionLegendEditsByRowKey`, twins of
// `legend_edits_by_row_key` and `session_legend_edits_by_row_key`
// (gbdraw/session_io.py), pinned by
// tests/fixtures/sessions/legend-row-key-vectors.json. It owns the Session
// 46-50 move of the Legend rows of color rules to the rules' ids (Session 51):
// `legendRuleRowRekeys`, `legendEditsByRuleRowId` and
// `sessionLegendEditsByRuleRowId`, twins of the functions of those names in
// gbdraw/session_io.py, pinned by
// tests/fixtures/sessions/legend-rule-row-id-vectors.json.
import {
  EXPANDED_RECORD_KEY_SEPARATOR,
  FILE_IMPORT_ORIGIN_SESSION_VERSION,
  MODE_SCOPED_SESSION_VERSION,
  OTHER_MODE_RESULT_EDITOR_FIELDS,
  OTHER_MODE_RESULT_LEGEND_FIELDS,
  OTHER_MODE_RESULT_UI_FIELDS,
  ROW_KEYED_LEGEND_SESSION_VERSION,
  RULE_ROW_ID_LEGEND_SESSION_VERSION,
  SESSION_DRAWINGS_LAYOUT
} from '../contracts/schema.generated.js';
import { MODE_SCOPED_SETTINGS } from '../mode-scoped-settings.generated.js';
import { MODE_SLICE_DEFAULTS } from '../mode-slice-defaults.generated.js';
import { MODE_SLICE_CONTAINERS } from './mode-scoped-migration.js';
import { CIRCULAR_SOURCE_UID } from './drawing/inputs.js';
import { legendEntryKey } from './drawing/paint.js';
import { legendColorIdentity } from './legend-row-names.js';
import { isSavedResetRule, otherFeatureRowKey, ruleRowId, savedRuleCaption } from './specific-color-rules.js';
import { withoutUnarrangedEntries } from './linear-record-layout.js';
import { isCliRecordKey, recordSelectorNumber } from './record-draw-selection.js';
import { normalizeDefaultColor } from '../utils/color-utils.js';
import { diagnosticError } from '../utils/error-normalization.js';
import { normalizeLegendColorOverrides, normalizeStrokeOverrideMap } from './style-overrides.js';
/** @import { LegendEditsUnread } from './style-overrides.js' */
/** @import { FeatureTypeColors } from './specific-color-rules.js' */
/** @import { SessionChecked46 } from '../contracts/session.generated.js' */
/** @import { ResultSetPath } from './session-authority.js' */

/** @param {unknown} value */
const isObject = (value) => value !== null && typeof value === 'object' && !Array.isArray(value);

/** @typedef {'colorOverrides' | 'strokeOverrides'} LegendEditStore */
/**
 * One Session 46 Legend edit that did not stay as it was (`legendEditsByRowKey`):
 * `moved` to the key of the row whose caption it was stored under; kept under
 * its key as `unmatched` (no row shows or holds the key) or as `unshown` (the
 * key of a renamed row that no row shows: Session 46 applied it to that row
 * through Python's key); or a `collision`: a later edit of the store reached
 * the same row (`rowKey`) and Session 46 applied it over this one, dropped
 * (`toKey: null`) unless a stroke field of it is kept (`toKey`: `rowKey`). `slice`: the mode slice, or `draft` (`sessionLegendEditsByRowKey`).
 * @typedef {{ store: LegendEditStore, fromKey: string, toKey: string, outcome: 'moved' | 'unmatched' | 'unshown', slice?: string }
 *   | { store: LegendEditStore, fromKey: string, toKey: string | null, outcome: 'collision', rowKey: string, slice?: string }} LegendEditRekey
 */

// The rows a Session 46 Legend's edits reach (Session 46 Load,
// `normalizeSessionLegendEntries` and `normalizeEditorStateData` at
// 9839de8e: an entry with a caption and a usable color, the first of each
// caption in its list), by the caption each row shows (`draftLegendRows` at
// 9839de8e): a listed row before a dormant one (the later dormant entry of a
// caption wins), and a deleted row as its Restore shows it. A dormant entry
// that is not renamed, or whose key a listed or deleted row holds, is no row.
// `renamedKeys`: the keys of the renamed rows.
/** @param {Record<string, unknown>} legend */
const session46LegendRows = (legend) => {
  /** @param {string} list @returns {{ caption: string, key: string, dormant: boolean }[]} */
  const loaded = (list) => {
    const entries = legend[list];
    /** @type {Set<string>} */
    const captions = new Set();
    return (Array.isArray(entries) ? entries : []).flatMap((/** @type {unknown} */ entry) => {
      if (!isObject(entry)) return [];
      const row = /** @type {{ caption?: unknown, originalCaption?: unknown, color?: unknown, dormant?: unknown }} */ (entry);
      const caption = String(row.caption || '').trim();
      if (!caption || !normalizeDefaultColor(row.color) || captions.has(caption)) return [];
      captions.add(caption);
      return [{ caption, key: legendEntryKey(row), dormant: row.dormant === true }];
    });
  };
  const entries = loaded('entries');
  const listed = entries.filter(({ dormant }) => !dormant);
  const deleted = loaded('deletedEntries');
  const listedKeys = new Set(listed.map(({ key }) => key));
  const deletedKeys = new Set(deleted.map(({ key }) => key));
  const dormant = [...loaded('dormantEntries'), ...entries.filter((entry) => entry.dormant)]
    .filter(({ caption, key }) => caption !== key && !listedKeys.has(key) && !deletedKeys.has(key));
  /** @type {Map<string, string>} */
  const rowOf = new Map([...dormant, ...listed].map(({ caption, key }) => [caption, key]));
  deleted.forEach(({ caption, key }) => { if (!rowOf.has(caption)) rowOf.set(caption, key); });
  const renamedKeys = new Set([...listed, ...dormant, ...deleted].filter(({ caption, key }) => caption !== key).map(({ key }) => key));
  return { rowOf, renamedKeys };
};

// A Session 46 Legend (a slice's, or a flat draft's, `editorState.legend`)
// read as Session 47, and what the reading did to each edit that did not stay
// as it was. Session 46 stored the Legend color and stroke edits under the
// caption a row shows, Session 47 under the row key (`legendEntryKey`). Each
// row key gets the value Session 46 applied to that row (`compileDirectEditorMutationPlan`
// at 9839de8e, app/candidate-render.js): the stores as Load reads them
// (style-overrides.js), each edit reaching the row whose caption it is
// stored under, else the row of Python's key of that name; the color edits in
// their order, then the strokes in the order of the color edits' keys and then
// their own; a later edit painted over an earlier one, a stroke field by field
// (`strokeColor`, `strokeWidth`). Other fields are kept as they are. The
// outcomes are data for Load's repair report, computed before Load commits;
// the twin is `legend_edits_by_row_key` (gbdraw/session_io.py).
/**
 * @template {Record<string, unknown>} Legend
 * @param {Legend} legend
 * @param {LegendEditsUnread | null} [unread] Written: the edits the stores' reading drops (Load lists them).
 * @returns {{ legend: Legend, outcomes: LegendEditRekey[] }}
 */
export const legendEditsByRowKey = (legend, unread = null) => {
  const { rowOf, renamedKeys } = session46LegendRows(legend);
  /** @param {string} key */
  const rowKeyOf = (key) => rowOf.get(key) || key;
  const colors = normalizeLegendColorOverrides(legend.colorOverrides, unread?.colors);
  const strokes = normalizeStrokeOverrideMap(legend.strokeOverrides, { requireOverride: true, losses: unread?.strokes });
  /** @type {Record<string, unknown>} */
  const read = { ...legend };
  /** @type {LegendEditRekey[]} */
  const outcomes = [];
  /**
   * @template T
   * @param {LegendEditStore} store
   * @param {Record<string, T>} edits
   * @param {string[]} order
   * @param {(earlier: T | undefined, later: T) => T} paint
   * @param {(edit: T) => string[]} fieldsOf The fields an edit sets; a row keeps each from its last edit that sets it.
   */
  const keyByRow = (store, edits, order, paint, fieldsOf) => {
    if (!isObject(legend[store])) return;
    const lastOf = new Map(order.map((key) => [rowKeyOf(key), key]));
    /** @param {string} key @param {string} field */
    const fieldOf = (key, field) => JSON.stringify([rowKeyOf(key), field]);
    const fieldLastOf = new Map(order.flatMap((key) => fieldsOf(edits[key]).map((field) => [fieldOf(key, field), key])));
    /** @type {Record<string, T>} */
    const keyed = {};
    order.forEach((key) => {
      const rowKey = rowKeyOf(key);
      keyed[rowKey] = paint(keyed[rowKey], edits[key]);
      if (lastOf.get(rowKey) !== key) {
        const kept = fieldsOf(edits[key]).some((field) => fieldLastOf.get(fieldOf(key, field)) === key);
        outcomes.push({ store, fromKey: key, toKey: kept ? rowKey : null, outcome: 'collision', rowKey });
      } else if (rowKey !== key) outcomes.push({ store, fromKey: key, toKey: rowKey, outcome: 'moved' });
      else if (!rowOf.has(key)) outcomes.push({ store, fromKey: key, toKey: key, outcome: renamedKeys.has(key) ? 'unshown' : 'unmatched' });
    });
    read[store] = keyed;
  };
  const colorKeys = Object.keys(colors);
  keyByRow('colorOverrides', colors, colorKeys, (_earlier, later) => later, () => ['color']);
  keyByRow('strokeOverrides', strokes, [...new Set([...colorKeys, ...Object.keys(strokes)])].filter((key) => Object.hasOwn(strokes, key)),
    (earlier, later) => ({ ...earlier, ...later }), (edit) => Object.keys(edit));
  return { legend: /** @type {Legend} */ (read), outcomes };
};

// A Session document of `version` with each Legend's edits keyed by row key:
// every mode slice's (Session 46), and the flat draft's of a Session 27-44;
// with the outcomes of `legendEditsByRowKey`, each naming its slice. A
// Session 47 or later is returned as it is.
/**
 * @template {Record<string, unknown>} Session
 * @param {Session} session
 * @param {number} version
 * @param {{ slice: string, unread: LegendEditsUnread }[] | null} [unread] Written: what each slice's reading drops.
 * @returns {{ session: Session, outcomes: LegendEditRekey[] }}
 */
export const sessionLegendEditsByRowKey = (session, version, unread = null) => {
  /** @type {LegendEditRekey[]} */
  const outcomes = [];
  if (version >= ROW_KEYED_LEGEND_SESSION_VERSION) return { session, outcomes };
  /** @template {Record<string, unknown>} Holder @param {Holder} holder @param {string} slice @returns {Holder} */
  const withRowKeyedLegend = (holder, slice) => {
    const editor = holder.editorState;
    if (!isObject(editor) || !isObject(/** @type {Record<string, unknown>} */ (editor).legend)) return holder;
    const editorState = /** @type {Record<string, unknown>} */ (editor);
    /** @type {LegendEditsUnread} */
    const sliceUnread = { colors: [], strokes: { leaves: [], dropped: 0 } };
    const read = legendEditsByRowKey(/** @type {Record<string, unknown>} */ (editorState.legend), unread ? sliceUnread : null);
    read.outcomes.forEach((outcome) => outcomes.push({ ...outcome, slice }));
    unread?.push({ slice, unread: sliceUnread });
    return { ...holder, editorState: { ...editorState, legend: read.legend } };
  };
  const read = withRowKeyedLegend(session, 'draft');
  if (!isObject(read.modes)) return { session: read, outcomes };
  return {
    session: {
      ...read,
      modes: Object.fromEntries(Object.entries(/** @type {Record<string, unknown>} */ (read.modes)).map(([mode, slice]) => [
        mode, isObject(slice) ? withRowKeyedLegend(/** @type {Record<string, unknown>} */ (slice), mode) : slice
      ]))
    },
    outcomes
  };
};

// ---------------------------------------------------------------------------
// The move of a Session 46-50 Legend's rule rows to the rules' ids.

/**
 * One row key of a Session 46-50 Legend that a group of color rules drew
 * (`legendRuleRowRekeys`): `fromKey`, the ids of the rules that draw the row
 * now (`toKeys`, in rule order, at least one), the rules' caption (`name`), and whether
 * `fromKey` is also a renderer row of the same fill that the rules joined
 * (`kept`); `slice`: the mode slice (`sessionLegendEditsByRuleRowId`).
 * @typedef {{ fromKey: string, toKeys: string[], name: string, kept: boolean, slice?: string }} LegendRuleRowRekey
 */
/**
 * A Legend edit or entry of a Session 46-50 that the move to the rule ids
 * could not place (`legendEditsByRuleRowId`): the `store` and key it was
 * under (`fromKey`), the id it moved to (`toKey`), which already held a
 * record of its own (stored there, or moved there first), and the name of
 * that row (`name`: the caption of the record that holds it). Load lists
 * each (`legend-edit-rekey-dropped`); `at`: the path of its Legend in the
 * Session (`sessionLegendEditsByRuleRowId`). The twin of
 * `DroppedRuleRowRecord` (gbdraw/session_io.py).
 * @typedef {{ store: 'colorOverrides' | 'strokeOverrides' | 'entries' | 'dormantEntries' | 'deletedEntries',
 *   fromKey: string, toKey: string, name: string, at?: string }} DroppedRuleRowRecord
 */

/** The row lists of a Legend (`_LEGEND_ROW_LISTS`). */
const LEGEND_ROW_LISTS = /** @type {const} */ (['entries', 'dormantEntries', 'deletedEntries']);
/** The row lists the mode split moves into a slice's Legend (`_SLICE_LEGEND_ROW_LISTS`: those the registry holds). */
export const SLICE_LEGEND_ROW_LISTS = LEGEND_ROW_LISTS.filter((store) => /** @type {readonly RegistryRow[]} */ (
  MODE_SCOPED_SETTINGS.rows
).some((row) => row.domain === 'editorState.legend' && row.path === store));
const LEGEND_KEY_LISTS = /** @type {const} */ (['originalOrder', 'addedCaptions']);
const LEGEND_KEYED_STORES = /** @type {const} */ (['colorOverrides', 'strokeOverrides', 'originalColors']);

/** @param {Fields} entry */
const legendRecordKey = (entry) => String(entry.originalCaption || entry.caption || '').trim();
/** @param {Fields} legend @param {string} store @returns {Fields[]} */
const legendRowsOf = (legend, store) => {
  const rows = legend[store];
  return Array.isArray(rows) ? rows.filter(isObject) : [];
};
// Python's order of `str`: by code point, not by UTF-16 code unit.
/** @param {string} left @param {string} right */
const byCodePoint = (left, right) => {
  const a = [...left];
  const b = [...right];
  for (let index = 0; index < Math.min(a.length, b.length); index += 1) {
    const difference = /** @type {number} */ (a[index].codePointAt(0)) - /** @type {number} */ (b[index].codePointAt(0));
    if (difference) return difference;
  }
  return a.length - b.length;
};
/** `unique_legend_key`. @param {ReadonlySet<string>} reserved @param {string} preferred */
const uniqueLegendKey = (reserved, preferred) => {
  if (!reserved.has(preferred)) return preferred;
  let suffix = 2;
  while (reserved.has(`${preferred} (${suffix})`)) suffix += 1;
  return `${preferred} (${suffix})`;
};

/**
 * `_SavedRuleRowLists`: the row lists of a saved Legend that tell the key a
 * color rule's row had at Save. `shown`: the rows the drawing's last listing
 * showed (`entries` without `dormant`), each with its fill identity (the
 * color of the first such record of its key in the Legend read; null when
 * that record has none); `deleted`: the `deletedEntries`; `dormant`: the
 * dormant entries and `dormantEntries`; `order`: `originalOrder`;
 * `original`: the `originalColors` fills by key. The callers of the two
 * twins hand them the saved file's rows, not the rows Load's read keeps: the
 * CLI's read, Web Load of a Session 46-50 and Gallery publication the
 * document's own Legend, Web Load of a Session 27-44 the row lists it sends
 * beside the document it read (`legendRowLists`) for the slice the mode split
 * moved the file's rows to, and its own Legend for the other slice.
 * @typedef {{ shown: ReadonlyMap<string, string | null>, deleted: ReadonlySet<string>,
 *   dormant: ReadonlySet<string>, order: ReadonlySet<string>, original: ReadonlyMap<string, string> }} SavedRuleRowLists
 */
/** `_saved_rule_row_lists`. @param {Fields} legend @returns {SavedRuleRowLists} */
const savedRuleRowLists = (legend) => {
  const colors = legend.originalColors;
  /** @type {Map<string, string>} */
  const original = new Map(isObject(colors) ? Object.entries(mapping(colors)).map(([key, color]) => [key, legendColorIdentity(color)]) : []);
  const entries = legendRowsOf(legend, 'entries');
  /** @type {Map<string, string | null>} */
  const shown = new Map();
  entries.filter((row) => row.dormant !== true).forEach((row) => {
    const key = legendRecordKey(row);
    if (!shown.has(key)) shown.set(key, row.color != null ? legendColorIdentity(row.color) : null);
  });
  const dormant = [...entries.filter((row) => row.dormant === true), ...legendRowsOf(legend, 'dormantEntries')];
  const order = legend.originalOrder;
  return {
    shown,
    deleted: new Set(legendRowsOf(legend, 'deletedEntries').map(legendRecordKey)),
    dormant: new Set(dormant.map(legendRecordKey)),
    order: new Set(Array.isArray(order) ? order.filter((key) => typeof key === 'string') : []),
    original,
  };
};

/**
 * The type colors a slice's drawing may have drawn its rules in, called only
 * for a rule that needs them: those Load reads the drawing's saved Results in
 * (`savedResetTypeColors` of its stored palette), the drawn ones first.
 * @typedef {() => readonly FeatureTypeColors[]} SavedTypeColors
 */
/**
 * The type colors of each mode slice (`SavedTypeColors`), given its `mode`,
 * its `config` and its mode's committed set (`set`: the Session's top level or
 * `otherModeResult`; null when no set is of its mode). The caller owns them:
 * Load passes the colors it reads the saved Results in; a caller without
 * drawn colors passes `NO_SAVED_TYPE_COLORS`.
 * @typedef {(slice: { mode: string, config: Fields, set: Fields | null }) => SavedTypeColors} SliceTypeColors
 */
/** No type colors: no rule reads as a reset rule. @type {SliceTypeColors} */
export const NO_SAVED_TYPE_COLORS = () => () => [];

/**
 * `_rule_row_groups`: a slice's color rules (`config.rules`) by caption as read
 * (`savedRuleCaption`) and fill identity, each with the keys of the rows its
 * rules draw (`ruleRowId`; none for a rule of every feature type, which drew
 * no row). A rule an older Reset fill color wrote (`isSavedResetRule`)
 * took its part in v0.14.5's keys, but Load reads it as a rule of the type
 * color value without a caption, which draws no rule row: its features are
 * drawn in their type's row, so its member is its feature type's key (D-71).
 * @param {unknown} rules
 * @param {SavedTypeColors} typeColors
 */
const ruleRowGroups = (rules, typeColors) => {
  /** @type {Map<string, Map<string, string[]>>} */
  const groups = new Map();
  (Array.isArray(rules) ? rules : []).filter(isObject).forEach((/** @type {Fields} */ rule) => {
    const color = String(rule.color || '').trim();
    const caption = savedRuleCaption(String(rule.cap || ''), color);
    if (!caption.trim()) return;
    const featureType = String(rule.feat || '').trim();
    const fills = groups.get(caption) || new Map();
    groups.set(caption, fills);
    const fill = legendColorIdentity(color);
    const members = fills.get(fill) || [];
    fills.set(fill, members);
    if (featureType === '*') return;
    const id = isSavedResetRule(rule, caption, typeColors) ? featureType : ruleRowId({ feat: featureType, qual: String(rule.qual || ''), val: String(rule.val || ''), color, cap: caption });
    if (!members.includes(id)) members.push(id);
  });
  return groups;
};

/**
 * `_rule_row_bracket_chain`: the first `caption [fill]` key the allocation
 * could give (`k1`: not a reserved key, else its `(2)`, `(3)` ...), and the
 * last key of its chain that `present` holds: a row named exactly `k1` pushed
 * the rule on to the next key, so each next key counts while the one before
 * it is present (null when `k1` is not).
 * @param {ReadonlySet<string>} reserved @param {string} caption @param {string} fill
 * @param {ReadonlySet<string>} present
 * @returns {[string, string | null]}
 */
const ruleRowBracketChain = (reserved, caption, fill, present) => {
  const preferred = `${caption} [${fill}]`;
  const taken = new Set(reserved);
  const first = uniqueLegendKey(taken, preferred);
  let key = first;
  /** @type {string | null} */
  let found = null;
  while (present.has(key)) {
    found = key;
    taken.add(key);
    key = uniqueLegendKey(taken, preferred);
  }
  return [first, found];
};

/**
 * `_rule_row_save_key`: the key the row of one caption and fill had at Save,
 * read from the saved Legend's row lists and its inventory alone (the rows
 * the last listing showed, deleted and left dormant, and `originalOrder`;
 * `originalColors`, the first draw's record, gives no key), in this order
 * (the first test that holds gives the key):
 * 1-2. `k1` (`ruleRowBracketChain`) is a shown or deleted row: the last key
 *      of its chain among the shown and deleted rows together;
 * 3. one fill, and the caption is a shown row in the rule's fill: the caption;
 * 4. one fill, and the caption is a deleted row: the caption;
 * 5-6. `k1` is a dormant row or in `originalOrder`: `k1`;
 * 7. several fills, or the caption is a shown row of another fill: `k1`;
 * 8. else the caption, the key the allocation gives the row on its next draw
 *    (the caption is neither a shown nor a deleted row; it may be a dormant
 *    row or in `originalOrder`).
 * @param {SavedRuleRowLists} lists @param {ReadonlySet<string>} reserved
 * @param {string} caption @param {string} fill @param {boolean} oneFill
 */
const ruleRowSaveKey = (lists, reserved, caption, fill, oneFill) => {
  const [first, drawn] = ruleRowBracketChain(reserved, caption, fill, new Set([...lists.shown.keys(), ...lists.deleted]));
  if (drawn !== null) return drawn;
  const shownFill = lists.shown.get(caption);
  if (oneFill && lists.shown.has(caption) && (shownFill === null || shownFill === fill)) return caption;
  if (oneFill && lists.deleted.has(caption)) return caption;
  if (lists.dormant.has(first) || lists.order.has(first)) return first;
  if (!oneFill || lists.shown.has(caption)) return first;
  return caption;
};

/**
 * The row keys a Session 46-50 Legend gave the rows of its color rules, each
 * with the ids of the rules that draw that row now (an older Reset fill
 * rule's: its type's key, D-71): the twin of
 * `legend_rule_row_rekeys` (gbdraw/session_io.py), which says how v0.14.5
 * allocated them. The saving build writes the rows its last listing showed
 * into the Legend's row lists (`entries`, `deletedEntries`, the dormant rows);
 * the first draw's records (`originalColors`) and the inventory
 * (`originalOrder`) can be stale. So each row's Save-time key is read from the
 * row lists and the inventory alone (`ruleRowSaveKey`, the one ordered
 * reading; `originalColors` gives no key); the captions and the keys already
 * given are reserved, the `originalColors` keys are not. `legend` is a slice's
 * Legend with its set's `originalOrder` and `originalColors`. `typeColors` are
 * the drawing's type colors, which tell a rule an older Reset fill color wrote
 * (`isSavedResetRule`). `kept`: the key is the caption, listed in
 * `originalColors` in the rule's fill (a renderer row the rule row joined).
 * @param {Fields} legend
 * @param {unknown} rules
 * @param {SavedTypeColors} typeColors
 * @returns {LegendRuleRowRekey[]}
 */
export const legendRuleRowRekeys = (legend, rules, typeColors) => {
  /** @type {readonly FeatureTypeColors[] | null} */
  let colors = null;
  const colorsOnce = () => (colors ||= typeColors());
  const lists = savedRuleRowLists(legend);
  const groups = ruleRowGroups(rules, colorsOnce);
  /** @type {Set<string>} */
  const allocated = new Set();
  /** @type {LegendRuleRowRekey[]} */
  const rekeys = [];
  for (const caption of [...groups.keys()].sort(byCodePoint)) {
    const fills = /** @type {Map<string, string[]>} */ (groups.get(caption));
    for (const fill of [...fills.keys()].sort(byCodePoint)) {
      const key = ruleRowSaveKey(lists, new Set([...groups.keys(), ...allocated]), caption, fill, fills.size === 1);
      if (key !== caption) allocated.add(key);
      const members = /** @type {string[]} */ (fills.get(fill));
      const kept = key === caption && lists.original.get(caption) === fill;
      // A row only Reset fill rules drew is its type's row now, named as that row (no rename, D-71); where its key
      // also stays a renderer row (`kept`), that row is the one drawn and nothing moves.
      const name = members.length === 1 && otherFeatureRowKey(members[0]) === caption ? members[0] : caption;
      if (!members.length || (kept && name !== caption)) continue;
      rekeys.push({ fromKey: key, toKeys: [...members], name, kept });
    }
  }
  return rekeys;
};

/**
 * The keys a row of `rekey` takes: its rules' ids, after `fromKey` when that
 * stays a renderer row (`kept`).
 * @param {LegendRuleRowRekey} rekey
 * @returns {string[]}
 */
export const ruleRowTargets = (rekey) => (rekey.kept ? [rekey.fromKey, ...rekey.toKeys] : [...rekey.toKeys]);

/**
 * A Legend (a slice's, or its set's) with each row key of `rekeys` read as
 * the ids of the rules that draw that row now: the twin of
 * `legend_edits_by_rule_row_id` (gbdraw/session_io.py), which says where
 * each store's values go. A record already under an id wins: each edit or
 * entry that could not be placed so is dropped and added to `dropped`.
 * @param {Fields} legend
 * @param {readonly LegendRuleRowRekey[]} rekeys
 * @param {DroppedRuleRowRecord[] | null} [dropped]
 * @returns {Fields}
 */
export const legendEditsByRuleRowId = (legend, rekeys, dropped = null) => {
  const byKey = new Map(rekeys.map((rekey) => [rekey.fromKey, rekey]));
  /** @type {Fields} */
  const changed = { ...legend };
  /** @param {Fields} row @param {LegendRuleRowRekey} rekey @param {string} target */
  const named = (row, rekey, target) => ({
    ...row,
    caption: String(row.caption || '').trim() === rekey.fromKey ? rekey.name : row.caption,
    originalCaption: target
  });
  for (const store of LEGEND_KEYED_STORES) {
    if (!isObject(legend[store])) continue;
    const values = mapping(legend[store]);
    /** @type {Fields} */
    const keyed = {};
    /** @type {Map<string, string>} The caption of the record each key holds. */
    const holder = new Map();
    for (const [key, value] of Object.entries(values)) {
      const rekey = byKey.get(key);
      for (const target of rekey ? ruleRowTargets(rekey) : [key]) {
        if ((target === key || !Object.hasOwn(values, target)) && !Object.hasOwn(keyed, target)) {
          keyed[target] = value;
          holder.set(target, rekey ? rekey.name : target);
        } else if (rekey && store !== 'originalColors') {
          dropped?.push({ store, fromKey: key, toKey: target, name: holder.get(target) ?? target });
        }
      }
    }
    changed[store] = keyed;
  }
  for (const store of LEGEND_ROW_LISTS) {
    const rows = legend[store];
    if (!Array.isArray(rows)) continue;
    /** @type {Map<string, string>} The caption of each record held under a key. */
    const held = new Map();
    rows.filter(isObject).forEach((row) => {
      const key = legendRecordKey(row);
      if (!held.has(key)) held.set(key, String(row.caption || key).trim());
    });
    changed[store] = rows.flatMap((row) => {
      const key = isObject(row) ? legendRecordKey(row) : '';
      const rekey = byKey.get(key);
      if (!rekey) return [row];
      // A record per target (D-53, D-56), so the edits stay on each row when a recolor splits it.
      const targets = ruleRowTargets(rekey);
      const placed = targets.filter((target) => target === key || !held.has(target));
      targets.filter((target) => !placed.includes(target)).forEach((target) => dropped?.push({
        store, fromKey: key, toKey: target, name: /** @type {string} */ (held.get(target))
      }));
      return placed.map((target) => {
        const record = named(row, rekey, target);
        // The record moved here first holds the id (D-47): a later one of another key is dropped.
        if (!held.has(target)) held.set(target, String(record.caption || target).trim());
        return record;
      });
    });
  }
  for (const store of LEGEND_KEY_LISTS) {
    const keys = legend[store];
    if (!Array.isArray(keys)) continue;
    /** @type {unknown[]} */
    const ordered = [];
    for (const key of keys) {
      const rekey = typeof key === 'string' ? byKey.get(key) : undefined;
      for (const target of rekey ? ruleRowTargets(rekey) : [key]) {
        if (!ordered.includes(target) && (target === key || !keys.includes(target))) ordered.push(target);
      }
    }
    changed[store] = ordered;
  }
  return changed;
};

/** @param {unknown} holder @returns {Fields | null} */
const editorLegend = (holder) => {
  const legend = mapping(mapping(holder).editorState).legend;
  return isObject(legend) ? mapping(legend) : null;
};
/** @param {Fields} holder @param {Fields} legend @returns {Fields} */
const withEditorLegend = (holder, legend) => ({ ...holder, editorState: { ...mapping(holder.editorState), legend } });

/**
 * A Session 46-50 with each Legend's rule rows keyed by the ids of their
 * rules, and the rekeys, each naming its `slice`: the twin of
 * `session_legend_edits_by_rule_row_id` (gbdraw/session_io.py). Each mode
 * slice is read against its own rules and its mode's committed set
 * (`committedViews`: the top level's or `otherModeResult`'s); those set
 * Legends move with their slice. Session 51
 * or later is returned as it is. `typeColorsOf` gives each slice's type
 * colors (`SliceTypeColors`). Each Legend record the move could not place is
 * added to `dropped`, with the path of its Legend (`at`).
 * @template {Fields} Session
 * @param {Session} session
 * @param {number} version
 * @param {SliceTypeColors} typeColorsOf
 * @param {DroppedRuleRowRecord[] | null} [dropped]
 * @returns {{ session: Session, rekeys: LegendRuleRowRekey[] }}
 */
export const sessionLegendEditsByRuleRowId = (session, version, typeColorsOf, dropped = null) => {
  /** @type {LegendRuleRowRekey[]} */
  const rekeys = [];
  if (version >= RULE_ROW_ID_LEGEND_SESSION_VERSION || !isObject(session.modes)) return { session, rekeys };
  const other = session.otherModeResult;
  // Where the file holds each mode's committed set (`committedViews`): a Session without a request holds that of its
  // `ui` mode at the top level.
  /** @type {Map<string, 'top' | 'otherModeResult'>} */
  const setOf = new Map([...committedViews(session)].map(([mode, { at }]) => [mode, at === '' ? 'top' : 'otherModeResult']));
  /** @type {Fields} */
  const changed = { ...session };
  /** @type {Fields} */
  const changedModes = { ...mapping(session.modes) };
  for (const [mode, modeSlice] of Object.entries(mapping(session.modes))) {
    const sliceLegend = editorLegend(modeSlice);
    const setName = setOf.get(mode);
    const setHolder = setName === 'top' ? session : setName ? mapping(other) : null;
    const setLegend = editorLegend(setHolder);
    const read = {
      ...(sliceLegend || {}),
      ...Object.fromEntries(['originalOrder', 'originalColors'].filter((store) => setLegend && Object.hasOwn(setLegend, store))
        .map((store) => [store, /** @type {Fields} */ (setLegend)[store]]))
    };
    const config = mapping(mapping(modeSlice).config);
    const found = legendRuleRowRekeys(read, config.rules, typeColorsOf({ mode, config, set: setHolder }));
    if (!found.length) continue;
    found.forEach((rekey) => rekeys.push({ ...rekey, slice: mode }));
    /** @param {Fields} legend @param {string} at @returns {Fields} */
    const moveAt = (legend, at) => {
      /** @type {DroppedRuleRowRecord[]} */
      const lost = [];
      const moved = legendEditsByRuleRowId(legend, found, lost);
      lost.forEach((record) => dropped?.push({ ...record, at: `${at}editorState.legend` }));
      return moved;
    };
    if (sliceLegend) changedModes[mode] = withEditorLegend(mapping(modeSlice), moveAt(sliceLegend, `modes.${mode}.`));
    if (setLegend && setHolder) {
      const moved = moveAt(setLegend, setName === 'top' ? '' : 'otherModeResult.');
      if (setName === 'top') changed.editorState = { ...mapping(session.editorState), legend: moved };
      else changed.otherModeResult = withEditorLegend(setHolder, moved);
    }
  }
  changed.modes = changedModes;
  return { session: /** @type {Session} */ (changed), rekeys };
};

// ---------------------------------------------------------------------------
// The move of a Session 46-50 to drawings: `upgradeModeScopedSession`, the
// twin of `drawings_document_from_mode_scoped` (gbdraw/session_drawings.py),
// function by function as named below.

/** @typedef {'circular' | 'linear'} DrawingMode */
/** @typedef {Record<string, unknown>} Fields */
/**
 * What only the source version says (DESIGN §4.2): Session 48 card rows are
 * file rows when it has no Web draft; Sessions 46-47 keep protein Results in
 * the drawn frame; Sessions 46 and later saved records of Python's paint with
 * their Results (a Session 27-44 saved none, and Python's conversion adds
 * none: Load records them, `createSavedResultPlan`). No other reader compares
 * source versions. `resultsRecordPythonPaint` is the Web's own: Python's twin
 * (`ModeScopedSourceFacts`) reads no Results. `ringSettingStored` is the
 * Web's own too: a Session 51 stores a Circular drawing's Show Comparison
 * Rings (`circularConservation.enabled`) as a setting; the writers of the
 * Sessions before it turned the rings on by the ring files, so Load reads
 * theirs from the files (OV-2818). Python reads no Web ring setting.
 * `depthTicksUnsetAsNull` is the Web's own too: the writers before Session 51
 * stored a Depth series tick never set as null (the drawing's tick) and a
 * cleared one as '' (Auto); a Session 51 leaves the first out and stores the
 * second as null (`seriesTicksOfOlderWriter` in depth-track-state.js).
 * @typedef {{ cardRowsAreFileRows: boolean, proteinResultsInDrawnFrame: boolean,
 *   resultsRecordPythonPaint: boolean, ringSettingStored: boolean, depthTicksUnsetAsNull: boolean }} SourceFacts
 */
/**
 * The one reading of a Session file's source facts by its version, for the
 * Session 51 Load reads from it (a Session 46-50's here, a Session 27-44's
 * from Python's conversion, a Session 51 itself).
 * @param {number} version The file's Session version.
 * @param {boolean} hasDraft The file holds a Web draft (a Session 51 holds
 *   each drawing's own, which the drawing's projection reads: pass false).
 *   A Session 27-44's protein Results are in the search frame of the
 *   Session 51 Load reads: Python's conversion moves them (OV-1969).
 * @returns {SourceFacts}
 */
export const sessionSourceFactsOf = (version, hasDraft) => ({
  cardRowsAreFileRows: version >= FILE_IMPORT_ORIGIN_SESSION_VERSION && !hasDraft,
  proteinResultsInDrawnFrame: version >= MODE_SCOPED_SESSION_VERSION && version < FILE_IMPORT_ORIGIN_SESSION_VERSION,
  resultsRecordPythonPaint: version >= MODE_SCOPED_SESSION_VERSION,
  ringSettingStored: version >= LAYOUT.version,
  depthTicksUnsetAsNull: version < LAYOUT.version
});
/**
 * One drawing of a Session 51 (`SessionDrawing`, gbdraw/session_contract.py).
 * @typedef {{
 *   id: string,
 *   name: string,
 *   mode: DrawingMode,
 *   renderRequest: Fields | null,
 *   results: unknown[],
 *   runMetadata?: Fields,
 *   cliInvocation?: Fields,
 *   cliOptions?: Fields,
 *   orthogroupState?: Fields,
 *   losatCache?: Fields,
 *   losatDerivedCache?: Fields,
 *   proteinIdentityManifest?: Fields,
 *   config?: Fields,
 *   features?: Fields,
 *   editorState?: Fields,
 *   ui: Fields,
 *   webFiles?: Fields
 * }} SessionDrawing51
 */
/**
 * A Session 51 (`GbdrawSession51`, gbdraw/session_contract.py; DESIGN §1).
 * @typedef {{
 *   format: 'gbdraw-session',
 *   version: number,
 *   createdAt: string,
 *   title?: string,
 *   resources: Fields,
 *   legacyArtifacts?: Fields,
 *   ui: Fields & { activeDrawingId: string },
 *   webFiles?: { resourceOriginalNames?: Fields },
 *   drawings: SessionDrawing51[]
 * }} Session51
 */

const LAYOUT = SESSION_DRAWINGS_LAYOUT;
const DRAWING_MODES = /** @type {readonly DrawingMode[]} */ (Object.keys(LAYOUT.drawingNames));
/** @param {readonly string[]} fields @param {...string} extra */
const fieldSet = (fields, ...extra) => new Set([...fields, ...extra]);
const SET_FIELDS = fieldSet(LAYOUT.setFields);
const SET_EDITOR_FIELDS = fieldSet(LAYOUT.setEditorFields);
const RESULT_EDITOR_FIELDS = fieldSet(OTHER_MODE_RESULT_EDITOR_FIELDS);
const RESULT_LEGEND_FIELDS = fieldSet(OTHER_MODE_RESULT_LEGEND_FIELDS);
const RESULT_UI_FIELDS = fieldSet(OTHER_MODE_RESULT_UI_FIELDS);
const PROJECT_FIELDS = fieldSet(LAYOUT.projectFields);
const PROJECT_UI_FIELDS = fieldSet(LAYOUT.projectUiFields);
const PROJECT_WEB_FILES_FIELDS = fieldSet(LAYOUT.projectWebFilesFields);
const DRAWING_FIELDS = fieldSet(LAYOUT.drawingFields);
const VIEW_FIELDS = fieldSet(LAYOUT.viewFields);
const DRAWING_WEB_FILE_KEYS = fieldSet(LAYOUT.drawingWebFileKeys);
const RESOURCE_REFERENCE_FIELDS = fieldSet(LAYOUT.resourceReferenceFields);
const DRAWING_UI_DROPPED = fieldSet(LAYOUT.projectUiFields, 'mode', 'activeDrawingId', ...Object.values(LAYOUT.inputTypeFields));
const LEGEND = new Set(['legend']);
const SLICE_DRAFT = new Set(['config', 'features']);
const ABSENT = Symbol('absent');
const layoutInvalid = () => diagnosticError('INPUT_INVALID', { field: 'schema', reason: 'FIELDS' });

/** @param {unknown} value @returns {Fields} */
const mapping = (value) => (isObject(value) ? /** @type {Fields} */ (value) : {});
/** @param {Fields} source @param {ReadonlySet<string>} fields @returns {Fields} */
const only = (source, fields) => Object.fromEntries(Object.entries(source).filter(([key]) => fields.has(key)));
/** @param {Fields} source @param {ReadonlySet<string>} fields @returns {Fields} */
const without = (source, fields) => Object.fromEntries(Object.entries(source).filter(([key]) => !fields.has(key)));
/** `_with_key`. @param {Fields} target @param {string} key @param {Fields} value @param {boolean} present */
const withKey = (target, key, value, present) => {
  if (present || Object.keys(value).length) target[key] = { ...value };
};
/** @param {unknown} mode @returns {mode is DrawingMode} */
const isDrawingMode = (mode) => typeof mode === 'string' && Object.hasOwn(LAYOUT.drawingNames, mode);
/** `_request_mode`. @param {Fields} view @returns {DrawingMode | null} */
export const requestMode = (view) => {
  const mode = isObject(view.renderRequest) ? mapping(view.renderRequest).mode : null;
  return isDrawingMode(mode) ? mode : null;
};
/** `_view_mode`. @param {Fields} view @returns {DrawingMode} */
const viewMode = (view) => {
  const mode = requestMode(view) || mapping(view.ui).mode;
  if (!isDrawingMode(mode)) throw layoutInvalid();
  return mode;
};

/** `_shared`: a one-drawing view outside its committed Result set. @param {Fields} view @returns {Fields} */
const sharedOf = (view) => {
  const editor = mapping(view.editorState);
  const shared = without(view, new Set([...SET_FIELDS, 'otherModeResult']));
  shared.editorState = {
    ...without(editor, RESULT_EDITOR_FIELDS),
    legend: without(mapping(editor.legend), RESULT_LEGEND_FIELDS)
  };
  shared.ui = without(mapping(view.ui), RESULT_UI_FIELDS);
  return shared;
};

/** `_view`: the shared fields with one committed Result set. @param {Fields} shared @param {Fields} resultSet @returns {Fields} */
const viewOf = (shared, resultSet) => {
  const sharedEditor = mapping(shared.editorState);
  const setEditor = mapping(resultSet.editorState);
  return {
    ...without(shared, new Set(['editorState', 'ui'])),
    ...only(resultSet, SET_FIELDS),
    editorState: {
      ...without(sharedEditor, LEGEND),
      ...only(setEditor, SET_EDITOR_FIELDS),
      legend: { ...mapping(sharedEditor.legend), ...only(mapping(setEditor.legend), RESULT_LEGEND_FIELDS) }
    },
    ui: { ...mapping(shared.ui), ...only(mapping(resultSet.ui), RESULT_UI_FIELDS) }
  };
};

/**
 * Each mode's committed one-drawing view of a Session 46-50, in document
 * order (`read_session_drawings`, the 46-50 branch), with where the file
 * holds its Result set (`at`, the prefix of the set's paths).
 * @param {Fields} source
 * @returns {Map<DrawingMode, { view: Fields, at: ResultSetPath }>}
 */
const committedViews = (source) => {
  /** @type {Map<DrawingMode, { view: Fields, at: ResultSetPath }>} */
  const committed = new Map();
  if (source.renderRequest === null || source.renderRequest === undefined) {
    const shown = mapping(source.ui).mode;
    if (isDrawingMode(shown)) committed.set(shown, { view: source, at: '' });
    return committed;
  }
  const topMode = requestMode(source);
  if (!topMode) return committed;
  committed.set(topMode, { view: without(source, new Set(['otherModeResult'])), at: '' });
  if (isObject(source.otherModeResult)) {
    const view = viewOf(sharedOf(source), mapping(source.otherModeResult));
    const otherMode = requestMode(view);
    if (otherMode) committed.set(otherMode, { view, at: 'otherModeResult.' });
  }
  return committed;
};

/** `_undrawn_view`: the view of `mode` in a Session 46-50 with no Result of it. @param {Fields} source @param {DrawingMode} mode @returns {Fields} */
const undrawnView = (source, mode) => {
  const view = sharedOf(source);
  return {
    ...view,
    renderRequest: null,
    results: [],
    editorState: { ...mapping(view.editorState), featureCatalog: null },
    ui: { ...mapping(view.ui), mode }
  };
};

/** `canonical_resource_ids` (gbdraw/session_resources.py). @param {unknown} value @returns {Set<string>} */
const resourceIdsOf = (value) => {
  /** @type {Set<string>} */
  const found = new Set();
  const pending = [value];
  while (pending.length) {
    const item = pending.pop();
    if (Array.isArray(item)) pending.push(...item);
    else if (isObject(item)) {
      Object.entries(/** @type {Fields} */ (item)).forEach(([key, child]) => {
        if (RESOURCE_REFERENCE_FIELDS.has(key) && typeof child === 'string' && child.trim()) found.add(child);
        else pending.push(child);
      });
    }
  }
  return found;
};

/** `drawing_resource_ids` (gbdraw/session_resources.py). @param {Fields} drawing @returns {Set<string>} */
const drawingResourceIds = (drawing) => {
  const found = new Set(LAYOUT.drawingResourceFields.flatMap((field) => [...resourceIdsOf(drawing[field])]));
  const webFiles = mapping(drawing.webFiles);
  LAYOUT.resourceIdListFields.forEach((field) => {
    // One list of IDs per ring: the files of its comparison genome.
    const ids = webFiles[field];
    if (Array.isArray(ids)) ids.flat().forEach((id) => { if (typeof id === 'string') found.add(id); });
  });
  return found;
};

/** `_binds_input`, rule c: a binding of `mode`'s input slots names a file. @param {Fields} bindings @param {DrawingMode} mode */
const bindsInput = (bindings, mode) => LAYOUT.bindingModeSlots[mode].some((slot) => resourceIdsOf(bindings[slot]).size > 0);

/** @typedef {{ domain: string, path: string, modes: string, key: string | null }} RegistryRow */

/** `_canonical`: JSON with sorted keys. @param {unknown} value @returns {string} */
const canonical = (value) => JSON.stringify(value, (_key, item) => (
  isObject(item)
    ? Object.fromEntries(Object.entries(/** @type {Fields} */ (item)).sort(([a], [b]) => (a < b ? -1 : a > b ? 1 : 0)))
    : item
));

/** `_row_value`: a row's value in a mode slice, normalized; ABSENT when the slice leaves it out. @param {Fields} modeSlice @param {RegistryRow} row @returns {unknown} */
const rowValue = (modeSlice, row) => {
  /** @type {unknown} */
  let holder = modeSlice;
  for (const part of row.domain.split('.')) holder = isObject(holder) && Object.hasOwn(mapping(holder), part) ? mapping(holder)[part] : ABSENT;
  if (!isObject(holder) || !Object.hasOwn(mapping(holder), row.path)) return ABSENT;
  return withoutUnarrangedEntries(MODE_SLICE_DEFAULTS.normalize, row, mapping(holder)[row.path]);
};

/** `_default_value`: the packaged default of a row in `mode`; ABSENT when Save leaves it out. @param {DrawingMode} mode @param {RegistryRow} row @returns {unknown} */
const defaultValue = (mode, row) => {
  const held = MODE_SLICE_DEFAULTS.defaults[mode].find(({ domain, path }) => domain === row.domain && path === row.path);
  return held && Object.hasOwn(held, 'value') ? held.value : ABSENT;
};

/** `_keyed_entries`: a keyed row's entries, canonical, by entry key. @param {unknown} value @param {string} key @returns {Map<string, string>} */
const keyedEntries = (value, key) => {
  if (isObject(value)) return new Map(Object.entries(mapping(value)).map(([entryKey, entry]) => [entryKey, canonical(entry)]));
  const fields = key.startsWith('JSON[') ? key.slice('JSON['.length, -1).split(',') : [key];
  return new Map((Array.isArray(value) ? value : []).map((entry) => {
    const identity = isObject(entry)
      ? fields.map((field) => (Object.hasOwn(mapping(entry), field) ? mapping(entry)[field] : null))
      : [entry];
    return [canonical(identity), canonical(entry)];
  }));
};

/**
 * A registry row's value in `mode`'s slice when the slice holds it and it
 * differs from `mode`'s packaged default; ABSENT otherwise.
 * @param {Fields} modeSlice
 * @param {DrawingMode} mode
 * @param {RegistryRow} row
 * @returns {unknown}
 */
const changedRowValue = (modeSlice, mode, row) => {
  if (row.modes !== 'both' && row.modes !== mode) return ABSENT;
  const value = rowValue(modeSlice, row);
  if (value === ABSENT) return ABSENT;
  const fallback = defaultValue(mode, row);
  return fallback !== ABSENT && canonical(value) === canonical(fallback) ? ABSENT : value;
};

/**
 * `_is_earlier_default`: whether a value is a default a released writer
 * stored, which the move of a Session 46-50 reads as a default, not a
 * setting. Only that move reads it: the current app's Save compares with the
 * current default (`sliceDiffersFromDefault`).
 * @param {RegistryRow} row
 * @param {unknown} value
 */
const isEarlierDefault = (row, value) => MODE_SLICE_DEFAULTS.earlierDefaults.some((earlier) => (
  earlier.domain === row.domain && earlier.path === row.path && canonical(earlier.value) === canonical(value)
));

/**
 * Whether a drawing's slice (as Save writes it, `buildModeSliceData`) holds a
 * registry row that differs from its mode's packaged default: a changed
 * setting or an edit, which makes the drawing one Save writes (DESIGN §4.4).
 * @param {Fields} modeSlice
 * @param {DrawingMode} mode
 */
export const sliceDiffersFromDefault = (modeSlice, mode) => /** @type {readonly RegistryRow[]} */ (
  MODE_SCOPED_SETTINGS.rows
).some((row) => changedRowValue(modeSlice, mode, row) !== ABSENT);

/**
 * `_used_by_settings`, rule d: a registry row of `mode`'s slice that differs
 * from `mode`'s packaged default and, unless the row is `mode`'s alone, from
 * `other`'s value (entry by entry for a keyed row).
 * @param {Fields} slices
 * @param {DrawingMode} mode
 * @param {DrawingMode} other
 */
const usedBySettings = (slices, mode, other) => {
  const own = mapping(slices[mode]);
  const shown = mapping(slices[other]);
  return /** @type {readonly RegistryRow[]} */ (MODE_SCOPED_SETTINGS.rows).some((row) => {
    const value = changedRowValue(own, mode, row);
    if (value === ABSENT || isEarlierDefault(row, value)) return false;
    if (row.modes === mode) return true;
    const shownValue = rowValue(shown, row);
    if (shownValue === ABSENT) return true;
    if (row.key === null) return canonical(value) !== canonical(shownValue);
    const shownEntries = keyedEntries(shownValue, row.key);
    return [...keyedEntries(value, row.key)].some(([entryKey, entry]) => shownEntries.get(entryKey) !== entry);
  });
};

/**
 * `_migrated_drawing_modes` with its evidence: the modes of the migrated
 * drawings, the drawing that opens first. The mode shown at Save (`ui.mode`,
 * else the first committed mode) always gets a drawing; the other mode gets
 * one only when it is used: a Result, a non-null input binding of its mode
 * (rule c), or a registry row that differs from its default and from the
 * shown mode's (rule d). The shown drawing opens unless it has no stored
 * Result and the other has one: then the drawing with the Result opens
 * (the figure the released app showed), and the drawing that opens comes first.
 * @param {Fields} source
 * @param {Map<DrawingMode, { view: Fields }>} committed
 * @returns {DrawingMode[]}
 */
const migratedDrawingModes = (source, committed) => {
  const shownMode = mapping(source.ui).mode;
  const shown = isDrawingMode(shownMode) ? shownMode : [...committed.keys()][0];
  const other = DRAWING_MODES.find((mode) => mode !== shown) || shown;
  /** @param {DrawingMode} mode */
  const hasResult = (mode) => mapping(committed.get(mode)?.view).renderRequest != null;
  const slices = mapping(source.modes);
  const used = committed.has(other)
    || bindsInput(mapping(mapping(source.webFiles).bindings), other)
    || (Object.hasOwn(slices, other) && usedBySettings(slices, other, shown));
  if (!used) return [shown];
  return hasResult(other) && !hasResult(shown) ? [other, shown] : [shown, other];
};

/** `_project_of_view`: the Session 51 project fields of a view. @param {Fields} view @returns {Fields} */
const projectOf = (view) => {
  const project = { ...only(view, PROJECT_FIELDS), ui: only(mapping(view.ui), PROJECT_UI_FIELDS) };
  withKey(project, 'webFiles', only(mapping(view.webFiles), PROJECT_WEB_FILES_FIELDS), false);
  return project;
};

/**
 * `_drawing_of_view`: one Session 51 drawing from its one-drawing view; it
 * keeps its own mode's slice, input slots and request metadata. Its ID and
 * name are its mode's.
 * @param {Fields} view
 * @returns {SessionDrawing51}
 */
const drawingOf = (view) => {
  const mode = viewMode(view);
  const webFiles = mapping(view.webFiles);
  const unplaced = Object.keys(view).some((key) => !VIEW_FIELDS.has(key))
    || Object.keys(webFiles).some((key) => !DRAWING_WEB_FILE_KEYS.has(key));
  if (unplaced) throw layoutInvalid();
  const drawingSlice = mapping(mapping(view.modes)[mode]);
  /** @type {Fields} */
  const drawing = {
    id: mode,
    name: LAYOUT.drawingNames[mode],
    mode,
    ...only(view, DRAWING_FIELDS),
    ...only(drawingSlice, SLICE_DRAFT)
  };
  const editor = mapping(view.editorState);
  const sliceEditor = mapping(drawingSlice.editorState);
  if (Object.hasOwn(view, 'editorState') || Object.hasOwn(drawingSlice, 'editorState')) {
    const merged = { ...without(editor, LEGEND), ...without(sliceEditor, LEGEND) };
    withKey(merged, 'legend', { ...mapping(editor.legend), ...mapping(sliceEditor.legend) },
      Object.hasOwn(editor, 'legend') || Object.hasOwn(sliceEditor, 'legend'));
    drawing.editorState = merged;
  }
  const viewUi = mapping(view.ui);
  const ui = { ...without(viewUi, DRAWING_UI_DROPPED), ...mapping(drawingSlice.ui) };
  const inputTypeField = LAYOUT.inputTypeFields[mode];
  if (Object.hasOwn(viewUi, inputTypeField)) ui.inputType = viewUi[inputTypeField];
  drawing.ui = ui;
  const drawingWebFiles = only(webFiles, fieldSet(LAYOUT.drawingWebFilesFields[mode]));
  if (Object.hasOwn(webFiles, 'bindings')) {
    drawingWebFiles.bindings = only(
      mapping(webFiles.bindings),
      fieldSet(LAYOUT.bindingCardSlots, 'schema', ...LAYOUT.bindingModeSlots[mode])
    );
  }
  withKey(drawing, 'webFiles', drawingWebFiles, false);
  return /** @type {SessionDrawing51} */ (drawing);
};


/**
 * `_drawing_view` (the inverse of `drawingOf`): one drawing of a Session 51
 * as the one-drawing view a Session 46-50 gives, the project's fields with
 * the drawing's: its Result set and request metadata at the top level, its
 * draft as the slice of its mode (`modes.<mode>`), its input type under its
 * mode's `ui` key. Load projects a drawing from it as it projects the
 * committed set of a Session 46-50.
 * @param {Session51} project
 * @param {SessionDrawing51} drawing
 * @returns {Fields}
 */
export const drawingViewOf = (project, drawing) => {
  const { mode } = drawing;
  const sliceEditorFields = new Set([...MODE_SLICE_CONTAINERS.editorState].filter((field) => field !== 'legend'));
  const sliceLegendFields = MODE_SLICE_CONTAINERS['editorState.legend'];
  const sliceUiFields = MODE_SLICE_CONTAINERS.ui;
  const source = /** @type {Fields} */ (/** @type {unknown} */ (drawing));
  /** @type {Fields} */
  const view = { ...only(/** @type {Fields} */ (/** @type {unknown} */ (project)), PROJECT_FIELDS), ...only(source, DRAWING_FIELDS) };
  const editor = mapping(drawing.editorState);
  const legend = mapping(editor.legend);
  if (Object.hasOwn(drawing, 'editorState')) {
    const setEditor = without(editor, new Set([...sliceEditorFields, 'legend']));
    withKey(setEditor, 'legend', without(legend, sliceLegendFields), Object.hasOwn(editor, 'legend'));
    view.editorState = setEditor;
  }
  const drawingSlice = only(source, SLICE_DRAFT);
  const sliceEditor = only(editor, sliceEditorFields);
  withKey(sliceEditor, 'legend', only(legend, sliceLegendFields), false);
  withKey(drawingSlice, 'editorState', sliceEditor, false);
  const drawingUi = mapping(drawing.ui);
  withKey(drawingSlice, 'ui', only(drawingUi, sliceUiFields), false);
  view.modes = { [mode]: drawingSlice };
  /** @type {Fields} */
  const ui = {
    ...without(mapping(project.ui), new Set(['activeDrawingId'])),
    ...without(drawingUi, new Set([...sliceUiFields, 'inputType'])),
    mode
  };
  if (Object.hasOwn(drawingUi, 'inputType')) ui[LAYOUT.inputTypeFields[mode]] = drawingUi.inputType;
  view.ui = ui;
  withKey(view, 'webFiles', { ...mapping(project.webFiles), ...mapping(drawing.webFiles) }, false);
  return view;
};

/**
 * A Session 51 of one-drawing views (`_drawings_document`): each drawing from
 * its view (`drawingOf`) with its ID and name, in tab order; the views share
 * their project fields by construction (one source, or one Save), so the
 * first gives them. Save writes it; the move of a Session 46-50 builds it.
 * @param {readonly { id: string, name: string, view: Fields }[]} saved
 * @param {string} activeDrawingId
 * @returns {Session51}
 */
export const sessionDocumentOfViews = (saved, activeDrawingId) => {
  const project = projectOf(saved[0].view);
  project.version = LAYOUT.version;
  project.ui = { ...mapping(project.ui), activeDrawingId };
  project.drawings = saved.map(({ id, name, view }) => ({ ...drawingOf(view), id, name }));
  return /** @type {Session51} */ (/** @type {unknown} */ (project));
};

const MODE_SCOPED_CIRCULAR_INPUT = fieldSet(LAYOUT.modeScopedCircularInputSlots);

/** `_request_record_file`: the resource of the file a request record reads. @param {unknown} record @returns {unknown} */
export const requestRecordFile = (record) => {
  const source = mapping(mapping(record).source);
  return source.resourceId || source.fastaResourceId;
};

/**
 * `_card_record_counts`: how many records each card's file holds, when the
 * request draws every record of each card's own file; else null.
 * @param {readonly Fields[]} cards
 * @param {readonly unknown[]} records
 * @returns {number[] | null}
 */
const cardRecordCounts = (cards, records) => {
  const files = cards.map((card) => mapping(card.gb).resourceId || mapping(card.fasta).resourceId);
  if (files.some((file) => file === undefined || file === null || file === '') || new Set(files).size !== files.length) return null;
  const counts = files.map((file) => records.filter((record) => requestRecordFile(record) === file).length);
  return !counts.includes(0) && counts.reduce((sum, count) => sum + count, 0) === records.length ? counts : null;
};

/**
 * `_card_uids`: the uid of each card (D-12), the one rule of a Session move's
 * cards and of the cards a Load makes of a request without bindings (OV-2904). The key base of the committed
 * request's records of each card's own file, when every card's file is read by
 * records of one key base of the CLI's form (`record-<n>`) or of a Web card's uid (`CIRCULAR_SOURCE_UID`) and
 * the bases differ; else `record-1` for one card and `source-<n>` for several, which no key of a
 * Session 50 has (a composite drawn as one concatenated source keyed its
 * records `record-<k>` over all of them). A Web card's uid keys only the records of a Session 51 (a Gallery
 * Session publishes no bindings), so the cards keep the uids its record rows name (OV-3022); no Session 46-50
 * that `_card_uids` moves has such a key.
 * @param {readonly unknown[]} files The card files: each card's GenBank, or its FASTA.
 * @param {readonly unknown[]} records The committed request's records.
 * @returns {string[]}
 */
export const cardUids = (files, records) => {
  const bases = files.map((file) => {
    const resourceId = mapping(file).resourceId;
    const keys = new Set(records.filter((record) => resourceId && requestRecordFile(record) === resourceId)
      .map((record) => String(mapping(record).recordKey || '').split(EXPANDED_RECORD_KEY_SEPARATOR)[0]));
    const base = keys.size === 1 ? [...keys][0] : '';
    return isCliRecordKey(base) || CIRCULAR_SOURCE_UID.test(base) ? base : '';
  });
  if (bases.every(Boolean) && new Set(bases).size === bases.length) return bases;
  return files.map((_file, index) => (files.length === 1 ? 'record-1' : `source-${index + 1}`));
};

/**
 * `circular_sources_of_mode_scoped` (gbdraw/session_drawings.py, which says
 * the rule): a Session 46-50 with its Circular input (`c_gb`, a composite of
 * several, `c_gff`, `c_fasta`) as File cards (uids: `cardUids`), and the Circular
 * slice's `#N` selectors as record identities where the counts can be known;
 * a selector that cannot be placed stays `#N` (OV-2869).
 * @param {Fields} data
 * @returns {Fields}
 */
export const circularSourcesOfModeScoped = (data) => {
  const webFiles = mapping(data.webFiles);
  const bindings = webFiles.bindings;
  if (!isObject(bindings) || !Object.keys(mapping(bindings)).some((key) => MODE_SCOPED_CIRCULAR_INPUT.has(key))) return { ...data };
  const held = mapping(bindings);
  const gb = held.c_gb;
  const composite = isObject(gb) && mapping(gb).kind === 'composite';
  /** @type {unknown[]} */
  const files = composite ? [...(/** @type {unknown[]} */ (mapping(gb).components))] : [gb ?? null];
  const gff = held.c_gff ?? null;
  const fasta = held.c_fasta ?? null;
  const count = files.length > 1 || files[0] !== null || gff !== null || fasta !== null ? files.length : 0;
  const request = mapping(committedViews(data).get('circular')?.view.renderRequest);
  const records = Array.isArray(request.records) ? request.records : [];
  const uids = cardUids(Array.from({ length: count }, (_unused, index) => files[index] ?? (index === 0 ? fasta : null)), records);
  /** @type {Fields[]} */
  const cards = Array.from({ length: count }, (_unused, index) => ({
    uid: uids[index],
    gb: index < files.length ? files[index] : null,
    gff: index === 0 ? gff : null,
    fasta: index === 0 ? fasta : null
  }));
  /** @type {Fields} */
  const moved = {
    ...data,
    webFiles: { ...webFiles, bindings: { ...without(held, MODE_SCOPED_CIRCULAR_INPUT), circularSources: cards } }
  };
  const modes = mapping(data.modes);
  const config = mapping(mapping(modes.circular).config);
  // With no card, no source selector can be placed: each stays as it is.
  if (!Object.keys(config).length) return moved;
  const recordsOff = Array.isArray(config.recordsOff) ? config.recordsOff : [];
  const form = mapping(config.form);
  const adv = mapping(config.adv);
  const positions = Array.isArray(adv.multi_record_positions) ? adv.multi_record_positions : [];
  const numbers = [...recordsOff, form.circular_record_selector, ...positions.map((row) => mapping(row).selector)]
    .flatMap((value) => {
      const number = recordSelectorNumber(value);
      return number === null ? [] : [number];
    });
  // One card known to hold several records holds every number given.
  const several = records.length > 1 || recordsOff.length > 0 || numbers.some((number) => number > 1);
  /** @type {number[] | null} */
  const counts = cards.length === 1
    ? (several ? [Math.max(2, records.length, ...numbers)] : positions.length > 0 ? [1] : null)
    : cardRecordCounts(cards, records);
  /** The identity of a source selector where it can be placed; any other value as it is. @param {unknown} value @returns {unknown} */
  const identity = (value) => {
    let number = recordSelectorNumber(value);
    if (number === null || counts === null) return value;
    for (const [index, size] of counts.entries()) {
      if (number <= size) return size > 1 ? `${cards[index].uid}:${number}` : cards[index].uid;
      number -= size;
    }
    return value;
  };
  /** @type {Fields} */
  const movedConfig = { ...config };
  // A `recordsOff` that is not a list is left to the reader that repairs it.
  if (Array.isArray(config.recordsOff)) {
    movedConfig.recordsOff = [...new Set(recordsOff.map(identity).filter((key) => key !== null))];
  }
  if (Object.hasOwn(form, 'circular_record_selector')) {
    const selected = identity(form.circular_record_selector);
    movedConfig.form = { ...form, circular_record_selector: selected === null ? '' : selected };
  }
  if (Object.hasOwn(adv, 'multi_record_positions')) {
    movedConfig.adv = {
      ...adv,
      multi_record_positions: positions.map((row) => ({ ...mapping(row), selector: identity(mapping(row).selector) }))
        // A row without a selector names no record (Python drops it too, OV-2879).
        .filter((row) => row.selector != null)
    };
  }
  moved.modes = { ...modes, circular: { ...mapping(modes.circular), config: movedConfig } };
  return moved;
};

/**
 * A Session 46-50's Session 51, what only the source says, and where the
 * file holds each drawing's saved Result set (`setSources`, by drawing ID;
 * a drawing without a saved set has none), so Load finds a set's reading and
 * keeps its repair paths the file's own.
 * @typedef {{ document: Session51, sourceFacts: SourceFacts, setSources: ReadonlyMap<string, ResultSetPath> }} ModeScopedUpgrade
 */
/**
 * The Session 51 of an admitted Session 46-50, and what only the source says
 * (`drawings_document_from_mode_scoped`, gbdraw/session_drawings.py). Each
 * mode's committed set goes to its mode's drawing; the drawings, their
 * order and the one that opens are `migratedDrawingModes`'s. Each drawing keeps its own mode's slice, input
 * bindings, request metadata, the file cards' bindings and a copy of the
 * LOSAT artifacts; IDs and names are the modes'. A Session 46 gets its Legend
 * edits keyed by row key first (`sessionLegendEditsByRowKey`), then every
 * Session 46-50 its rule rows' edits keyed by rule id
 * (`sessionLegendEditsByRuleRowId`). Resources no drawing names are left out.
 * @param {SessionChecked46} checked
 * @param {number} version The admitted source version.
 * @returns {ModeScopedUpgrade}
 */
export const upgradeModeScopedSession = (checked, version) => upgradeRowKeyedModeScopedSession(
  /** @type {SessionChecked46} */ (/** @type {unknown} */ (sessionLegendEditsByRuleRowId(
    sessionLegendEditsByRowKey(/** @type {Fields} */ (checked), version).session, version, NO_SAVED_TYPE_COLORS
  ).session)),
  version
);

/**
 * `upgradeModeScopedSession` of a Session 46-50 whose Legend edits are keyed
 * by row key already: Load reads them so before it plans (its preflight runs
 * `sessionLegendEditsByRowKey` and lists what that drops), and the reading
 * is not run twice.
 * @param {SessionChecked46} checked
 * @param {number} version The admitted source version.
 * @returns {ModeScopedUpgrade}
 */
export const upgradeRowKeyedModeScopedSession = (checked, version) => {
  if (!Number.isInteger(version) || version < MODE_SCOPED_SESSION_VERSION || version >= LAYOUT.version) {
    throw layoutInvalid();
  }
  const source = circularSourcesOfModeScoped(/** @type {Fields} */ (/** @type {unknown} */ (checked)));
  const committed = committedViews(source);
  if (!committed.size) throw layoutInvalid();
  const order = migratedDrawingModes(source, committed);
  const views = order.map((mode) => committed.get(mode)?.view || undrawnView(source, mode));
  const project = sessionDocumentOfViews(views.map((view, index) => ({
    id: order[index], name: LAYOUT.drawingNames[order[index]], view
  })), order[0]);
  const migrated = project.drawings;
  const referenced = new Set(migrated.flatMap((drawing) => [...drawingResourceIds(drawing)]));
  project.resources = only(mapping(project.resources), new Set(Object.keys(mapping(project.resources)).filter((id) => referenced.has(id))));
  const hasDraft = Object.values(mapping(source.modes)).some((value) => isObject(mapping(value).config));
  /** @type {Map<string, ResultSetPath>} */
  const setSources = new Map();
  order.forEach((mode, index) => {
    const held = committed.get(mode);
    if (held && held.view.renderRequest != null) setSources.set(migrated[index].id, held.at);
  });
  return {
    setSources,
    document: /** @type {Session51} */ (/** @type {unknown} */ (project)),
    sourceFacts: sessionSourceFactsOf(version, hasDraft)
  };
};
