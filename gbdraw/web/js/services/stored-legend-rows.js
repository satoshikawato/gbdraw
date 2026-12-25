// @ts-check
// A stored Legend draft's rows (a Session's `editorState.legend`) as a drawing's paint holds them: the one reader of
// its listed, dormant and deleted entries, which Load (`normalizeEditorStateData` in services/config.js) and a Gallery
// publication's rebuilt request (`buildCanonicalRequestState` in services/session-request.js) both read them through.
import { isPlainObject } from '../utils/contract-shape.js';
import { readCommittedPaint } from '../utils/color-utils.js';
import { isUnsetValue, noteReplacedLeaf } from '../utils/field-reading.js';
import { loadRepair } from '../utils/load-repairs.js';
import { notedLossRepairs } from './config-field-readers.js';
import { legendEntryKey } from './drawing/paint.js';
import { cloneJsonData } from './json-clone.js';
import { recordedLegendColor } from './legend-svg.js';
/** @import { LoadRepair } from '../utils/load-repairs.js' */
/** @import { SettingLoss } from './config-field-readers.js' */

/**
 * A stored list of texts (an inventory, the added captions), each trimmed; an entry that reads as no text is left out.
 * @param {unknown} source
 * @param {string} at Where `source` is, for `losses`.
 * @param {SettingLoss[] | null} [losses] Written: a list that is no list, an entry read as other text, and the
 *   number of entries that hold something but read as no text.
 * @returns {string[]}
 */
export const readStoredLegendTexts = (source, at, losses = null) => {
  if (!Array.isArray(source)) {
    if (!isUnsetValue(source)) losses?.push({ at, stored: source, used: [] });
    return [];
  }
  let dropped = 0;
  const read = source.flatMap((value, index) => {
    const text = String(value || '').trim();
    if (!text && !isUnsetValue(value)) dropped += 1;
    else if (text) noteReplacedLeaf(losses, `${at}[${index}]`, value, text);
    return text ? [text] : [];
  });
  if (dropped) losses?.push({ at, stored: source, used: read, dropped });
  return read;
};

/**
 * How a stored Legend is read: where its losses are listed (`repairs`, at `path`), whether its lists name a row by
 * its shown caption (`captionRows`: a Session 46's, `holdsCaptionLegendRows` in services/session-authority.js, which
 * the caller asks), the stored inventory (Python's keys of the rows the Result drew), the user's Legend colors and
 * the rows the rule-row migration moved to their rules' ids (`movedRows`, none when no rule row moved).
 * @typedef {{ repairs: LoadRepair[] | null, path: string, captionRows: boolean,
 *   inventory: ReadonlySet<string>, overrides: Readonly<Record<string, string>>,
 *   movedRows?: ReadonlySet<string> }} StoredLegendLoad
 */

// An entry keeps the color its record holds (`recordedLegendColor`, OV-282,
// V-OD22): a row of Python's (a key of the stored inventory `inventory`) none,
// so the copy of its swatch or of its user color (`overrides`, read already)
// that a Session written before Session 51 recorded is not read; an editor row
// its stored color, read with the Default colors domain (D-41), which the
// user's Legend color of its key replaces. An entry without a color is read;
// one whose color lies outside that domain and is no row of Python's is
// dropped and, when `repairs` is given, listed there for the Load dialog
// (D-43) under `path`, the stored Legend. A list holds one entry
// per row key (Session 47: two rows may show one name); a Session 46 or older
// kept the first entry of each caption (OV-719), save an entry the rule-row
// migration moved to a rule's id (a key of `movedRows`), which is its row
// (OV-4381: two fills of one caption are two rows). A later entry of one row is
// dropped and listed, and so is an entry that is no object or has no caption (TB8).
/**
 * @param {unknown} entries
 * @param {'entries' | 'dormantEntries' | 'deletedEntries'} list
 * @param {StoredLegendLoad} load
 * @returns {Record<string, unknown>[]}
 */
const normalizeSessionLegendEntries = (entries, list, {
  repairs, path, captionRows, inventory, overrides, movedRows = new Set(),
}) => {
  /** @type {SettingLoss[]} */
  const losses = [];
  if (!Array.isArray(entries)) {
    if (!isUnsetValue(entries)) repairs?.push(...notedLossRepairs([{ at: list, stored: entries, used: [] }], path));
    return [];
  }
  const rowOf = captionRows
    ? (/** @type {Record<string, unknown>} */ entry) => (movedRows.has(legendEntryKey(entry))
      ? legendEntryKey(entry) : String(entry.caption || '').trim())
    : (/** @type {Record<string, unknown>} */ entry) => legendEntryKey(entry);
  /** @type {Record<string, unknown>[]} */
  const normalized = [];
  /** @type {Set<string>} */
  const keys = new Set();
  /** @type {{ list: string, caption: string, key: string }[]} */
  const dropped = [];
  /** @type {Map<string, number>} An entry that holds something but is no object or has no caption, by list. */
  const unread = new Map();
  /** @param {string} from */
  const countUnread = (from) => unread.set(from, (unread.get(from) ?? 0) + 1);
  entries.forEach((entry, index) => {
    if (!isPlainObject(entry)) {
      if (!isUnsetValue(entry)) countUnread(list);
      return;
    }
    const caption = String(entry.caption || '').trim();
    const key = rowOf(entry);
    const from = entry.dormant === true ? 'dormantEntries' : list;
    // A dormant row is a renamed row of Python's that the Result does not draw (OV-120). An entry without a color
    // is a row of Python's as Session 51 writes it, also where Load reads it without the inventory (a drawing's
    // paint apart from its set's), so its record gains no copy of its user color either.
    const python = from === 'dormantEntries' || inventory.has(legendEntryKey(entry)) || isUnsetValue(entry.color);
    const storedColor = readCommittedPaint(entry.color);
    const color = recordedLegendColor(legendEntryKey(entry), { python, overrides, color: storedColor });
    // An editor row whose color Load cannot read is not drawn.
    // A row of Python's loses no color: its stored one is a copy of its swatch or of its user color. An editor row's
    // unreadable color that its user color replaces, which Save writes again, is listed.
    const readable = python || Boolean(color) || isUnsetValue(entry.color);
    if (!caption && Object.values(entry).some((field) => !isUnsetValue(field))) countUnread(from);
    if (caption && !readable && !keys.has(key)) dropped.push({ list: from, caption, key });
    if (caption && color && !storedColor && !isUnsetValue(entry.color) && !keys.has(key)) {
      repairs?.push(loadRepair({ code: 'legend-color-dropped', path: `${path}.${from}`, effect: 'dropped', label: caption }));
    }
    if (caption && readable && keys.has(key)) {
      repairs?.push(loadRepair({ code: 'legend-entry-duplicate', path: `${path}.${from}`, effect: 'dropped', label: caption }));
    }
    if (!caption || !readable || keys.has(key)) return;
    keys.add(key);
    // `showStroke`, the Stroke options disclosure that earlier Sessions saved,
    // is view state (OV-157).
    const stored = cloneJsonData(entry);
    delete stored.showStroke;
    delete stored.color;
    if (!Array.isArray(entry.featureIds) && !isUnsetValue(entry.featureIds)) {
      losses.push({ at: `${list}[${index}].featureIds`, stored: entry.featureIds, used: [] });
    }
    normalized.push({
      ...stored,
      caption,
      ...(color ? { color } : {}),
      featureIds: Array.isArray(entry.featureIds)
        ? entry.featureIds.map((/** @type {unknown} */ id) => String(id || '').trim()).filter(Boolean)
        : []
    });
  });
  repairs?.push(...notedLossRepairs(losses, path));
  unread.forEach((count, from) => repairs?.push(loadRepair({
    code: 'setting-entries-dropped', path: `${path}.${from}`, effect: 'dropped', count
  })));
  // A row that a later entry with a valid color keeps is shown, not dropped.
  dropped.filter(({ key }) => !keys.has(key)).forEach(({ list: from, caption }) => repairs?.push(loadRepair({
    code: 'legend-color-dropped', path: `${path}.${from}`, effect: 'dropped', label: caption
  })));
  return normalized;
};

/**
 * A stored Legend's rows, as a drawing's paint holds them: each list read by `normalizeSessionLegendEntries`, the
 * shown rows apart from the dormant ones. A Session 46 slice lists the renamed rows its Result does not draw (OV-120)
 * after the shown rows, marked `dormant`; the dormant rows are the stored `dormantEntries`, then those listed rows,
 * without the mark.
 * @param {Readonly<Record<string, unknown>>} legend The stored `editorState.legend`.
 * @param {StoredLegendLoad} load
 * @returns {{ entries: Record<string, unknown>[], dormantEntries: Record<string, unknown>[], deletedEntries: Record<string, unknown>[] }}
 */
export const readStoredLegendRows = (legend, load) => {
  const listed = normalizeSessionLegendEntries(legend.entries, 'entries', load);
  const dormant = normalizeSessionLegendEntries(legend.dormantEntries, 'dormantEntries', load);
  return {
    entries: listed.filter((entry) => entry.dormant !== true),
    dormantEntries: [...dormant, ...listed.filter((entry) => entry.dormant === true)]
      .map(({ dormant: _dormant, ...entry }) => entry),
    deletedEntries: normalizeSessionLegendEntries(legend.deletedEntries, 'deletedEntries', load)
  };
};
