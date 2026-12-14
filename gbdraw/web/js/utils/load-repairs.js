// @ts-check

import { SESSION_TABLE_LABELS } from './error-normalization.js';
import { t, tm, tn } from './i18n.js';
import { SELECTOR_TEXT } from './selector-syntax.js';
import { limitedList, listWithMoreText, moreLine } from './limited-list.js';

/**
 * What Load did with a value it could not restore as stored. `kept`: the
 * value is not used and the drawing keeps its current value (a configuration
 * file is installed over the drawing).
 * @typedef {'dropped' | 'defaulted' | 'changed' | 'kept'} LoadRepairEffect
 */
/**
 * The rule of the producer that could not restore a value: one member per rule.
 * @typedef {'request-dropped'
 *   | 'session-part-dropped'
 *   | 'session-field-dropped'
 *   | 'other-result-set-dropped'
 *   | 'request-part-dropped'
 *   | 'request-reference-dropped'
 *   | 'circular-linear-comparisons-dropped'
 *   | 'setting-replaced'
 *   | 'setting-entries-dropped'
 *   | 'file-entry-dropped'
 *   | 'comparison-series-dropped'
 *   | 'pending-palette-dropped'
 *   | 'depth-row-disabled'
 *   | 'orthogroup-edit-dropped'
 *   | 'cache-entry-dropped'
 *   | 'saved-comparison-results-unread'
 *   | 'feature-edit-unmatched'
 *   | 'feature-visibility-narrowed'
 *   | 'hash-selector-unmapped'
 *   | 'table-row-joined'
 *   | 'table-row-dropped'
 *   | 'table-row-invalid'
 *   | 'legend-position-defaulted'
 *   | 'legend-side-defaulted'
 *   | 'legend-color-dropped'
 *   | 'legend-entry-duplicate'
 *   | 'legend-edit-overwritten'
 *   | 'legend-edit-overwritten-session46'
 *   | 'legend-edit-rekey-dropped'
 *   | 'feature-recovery-failed'
 *   | 'record-id-unresolved'
 * } LoadRepairCode
 */
/**
 * One thing Load could not restore as stored. The producer owns the meaning
 * (a code and fields that `loadRepair` bounds: `path` and each of `names` at
 * most 200 characters, `stored`, `used` and `label` at most 60); this module
 * owns the wording. `stored` is shown in the dialog only: it never reaches the
 * error log, a diagnostic, or the console.
 * @typedef {object} LoadRepair
 * @property {LoadRepairCode} code
 * @property {string} path Where in the file: dotted, with [i]; at most 200 characters.
 * @property {LoadRepairEffect} effect
 * @property {string} [stored] A bounded excerpt (at most 60 characters) of the stored value; never free text.
 * @property {string} [used] The value used instead.
 * @property {number} [count] When one record stands for several values.
 * @property {string} [label] The name the app shows for the place (a Legend caption), bounded.
 * @property {readonly string[]} [names] The names of what the place held, each whole up to 200 characters, as `path`
 *   (the input files of a dropped legacy `files`, `session-field-dropped`); the dialog lists them as the UI language
 *   lists items, the first five and then how many more, and may break a shown name after `.` and `[` as a path.
 * @property {'circular' | 'linear'} [mode] The drawing a record names (`other-result-set-dropped`).
 * @property {true} [drawingStays] `request-dropped`: the request is a Session 51 drawing's, which stays without it, with
 *   its settings and the input files its settings name (`withStoredResultSet`); absent: the file loads as settings
 *   only (a Session 27-50).
 * @property {number} [line] The line of a table.
 */
/**
 * A value read from a file, with what its reader could not restore.
 * @template T
 * @typedef {{ value: T, repairs: readonly LoadRepair[] }} Repaired
 */
/**
 * The confirmation Load shows before it applies a file with repairs.
 * @typedef {object} LoadRepairDialog
 * @property {string} title
 * @property {string} description
 * @property {string[]} items
 * @property {string[]} breakPaths The listed records' paths and the names they show, which the dialog may break after
 *   `.` and `[` (OV-3761).
 * @property {string} note
 */
/**
 * The Load port of the caller that loads: it shows the dialog and resolves to
 * true for [Load], false for [Cancel].
 * @typedef {(dialog: LoadRepairDialog) => Promise<boolean>} ConfirmLoadRepairs
 */

const PATH_LIMIT = 200;
const EXCERPT_LIMIT = 60;
const LINE_LIMIT = 12;

/**
 * Codes whose values had no effect on the figure: Load drops them without a
 * dialog row (Owner answer Q1 of the Load repair receipt, BA-OD88). A Session
 * 46 drew the later of two Legend edits of one row; the next comparison
 * computes a LOSAT cache entry again; a pending palette waits while Instant
 * Preview, which the file turns on, applies a palette at once; a similarity
 * group name names no group the Result has. (Load keeps a Depth series
 * without a Depth file, as the app does, BA-OD94.)
 * @type {ReadonlySet<LoadRepairCode>}
 */
const UNLISTED_CODES = new Set(/** @type {LoadRepairCode[]} */ ([
  'legend-edit-overwritten-session46', 'cache-entry-dropped', 'pending-palette-dropped', 'orthogroup-edit-dropped'
]));

/**
 * The content parts of a Session the reader may drop or replace whole
 * (`readSessionDocument`), and the sentence the dialog says of each.
 * @type {Readonly<Record<string, (path: string) => string>>}
 */
const SESSION_PART_WORDING = Object.freeze({
  results: (path) => t('Session file: the saved Results ({path}) could not be read and are left out.', { path }),
  editorState: (path) => t('Session file: the feature list and the Legend and stroke edits of the saved diagram ({path}) could not be read and are left out.', { path }),
  resources: (path) => t('Session file: the stored input files ({path}) could not be read and are left out.', { path }),
  otherModeResult: (path) => t('Session file: the saved diagram of the other mode ({path}) could not be read and is left out.', { path }),
  modes: (path) => t('Session file: the settings of both drawings ({path}) could not be read and are left out.', { path }),
  'modes.circular': (path) => t('Session file: the settings of the Circular drawing ({path}) could not be read and are left out.', { path }),
  'modes.linear': (path) => t('Session file: the settings of the Linear drawing ({path}) could not be read and are left out.', { path })
});
/** The paths of `SESSION_PART_WORDING`. @type {readonly string[]} */
export const SESSION_PART_PATHS = Object.freeze(Object.keys(SESSION_PART_WORDING));

/** @param {string} value @param {number} limit */
const bounded = (value, limit) => (value.length > limit ? `${value.slice(0, limit - 1)}…` : value);

/**
 * A repair record with its text fields bounded.
 * @param {LoadRepair} repair
 * @returns {LoadRepair}
 */
export const loadRepair = (repair) => ({
  ...repair,
  path: bounded(repair.path, PATH_LIMIT),
  ...(repair.stored === undefined ? {} : { stored: bounded(repair.stored, EXCERPT_LIMIT) }),
  ...(repair.used === undefined ? {} : { used: bounded(repair.used, EXCERPT_LIMIT) }),
  ...(repair.label === undefined ? {} : { label: bounded(repair.label, EXCERPT_LIMIT) }),
  ...(repair.names === undefined ? {} : { names: repair.names.map((name) => bounded(name, PATH_LIMIT)) })
});

// How many items of a list the dialog shows before "and N more".
const SHOWN_ITEMS = 5;
/**
 * The first five items, then how many more, as one list (`listWithMoreText`).
 * @param {readonly unknown[]} items
 */
const cappedList = (items) => listWithMoreText(items.slice(0, SHOWN_ITEMS).map(String), items.length - SHOWN_ITEMS);
/** @param {readonly LoadRepair[]} repairs */
const total = (repairs) => repairs.reduce((sum, repair) => sum + (repair.count ?? 1), 0);
/**
 * A Legend list entry as the dialog names it; the list is the last part of the path.
 * @param {LoadRepair} repair
 */
const legendListEntry = (repair) => {
  const label = repair.label ?? '';
  const list = repair.path.split('.').pop();
  if (list === 'dormantEntries') return t('"{label}" (not drawn)', { label });
  if (list === 'deletedEntries') return t('"{label}" (deleted)', { label });
  return t('"{label}"', { label });
};

/** @param {LoadRepair} repair The collection is the last part of the path. */
const legendRecordKind = (repair) => {
  const collection = repair.path.split('.').pop();
  return collection === 'colorOverrides' || collection === 'strokeOverrides' ? collection : 'entry';
};
/** @param {readonly LoadRepair[]} repairs */
const overwrittenLegendEdits = (repairs) => repairs.map((repair) => {
  const params = { label: repair.label ?? '', path: repair.path, used: repair.used ?? '' };
  const kind = legendRecordKind(repair);
  if (kind === 'colorOverrides') return t('Legend: the color edit stored under "{label}" ({path}) sets the row "{used}", which a later edit also sets; the later edit is used and this one was dropped.', params);
  if (kind === 'strokeOverrides') return t('Legend: the stroke edit stored under "{label}" ({path}) sets the row "{used}", which a later edit also sets; the later edit is used and this one was dropped.', params);
  return t('Legend: the entry stored under "{label}" ({path}) sets the row "{used}", which a later edit also sets; the later edit is used and this one was dropped.', params);
});

/**
 * The lines of one table's records of one code.
 * @param {readonly LoadRepair[]} repairs
 * @param {(table: string, lines: string, count: number) => string} describe
 */
const tableLines = (repairs, describe) => [...new Set(repairs.map(({ path }) => path))].map((table) => {
  const lines = repairs.filter((repair) => repair.path === table).map(({ line }) => line);
  // A table's label is a key of the error wording owner; an unknown table is shown by its name.
  return describe(Object.hasOwn(SESSION_TABLE_LABELS, table) ? tm(SESSION_TABLE_LABELS[table]) : table, cappedList(lines), lines.length);
});

/**
 * The wording of each code, in the order the dialog lists them, by area:
 * Request settings, Legend, Feature edits, Tables, Files, Results, Other.
 * Every code has an entry (the type requires it).
 * @type {Readonly<Record<LoadRepairCode, (repairs: readonly LoadRepair[]) => string[]>>}
 */
const WORDING = {
  // A stored request (services/session-request.js `readStoredRenderRequest`).
  'request-dropped': (repairs) => repairs.map(({ path, drawingStays }) => (drawingStays
    ? t('Saved diagram: the settings of the saved diagram ({path}) could not be read. The saved diagram, its Results, the feature list and the run metadata are left out; the drawing keeps its settings and the input files they name.', { path })
    : t('Saved diagram: the settings of the saved diagram ({path}) could not be read. The file loads as settings only; the saved Results, the GenBank, GFF and FASTA inputs, the feature list and the caches are left out.', { path }))),
  // The Session document (services/session-authority.js `readSessionDocument`).
  'session-part-dropped': (repairs) => repairs.map(({ path }) => (
    SESSION_PART_WORDING[path]?.(path)
    ?? t('Session file: {path} could not be read and is left out.', { path }))),
  'session-field-dropped': (repairs) => {
    // A field that held inputs is named with them (`names`), one list of the UI language.
    const items = cappedList(repairs.map(({ path, names }) => (names === undefined ? path : t('{path} ({names})', { path, names: cappedList(names) }))));
    return [tn(repairs.length,
      'Session file: the field {items} could not be read and was left out.',
      'Session file: the fields {items} could not be read and were left out.', { items })];
  },
  // One sentence per drawing; a record without a readable mode names the other one.
  'other-result-set-dropped': (repairs) => repairs.map(({ path, mode }) => {
    if (mode === 'circular') return t('Saved Circular diagram: its settings ({path}) could not be read; that diagram and its Results are left out.', { path });
    if (mode === 'linear') return t('Saved Linear diagram: its settings ({path}) could not be read; that diagram and its Results are left out.', { path });
    return t('Saved other diagram: its settings ({path}) could not be read; that diagram and its Results are left out.', { path });
  }),
  'request-part-dropped': (repairs) => repairs.map(({ path, effect }) => (
    effect === 'defaulted'
      ? t('Settings: a part ({path}) could not be read; its default is used.', { path })
      : t('Settings: a part ({path}) could not be read and was left out, with the settings inside it.', { path }))),
  'request-reference-dropped': (repairs) => repairs.map(({ path }) => (
    t('Settings: {path} names a file or record this Session does not hold; it is left out.', { path }))),
  // A Session 27-50's Circular request (`readResultSetRequest` in services/config.js).
  'circular-linear-comparisons-dropped': (repairs) => repairs.map(({ path }) => (
    t('Comparisons: the saved Circular diagram holds Linear comparison data ({path}), which a Circular diagram does not draw; it was dropped.', { path }))),
  // Free text is named by its place only (a changed one, such as an ID made
  // unique, names neither value); a value replaced by a list or an object
  // names no value used.
  'setting-replaced': (repairs) => repairs.map(({ path, stored, used, effect }) => {
    const params = { path, stored: stored ?? '', used: used ?? '' };
    if (stored === undefined) {
      if (used !== undefined) return t('Settings: the value of {path} cannot be used; {used} is used.', params);
      if (effect === 'defaulted') return t('Settings: the value of {path} cannot be used; its default is used.', params);
      if (effect === 'changed') return t('Settings: the value of {path} cannot be used; it is changed.', params);
      if (effect === 'dropped') return t('Settings: the value of {path} cannot be used; it is left unset.', params);
      return t('Settings: the value of {path} cannot be used; the drawing keeps its current value.', params);
    }
    if (used !== undefined) return t('Settings: the value "{stored}" ({path}) cannot be used; {used} is used.', params);
    if (effect === 'defaulted') return t('Settings: the value "{stored}" ({path}) cannot be used; its default is used.', params);
    if (effect === 'changed') return t('Settings: the value "{stored}" ({path}) cannot be used; it is changed.', params);
    if (effect === 'dropped') return t('Settings: the value "{stored}" ({path}) cannot be used; it is left unset.', params);
    return t('Settings: the value "{stored}" ({path}) cannot be used; the drawing keeps its current value.', params);
  }),
  'setting-entries-dropped': (repairs) => repairs.map(({ path, count = 1 }) => tn(count,
    'Settings: {count} entry of {path} could not be read and was dropped.',
    'Settings: {count} entries of {path} could not be read and were dropped.', { path })),
  'file-entry-dropped': (repairs) => repairs.map(({ path, count = 1 }) => tn(count,
    'Input files: {count} entry of {path} could not be read and was dropped.',
    'Input files: {count} entries of {path} could not be read and were dropped.', { path })),
  'comparison-series-dropped': (repairs) => repairs.map(({ path, label }) => (label === undefined
    ? t('Comparison series: the series ({path}) has no BLAST table that could be read; it is left out with its sequence files.', { path })
    : t('Comparison series: the series "{label}" ({path}) has no BLAST table that could be read; it is left out with its sequence files.', { label, path }))),
  'pending-palette-dropped': (repairs) => repairs.map(({ path, label }) => (
    t('Palette: the palette "{label}" ({path}) waits to be applied, but Instant Preview is on, which applies a palette at once; it was dropped.', { label: label ?? '', path }))),
  'depth-row-disabled': (repairs) => repairs.map(({ path, label }) => (
    t('Track stack: the Depth row "{label}" ({path}) names a Depth series its drawing does not have; the row is turned off and no longer names that series.', { label: label ?? '', path }))),
  'legend-position-defaulted': (repairs) => repairs.map(({ path, stored, used }) => (used === undefined
    ? t('Legend: the position "{stored}" ({path}) is not one of its mode\'s positions; it is not used.', { stored: stored ?? '', path })
    : t('Legend: the position "{stored}" ({path}) is not one of its mode\'s positions; {used} is used.', { stored: stored ?? '', path, used }))),
  'legend-side-defaulted': (repairs) => repairs.map(({ path, stored, used }) => (
    t('Legend of a saved Result: the side "{stored}" ({path}) is not one of its mode\'s positions; the Result is read with {used}.', { stored: stored ?? '', path, used: used ?? '' }))),
  'legend-color-dropped': (repairs) => {
    const named = [...new Set(repairs.map(legendListEntry))];
    return [tn(named.length,
      'Legend: entry {items} had a color the app does not accept and was dropped.',
      'Legend: entries {items} had a color the app does not accept and were dropped.', { items: cappedList(named) })];
  },
  'legend-entry-duplicate': (repairs) => {
    const named = [...new Set(repairs.map(legendListEntry))];
    return [tn(named.length,
      'Legend: entry {items} repeats an earlier entry of its list and was dropped.',
      'Legend: entries {items} repeat an earlier entry of their list and were dropped.', { items: cappedList(named) })];
  },
  'legend-edit-overwritten': overwrittenLegendEdits,
  'legend-edit-overwritten-session46': overwrittenLegendEdits,
  'legend-edit-rekey-dropped': (repairs) => repairs.map((repair) => {
    const params = { label: repair.label ?? '', path: repair.path, used: repair.used ?? '' };
    const kind = legendRecordKind(repair);
    if (kind === 'colorOverrides') return t('Legend: the color edit stored under "{label}" ({path}) moves to the row "{used}", which has an edit of its own; that edit is used and this one was dropped.', params);
    if (kind === 'strokeOverrides') return t('Legend: the stroke edit stored under "{label}" ({path}) moves to the row "{used}", which has an edit of its own; that edit is used and this one was dropped.', params);
    return t('Legend: the entry stored under "{label}" ({path}) moves to the row "{used}", which has an entry of its own; that entry is used and this one was dropped.', params);
  }),
  'feature-edit-unmatched': (repairs) => [
    tn(total(repairs),
      '{count} feature edit from an older Session could not be matched to a feature of its saved diagram and was dropped.',
      '{count} feature edits from an older Session could not be matched to a feature of its saved diagram and were dropped.')
  ],
  'feature-visibility-narrowed': (repairs) => [
    tn(total(repairs),
      '{count} Feature visibility edit from an older Session hid every feature with the same hash, such as each copy of a duplicated record. It now applies only to the feature that was edited, so the next Generate draws the others.',
      '{count} Feature visibility edits from an older Session hid every feature with the same hash, such as each copy of a duplicated record. Each now applies only to the feature that was edited, so the next Generate draws the others.')
  ],
  'hash-selector-unmapped': (repairs) => [
    tn(total(repairs),
      '{count} {selector} value from an older Session could not be renamed to the hash of a feature in its source record: the saved diagram drew a cropped or reverse-complemented record, and the value names features of several source hashes there, or the sources were not read again. {selector} now names a feature by its hash in the source record, so the value may now match another feature or none.',
      '{count} {selector} values from an older Session could not be renamed to the hash of a feature in its source record: the saved diagram drew a cropped or reverse-complemented record, and the value names features of several source hashes there, or the sources were not read again. {selector} now names a feature by its hash in the source record, so each may now match another feature or none.',
      { selector: SELECTOR_TEXT.hashSelector })
  ],
  'table-row-joined': (repairs) => tableLines(repairs, (table, lines, count) => tn(count,
    '{table}: line {lines} had extra cells, joined into the last column with one space.',
    '{table}: lines {lines} had extra cells, joined into the last column with one space.', { table, lines })),
  'table-row-dropped': (repairs) => tableLines(repairs, (table, lines, count) => tn(count,
    '{table}: line {lines} lacked a required column and was dropped.',
    '{table}: lines {lines} lacked a required column and were dropped.', { table, lines })),
  'table-row-invalid': (repairs) => tableLines(repairs, (table, lines, count) => tn(count,
    '{table}: line {lines} had a color the table does not accept and was dropped.',
    '{table}: lines {lines} had a color the table does not accept and were dropped.', { table, lines })),
  'orthogroup-edit-dropped': (repairs) => repairs.map(({ path, count = 1 }) => (path.endsWith('DescriptionOverrides')
    ? tn(count,
      'Similarity groups: {count} description edit ({path}) names a group the saved Result does not have and was dropped.',
      'Similarity groups: {count} description edits ({path}) name a group the saved Result does not have and were dropped.', { path })
    : tn(count,
      'Similarity groups: {count} name edit ({path}) names a group the saved Result does not have and was dropped.',
      'Similarity groups: {count} name edits ({path}) name a group the saved Result does not have and were dropped.', { path }))),
  'cache-entry-dropped': (repairs) => repairs.map(({ path, count = 1 }) => (
    tn(count,
      'LOSAT cache: {count} saved value ({path}) could not be read and was dropped.',
      'LOSAT cache: {count} saved values ({path}) could not be read and were dropped.', { path }))),
  // OV-3545: Python could not read a Session 46-50's saved LOSAT rows; the drawing keeps its LOSATP search.
  'saved-comparison-results-unread': (repairs) => repairs.map(({ path }) => (
    t('Saved diagram: the LOSAT results saved for its protein comparison ({path}) could not be read. Click Generate to run the comparison again before you edit the diagram.', { path }))),
  'feature-recovery-failed': () => [
    t('Features: the feature information of the saved diagram could not be restored from this file; the SVG preview stays, and the next Generate restores it.')
  ],
  // OV-3311: a stored record ID that reads like a record number, whose place in its file Load could not read.
  'record-id-unresolved': (repairs) => repairs.map(({ path, stored }) => (
    t('Records: the record ID "{stored}" ({path}) reads like a record number, and Load could not find one record with that ID in its file; the drawing may now draw that record number instead.', { stored: stored ?? '', path })))
};

/**
 * A Load's records, one per place in the file and reading: a Session 27-44
 * keeps one draft that both drawings read, and each drawing's reader records
 * what it cannot restore at that one place (OV-765). The first of equal
 * records is kept, in order.
 * @param {readonly LoadRepair[]} repairs
 * @returns {LoadRepair[]}
 */
export const distinctLoadRepairs = (repairs) => [...new Map(repairs.map((repair) => [
  JSON.stringify([repair.code, repair.path, repair.effect, repair.stored, repair.used, repair.count, repair.label, repair.names, repair.mode, repair.line]), repair
])).values()];

/** @type {ReadonlySet<unknown>} */
const EFFECTS = new Set(/** @type {LoadRepairEffect[]} */ (['dropped', 'defaulted', 'changed', 'kept']));

/**
 * A record another producer sent (Python's conversion of a Session 27-44):
 * a code this module words, a path, an effect, and a count when it has one;
 * null for a value of another shape. The producer owns the path.
 * @param {unknown} value
 * @returns {LoadRepair | null}
 */
export const readSentLoadRepair = (value) => {
  if (!value || typeof value !== 'object' || Array.isArray(value)) return null;
  const { code, path, effect, count } = /** @type {Record<string, unknown>} */ (value);
  if (typeof code !== 'string' || !Object.hasOwn(WORDING, code) || typeof path !== 'string' || !EFFECTS.has(effect)
    || (count !== undefined && (!Number.isSafeInteger(count) || Number(count) < 1))) return null;
  return loadRepair(/** @type {LoadRepair} */ ({ code, path, effect, ...(count === undefined ? {} : { count }) }));
};

/**
 * The records the dialog lists.
 * @param {readonly LoadRepair[]} repairs
 */
export const listedLoadRepairs = (repairs) => repairs.filter((repair) => !UNLISTED_CODES.has(repair.code));

/**
 * The dialog for a Load's repairs, or null when it lists none.
 * @param {readonly LoadRepair[]} repairs
 * @returns {LoadRepairDialog | null}
 */
export const describeLoadRepairs = (repairs) => {
  const listed = listedLoadRepairs(repairs);
  if (!listed.length) return null;
  const lines = /** @type {[LoadRepairCode, (repairs: readonly LoadRepair[]) => string[]][]} */ (Object.entries(WORDING))
    .flatMap(([code, describe]) => {
      const ofCode = listed.filter((repair) => repair.code === code);
      return ofCode.length ? describe(ofCode) : [];
    });
  const { shown, rest } = limitedList(lines, LINE_LIMIT);
  const items = rest.length ? [...shown, moreLine(rest.length)] : [...shown];
  return {
    title: t('Load this file?'),
    description: t('Some parts of this file cannot be fully restored:'),
    items,
    breakPaths: [...new Set(listed.flatMap(({ path, names = [] }) => [path, ...names.slice(0, SHOWN_ITEMS)]))],
    note: t('Save Session afterwards writes the current format. The file itself is not changed.')
  };
};
