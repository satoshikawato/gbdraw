// @ts-check

import { SESSION_TABLE_LABELS, settingName } from './error-normalization.js';
import { errorText } from './error-text.js';
import { msg, t, tm, tn } from './i18n.js';
import { limitedList, listWithMoreText, moreLine } from './limited-list.js';

/** @import { ErrorTextPart } from './error-normalization.js' */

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
 *   | 'drawing-name-replaced'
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
 *   lists items, the first five and then how many more, and never breaks a name inside (`breakPaths`).
 * @property {'circular' | 'linear'} [mode] The diagram a Session 46-50 record names (`other-result-set-dropped`).
 * @property {true} [inputsLeftOut] A Session 51 drawing's request row (`DrawingRequestRepair`): the drawing saves no
 *   input files of its own (no `webFiles.bindings`, as the CLI and the Python API write it), so they are left out with
 *   its request; absent: it keeps its own.
 * @property {number} [line] The line of a table.
 * @property {SettingKey} [setting] The setting the value is stored for, when the producer knows it (a saved diagram's
 *   request stores settings under Python's names; an app setting, a drawing's view setting or a Linear record card's
 *   is stored outside `config`): the line names it (`settingName`), else reads "Settings".
 */
/**
 * A setting's identity (`settingName`): a registry setting's `config.<section>.<field>`, or a setting stored outside
 * `config` (`AppSettingKey`).
 * @typedef {`config.${'form' | 'adv' | 'losat'}.${string}` | AppSettingKey} SettingKey
 */
/**
 * A setting with a control of its own that a Session stores outside `config`: in the app's `ui`, a drawing's `ui`
 * or a Linear record card. Those without a name of their own (the input type, the PNG DPI, the layout and LOSAT
 * execution containers) read "Settings".
 * @typedef {'ui.autoLabelReflow' | 'ui.paletteInstantPreviewEnabled' | 'ui.inputType' | 'ui.downloadDpi'
 *   | 'ui.plotTitlePosition' | 'ui.layoutPreferences' | 'ui.richFeaturePopup' | 'ui.linearTypographyLinked'
 *   | 'ui.losatExecution' | 'ui.losatExecution.executionMode' | 'ui.losatExecution.totalThreadBudget'
 *   | 'ui.losatExecution.parallelWorkers' | 'ui.losatExecution.threadsPerJob' | 'linearSeqs.losat_gencode'
 *   | 'linearSeqs.region' | 'linearSeqs.windows' | 'linearSeqs.definition' | 'linearSeqs.record_subtitle'} AppSettingKey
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
 * @property {string[]} items What Load cannot use, in plain words: no line names a place in the file (OV-4501).
 * @property {string[]} details One line per record under a closed disclosure: its place in the file, line, label,
 *   stored value and count (`detailLine`), for a bug report.
 * @property {string[]} breakPaths The listed records' paths, which the dialog may break after `.` and `[` (OV-3761).
 * @property {string} note
 */
/**
 * What a Load reads: a Session, whose settings are under `config.` of a drawing, or a configuration file, which is
 * the settings themselves.
 * @typedef {'session' | 'configuration'} LoadedFile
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
 * @type {Readonly<Record<string, string>>}
 */
const SESSION_PART_WORDING = Object.freeze({
  results: msg('Session file: the saved Results could not be read and are left out.'),
  editorState: msg('Session file: the feature list and the Legend and stroke edits of the saved diagram could not be read and are left out.'),
  resources: msg('Session file: the stored input files could not be read and are left out.'),
  otherModeResult: msg('Session file: the saved diagram of the other mode could not be read and is left out.'),
  modes: msg('Session file: the settings of both drawings could not be read and are left out.'),
  'modes.circular': msg('Session file: the settings of the Circular drawing could not be read and are left out.'),
  'modes.linear': msg('Session file: the settings of the Linear drawing could not be read and are left out.')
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

/**
 * The field of a Session 51 that holds its drawings (a file path, not the
 * app's drawing list).
 */
export const DRAWING_LIST_FIELD = /** @type {const} */ ('drawings');
/**
 * Where a Session 51 holds a drawing's fields, its Result set among them: the prefix of their paths, written as the
 * description reader writes a list member's (`list[i].`).
 * @typedef {`${typeof DRAWING_LIST_FIELD}[${number}].`} DrawingSetPath
 */
/**
 * The prefix of the paths of the Session 51 drawing at `index`: the one maker of a drawing's paths.
 * @param {number} index The drawing's place in the file's `drawings`.
 * @returns {DrawingSetPath}
 */
export const drawingSetPath = (index) => `${DRAWING_LIST_FIELD}[${index}].`;
/**
 * The pattern of the prefix `drawingSetPath` makes, with the drawing's index captured: the one source of every
 * reader of that prefix.
 */
const DRAWING_SET_PATH_PATTERN = String.raw`${DRAWING_LIST_FIELD}\[(\d+)\]\.`;
const DRAWING_SET_PATH = new RegExp(`^${DRAWING_SET_PATH_PATTERN}$`);
/** The index of the Session 51 drawing whose set is at `at`, else null. @param {string} at */
export const drawingSetIndex = (at) => {
  const matched = DRAWING_SET_PATH.exec(at);
  return matched ? Number(matched[1]) : null;
};
// Where a Session 51 holds a drawing's saved Results, for the drawing Load opens and for any other (OV-4629).
const DRAWING_RESULT_SET_PATH = new RegExp(`^${DRAWING_SET_PATH_PATTERN}results$`);
/**
 * The saved Results of a Session 51 drawing that Load leaves out (A20, OV-4564): `path` finds the drawing by its
 * place in the file; `label` is its name as loaded, which only the dialog shows (each drawing loads with a name of its own, OV-4758).
 * @typedef {LoadRepair & { code: 'session-part-dropped', path: `${DrawingSetPath}results`, label: string }} DrawingResultsRepair
 */
/**
 * The record of a Session 51 drawing's saved Results that Load leaves out, its name bounded as other labels are.
 * @param {number} index The drawing's place in the file's `drawings`.
 * @param {string} name The drawing's name.
 * @returns {DrawingResultsRepair}
 */
export const drawingResultsDropped = (index, name) => {
  /** @type {`${DrawingSetPath}results`} */
  const path = `${drawingSetPath(index)}results`;
  return { code: 'session-part-dropped', path, effect: 'dropped', label: bounded(name, EXCERPT_LIMIT) };
};
/**
 * A Session 51 drawing that Load names otherwise than stored (OV-4758): its name is blank or repeats an earlier
 * drawing's (`distinctDrawingNames`). `label` is the stored name as the drawing bar would show it, absent for a name
 * that is blank (`isBlankDrawingName`, services/drawing-view.js); `used` the name it loads with, as the bar shows it.
 * @typedef {LoadRepair & { code: 'drawing-name-replaced', path: `${DrawingSetPath}name`, effect: 'changed', used: string }} DrawingNameRepair
 */
/**
 * The record of a Session 51 drawing that Load names otherwise than stored, the names bounded as other labels are.
 * @param {number} index The drawing's place in the file's `drawings`.
 * @param {string | null} label The drawing's stored name as shown, `null` when the name rule finds it blank: the
 *   producer decides, so the row has no blank test of its own (OV-4773).
 * @param {string} used The name it loads with, as shown.
 * @returns {DrawingNameRepair}
 */
export const drawingRenamed = (index, label, used) => {
  /** @type {`${DrawingSetPath}name`} */
  const path = `${drawingSetPath(index)}name`;
  return {
    code: 'drawing-name-replaced', path, effect: 'changed', used: bounded(used, EXCERPT_LIMIT),
    ...(label === null ? {} : { label: bounded(label, EXCERPT_LIMIT) })
  };
};
/**
 * A Session 51 drawing whose saved request Load cannot read (OV-4772): `request-dropped` for the opened drawing, which
 * stays without it, with its settings (`withStoredResultSet`); `other-result-set-dropped` for another drawing, whose
 * saved diagram and Results Load leaves out. `path` is the place in the drawing's request; `label` the drawing's name
 * as loaded, which only the dialog shows. A record of either code without `label` is a Session 27-50's: for
 * `request-dropped`, the file loads as settings only.
 * @typedef {LoadRepair & { code: 'request-dropped' | 'other-result-set-dropped', effect: 'dropped', label: string }} DrawingRequestRepair
 */
/**
 * The record of a Session 51 drawing whose saved request Load cannot read, its name bounded as other labels are.
 * @param {DrawingRequestRepair['code']} code `request-dropped` for the opened drawing.
 * @param {string} path
 * @param {string} name The drawing's name.
 * @param {boolean} inputsLeftOut
 * @returns {DrawingRequestRepair}
 */
export const drawingRequestDropped = (code, path, name, inputsLeftOut) => ({
  code, path: bounded(path, PATH_LIMIT), effect: 'dropped', label: bounded(name, EXCERPT_LIMIT),
  ...(inputsLeftOut ? { inputsLeftOut: true } : {})
});
/** @param {LoadRepair} repair @returns {repair is DrawingRequestRepair} */
const isDrawingRequestRepair = (repair) => (repair.code === 'request-dropped' || repair.code === 'other-result-set-dropped')
  && typeof repair.label === 'string';
/** @param {LoadRepair} repair @returns {repair is DrawingResultsRepair} */
const isDrawingResultsRepair = (repair) => DRAWING_RESULT_SET_PATH.test(repair.path) && typeof repair.label === 'string';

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
  const params = { label: repair.label ?? '', used: repair.used ?? '' };
  const kind = legendRecordKind(repair);
  if (kind === 'colorOverrides') return t('Legend: the color edit stored under "{label}" sets the row "{used}", which a later edit also sets; the later edit is used and this one was dropped.', params);
  if (kind === 'strokeOverrides') return t('Legend: the stroke edit stored under "{label}" sets the row "{used}", which a later edit also sets; the later edit is used and this one was dropped.', params);
  return t('Legend: the entry stored under "{label}" sets the row "{used}", which a later edit also sets; the later edit is used and this one was dropped.', params);
});

/** The part of a path that names a drawing of a Session (`modes.<mode>.`, or a `drawings` list entry of a Session 51). */
const DRAWING_PREFIX = new RegExp(String.raw`^(?:modes\.(?:circular|linear)\.|${DRAWING_SET_PATH_PATTERN})`);
/** A config setting of the registry, and its key (`config.<section>.<field>`), in a path under the settings. */
const SETTING_PATH = /^(?:form|adv|losat)\.\w+/;
/** A saved diagram's request, or the other mode's, after the drawing prefix: its values are settings. */
const REQUEST_PATH = /^(?:otherModeResult\.)?renderRequest(?:\.|\[|$)/;
/**
 * The kind of a saved value outside the settings, by the shape of its path
 * after the drawing prefix: the first that matches. The Linear drawing's saved
 * comparisons are named by the Settings panel section that shows them.
 * @type {readonly (readonly [RegExp, string])[]}
 */
const VALUE_KINDS = Object.freeze([
  [/^(?:files|webFiles\.bindings)\.linearCanonicalComparisons$/, msg('Comparison')],
  [/^editorState\.featureStrokes\.overrides\.[^.]*\.strokeColor$/, msg('Feature stroke colors')],
  [/^editorState\.featureStrokes\.overrides\.[^.]*\.strokeWidth$/, msg('Feature stroke widths')],
  [/^features\.featureColorOverrides(?:\.|$)/, msg('Feature colors')],
  [/^ui\.canvasPadding(?:\.|$)/, msg('Canvas padding')],
  [/^editorState\.legend(?:\.|$)/, msg('Legend')]
]);

/**
 * The kind a saved value's line names: a setting's on-screen name (`settingName`; the setting the producer
 * names, else the config setting the path names), else `Settings` for the other settings (one the producer names
 * that has no name of its own, a drawing's config, a configuration file, a saved diagram's request), else a kind of
 * saved value (`VALUE_KINDS`), else other saved values: saved state that is not a setting. A text part, shown with
 * `errorText` (a setting's name may be read in its control's context).
 * @param {LoadRepair} repair
 * @param {LoadedFile} file
 * @returns {ErrorTextPart}
 */
const valueKind = ({ path, setting }, file) => {
  const named = setting === undefined ? null : settingName(setting);
  if (named !== null) return named;
  const at = path.replace(DRAWING_PREFIX, '');
  const settings = file === 'configuration' ? at : (/^config(?:\.|$)/.test(at) ? at.slice('config.'.length) : null);
  if (settings !== null) {
    const field = SETTING_PATH.exec(settings);
    return (field && settingName(`config.${field[0]}`)) ?? { text: msg('Settings') };
  }
  if (setting !== undefined || REQUEST_PATH.test(at)) return { text: msg('Settings') };
  return { text: VALUE_KINDS.find(([shape]) => shape.test(at))?.[1] ?? msg('Other saved values') };
};

/**
 * What Load does with the saved values of one line: uses a value instead, leaves the entries out, keeps the
 * drawing's value, changes the value, or uses the default (a value left unset draws as its default).
 * @param {LoadRepair} repair
 * @returns {'used' | 'left-out' | 'kept' | 'changed' | 'default'}
 */
const valueEffect = ({ code, effect, used }) => {
  if (code === 'setting-entries-dropped') return 'left-out';
  if (used !== undefined) return 'used';
  if (effect === 'kept' || effect === 'changed') return effect;
  return 'default';
};

/**
 * The line of `count` saved values of one kind and effect; `stored` when the line stands for one value.
 * @param {ReturnType<typeof valueEffect>} effect
 * @param {number} count
 * @param {{ kind: string, used: string, stored: string }} params
 * @param {boolean} single
 */
const valueLine = (effect, count, params, single) => {
  if (effect === 'left-out') {
    return tn(count, '{kind}: {count} saved entry could not be read; it is left out.', '{kind}: {count} saved entries could not be read; they are left out.', params);
  }
  if (single) {
    if (effect === 'used') return t('{kind}: the saved value "{stored}" cannot be used; {used} is used instead.', params);
    if (effect === 'kept') return t('{kind}: the saved value "{stored}" cannot be used; the current value stays.', params);
    if (effect === 'changed') return t('{kind}: the saved value "{stored}" cannot be used; it is changed.', params);
    return t('{kind}: the saved value "{stored}" cannot be used; the default is used instead.', params);
  }
  if (effect === 'used') return tn(count, '{kind}: {count} saved value cannot be used; {used} is used instead.', '{kind}: {count} saved values cannot be used; {used} is used instead.', params);
  if (effect === 'kept') return tn(count, '{kind}: {count} saved value cannot be used; the current value stays.', '{kind}: {count} saved values cannot be used; the current values stay.', params);
  if (effect === 'changed') return tn(count, '{kind}: {count} saved value cannot be used; it is changed.', '{kind}: {count} saved values cannot be used; they are changed.', params);
  return tn(count, '{kind}: {count} saved value cannot be used; the default is used instead.', '{kind}: {count} saved values cannot be used; the defaults are used instead.', params);
};

/**
 * The lines of saved values Load cannot use (`setting-replaced`, `setting-entries-dropped`): one per kind, effect
 * and value used instead, in the order of their first record, with the count, or with the stored value when the
 * line stands for one value (free text has none, so a changed ID names no value).
 * @param {readonly LoadRepair[]} repairs
 * @param {LoadedFile} file
 */
const settingLines = (repairs, file) => {
  /** @type {Map<string, LoadRepair[]>} */
  const groups = new Map();
  repairs.forEach((repair) => {
    const key = JSON.stringify([valueKind(repair, file), valueEffect(repair), repair.used ?? null]);
    groups.set(key, [...(groups.get(key) ?? []), repair]);
  });
  return [...groups.values()].map((group) => {
    const [first] = group;
    const count = total(group);
    const params = { kind: errorText([valueKind(first, file)]), used: first.used ?? '', stored: first.stored ?? '' };
    return valueLine(valueEffect(first), count, params, count === 1 && first.stored !== undefined);
  });
};

/**
 * The lines of one table's records of one code.
 * @param {readonly LoadRepair[]} repairs
 * @param {(table: string, lines: string, count: number) => string} describe
 */
const tableLines = (repairs, describe) => [...new Set(repairs.map(({ path }) => path))].map((table) => {
  const lines = repairs.filter((repair) => repair.path === table).map(({ line }) => line);
  // A table's label is a key of the error wording owner; a table it does not name is not named by its place in the
  // file either (OV-4501): its lines are the other saved values'.
  return describe(tm(Object.hasOwn(SESSION_TABLE_LABELS, table) ? SESSION_TABLE_LABELS[table] : msg('Other saved values')),
    cappedList(lines), lines.length);
});

/**
 * A dialog line: a sentence, listed once however many records read it, or a sentence of one place in the file,
 * listed once per place even when another place reads the same (two drawings of one name).
 * @typedef {string | { text: string, place: string }} WordedLine
 */
/** @typedef {(repairs: readonly LoadRepair[], file: LoadedFile) => WordedLine[]} DescribeRepairs */
/**
 * The wording of each code, in the order the dialog lists them: a drawing's
 * rename first, since the rows that name a drawing use its new name; then by
 * area: Request settings, Legend, Feature edits, Tables, Files, Results, Other.
 * Every code has an entry (the type requires it).
 * @type {Readonly<Record<LoadRepairCode, DescribeRepairs>>}
 */
const WORDING = {
  // A Session 51 drawing whose name is blank or repeats an earlier drawing's (OV-4758), one line per drawing.
  'drawing-name-replaced': (repairs) => repairs.map(({ path, label, used = '' }) => ({
    place: path,
    text: label === undefined
      ? t('A drawing of this Session has no name; it was loaded as "{used}".', { used })
      : t('Drawing "{label}": another drawing of this Session has the same name; it was loaded as "{used}".', { label, used })
  })),
  // A stored request (services/session-request.js `readStoredRenderRequest`); a drawing's names the drawing.
  'request-dropped': (repairs) => repairs.map((repair) => (isDrawingRequestRepair(repair)
    ? {
      place: repair.path,
      text: repair.inputsLeftOut
        ? t('Saved diagram of the drawing "{label}": the settings of the saved diagram could not be read. The saved diagram, its Results, the input files it names, the feature list and the run metadata are left out; the drawing keeps any settings saved for it. Choose its input files again to draw it.', { label: repair.label })
        : t('Saved diagram of the drawing "{label}": the settings of the saved diagram could not be read. The saved diagram, its Results, the feature list and the run metadata are left out; the drawing keeps its settings and the input files they name.', { label: repair.label })
    }
    : t('Saved diagram: the settings of the saved diagram could not be read. The file loads as settings only; the saved Results, the GenBank, GFF and FASTA inputs, the feature list and the caches are left out.'))),
  // The Session document (services/session-authority.js `readSessionDocument`).
  'session-part-dropped': (repairs) => repairs.map((repair) => {
    if (Object.hasOwn(SESSION_PART_WORDING, repair.path)) return tm(SESSION_PART_WORDING[repair.path]);
    // A drawing's saved Result set that Load could not read or its drawing could not show (A20, OV-4564), one line
    // per drawing, named by its name.
    if (isDrawingResultsRepair(repair)) {
      return { place: repair.path, text: t('Saved diagram of the drawing "{label}": its saved Results could not be read or shown and are left out; the drawing keeps its settings.', { label: repair.label }) };
    }
    return t('Session file: a part of the file could not be read and is left out.');
  }),
  // A field that holds input files (the legacy `files` of a Session 40+, which load from no other place) is named
  // with them, one line per field so that each field's names stay together; the other fields are counted.
  'session-field-dropped': (repairs) => {
    const counted = repairs.filter(({ names }) => names === undefined);
    return [
      ...repairs.flatMap(({ names }) => (names === undefined ? [] : [
        t('Session file: a field that holds input files ({label}) could not be read and was left out with those files.', { label: cappedList(names) })
      ])),
      ...(counted.length ? [tn(total(counted),
        'Session file: {count} field could not be read and was left out.',
        'Session file: {count} fields could not be read and were left out.')] : [])
    ];
  },
  // One line per drawing, named by its name; a Session 46-50's names the diagram, the other one when its mode cannot
  // be read.
  'other-result-set-dropped': (repairs) => repairs.map((repair) => {
    if (isDrawingRequestRepair(repair)) {
      return {
        place: repair.path,
        text: repair.inputsLeftOut
          ? t('Saved diagram of the drawing "{label}": its settings could not be read; that diagram, its Results and the input files it names are left out. Choose its input files again to draw it.', { label: repair.label })
          : t('Saved diagram of the drawing "{label}": its settings could not be read; that diagram and its Results are left out.', { label: repair.label })
      };
    }
    const { mode } = repair;
    if (mode === 'circular') return t('Saved Circular diagram: its settings could not be read; that diagram and its Results are left out.');
    if (mode === 'linear') return t('Saved Linear diagram: its settings could not be read; that diagram and its Results are left out.');
    return t('Saved other diagram: its settings could not be read; that diagram and its Results are left out.');
  }),
  'request-part-dropped': (repairs) => repairs.map(({ effect }) => (
    effect === 'defaulted'
      ? t('Settings: a part of the saved settings could not be read; its default is used.')
      : t('Settings: a part of the saved settings could not be read and was left out, with the settings inside it.'))),
  'request-reference-dropped': (repairs) => repairs.map(() => (
    t('Settings: a saved setting names a file or record this Session does not hold; it is left out.'))),
  // A Session 27-50's Circular request (`readResultSetRequest` in services/config.js).
  'circular-linear-comparisons-dropped': (repairs) => repairs.map(() => (
    t('Comparisons: the saved Circular diagram holds Linear comparison data, which a Circular diagram does not draw; it was dropped.'))),
  // Saved values that cannot be used: one line per kind and effect (`settingLines`).
  'setting-replaced': settingLines,
  'setting-entries-dropped': settingLines,
  'file-entry-dropped': (repairs) => [tn(total(repairs),
    'Input files: {count} saved entry could not be read and was dropped.',
    'Input files: {count} saved entries could not be read and were dropped.')],
  'comparison-series-dropped': (repairs) => repairs.map(({ label }) => (label === undefined
    ? t('Comparison series: a series has no BLAST table that could be read; it is left out with its sequence files.')
    : t('Comparison series: the series "{label}" has no BLAST table that could be read; it is left out with its sequence files.', { label }))),
  'pending-palette-dropped': (repairs) => repairs.map(({ label }) => (
    t('Palette: the palette "{label}" waits to be applied, but Instant Preview is on, which applies a palette at once; it was dropped.', { label: label ?? '' }))),
  'depth-row-disabled': (repairs) => repairs.map(({ label }) => (
    t('Track stack: the Depth row "{label}" names a Depth series its drawing does not have; the row is turned off and no longer names that series.', { label: label ?? '' }))),
  'legend-position-defaulted': (repairs) => repairs.map(({ stored, used }) => (used === undefined
    ? t('Legend: the position "{stored}" is not one of its mode\'s positions; it is not used.', { stored: stored ?? '' })
    : t('Legend: the position "{stored}" is not one of its mode\'s positions; {used} is used.', { stored: stored ?? '', used }))),
  'legend-side-defaulted': (repairs) => repairs.map(({ stored, used }) => (
    t('Legend of a saved Result: the side "{stored}" is not one of its mode\'s positions; the Result is read with {used}.', { stored: stored ?? '', used: used ?? '' }))),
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
    const params = { label: repair.label ?? '', used: repair.used ?? '' };
    const kind = legendRecordKind(repair);
    if (kind === 'colorOverrides') return t('Legend: the color edit stored under "{label}" moves to the row "{used}", which has an edit of its own; that edit is used and this one was dropped.', params);
    if (kind === 'strokeOverrides') return t('Legend: the stroke edit stored under "{label}" moves to the row "{used}", which has an edit of its own; that edit is used and this one was dropped.', params);
    return t('Legend: the entry stored under "{label}" moves to the row "{used}", which has an entry of its own; that entry is used and this one was dropped.', params);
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
      '{count} hash= value from an older Session could not be renamed to the hash of a feature in its source record: the saved diagram drew a cropped or reverse-complemented record, and the value names features of several source hashes there, or the sources were not read again. hash= now names a feature by its hash in the source record, so the value may now match another feature or none.',
      '{count} hash= values from an older Session could not be renamed to the hash of a feature in its source record: the saved diagram drew a cropped or reverse-complemented record, and the value names features of several source hashes there, or the sources were not read again. hash= now names a feature by its hash in the source record, so each may now match another feature or none.')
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
      'Similarity groups: {count} description edit names a group the saved Result does not have and was dropped.',
      'Similarity groups: {count} description edits name a group the saved Result does not have and were dropped.')
    : tn(count,
      'Similarity groups: {count} name edit names a group the saved Result does not have and was dropped.',
      'Similarity groups: {count} name edits name a group the saved Result does not have and were dropped.'))),
  'cache-entry-dropped': (repairs) => repairs.map(({ count = 1 }) => (
    tn(count,
      'LOSAT cache: {count} saved value could not be read and was dropped.',
      'LOSAT cache: {count} saved values could not be read and were dropped.'))),
  // OV-3545: Python could not read a Session 46-50's saved LOSAT rows; the drawing keeps its LOSATP search.
  'saved-comparison-results-unread': (repairs) => repairs.map(() => (
    t('Saved diagram: the LOSAT results saved for its protein comparison could not be read. Click Generate to run the comparison again before you edit the diagram.'))),
  'feature-recovery-failed': () => [
    t('Features: the feature information of the saved diagram could not be restored from this file; the SVG preview stays, and the next Generate restores it.')
  ],
  // OV-3311: a stored record ID that reads like a record number, whose place in its file Load could not read.
  'record-id-unresolved': (repairs) => repairs.map(({ stored }) => (
    t('Records: the record ID "{stored}" reads like a record number, and Load could not find one record with that ID in its file; the drawing may now draw that record number instead.', { stored: stored ?? '' })))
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
 * A record's line under Details: its place in the file, the table line, the label, the stored value and the count,
 * each when it has one (`path:line ("label") = "stored" (count)`).
 * @param {LoadRepair} repair
 */
const detailLine = ({ path, line, names, label = names?.join(', '), stored, count = 1 }) => [
  path, line === undefined ? '' : `:${line}`, label === undefined ? '' : ` ("${label}")`,
  stored === undefined ? '' : ` = "${stored}"`, count > 1 ? ` (${count})` : ''
].join('');

/**
 * Lines cut to the dialog's line limit, the last one standing for the rest.
 * @param {readonly string[]} lines
 */
const linesWithin = (lines) => {
  const { shown, rest } = limitedList(lines, LINE_LIMIT);
  return rest.length ? [...shown, moreLine(rest.length)] : [...shown];
};

/**
 * The dialog for a Load's repairs, or null when it lists none. Lines that read the same are listed once (several
 * unnamed parts say one sentence), except lines of distinct places (`WordedLine`); Details keeps each record.
 * @param {readonly LoadRepair[]} repairs
 * @param {LoadedFile} [file]
 * @returns {LoadRepairDialog | null}
 */
export const describeLoadRepairs = (repairs, file = 'session') => {
  const listed = listedLoadRepairs(repairs);
  if (!listed.length) return null;
  const lines = /** @type {[LoadRepairCode, DescribeRepairs][]} */ (Object.entries(WORDING))
    .flatMap(([code, describe]) => {
      const ofCode = listed.filter((repair) => repair.code === code);
      return ofCode.length ? describe(ofCode, file) : [];
    });
  /** @type {Map<string, string>} */
  const distinctLines = new Map(lines.map((line) => (typeof line === 'string'
    ? [JSON.stringify(['', line]), line] : [JSON.stringify([line.place, line.text]), line.text])));
  return {
    title: t('Load this file?'),
    description: t('Some parts of this file cannot be fully restored:'),
    items: linesWithin([...distinctLines.values()]),
    details: linesWithin(listed.map(detailLine)),
    breakPaths: [...new Set(listed.map(({ path }) => path))],
    note: t('Save Session afterwards writes the current format. The file itself is not changed.')
  };
};
