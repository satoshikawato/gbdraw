// The catalog keys of the user-facing error text (D-17). The wording owner,
// gbdraw/web/js/utils/error-normalization.js, keeps its English in tables that
// other tests read as text (`CODE: '…'`), so its values carry no msg()
// marker. A copy loaded as a data URL can return the values of its private
// tables; every text of an error text part comes from one of them
// (tests/web/error-text.test.mjs checks that).
import { probeModule } from './count-baseline.mjs';

const SOURCE = new URL('../../../gbdraw/web/js/utils/error-normalization.js', import.meta.url);

const PROBE = `
export const errorTextKeyTables = {
  DEFINITIONS: Object.values(DEFINITIONS).flatMap(([message, , guidance]) => (guidance ? [message, guidance] : [message])),
  OPERATION_DEFINITIONS: Object.values(OPERATION_DEFINITIONS).flatMap((codes) => Object.values(codes))
    .flatMap(([message, , guidance]) => (guidance ? [message, guidance] : [message])),
  REASONS: Object.values(REASONS),
  // A name its control reads in a context of its own is the key of tx(context, text).
  FIELD_LABELS: Object.values(FIELD_LABELS).map((name) => (typeof name === 'string' ? name : name.context + '\u0004' + name.text)),
  ORDINAL_LABELS: Object.values(ORDINAL_LABELS),
  SESSION_TABLE_LABELS: Object.values(SESSION_TABLE_LABELS),
  SWITCHED_TRACKS: Object.values(SWITCHED_TRACKS).map(({ remedy }) => remedy),
  KEPT_INSIDE_AMONG: Object.values(KEPT_INSIDE_AMONG),
  PHRASES: Object.values(PHRASES),
  OPERATION_TITLES: Object.values(OPERATION_TITLES),
  RECOVERY_GUIDANCE: Object.values(RECOVERY_GUIDANCE)
};
export const errorVocabulary = {
  codes: Object.keys(DEFINITIONS), reasons: Object.keys(REASONS),
  // The error fields with a name: their own (a bare key) or the setting's they name (FIELD_SETTINGS).
  labelledFields: [...Object.keys(FIELD_LABELS).filter((key) => !key.includes('.')), ...Object.keys(FIELD_SETTINGS)],
  ownLabelledFields: Object.keys(FIELD_LABELS).filter((key) => !key.includes('.')),
  fieldSettings: Object.entries(FIELD_SETTINGS),
  // The settings with a name, by their identity (a registry setting's, or one stored outside config).
  namedSettings: Object.keys(FIELD_LABELS).filter((key) => key.includes('.')),
  // Every field an error context keeps, and those it shows by no name (UNNAMED_FIELDS) or as written (KEPT_FIELDS).
  fields: [...FIELDS],
  unnamedFields: typeof UNNAMED_FIELDS === 'undefined' ? [] : [...UNNAMED_FIELDS],
  keptFields: typeof KEPT_FIELDS === 'undefined' ? [] : [...KEPT_FIELDS],
  sessionTables: Object.keys(SESSION_TABLE_LABELS), switchedTracks: Object.keys(SWITCHED_TRACKS),
  operations: Object.keys(OPERATION_TITLES), recoveries: Object.keys(RECOVERY_GUIDANCE),
  definedOperations: Object.keys(OPERATION_DEFINITIONS)
};`;

const probe = () => probeModule(SOURCE, PROBE);

/**
 * The keys of each table of the wording owner.
 * @returns {Promise<Record<string, string[]>>}
 */
export const errorTextKeyTables = async () => (await probe()).errorTextKeyTables;

/**
 * The codes, reasons, labelled fields (`ownLabelledFields` with a name of
 * their own, `fieldSettings` the [field, setting key] pairs of those named by
 * the setting they name), every field an error context keeps (`fields`), those shown by no name
 * (`unnamedFields`) or as written (`keptFields`), Session tables, switched tracks,
 * operations, recoveries and operations with their own code sentences
 * (`definedOperations`) the wording owner words.
 * @returns {Promise<Record<string, string[]>>}
 */
export const errorVocabulary = async () => (await probe()).errorVocabulary;

/**
 * Every catalog key of the error text, once: a text, or a context and text joined as `tx()` joins them.
 * @returns {Promise<Set<string>>}
 */
export const errorTextKeys = async () => new Set(Object.values(await errorTextKeyTables()).flat());
