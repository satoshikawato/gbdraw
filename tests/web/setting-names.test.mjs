// The name of each saved setting (OV-4501). The wording owner,
// gbdraw/web/js/utils/error-normalization.js, names every config setting of the
// mode-scoped settings registry by its registry identity (`config.<section>.<field>`)
// with the words the Settings panel shows; an error field that names one of those
// settings shows that setting's name, so a setting has one name in the error text
// and in the Load notice.
import assert from 'node:assert/strict';
import test from 'node:test';

import * as wording from '../../gbdraw/web/js/utils/error-normalization.js';
import { MODE_SCOPED_SETTINGS } from '../../gbdraw/web/js/mode-scoped-settings.generated.js';
import { CONTEXT_SEPARATOR, SOURCE_LOCALE, setUiLocale } from '../../gbdraw/web/js/utils/i18n.js';
import { errorText } from '../../gbdraw/web/js/utils/error-text.js';
import { sourceKeys } from '../../tools/i18n/source-keys.mjs';
import { errorVocabulary } from './helpers/error-text-keys.mjs';

const OWNER = 'js/utils/error-normalization.js';
const settingKeys = MODE_SCOPED_SETTINGS.rows.filter((row) => row.domain.startsWith('config.'))
  .map((row) => `${row.domain}.${row.path}`);
const { settingName, normalizeUserFacingError } = wording;
/**
 * The catalog key of a name: its text, or its context and text when its control reads it in a context of its own.
 * @param {{ text: string, context?: string } | null} name
 */
const nameKey = (name) => (name && name.context !== undefined ? name.context + CONTEXT_SEPARATOR + name.text : name?.text);

/** @param {string} field */
const fieldPart = (field) => normalizeUserFacingError({ code: 'INPUT_INVALID', context: { field } }).summaryParts
  .find((part) => part.text === 'Field: {field}.');

test('every config setting of the registry has a name', () => {
  assert.equal(typeof settingName, 'function', 'error-normalization.js exports settingName');
  assert.ok(settingKeys.length > 100, `${settingKeys.length} settings`);
  const unnamed = settingKeys.filter((key) => typeof settingName(key)?.text !== 'string' || settingName(key)?.text === '');
  assert.deepEqual(unnamed, []);
});

test('a setting name is a word the page already shows, never one coined for the notice', async () => {
  const { keys } = await sourceKeys();
  const coined = settingKeys.map((key) => nameKey(settingName(key)))
    .filter((name) => !keys.get(String(name))?.sites.some((site) => site.file !== OWNER));
  assert.deepEqual([...new Set(coined)], []);
});

// D-22: a setting stored outside `config` (the app's `ui`, a drawing's `ui`, a Linear record card) is named by its
// identity there, with the words its control shows; a named one is never a coined word.
test('a setting stored outside config is named by a word the page already shows', async () => {
  const { namedSettings } = await errorVocabulary();
  const { keys } = await sourceKeys();
  const outside = namedSettings.filter((key) => !settingKeys.includes(key));
  assert.ok(outside.length >= 10, `${outside.length} settings outside config`);
  assert.deepEqual(outside.filter((key) => !/^(?:ui|linearSeqs)\.\w+(?:\.\w+)?$/.test(key)), []);
  assert.deepEqual(outside.filter((key) => !keys.get(String(nameKey(settingName(key))))?.sites.some((site) => site.file !== OWNER)), []);
  assert.deepEqual(settingName('ui.losatExecution.threadsPerJob'), { text: 'LOSAT threads per run' });
  // One the page names by no word of its own has no name: its line reads "Settings".
  for (const key of ['ui.downloadDpi', 'ui.inputType', 'ui.losatExecution', 'ui.layoutPreferences']) assert.equal(settingName(key), null, key);
});

test('only a setting\'s identity reads a setting name', () => {
  for (const key of ['identity', 'font_family', 'config.adv', 'config.adv.no_such_setting', 'adv.font_family', 'config.adv.toString', 'ui.toString']) {
    assert.equal(settingName(key), null, key);
  }
  assert.deepEqual(settingName('config.adv.font_family'), { text: 'Font' });
});

// A control whose words mean something else elsewhere on the page reads them in a context of its own (`tx`); the name
// says so, and every reader (the Load line, the error text) shows it in that context.
test('a setting named by words its control reads in a context of its own is shown in that context', async () => {
  const selector = settingName('config.form.circular_record_selector');
  assert.deepEqual(selector, { text: 'Circular record', context: 'record selector' });
  assert.deepEqual(settingName('config.adv.circular_grouping_intent'), selector);
  assert.equal(errorText([{ text: 'Field: {field}.', params: { field: selector } }]), 'Field: Circular record.');
  try {
    await setUiLocale('ja');
    assert.equal(errorText([selector]), '環状図のレコード');
    assert.equal(errorText([{ text: 'Circular record' }]), '環状レコード');
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

test('an error field that names a setting shows that setting\'s name', async () => {
  const { fieldSettings, labelledFields } = await errorVocabulary();
  assert.ok(fieldSettings.length > 20, `${fieldSettings.length} aliased fields`);
  for (const [field, key] of fieldSettings) {
    assert.ok(settingKeys.includes(key), `${field} names ${key}, a registry setting`);
    assert.ok(labelledFields.includes(field), field);
    assert.deepEqual(fieldPart(field)?.params, { field: settingName(key) }, field);
  }
  // The comparison thresholds: the Settings panel and Find in other files name them so.
  assert.deepEqual(fieldPart('identity')?.params, { field: { text: 'Minimum Identity' } });
  assert.deepEqual(fieldPart('alignment_length')?.params, { field: { text: 'Minimum Length' } });
  assert.deepEqual(fieldPart('losatn_task')?.params, { field: { text: 'LOSATN task' } });
});

test('an error field has one name: no own label beside its setting\'s', async () => {
  const { fieldSettings, ownLabelledFields } = await errorVocabulary();
  const aliased = new Set(fieldSettings.map(([field]) => field));
  assert.deepEqual(ownLabelledFields.filter((field) => aliased.has(field)), []);
  assert.deepEqual(ownLabelledFields.filter((field) => field.includes('.')), []);
});

// OV-4535: every field an error context keeps is shown by a name the page already shows, or on purpose by no
// name (a field nothing on the page names, or one no Web producer sets) or as written (an obsolete key of the
// user's own file, which only its key identifies). The raw key of a field never stands in for a missing name.
test('every field an error can carry is shown by a name the page shows, never by its raw key', async () => {
  const { fields, unnamedFields, keptFields } = await errorVocabulary();
  const { keys } = await sourceKeys();
  assert.ok(fields.length > 150, `${fields.length} fields`);
  const unnamed = new Set(unnamedFields);
  const kept = new Set(keptFields);
  assert.deepEqual(unnamedFields.filter((field) => kept.has(field) || !fields.includes(field)), []);
  assert.deepEqual(keptFields.filter((field) => !fields.includes(field)), []);
  const rawKey = [];
  const coined = [];
  for (const field of fields) {
    const part = fieldPart(field);
    if (unnamed.has(field)) assert.equal(part, undefined, `${field} is shown by no name`);
    else if (kept.has(field)) assert.deepEqual(part?.params, { field }, `${field} is shown as written`);
    else if (typeof part?.params?.field?.text !== 'string') rawKey.push(field);
    else if (!keys.get(String(nameKey(part.params.field)))?.sites.some((site) => site.file !== OWNER)) coined.push(`${field}: ${part.params.field.text}`);
  }
  assert.deepEqual(rawKey, []);
  assert.deepEqual(coined, []);
});

test('a field a producer gives a meaning of its own is named for that meaning', () => {
  /** @param {string} message */
  const named = (message) => normalizeUserFacingError(new Error(message)).summaryParts
    .find((part) => part.text === 'Field: {field}.')?.params;
  assert.deepEqual(named('Normalize Record Lengths cannot be used when multiple records share the same Linear row. Turn Normalize off or assign each record to a separate row.'),
    { field: { text: 'Normalize Record Lengths' } });
  assert.deepEqual(fieldPart('losatp_mode')?.params, { field: { text: 'LOSATP mode' } });
  assert.deepEqual(fieldPart('query_fasta')?.params, { field: { text: 'Query FASTA' } });
  assert.deepEqual(fieldPart('reference_gencode')?.params, { field: { text: 'Reference gencode' } });
  assert.deepEqual(fieldPart('depth')?.params, { field: { text: 'Numeric series' } });
  assert.equal(fieldPart('schema'), undefined);
  assert.equal(fieldPart('configOverrides'), undefined);
});
