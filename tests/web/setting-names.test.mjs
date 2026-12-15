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
import { sourceKeys } from '../../tools/i18n/source-keys.mjs';
import { errorVocabulary } from './helpers/error-text-keys.mjs';

const OWNER = 'js/utils/error-normalization.js';
const settingKeys = MODE_SCOPED_SETTINGS.rows.filter((row) => row.domain.startsWith('config.'))
  .map((row) => `${row.domain}.${row.path}`);
const { settingName, normalizeUserFacingError } = wording;

/** @param {string} field */
const fieldPart = (field) => normalizeUserFacingError({ code: 'INPUT_INVALID', context: { field } }).summaryParts
  .find((part) => part.text === 'Field: {field}.');

test('every config setting of the registry has a name', () => {
  assert.equal(typeof settingName, 'function', 'error-normalization.js exports settingName');
  assert.ok(settingKeys.length > 100, `${settingKeys.length} settings`);
  const unnamed = settingKeys.filter((key) => typeof settingName(key) !== 'string' || settingName(key) === '');
  assert.deepEqual(unnamed, []);
});

test('a setting name is a word the page already shows, never one coined for the notice', async () => {
  const { keys } = await sourceKeys();
  const coined = settingKeys.map((key) => settingName(key))
    .filter((name) => !keys.get(name)?.sites.some((site) => site.file !== OWNER));
  assert.deepEqual([...new Set(coined)], []);
});

test('only a registry identity reads a setting name', () => {
  for (const key of ['identity', 'font_family', 'config.adv', 'config.adv.no_such_setting', 'adv.font_family', 'config.adv.toString']) {
    assert.equal(settingName(key), null, key);
  }
  assert.equal(settingName('config.adv.font_family'), 'Font');
});

test('an error field that names a setting shows that setting\'s name', async () => {
  const { fieldSettings, labelledFields } = await errorVocabulary();
  assert.ok(fieldSettings.length > 20, `${fieldSettings.length} aliased fields`);
  for (const [field, key] of fieldSettings) {
    assert.ok(settingKeys.includes(key), `${field} names ${key}, a registry setting`);
    assert.ok(labelledFields.includes(field), field);
    assert.deepEqual(fieldPart(field)?.params, { field: { text: settingName(key) } }, field);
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
    else if (!keys.get(part.params.field.text)?.sites.some((site) => site.file !== OWNER)) coined.push(`${field}: ${part.params.field.text}`);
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
