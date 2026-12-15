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
