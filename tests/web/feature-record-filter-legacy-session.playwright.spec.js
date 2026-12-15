// OV-4434: a Linear Session 27-39 saved each feature row with its File and its record within that File. A Load that
// cannot read the features again (here the Session lost its inputs) places each saved row under its drawn record, so
// the Features list keeps its record picker and each record lists its own rows.
const { test, expect } = require('@playwright/test');
const { readFileSync, writeFileSync } = require('node:fs');
const { gunzipSync } = require('node:zlib');
const { answerLoadRepairs } = require('./helpers/app-lifecycle.cjs');
const { openFresh } = require('./helpers/audit-browser.cjs');

test('a Linear Session 29 without its inputs keeps the Features list record picker, each record listing its own rows', async ({ page }, testInfo) => {
  test.setTimeout(300_000);
  const session = JSON.parse(gunzipSync(readFileSync('tests/fixtures/sessions/BGC0000708-BGC0000713.v29.gbdraw-session.json.gz')).toString());
  session.files.linearSeqs = session.files.linearSeqs.map(({ gb, ...card }) => ({ ...card, gb: { ...gb, data: null } }));
  const file = testInfo.outputPath('without-inputs.gbdraw-session.json');
  writeFileSync(file, JSON.stringify(session));
  await openFresh(page);
  await page.locator('input[accept*=".gbdraw"]').setInputFiles(file);
  await answerLoadRepairs(page, [0, 1, 2, 3, 4].map((card) => `Input files: 1 entry of files.linearSeqs[${card}].gb could not be read and was dropped.`));
  await page.waitForFunction(() => !window.__GBDRAW_APP__.sessionImportPending && window.__GBDRAW_APP__.extractedFeatures.length > 0,
    null, { timeout: 180_000 });
  await page.evaluate(() => window.__GBDRAW_APP__.openRightDrawerTab('features'));
  const picker = page.getByRole('combobox', { name: 'Feature list record', exact: true });
  await expect(picker).toBeVisible();
  const expected = [['File 1: BGC0000708', 79], ['File 2: BGC0000709', 68], ['File 3: BGC0000711', 28], ['File 4: BGC0000712', 111],
    ['File 5: BGC0000713', 61]];
  const listed = [];
  for (let index = 0; index < expected.length; index += 1) {
    await picker.selectOption({ index });
    await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.selectedFeatureRecordIdx)).toBe(index);
    listed.push(await page.evaluate(() => {
      const rows = window.__GBDRAW_APP__.filteredFeatures;
      return [[...new Set(rows.map((row) => row.displayRecordId))].join(), rows.length];
    }));
  }
  expect(listed, 'each record lists its own rows').toEqual(expected);
  await page.screenshot({ path: testInfo.outputPath('features-list.png') });
});
