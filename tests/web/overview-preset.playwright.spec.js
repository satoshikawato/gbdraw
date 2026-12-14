// The Tracks section's Overview button writes Overview into the shown drawing as one History step and says so; it
// draws nothing itself. Generate then draws the feature density rows and GC content without features or labels, and
// one Undo puts every setting back. The action's pure parts are in tests/web/overview-preset.test.mjs; the command
// line's preset is in tests/test_overview_preset.py.
const { test, expect } = require('@playwright/test');
const path = require('node:path');
const { openApp, generateAndWaitForResult, reveal } = require('./helpers/app-lifecycle.cjs');
const { circularFileInput } = require('./helpers/circular-inputs.cjs');

// Enterobacteria phage P1: 117 gene and 4 repeat_region features, so both of Overview's density rows draw.
const P1 = path.resolve('tests/test_inputs/NC_005856.1.gb');

const settings = (page) => page.evaluate(() => {
  const { form, adv } = window.__GBDRAW_APP__;
  return JSON.parse(JSON.stringify({ form, adv }));
});
const history = (page) => page.evaluate(() => {
  const timeline = window.__GBDRAW_HISTORY__;
  return { undo: timeline.getUndoCount(), label: timeline.timeline().undo[0]?.label };
});

test('Overview writes its settings as one History step, Generate draws density rows and GC content, and Undo restores the settings', async ({ page }) => {
  test.setTimeout(600_000);
  await openApp(page);
  await circularFileInput(page, 'gb').setInputFiles(P1);
  await expect(page.locator('[data-circular-discovery-status]')).toContainText('1 source record inspected', { timeout: 180_000 });
  const button = await reveal(page.locator('[data-overview-preset] button[aria-describedby="circular-overview-preset-hint"]'));
  const before = await settings(page);
  const { undo } = await history(page);

  await button.click({ timeout: 60_000 });
  await expect.poll(() => history(page)).toEqual({ undo: undo + 1, label: 'Apply Overview' });
  const notice = page.locator('[data-app-notice]');
  await expect(notice).toContainText('Overview is written into the settings. Generate draws it.');
  await expect(notice, 'what the press wrote is information, not a warning').toHaveClass(/is-info/);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.currentResults().length), 'the press draws nothing').toBe(0);

  await generateAndWaitForResult(page);
  const drawn = await page.evaluate(() => window.__GBDRAW_APP__.currentResults().map((result) => String(result.content)));
  expect(drawn).toHaveLength(1);
  for (const slot of ['density_genes', 'density_repeats', 'gc_content']) {
    expect(drawn[0], `the ${slot} row is drawn`).toMatch(new RegExp(`id="track_slot_[0-9a-f]+_${slot}"`));
  }
  expect(drawn[0], 'no features row').not.toMatch(/id="track_slot_[0-9a-f]+_features"/);
  expect(drawn[0], 'no feature').not.toContain('data-gbdraw-feature-id=');
  expect(drawn[0], 'no labels').not.toMatch(/id="label_(text|leaders)"/);
  expect(drawn[0], 'no GC skew').not.toMatch(/id="track_slot_[0-9a-f]+_gc_skew"/);
  await page.screenshot({ path: test.info().outputPath('overview-generated.png') });

  // Generate is its own History step; under it, the press is one step whose Undo restores every setting.
  const undoButton = page.getByRole('button', { name: 'Undo', exact: true });
  expect(await history(page)).toEqual({ undo: undo + 2, label: 'Generate diagram' });
  await undoButton.click();
  await expect.poll(() => history(page)).toEqual({ undo: undo + 1, label: 'Apply Overview' });
  await undoButton.click();
  await expect.poll(() => history(page).then(({ undo: count }) => count)).toBe(undo);
  expect(await settings(page)).toEqual(before);
});
