// OV-4500: a choice dialog stays inside the window. The Load dialog of a file
// with many values Load cannot use lists twelve lines of long paths; it used
// to grow past the window with its title and its Load and Cancel buttons out
// of reach, so the app seemed frozen while the Load waited for the answer.
const { test, expect } = require('@playwright/test');
const { readFileSync } = require('node:fs');
const { gunzipSync, gzipSync } = require('node:zlib');
const { openApp } = require('./helpers/app-lifecycle.cjs');

const FIXTURE = 'tests/fixtures/sessions/HmmtDNA-wrap-5kb.v50-web0145.gbdraw-session.json.gz';

// The fixture with sixteen feature stroke edits whose color is no color, each
// under a key as long as the Web writes one: Load lists eleven, then "and 5 more".
const sessionWithUnusableStrokes = () => {
  const session = JSON.parse(gunzipSync(readFileSync(FIXTURE)).toString('utf8'));
  const overrides = {};
  for (let index = 0; index < 16; index += 1) {
    const key = `linear-seq-00000000-0000-4000-8000-${String(index).padStart(12, '0')}\u0000f${String(index).padStart(8, '0')}`;
    overrides[key] = { strokeColor: 'not-a-color', strokeWidth: 1 };
  }
  session.modes.linear.editorState.featureStrokes = { overrides };
  return {
    name: 'unusable-strokes.gbdraw-session.json.gz',
    mimeType: 'application/gzip',
    buffer: gzipSync(Buffer.from(JSON.stringify(session), 'utf8'))
  };
};

// Whether the element is drawn inside the window and is what a click there reaches, without scrolling.
const reachable = (locator) => locator.evaluate((element) => {
  const box = element.getBoundingClientRect();
  const hit = document.elementFromPoint(box.left + box.width / 2, box.top + box.height / 2);
  return box.top >= 0 && box.bottom <= window.innerHeight && Boolean(hit) && (hit === element || element.contains(hit));
});

test('a Load dialog with many long lines stays inside the window, with its title and buttons in reach', async ({ page }) => {
  test.setTimeout(300_000);
  await page.setViewportSize({ width: 1280, height: 720 });
  await openApp(page);
  await page.locator('input[accept*=".gbdraw"]').setInputFiles(sessionWithUnusableStrokes());
  const prompt = page.locator('[data-choice-prompt]');
  const dialog = prompt.getByRole('dialog', { name: 'Load this file?' });
  await expect(dialog).toBeVisible({ timeout: 180_000 });
  await expect(prompt.locator('li')).toHaveCount(12);
  await expect(prompt.locator('li').last()).toHaveText('and 5 more');

  const box = await dialog.boundingBox();
  expect(box.y).toBeGreaterThanOrEqual(0);
  expect(box.y + box.height).toBeLessThanOrEqual(720);
  const title = dialog.getByRole('heading', { name: 'Load this file?' });
  const cancel = dialog.getByRole('button', { name: 'Cancel', exact: true });
  const load = dialog.locator('[data-choice-prompt-action]');
  for (const [name, locator] of [['title', title], ['Cancel', cancel], ['Load', load]]) {
    expect(await reachable(locator), `${name} in reach`).toBe(true);
  }
  // The listed lines scroll on their own, below the title and above the buttons.
  expect(await page.locator('#choice-prompt-description').evaluate((element) => element.scrollHeight > element.clientHeight)).toBe(true);

  // A window too short for even that: the dialog still fits, and scrolls to its buttons.
  await page.setViewportSize({ width: 1280, height: 300 });
  const shortBox = await dialog.boundingBox();
  expect(shortBox.y).toBeGreaterThanOrEqual(0);
  expect(shortBox.y + shortBox.height).toBeLessThanOrEqual(300);
  await load.scrollIntoViewIfNeeded();
  expect(await reachable(load), 'Load in reach after scrolling the dialog').toBe(true);
  expect(await reachable(cancel), 'Cancel in reach after scrolling the dialog').toBe(true);

  await page.setViewportSize({ width: 1280, height: 720 });
  await load.click();
  await expect(prompt).toHaveCount(0);
  await page.waitForFunction(() => !window.__GBDRAW_APP__.sessionImportPending, null, { timeout: 180_000 });
  await expect(page.locator('[data-app-notice]')).toContainText('Session loaded');
});
