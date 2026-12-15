// OV-4500: a choice dialog stays inside the window. The Load dialog of a file
// with many values Load cannot use lists twelve lines of long paths; it used
// to grow past the window with its title and its Load and Cancel buttons out
// of reach, so the app seemed frozen while the Load waited for the answer.
const { test, expect } = require('@playwright/test');
const { readFileSync } = require('node:fs');
const { gunzipSync, gzipSync } = require('node:zlib');
const { openApp } = require('./helpers/app-lifecycle.cjs');

const FIXTURE = 'tests/fixtures/sessions/HmmtDNA-wrap-5kb.v50-web0145.gbdraw-session.json.gz';

// The fixture with sixteen feature stroke edits with an unreadable color, each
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

// Whether the element is drawn inside the window and is what a click at its center reaches.
const reachable = (locator) => locator.evaluate((element) => {
  const box = element.getBoundingClientRect();
  const hit = document.elementFromPoint(box.left + box.width / 2, box.top + box.height / 2);
  return box.top >= 0 && box.bottom <= window.innerHeight && Boolean(hit) && (hit === element || element.contains(hit));
});

test('a Load dialog with many long lines stays inside the window and scrolls, with its title and buttons in reach', async ({ page }) => {
  test.setTimeout(300_000);
  await page.setViewportSize({ width: 1280, height: 720 });
  await openApp(page);
  await page.locator('input[accept*=".gbdraw"]').setInputFiles(sessionWithUnusableStrokes());
  const prompt = page.locator('[data-choice-prompt]');
  const dialog = prompt.getByRole('dialog', { name: 'Load this file?' });
  await expect(dialog).toBeVisible({ timeout: 180_000 });
  await expect(prompt.locator('li')).toHaveCount(12);
  const lastLine = prompt.locator('li').last();
  await expect(lastLine).toHaveText('and 5 more');
  const title = dialog.getByRole('heading', { name: 'Load this file?' });
  const cancel = dialog.getByRole('button', { name: 'Cancel', exact: true });
  const load = dialog.locator('[data-choice-prompt-action]');
  const scrollTop = () => dialog.evaluate((panel) => panel.scrollTop);

  for (const height of [720, 300]) {
    await page.setViewportSize({ width: 1280, height });
    await dialog.evaluate((panel) => { panel.scrollTop = 0; });
    const box = await dialog.boundingBox();
    expect(box.y, `top at ${height}`).toBeGreaterThanOrEqual(0);
    expect(box.y + box.height, `bottom at ${height}`).toBeLessThanOrEqual(height);
    // The whole panel scrolls; its title and its answers stay where a click reaches them.
    expect(await dialog.evaluate((panel) => panel.scrollHeight > panel.clientHeight), `scrolls at ${height}`).toBe(true);
    for (const [name, locator] of [['title', title], ['Cancel', cancel], ['Load', load]]) {
      expect(await reachable(locator), `${name} in reach at ${height}`).toBe(true);
    }
    // The keyboard scrolls it from the focused button, and its last line comes out from under the buttons.
    await expect(cancel).toBeFocused();
    await page.keyboard.press('PageDown');
    await expect.poll(scrollTop, `PageDown scrolls at ${height}`).toBeGreaterThan(0);
    await page.keyboard.press('End');
    await expect.poll(() => reachable(lastLine), `last line in reach at ${height}`).toBe(true);
    for (const [name, locator] of [['title', title], ['Cancel', cancel], ['Load', load]]) {
      expect(await reachable(locator), `${name} in reach after scrolling at ${height}`).toBe(true);
    }
  }

  await page.setViewportSize({ width: 1280, height: 720 });
  await load.click();
  await expect(prompt).toHaveCount(0);
  await page.waitForFunction(() => !window.__GBDRAW_APP__.sessionImportPending, null, { timeout: 180_000 });
  await expect(page.locator('[data-app-notice]')).toContainText('Session loaded');
});
