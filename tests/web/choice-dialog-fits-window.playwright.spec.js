// OV-4500: a choice dialog stays inside the window. A dialog taller than the
// window used to grow past it with its title and its answers out of reach: the
// Load dialog of a file with many values Load cannot use did, and the app
// seemed frozen while the Load waited for the answer. That dialog now says what
// Load cannot use in plain words and keeps the places in the file under a
// closed Details disclosure; opened, Details makes it taller than a short window.
const { test, expect } = require('@playwright/test');
const { readFileSync } = require('node:fs');
const { gunzipSync, gzipSync } = require('node:zlib');
const { openApp } = require('./helpers/app-lifecycle.cjs');

const FIXTURE = 'tests/fixtures/sessions/HmmtDNA-wrap-5kb.v50-web0145.gbdraw-session.json.gz';

// The fixture with sixteen feature stroke edits with an unreadable color, each
// under a key as long as the Web writes one: Load says so in one line, and its
// Details list the places of eleven, then "and 5 more".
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

// Where the choice prompt's sticky title ends and its sticky answer row (when it has one) starts, against the
// panel's scroll padding, which must cover them so that focus and PageDown stop clear of them.
const stickyRows = (dialog) => dialog.evaluate((panel) => {
  const view = panel.getBoundingClientRect();
  const style = getComputedStyle(panel);
  const [title, row] = ['h2', ':scope > fieldset > div:last-of-type']
    .map((selector) => panel.querySelector(selector)).map((element) => (element && getComputedStyle(element).position === 'sticky' ? element.getBoundingClientRect() : null));
  return {
    titleBottom: title.bottom, rowTop: row ? row.top : view.bottom,
    titleCovers: title.bottom - view.top, rowCovers: row ? view.bottom - row.top : 0,
    paddingTop: parseFloat(style.scrollPaddingTop), paddingBottom: parseFloat(style.scrollPaddingBottom)
  };
});

// Whether the element is drawn whole between the sticky title and the sticky answer row, where nothing covers it.
const clearOfStickyRows = async (dialog, locator) => {
  const rows = await stickyRows(dialog);
  const box = await locator.boundingBox();
  return box.y >= rows.titleBottom - 0.5 && box.y + box.height <= rows.rowTop + 0.5 && await reachable(locator);
};

// The panel's scroll top once the browser's scrolling has stopped: three animation frames in a row without a change.
const settledScrollTop = (dialog) => dialog.evaluate((panel) => new Promise((resolve) => {
  let last = panel.scrollTop;
  let still = 0;
  const frame = () => requestAnimationFrame(() => {
    still = panel.scrollTop === last ? still + 1 : 0;
    last = panel.scrollTop;
    if (still >= 3) resolve(last); else frame();
  });
  frame();
}));

test('a Load dialog with its Details open stays inside a short window and scrolls, with its title and buttons in reach', async ({ page }) => {
  test.setTimeout(300_000);
  await page.setViewportSize({ width: 1280, height: 720 });
  await openApp(page);
  await page.locator('input[accept*=".gbdraw"]').setInputFiles(sessionWithUnusableStrokes());
  const prompt = page.locator('[data-choice-prompt]');
  const dialog = prompt.getByRole('dialog', { name: 'Load this file?' });
  await expect(dialog).toBeVisible({ timeout: 180_000 });
  const items = prompt.locator('#choice-prompt-description > ul:not([data-choice-prompt-lines]) > li');
  await expect(items).toHaveCount(1);
  const details = prompt.locator('[data-choice-prompt-details]');
  const detailLines = details.locator('li');
  await expect(detailLines).toHaveCount(12);
  await expect(detailLines.last()).toHaveText('and 5 more');
  // The panel's last line, below the Details.
  const lastLine = prompt.locator('#choice-prompt-description > p').last();
  await expect(lastLine).toContainText('The file itself is not changed.');
  const title = dialog.getByRole('heading', { name: 'Load this file?' });
  const cancel = dialog.getByRole('button', { name: 'Cancel', exact: true });
  const load = dialog.locator('[data-choice-prompt-action]');
  const scrollTop = () => dialog.evaluate((panel) => panel.scrollTop);
  const scrolls = () => dialog.evaluate((panel) => panel.scrollHeight > panel.clientHeight);

  // At 720 px the dialog with its Details closed fits the window whole, with Cancel focused.
  await expect(cancel).toBeFocused();
  const closed = await dialog.boundingBox();
  expect(closed.y, 'top at 720, Details closed').toBeGreaterThanOrEqual(0);
  expect(closed.y + closed.height, 'bottom at 720, Details closed').toBeLessThanOrEqual(720);
  expect(await scrolls(), 'no scrolling at 720, Details closed').toBe(false);

  // Opened, the Details make the dialog taller than a window 400 or 300 px tall.
  await details.locator('summary').click();
  await expect(details).toHaveJSProperty('open', true);
  for (const height of [400, 300]) {
    await page.setViewportSize({ width: 1280, height });
    await dialog.evaluate((panel) => { panel.scrollTop = 0; });
    // The premise: the dialog's content is taller than the window, so it must scroll inside it.
    expect(await dialog.evaluate((panel) => panel.scrollHeight), `content taller than the window at ${height}`).toBeGreaterThan(height);
    const box = await dialog.boundingBox();
    expect(box.y, `top at ${height}`).toBeGreaterThanOrEqual(0);
    expect(box.y + box.height, `bottom at ${height}`).toBeLessThanOrEqual(height);
    // The whole panel scrolls; its title and its answers stay where a click reaches them.
    expect(await scrolls(), `scrolls at ${height}`).toBe(true);
    for (const [name, locator] of [['title', title], ['Cancel', cancel], ['Load', load]]) {
      expect(await reachable(locator), `${name} in reach at ${height}`).toBe(true);
    }
    // The panel's scroll padding covers the sticky title and answer row.
    const rows = await stickyRows(dialog);
    expect(rows.paddingTop, `scroll padding under the title at ${height}`).toBeGreaterThanOrEqual(rows.titleCovers);
    expect(rows.paddingBottom, `scroll padding over the answers at ${height}`).toBeGreaterThanOrEqual(rows.rowCovers);
    // The keyboard scrolls the panel from the focused Details, and its last line comes out from under the buttons.
    // PageDown skips no text: it scrolls at most the height shown between the title and the answers.
    await page.keyboard.press('PageDown');
    await expect.poll(scrollTop, `PageDown scrolls at ${height}`).toBeGreaterThan(0);
    expect(await settledScrollTop(dialog), `PageDown stays within the text shown at ${height}`)
      .toBeLessThanOrEqual(rows.rowTop - rows.titleBottom);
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


// A choice whose answers say what they do lists them above Cancel, which takes
// the first focus and is the last line of the panel: in a short window it opens
// scrolled to it. Tab moves to the first answer and Shift+Tab back to Cancel,
// each clear of the sticky title.
test('a choice with described answers in a short window opens with Cancel focused in view', async ({ page }) => {
  test.setTimeout(180_000);
  await openApp(page);
  await page.setViewportSize({ width: 1280, height: 300 });
  await page.evaluate(() => {
    const sentence = 'Each answer below changes the drawing in its own way, and this question explains how at length. ';
    Object.assign(window.__GBDRAW_APP__.choicePrompt, {
      title: 'Choose how to go on', description: sentence.repeat(6), lines: [], items: [], breakPaths: [], note: '',
      actions: [1, 2, 3].map((n) => ({ id: `answer-${n}`, label: `Answer ${n}`, detail: `What answer ${n} does, in one line.`, tone: 'secondary' })),
      cancelLabel: 'Cancel', field: null, show: true
    });
  });
  const dialog = page.getByRole('dialog', { name: 'Choose how to go on' });
  await expect(dialog).toBeVisible();
  expect(await dialog.evaluate((panel) => panel.scrollHeight > panel.clientHeight), 'scrolls').toBe(true);
  const cancel = dialog.getByRole('button', { name: 'Cancel', exact: true });
  await expect(cancel).toBeFocused();
  expect(await clearOfStickyRows(dialog, cancel), 'Cancel in view when the dialog opens').toBe(true);
  const rows = await stickyRows(dialog);
  expect(rows.paddingTop, 'scroll padding under the title').toBeGreaterThanOrEqual(rows.titleCovers);
  const first = dialog.locator('[data-choice-prompt-action="answer-1"]');
  await page.keyboard.press('Tab');
  await expect(first).toBeFocused();
  await settledScrollTop(dialog);
  expect(await clearOfStickyRows(dialog, first), 'Tab: the first answer clear of the title').toBe(true);
  await page.keyboard.press('Shift+Tab');
  await expect(cancel).toBeFocused();
  await settledScrollTop(dialog);
  expect(await clearOfStickyRows(dialog, cancel), 'Shift+Tab: Cancel in view').toBe(true);
  await page.keyboard.press('Escape');
  await expect(dialog).toHaveCount(0);
});

// A question with a text field (Rename Session) in a window about 200 px tall
// (400 % zoom of an 800 px window): the field takes the first focus between the
// sticky title and the sticky OK and Cancel row, not under them.
test('a text question in a 200 px tall window shows its focused field clear of the title and the buttons', async ({ page }) => {
  test.setTimeout(180_000);
  await openApp(page);
  await page.setViewportSize({ width: 1280, height: 200 });
  await page.evaluate(() => { void window.__GBDRAW_APP__.editSessionTitle(); });
  const dialog = page.getByRole('dialog', { name: 'Rename Session' });
  await expect(dialog).toBeVisible();
  const field = dialog.getByRole('textbox', { name: 'Session title' });
  await expect(field).toBeFocused();
  const rows = await stickyRows(dialog);
  expect(rows.paddingTop, 'scroll padding under the title').toBeGreaterThanOrEqual(rows.titleCovers);
  expect(rows.paddingBottom, 'scroll padding over the buttons').toBeGreaterThanOrEqual(rows.rowCovers);
  expect(await clearOfStickyRows(dialog, field), 'the field clear of the title and the buttons').toBe(true);
  await page.keyboard.press('Escape');
  await expect(dialog).toHaveCount(0);
});

// What `ask` (createChoicePrompt) does to the app's question: a new question, with its own id, in place of the open
// one, in one tick. The page exposes the question's state, not `ask`.
const askInPage = (page, request) => page.evaluate((fields) => {
  const prompt = window.__GBDRAW_APP__.choicePrompt;
  Object.assign(prompt, {
    description: '', lines: [], items: [], breakPaths: [], note: '', details: [], cancelLabel: 'Cancel', field: null,
    ...fields, id: prompt.id + 1, show: true
  });
}, request);

// Whether the panel's scroll padding equals the heights the sticky title and answer row cover (OV-4500, round 3):
// a title or a row that wraps covers more than one line, and the padding follows it.
const paddingFollowsStickyRows = async (dialog) => {
  const rows = await stickyRows(dialog);
  return Math.abs(rows.paddingTop - rows.titleCovers) < 0.5 && Math.abs(rows.paddingBottom - (rows.rowCovers || 24)) < 0.5;
};

// A question whose title and answer row both wrap at the panel's full width (a long title, three long answers
// without details): the scroll padding follows the rows' heights at open and after the window narrows, so PageDown
// skips no line and the focused Cancel stays in reach. It follows them too when a later question replaces this one
// with answers that form a list, and when another one brings the row back under the same title.
test('a question whose title and answer row wrap keeps the focus and PageDown clear of them', async ({ page }) => {
  test.setTimeout(180_000);
  await openApp(page);
  await page.setViewportSize({ width: 1280, height: 300 });
  await page.evaluate(() => {
    const sentence = 'Each answer below changes the drawing in its own way, and this question explains how at length. ';
    Object.assign(window.__GBDRAW_APP__.choicePrompt, {
      title: 'Remove the feature density track and turn off the rows that extend to it?',
      description: sentence.repeat(6), lines: [], items: [], breakPaths: [], note: '',
      actions: ['Load with the fonts this browser has', 'Choose a font file to load', 'Use a font installed here']
        .map((label, n) => ({ id: `answer-${n + 1}`, label, tone: 'secondary' })),
      cancelLabel: 'Cancel', field: null, show: true
    });
  });
  const dialog = page.locator('[data-choice-prompt] [role="dialog"]');
  await expect(dialog).toBeVisible();
  const cancel = dialog.getByRole('button', { name: 'Cancel', exact: true });
  await expect(cancel).toBeFocused();
  const scrollTop = () => dialog.evaluate((panel) => panel.scrollTop);
  for (const width of [1280, 400]) {
    await page.setViewportSize({ width, height: 300 });
    const lines = width === 1280 ? 2 : 3;
    await expect.poll(async () => (await stickyRows(dialog)).titleCovers, `the title wraps at ${width}`).toBeGreaterThan(24 + 24 * lines - 6);
    expect((await stickyRows(dialog)).rowCovers, `the answer row wraps at ${width}`).toBeGreaterThan(80);
    await expect.poll(() => paddingFollowsStickyRows(dialog), `scroll padding follows the sticky rows at ${width}`).toBe(true);
    expect(await reachable(cancel), `the focused Cancel in reach at ${width}`).toBe(true);
    await page.keyboard.press('Home');
    expect(await settledScrollTop(dialog), `back at the top at ${width}`).toBe(0);
    const rows = await stickyRows(dialog);
    await page.keyboard.press('PageDown');
    await expect.poll(scrollTop, `PageDown scrolls at ${width}`).toBeGreaterThan(0);
    expect(await settledScrollTop(dialog), `PageDown skips no line at ${width}`).toBeLessThanOrEqual(rows.rowTop - rows.titleBottom);
  }
  // A later question in place of this one: a one-line title and answers that form a list, with no sticky row.
  await askInPage(page, {
    title: 'Choose', description: 'One line.',
    actions: [1, 2].map((n) => ({ id: `answer-${n}`, label: `Answer ${n}`, detail: 'What it does.', tone: 'secondary' }))
  });
  await expect(dialog.locator('[data-choice-prompt-options]')).toBeVisible();
  await expect.poll(() => paddingFollowsStickyRows(dialog), 'scroll padding follows the new question').toBe(true);
  await expect(dialog.getByRole('button', { name: 'Cancel', exact: true }), 'the new question takes the focus').toBeFocused();
  // Another one with the same title and plain answers: the sticky row is back, and no row that was there changes size.
  await askInPage(page, {
    title: 'Choose', description: 'One line.',
    actions: [1, 2].map((n) => ({ id: `answer-${n}`, label: `Answer ${n}`, tone: 'secondary' }))
  });
  await expect(dialog.locator('[data-choice-prompt-options]')).toHaveCount(0);
  expect((await stickyRows(dialog)).rowCovers, 'the sticky answer row is back').toBeGreaterThan(0);
  await expect.poll(() => paddingFollowsStickyRows(dialog), 'scroll padding follows the answer row that came back').toBe(true);
  await expect(dialog.getByRole('button', { name: 'Cancel', exact: true }), 'the new question takes the focus').toBeFocused();
  await page.keyboard.press('Escape');
  await expect(dialog).toHaveCount(0);
});

// In a window 320 px wide (400 % zoom of a 1280 px window) the title wraps; Tab from Cancel to the first answer
// stops below the whole title.
test('a narrow window wraps the title, and Tab stops on the first answer clear of it', async ({ page }) => {
  test.setTimeout(180_000);
  await openApp(page);
  await page.setViewportSize({ width: 320, height: 200 });
  await page.evaluate(() => {
    Object.assign(window.__GBDRAW_APP__.choicePrompt, {
      title: 'Every set you could add already has a row',
      description: 'Each answer below changes the drawing in its own way.', lines: [], items: [], breakPaths: [], note: '',
      actions: [1, 2, 3].map((n) => ({ id: `answer-${n}`, label: `Answer ${n}`, detail: 'What it does.', tone: 'secondary' })),
      cancelLabel: 'Cancel', field: null, show: true
    });
  });
  const dialog = page.locator('[data-choice-prompt] [role="dialog"]');
  await expect(dialog).toBeVisible();
  expect((await stickyRows(dialog)).titleCovers, 'the title wraps').toBeGreaterThan(66);
  expect(await paddingFollowsStickyRows(dialog), 'scroll padding follows the title').toBe(true);
  const cancel = dialog.getByRole('button', { name: 'Cancel', exact: true });
  await expect(cancel).toBeFocused();
  expect(await clearOfStickyRows(dialog, cancel), 'Cancel in view when the dialog opens').toBe(true);
  const first = dialog.locator('[data-choice-prompt-action="answer-1"]');
  await page.keyboard.press('Tab');
  await expect(first).toBeFocused();
  await settledScrollTop(dialog);
  expect(await clearOfStickyRows(dialog, first), 'Tab: the first answer clear of the title').toBe(true);
  await page.keyboard.press('Escape');
  await expect(dialog).toHaveCount(0);
});

// OV-4503: a question that replaces an open one shows as a newly opened dialog, also when its answers take another
// form (a list of described answers, or a text field, instead of the button row): its first target takes the focus,
// Tab and Escape work in it, and when it closes the focus returns to the control focused before the first question.
test('a question that replaces an open one takes the first focus, and Escape returns it to the opener', async ({ page }) => {
  test.setTimeout(180_000);
  await openApp(page);
  const opener = page.locator('button.app-session-button');
  const dialog = page.locator('[data-choice-prompt] [role="dialog"]');
  const plain = { title: 'Keep the edits?', actions: [{ id: 'keep', label: 'Keep', tone: 'primary' }] };
  await opener.focus();
  await askInPage(page, plain);
  await expect(dialog.getByRole('button', { name: 'Cancel', exact: true })).toBeFocused();
  await askInPage(page, {
    title: 'Choose how to go on',
    actions: [1, 2].map((n) => ({ id: `answer-${n}`, label: `Answer ${n}`, detail: 'What it does.', tone: 'secondary' }))
  });
  await expect(dialog.locator('[data-choice-prompt-options]')).toBeVisible();
  await expect(dialog.locator('[data-choice-prompt-options] .choice-cancel'), 'the list\'s Cancel takes the focus').toBeFocused();
  await page.keyboard.press('Tab');
  await expect(dialog.locator('[data-choice-prompt-action="answer-1"]'), 'Tab stays in the dialog').toBeFocused();
  await page.keyboard.press('Escape');
  await expect(dialog).toHaveCount(0);
  await expect(opener, 'the focus returns to the opener').toBeFocused();
  // Rename Session asks for text (askText) while a question is open: its field takes the focus with its text selected.
  await page.evaluate(() => { window.__GBDRAW_APP__.sessionTitle = 'replaced-question'; });
  await askInPage(page, plain);
  await expect(dialog.getByRole('button', { name: 'Cancel', exact: true })).toBeFocused();
  await page.evaluate(() => { void window.__GBDRAW_APP__.editSessionTitle(); });
  const field = dialog.getByRole('textbox', { name: 'Session title' });
  await expect(field, 'the field takes the focus').toBeFocused();
  expect(await field.evaluate((input) => input.value.length > 0 && input.selectionStart === 0 && input.selectionEnd === input.value.length),
    'the field\'s text is selected').toBe(true);
  await page.keyboard.press('Escape');
  await expect(dialog).toHaveCount(0);
  await expect(opener, 'the focus returns to the opener').toBeFocused();
});
