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

// The choice prompt's answer row (the row of buttons, or the Cancel under a list of described answers, OV-4698)
// sticks to the panel's bottom while it covers at most half of the panel (OV-4500); its title does not stick
// (OV-4504). Where the panel starts, where its sticky answer row (when it has one) starts, the title's height, and
// the panel's scroll padding, whose bottom must equal the row so that PageDown and focus stop clear of it (a focused
// control taller than the space shows its start, OV-4698).
const answerRow = (dialog) => dialog.evaluate((panel) => {
  const view = panel.getBoundingClientRect();
  const style = getComputedStyle(panel);
  const element = panel.querySelector(':scope > fieldset > div:last-of-type');
  const row = element && getComputedStyle(element).position === 'sticky' ? element.getBoundingClientRect() : null;
  return {
    viewTop: view.top, rowTop: row ? row.top : view.bottom, rowHeight: row ? row.height : 0,
    titleHeight: panel.querySelector('h2').getBoundingClientRect().height,
    paddingTop: parseFloat(style.scrollPaddingTop), paddingBottom: parseFloat(style.scrollPaddingBottom)
  };
});

// Whether the element is drawn whole in the panel above the sticky answer row, where nothing covers it.
const clearOfAnswerRow = async (dialog, locator) => {
  const rows = await answerRow(dialog);
  const box = await locator.boundingBox();
  return box.y >= rows.viewTop - 0.5 && box.y + box.height <= rows.rowTop + 0.5 && await reachable(locator);
};

// Whether the panel's scroll padding is its own 24 px at the top and the height of the sticky answer row at the
// bottom (24 px without one): a row that wraps covers more than one line, and the padding follows it. (The row's
// height, not what it covers: at the end of a text of fractional height the row may sit up to a pixel higher.)
const paddingFollowsAnswerRow = async (dialog) => {
  const rows = await answerRow(dialog);
  return Math.abs(rows.paddingTop - 24) < 0.5 && Math.abs(rows.paddingBottom - (rows.rowHeight || 24)) < 0.5;
};

// Whether the title scrolls with the text (OV-4504): it does not stick, and scrolled to the end, its place in the
// panel has moved by the whole scroll. The panel's scroll is put back after.
const titleScrollsWithText = (dialog) => dialog.evaluate((panel) => {
  const title = panel.querySelector('h2');
  const at = () => title.getBoundingClientRect().top - panel.getBoundingClientRect().top;
  const before = panel.scrollTop;
  panel.scrollTop = 0;
  const top = at();
  panel.scrollTop = panel.scrollHeight;
  const scrolled = panel.scrollTop;
  const moved = top - at();
  panel.scrollTop = before;
  return getComputedStyle(title).position === 'static' && scrolled > 0 && Math.abs(moved - scrolled) < 0.5;
});

// The answer row's form, which its height gives (OV-4504): while the row covers at most half the panel's height it
// sticks, and the panel's bottom scroll padding is its height; past that it scrolls with the text and the padding is
// the panel's own 24 px. `follows` says whether the row has the form its measured height gives.
const answerRowForm = (dialog) => dialog.evaluate((panel) => {
  const row = panel.querySelector('[data-dialog-sticky]');
  const height = row.getBoundingClientRect().height;
  const sticks = getComputedStyle(row).position === 'sticky';
  const padding = parseFloat(getComputedStyle(panel).scrollPaddingBottom);
  const half = panel.clientHeight / 2;
  return { sticks, height, half, padding, follows: sticks === (height <= half) && Math.abs(padding - (sticks ? height : 24)) < 0.5 };
});

// Every line of the title and the text, and every button, can be shown: scrolled to the panel's top scroll padding
// (or as far as the panel scrolls), each is drawn whole inside the panel and above the answer row when that sticks,
// and is what a click on it reaches. Returns the lines and buttons that cannot be shown; the scroll is put back after.
const unshown = (dialog) => dialog.evaluate((panel) => {
  const row = panel.querySelector(':scope > fieldset > div:last-of-type');
  const before = panel.scrollTop;
  const view = panel.getBoundingClientRect();
  const offset = (box) => box.top - view.top + panel.scrollTop;
  const targets = [];
  for (const block of [panel.querySelector('h2'), panel.querySelector('#choice-prompt-description')]) {
    const walker = document.createTreeWalker(block, NodeFilter.SHOW_TEXT);
    for (let text = walker.nextNode(); text; text = walker.nextNode()) {
      const range = document.createRange();
      range.selectNodeContents(text);
      for (const box of range.getClientRects()) {
        if (box.width > 0 && !targets.some((line) => line.element === text.parentElement && Math.abs(line.top - offset(box)) < 1)) {
          targets.push({ name: `line "${text.textContent.trim().slice(0, 24)}"`, element: text.parentElement, top: offset(box), height: box.height, x: box.left + box.width / 2 });
        }
      }
    }
  }
  for (const button of row.querySelectorAll('button')) {
    const box = button.getBoundingClientRect();
    targets.push({ name: `button "${button.textContent.trim()}"`, element: button, top: offset(box), height: box.height, x: box.left + box.width / 2 });
  }
  const failed = targets.filter(({ element, top, height, x }) => {
    panel.scrollTop = top - parseFloat(getComputedStyle(panel).scrollPaddingTop);
    const shown = view.top + top - panel.scrollTop;
    const stuck = getComputedStyle(row).position === 'sticky' && !row.contains(element);
    const bottom = stuck ? row.getBoundingClientRect().top : view.bottom;
    const hit = document.elementFromPoint(x, shown + height / 2);
    return !(shown >= view.top - 0.5 && shown + height <= bottom + 0.5 && Boolean(hit) && element.contains(hit));
  }).map(({ name }) => name);
  panel.scrollTop = before;
  return { count: targets.length, failed };
});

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

test('a Load dialog with its Details open stays inside a short window and scrolls, with its buttons in reach', async ({ page }) => {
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
  // The note comes before the Details, so that the places for a bug report, opened, are the panel's last lines.
  const note = prompt.locator('#choice-prompt-description > p').last();
  await expect(note).toContainText('The file itself is not changed.');
  const lastLine = detailLines.last();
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
  // At 720 px the opened Details run below the answer row, and the note above them stays in view, clear of it.
  expect(await clearOfAnswerRow(dialog, note), 'note in view at 720, Details open').toBe(true);
  for (const height of [400, 300]) {
    await page.setViewportSize({ width: 1280, height });
    await dialog.evaluate((panel) => { panel.scrollTop = 0; });
    // The premise: the dialog's content is taller than the window, so it must scroll inside it.
    expect(await dialog.evaluate((panel) => panel.scrollHeight), `content taller than the window at ${height}`).toBeGreaterThan(height);
    const box = await dialog.boundingBox();
    expect(box.y, `top at ${height}`).toBeGreaterThanOrEqual(0);
    expect(box.y + box.height, `bottom at ${height}`).toBeLessThanOrEqual(height);
    // The whole panel scrolls; at its top the title shows, and its answers stay where a click reaches them.
    expect(await scrolls(), `scrolls at ${height}`).toBe(true);
    for (const [name, locator] of [['title', title], ['Cancel', cancel], ['Load', load]]) {
      expect(await reachable(locator), `${name} in reach at ${height}`).toBe(true);
    }
    // The Details list scrolls with the panel, in no box of its own (OV-4642).
    expect(await details.locator('ul').evaluate((list) => list.scrollHeight > list.clientHeight), `one scroll at ${height}`).toBe(false);
    // The title scrolls with the text; the panel's bottom scroll padding is the sticky answer row.
    expect(await titleScrollsWithText(dialog), `the title scrolls with the text at ${height}`).toBe(true);
    expect(await paddingFollowsAnswerRow(dialog), `scroll padding over the answers at ${height}`).toBe(true);
    // Its row of two buttons covers less than half the panel, so it sticks.
    expect(await answerRowForm(dialog), `the answer row sticks at ${height}`).toMatchObject({ sticks: true, follows: true });
    const rows = await answerRow(dialog);
    // The keyboard scrolls the panel from the focused Details, and its last line comes out from under the buttons.
    // PageDown skips no text: it scrolls at most the height shown above the answers.
    await page.keyboard.press('PageDown');
    await expect.poll(scrollTop, `PageDown scrolls at ${height}`).toBeGreaterThan(0);
    expect(await settledScrollTop(dialog), `PageDown stays within the text shown at ${height}`)
      .toBeLessThanOrEqual(rows.rowTop - rows.viewTop);
    await page.keyboard.press('End');
    await expect.poll(() => reachable(lastLine), `last line in reach at ${height}`).toBe(true);
    for (const [name, locator] of [['Cancel', cancel], ['Load', load]]) {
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
// the first focus and is the answer row of this form: in a short window the row
// sticks, and the dialog opens at its top with its title and the focused Cancel
// in view; the title scrolls with the text. Tab moves to the first answer and
// Shift+Tab back to Cancel, each in view.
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
  expect(await answerRowForm(dialog), 'the Cancel row sticks').toMatchObject({ sticks: true, follows: true });
  expect(await settledScrollTop(dialog), 'the dialog opens at its top, with its title in view').toBe(0);
  expect(await reachable(cancel), 'Cancel in view when the dialog opens').toBe(true);
  expect(await paddingFollowsAnswerRow(dialog), 'the scroll padding follows the Cancel row').toBe(true);
  expect(await titleScrollsWithText(dialog), 'the title scrolls with the text').toBe(true);
  const first = dialog.locator('[data-choice-prompt-action="answer-1"]');
  await page.keyboard.press('Tab');
  await expect(first).toBeFocused();
  await settledScrollTop(dialog);
  expect(await clearOfAnswerRow(dialog, first), 'Tab: the first answer in view').toBe(true);
  await page.keyboard.press('Shift+Tab');
  await expect(cancel).toBeFocused();
  await settledScrollTop(dialog);
  expect(await reachable(cancel), 'Shift+Tab: Cancel in view').toBe(true);
  await page.keyboard.press('Escape');
  await expect(dialog).toHaveCount(0);
});

// A question with a text field (Rename Session) in a window about 200 px tall
// (400 % zoom of an 800 px window): the field takes the first focus above the
// sticky OK and Cancel row, not under it; the title scrolls with the text.
test('a text question in a 200 px tall window shows its focused field clear of the buttons', async ({ page }) => {
  test.setTimeout(180_000);
  await openApp(page);
  await page.setViewportSize({ width: 1280, height: 200 });
  await page.evaluate(() => { void window.__GBDRAW_APP__.editSessionTitle(); });
  const dialog = page.getByRole('dialog', { name: 'Rename Session' });
  await expect(dialog).toBeVisible();
  const field = dialog.getByRole('textbox', { name: 'Session title' });
  await expect(field).toBeFocused();
  expect(await answerRowForm(dialog), 'the buttons, under half the panel, stick').toMatchObject({ sticks: true, follows: true });
  expect(await paddingFollowsAnswerRow(dialog), 'scroll padding over the buttons').toBe(true);
  expect(await titleScrollsWithText(dialog), 'the title scrolls with the text').toBe(true);
  expect(await clearOfAnswerRow(dialog, field), 'the field clear of the buttons').toBe(true);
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

// A question whose title and answer row both wrap at the panel's full width (a long title, three long answers
// without details): the title scrolls with the text. The row's form follows its height at open and after the window
// narrows: under half the panel it sticks and the bottom scroll padding is its height; narrowed, it wraps past half
// and scrolls with the text, and the padding is the panel's own. PageDown skips no line and the focused Cancel stays
// in reach. The form follows too when a later question replaces this one with answers that form a list, and when
// another one brings the row back.
test('a question whose title and answer row wrap keeps the focus and PageDown clear of the row', async ({ page }) => {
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
  const STICKS_AT = { 1280: true, 400: false };
  for (const width of [1280, 400]) {
    await page.setViewportSize({ width, height: 300 });
    const lines = width === 1280 ? 2 : 3;
    await expect.poll(async () => (await answerRow(dialog)).titleHeight, `the title wraps at ${width}`).toBeGreaterThan(24 * lines - 6);
    expect((await answerRowForm(dialog)).height, `the answer row wraps at ${width}`).toBeGreaterThan(80);
    await expect.poll(() => answerRowForm(dialog), `the answer row's form follows its height at ${width}`)
      .toMatchObject({ sticks: STICKS_AT[width], follows: true });
    await expect.poll(() => paddingFollowsAnswerRow(dialog), `scroll padding follows the answer row at ${width}`).toBe(true);
    expect(await titleScrollsWithText(dialog), `the title scrolls with the text at ${width}`).toBe(true);
    expect(await reachable(cancel), `the focused Cancel in reach at ${width}`).toBe(true);
    await page.keyboard.press('Home');
    expect(await settledScrollTop(dialog), `back at the top at ${width}`).toBe(0);
    const rows = await answerRow(dialog);
    await page.keyboard.press('PageDown');
    await expect.poll(scrollTop, `PageDown scrolls at ${width}`).toBeGreaterThan(0);
    expect(await settledScrollTop(dialog), `PageDown skips no line at ${width}`).toBeLessThanOrEqual(rows.rowTop - rows.viewTop);
  }
  // A later question in place of this one: a one-line title and answers that form a list, whose answer row is its Cancel.
  await askInPage(page, {
    title: 'Choose', description: 'One line.',
    actions: [1, 2].map((n) => ({ id: `answer-${n}`, label: `Answer ${n}`, detail: 'What it does.', tone: 'secondary' }))
  });
  await expect(dialog.locator('[data-choice-prompt-options]')).toBeVisible();
  await expect.poll(() => paddingFollowsAnswerRow(dialog), 'scroll padding follows the new question').toBe(true);
  expect(await answerRowForm(dialog), 'the list\'s Cancel row has the form its height gives').toMatchObject({ follows: true });
  await expect(dialog.getByRole('button', { name: 'Cancel', exact: true }), 'the new question takes the focus').toBeFocused();
  // Another one with the same title and plain answers: the sticky row is back, and no row that was there changes size.
  await askInPage(page, {
    title: 'Choose', description: 'One line.',
    actions: [1, 2].map((n) => ({ id: `answer-${n}`, label: `Answer ${n}`, tone: 'secondary' }))
  });
  await expect(dialog.locator('[data-choice-prompt-options]')).toHaveCount(0);
  expect(await answerRowForm(dialog), 'the sticky answer row is back').toMatchObject({ sticks: true, follows: true });
  await expect.poll(() => paddingFollowsAnswerRow(dialog), 'scroll padding follows the answer row that came back').toBe(true);
  await expect(dialog.getByRole('button', { name: 'Cancel', exact: true }), 'the new question takes the focus').toBeFocused();
  await page.keyboard.press('Escape');
  await expect(dialog).toHaveCount(0);
});

// In a window 320 px wide (400 % zoom of a 1280 px window) the title wraps; the dialog opens at its top with the
// focused Cancel in view in its answer row, and Tab from Cancel to the first answer stops with it in view.
test('a narrow window wraps the title, and Tab stops on the first answer in view', async ({ page }) => {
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
  expect((await answerRow(dialog)).titleHeight, 'the title wraps').toBeGreaterThan(42);
  expect(await paddingFollowsAnswerRow(dialog), 'the scroll padding follows the answer row').toBe(true);
  const cancel = dialog.getByRole('button', { name: 'Cancel', exact: true });
  await expect(cancel).toBeFocused();
  expect(await settledScrollTop(dialog), 'the dialog opens at its top').toBe(0);
  expect(await reachable(cancel), 'Cancel in view when the dialog opens').toBe(true);
  const first = dialog.locator('[data-choice-prompt-action="answer-1"]');
  await page.keyboard.press('Tab');
  await expect(first).toBeFocused();
  await settledScrollTop(dialog);
  expect(await clearOfAnswerRow(dialog, first), 'Tab: the first answer in view').toBe(true);
  // OV-4698: an answer taller than the space above the Cancel row takes the focus with its start in view.
  await askInPage(page, {
    title: 'Every annotation set already has a row',
    description: 'Row 1 (annotations-1) draws Inverted repeats. Choose what the new Annotations row draws.',
    actions: [
      { id: 'again', label: 'Draw Inverted repeats again', detail: 'A second row draws Inverted repeats; the figure shows it twice.', icon: 'ph-copy' },
      { id: 'unset', label: 'Add a row without a set', detail: 'Choose the set later in the new row.', icon: 'ph-plus' }
    ]
  });
  await expect(cancel).toBeFocused();
  const tall = dialog.locator('[data-choice-prompt-action="again"]');
  await page.keyboard.press('Tab');
  await expect(tall).toBeFocused();
  await settledScrollTop(dialog);
  const space = await answerRow(dialog);
  const tallBox = await tall.boundingBox();
  expect(await answerRowForm(dialog), 'the Cancel row sticks').toMatchObject({ sticks: true });
  expect(tallBox.height, 'the answer is taller than the space above the Cancel row')
    .toBeGreaterThan(space.rowTop - space.viewTop - space.paddingTop);
  expect(tallBox.y, 'Tab: the tall answer\'s start in view').toBeGreaterThanOrEqual(space.viewTop + space.paddingTop - 0.5);
  expect(tallBox.y, 'Tab: the tall answer\'s start above the Cancel row').toBeLessThan(space.rowTop);
  await page.keyboard.press('Escape');
  await expect(dialog).toHaveCount(0);
});

// OV-4504: in a window 320 px wide and 200 px tall (400 % zoom), a question with a two-line title and four buttons
// (Cancel and three answers, which wrap to two lines) used to stick both its title and its answer row, and the two
// covered the whole panel: no line of its text could be shown. The title scrolls with the text, and so does the row,
// whose two lines cover more than half the panel: each line of the title and the text, and each button, can be shown.
test('a two-line question in a 320 by 200 window can show every line of its text and every button', async ({ page }) => {
  test.setTimeout(180_000);
  await openApp(page);
  await page.setViewportSize({ width: 320, height: 200 });
  await askInPage(page, {
    title: 'Every set you could add already has a row',
    description: 'Each answer below changes the drawing in its own way.',
    actions: [1, 2, 3].map((n) => ({ id: `answer-${n}`, label: `Answer ${n}`, tone: 'secondary' }))
  });
  const dialog = page.locator('[data-choice-prompt] [role="dialog"]');
  await expect(dialog).toBeVisible();
  const cancel = dialog.getByRole('button', { name: 'Cancel', exact: true });
  await expect(cancel).toBeFocused();
  // The premise: the title wraps, and so do the four buttons, to a row taller than half the panel.
  expect((await answerRow(dialog)).titleHeight, 'the title wraps').toBeGreaterThan(42);
  const form = await answerRowForm(dialog);
  expect(form.height, `the answer row wraps: ${JSON.stringify(form)}`).toBeGreaterThan(80);
  expect(form.height, `the answer row taller than half the panel: ${JSON.stringify(form)}`).toBeGreaterThan(form.half);
  expect(form, 'the row scrolls with the text').toMatchObject({ sticks: false, follows: true });
  // Each line of the title and the text, and each button, can be shown.
  const result = await unshown(dialog);
  expect(result.count, 'the title, the text and the buttons').toBeGreaterThanOrEqual(7);
  expect(result.failed, 'every line and button can be shown').toEqual([]);
  // The title scrolls with the text; the bottom scroll padding is the panel's own, so PageDown skips no line.
  expect(await titleScrollsWithText(dialog), 'the title scrolls with the text').toBe(true);
  expect(await paddingFollowsAnswerRow(dialog), `scroll padding over the answers: ${JSON.stringify(await answerRow(dialog))}`).toBe(true);
  await dialog.evaluate((panel) => { panel.scrollTop = 0; });
  const rows = await answerRow(dialog);
  await page.keyboard.press('PageDown');
  await expect.poll(() => dialog.evaluate((panel) => panel.scrollTop), 'PageDown scrolls').toBeGreaterThan(0);
  expect(await settledScrollTop(dialog), 'PageDown skips no line').toBeLessThanOrEqual(rows.rowTop - rows.viewTop);
  expect(await reachable(cancel), 'Cancel in reach').toBe(true);
  await page.keyboard.press('Escape');
  await expect(dialog).toHaveCount(0);
});

// OV-4504: a row of four buttons that each take a line of their own, in a window 320 by 200 (400 % zoom of 1280 by
// 800), is taller than half the panel; stuck to its bottom it would leave the text no line of the panel. The row
// scrolls with the text instead: every line of the title and the text can be shown, every button can be brought
// whole into view, and Tab reaches each answer in view.
test('an answer row taller than half the panel scrolls with the text, so every line and button can be shown', async ({ page }) => {
  test.setTimeout(180_000);
  await openApp(page);
  await page.setViewportSize({ width: 320, height: 200 });
  await askInPage(page, {
    title: 'Every set you could add already has a row',
    description: 'Each answer below changes the drawing in its own way.',
    note: 'The file itself is not changed.',
    actions: ['Choose a font file to load…', 'Use a font installed on this computer…', 'Load it with a built-in font']
      .map((label, n) => ({ id: `answer-${n + 1}`, label, tone: 'secondary' }))
  });
  const dialog = page.locator('[data-choice-prompt] [role="dialog"]');
  await expect(dialog).toBeVisible();
  const cancel = dialog.getByRole('button', { name: 'Cancel', exact: true });
  await expect(cancel).toBeFocused();
  // The premise: the title wraps, each button takes a line of its own, and the row is taller than half the panel.
  expect((await answerRow(dialog)).titleHeight, 'the title wraps').toBeGreaterThan(42);
  const buttonLines = await dialog.evaluate((panel) => new Set([...panel.querySelectorAll('[data-dialog-sticky] button')]
    .map((button) => Math.round(button.getBoundingClientRect().top))).size);
  expect(buttonLines, 'each button on a line of its own').toBe(4);
  const form = await answerRowForm(dialog);
  expect(form.height, `the row taller than half the panel: ${JSON.stringify(form)}`).toBeGreaterThan(form.half);
  // Every line of the title and the text, and every button, can be shown.
  const result = await unshown(dialog);
  expect(result.count, 'the title, the text and the buttons').toBeGreaterThanOrEqual(8);
  expect(result.failed, 'every line and button can be shown').toEqual([]);
  // The row does not stick, and the panel keeps its own bottom scroll padding; the title scrolls with the text.
  expect(await answerRowForm(dialog), 'the row scrolls with the text').toMatchObject({ sticks: false, follows: true });
  // Sticking or not moves no box, so the form cannot undo itself: the row's height and the panel's sizes are the same
  // both ways.
  const sizes = await dialog.evaluate((panel) => {
    const row = panel.querySelector('[data-dialog-sticky]');
    const measure = () => [row.getBoundingClientRect().height, panel.clientHeight, panel.scrollHeight];
    const own = measure();
    row.style.position = '';
    const stuck = [getComputedStyle(row).position, ...measure()];
    row.style.position = 'static';
    return { own: ['static', ...own], stuck };
  });
  expect(sizes.stuck, 'the same sizes when the row sticks').toEqual(['sticky', ...sizes.own.slice(1)]);
  expect(await titleScrollsWithText(dialog), 'the title scrolls with the text').toBe(true);
  // The dialog opens with the focused Cancel in view, and Tab brings each answer into view.
  expect(await clearOfAnswerRow(dialog, cancel), 'Cancel in view when the dialog opens').toBe(true);
  for (const n of [1, 2, 3]) {
    const answer = dialog.locator(`[data-choice-prompt-action="answer-${n}"]`);
    await page.keyboard.press('Tab');
    await expect(answer).toBeFocused();
    await settledScrollTop(dialog);
    expect(await clearOfAnswerRow(dialog, answer), `Tab: answer ${n} in view`).toBe(true);
  }
  await page.keyboard.press('Escape');
  await expect(dialog).toHaveCount(0);
});

// OV-4504: the answer row's form follows the panel's height too. In a window 320 by 500 a question with a long text
// fills the window, and the same four-button row covers less than half the panel and sticks; when the window becomes
// 200 px tall (a window resized, a toolbar docked below), the panel shrinks while the row keeps its size, and the row
// now scrolls with the text: every line and button can be shown, and the focused Cancel is brought back into view.
test('a window made shorter lets the answer row scroll with the text, with the focused Cancel in view', async ({ page }) => {
  test.setTimeout(180_000);
  await openApp(page);
  await page.setViewportSize({ width: 320, height: 500 });
  await askInPage(page, {
    title: 'Every set you could add already has a row',
    description: 'Each answer below changes the drawing in its own way, and this question explains how at length. '.repeat(4),
    note: 'The file itself is not changed.',
    actions: ['Choose a font file to load…', 'Use a font installed on this computer…', 'Load it with a built-in font']
      .map((label, n) => ({ id: `answer-${n + 1}`, label, tone: 'secondary' }))
  });
  const dialog = page.locator('[data-choice-prompt] [role="dialog"]');
  await expect(dialog).toBeVisible();
  const cancel = dialog.getByRole('button', { name: 'Cancel', exact: true });
  await expect(cancel).toBeFocused();
  // The premise: at 500 px the text fills the window and the panel scrolls.
  expect(await dialog.evaluate((panel) => panel.scrollHeight > panel.clientHeight), 'the panel scrolls at 500').toBe(true);
  // At 500 px the row covers less than half the panel, so it sticks, and the focused Cancel is in reach.
  const tall = await answerRowForm(dialog);
  expect(tall, `the row sticks at 500: ${JSON.stringify(tall)}`).toMatchObject({ sticks: true, follows: true });
  expect(await reachable(cancel), 'Cancel in reach at 500').toBe(true);
  // Only the window's height changes: the row keeps its size, the panel's half falls below it.
  await page.setViewportSize({ width: 320, height: 200 });
  await expect.poll(() => answerRowForm(dialog), 'the row scrolls with the text at 200')
    .toMatchObject({ sticks: false, follows: true });
  expect((await answerRowForm(dialog)).height, 'the row keeps its height').toBeCloseTo(tall.height, 0);
  await expect.poll(async () => (await unshown(dialog)).failed, 'every line and button can be shown at 200').toEqual([]);
  await expect(cancel).toBeFocused();
  await expect.poll(() => clearOfAnswerRow(dialog, cancel), 'the focused Cancel in view at 200').toBe(true);
  await page.keyboard.press('Escape');
  await expect(dialog).toHaveCount(0);
});

// OV-4696: a window made only shorter, with no change of the answer row's form, still brings the focused control back
// into view. In a window 320 by 500 the row of four buttons, each on a line of its own (the OV-4504 case above), is
// taller than half the panel and scrolls with the text, with the focused Cancel in view; at 200 px tall the row still
// scrolls with the text, and Cancel, which the shorter panel left below its edge, is scrolled back into view.
test('a window made shorter brings the focused Cancel back into view when the answer row keeps its form', async ({ page }) => {
  test.setTimeout(180_000);
  await openApp(page);
  await page.setViewportSize({ width: 320, height: 500 });
  await askInPage(page, {
    title: 'Every set you could add already has a row',
    description: 'Each answer below changes the drawing in its own way.',
    note: 'The file itself is not changed.',
    actions: ['Choose a font file to load…', 'Use a font installed on this computer…', 'Load it with a built-in font']
      .map((label, n) => ({ id: `answer-${n + 1}`, label, tone: 'secondary' }))
  });
  const dialog = page.locator('[data-choice-prompt] [role="dialog"]');
  await expect(dialog).toBeVisible();
  const cancel = dialog.getByRole('button', { name: 'Cancel', exact: true });
  await expect(cancel).toBeFocused();
  // The premise: at 500 px the row scrolls with the text, and the focused Cancel is in view.
  const tall = await answerRowForm(dialog);
  expect(tall, `the row scrolls with the text at 500: ${JSON.stringify(tall)}`).toMatchObject({ sticks: false, follows: true });
  expect(await clearOfAnswerRow(dialog, cancel), 'Cancel in view at 500').toBe(true);
  await page.setViewportSize({ width: 320, height: 200 });
  await expect.poll(() => dialog.evaluate((panel) => panel.scrollHeight > panel.clientHeight), 'the panel scrolls at 200').toBe(true);
  await expect.poll(() => answerRowForm(dialog), 'the row still scrolls with the text at 200')
    .toMatchObject({ sticks: false, follows: true });
  await expect(cancel).toBeFocused();
  await expect.poll(() => clearOfAnswerRow(dialog, cancel), 'the focused Cancel back in view at 200').toBe(true);
  await page.keyboard.press('Escape');
  await expect(dialog).toHaveCount(0);
});

// OV-4695: in a short window, a question whose text is taller than the panel and whose answer row (Cancel and one
// answer) sticks opens at the top of its text, with its title whole in view: the focused Cancel sits in the stuck row,
// which is always in view, so focusing it scrolls nothing. OV-4697: Tab and Shift+Tab between the row's buttons, and
// both wraps at the ends of the dialog, scroll nothing either (the browser's own Tab scrolled the panel to its end).
test('a question with a sticking answer row opens with its title in view and the focused Cancel in view', async ({ page }) => {
  test.setTimeout(180_000);
  await openApp(page);
  await page.setViewportSize({ width: 1280, height: 260 });
  await askInPage(page, {
    title: 'Load this file?',
    description: 'Each answer below changes the drawing in its own way, and this question explains how at length. '.repeat(4),
    note: 'The file itself is not changed.',
    actions: [{ id: 'answer-1', label: 'Load', tone: 'primary' }]
  });
  const dialog = page.locator('[data-choice-prompt] [role="dialog"]');
  await expect(dialog).toBeVisible();
  const cancel = dialog.getByRole('button', { name: 'Cancel', exact: true });
  const answer = dialog.locator('[data-choice-prompt-action="answer-1"]');
  await expect(cancel).toBeFocused();
  // The premise: a one-line title, a text taller than the panel, and an answer row that sticks.
  expect((await answerRow(dialog)).titleHeight, 'a one-line title').toBeLessThan(30);
  expect(await dialog.evaluate((panel) => panel.scrollHeight > panel.clientHeight), 'the panel scrolls').toBe(true);
  expect(await answerRowForm(dialog), 'the answer row sticks').toMatchObject({ sticks: true, follows: true });
  // The panel at its top, the title's whole box inside the panel, and the focused button in reach.
  const atTop = async (step, focused) => {
    const scrollTop = await settledScrollTop(dialog);
    const shown = await dialog.evaluate((panel) => {
      const view = panel.getBoundingClientRect();
      const title = panel.querySelector('h2').getBoundingClientRect();
      return { titleTop: title.top - view.top, titleBottom: title.bottom - view.top, height: view.height };
    });
    expect(scrollTop, `${step}: the panel at its top: ${JSON.stringify(shown)}`).toBe(0);
    expect(shown.titleTop, `${step}: the title's top in the panel`).toBeGreaterThanOrEqual(0);
    expect(shown.titleBottom, `${step}: the title's bottom in the panel`).toBeLessThanOrEqual(shown.height);
    expect(await reachable(focused), `${step}: the focused button in reach`).toBe(true);
  };
  await atTop('at open', cancel);
  // Cancel and the answer are the dialog's only Tab stops: Tab and Shift+Tab move between them, then wrap at the ends.
  for (const [step, key, focused] of [['Tab', 'Tab', answer], ['Shift+Tab', 'Shift+Tab', cancel],
    ['Shift+Tab from the first stop', 'Shift+Tab', answer], ['Tab from the last stop', 'Tab', cancel]]) {
    await page.keyboard.press(key);
    await expect(focused, step).toBeFocused();
    await atTop(step, focused);
  }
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
  await expect(dialog.locator('[data-dialog-sticky] .choice-cancel'), 'the list\'s Cancel takes the focus').toBeFocused();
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
