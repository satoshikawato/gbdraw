const { test, expect } = require('@playwright/test');
const { readFileSync } = require('node:fs');
const { join, resolve } = require('node:path');
const { CURRENT_SESSION_VERSION, evaluateWithRetainedPromise, openApp, expectSessionLoadedWithoutWarnings } = require('./helpers/app-lifecycle.cjs');
const { showDrawing, showPhonePane } = require('./helpers/drawing-bar.cjs');
const { savedDrawing } = require('./helpers/saved-session.cjs');
const { readSessionFile } = require('./helpers/session-file.cjs');

const repoRoot = resolve(process.env.GBDRAW_REPO || process.cwd());
const genbankPath = join(repoRoot, 'tests/test_inputs/HmmtDNA.gbk');
const sessionInputSelector = 'input[accept*=".gbdraw"]';

const runDiagram = async (page) => evaluateWithRetainedPromise(page, async () => {
  const app = window.__GBDRAW_APP__;
  const result = await app.runAnalysis();
  return {
    result,
    errorSummary: String(app.errorLog?.summary || ''),
    errorDetails: Array.isArray(app.errorLog?.details)
      ? app.errorLog.details.map((detail) => String(detail))
      : []
  };
});

const lengthBarFontSizes = (page) => page.evaluate(() => {
  const content = window.__GBDRAW_APP__.currentResults()[0]?.content || '';
  const svg = new DOMParser().parseFromString(content, 'image/svg+xml').documentElement;
  const lengthBar = svg.getElementById('length_bar');
  return [...(lengthBar?.querySelectorAll('text') || [])]
    .map((text) => Number(text.getAttribute('font-size')))
    .filter(Number.isFinite);
});

const saveSession = async (page, title) => {
  await page.evaluate((nextTitle) => {
    window.__GBDRAW_APP__.sessionTitle = nextTitle;
  }, title);
  const downloadPromise = page.waitForEvent('download', { timeout: 120000 });
  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.saveSessionWithTitle()))
    .toMatchObject({ status: 'saved' });
  return (await downloadPromise).path();
};

const importSession = async (page, path) => {
  await page.locator(sessionInputSelector).first().setInputFiles(path);
  await expectSessionLoadedWithoutWarnings(page);
  await page.waitForFunction(() => window.__GBDRAW_APP__?.mode === 'linear');
};

const focusAfterHistoryCapture = async (page, locator) => {
  await locator.focus();
  await page.evaluate(() => new Promise((resolve) => {
    requestAnimationFrame(() => requestAnimationFrame(resolve));
  }));
};

test('Titles, Record Labels, and Legend expose one responsive control hierarchy', async ({ page }) => {
  await page.setViewportSize({ width: 390, height: 844 });
  await openApp(page);
  await showDrawing(page, { kind: 'linear' });

  const titles = page.getByLabel('Titles and Record Labels', { exact: true });
  const legend = page.getByLabel('Legend settings', { exact: true });
  await expect(titles).toHaveCount(1);
  await expect(legend).toHaveCount(1);
  await titles.focus();
  await page.keyboard.press('Enter');
  await expect(titles.locator('..')).toHaveAttribute('open', '');
  await expect(page.getByRole('heading', { name: 'Plot Title', exact: true })).toBeVisible();
  await expect(page.getByRole('heading', { name: 'Record Labels', exact: true })).toBeVisible();
  await expect(page.getByLabel('Default font size', { exact: true })).toHaveCount(1);
  // Each caption that names a control with `for` names one the card shows: a row with no visibility select (Name /
  // Species, Subtitle, the Replicon checkbox with its own Show caption) writes no `for`.
  expect(await titles.locator('..').evaluate((card) => [...card.querySelectorAll('label[for]')]
    .filter((label) => !document.getElementById(label.htmlFor)).map((label) => label.textContent.trim()))).toEqual([]);

  const rows = ['Name / Species', 'Subtitle', 'Replicon', 'Accession', 'Length / Coordinates'];
  for (const row of rows) {
    await expect(page.getByLabel(`${row} style`, { exact: true })).toHaveCount(1);
  }
  // A shown-or-hidden row's checkbox takes its caption ("Show"); an Auto row's select is named "<row> visibility".
  for (const name of ['Show Replicon', 'Accession visibility', 'Length / Coordinates visibility']) {
    await expect(page.getByLabel(name, { exact: true })).toHaveCount(1);
    await expect(page.locator(`[data-definition-line-style]`).getByLabel(name, { exact: true })).toHaveCount(0);
  }

  const nameStyle = page.getByLabel('Name / Species style', { exact: true });
  await nameStyle.focus();
  await page.keyboard.press('Space');
  await page.getByLabel('Name / Species font size', { exact: true }).fill('21');
  await page.getByRole('button', { name: 'Name / Species bold weight', exact: true }).click();
  await page.getByLabel('Color value of the Name / Species definition line', { exact: true }).fill('#123456');

  await expect(legend).toContainText('Legend · Bottom');
  await legend.focus();
  await page.keyboard.press('Enter');
  await page.getByLabel('Legend position', { exact: true }).selectOption('right');
  await expect(legend).toContainText('Legend · Right');
  await page.getByLabel('Legend swatch size', { exact: true }).fill('18');
  expect(await page.evaluate(() => ({
    style: window.__GBDRAW_APP__.adv.linear_definition_line_styles.name,
    legend: window.__GBDRAW_APP__.form.legend,
    swatch: window.__GBDRAW_APP__.adv.legend_box_size,
    overflow: document.documentElement.scrollWidth > document.documentElement.clientWidth
  }))).toEqual({
    style: { font_size: '21', font_weight: 'bold', fill: '#123456' },
    legend: 'right',
    swatch: 18,
    overflow: false
  });
});

test('Linear Accession and Length resolve independent Auto modes from rendered rows', async ({ page }) => {
  test.setTimeout(300000);
  await openApp(page);
  await showDrawing(page, { kind: 'linear' });
  await page.getByRole('group', { name: 'Linear File actions' })
    .getByRole('button', { name: 'Add sequence', exact: true }).click();
  await page.getByTestId('linear-genbank-1').setInputFiles(genbankPath);
  await page.getByTestId('linear-genbank-2').setInputFiles(genbankPath);
  await expect(page.locator('[data-linear-source-card]')).toHaveCount(2);

  const titles = page.getByLabel('Titles and Record Labels', { exact: true });
  await titles.press('Enter');
  const accession = page.getByLabel('Accession visibility', { exact: true });
  const length = page.getByLabel('Length / Coordinates visibility', { exact: true });
  await expect(accession).toHaveValue('auto');
  await expect(length).toHaveValue('auto');
  await expect(accession.locator('option[value="auto"]')).toHaveText('Auto · Shown');
  await expect(length.locator('option[value="auto"]')).toHaveText('Auto · Shown');

  await page.getByLabel('Advanced comparison and layout', { exact: true }).click();
  await page.getByLabel('Arrange in rows', { exact: true }).check();
  const secondRow = page.getByLabel(/^Linear record row for #2 /);
  await focusAfterHistoryCapture(page, secondRow);
  await secondRow.fill('1');
  await secondRow.press('Tab');
  await expect(accession.locator('option[value="auto"]')).toHaveText('Auto · Hidden');
  await expect(length.locator('option[value="auto"]')).toHaveText('Auto · Hidden');

  await focusAfterHistoryCapture(page, accession);
  await accession.selectOption('show');
  await expect(accession.locator('option[value="auto"]')).toHaveText('Auto · Hidden');
  expect(await runDiagram(page)).toEqual({
    result: { status: 'ok' },
    errorSummary: '',
    errorDetails: []
  });
  const shared = await page.evaluate(async () => {
    const { getCommittedCanonicalSession } = await import('./js/services/config.js');
    const request = getCommittedCanonicalSession().renderRequest;
    const text = new DOMParser()
      .parseFromString(window.__GBDRAW_APP__.currentResults()[0].content, 'image/svg+xml')
      .documentElement.textContent;
    return { overrides: request.diagramOptions.configOverrides, text };
  });
  await expect(page.locator('[data-generation-application-feedback]')).toHaveCount(0);
  expect(shared.overrides['objects.definition.linear.show_accession']).toBe(true);
  expect(shared.overrides['objects.definition.linear.show_length']).toBe(false);
  expect(shared.text).toContain('NC_012920.1');
  expect(shared.text).not.toContain('16,569 bp');

  await focusAfterHistoryCapture(page, accession);
  await accession.selectOption('auto');
  await focusAfterHistoryCapture(page, length);
  await length.selectOption('show');
  await focusAfterHistoryCapture(page, secondRow);
  await secondRow.fill('2');
  await secondRow.press('Tab');
  await expect(accession.locator('option[value="auto"]')).toHaveText('Auto · Shown');
  await expect(page.locator('[data-generation-application-feedback]')).toHaveCount(0);
  expect(await page.evaluate(() => ({
    accession: window.__GBDRAW_APP__.adv.linear_accession_visibility,
    length: window.__GBDRAW_APP__.adv.linear_length_visibility
  }))).toEqual({ accession: 'auto', length: 'show' });

  await page.getByRole('button', { name: 'Undo', exact: true }).click();
  await expect(secondRow).toHaveValue('1');
  await expect(accession.locator('option[value="auto"]')).toHaveText('Auto · Hidden');
  await page.getByRole('button', { name: 'Redo', exact: true }).click();
  await expect(secondRow).toHaveValue('2');
  await expect(accession.locator('option[value="auto"]')).toHaveText('Auto · Shown');
  expect(await page.evaluate(() => ({
    accession: window.__GBDRAW_APP__.adv.linear_accession_visibility,
    length: window.__GBDRAW_APP__.adv.linear_length_visibility
  }))).toEqual({ accession: 'auto', length: 'show' });

  expect(await runDiagram(page)).toEqual({
    result: { status: 'ok' },
    errorSummary: '',
    errorDetails: []
  });
  const separate = await page.evaluate(async () => {
    const { getCommittedCanonicalSession } = await import('./js/services/config.js');
    const request = getCommittedCanonicalSession().renderRequest;
    const text = new DOMParser()
      .parseFromString(window.__GBDRAW_APP__.currentResults()[0].content, 'image/svg+xml')
      .documentElement.textContent;
    return { overrides: request.diagramOptions.configOverrides, text };
  });
  await expect(page.locator('[data-generation-application-feedback]')).toHaveCount(0);
  await focusAfterHistoryCapture(page, accession);
  await accession.selectOption('show');
  await expect(page.locator('[data-generation-application-feedback]')).toHaveCount(0);
  await accession.selectOption('hide');
  await expect(page.locator('[data-generation-application-feedback]')).toHaveCount(0);
  await accession.selectOption('auto');
  await expect(page.locator('[data-generation-application-feedback]')).toHaveCount(0);
  expect(separate.overrides['objects.definition.linear.show_accession']).toBe(true);
  expect(separate.overrides['objects.definition.linear.show_length']).toBe(true);
  expect(separate.text).toContain('NC_012920.1');
  expect(separate.text).toContain('16,569 bp');

  const savedPath = await saveSession(page, 'linear-label-visibility');
  const saved = await readSessionFile(savedPath);
  expect(saved.version).toBe(CURRENT_SESSION_VERSION);
  expect(savedDrawing(saved, 'linear').config.adv.linear_accession_visibility).toBe('auto');
  expect(savedDrawing(saved, 'linear').config.adv.linear_length_visibility).toBe('show');
  expect(savedDrawing(saved, 'linear').config.adv).not.toHaveProperty('linear_show_accession');
  expect(savedDrawing(saved, 'linear').config.adv).not.toHaveProperty('linear_show_length');

  await page.reload({ waitUntil: 'domcontentloaded' });
  await page.waitForFunction(() => window.__GBDRAW_APP__);
  await importSession(page, savedPath);
  await page.getByLabel('Advanced comparison and layout', { exact: true }).click();
  const restoredSecondRow = page.getByLabel(/^Linear record row for #2 /);
  await focusAfterHistoryCapture(page, restoredSecondRow);
  await restoredSecondRow.fill('1');
  await restoredSecondRow.press('Tab');
  const restoredDisclosure = page.locator('[data-linear-label-auto-layout]');
  await expect(restoredDisclosure).toContainText('Accession: Auto will hide');
  await expect(restoredDisclosure).toContainText('next successful Generate');
  await expect(page.locator('[data-generation-application-feedback]')).toHaveCount(0);
  const savedResultText = await page.evaluate(() => new DOMParser()
    .parseFromString(window.__GBDRAW_APP__.currentResults()[0].content, 'image/svg+xml').documentElement.textContent);
  expect(savedResultText).toContain('NC_012920.1');
  expect(savedResultText).toContain('16,569 bp');
  expect(await runDiagram(page)).toEqual({
    result: { status: 'ok' },
    errorSummary: '',
    errorDetails: []
  });
  const restored = await page.evaluate(async () => {
    const { getCommittedCanonicalSession } = await import('./js/services/config.js');
    const request = getCommittedCanonicalSession().renderRequest;
    const text = new DOMParser()
      .parseFromString(window.__GBDRAW_APP__.currentResults()[0].content, 'image/svg+xml')
      .documentElement.textContent;
    return {
      selected: [
        window.__GBDRAW_APP__.adv.linear_accession_visibility,
        window.__GBDRAW_APP__.adv.linear_length_visibility
      ],
      overrides: request.diagramOptions.configOverrides,
      text
    };
  });
  expect(restored.selected).toEqual(['auto', 'show']);
  expect(restored.overrides['objects.definition.linear.show_accession']).toBe(false);
  expect(restored.overrides['objects.definition.linear.show_length']).toBe(true);
  expect(restored.text).not.toContain('NC_012920.1');
  expect(restored.text).toContain('16,569 bp');
});

test('Auto disclosure names draft fields and navigates without changing Result or History', async ({ page }, testInfo) => {
  test.setTimeout(300000);
  await openApp(page);
  await showDrawing(page, { kind: 'linear' });
  const titles = page.getByLabel('Titles and Record Labels', { exact: true });
  const layout = page.locator('[data-linear-label-auto-layout]');
  const labels = page.locator('[data-linear-label-auto-labels]');
  const accession = page.getByLabel('Accession visibility', { exact: true });
  const length = page.getByLabel('Length / Coordinates visibility', { exact: true });
  await expect(layout).toContainText('Accession and Length / Coordinates: Auto will show');
  await titles.press('Enter');
  await expect(accession).toHaveValue('auto');
  await expect(length).toHaveValue('auto');

  await page.getByRole('group', { name: 'Linear File actions' })
    .getByRole('button', { name: 'Add sequence', exact: true }).click();
  await page.getByRole('group', { name: 'Linear File actions' })
    .getByRole('button', { name: 'Add sequence', exact: true }).click();
  for (const index of [1, 2, 3]) {
    await page.getByTestId(`linear-genbank-${index}`).setInputFiles(genbankPath);
  }
  await page.getByLabel('Advanced comparison and layout', { exact: true }).click();
  const enabled = page.getByLabel('Arrange in rows', { exact: true });
  await enabled.check();
  const secondRow = page.getByLabel(/^Linear record row for #2 /);
  await focusAfterHistoryCapture(page, secondRow);
  await secondRow.fill('1');
  await secondRow.press('Tab');
  const hiddenReason = 'throughout the diagram on the next successful Generate because at least one rendered row contains multiple records';
  await expect(layout).toContainText(hiddenReason);
  await expect(labels).toHaveText(await layout.locator('[role="status"]').innerText());

  const snapshot = () => page.evaluate(() => ({
    selected: [window.__GBDRAW_APP__.adv.linear_accession_visibility,
      window.__GBDRAW_APP__.adv.linear_length_visibility],
    svg: window.__GBDRAW_APP__.svgContent,
    results: window.__GBDRAW_APP__.currentResults().map((result) => result.content),
    undo: window.__GBDRAW_HISTORY__.getUndoCount(),
    redo: window.__GBDRAW_HISTORY__.getRedoCount()
  }));
  // The wording is in the present tense once the shown Result already hides
  // every Auto field, and in the future tense until then.
  let shownResult = null;
  for (const accessionMode of ['auto', 'show', 'hide']) {
    for (const lengthMode of ['auto', 'show', 'hide']) {
      await focusAfterHistoryCapture(page, accession);
      await accession.selectOption(accessionMode);
      await focusAfterHistoryCapture(page, length);
      await length.selectOption(lengthMode);
      const autoModes = { Accession: accessionMode, 'Length / Coordinates': lengthMode };
      const autoFields = Object.keys(autoModes).filter((field) => autoModes[field] === 'auto');
      const text = await layout.locator('[role="status"]').innerText();
      if (autoFields.length) {
        const applied = shownResult && autoFields.every((field) => shownResult[field] === 'hide');
        expect(text).toContain(applied
          ? `${autoFields.join(' and ')}: Auto hides these fields throughout the diagram because at least one rendered row contains multiple records`
          : `${autoFields.join(' and ')}: Auto will hide`);
        if (!applied) expect(text).toContain(hiddenReason);
        await expect(labels).toHaveText(text);
      } else {
        expect(text).toBe('');
        await expect(labels).toHaveCount(0);
      }
      expect(await runDiagram(page)).toEqual({ result: { status: 'ok' }, errorSummary: '', errorDetails: [] });
      const svgText = await page.evaluate(() => new DOMParser()
        .parseFromString(window.__GBDRAW_APP__.currentResults()[0].content, 'image/svg+xml').documentElement.textContent);
      expect(svgText.includes('NC_012920.1')).toBe(accessionMode === 'show');
      expect(svgText.includes('16,569 bp')).toBe(lengthMode === 'show');
      shownResult = Object.fromEntries(Object.entries(autoModes)
        .map(([field, mode]) => [field, mode === 'show' ? 'show' : 'hide']));
    }
  }
  await focusAfterHistoryCapture(page, accession);
  await accession.selectOption('auto');
  await focusAfterHistoryCapture(page, length);
  await length.selectOption('auto');
  await page.setViewportSize({ width: 390, height: 844 });
  // The Generates above showed the Preview pane; at 390 px it is the one pane shown.
  await showPhonePane(page, 'settings');
  await titles.press('Enter');
  for (const [field, control, key] of [
    ['Accession', accession, 'Enter'], ['Length / Coordinates', length, 'Space']
  ]) {
    const button = page.getByRole('button', { name: `Record Labels: ${field}`, exact: true });
    await focusAfterHistoryCapture(page, button);
    const before = await snapshot();
    await button.press(key);
    await expect(titles.locator('..')).toHaveAttribute('open', '');
    await expect(control).toBeFocused();
    await expect(control).toBeInViewport();
    expect(await snapshot()).toEqual(before);
    await titles.press('Enter');
  }
  await page.getByRole('button', { name: 'Record Labels: Accession', exact: true }).click();
  await expect(accession).toBeFocused();
  await layout.scrollIntoViewIfNeeded();
  await page.screenshot({ path: testInfo.outputPath('shared-auto-layout.png') });
  await labels.scrollIntoViewIfNeeded();
  await page.screenshot({ path: testInfo.outputPath('shared-auto-labels.png') });

  // An unchanged effect does not rewrite the polite status on unrelated edits.
  await page.evaluate(() => {
    window.__autoDisclosureMutations = 0;
    new MutationObserver((changes) => { window.__autoDisclosureMutations += changes.length; })
      .observe(document.querySelector('[data-linear-label-auto-layout] [role="status"]'),
        { subtree: true, childList: true, characterData: true });
    window.__GBDRAW_APP__.adv.def_font_size = 19;
    window.__GBDRAW_APP__.linearRecordRows[2].row = 4;
  });
  await page.evaluate(() => new Promise(requestAnimationFrame));
  expect(await page.evaluate(() => window.__autoDisclosureMutations)).toBe(0);

  await enabled.uncheck();
  await expect(layout).toContainText('Auto will show');
  await expect(layout).toContainText('no rendered row contains multiple records');
  expect(await runDiagram(page)).toEqual({ result: { status: 'ok' }, errorSummary: '', errorDetails: [] });
  // After that Generate the shown Result has Auto's outcome: no future tense.
  await showPhonePane(page, 'settings');
  await expect(layout).toContainText('Accession and Length / Coordinates: Auto shows these fields throughout the diagram because no rendered row contains multiple records.');
  await expect(labels).toHaveText(await layout.locator('[role="status"]').innerText());
  const beforeNavigation = await snapshot();
  await page.getByRole('button', { name: 'Record Labels: Length / Coordinates', exact: true }).click();
  await expect(length).toBeFocused();
  expect(await snapshot()).toEqual(beforeNavigation);
  const dormantText = await page.evaluate(() => new DOMParser()
    .parseFromString(window.__GBDRAW_APP__.currentResults()[0].content, 'image/svg+xml').documentElement.textContent);
  expect(dormantText).toContain('NC_012920.1');
  expect(dormantText).toContain('16,569 bp');
  await enabled.check();
  await expect(layout).toContainText('Auto will hide');
  await focusAfterHistoryCapture(page, secondRow);
  await secondRow.fill('2');
  await secondRow.press('Tab');
  await expect(layout).toContainText('Auto shows');
  await focusAfterHistoryCapture(page, accession);
  await accession.selectOption('hide');
  await focusAfterHistoryCapture(page, length);
  await length.selectOption('show');
  await page.getByRole('button', { name: 'Reset Settings', exact: true }).click();
  await page.locator('[data-choice-prompt] [data-choice-prompt-action="reset"]').click();
  await expect(accession).toHaveValue('auto');
  await expect(length).toHaveValue('auto');
  // Reset asks for one rerender, so the shown Result is the one the next
  // Generate draws from the reset settings (PD-OI-066, OV-287); it lands a
  // moment after the click.
  const idle = () => page.waitForFunction(() => !window.__GBDRAW_APP__.processing
    && !window.__GBDRAW_APP__.labelReflowProcessing);
  await idle();
  await page.evaluate(() => new Promise((done) => requestAnimationFrame(() => requestAnimationFrame(done))));
  await idle();
  const resultAfterReset = (await snapshot()).results;
  expect(await runDiagram(page)).toEqual({ result: { status: 'ok' }, errorSummary: '', errorDetails: [] });
  expect((await snapshot()).results).toEqual(resultAfterReset);
});

test('independent Linear typography follows linked, imported, and History journeys', async ({ page }, testInfo) => {
  test.setTimeout(300000);
  const genbank = readFileSync(genbankPath, 'utf8');

  await openApp(page);
  await showDrawing(page, { kind: 'linear' });
  await page.evaluate(async (genbankText) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearInputType('gb');
    app.setLinearSeqPrimaryFile(0, 'gb', new File([genbankText], 'HmmtDNA.gbk', {
      type: 'text/plain',
      lastModified: 1
    }));
    Object.assign(app.form, {
      show_scale: true,
      scale_style: 'bar',
      show_gc: false,
      show_skew: false,
      show_depth: false,
      show_labels_linear: 'none'
    });
    app.setLinearTrackSlotsEnabled(false);
    await window.Vue.nextTick();
  }, genbank);

  const axisCard = page.locator('.card').filter({
    has: page.locator('summary').filter({ hasText: 'Axis & Scale' })
  }).first();
  await axisCard.locator('summary').press('Enter');
  const link = page.getByLabel('Link Scale and Ruler Label Font Sizes', { exact: true });
  const scaleSize = page.getByLabel('Linear scale font size');
  const rulerSize = page.getByLabel('Linear ruler label font size');

  await expect(link).toBeChecked();
  await expect(scaleSize).toHaveValue('');
  await expect(rulerSize).toHaveValue('');
  await expect(rulerSize).toBeDisabled();

  await focusAfterHistoryCapture(page, scaleSize);
  await scaleSize.fill('26');
  await scaleSize.press('Tab');
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_HISTORY__.timeline().undo[0]?.label))
    .toBe('Edit setting');
  expect(await page.evaluate(() => ({
    scale: window.__GBDRAW_APP__.adv.scale_font_size,
    ruler: window.__GBDRAW_APP__.adv.ruler_label_font_size
  }))).toEqual({ scale: 26, ruler: 26 });
  await page.evaluate(() => window.__GBDRAW_APP__.undoHistory());
  await expect(scaleSize).toHaveValue('');
  await expect(rulerSize).toHaveValue('');
  await page.evaluate(() => window.__GBDRAW_APP__.redoHistory());
  await expect(scaleSize).toHaveValue('26');
  await expect(rulerSize).toHaveValue('26');

  await focusAfterHistoryCapture(page, link);
  await link.uncheck();
  await expect(rulerSize).toBeEnabled();
  await expect(scaleSize).toHaveValue('26');
  await expect(rulerSize).toHaveValue('26');
  await focusAfterHistoryCapture(page, rulerSize);
  await rulerSize.fill('13');
  await rulerSize.press('Tab');
  await expect(scaleSize).toHaveValue('26');
  await expect(rulerSize).toHaveValue('13');

  await axisCard.locator('summary').press('Enter');
  await axisCard.locator('summary').press('Enter');
  await expect(link).not.toBeChecked();
  await expect(scaleSize).toHaveValue('26');
  await expect(rulerSize).toHaveValue('13');

  expect(await runDiagram(page)).toEqual({
    result: { status: 'ok' },
    errorSummary: '',
    errorDetails: []
  });
  expect(await lengthBarFontSizes(page)).toEqual([26]);

  await page.getByLabel('Linear scale style').selectOption('ruler');
  expect(await runDiagram(page)).toEqual({
    result: { status: 'ok' },
    errorSummary: '',
    errorDetails: []
  });
  const rulerFonts = await lengthBarFontSizes(page);
  expect(rulerFonts.length).toBeGreaterThan(1);
  expect(new Set(rulerFonts)).toEqual(new Set([13]));
  await page.screenshot({
    path: testInfo.outputPath('linear-typography-ruler.png'),
    fullPage: true
  });

  const unequalSession = await saveSession(page, 'linear-typography-unequal');
  await page.reload({ waitUntil: 'domcontentloaded' });
  await page.waitForFunction(() => window.__GBDRAW_APP__);
  await importSession(page, unequalSession);
  expect(await page.evaluate(() => ({
    linked: window.__GBDRAW_APP__.linearTypographyLinked,
    scale: window.__GBDRAW_APP__.adv.scale_font_size,
    ruler: window.__GBDRAW_APP__.adv.ruler_label_font_size,
    canUndo: window.__GBDRAW_APP__.canUndoHistory
  }))).toEqual({ linked: false, scale: 26, ruler: 13, canUndo: false });

  await page.locator('.card').filter({
    has: page.locator('summary').filter({ hasText: 'Axis & Scale' })
  }).first().locator('summary').press('Enter');
  const importedLink = page.getByLabel('Link Scale and Ruler Label Font Sizes', { exact: true });
  await focusAfterHistoryCapture(page, importedLink);
  await importedLink.check();
  await expect(page.getByText(
    'Relinking copies the current Scale Font Size to Ruler Label Font Size once.'
  )).toBeVisible();
  expect(await page.evaluate(() => ({
    linked: window.__GBDRAW_APP__.linearTypographyLinked,
    scale: window.__GBDRAW_APP__.adv.scale_font_size,
    ruler: window.__GBDRAW_APP__.adv.ruler_label_font_size
  }))).toEqual({ linked: true, scale: 26, ruler: 26 });
  await page.evaluate(() => window.__GBDRAW_APP__.undoHistory());
  expect(await page.evaluate(() => ({
    linked: window.__GBDRAW_APP__.linearTypographyLinked,
    scale: window.__GBDRAW_APP__.adv.scale_font_size,
    ruler: window.__GBDRAW_APP__.adv.ruler_label_font_size
  }))).toEqual({ linked: false, scale: 26, ruler: 13 });
  await page.evaluate(() => window.__GBDRAW_APP__.redoHistory());

  const linkedScaleSize = page.getByLabel('Linear scale font size');
  await focusAfterHistoryCapture(page, linkedScaleSize);
  await linkedScaleSize.fill('30');
  await linkedScaleSize.press('Tab');
  expect(await page.evaluate(() => ({
    linked: window.__GBDRAW_APP__.linearTypographyLinked,
    scale: window.__GBDRAW_APP__.adv.scale_font_size,
    ruler: window.__GBDRAW_APP__.adv.ruler_label_font_size
  }))).toEqual({ linked: true, scale: 30, ruler: 30 });

  const equalLinkedSession = await saveSession(page, 'linear-typography-linked');
  await page.reload({ waitUntil: 'domcontentloaded' });
  await page.waitForFunction(() => window.__GBDRAW_APP__);
  await importSession(page, equalLinkedSession);
  expect(await page.evaluate(() => ({
    linked: window.__GBDRAW_APP__.linearTypographyLinked,
    scale: window.__GBDRAW_APP__.adv.scale_font_size,
    ruler: window.__GBDRAW_APP__.adv.ruler_label_font_size
  }))).toEqual({ linked: true, scale: 30, ruler: 30 });
});

// OV-1270 (PD-OI-081): a Record Labels size of zero or less is refused by its
// setting, as the CLI and Python refuse it, and the typed value stays.
test('a Record Labels style size of zero or less is refused by its setting', async ({ page }) => {
  test.setTimeout(120000);
  await openApp(page);
  await showDrawing(page, { kind: 'linear' });
  await page.getByTestId('linear-genbank-1').setInputFiles(genbankPath);
  await page.getByLabel('Titles and Record Labels', { exact: true }).press('Enter');
  await page.getByLabel('Subtitle style', { exact: true }).focus();
  await page.keyboard.press('Space');
  const size = page.getByLabel('Subtitle font size', { exact: true });
  for (const typed of ['-1', '0']) {
    await size.fill(typed);
    await size.press('Tab');
    const run = await runDiagram(page);
    expect(run.errorSummary).toContain('Setting: objects.definition.linear.line_styles.subtitle.font_size. Use a finite value greater than zero.');
    await expect(size).toHaveValue(typed);
  }
});
