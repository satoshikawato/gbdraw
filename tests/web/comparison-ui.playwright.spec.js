const { test, expect } = require('@playwright/test');
const { readFileSync } = require('node:fs');
const { readSessionFile } = require('./helpers/session-file.cjs');
const sessionDocuments = () => import(require('node:url').pathToFileURL(require('node:path').join(__dirname, 'helpers/session-documents.mjs')).href);
const { answerLoadRepairs, evaluateWithRetainedPromise, expectSessionLoadedWithoutWarnings } = require('./helpers/app-lifecycle.cjs');
const { showDrawing } = require('./helpers/drawing-bar.cjs');
const { savedDrawing, shownSavedDrawing } = require('./helpers/saved-session.cjs');

const bgcSessionPath = 'tests/test_inputs/BGC0000708-BGC0000713.gbdraw';

const readBgcSession = async () => (await sessionDocuments()).readSavedSession(new Blob([readFileSync(bgcSessionPath)]));
const sessionFileBytes = async (session) => Buffer.from(await (await (await sessionDocuments()).sessionFileOf(session)).arrayBuffer());

const preservedComparisonSession = async () => {
  const session = await readBgcSession();
  const drawing = shownSavedDrawing(session);
  const comparisonText = 'unmatched-query\tunmatched-subject\t99\t10\t0\t0\t1\t10\t1\t10\t1e-5\t50\n';
  session.resources['imported-repeated-comparison'] = {
    kind: 'nucleotide-blast',
    name: 'imported-repeated-comparison.tsv',
    type: 'text/tab-separated-values',
    size: Buffer.byteLength(comparisonText),
    lastModified: 0,
    encoding: 'base64',
    data: Buffer.from(comparisonText).toString('base64')
  };
  drawing.renderRequest.comparisons = Array.from({ length: 2 }, () => ({
    kind: 'nucleotideBlast',
    resourceId: 'imported-repeated-comparison',
    queryRecordIndex: 0,
    subjectRecordIndex: 1
  }));
  drawing.config.linearComparisonPlan = {
    mode: 'none',
    defaultSource: 'losat',
    edges: []
  };
  drawing.losatCache = { entries: [] };
  drawing.losatDerivedCache = { entries: [] };
  return session;
};

const decisionRequiredComparisonSession = async () => {
  const session = await readBgcSession();
  const drawing = shownSavedDrawing(session);
  // Keep this missing-resource check independent of saved alignment validation.
  drawing.renderRequest.layout.similarityAlignment = null;
  drawing.renderRequest.comparisons = [{
    kind: 'nucleotideBlast',
    resourceId: 'missing-comparison-resource',
    queryRecordIndex: 0,
    subjectRecordIndex: 1
  }];
  drawing.losatCache = { entries: [] };
  drawing.losatDerivedCache = { entries: [] };
  return session;
};

const makeGenbank = (recordId, base = 'atg') => {
  const sequence = base.repeat(100);
  const origin = sequence.match(/.{1,60}/g).map((chunk, index) => {
    const groups = chunk.match(/.{1,10}/g).join(' ');
    return `${String(index * 60 + 1).padStart(9)} ${groups}`;
  }).join('\n');
  return `LOCUS       ${recordId.padEnd(24)} 300 bp    DNA     linear   UNA 01-JAN-2000
DEFINITION  comparison UI browser test.
ACCESSION   ${recordId}
VERSION     ${recordId}
KEYWORDS    .
SOURCE      synthetic construct
  ORGANISM  synthetic construct
            .
FEATURES             Location/Qualifiers
     CDS             1..90
                     /product="comparison UI protein"
ORIGIN
${origin}
//
`;
};

const openLinear = async (page) => {
  await page.goto('/gbdraw/web/index.html', { waitUntil: 'domcontentloaded' });
  await page.waitForFunction(() => window.__GBDRAW_APP__);
  await showDrawing(page, { kind: 'linear' });
  await expect(page.locator('[data-linear-comparison-card]')).toBeVisible();
};

const inputAddAction = (page) => page.locator('[data-linear-file-add]');

const comparisonCard = (page) => page.locator('[data-linear-comparison-card]');
const comparisonCommands = (page) => comparisonCard(page).getByRole('group', {
  name: 'Set all adjacent comparisons'
});
const comparisonSettings = (page) => page.locator(
  'details[data-linear-comparison-disclosure="settings"]'
);
const selectedPairs = (page) => page.locator(
  'details[data-linear-comparison-disclosure="selected-pairs"]'
);

test('fresh and reset Linear use Curve without overwriting an explicit style', async ({ page }) => {
  await page.goto('/gbdraw/web/index.html', { waitUntil: 'domcontentloaded' });
  await page.waitForFunction(() => window.__GBDRAW_APP__);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.adv.pairwise_match_style)).toBe('ribbon');

  await showDrawing(page, { kind: 'linear' });
  expect(await page.evaluate(() => window.__GBDRAW_APP__.adv.pairwise_match_style)).toBe('curve');
  await page.evaluate(async () => {
    await window.__GBDRAW_APP__.setLinearComparisonGlobalAction('losat');
  });
  const style = page.getByRole('combobox', { name: 'Comparison match style' });
  await expect(style).toHaveValue('curve');
  await style.selectOption('ribbon');
  await page.locator('#linear-track-layout').selectOption('above');
  await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    await app.setLinearComparisonGlobalAction('losat');
    app.setLinearComparisonLosatMode('blastp');
    app.setLinearComparisonLosatpMode('orthogroup');
  });
  await expect(style).toHaveValue('ribbon');

  await page.getByRole('button', { name: 'Reset Settings', exact: true }).click();
  await page.locator('[data-choice-prompt] [data-choice-prompt-action="reset"]').click();
  expect(await page.evaluate(() => window.__GBDRAW_APP__.adv.pairwise_match_style)).toBe('curve');
  await showDrawing(page, { kind: 'circular' });
  expect(await page.evaluate(() => window.__GBDRAW_APP__.adv.pairwise_match_style)).toBe('ribbon');
});

const expectInside = async (child, parent) => {
  const [childBox, parentBox] = await Promise.all([
    child.boundingBox(),
    parent.boundingBox()
  ]);
  expect(childBox).not.toBeNull();
  expect(parentBox).not.toBeNull();
  expect(childBox.y).toBeGreaterThanOrEqual(parentBox.y - 1);
  expect(childBox.y + childBox.height).toBeLessThanOrEqual(
    parentBox.y + parentBox.height + 1
  );
};

const expectKeyboardFocusIndicator = async (locator) => {
  await expect(locator).toBeFocused();
  const indicator = await locator.evaluate((element) => {
    const style = getComputedStyle(element);
    return {
      focusVisible: element.matches(':focus-visible'),
      outlineStyle: style.outlineStyle,
      outlineWidth: style.outlineWidth
    };
  });
  expect(indicator.focusVisible).toBe(true);
  expect(indicator.outlineStyle).not.toBe('none');
  expect(indicator.outlineWidth).not.toBe('0px');
};

test('Phase 1 keeps secondary controls quiet until they are useful', { tag: '@pr-smoke' }, async ({ page }) => {
  await page.goto('/gbdraw/web/index.html', { waitUntil: 'domcontentloaded' });
  await page.waitForFunction(() => window.__GBDRAW_APP__);

  const layoutSummary = page.locator('summary[aria-label="Layout"]');
  expect(await layoutSummary.evaluate((summary) => summary.parentElement.open)).toBe(false);

  await showDrawing(page, { kind: 'linear' });
  await expect(page.getByRole('button', { name: 'Add sequence', exact: true })).toHaveCount(1);
  await expect(page.getByRole('button', { name: 'Remove last sequence', exact: true })).toHaveCount(0);
  await expect(page.locator('[data-linear-source-move]')).toHaveCount(0);
  await expect(page.locator('[data-linear-depth-settings]')).toHaveCount(0);
  await expect(page.locator('[data-linear-source-depth]').first()).not.toHaveAttribute('open', '');
  await expect(page.locator('[data-linear-source-depth]').first().locator(':scope > summary'))
    .toHaveText('No depth track attached');
  // A fresh File card has one row, so the record's own name fields are on it.
  const definition = page.getByLabel('Organism / strain for sequence 1', { exact: true });
  await expect(definition).toBeVisible();
  await expect(definition).toHaveAttribute('placeholder', 'e.g., Escherichia coli O157:H7 Sakai');

  const typography = await page.evaluate(() => {
    const secondary = document.querySelector('details[data-linear-record-options] > summary');
    const helper = document.querySelector('[data-linear-source-card] > details > [data-linear-record-names] span');
    const add = document.querySelector('[data-linear-file-add]');
    const fileActions = document.querySelector('.app-file-actions');
    return {
      secondarySize: getComputedStyle(secondary).fontSize,
      secondaryWeight: getComputedStyle(secondary).fontWeight,
      helperSize: getComputedStyle(helper).fontSize,
      addBackground: getComputedStyle(add).backgroundColor,
      toolbarSeparator: getComputedStyle(fileActions).borderLeftWidth
    };
  });
  expect(typography).toEqual({
    secondarySize: '12px',
    secondaryWeight: '600',
    helperSize: '11px',
    addBackground: 'rgb(37, 99, 235)',
    toolbarSeparator: '1px'
  });
});

test('fresh Linear keeps primary input visible and uses command/status semantics', { tag: '@pr-smoke' }, async ({ page }, testInfo) => {
  await page.setViewportSize({ width: 1280, height: 720 });
  await openLinear(page);

  const settingsPane = page.locator('.settings-pane');
  const firstUploader = page.getByRole('button', {
    name: 'Choose GenBank / DDBJ File', exact: true
  }).first();
  await expectInside(firstUploader, settingsPane);

  const commands = comparisonCommands(page);
  const expectedNames = [
    'Run LOSAT for all adjacent pairs',
    'Set no comparison',
    'Upload BLAST TSV for all adjacent pairs'
  ];
  await expect(commands.getByRole('button')).toHaveCount(3);
  for (const name of expectedNames) {
    const button = commands.getByRole('button', { name, exact: true });
    await expect(button).toBeVisible();
    // The pressed action is the comparison state; no separate status text.
    await expect(button).toHaveAttribute('aria-pressed', String(name === 'Set no comparison'));
  }
  await expect(commands.getByRole('button', {
    name: 'Run LOSAT for all adjacent pairs', exact: true
  })).toBeDisabled();
  await expect(comparisonCard(page).locator('[data-linear-losat-needs-sequences]')).toHaveText('Needs 2 sequences');
  await expect(comparisonCard(page)).not.toContainText('Current:');
  await expect(commands.getByRole('status')).toHaveCount(0);

  await expect(comparisonSettings(page)).toHaveCount(1);
  await expect(comparisonSettings(page)).not.toHaveAttribute('open', '');
  // With no comparison chosen there is nothing to set, so the Settings section is hidden.
  await expect(comparisonSettings(page)).toBeHidden();
  await expect(page.getByRole('button', { name: 'Generate Diagram' })).toHaveCount(1);

  const order = await page.evaluate(() => {
    const selectors = [
      '[data-linear-record-list] .upload-zone',
      '[data-linear-comparison-card]',
      '.basic-settings',
      '[data-linear-advanced-comparison]',
      // UI-12 (Owner decision 2026-10-07): Generate is last in Tab order.
      '.generate-bar'
    ];
    const elements = selectors.map((selector) => document.querySelector(selector));
    return {
      present: elements.every(Boolean),
      ordered: elements.every((element, index) => (
        index === elements.length - 1 || Boolean(
          element.compareDocumentPosition(elements[index + 1])
          & Node.DOCUMENT_POSITION_FOLLOWING
        )
      )),
      pairInRecordList: document.querySelectorAll(
        '[data-linear-record-list] [data-edge-key], [data-linear-record-list] [data-linear-comparison-boundary]'
      ).length
    };
  });
  expect(order).toEqual({ present: true, ordered: true, pairInRecordList: 0 });

  // Scroll only as far as a user must to reach Add: Playwright centers a target
  // that is entirely below the fold, which alone moves the first card out of view.
  await inputAddAction(page).evaluate((button) => button.scrollIntoView({ block: 'nearest' }));
  await inputAddAction(page).click();
  await expect(page.locator('[data-linear-record-card]')).toHaveCount(2);
  await expectInside(firstUploader, settingsPane);
  await page.evaluate(async () => {
    const bound = (await import('./js/services/drawing/inputs.js')).registerInputFileTree.bind(null, (await import('./js/state.js')).state.inputFiles);
    const app = window.__GBDRAW_APP__;
    app.linearSeqs[0].gb = bound(new File(['first'], 'first.gbk', { type: 'text/plain' }));
    app.linearSeqs[1].gb = bound(new File(['second'], 'second.gbk', { type: 'text/plain' }));
  });
  await expect(commands.getByRole('button', {
    name: 'Run LOSAT for all adjacent pairs', exact: true
  })).toBeEnabled();
  await expect(comparisonSettings(page)).not.toHaveAttribute('open', '');
  await expect(page.locator('[data-linear-record-list] [data-edge-key]')).toHaveCount(0);

  for (const width of [1280, 390]) {
    await page.setViewportSize({ width, height: 844 });
    const buttons = commands.getByRole('button');
    await expect(async () => {
      const [run, none, upload] = await buttons.evaluateAll((elements) => (
        elements.map((element) => element.getBoundingClientRect().toJSON())
      ));
      expect(run.y + run.height).toBeLessThanOrEqual(none.y);
      expect(none.y).toBeCloseTo(upload.y, 0);
      expect(none.x + none.width).toBeLessThan(upload.x);
      expect(run.x).toBeCloseTo(none.x, 0);
      expect(run.x + run.width).toBeCloseTo(upload.x + upload.width, 0);
    }).toPass();
    await buttons.first().focus();
    for (const [index, name] of expectedNames.entries()) {
      if (index > 0) await page.keyboard.press('Tab');
      await expect(commands.getByRole('button', { name, exact: true })).toBeFocused();
    }
    await commands.screenshot({ path: testInfo.outputPath(`comparison-actions-${width}.png`) });
  }
});

test('uploader, comparison commands, and native summaries work from the keyboard', { tag: '@pr-smoke' }, async ({ page }) => {
  await openLinear(page);
  await inputAddAction(page).click();

  const uploaders = page.getByRole('button', {
    name: 'Choose GenBank / DDBJ File', exact: true
  });
  const firstUploader = uploaders.nth(0);
  await firstUploader.focus();
  await page.keyboard.press('Tab');
  await page.keyboard.press('Shift+Tab');
  await expectKeyboardFocusIndicator(firstUploader);

  const firstChooserPromise = page.waitForEvent('filechooser');
  await firstUploader.press('Enter');
  await (await firstChooserPromise).setFiles({
    name: 'keyboard-enter.gbk',
    mimeType: 'text/plain',
    buffer: Buffer.from(makeGenbank('KeyboardEnter'))
  });
  await expect(firstUploader).toContainText('keyboard-enter.gbk');

  const secondUploader = uploaders.nth(1);
  const secondChooserPromise = page.waitForEvent('filechooser');
  await secondUploader.press('Space');
  await (await secondChooserPromise).setFiles({
    name: 'keyboard-space.gbk',
    mimeType: 'text/plain',
    buffer: Buffer.from(makeGenbank('KeyboardSpace', 'gct'))
  });
  await expect(secondUploader).toContainText('keyboard-space.gbk');

  const commands = comparisonCommands(page);
  const runLosat = commands.getByRole('button', {
    name: 'Run LOSAT for all adjacent pairs'
  });
  await runLosat.focus();
  await expectKeyboardFocusIndicator(runLosat);
  await page.keyboard.press('Enter');
  await expect(runLosat).toHaveAttribute('aria-pressed', 'true');

  const useUpload = commands.getByRole('button', {
    name: 'Upload BLAST TSV for all adjacent pairs'
  });
  await useUpload.focus();
  await expectKeyboardFocusIndicator(useUpload);
  await page.keyboard.press('Space');
  await expect(useUpload).toHaveAttribute('aria-pressed', 'true');
  await expect(runLosat).toHaveAttribute('aria-pressed', 'false');

  const noComparison = commands.getByRole('button', { name: 'Set no comparison' });
  await noComparison.focus();
  await expectKeyboardFocusIndicator(noComparison);
  await page.keyboard.press('Enter');
  await expect(noComparison).toHaveAttribute('aria-pressed', 'true');

  await runLosat.focus();
  await page.keyboard.press('Space');
  await expect(comparisonSettings(page)).toHaveAttribute('open', '');
  await expect(runLosat).toBeFocused();
  for (const name of ['LOSATN', 'LOSATP', 'TLOSATX']) {
    await expect(page.getByRole('button', { name, exact: true })).toBeVisible();
  }
  const settingsSummary = comparisonSettings(page).locator('summary');
  await settingsSummary.focus();
  await expectKeyboardFocusIndicator(settingsSummary);
  await page.keyboard.press('Enter');
  await expect(comparisonSettings(page)).not.toHaveAttribute('open', '');
  await runLosat.press('Space');
  await expect(runLosat).toBeFocused();
  await expect(comparisonSettings(page)).toHaveAttribute('open', '');

  const losatMode = page.getByRole('group', { name: 'LOSAT Mode' });
  const losatpButton = losatMode.getByRole('button', { name: 'LOSATP', exact: true });
  await losatpButton.focus();
  await expectKeyboardFocusIndicator(losatpButton);
  await page.keyboard.press('Space');
  await expect(losatpButton).toHaveAttribute('aria-pressed', 'true');
  await expect(losatMode.getByRole('button', {
    name: 'LOSATN', exact: true
  })).toHaveAttribute('aria-pressed', 'false');
  const losatpMode = page.getByRole('combobox', { name: 'LOSATP mode' });
  await expect(losatpMode).toBeVisible();
  await expect(losatpMode).toHaveValue('orthogroup');
  await losatpMode.focus();
  await expectKeyboardFocusIndicator(losatpMode);
  await page.keyboard.press('Home');
  await expect(losatpMode).toHaveValue('orthogroup');

  await settingsSummary.focus();
  await page.keyboard.press('Space');
  await expect(comparisonSettings(page)).not.toHaveAttribute('open', '');
  await runLosat.click();
  await expect(comparisonSettings(page)).toHaveAttribute('open', '');
  await expect(losatpButton).toHaveAttribute('aria-pressed', 'true');
  await settingsSummary.click();

  const selectedSummary = selectedPairs(page).locator(':scope > summary');
  await page.keyboard.press('Tab');
  await selectedSummary.focus();
  await expectKeyboardFocusIndicator(selectedSummary);
  await page.keyboard.press('Space');
  await expect(selectedPairs(page)).toHaveAttribute('open', '');

  const pairUpload = selectedPairs(page).getByRole('radio', {
    name: 'Upload BLAST TSV', exact: true
  }).first();
  await pairUpload.focus();
  await expectKeyboardFocusIndicator(pairUpload);
  await page.keyboard.press('Space');
  await expect(pairUpload).toBeChecked();

  await selectedSummary.focus();
  await page.keyboard.press('Enter');
  await expect(selectedPairs(page)).not.toHaveAttribute('open', '');

  const advanced = page.locator(
    'details[data-linear-comparison-disclosure="advanced"]'
  );
  const advancedSummary = advanced.locator('summary');
  await advancedSummary.focus();
  await expectKeyboardFocusIndicator(advancedSummary);
  await page.keyboard.press('Enter');
  await expect(advanced).toHaveAttribute('open', '');
  await page.keyboard.press('Space');
  await expect(advanced).not.toHaveAttribute('open', '');

  const serializedComparisonState = () => page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    const {
      buildConfigData,
      buildEditorStateData,
      buildFeatureStateData,
      buildOrthogroupStateData,
      buildRunStateData,
      buildUiStateData
    } = await import('./js/services/config.js');
    const drawing = (await import('./js/state.js')).state.activeDrawing();
    const serialized = JSON.parse(JSON.stringify({
      config: buildConfigData(drawing),
      ui: buildUiStateData(drawing),
      features: buildFeatureStateData(drawing),
      editorState: buildEditorStateData(drawing),
      orthogroupState: buildOrthogroupStateData(drawing),
      runState: buildRunStateData()
    }));
    const transientKeys = [];
    const visit = (value, path = '') => {
      if (!value || typeof value !== 'object') return;
      Object.entries(value).forEach(([key, child]) => {
        const childPath = path ? `${path}.${key}` : key;
        if (key === 'open' || key.toLowerCase().includes('disclosure')) {
          transientKeys.push(childPath);
        }
        visit(child, childPath);
      });
    };
    visit(serialized);
    return {
      semantic: JSON.parse(JSON.stringify({
        plan: app.linearComparisonPlan,
        program: app.losatProgram,
        blastnTask: app.losat.blastn.task,
        blastpMode: app.losat.blastp.mode,
        filters: {
          bitscore: app.adv.min_bitscore,
          evalue: app.adv.evalue,
          identity: app.adv.identity,
          length: app.adv.alignment_length
        },
        style: app.adv.pairwise_match_style
      })),
      serialized,
      transientKeys
    };
  });
  const beforeDisclosures = await serializedComparisonState();
  expect(beforeDisclosures.transientKeys).toEqual([]);

  const disclosureSummaries = [
    page.locator('details[data-linear-record-options]').first().locator(':scope > summary'),
    settingsSummary,
    selectedSummary,
    advancedSummary
  ];
  for (const summary of disclosureSummaries) {
    await summary.click();
    await summary.click();
  }
  const afterDisclosures = await serializedComparisonState();
  expect(afterDisclosures).toEqual(beforeDisclosures);
});

test('imported comparison resolutions are explicit and create one History entry each', async ({ page }) => {
  test.setTimeout(300000);
  await openLinear(page);
  await inputAddAction(page).click();
  await page.evaluate(async () => {
    const bound = (await import('./js/services/drawing/inputs.js')).registerInputFileTree.bind(null, (await import('./js/state.js')).state.inputFiles);
    const app = window.__GBDRAW_APP__;
    app.linearSeqs[0].gb = bound(new File(['first'], 'first.gbk', { type: 'text/plain' }));
    app.linearSeqs[1].gb = bound(new File(['second'], 'second.gbk', { type: 'text/plain' }));
  });
  await comparisonCommands(page).getByRole('button', {
    name: 'Run LOSAT for all adjacent pairs'
  }).click();

  const setIntent = (disposition, message) => page.evaluate(async ({ next, explanation }) => {
    const { state } = await import('/gbdraw/web/js/state.js');
    Object.assign(state.activeDrawing().importedComparisonIntent, {
      disposition: next,
      action: null,
      message: explanation,
      hasCommittedComparison: true
    });
    await window.Vue.nextTick();
  }, { next: disposition, explanation: message });
  const resolution = page.locator('[data-imported-comparison-resolution]');

  await setIntent(
    'PRESERVED_READ_ONLY',
    'The saved comparison cannot be represented losslessly by current controls.'
  );
  await expect(resolution).toContainText('Saved comparison preserved as read-only');
  const historyBefore = await page.evaluate(() => window.__GBDRAW_HISTORY__.getUndoCount());
  await resolution.getByRole('button', { name: 'Inherit saved comparison' }).click();
  await expect(resolution).toContainText('INHERIT');
  expect(await page.evaluate(() => window.__GBDRAW_HISTORY__.getUndoCount()))
    .toBe(historyBefore + 1);

  await page.locator(
    'input[type="file"][accept*=".gbdraw"]'
  ).setInputFiles({
    name: 'decision-required-comparison.gbdraw',
    mimeType: 'application/octet-stream',
    buffer: await sessionFileBytes(await decisionRequiredComparisonSession())
  });
  // Load lists the comparison that names a resource the Session lacks (OV-951);
  // the Comparisons panel still asks for a decision after Load.
  await answerLoadRepairs(page, [
    'Settings: a saved setting names a file or record this Session does not hold; it is left out.'
  ], 'load', { details: ['drawings[0].renderRequest.comparisons[0]'] });
  await expectSessionLoadedWithoutWarnings(page);
  await expect(resolution).toContainText('Saved comparison needs a decision');
  await expect(resolution).toContainText('missing a required resource');
  await expect(resolution.getByRole('button', { name: 'Inherit saved comparison' }))
    .toHaveCount(0);
  const historyBeforeBlockedGenerate = await page.evaluate(() => (
    window.__GBDRAW_HISTORY__.getUndoCount()
  ));
  await page.getByRole('button', { name: 'Generate Diagram' }).click();
  await expect(page.getByRole('alert', { name: 'Generation Error' })).toContainText(
    'Supply the required value.'
  );
  expect(await page.evaluate(() => window.__GBDRAW_APP__.errorLog)).toMatchObject({
    code: 'COMPARISON_INPUT', operation: 'generate', stage: 'request-validation',
    context: { field: 'comparison', reason: 'REQUIRED' }
  });
  await expect(page.getByRole('region', { name: 'Result Preview' }))
    .toContainText('Last Successful Result');
  await expect(page.getByRole('button', { name: 'SVG', exact: true })).toBeEnabled();
  expect(await page.evaluate(() => window.__GBDRAW_HISTORY__.getUndoCount()))
    .toBe(historyBeforeBlockedGenerate);
  const beforeReplace = await page.evaluate(() => window.__GBDRAW_HISTORY__.getUndoCount());
  await resolution.getByRole('button', { name: 'Replace with current controls' }).click();
  await expect(resolution).toContainText('REPLACE');
  expect(await page.evaluate(() => window.__GBDRAW_HISTORY__.getUndoCount()))
    .toBe(beforeReplace + 1);

  // OV-301: a replacement draft that becomes empty or invalid after Replace is
  // reported with its own diagnostic, not the unclassified fallback.
  await comparisonCommands(page).getByRole('button', { name: 'Set no comparison' }).click();
  await page.getByRole('button', { name: 'Generate Diagram' }).click();
  await expect(page.getByRole('alert', { name: 'Generation Error' })).toContainText(
    'Set up a comparison in the Comparison panel, or choose Clear comparison, then Generate again.',
    { timeout: 180000 }
  );
  expect(await page.evaluate(() => window.__GBDRAW_APP__.errorLog)).toMatchObject({
    code: 'COMPARISON_REPLACEMENT_EMPTY', operation: 'generate', stage: 'request-validation'
  });
  const invalidReplacement = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    await app.setLinearComparisonGlobalAction('losat');
    app.setLinearComparisonLosatMode('blastp');
    app.setLinearComparisonLosatpMode('collinear');
    app.setLinearComparisonGapAction(app.linearComparisonResolution.edges[0].edgeKey, 'losat');
    const undoBefore = window.__GBDRAW_HISTORY__.getUndoCount();
    const result = await app.runAnalysis();
    return { status: result?.status, code: app.errorLog?.code, context: app.errorLog?.context,
      undoAdded: window.__GBDRAW_HISTORY__.getUndoCount() - undoBefore };
  });
  expect(invalidReplacement).toMatchObject({
    status: 'error', code: 'COMPARISON_INPUT', undoAdded: 0, context: { reason: 'SELECTED_PAIRS_NEED_PAIRWISE' }
  });
  await expect(page.getByRole('region', { name: 'Result Preview' }))
    .toContainText('Last Successful Result');
  await expect(resolution).toContainText('REPLACE');

  // D-54 after Replace: an Upload pair without a file asks first. Setting it
  // to No comparison leaves the replacement empty, which is refused.
  const missingTsvDialog = page.getByRole('dialog', { name: 'BLAST TSV missing' });
  const missingTsv = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    app.setLinearComparisonLosatMode('blastn');
    await app.setLinearComparisonGlobalAction('losat');
    const [first, ...rest] = app.linearComparisonResolution.edges.map((edge) => edge.edgeKey);
    app.setLinearComparisonGapAction(first, 'upload');
    rest.forEach((edgeKey) => app.setLinearComparisonGapAction(edgeKey, 'none'));
    const undoBefore = window.__GBDRAW_HISTORY__.getUndoCount();
    const result = await app.runAnalysis();
    return { result, undoAdded: window.__GBDRAW_HISTORY__.getUndoCount() - undoBefore };
  });
  expect(missingTsv).toEqual({ result: { status: 'blocked', reason: 'missing-blast-tsv' }, undoAdded: 0 });
  await expect(missingTsvDialog.locator('[data-missing-blast-tsv-row]')).toHaveText([/#1 → #2/]);
  await expect(missingTsvDialog).toContainText('No file');
  const setToNone = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    const undoBefore = window.__GBDRAW_HISTORY__.getUndoCount();
    const result = await app.resolveMissingBlastTsv('none');
    return { status: result?.status, code: app.errorLog?.code,
      undoAdded: window.__GBDRAW_HISTORY__.getUndoCount() - undoBefore };
  });
  expect(setToNone).toEqual({ status: 'error', code: 'COMPARISON_REPLACEMENT_EMPTY', undoAdded: 1 });
  await expect(missingTsvDialog).toHaveCount(0);
  await expect(resolution).toContainText('REPLACE');

  await setIntent(
    'DECISION_REQUIRED',
    'The saved comparison is incomplete and needs an explicit replacement or clear action.'
  );
  const beforeClear = await page.evaluate(() => window.__GBDRAW_HISTORY__.getUndoCount());
  await resolution.getByRole('button', { name: 'Clear comparison' }).click();
  await expect(resolution).toContainText('CLEAR');
  expect(await page.evaluate(() => window.__GBDRAW_HISTORY__.getUndoCount()))
    .toBe(beforeClear + 1);
  await expect(comparisonCommands(page).getByRole('button', { name: 'Set no comparison' }))
    .toHaveAttribute('aria-pressed', 'true');
});

test('preserved imported comparison generates only after explicit inheritance', async ({ page }) => {
  test.setTimeout(300000);
  await page.goto('/gbdraw/web/index.html', { waitUntil: 'domcontentloaded' });
  await page.waitForFunction(() => window.__GBDRAW_APP__);
  await page.locator(
    'input[type="file"][accept*=".gbdraw"]'
  ).setInputFiles({
    name: 'preserved-comparison.gbdraw',
    mimeType: 'application/octet-stream',
    buffer: await sessionFileBytes(await preservedComparisonSession())
  });
  await expectSessionLoadedWithoutWarnings(page);

  const resolution = page.locator('[data-imported-comparison-resolution]');
  await expect(resolution).toContainText('Saved comparison preserved as read-only');
  const imported = await page.evaluate(() => ({
    intent: JSON.parse(JSON.stringify(window.__GBDRAW_APP__.importedComparisonIntent)),
    result: window.__GBDRAW_APP__.currentResults()[window.__GBDRAW_APP__.selectedResultIndex]?.content,
    undoCount: window.__GBDRAW_HISTORY__.getUndoCount()
  }));
  expect(imported.intent).toMatchObject({
    disposition: 'PRESERVED_READ_ONLY',
    action: null,
    hasCommittedComparison: true
  });
  expect(imported.undoCount).toBe(0);

  // OV-303: Generate before the choice names it instead of the unclassified fallback.
  await page.getByRole('button', { name: 'Generate Diagram' }).click();
  await expect(page.getByRole('alert', { name: 'Generation Error' })).toContainText(
    'Choose how to handle the saved comparison in the Comparison panel, then Generate again.',
    { timeout: 180000 }
  );
  expect(await page.evaluate(() => window.__GBDRAW_APP__.errorLog)).toMatchObject({
    code: 'COMPARISON_CHOICE_REQUIRED', operation: 'generate', stage: 'request-validation'
  });
  expect(await page.evaluate(() => window.__GBDRAW_HISTORY__.getUndoCount())).toBe(0);

  await resolution.getByRole('button', { name: 'Inherit saved comparison' }).click();
  const generated = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    const { getCommittedCanonicalSession } = await import('./js/services/config.js');
    const outcome = await app.runAnalysis();
    const committed = getCommittedCanonicalSession();
    return {
      outcome,
      error: app.errorLog,
      action: app.importedComparisonIntent.action,
      result: app.currentResults()[app.selectedResultIndex]?.content,
      comparisons: committed?.renderRequest?.comparisons,
      undoCount: window.__GBDRAW_HISTORY__.getUndoCount()
    };
  });
  expect(generated.outcome, JSON.stringify(generated.error, null, 2)).toEqual({ status: 'ok' });
  expect(generated.action).toBe('INHERIT');
  expect(generated.result).not.toBe(imported.result);
  expect(generated.comparisons).toHaveLength(2);
  expect(generated.comparisons).toEqual(Array.from({ length: 2 }, () => ({
    kind: 'nucleotideBlast',
    resourceId: 'imported-repeated-comparison',
    queryRecordIndex: 0,
    subjectRecordIndex: 1
  })));
  expect(generated.undoCount).toBe(imported.undoCount + 2);

  const downloadPromise = page.waitForEvent('download');
  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.saveSessionWithTitle()))
    .toMatchObject({ status: 'saved' });
  const download = await downloadPromise;
  const savedSession = await readSessionFile(await download.path());
  const shown = savedDrawing(savedSession, 'linear');
  expect(shown.config.importedComparisonResolution).toEqual({ action: 'INHERIT' });
  expect(shown.renderRequest.comparisons).toEqual(generated.comparisons);
  expect(shown.results[shown.ui.selectedResultIndex].content)
    .toBe(generated.result);
});

test('LOSAT and LOSATP modes own their controls and mixed plans require explicit topology change', async ({ page }) => {
  await openLinear(page);
  await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    app.addLinearSeq();
    app.addLinearSeq();
    await app.setLinearComparisonGlobalAction('losat');
  });
  await expect(comparisonSettings(page)).toHaveAttribute('open', '');
  const losatMode = page.getByRole('group', { name: 'LOSAT Mode' });
  const losatpMode = page.getByRole('combobox', { name: 'LOSATP mode' });

  await expect(losatMode.getByRole('button')).toHaveText(['LOSATN', 'LOSATP', 'TLOSATX']);

  const chooseLosatMode = async (label) => {
    const button = losatMode.getByRole('button', { name: label, exact: true });
    await button.click();
    await expect(button).toHaveAttribute('aria-pressed', 'true');
  };

  const controlCounts = async () => ({
    blastnTask: await page.getByRole('combobox', { name: 'LOSATN task' }).count(),
    gencode: await page.locator(
      'input[aria-label^="LOSAT Gencode for sequence"]'
    ).count(),
    pairwiseHits: await page.getByRole('spinbutton', {
      name: 'Pairwise display max hits per protein'
    }).count(),
    groupHits: await page.getByRole('spinbutton', {
      name: 'Max hits per protein for groups'
    }).count(),
    collinearGap: await page.getByRole('spinbutton', {
      name: 'Collinear max unit gap'
    }).count(),
    matchStyle: await page.getByRole('combobox', {
      name: 'Comparison match style'
    }).count(),
    matchHeight: await page.getByRole('spinbutton', {
      name: 'Comparison match height'
    }).count(),
    // OV-1128 B: under the closed Advanced disclosure.
    paralogLinks: await page.getByRole('spinbutton', {
      name: 'Paralog links per group', exact: true, includeHidden: true
    }).count()
  });
  await chooseLosatMode('LOSATN');
  await expect(losatpMode).toHaveCount(0);
  expect(await controlCounts()).toEqual({
    blastnTask: 1, gencode: 0, pairwiseHits: 0, groupHits: 0, collinearGap: 0,
    matchStyle: 1, matchHeight: 1, paralogLinks: 0
  });
  await expect(page.getByRole('combobox', {
    name: 'LOSATN task'
  }).locator('option')).toHaveText(['megablast', 'blastn', 'dc-megablast']);

  await chooseLosatMode('TLOSATX');
  await expect(losatpMode).toHaveCount(0);
  expect(await controlCounts()).toEqual({
    blastnTask: 0, gencode: 3, pairwiseHits: 0, groupHits: 0, collinearGap: 0,
    matchStyle: 1, matchHeight: 1, paralogLinks: 0
  });
  const recordOptions = page.locator('details[data-linear-record-options]').first();
  const recordSummary = recordOptions.locator(':scope > summary');
  await recordSummary.focus();
  await page.keyboard.press('Tab');
  await page.keyboard.press('Shift+Tab');
  await expectKeyboardFocusIndicator(recordSummary);
  await page.keyboard.press('Enter');
  await expect(recordOptions).toHaveAttribute('open', '');
  await expect(page.getByRole('spinbutton', {
    name: 'LOSAT Gencode for sequence 1'
  })).toBeVisible();
  await page.keyboard.press('Space');
  await expect(recordOptions).not.toHaveAttribute('open', '');

  await chooseLosatMode('LOSATP');
  await expect(losatpMode).toBeVisible();
  await expect(losatpMode.locator('option')).toHaveText([
    'Similarity groups', 'Collinear blocks', 'Pairwise matches'
  ]);
  const proteinCases = [
    ['orthogroup', {
      blastnTask: 0, gencode: 0, pairwiseHits: 0, groupHits: 1, collinearGap: 0,
      matchStyle: 1, matchHeight: 1, paralogLinks: 1
    }],
    // Without similarity groups and with RBH anchors the member limit changes nothing (OV-2302).
    ['collinear', {
      blastnTask: 0, gencode: 0, pairwiseHits: 0, groupHits: 0, collinearGap: 1,
      matchStyle: 1, matchHeight: 1, paralogLinks: 0
    }],
    ['pairwise', {
      blastnTask: 0, gencode: 0, pairwiseHits: 1, groupHits: 0, collinearGap: 0,
      matchStyle: 1, matchHeight: 1, paralogLinks: 0
    }]
  ];
  for (const [value, expected] of proteinCases) {
    await losatpMode.selectOption(value);
    await expect(losatpMode).toHaveValue(value);
    expect(await controlCounts()).toEqual(expected);
    expect(await page.evaluate(() => window.__GBDRAW_APP__.linearComparisonUi.activeLosatpModeKey))
      .toBe(value);
    if (value === 'collinear') {
      const scope = page.getByRole('combobox', {
        name: 'Collinear search between'
      });
      // Collinear shows Search between and Paralog links per group only while
      // it infers orthogroups (OV-2302).
      const infer = page.getByRole('checkbox', { name: 'Build similarity groups with within-record searches', exact: true });
      const paralogLinks = page.getByRole('spinbutton', {
        name: 'Paralog links per group', exact: true, includeHidden: true
      });
      await expect(scope).toHaveCount(0);
      await infer.check();
      await expect(scope).toHaveValue('adjacent');
      await expect(scope.locator('option:checked')).toHaveText('Adjacent pairs');
      await expect(paralogLinks).toHaveCount(1);
      await expect(page.locator('[data-linear-advanced-comparison]'))
        .toContainText('Advanced collinear search');
      await infer.uncheck();
      await expect(paralogLinks).toHaveCount(0);
      await expect(scope).toHaveCount(0);
    }
    if (value === 'orthogroup') {
      await expect(page.locator('[data-linear-advanced-comparison]'))
        .toContainText('Advanced similarity group settings');
    }
  }

  const mixed = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    app.setLinearComparisonLosatMode('blastp');
    app.setLinearComparisonLosatpMode('pairwise');
    const [first, second] = app.linearComparisonResolution.edges;
    app.setLinearComparisonGapAction(first.edgeKey, 'upload');
    app.setLinearComparisonCardFile(first.edgeKey, new File(
      ['A\tB\t100\t30\t0\t0\t1\t30\t1\t30\t1e-20\t90\n'],
      'mixed-upload.tsv',
      { type: 'text/tab-separated-values' }
    ));
    return {
      mode: app.linearComparisonPlan.mode,
      edges: app.linearComparisonResolution.edges.map((edge) => edge.source),
      secondEdge: second.edgeKey
    };
  });
  expect(mixed.mode).toBe('selected');
  expect(mixed.edges).toEqual(['upload', 'losat']);
  await expect(comparisonCard(page).getByRole('status')).toContainText('Custom');
  for (const name of ['Run LOSAT for all adjacent pairs', 'Set no comparison',
    'Upload BLAST TSV for all adjacent pairs']) {
    await expect(comparisonCommands(page).getByRole('button', { name, exact: true }))
      .toHaveAttribute('aria-pressed', 'false');
  }
  for (const modeKey of ['blastn', 'blastp', 'tblastx']) {
    await expect(losatMode.locator(
      `[data-linear-comparison-losat-mode-option="${modeKey}"]`
    )).toBeEnabled();
  }
  await expect(losatpMode.locator('option[value="pairwise"]')).toBeEnabled();
  await expect(losatpMode.locator('option[value="orthogroup"]')).toBeDisabled();
  await expect(losatpMode.locator('option[value="collinear"]')).toBeDisabled();
  expect(await page.evaluate(() => (
    window.__GBDRAW_APP__.setLinearComparisonLosatpMode('collinear')
  ))).toBe(false);
  await expect(losatMode.locator(
    '[data-linear-comparison-losat-mode-option="blastp"]'
  )).toHaveAttribute('aria-pressed', 'true');
  await expect(losatpMode).toHaveValue('pairwise');

  // The disabled options say why; the one way out is the command that compares every pair.
  await expect(losatpMode.locator('option[value="orthogroup"]')).toHaveText('Similarity groups (all adjacent pairs only)');
  await expect(comparisonCard(page).locator('[data-linear-comparison-issues]')).toHaveCount(0);
  // The command needs loaded sequences to compare.
  await page.evaluate((contents) => {
    const app = window.__GBDRAW_APP__;
    app.linearSeqs.forEach((_, index) => app.setLinearSeqPrimaryFile(
      index,
      'gb',
      new File([contents[index % contents.length]], `mixed-record-${index + 1}.gbk`, {
        type: 'text/plain',
        lastModified: index + 1
      })
    ));
  }, [makeGenbank('MixedA'), makeGenbank('MixedB', 'gct')]);
  await comparisonCommands(page).getByRole('button', {
    name: 'Run LOSAT for all adjacent pairs', exact: true
  }).click();
  await expect(comparisonCommands(page).getByRole('button', {
    name: 'Run LOSAT for all adjacent pairs', exact: true
  })).toHaveAttribute('aria-pressed', 'true');
  await expect(losatpMode.locator('option[value="orthogroup"]')).toBeEnabled();
  await expect(losatpMode.locator('option[value="collinear"]')).toBeEnabled();
});

test('LOSAT and LOSATP mode setters preserve inactive drafts, appearance, and filters', async ({ page }) => {
  await openLinear(page);
  const transitions = await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    app.addLinearSeq();
    await app.setLinearComparisonGlobalAction('losat');
    app.setLinearComparisonLosatMode('blastn');
    app.losat.blastn.task = 'dc-megablast';
    app.setLinearComparisonLosatpMode('collinear');
    Object.assign(app.losat.blastp, {
      candidateLimit: 37,
      maxHits: 41,
      orthogroupMemberMaxHits: 43,
      collinearMinAnchors: 7,
      collinearMaxUnitGap: 11,
      collinearUnitMode: 'locus',
      collinearAnchorMode: 'all',
      collinearMergeOrientation: 'strand',
      collinearSearchScope: 'adjacent',
      collinearColorMode: 'orientation_identity'
    });
    Object.assign(app.adv, {
      min_bitscore: 97,
      evalue: '1e-45',
      identity: 76,
      alignment_length: 321,
      pairwise_match_style: 'ribbon',
      comparison_height: 73
    });
    const snapshot = () => JSON.parse(JSON.stringify({
      program: app.losatProgram,
      activeLosatMode: app.linearComparisonUi.activeLosatModeKey,
      activeLosatpMode: app.linearComparisonUi.activeLosatpModeKey,
      blastnTask: app.losat.blastn.task,
      blastpMode: app.losat.blastp.mode,
      blastpDraft: {
        candidateLimit: app.losat.blastp.candidateLimit,
        maxHits: app.losat.blastp.maxHits,
        orthogroupMemberMaxHits: app.losat.blastp.orthogroupMemberMaxHits,
        collinearMinAnchors: app.losat.blastp.collinearMinAnchors,
        collinearMaxUnitGap: app.losat.blastp.collinearMaxUnitGap,
        collinearUnitMode: app.losat.blastp.collinearUnitMode,
        collinearAnchorMode: app.losat.blastp.collinearAnchorMode,
        collinearMergeOrientation: app.losat.blastp.collinearMergeOrientation,
        collinearSearchScope: app.losat.blastp.collinearSearchScope,
        collinearColorMode: app.losat.blastp.collinearColorMode
      },
      filters: {
        bitscore: app.adv.min_bitscore,
        evalue: app.adv.evalue,
        identity: app.adv.identity,
        length: app.adv.alignment_length
      },
      appearance: {
        style: app.adv.pairwise_match_style,
        height: app.adv.comparison_height
      }
    }));
    const losatn = snapshot();
    const selectedLosatp = app.setLinearComparisonLosatMode('blastp');
    const selectedCollinear = app.setLinearComparisonLosatpMode('collinear');
    const collinear = snapshot();
    const selectedLosatn = app.setLinearComparisonLosatMode('blastn');
    const restoredLosatn = snapshot();
    const restoredLosatp = app.setLinearComparisonLosatMode('blastp');
    const restoredCollinear = snapshot();
    return {
      selectedLosatp,
      selectedCollinear,
      selectedLosatn,
      restoredLosatp,
      losatn,
      collinear,
      restoredLosatn,
      restoredCollinear
    };
  });

  expect(transitions.selectedLosatp).toBe(true);
  expect(transitions.selectedCollinear).toBe(true);
  expect(transitions.selectedLosatn).toBe(true);
  expect(transitions.restoredLosatp).toBe(true);
  expect(transitions.collinear).toMatchObject({
    program: 'blastp',
    activeLosatMode: 'blastp',
    activeLosatpMode: 'collinear',
    blastpMode: 'collinear'
  });
  expect(transitions.restoredLosatn).toMatchObject({
    program: 'blastn',
    activeLosatMode: 'blastn',
    activeLosatpMode: 'collinear',
    blastpMode: 'collinear'
  });
  expect(transitions.restoredCollinear).toMatchObject({
    program: 'blastp',
    activeLosatMode: 'blastp',
    activeLosatpMode: 'collinear',
    blastpMode: 'collinear'
  });
  for (const key of ['blastnTask', 'blastpDraft', 'filters', 'appearance']) {
    expect(transitions.collinear[key]).toEqual(transitions.losatn[key]);
    expect(transitions.restoredLosatn[key]).toEqual(transitions.losatn[key]);
    expect(transitions.restoredCollinear[key]).toEqual(transitions.losatn[key]);
  }
});

test('comparison controls drive appearance and current Session round trips', { tag: '@comparison-contract' }, async ({ page }) => {
  test.setTimeout(600000);
  await openLinear(page);
  await page.evaluate(async (records) => {
    const app = window.__GBDRAW_APP__;
    if (app.linearSeqs.length < 2) app.addLinearSeq();
    records.forEach((content, index) => app.setLinearSeqPrimaryFile(
      index,
      'gb',
      new File([content], `ui04-record-${index + 1}.gbk`, {
        type: 'text/plain',
        lastModified: index + 1
      })
    ));
    Object.assign(app.form, {
      legend: 'none',
      show_gc: false,
      show_skew: false,
      show_depth: false,
      show_labels_linear: 'none'
    });
    await app.setLinearComparisonGlobalAction('losat');
    app.setLinearComparisonLosatMode('blastp');
    app.setLinearComparisonLosatpMode('pairwise');
  }, [makeGenbank('Ui04A', 'atg'), makeGenbank('Ui04B', 'gct')]);

  await expect(comparisonSettings(page)).toHaveAttribute('open', '');
  const advanced = page.locator(
    'details[data-linear-comparison-disclosure="advanced"]'
  );
  const candidate = page.getByRole('spinbutton', { name: 'LOSATP Max target seqs' });
  const pairwiseMax = page.getByRole('spinbutton', {
    name: 'Pairwise display max hits per protein'
  });
  const memberHits = page.getByRole('spinbutton', { name: 'Max hits per protein for groups' });
  const losatpMode = page.getByRole('combobox', { name: 'LOSATP mode' });
  const matchStyle = page.getByRole('combobox', { name: 'Comparison match style' });
  const matchHeight = page.getByRole('spinbutton', { name: 'Comparison match height' });

  await expect(candidate).toBeVisible();
  await expect(candidate).toHaveAttribute('placeholder', 'Unbounded');
  await candidate.fill('17');
  await candidate.focus();
  await expectKeyboardFocusIndicator(candidate);
  await pairwiseMax.fill('3');
  await matchHeight.fill('45');
  await matchStyle.focus();
  await page.keyboard.press('Home');
  await expect(matchStyle).toHaveValue('ribbon');
  await page.keyboard.press('ArrowDown');
  await expect(matchStyle).toHaveValue('curve');

  await losatpMode.selectOption('orthogroup');
  await expect(candidate).toBeVisible();
  await expect(candidate).toHaveValue('');
  await expect(memberHits).toHaveValue('');
  await candidate.fill('19');
  await memberHits.fill('7');
  await expect(matchStyle).toHaveValue('curve');
  await expect(matchHeight).toHaveValue('45');

  await losatpMode.selectOption('collinear');
  await expect(candidate).toBeVisible();
  // Unbounded like the CLI; the group controls show only with groups (OV-2302).
  await expect(candidate).toHaveValue('');
  const inference = page.getByRole('checkbox', { name: 'Build similarity groups with within-record searches' });
  const searchBetween = page.getByRole('combobox', { name: 'Collinear search between' });
  await expect(inference).not.toBeChecked();
  await expect(memberHits).toHaveCount(0);
  await expect(searchBetween).toHaveCount(0);
  await candidate.fill('23');
  await inference.check();
  await expect(memberHits).toHaveValue('');
  await memberHits.fill('11');
  await advanced.locator('summary').click();
  await page.getByRole('combobox', { name: 'Collinear search between' }).selectOption('all');
  await page.getByRole('combobox', { name: 'Collinear color mode' })
    .selectOption('orientation_identity');
  await page.getByRole('combobox', { name: 'Collinear unit mode' }).selectOption('locus');
  await page.getByRole('combobox', { name: 'Collinear anchor mode' }).selectOption('all');
  await page.getByRole('combobox', { name: 'Collinear merge orientation' })
    .selectOption('strand');

  await losatpMode.selectOption('pairwise');
  await expect(pairwiseMax).toHaveValue('3');
  await expect(candidate).toHaveValue('17');
  await losatpMode.selectOption('orthogroup');
  await expect(candidate).toHaveValue('19');
  await expect(memberHits).toHaveValue('7');
  await losatpMode.selectOption('collinear');
  await expect(candidate).toHaveValue('23');
  await expect(memberHits).toHaveValue('11');
  await expect(inference).toBeChecked();
  await expect(page.getByRole('combobox', { name: 'Collinear unit mode' })).toHaveValue('locus');
  await expect(page.getByRole('combobox', { name: 'Collinear anchor mode' })).toHaveValue('all');
  await expect(page.getByRole('combobox', {
    name: 'Collinear merge orientation'
  })).toHaveValue('strand');

  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    const edge = app.linearComparisonResolution.edges[0];
    app.setLinearComparisonCardFile(edge.edgeKey, new File([
      'Ui04A\tUi04B\t95\t80\t4\t0\t1\t80\t5\t84\t1e-40\t160\n'
    ], 'ui04-comparison.tsv', {
      type: 'text/tab-separated-values',
      lastModified: 80
    }));
  });
  await expect(candidate).toHaveCount(0);
  await expect(matchStyle).toBeVisible();

  const renderAppearance = async (style, height) => evaluateWithRetainedPromise(page, async ({ style_, height_ }) => {
    const app = window.__GBDRAW_APP__;
    app.adv.pairwise_match_style = style_;
    app.adv.comparison_height = height_;
    const result = await app.runAnalysis();
    const content = String(app.currentResults()[app.selectedResultIndex]?.content || '');
    const svg = new DOMParser().parseFromString(content, 'image/svg+xml');
    const match = svg.querySelector('[data-gbdraw-match-id]');
    return {
      result,
      error: app.errorLog,
      style: match?.getAttribute('data-pairwise-match-style') || '',
      path: match?.getAttribute('d') || '',
      matchCount: svg.querySelectorAll('[data-gbdraw-match-id]').length
    };
  }, { style_: style, height_: height });

  const ribbon = await renderAppearance('ribbon', 35);
  expect(ribbon.result, JSON.stringify(ribbon.error, null, 2)).toEqual({ status: 'ok' });
  expect(ribbon.style).toBe('ribbon');
  expect(ribbon.matchCount).toBeGreaterThan(0);

  const curve = await renderAppearance('curve', 35);
  expect(curve.result, JSON.stringify(curve.error, null, 2)).toEqual({ status: 'ok' });
  expect(curve.style).toBe('curve');
  expect(curve.path).not.toBe(ribbon.path);
  expect(curve.path).toContain('C');

  const taller = await renderAppearance('curve', 85);
  expect(taller.result, JSON.stringify(taller.error, null, 2)).toEqual({ status: 'ok' });
  expect(taller.style).toBe('curve');
  expect(taller.path).not.toBe(curve.path);

  await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    await app.setLinearComparisonGlobalAction('losat');
    app.setLinearComparisonLosatMode('blastp');
    app.setLinearComparisonLosatpMode('collinear');
    app.sessionTitle = 'ui04-comparison-controls';
  });
  const sessionDownloadPromise = page.waitForEvent('download', { timeout: 180000 });
  const saveResult = await evaluateWithRetainedPromise(page, () => (
    window.__GBDRAW_APP__.saveSessionWithTitle()
  ));
  expect(saveResult).toMatchObject({ status: 'saved' });
  const sessionDownload = await sessionDownloadPromise;
  const sessionPath = await sessionDownload.path();
  const sessionBuffer = readFileSync(sessionPath);
  const session = await readSessionFile(sessionPath);
  expect(savedDrawing(session, 'linear').config.losat.blastp).toMatchObject({
    mode: 'collinear',
    candidateLimit: 23,
    maxHits: 3,
    orthogroupMemberMaxHits: 11,
    collinearInferOrthogroups: true,
    hitLimitsByMode: { orthogroup: { candidateLimit: 19, orthogroupMemberMaxHits: 7 } },
    collinearUnitMode: 'locus',
    collinearAnchorMode: 'all',
    collinearMergeOrientation: 'strand',
    collinearSearchScope: 'all',
    collinearColorMode: 'orientation_identity'
  });
  expect(savedDrawing(session, 'linear').config.adv).toMatchObject({
    pairwise_match_style: 'curve',
    comparison_height: 85
  });

  await page.reload({ waitUntil: 'domcontentloaded' });
  await page.waitForFunction(() => window.__GBDRAW_APP__);
  await page.locator(
    'input[type="file"][accept*=".gbdraw"]'
  ).setInputFiles({
    name: sessionDownload.suggestedFilename(),
    mimeType: 'application/gzip',
    buffer: sessionBuffer
  });
  await expectSessionLoadedWithoutWarnings(page, { timeout: 180000 });
  await page.waitForFunction(() => {
    const app = window.__GBDRAW_APP__;
    return app?.mode === 'linear'
      && app?.losatProgram === 'blastp'
      && app?.losat?.blastp?.mode === 'collinear'
      && app?.losat?.blastp?.collinearAnchorMode === 'all';
  }, null, { timeout: 180000 });
  expect(await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    return {
      candidate: app.losat.blastp.candidateLimit,
      pairwise: app.losat.blastp.maxHits,
      member: app.losat.blastp.orthogroupMemberMaxHits,
      unit: app.losat.blastp.collinearUnitMode,
      anchor: app.losat.blastp.collinearAnchorMode,
      merge: app.losat.blastp.collinearMergeOrientation,
      scope: app.losat.blastp.collinearSearchScope,
      color: app.losat.blastp.collinearColorMode,
      style: app.adv.pairwise_match_style,
      height: app.adv.comparison_height
    };
  })).toEqual({
    candidate: 23,
    pairwise: 3,
    member: 11,
    unit: 'locus',
    anchor: 'all',
    merge: 'strand',
    scope: 'all',
    color: 'orientation_identity',
    style: 'curve',
    height: 85
  });
  await losatpMode.selectOption('orthogroup');
  await expect(candidate).toHaveValue('19');
  await expect(memberHits).toHaveValue('7');
  await losatpMode.selectOption('collinear');
  await expect(candidate).toHaveValue('23');
  await expect(memberHits).toHaveValue('11');
  await expect(inference).toBeChecked();
  await candidate.fill('');
  await memberHits.fill('');
  await losatpMode.selectOption('orthogroup');
  await expect(candidate).toHaveValue('19');
  await losatpMode.selectOption('collinear');
  await expect(candidate).toHaveValue('');
  await expect(memberHits).toHaveValue('');

  await page.getByRole('button', { name: 'Reset Settings', exact: true }).click();
  await page.locator('[data-choice-prompt] [data-choice-prompt-action="reset"]').click();
  await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    await app.setLinearComparisonGlobalAction('losat');
    app.setLinearComparisonLosatMode('blastp');
  });
  await expect(losatpMode).toHaveValue('orthogroup');
  await expect(candidate).toHaveValue('');
  await expect(memberHits).toHaveValue('');
  await losatpMode.selectOption('collinear');
  await expect(candidate).toHaveValue('');
  await expect(inference).not.toBeChecked();
  await expect(memberHits).toHaveCount(0);
});

const configureLinearRecords = (page, records) => page.evaluate((contents) => {
  const app = window.__GBDRAW_APP__;
  app.setLinearInputType('gb');
  while (app.linearSeqs.length < contents.length) app.addLinearSeq();
  contents.forEach((content, index) => app.setLinearSeqPrimaryFile(
    index,
    'gb',
    new File([content], `error-record-${index + 1}.gbk`, {
      type: 'text/plain',
      lastModified: index + 1
    })
  ));
}, records);

// OV-3351, OV-3462, OV-3463: a cleared number field holds one blank, null, through History, Save and Load: a
// drawing setting, a Depth series tick and a card's TLOSATX gencode stay blank, and the gencode keeps its mark.
test('cleared number fields stay blank through Undo, Redo, Save and Load', async ({ page }) => {
  test.setTimeout(300000);
  // Tall enough that the card's options, with the gencode field, show whole in the screenshot.
  await page.setViewportSize({ width: 1280, height: 1600 });
  await openLinear(page);
  await configureLinearRecords(page, [makeGenbank('BlankA'), makeGenbank('BlankB')]);
  const cardUid = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    await app.setLinearComparisonGlobalAction('losat');
    app.setLinearComparisonLosatMode('tblastx');
    app.setLinearSourceDepthFile(app.linearSourceGroups[0], 0,
      new File(['position\tdepth\n1\t10\n'], 'blank-depth.tsv', { type: 'text/tab-separated-values', lastModified: 3 }));
    return app.linearSeqs[1].uid;
  });
  const options = page.locator(`details[data-linear-record-options="${cardUid}"]`);
  const mark = options.locator(':scope > summary');
  const gencode = page.getByRole('spinbutton', { name: 'LOSAT Gencode for sequence 2', exact: true });
  const tick = page.locator('[data-linear-depth-settings]').getByRole('spinbutton', { name: 'Depth large tick', exact: true });
  const legendFont = page.getByRole('spinbutton', { name: 'Legend font size', exact: true });
  const fields = [gencode, tick, legendFont];
  /** Each field shows, in the order of `fields`. */
  const shown = () => Promise.all(fields.map((field) => field.inputValue()));
  const held = () => page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    return [app.linearSeqs[1].losat_gencode, app.adv.depth_tracks[0].large_tick_interval, app.adv.legend_font_size];
  });
  // Opens the disclosures that hold the fields (a closed one hides them from their role).
  const reveal = () => page.evaluate(() => {
    const selectors = ['[data-linear-gencode-input]', '[data-linear-depth-settings] input[aria-label="Depth large tick"]',
      'input[aria-label="Legend font size"]'];
    for (const field of document.querySelectorAll(selectors.join(','))) {
      for (let node = field.closest('details'); node; node = node.parentElement?.closest('details')) node.open = true;
    }
  });
  const type = async (field, text) => { await field.fill(text); await field.blur(); };
  const undo = () => evaluateWithRetainedPromise(page, () => window.__GBDRAW_HISTORY__.undo());
  const redo = () => evaluateWithRetainedPromise(page, () => window.__GBDRAW_HISTORY__.redo());

  await reveal();
  for (const [field, text] of [[gencode, '11'], [tick, '500'], [legendFont, '21']]) await type(field, text);
  for (const field of fields) await type(field, '');
  await expect.poll(shown).toEqual(['', '', '']);
  await expect(mark).toContainText('Gencode required');
  // Undo of a later edit of the other card installs the cards as they were: the cleared gencode stays blank.
  await type(page.getByRole('spinbutton', { name: 'LOSAT Gencode for sequence 1', exact: true }), '4');
  await undo();
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.linearSeqs[0].losat_gencode)).toBe(1);
  await gencode.scrollIntoViewIfNeeded();
  await options.screenshot({ path: test.info().outputPath('card-after-undo.png') });
  await expect.poll(shown).toEqual(['', '', '']);
  await expect(mark).toContainText('Gencode required');
  expect(await held()).toEqual([null, null, null]);
  await undo();
  await undo();
  await undo();
  await expect.poll(shown).toEqual(['11', '500', '21']);
  await redo();
  await redo();
  await redo();
  await expect.poll(shown).toEqual(['', '', '']);
  expect(await held()).toEqual([null, null, null]);

  const download = page.waitForEvent('download', { timeout: 60000 });
  await evaluateWithRetainedPromise(page, async () => {
    window.__GBDRAW_APP__.sessionTitle = 'cleared-number-fields';
    await window.__GBDRAW_APP__.saveSessionWithTitle();
  });
  const savedPath = await (await download).path();
  await page.reload({ waitUntil: 'domcontentloaded' });
  await page.waitForFunction(() => window.__GBDRAW_APP__);
  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(savedPath);
  await expectSessionLoadedWithoutWarnings(page);
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.mode)).toBe('linear');
  await reveal();
  await expect.poll(shown).toEqual(['', '', '']);
  expect(await held()).toEqual([null, null, null]);
  await expect(mark).toContainText('Gencode required');
});

test('structured comparison errors open and focus their owning disclosure', async ({ page }) => {
  test.setTimeout(300000);
  await openLinear(page);

  const configureRecords = (records) => configureLinearRecords(page, records);

  // D-54: an Upload pair without a file asks at Generate instead of failing;
  // Choose opens its disclosure and its file chooser.
  await configureRecords([makeGenbank('ErrorA'), makeGenbank('ErrorB', 'gct')]);
  const missingUpload = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    await app.setLinearComparisonGlobalAction('losat');
    const edgeKey = app.linearComparisonResolution.edges[0].edgeKey;
    app.setLinearComparisonGapAction(edgeKey, 'upload');
    document.querySelector('[data-linear-comparison-disclosure="selected-pairs"]')?.removeAttribute('open');
    const result = await app.runAnalysis();
    return {
      result,
      errorCode: app.errorLog?.code ?? null,
      issueCodes: app.linearComparisonResolution.errors.map((issue) => issue.code),
      edgeKey
    };
  });
  expect(missingUpload.result).toEqual({ status: 'blocked', reason: 'missing-blast-tsv' });
  expect(missingUpload.errorCode).toBeNull();
  expect(missingUpload.issueCodes).toEqual(['missing-upload']);
  // The one issue list names the pair and offers the action that fixes it.
  const missingIssue = comparisonCard(page).getByRole('group', { name: 'Comparison issues' })
    .locator('[data-linear-comparison-issue="missing-upload"]');
  await expect(missingIssue).toContainText('#1 → #2: No BLAST file.');
  const missingTsvDialog = page.getByRole('dialog', { name: 'BLAST TSV missing' });
  const rowChooserOpened = page.waitForEvent('filechooser');
  await missingTsvDialog.getByRole('button', { name: 'Choose file for the BLAST TSV of #1 → #2' }).click();
  // The dialog opens the pair's own uploader (one file path with its History step).
  expect(await (await rowChooserOpened).element().getAttribute('aria-label')).toBe('BLAST TSV for #1 to #2');
  await missingTsvDialog.getByRole('button', { name: 'Cancel' }).click();
  await expect(missingTsvDialog).toHaveCount(0);
  // Choose file in the issue opens the pair's file chooser, the Selected pairs
  // disclosure, and focuses the pair's file control; its name carries the pair.
  const issueChooserOpened = page.waitForEvent('filechooser');
  await missingIssue.getByRole('button', { name: 'Choose file for #1 → #2', exact: true }).click();
  expect(await (await issueChooserOpened).element().getAttribute('aria-label')).toBe('BLAST TSV for #1 to #2');
  await expect(selectedPairs(page)).toHaveAttribute('open', '');
  const missingPair = page.locator(`[data-edge-key="${missingUpload.edgeKey}"]`);
  expect(await missingPair.evaluate((element) => (
    element.contains(document.activeElement)
    && Boolean(document.activeElement?.closest('[data-linear-comparison-pair-upload]'))
  ))).toBe(true);

  // Another issue keeps its typed error and focus, even with an Upload pair
  // without a file: No comparison would not let the run succeed.
  await page.reload({ waitUntil: 'domcontentloaded' });
  await page.waitForFunction(() => window.__GBDRAW_APP__);
  await showDrawing(page, { kind: 'linear' });
  await configureRecords([makeGenbank('ErrorA'), makeGenbank('ErrorB', 'gct'), makeGenbank('ErrorC', 'gga')]);
  const selectedCollinear = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    await app.setLinearComparisonGlobalAction('losat');
    app.setLinearComparisonLosatMode('blastp');
    app.setLinearComparisonLosatpMode('collinear');
    const [losatEdgeKey, uploadEdgeKey] = app.linearComparisonResolution.edges.map((edge) => edge.edgeKey);
    app.setLinearComparisonGapAction(losatEdgeKey, 'losat');
    app.setLinearComparisonGapAction(uploadEdgeKey, 'upload');
    document.querySelector('[data-linear-comparison-disclosure="settings"]')?.removeAttribute('open');
    const result = await app.runAnalysis();
    return {
      result,
      reason: app.errorLog?.context?.reason,
      issueCodes: app.linearComparisonResolution.errors.map((issue) => issue.code)
    };
  });
  expect(selectedCollinear.result.status).toBe('error');
  expect(selectedCollinear.reason).toBe('SELECTED_PAIRS_NEED_PAIRWISE');
  // The Generate error names the pair whose source breaks the LOSATP mode.
  await expect(page.getByRole('alert', { name: 'Generation Error' })).toContainText('Pair: #2 to #3. Similarity groups and Collinear blocks compare every adjacent pair with LOSAT, so they do not run on pairs set one by one in Selected pairs.');
  expect(selectedCollinear.issueCodes).toEqual(['selected-losat-requires-pairwise', 'missing-upload']);
  await expect(missingTsvDialog).toHaveCount(0);
  await expect(comparisonSettings(page)).toHaveAttribute('open', '');
  await expect(page.getByRole('combobox', { name: 'LOSATP mode' })).toBeFocused();

  // The issue names the pair whose source broke the LOSATP mode, the
  // status region counts the issues, and Show in Comparison reaches the cause.
  const issues = comparisonCard(page).getByRole('group', { name: 'Comparison issues' });
  await expect(issues.locator('[data-linear-comparison-issue="selected-losat-requires-pairwise"]'))
    .toContainText('Pair #2 → #3 is set to Upload BLAST TSV, so not every pair runs LOSAT.');
  await expect(comparisonCard(page).locator('[data-linear-comparison-status]'))
    .toContainText('2 issues to fix before Generate');
  await comparisonSettings(page).evaluate((details) => { details.open = false; });
  await page.getByRole('alert', { name: 'Generation Error' })
    .getByRole('button', { name: 'Show in Comparison', exact: true }).click();
  await expect(comparisonSettings(page)).toHaveAttribute('open', '');
  await expect(page.getByRole('combobox', { name: 'LOSATP mode' })).toBeFocused();

  // Each setting the issue list changes is one Undo step that restores it.
  const history = () => page.evaluate(() => ({ count: window.__GBDRAW_HISTORY__.getUndoCount(),
    label: window.__GBDRAW_HISTORY__.timeline().undo[0]?.label, mode: window.__GBDRAW_APP__.linearComparisonUi.activeLosatpModeKey,
    plan: window.__GBDRAW_APP__.linearComparisonPlan.mode }));
  const settled = () => expect.poll(() => page.evaluate(() => !window.__GBDRAW_HISTORY__.mutationPending())).toBe(true);
  const before = await history();
  await issues.getByRole('button', { name: 'Use Pairwise matches', exact: true }).click();
  await settled();
  expect(await history()).toEqual({ count: before.count + 1, label: 'Change setting', mode: 'pairwise', plan: 'selected' });
  await evaluateWithRetainedPromise(page, () => window.__GBDRAW_HISTORY__.undo());
  expect(await history()).toEqual(before);
  await issues.getByRole('button', { name: 'Run LOSAT for all adjacent pairs', exact: true }).click();
  await settled();
  expect(await history()).toEqual({ count: before.count + 1, label: 'Change comparisons', mode: 'collinear', plan: 'adjacent' });
  // A LOSAT runtime failure has no pair issue: Show in Comparison opens
  // Settings at Execution, also for a threaded trap after its retries,
  // which Serial or Auto may run (OV-3327).
  await expect(issues).toHaveCount(0);
  for (const error of [{ code: 'LOSAT_THREADING_UNAVAILABLE', stage: 'comparison' }, { code: 'LOSAT_RUNTIME', stage: 'comparison' },
    { code: 'LOSAT_RUNTIME', operation: 'generate', stage: 'losat', context: { reason: 'THREADED_TRAP' } }]) {
    await comparisonSettings(page).evaluate((details) => { details.open = false; });
    await page.evaluate((errorLog) => { window.__GBDRAW_APP__.errorLog = errorLog; }, error);
    await page.getByRole('button', { name: 'Show in Comparison', exact: true }).click();
    await expect(comparisonSettings(page)).toHaveAttribute('open', '');
    await expect(page.getByRole('combobox', { name: 'LOSAT execution' })).toBeFocused();
  }
  // OV-3317, OV-3327: LOSAT said why it stopped (an option it refused), or LOSAT trapped: the same search stops the
  // same way, so Show in Comparison opens Settings at the LOSAT mode in use, not at Execution, and Retry Generate is
  // not offered.
  for (const context of [{ reason: 'FAILED', losatMessage: 'BLAST query/options error: No hits are being saved' }, { reason: 'TRAP' }]) {
    await comparisonSettings(page).evaluate((details) => { details.open = false; });
    await page.evaluate((errorContext) => {
      window.__GBDRAW_APP__.errorLog = { code: 'LOSAT_RUNTIME', operation: 'generate', stage: 'losat', context: errorContext };
    }, context);
    await page.getByRole('button', { name: 'Show in Comparison', exact: true }).click();
    await expect(comparisonSettings(page)).toHaveAttribute('open', '');
    await expect(page.locator('[data-linear-comparison-losat-mode-option][aria-pressed="true"]')).toBeFocused();
    await expect(page.getByRole('button', { name: 'Retry Generate', exact: true })).toHaveCount(0);
  }
  await page.evaluate(() => { window.__GBDRAW_APP__.errorLog = null; });
  await evaluateWithRetainedPromise(page, () => window.__GBDRAW_HISTORY__.undo());
  expect(await history()).toEqual(before);
});

// OV-3326: a TLOSATX genetic code LOSAT does not read. The card lists the tables LOSAT reads beside the typed code
// (an empty field, which searches with LOSAT's default table 1, asks for one), and the refusal's Show in Comparison
// focuses that card's LOSAT Gencode, found by the card's identity, with no Retry.
test('a TLOSATX genetic code LOSAT does not read is marked on its card, and Show in Comparison focuses it', async ({ page }) => {
  await openLinear(page);
  await configureLinearRecords(page, [makeGenbank('CodeA'), makeGenbank('CodeB', 'gct')]);
  const cardUid = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    await app.setLinearComparisonGlobalAction('losat');
    app.setLinearComparisonLosatMode('tblastx');
    return app.linearSeqs[1].uid;
  });
  const options = page.locator(`details[data-linear-record-options="${cardUid}"]`);
  const mark = options.locator(':scope > summary');
  const gencode = page.getByRole('spinbutton', { name: 'LOSAT Gencode for sequence 2', exact: true });
  await options.evaluate((details) => { details.open = true; });
  await gencode.fill('32');
  await expect(gencode).toHaveAttribute('aria-invalid', 'true');
  await expect(mark).toContainText('Genetic codes LOSAT reads: 1–6, 9–16, 21–31, 33.');
  await expect(mark).not.toContainText('Gencode required');
  await gencode.fill('');
  await expect(gencode).not.toHaveAttribute('aria-invalid', 'true');
  await expect(mark).toContainText('Gencode required');
  await gencode.fill('11');
  await expect(gencode).not.toHaveAttribute('aria-invalid', 'true');
  await expect(mark).not.toContainText('Genetic codes LOSAT reads');
  await expect(mark).not.toContainText('Gencode required');
  await options.evaluate((details) => { details.open = false; });
  await page.evaluate((uid) => {
    window.__GBDRAW_APP__.errorLog = { code: 'COMPARISON_INPUT', operation: 'generate', stage: 'comparison',
      context: { reason: 'GENETIC_CODE', field: 'losat_gencode', inputOrdinal: 2, cardUid: uid } };
  }, cardUid);
  await page.getByRole('alert', { name: 'Generation Error' }).getByRole('button', { name: 'Show in Comparison', exact: true }).click();
  await expect(options).toHaveAttribute('open', '');
  await expect(gencode).toBeFocused();
  await expect(page.getByRole('button', { name: 'Retry Generate', exact: true })).toHaveCount(0);
});

// OV-3317, OV-3327: Circular's comparison rings have no issue list. A LOSAT failure that repeats (a refusal, a trap)
// offers Show in Comparison, which opens Pairwise Comparisons, where the LOSAT options and the comparison files are;
// so does a ring or Reference gencode LOSAT does not read (OV-3326). Another comparison error keeps its actions
// without it.
test('in Circular, a LOSAT failure that repeats shows Pairwise Comparisons', async ({ page }) => {
  await page.goto('/gbdraw/web/index.html', { waitUntil: 'domcontentloaded' });
  await page.waitForFunction(() => window.__GBDRAW_APP__);
  await showDrawing(page, { kind: 'circular' });
  const section = page.locator('[data-setting="pairwise-comparisons"]');
  const show = page.getByRole('alert', { name: 'Generation Error' }).getByRole('button', { name: 'Show in Comparison', exact: true });
  for (const error of [
    { code: 'LOSAT_RUNTIME', operation: 'generate', stage: 'losat', context: { reason: 'FAILED', losatMessage: 'Unknown genetic code 99' } },
    { code: 'LOSAT_RUNTIME', operation: 'generate', stage: 'losat', context: { reason: 'TRAP' } },
    { code: 'COMPARISON_INPUT', operation: 'generate', stage: 'comparison',
      context: { reason: 'GENETIC_CODE', field: 'conservation_losat_gencodes', inputOrdinal: 1 } },
    { code: 'COMPARISON_INPUT', operation: 'generate', stage: 'comparison', context: { reason: 'GENETIC_CODE', field: 'reference_gencode' } }
  ]) {
    await section.locator(':scope > details').evaluate((details) => { details.open = false; });
    await page.evaluate((errorLog) => { window.__GBDRAW_APP__.errorLog = errorLog; }, error);
    await show.click();
    await expect(section.locator(':scope > details')).toHaveAttribute('open', '');
    await expect(section.locator(':scope > details > summary')).toBeFocused();
    await expect(page.getByRole('button', { name: 'Retry Generate', exact: true })).toHaveCount(0);
  }
  await page.evaluate(() => {
    window.__GBDRAW_APP__.errorLog = { code: 'COMPARISON_INPUT', operation: 'generate', stage: 'comparison' };
  });
  await expect(page.getByRole('button', { name: 'Retry Generate', exact: true })).toBeVisible();
  await expect(show).toHaveCount(0);
});

// Two uploaded GenBank records joined by one uploaded-table comparison (CO-06).
// The same paths while the settings pane shows the icon rail: the Comparison
// section is docked beside the rail and the control is brought into view inside it.
test('with the icon rail, comparison issues and pair actions show their control in the docked Comparison section', async ({ page }) => {
  test.setTimeout(300000);
  await page.setViewportSize({ width: 1600, height: 1000 });
  await openLinear(page);
  const pane = page.locator('.settings-pane');
  const closeSection = page.getByRole('button', { name: 'Close section', exact: true });
  const railAlone = async () => {
    if (await closeSection.count()) await closeSection.click();
    await expect(pane).not.toHaveAttribute('data-settings-docked');
  };
  // The focused control is inside the docked panel's view.
  const focusInPanel = () => page.evaluate(() => {
    const area = document.querySelector('.settings-scroll').getBoundingClientRect();
    const box = document.activeElement.getBoundingClientRect();
    return box.height > 0 && box.top >= area.top - 1 && box.bottom <= area.bottom + 1;
  });
  await page.getByRole('button', { name: 'Collapse settings to icons', exact: true }).click();
  await expect(pane).toHaveAttribute('data-settings-display', 'rail');

  // Choose file in an issue: the pair's file chooser, the Selected pairs disclosure, the pair's file control.
  await configureLinearRecords(page, [makeGenbank('ErrorA'), makeGenbank('ErrorB', 'gct')]);
  const edgeKey = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    await app.setLinearComparisonGlobalAction('losat');
    const key = app.linearComparisonResolution.edges[0].edgeKey;
    app.setLinearComparisonGapAction(key, 'upload');
    return key;
  });
  await page.getByRole('navigation', { name: 'Settings sections' }).getByRole('button', { name: 'Go to Compare', exact: true }).click();
  await expect(pane).toHaveAttribute('data-settings-docked', 'comparison');
  await selectedPairs(page).evaluate((details) => { details.open = false; });
  const chooserOpened = page.waitForEvent('filechooser');
  await comparisonCard(page).locator('[data-linear-comparison-issue="missing-upload"]')
    .getByRole('button', { name: 'Choose file for #1 → #2', exact: true }).click();
  expect(await (await chooserOpened).element().getAttribute('aria-label')).toBe('BLAST TSV for #1 to #2');
  await expect(selectedPairs(page)).toHaveAttribute('open', '');
  await expect.poll(() => page.locator(`[data-edge-key="${edgeKey}"]`).evaluate((element) => element.contains(document.activeElement)
    && Boolean(document.activeElement?.closest('[data-linear-comparison-pair-upload]')))).toBe(true);
  expect(await focusInPanel(), 'the pair file control is inside the panel').toBe(true);

  // Generate stops on a comparison issue while the rail is alone: Comparison is docked at the setting to change.
  await page.reload({ waitUntil: 'domcontentloaded' });
  await page.waitForFunction(() => window.__GBDRAW_APP__);
  await showDrawing(page, { kind: 'linear' });
  await expect(pane).toHaveAttribute('data-settings-display', 'rail');
  await configureLinearRecords(page, [makeGenbank('ErrorA'), makeGenbank('ErrorB', 'gct'), makeGenbank('ErrorC', 'gga')]);
  await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    await app.setLinearComparisonGlobalAction('losat');
    app.setLinearComparisonLosatMode('blastp');
    app.setLinearComparisonLosatpMode('collinear');
    const [losatEdgeKey, uploadEdgeKey] = app.linearComparisonResolution.edges.map((edge) => edge.edgeKey);
    app.setLinearComparisonGapAction(losatEdgeKey, 'losat');
    app.setLinearComparisonGapAction(uploadEdgeKey, 'upload');
    document.querySelector('[data-linear-comparison-disclosure="settings"]')?.removeAttribute('open');
  });
  await railAlone();
  const stopped = await evaluateWithRetainedPromise(page, async () => {
    const result = await window.__GBDRAW_APP__.runAnalysis();
    return { status: result.status, reason: window.__GBDRAW_APP__.errorLog?.context?.reason };
  });
  expect(stopped).toEqual({ status: 'error', reason: 'SELECTED_PAIRS_NEED_PAIRWISE' });
  await expect(pane).toHaveAttribute('data-settings-docked', 'comparison');
  await expect(comparisonSettings(page)).toHaveAttribute('open', '');
  await expect(page.getByRole('combobox', { name: 'LOSATP mode' })).toBeFocused();
  expect(await focusInPanel(), 'the LOSATP mode setting is inside the panel').toBe(true);

  // Add in Selected pairs: the new pair's first control, inside the panel.
  const [first, second] = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    app.clearSelectedLinearComparisons();
    return app.linearSeqs.map((sequence) => sequence.uid);
  });
  await selectedPairs(page).evaluate((details) => { details.open = true; });
  await selectedPairs(page).getByRole('button', { name: 'Add pair', exact: true }).click();
  await expect.poll(() => page.locator(`fieldset[data-edge-key="${first}->${second}"]`)
    .evaluate((element) => element.contains(document.activeElement))).toBe(true);
  expect(await focusInPanel(), 'the added pair is inside the panel').toBe(true);
});

const prepareUploadedTablePair = async (page) => {
  await openLinear(page);
  await page.evaluate(async (records) => {
    const app = window.__GBDRAW_APP__;
    if (app.linearSeqs.length < 2) app.addLinearSeq();
    records.forEach((content, index) => app.setLinearSeqPrimaryFile(
      index,
      'gb',
      new File([content], `co06-record-${index + 1}.gbk`, {
        type: 'text/plain',
        lastModified: index + 1
      })
    ));
    Object.assign(app.form, {
      legend: 'none',
      show_gc: false,
      show_skew: false,
      show_depth: false,
      show_labels_linear: 'none'
    });
    await app.setLinearComparisonGlobalAction('losat');
    const edgeKey = app.linearComparisonResolution.edges[0].edgeKey;
    app.setLinearComparisonGapAction(edgeKey, 'upload');
  }, [makeGenbank('Co06A', 'atg'), makeGenbank('Co06B', 'gct')]);

  const hit = (query, subject) => (
    `${query}\t${subject}\t95\t80\t4\t0\t1\t80\t5\t84\t1e-40\t160\n`
  );
  const generateWithTable = (text, name) => evaluateWithRetainedPromise(page, async ({ text_, name_ }) => {
    const app = window.__GBDRAW_APP__;
    const edge = app.linearComparisonResolution.edges[0];
    app.setLinearComparisonCardFile(edge.edgeKey, new File([text_], name_, {
      type: 'text/tab-separated-values',
      lastModified: name_.length
    }));
    const result = await app.runAnalysis();
    const content = String(app.currentResults()[app.selectedResultIndex]?.content || '');
    const svg = new DOMParser().parseFromString(content, 'image/svg+xml');
    const match = svg.querySelector('[data-gbdraw-match-id]');
    return {
      status: result?.status,
      errorCode: app.errorLog?.code || '',
      content,
      recordIds: match ? [
        match.getAttribute('data-query-record-id'),
        match.getAttribute('data-subject-record-id')
      ] : []
    };
  }, { text_: text, name_: name });
  return { hit, generateWithTable };
};

test('uploaded BLAST IDs bind to endpoint records and malformed or contradictory tables keep the Result', async ({ page }, testInfo) => {
  // CO-06 (PD-OI-074): unknown IDs keep positional placement with endpoint
  // metadata, so match FASTA resolves; a swapped table fails before drawing.
  test.setTimeout(300000);
  const { hit, generateWithTable } = await prepareUploadedTablePair(page);

  const unrelated = await generateWithTable(hit('contig_A', 'contig_B'), 'unrelated-ids.tsv');
  expect(unrelated.status, unrelated.errorCode).toBe('ok');
  expect(unrelated.recordIds).toEqual(['Co06A', 'Co06B']);

  const match = page.locator(
    '.shadow-xl.origin-top > svg [data-gbdraw-match-id]'
  ).first();
  await match.focus();
  await match.press('Enter');
  const matchDialog = page.getByRole('dialog', { name: 'Pairwise match details' });
  await expect(matchDialog).toBeVisible();
  const spans = await page.evaluate(() => (
    window.__GBDRAW_APP__.clickedPairwiseMatch?.sequenceBundle?.entries || []
  ).map((entry) => ({
    role: entry.span.role,
    available: entry.available,
    reason: entry.unavailableReason
  })));
  expect(spans).toEqual([
    { role: 'query', available: true, reason: [] },
    { role: 'subject', available: true, reason: [] }
  ]);
  // D5 review r1 (MEDIUM-3): Copy and FASTA of both spans are offered only when every span can be read, so a file or
  // the clipboard never holds one span under the name of both; the span that cannot be read says why in its row.
  const bothSpans = matchDialog.locator('[data-match-both-spans]').getByRole('button');
  await expect(bothSpans).toHaveCount(2);
  await expect(bothSpans.nth(0)).toBeEnabled();
  await expect(bothSpans.nth(1)).toBeEnabled();
  const subjectUnavailable = 'The subject record was not supplied.';
  await page.evaluate((reason) => {
    const [, subject] = window.__GBDRAW_APP__.clickedPairwiseMatch.sequenceBundle.entries;
    Object.assign(subject, { available: false, unavailableReason: [{ text: reason, verbatim: true }] });
  }, subjectUnavailable);
  await expect(bothSpans.nth(0)).toBeDisabled();
  await expect(bothSpans.nth(1)).toBeDisabled();
  await expect(matchDialog.getByText(subjectUnavailable)).toBeVisible();
  await matchDialog.screenshot({ path: testInfo.outputPath('medium3-both-spans-need-every-span.png') });
  await page.evaluate(() => {
    const [, subject] = window.__GBDRAW_APP__.clickedPairwiseMatch.sequenceBundle.entries;
    Object.assign(subject, { available: true, unavailableReason: [] });
  });
  await expect(bothSpans.nth(0)).toBeEnabled();
  // OV-1264: in a narrow popup a span line wraps between its parts, never
  // inside a coordinate pair or between a length and its unit.
  await matchDialog.evaluate((dialog) => { dialog.style.width = '240px'; });
  const spanLines = matchDialog.locator('[data-match-span-line]');
  await expect(spanLines).toHaveCount(2);
  const unbroken = await spanLines.evaluateAll((lines) => lines.map((line) => ({
    lines: Math.round(line.getBoundingClientRect().height / parseFloat(getComputedStyle(line).lineHeight)),
    parts: [...line.querySelectorAll('.whitespace-nowrap')].map((part) => [part.textContent, part.getClientRects().length])
  })));
  expect(unbroken.some(({ lines }) => lines > 1)).toBe(true);
  for (const { parts } of unbroken) {
    expect(parts.map(([text]) => text)).toEqual([expect.stringMatching(/^[\d,]+\.\.[\d,]+$/), expect.stringMatching(/^[\d,]+ bp$/)]);
    expect(parts.map(([, rects]) => rects)).toEqual([1, 1]);
  }
  await matchDialog.getByRole('button', { name: 'Close match popup' }).click();

  // CO-05: a short row reports its line through the reader's diagnostic.
  const shortRow = await generateWithTable(
    '# BLASTN\nCo06A\tCo06B\t95\t80\t4\t0\t1\t80\t5\t84\t1e-40\n',
    'short-row-table.tsv'
  );
  expect(shortRow.status).toBe('error');
  expect(shortRow.errorCode).toBe('COMPARISON_INPUT');
  expect(shortRow.content).toBe(unrelated.content);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.errorLog.context))
    .toEqual({ reason: 'FIELDS', row: 2, columnCount: 12, queryRecordIndex: 0, subjectRecordIndex: 1, queryCard: 0, subjectCard: 1 });
  await expect(page.getByRole('alert', { name: 'Generation Error' }))
    .toContainText('Required columns: 12.');

  // CI-04: a swapped table names the column and the correction, as the CLI does.
  const swapped = await generateWithTable(hit('Co06B', 'Co06A'), 'swapped-ids.tsv');
  expect(swapped.status).toBe('error');
  expect(swapped.errorCode).toBe('COMPARISON_INPUT');
  expect(swapped.content).toBe(unrelated.content);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.errorLog.context))
    .toEqual({ reason: 'RECORD_ID', column: 1, queryRecordIndex: 0, subjectRecordIndex: 1, queryCard: 0, subjectCard: 1 });
  await expect(page.getByRole('alert', { name: 'Generation Error' }))
    .toContainText('Pair: #1 to #2. Column 1. A table row names another displayed record in this column. Swap the query and subject columns');
});

// CI-06, D-54: removing the BLAST TSV of an Upload pair names the pair at
// Generate, in the BLAST TSV missing dialog, and keeps the Result.
test('removing the BLAST TSV of an Upload pair names the missing file at Generate', async ({ page }) => {
  test.setTimeout(300000);
  const { hit, generateWithTable } = await prepareUploadedTablePair(page);
  const drawn = await generateWithTable(hit('Co06A', 'Co06B'), 'pair-table.tsv');
  expect(drawn.status, drawn.errorCode).toBe('ok');
  await page.evaluate(() => document.querySelectorAll('details').forEach((details) => { details.open = true; }));
  await page.getByRole('group', { name: 'BLAST TSV for #1 to #2 selection' })
    .getByRole('button', { name: 'Remove' }).click();
  const blocked = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    const result = await app.runAnalysis();
    return { result, code: app.errorLog?.code ?? null,
      content: String(app.currentResults()[app.selectedResultIndex]?.content || '') };
  });
  expect(blocked).toEqual({ result: { status: 'blocked', reason: 'missing-blast-tsv' }, code: null,
    content: drawn.content });
  const dialog = page.getByRole('dialog', { name: 'BLAST TSV missing' });
  await expect(dialog.locator('[data-missing-blast-tsv-row]')).toHaveText([/#1 → #2/]);
  await expect(dialog).toContainText('No file');
  await page.keyboard.press('Escape');
  await expect(dialog).toHaveCount(0);
  await expect(page.getByRole('alert', { name: 'Generation Error' })).toHaveCount(0);

  // Retry Generate on an earlier failure asks the same way.
  const shortRow = await generateWithTable('Co06A\tCo06B\t95\n', 'short-row.tsv');
  expect(shortRow.status).toBe('error');
  await page.getByRole('group', { name: 'BLAST TSV for #1 to #2 selection' })
    .getByRole('button', { name: 'Remove' }).click();
  await page.getByRole('alert', { name: 'Generation Error' })
    .getByRole('button', { name: 'Retry Generate' }).click();
  await expect(dialog.locator('[data-missing-blast-tsv-row]')).toHaveText([/#1 → #2/]);
});

// D-54: Generate with pairs set to Upload BLAST TSV but without a file asks
// first: one row per pair to choose its file, skip these comparisons and
// Generate as one History entry, or Cancel.
test('Generate asks how to resolve Upload pairs without a BLAST TSV', async ({ page }) => {
  test.setTimeout(300000);
  await openLinear(page);
  const edgeCount = await page.evaluate(async (records) => {
    const app = window.__GBDRAW_APP__;
    while (app.linearSeqs.length < 3) app.addLinearSeq();
    records.forEach((content, index) => app.setLinearSeqPrimaryFile(
      index,
      'gb',
      new File([content], `tsv-dialog-${index + 1}.gbk`, { type: 'text/plain', lastModified: index + 1 })
    ));
    Object.assign(app.form, {
      legend: 'none', show_gc: false, show_skew: false, show_depth: false, show_labels_linear: 'none'
    });
    await app.setLinearComparisonGlobalAction('losat');
    const edgeKeys = app.linearComparisonResolution.edges.map((edge) => edge.edgeKey);
    edgeKeys.forEach((edgeKey) => app.setLinearComparisonGapAction(edgeKey, 'upload'));
    return edgeKeys.length;
  }, [makeGenbank('TsvA', 'atg'), makeGenbank('TsvB', 'gct'), makeGenbank('TsvC', 'gga')]);
  expect(edgeCount).toBe(2);
  const dialog = page.getByRole('dialog', { name: 'BLAST TSV missing' });
  const generate = page.getByRole('button', { name: 'Generate Diagram' });
  const alert = page.getByRole('alert', { name: 'Generation Error' });
  const undoCount = () => page.evaluate(() => window.__GBDRAW_HISTORY__.getUndoCount());
  const resultCount = () => page.evaluate(() => window.__GBDRAW_APP__.results.length);
  const pairSources = () => page.evaluate(() => window.__GBDRAW_APP__.linearComparisonResolution.edges
    .map((edge) => `#${edge.queryIndex + 1} → #${edge.subjectIndex + 1}: ${edge.source}`));

  // Cancel closes the dialog and changes nothing.
  const beforeCancel = await undoCount();
  await generate.click();
  await expect(dialog).toBeVisible();
  await expect(dialog.locator('[data-missing-blast-tsv-row]')).toHaveText([/#1 → #2.*No file/, /#2 → #3.*No file/]);
  await expect(dialog.getByRole('button')).toHaveText([
    'Choose file…', 'Choose file…', 'Cancel', 'Skip these comparisons and Generate'
  ]);
  await dialog.getByRole('button', { name: 'Cancel' }).click();
  await expect(dialog).toHaveCount(0);
  await expect(alert).toHaveCount(0);
  expect(await undoCount()).toBe(beforeCancel);
  expect(await resultCount()).toBe(0);
  expect(await pairSources()).toEqual(['#1 → #2: upload', '#2 → #3: upload']);

  // Skip these comparisons and Generate sets both listed pairs to No comparison
  // as one History step, then Generate succeeds; Undo restores both pairs.
  await generate.click();
  await expect(dialog.locator('[data-missing-blast-tsv-row]')).toHaveCount(2);
  const bothToNone = await evaluateWithRetainedPromise(page, async () => {
    const history = window.__GBDRAW_HISTORY__;
    const undoBefore = history.getUndoCount();
    const result = await window.__GBDRAW_APP__.resolveMissingBlastTsv('none');
    const { getCommittedCanonicalRenderRequest } = await import('/gbdraw/web/js/services/config.js');
    return { status: result?.status, undoAdded: history.getUndoCount() - undoBefore,
      comparisons: getCommittedCanonicalRenderRequest()?.comparisons ?? null };
  });
  expect(bothToNone).toEqual({ status: 'ok', undoAdded: 2, comparisons: [] });
  await expect(dialog).toHaveCount(0);
  expect(await pairSources()).toEqual([]);
  expect(await evaluateWithRetainedPromise(page, async () => {
    const history = window.__GBDRAW_HISTORY__;
    await history.undo();
    const label = history.timeline().undo[0]?.label;
    await history.undo();
    return label;
  })).toBe('Set pairs to No comparison');
  expect(await pairSources()).toEqual(['#1 → #2: upload', '#2 → #3: upload']);
  expect(await undoCount()).toBe(beforeCancel);

  // Choose file… in a row picks that pair's file in the dialog and does not generate.
  await generate.click();
  await expect(dialog).toBeVisible();
  const chooserOpened = page.waitForEvent('filechooser');
  await dialog.getByRole('button', { name: 'Choose file for the BLAST TSV of #1 → #2' }).click();
  const chooser = await chooserOpened;
  expect(await chooser.element().getAttribute('aria-label')).toBe('BLAST TSV for #1 to #2');
  expect(await resultCount()).toBe(0);
  const beforeChoose = await undoCount();
  await chooser.setFiles({
    name: 'pair-1-2.tsv',
    mimeType: 'text/tab-separated-values',
    buffer: Buffer.from('TsvA\tTsvB\t95\t80\t4\t0\t1\t80\t5\t84\t1e-40\t160\n')
  });
  const rows = dialog.locator('[data-missing-blast-tsv-row]');
  await expect(rows).toHaveText([/#1 → #2.*pair-1-2\.tsv.*Change…/, /#2 → #3.*No file.*Choose file…/]);
  // The chosen file is one Undo step, the same as a file chosen in the pair row.
  await expect.poll(() => page.evaluate(() => !window.__GBDRAW_HISTORY__.mutationPending()
    && window.__GBDRAW_HISTORY__.timeline().undo[0]?.label)).toBe('Change uploaded file');
  expect(await undoCount()).toBe(beforeChoose + 1);
  await evaluateWithRetainedPromise(page, () => window.__GBDRAW_HISTORY__.undo());
  await expect(rows).toHaveText([/#1 → #2.*No file/, /#2 → #3.*No file/]);
  await evaluateWithRetainedPromise(page, () => window.__GBDRAW_HISTORY__.redo());
  await expect(rows).toHaveText([/#1 → #2.*pair-1-2\.tsv.*Change…/, /#2 → #3.*No file.*Choose file…/]);
  await expect(dialog).toBeVisible();
  expect(await resultCount()).toBe(0);
  await selectedPairs(page).evaluate((details) => { details.open = true; });
  await expect(page.getByRole('group', { name: 'BLAST TSV for #1 to #2 selection' }))
    .toContainText('pair-1-2.tsv');

  // The dialog reads the pairs as they are now: a pair that got its file while
  // it was open (as Undo can do) counts, and with every pair filled the Skip
  // button gives way to Generate, which draws both pairs.
  await expect(dialog.getByRole('button', { name: 'Skip these comparisons and Generate' })).toBeVisible();
  await page.evaluate((text) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearComparisonCardFile(app.linearComparisonResolution.edges[1].edgeKey,
      new File([text], 'pair-2-3.tsv', { type: 'text/tab-separated-values' }));
  }, 'TsvB\tTsvC\t95\t80\t4\t0\t1\t80\t5\t84\t1e-40\t160\n');
  await expect(dialog.getByRole('button', { name: 'Skip these comparisons and Generate' })).toHaveCount(0);
  await dialog.getByRole('button', { name: 'Generate', exact: true }).click();
  await expect(dialog).toHaveCount(0);
  await expect.poll(() => page.evaluate(() => (
    !window.__GBDRAW_APP__.processing && !window.__GBDRAW_HISTORY__.mutationPending()
      && window.__GBDRAW_APP__.results.length
  )), { timeout: 180000 }).toBe(1);
  await expect(alert).toHaveCount(0);
  expect(await page.evaluate(async () => {
    const { getCommittedCanonicalRenderRequest } = await import('/gbdraw/web/js/services/config.js');
    return getCommittedCanonicalRenderRequest().comparisons
      .map((comparison) => [comparison.kind, comparison.queryRecordIndex, comparison.subjectRecordIndex]);
  })).toEqual([['nucleotideBlast', 0, 1], ['nucleotideBlast', 1, 2]]);
  expect(await pairSources()).toEqual(['#1 → #2: upload', '#2 → #3: upload']);
});

test('unmatched uploaded table IDs show a notice that follows the Result through Save and Load', async ({ page }) => {
  // CO-06 carry-over (PD-OI-074): the CLI logs rows drawn by position; browser
  // execution discards logging, so the Web states it beside the Result.
  test.setTimeout(300000);
  const { hit, generateWithTable } = await prepareUploadedTablePair(page);
  const notice = page.getByTestId('comparison-id-notice');
  // The notice is worded by the Web from the warning's fields; the Session keeps Python's sentence.
  const shown = "Comparison between query record #1 'Co06A' and subject record #2 'Co06B': "
    + "1 row uses sequence IDs that match no displayed record ('contig_A', 'contig_B'); "
    + 'this row is drawn on the records assigned by position.';
  const message = "Comparison between query record #1 'Co06A' and subject record #2 'Co06B': "
    + "1 row(s) use sequence IDs that match no displayed record ('contig_A', 'contig_B'); "
    + 'these rows are drawn on the records assigned by position.';

  const matching = await generateWithTable(hit('Co06A', 'Co06B'), 'matching-ids.tsv');
  expect(matching.status, matching.errorCode).toBe('ok');
  await expect(notice).toHaveCount(0);

  const unrelated = await generateWithTable(hit('contig_A', 'contig_B'), 'unrelated-ids.tsv');
  expect(unrelated.status, unrelated.errorCode).toBe('ok');
  await expect(notice).toBeVisible();
  await expect(notice).toContainText('Comparison table rows were placed by position.');
  await expect(notice).toContainText(shown);

  await page.evaluate(() => { window.__GBDRAW_APP__.sessionTitle = 'unmatched-table-ids'; });
  const [saved] = await Promise.all([
    page.waitForEvent('download'),
    page.getByRole('banner').getByRole('button', { name: 'Save Session', exact: true }).click()
  ]);
  const savedSession = await readSessionFile(await saved.path());
  expect(shownSavedDrawing(savedSession).runMetadata.comparisonWarnings).toMatchObject([{
    code: 'comparison_record_id_unmatched', queryRecordId: 'Co06A', subjectRecordId: 'Co06B',
    rowCount: 1, exampleIds: ['contig_A', 'contig_B'], message
  }]);

  // A later Generate with matching IDs removes the notice from the new Result.
  const rematched = await generateWithTable(hit('Co06A', 'Co06B'), 'matching-ids.tsv');
  expect(rematched.status, rematched.errorCode).toBe('ok');
  await expect(notice).toHaveCount(0);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.comparisonWarnings)).toEqual([]);

  // Loading the saved Session restores the notice with its Result.
  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(await saved.path());
  await expect(notice).toBeVisible();
  await expect(notice).toContainText(shown);
});

test('mobile layout has no overflow, fixed-action overlap, or semantic tab-order drift', async ({ page }) => {
  await page.setViewportSize({ width: 390, height: 844 });
  await openLinear(page);
  await inputAddAction(page).click();
  await page.evaluate(async () => {
    const bound = (await import('./js/services/drawing/inputs.js')).registerInputFileTree.bind(null, (await import('./js/state.js')).state.inputFiles);
    const app = window.__GBDRAW_APP__;
    app.linearSeqs[0].gb = bound(new File(['first'], 'first.gbk', { type: 'text/plain' }));
    app.linearSeqs[1].gb = bound(new File(['second'], 'second.gbk', { type: 'text/plain' }));
  });
  await comparisonCommands(page).getByRole('button', {
    name: 'Run LOSAT for all adjacent pairs'
  }).click();

  const settingsSummary = comparisonSettings(page).locator('summary');
  await expect(comparisonSettings(page)).toHaveAttribute('open', '');
  const losatModeGeometry = await page.getByRole('group', {
    name: 'LOSAT Mode'
  }).evaluate((group) => {
    const buttons = [...group.querySelectorAll('button')];
    const tops = buttons.map((button) => button.getBoundingClientRect().top);
    return {
      buttonCount: buttons.length,
      sameRow: tops.every((top) => Math.abs(top - tops[0]) < 1),
      clientWidth: group.clientWidth,
      scrollWidth: group.scrollWidth
    };
  });
  expect(losatModeGeometry.buttonCount).toBe(3);
  expect(losatModeGeometry.sameRow).toBe(true);
  expect(losatModeGeometry.scrollWidth).toBeLessThanOrEqual(
    losatModeGeometry.clientWidth + 1
  );
  await settingsSummary.click();

  const geometry = await page.evaluate(() => {
    const pane = document.querySelector('.settings-pane');
    const comparison = document.querySelector('[data-linear-comparison-card]');
    const recordList = document.querySelector('[data-linear-record-list]');
    const basic = document.querySelector('.basic-settings');
    const generate = document.querySelector('.generate-bar');
    const advanced = document.querySelector('[data-linear-advanced-comparison]');
    const follows = (first, second) => Boolean(
      first.compareDocumentPosition(second) & Node.DOCUMENT_POSITION_FOLLOWING
    );
    return {
      viewport: window.innerWidth,
      documentWidth: document.documentElement.scrollWidth,
      pane: [pane.clientWidth, pane.scrollWidth],
      comparison: [comparison.clientWidth, comparison.scrollWidth],
      order: follows(recordList, comparison)
        && follows(comparison, basic)
        && follows(basic, advanced)
        && follows(advanced, generate),
      pairInRecords: recordList.querySelectorAll('[data-edge-key]').length
    };
  });
  expect(geometry.documentWidth).toBeLessThanOrEqual(geometry.viewport + 1);
  expect(geometry.pane[1]).toBeLessThanOrEqual(geometry.pane[0] + 1);
  expect(geometry.comparison[1]).toBeLessThanOrEqual(geometry.comparison[0] + 1);
  expect(geometry.order).toBe(true);
  expect(geometry.pairInRecords).toBe(0);

  const firstUploader = page.getByRole('button', {
    name: 'Choose GenBank / DDBJ File', exact: true
  }).first();
  await firstUploader.focus();
  const tabSections = ['input'];
  for (let step = 0; step < 200; step += 1) {
    await page.keyboard.press('Tab');
    const section = await page.evaluate(() => {
      const active = document.activeElement;
      if (active?.closest('[data-linear-comparison-card]')) return 'comparison';
      if (active?.closest('.basic-settings')) return 'basic';
      if (active?.getAttribute('aria-label') === 'Generate Diagram') return 'generate';
      if (active?.closest('[data-linear-advanced-comparison]')) return 'advanced';
      if (active?.closest('[data-linear-record-list]')) return 'input';
      return '';
    });
    if (section && tabSections.at(-1) !== section) tabSections.push(section);
    if (section === 'generate') break;
  }
  expect(tabSections).toEqual(['input', 'comparison', 'basic', 'advanced', 'generate']);

  const advancedSummary = page.locator(
    '[data-linear-advanced-comparison] summary[aria-label="Advanced comparison and layout"]'
  );
  await advancedSummary.evaluate((element) => element.scrollIntoView({ block: 'center' }));
  const [advancedBox, generateBox] = await Promise.all([
    advancedSummary.boundingBox(),
    page.locator('.generate-bar').boundingBox()
  ]);
  expect(advancedBox).not.toBeNull();
  expect(generateBox).not.toBeNull();
  const overlap = (
    advancedBox.x < generateBox.x + generateBox.width
    && advancedBox.x + advancedBox.width > generateBox.x
    && advancedBox.y < generateBox.y + generateBox.height
    && advancedBox.y + advancedBox.height > generateBox.y
  );
  expect(overlap).toBe(false);
});

// Plan OV-80 §8 S2 (the OIC-017 owner spec): F1, a Session 44 whose Linear
// LOSATP draft has the flat Max target seqs 7 beside a saved Collinear limit
// of 5, loads 7 into the Linear drawing for Collinear, and a LOSATP mode round
// trip through Similarity groups keeps 7.
test('a loaded Session 44 keeps the Collinear Max target seqs through a LOSATP mode round trip (F1)', async ({ page }) => {
  test.setTimeout(300000);
  await page.goto('/gbdraw/web/index.html', { waitUntil: 'domcontentloaded' });
  await page.waitForFunction(() => window.__GBDRAW_APP__);
  page.on('dialog', (dialog) => dialog.accept());
  await page.locator(
    'input[type="file"][accept*=".gbdraw"]'
  ).setInputFiles('tests/fixtures/sessions/two-mode-project.v44.gbdraw-session.json.gz');
  await page.waitForFunction(() => !window.__GBDRAW_APP__.sessionImportPending, null, { timeout: 180000 });
  expect(await page.evaluate(() => window.__GBDRAW_APP__.errorLog)).toBeNull();
  const linearBlastp = () => page.evaluate(async () => {
    const { state } = await import('/gbdraw/web/js/state.js');
    const { mode, candidateLimit } = state.drawingOf('linear').losat.blastp;
    return { mode, candidateLimit };
  });
  expect(await linearBlastp()).toEqual({ mode: 'collinear', candidateLimit: 7 });
  if (await page.evaluate(() => window.__GBDRAW_APP__.mode) !== 'linear') {
    await showDrawing(page, { kind: 'linear' });
  }
  expect(await page.evaluate(() => window.__GBDRAW_APP__.setLinearComparisonLosatpMode('orthogroup'))).toBe(true);
  expect((await linearBlastp()).mode).toBe('orthogroup');
  expect(await page.evaluate(() => window.__GBDRAW_APP__.setLinearComparisonLosatpMode('collinear'))).toBe(true);
  expect(await linearBlastp()).toEqual({ mode: 'collinear', candidateLimit: 7 });
});

// OV-436: the two chromosomes of one genome File were listed as
// "Vibrio parahaemolyticus" and "NC_004605.1"; every panel now names each
// record by its File's definition plus its accession.
test('Record Layout and Selected pairs name every record of a multi-record File the same way', async ({ page }) => {
  test.setTimeout(240000);
  page.on('dialog', (dialog) => dialog.accept());
  await page.goto('/gbdraw/web/index.html', { waitUntil: 'domcontentloaded' });
  await page.waitForFunction(() => window.__GBDRAW_APP__);
  await page.locator('input[accept*=".gbdraw"]').setInputFiles(
    'gbdraw/web/gallery/sessions/vibrio-harveyi-group-collinear.gbdraw'
  );
  await page.waitForFunction(() => !window.__GBDRAW_APP__.sessionImportPending
    && window.__GBDRAW_APP__.results.length > 0, null, { timeout: 180000 });
  const definitions = await page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.map((sequence) => sequence.definition));
  await page.locator('details[data-linear-comparison-disclosure="advanced"]').evaluate((details) => { details.open = true; });
  const layoutNames = page.locator('[data-linear-record-layout-name]');
  await expect(layoutNames).toHaveText([
    /^#1 Vibrio parahaemolyticus · NC_004603\.1/,
    /^#2 Vibrio parahaemolyticus · NC_004605\.1/,
    /^#3 Vibrio alginolyticus · NC_022349\.1/,
    /^#4 Vibrio alginolyticus · NC_022359\.1/
  ]);
  await selectedPairs(page).evaluate((details) => { details.open = true; });
  const pairRow = selectedPairs(page).locator('[data-linear-comparison-pair-row]').first();
  await expect(pairRow.locator('legend'))
    .toHaveText('#1 → #3 Vibrio parahaemolyticus · NC_004603.1 → Vibrio alginolyticus · NC_022349.1');
  // Source and target each take a line of their own.
  await expect(pairRow.locator('[data-linear-comparison-pair-names] > div')).toHaveText([
    '#1 Vibrio parahaemolyticus · NC_004603.1',
    '→ #3 Vibrio alginolyticus · NC_022349.1'
  ]);
  // At the default 320 px sidebar the name shrinks, never the accession: each
  // accession is whole and inside its row.
  expect(await page.evaluate(() => window.__GBDRAW_APP__.sidebarWidth)).toBe(320);
  const accessionGeometry = (row) => row.evaluate((element) => {
    const box = element.getBoundingClientRect();
    return [...element.querySelectorAll('[data-record-name-detail]')].map((detail) => {
      const rect = detail.getBoundingClientRect();
      return { text: detail.textContent, whole: detail.scrollWidth <= detail.clientWidth + 1,
        inside: rect.width > 0 && rect.left >= box.left - 1 && rect.right <= box.right + 1 };
    });
  });
  for (const [row, accessions] of [
    [layoutNames.nth(0), [' · NC_004603.1']],
    [layoutNames.nth(1), [' · NC_004605.1']],
    [pairRow, [' · NC_004603.1', ' · NC_022349.1']]
  ]) {
    expect(await accessionGeometry(row)).toEqual(accessions.map((text) => ({ text, whole: true, inside: true })));
  }
  // The records' own Definitions (the diagram headings) are unchanged.
  expect(await page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.map((sequence) => sequence.definition)))
    .toEqual(definitions);
});
