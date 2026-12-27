const { test, expect } = require('@playwright/test');
const { join } = require('node:path');
const { readFileSync, writeFileSync } = require('node:fs');
const { readSessionFile, writeGallerySessionFile } = require('./helpers/session-file.cjs');
const { answerChoicePrompt, evaluateWithRetainedPromise, openApp, reveal, generateAndWaitForResult, getDiagramWorkerActivity } = require('./helpers/app-lifecycle.cjs');
const { inspectSafeDetails } = require('./helpers/operation-error.cjs');
const { showDrawing, showPhonePane } = require('./helpers/drawing-bar.cjs');
const { shownSavedDrawing } = require('./helpers/saved-session.cjs');

const fixture = mode => join(process.cwd(), 'gbdraw/web/gallery/sessions', mode === 'linear'
  ? 'lambda_basic_linear.gbdraw' : 'HmmtDNA_basic_circular.gbdraw');
const load = async (page, file) => {
  await page.locator('input[accept*=".gbdraw"]').setInputFiles(file);
  await page.waitForFunction(() => !window.__GBDRAW_APP__.sessionImportPending);
  // A phone Load shows the Preview pane; the color rules are in Settings.
  await showPhonePane(page, 'settings');
};
const setup = async (page, mode = 'circular') => {
  page.on('dialog', dialog => dialog.accept());
  await openApp(page);
  await load(page, fixture(mode));
  await page.waitForFunction(() => window.__GBDRAW_APP__.extractedFeatures.length);
  const adding = evaluateWithRetainedPromise(page, async () => {
    const a = window.__GBDRAW_APP__;
    Object.assign(a.newSpecRule, { feat: 'CDS', qual: 'product', val: '(?i)protein', color: '#f01234', cap: '' });
    await a.addSpecificRule();
  });
  // No product of the circular Session names a protein: the rule colors no drawn feature, so Color Rule Not Shown
  // asks (OV-4245), as does each edit below that leaves the unseen rule unseen.
  if (mode === 'circular') await answerChoicePrompt(page, 'Color Rule Not Shown', 'anyway');
  await adding;
  await reveal(page.getByLabel('Regular expression of color rule 1', { exact: true }));
};
const snapshot = page => page.evaluate(async () => {
  const xml = content => {
    const parsed = new DOMParser().parseFromString(content, 'image/svg+xml');
    if (parsed.querySelector('parsererror')) throw new Error('Invalid Result SVG');
    return new XMLSerializer().serializeToString(parsed);
  };
  const a = window.__GBDRAW_APP__, h = window.__GBDRAW_HISTORY__;
  // Observe the same accepted Result boundary as Save/Export. XML round trips
  // remove only lexical empty-tag spelling; every node/attribute stays exact.
  return { canonical: JSON.stringify(a.manualSpecificRules), svg: xml(a.svgContent),
    result: a.currentResults().map(r => ({ name: r.name, content: xml(r.content) })), undo: h.getUndoCount(), redo: h.getRedoCount() };
});
const draft = page => page.evaluate(() => {
  const a = window.__GBDRAW_APP__;
  const row = a.manualSpecificRules[0];
  return row ? { text: a.specificRulePattern(row), draft: a.specificRulePatternDraft(row) } : null;
});
const reject = async (page, text = '[') => {
  const field = page.getByLabel('Regular expression of color rule 1', { exact: true });
  await reveal(field); await field.fill(text); await field.press('Tab');
  await expect.poll(async () => (await draft(page))?.draft?.error?.code).toBe('REGEX_SYNTAX');
  return field;
};
const status = page => page.locator('[data-color-rule-pattern-status]').first();

for (const mode of ['circular', 'linear']) for (const width of [1600, 390]) {
  test(`rejected ${mode} pattern stays correctable with keyboard and safe field diagnostics at ${width}px`, async ({ page }, info) => {
    test.setTimeout(180000);
    await page.setViewportSize({ width, height: width === 390 ? 740 : 1000 });
    const logs = [];
    page.on('console', message => logs.push(message.text()));
    page.on('pageerror', error => logs.push(error.message));
    await setup(page, mode);
    const before = await snapshot(page);
    const activity = await getDiagramWorkerActivity(page);
    const field = await reject(page, '😀[PRIVATE_PATTERN_SENTINEL');
    await expect(field).toHaveValue('😀[PRIVATE_PATTERN_SENTINEL');
    await expect(field).toHaveAttribute('aria-invalid', 'true');
    const described = await field.getAttribute('aria-describedby');
    expect(described).toBe(await status(page).getAttribute('id'));
    await expect(status(page)).toContainText('Not applied');
    // The rule for Save, Generate and Export sits in the help tip beside "Not applied".
    const policyId = await status(page).locator('.help-tip-trigger').getAttribute('aria-describedby');
    await expect(page.locator(`[id="${policyId}"]`)).toContainText('last accepted rule');
    await expect(page.locator(`[id="${policyId}"]`)).toContainText('current Result');
    expect(await snapshot(page)).toEqual(before);
    const error = (await draft(page)).draft.error;
    expect(error).toMatchObject({ code: 'REGEX_SYNTAX', stage: 'rule-validation', context: { position: 1, positionUnit: 'python-character' } });
    await inspectSafeDetails(page, status(page).getByRole('alert', { name: 'Rule error' }), error);
    await page.screenshot({ path: info.outputPath('rejected-field.png') });
    const retry = status(page).getByRole('button', { name: 'Retry', exact: true });
    await retry.scrollIntoViewIfNeeded(); await retry.focus(); await retry.press('Enter');
    await expect.poll(async () => (await draft(page))?.draft?.pending).toBe(false);
    expect(await snapshot(page)).toEqual(before);
    const afterRetry = await getDiagramWorkerActivity(page);
    expect(afterRetry.constructions).toBe(activity.constructions);
    // One Python syntax/match operation per attempt; rules whose captions have
    // one color each send no caption request (U3a 1e, OV-238).
    expect(afterRetry.helpers - activity.helpers).toBe(2);
    await page.evaluate(() => { const a = window.__GBDRAW_APP__; a.openRightDrawerTab('features'); a.closeRightDrawer(); a.openRightDrawerTab('features'); });
    await expect(field).toHaveValue('😀[PRIVATE_PATTERN_SENTINEL');
    await page.evaluate(() => window.__GBDRAW_APP__.closeRightDrawer());
    // Opening the Editor showed the Preview pane on a phone; the rule is in Settings.
    await showPhonePane(page, 'settings');
    const revert = status(page).getByRole('button', { name: 'Revert', exact: true });
    await revert.scrollIntoViewIfNeeded(); await revert.focus(); await revert.press('Enter');
    await expect(field).toBeFocused();
    await expect(field).toHaveValue('(?i)protein');
    await expect(status(page)).toHaveCount(0);
    expect(await snapshot(page)).toEqual(before);
    await reject(page);
    await field.fill('(?P<enzyme>protein)');
    await field.dispatchEvent('change'); // retain input focus while the real asynchronous live edit commits
    if (mode === 'circular') await answerChoicePrompt(page, 'Color Rule Not Shown', 'anyway');
    await expect.poll(async () => (await draft(page))?.draft).toBe(null);
    await expect(field).toBeFocused();
    expect((await snapshot(page)).undo).toBe(before.undo + 1);
    expect(await page.evaluate(() => window.__GBDRAW_APP__.manualSpecificRules[0].val)).toBe('(?P<enzyme>protein)');
    expect(await page.evaluate(() => window.__GBDRAW_APP__.undoHistory())).toBe(true);
    expect(await page.evaluate(() => window.__GBDRAW_APP__.manualSpecificRules[0].val)).toBe('(?i)protein');
    await page.evaluate(() => window.__GBDRAW_APP__.redoHistory());
    expect(await page.evaluate(() => window.__GBDRAW_APP__.manualSpecificRules[0].val)).toBe('(?P<enzyme>protein)');
    expect(logs.join('\n')).not.toContain('PRIVATE_');
    console.log(JSON.stringify({ mode, width, helpers: afterRetry.helpers - activity.helpers, constructions: afterRetry.constructions, acceptedHistoryDelta: 1 }));
  });
}

// OV-251: a root update that leaves the rules unchanged (a dialog opening or
// closing) renders no rule row; a rule edit renders the rows it changes.
test('a root update renders no Specific color rule row; a rule edit does', async ({ page }) => {
  test.setTimeout(180000);
  const errors = [];
  page.on('pageerror', error => errors.push(error.message));
  await setup(page);
  await evaluateWithRetainedPromise(page, async () => {
    const a = window.__GBDRAW_APP__;
    Object.assign(a.newSpecRule, { feat: 'CDS', qual: 'gene', val: 'ND1', color: '#123456', cap: '' });
    await a.addSpecificRule();
  });
  await expect(page.locator('[data-color-rule-row]')).toHaveCount(2);
  const count = () => page.evaluate(() => window.__ruleRowRenders);
  await page.evaluate(() => {
    // Renders of the root and of the component that renders the rule rows.
    const counted = (instance, keys) => {
      const run = instance.effect.fn;
      instance.effect.fn = function counting(...args) {
        keys.forEach(key => { window.__ruleRowRenders[key] += 1; });
        return run.apply(this, args);
      };
    };
    window.__ruleRowRenders = { root: 0, rows: 0 };
    // The component that renders the first row: the nearest component whose
    // rendered vnode tree holds the row element. Walks public runtime fields
    // (`$`, `subTree`, `component`, `children`, `el`) that the production
    // build keeps; `__vueParentComponent` exists only in the development build.
    const root = window.__GBDRAW_APP__.$;
    const rowElement = document.querySelector('[data-color-rule-row]');
    const ownerOf = (vnode, owner) => {
      if (!vnode || typeof vnode !== 'object') return null;
      if (vnode.el === rowElement) return owner;
      if (vnode.component) return ownerOf(vnode.component.subTree, vnode.component);
      if (!Array.isArray(vnode.children)) return null;
      for (const child of vnode.children) {
        const found = ownerOf(child, owner);
        if (found) return found;
      }
      return null;
    };
    const rows = ownerOf(root.subTree, root);
    if (!rows) throw new Error('no component renders the first Specific color rule row');
    if (rows === root) counted(root, ['root', 'rows']);
    else { counted(root, ['root']); counted(rows, ['rows']); }
  });
  for (const show of [true, false]) {
    await page.evaluate(async value => {
      window.__GBDRAW_APP__.featureStyleScopeDialog.show = value;
      await window.Vue.nextTick();
    }, show);
  }
  const afterDialog = await count();
  expect(afterDialog.root).toBeGreaterThan(0);
  expect(afterDialog).toEqual({ root: afterDialog.root, rows: 0 });
  await page.getByLabel('Color rule 2 color', { exact: true }).fill('#00ff00');
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.manualSpecificRules[1].color)).toBe('#00ff00');
  await expect(page.getByLabel('Color rule 2 color', { exact: true })).toHaveValue('#00ff00');
  expect((await count()).rows).toBeGreaterThan(0);
  expect(errors).toEqual([]);
});

test('native runtime initialization and transport preparation failures retain their field drafts; Retry succeeds atomically', async ({ page }) => {
  test.setTimeout(180000); page.on('dialog', d => d.accept());
  await openApp(page); await load(page, fixture('circular'));
  // Current Session preview stays lazy. Add a persisted accepted row without
  // invoking Python so the first pattern change really exercises cold init.
  await page.evaluate(() => {
    const a = window.__GBDRAW_APP__;
    a.manualSpecificRules.push({ feat: 'CDS', qual: 'product', val: 'NADH', color: '#f01234', cap: '' });
    const send = Worker.prototype.postMessage;
    Worker.prototype.postMessage = function (message, ...args) {
      if (message.type === 'init') {
        Worker.prototype.postMessage = send;
        message = { ...message, pyodideModuleUrl: '' };
      }
      return send.call(this, message, ...args);
    };
  });
  const before = await snapshot(page);
  await page.evaluate(() => window.__GBDRAW_APP__.setSpecificRuleField(0, 'val', '(?P<enzyme>NADH)'));
  expect((await draft(page)).draft.error).toMatchObject({ code: 'WORKER_INIT', stage: 'initialization' });
  expect(await snapshot(page)).toEqual(before);
  await page.evaluate(() => window.__GBDRAW_APP__.retrySpecificRulePattern(window.__GBDRAW_APP__.manualSpecificRules[0]));
  expect((await draft(page)).draft).toBe(null);
  expect((await snapshot(page)).undo).toBe(before.undo + 1);
  const accepted = await snapshot(page);
  await page.evaluate(() => {
    const send = Worker.prototype.postMessage;
    Worker.prototype.postMessage = function (message, ...args) {
      if (message.operation === 'evaluateCatalogRules') {
        Worker.prototype.postMessage = send;
        throw { code: 'RESOURCE_INVALID', operation: 'evaluateRules', stage: 'resource-staging', message: 'PRIVATE_PREPARATION_SENTINEL' };
      }
      return send.call(this, message, ...args);
    };
  });
  await page.evaluate(() => window.__GBDRAW_APP__.setSpecificRuleField(0, 'val', '(?i)NADH'));
  expect((await draft(page)).draft.error).toMatchObject({ code: 'RESOURCE_INVALID', stage: 'resource-staging' });
  expect((await draft(page)).draft.error.summary).not.toMatch(/invalid.*regular|PRIVATE_|Invalid rule/i);
  expect(await snapshot(page)).toEqual(accepted);
  await page.evaluate(() => window.__GBDRAW_APP__.retrySpecificRulePattern(window.__GBDRAW_APP__.manualSpecificRules[0]));
  expect((await draft(page)).draft).toBe(null);
  expect((await snapshot(page)).undo).toBe(accepted.undo + 1);
});

test('real History, failed Session rollback, fresh Save/Load, Export and Generate preserve accepted boundaries', async ({ page, browser }, info) => {
  test.setTimeout(180000); await setup(page);
  await generateAndWaitForResult(page);
  await page.evaluate(() => window.__GBDRAW_APP__.setSpecificRuleField(0, 'val', '(?i)NADH'));
  const field = await reject(page, '[PRIVATE_DRAFT_SENTINEL');
  const before = await snapshot(page);
  // An unrelated checkpoint replaces the rules while restoring its own setting
  // (the label font size applies on Generate, so no live apply runs and Save
  // is not refused as busy, PD-OI-102; the definition font size is live, G2).
  await page.evaluate(() => window.__GBDRAW_HISTORY__.runUndoableCheckpoint('Unrelated font', () => { window.__GBDRAW_APP__.adv.label_font_size = 17; }));
  await page.evaluate(() => window.__GBDRAW_APP__.undoHistory());
  await expect(field).toHaveValue('[PRIVATE_DRAFT_SENTINEL');
  await page.evaluate(() => window.__GBDRAW_APP__.redoHistory());
  await expect(field).toHaveValue('[PRIVATE_DRAFT_SENTINEL');
  expect(await page.evaluate(() => window.__GBDRAW_APP__.sessionBusyReason)).toBe('');
  // Save and fresh Load must carry only the accepted rule and current Result.
  const downloaded = page.waitForEvent('download');
  await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.saveSessionWithTitle());
  const sessionPath = await (await downloaded).path();
  const document = await readSessionFile(sessionPath);
  expect(JSON.stringify(document)).not.toContain('PRIVATE_DRAFT_SENTINEL');
  const context = await browser.newContext(); const fresh = await context.newPage();
  fresh.on('dialog', d => d.accept()); await openApp(fresh); await load(fresh, sessionPath);
  expect((await getDiagramWorkerActivity(fresh)).constructions).toBe(0);
  expect((await draft(fresh)).text).toBe('(?i)NADH');
  expect((await draft(fresh)).draft).toBe(null);
  expect((await snapshot(fresh)).canonical).toBe((await snapshot(page)).canonical);
  writeFileSync(info.outputPath('save-fresh-result-boundary.json'), JSON.stringify({ fresh: await snapshot(fresh), current: await snapshot(page), document }));
  expect((await snapshot(fresh)).svg).toBe((await snapshot(page)).svg);
  await context.close();
  const stable = await snapshot(page);
  await load(page, { name: 'invalid.json', mimeType: 'application/json', buffer: Buffer.from('{invalid') });
  await expect(field).toHaveValue('[PRIVATE_DRAFT_SENTINEL');
  expect(await snapshot(page)).toEqual(stable);
  // Fail after reset/commit began: actual Session owner must restore source first.
  await page.evaluate(async () => {
    const { state } = await import('/gbdraw/web/js/state.js');
    // The commit's first applied-palette write throws once (a Load commits new
    // drawing states, so the shown drawing's own refs are not written), then the ref behaves normally again.
    const accessor = Object.getOwnPropertyDescriptor(Object.getPrototypeOf(state.appliedPaletteName), 'value');
    Object.defineProperty(state.appliedPaletteName, 'value', {
      configurable: true,
      get() { return accessor.get.call(this); },
      set() { delete state.appliedPaletteName.value; throw new Error('PRIVATE_COMMIT_SENTINEL'); }
    });
  });
  await load(page, fixture('circular'));
  await expect(page.getByLabel('Regular expression of color rule 1', { exact: true })).toHaveValue('[PRIVATE_DRAFT_SENTINEL');
  expect(await snapshot(page)).toEqual(stable);
  const exportDownload = page.waitForEvent('download');
  await page.evaluate(() => window.__GBDRAW_APP__.downloadSVG());
  const exported = readFileSync(await (await exportDownload).path(), 'utf8');
  expect(exported).not.toContain('PRIVATE_');
  expect(exported).toContain('#f01234');
  const exportXml = await page.evaluate(text => new XMLSerializer().serializeToString(new DOMParser().parseFromString(text, 'image/svg+xml')), exported);
  // An export strips the paint records the Result keeps (result-paint-bases.js).
  expect(exportXml).toBe(await page.evaluate(async (content) => {
    const { stripResultBaseAttributes } = await import('/gbdraw/web/js/services/result-paint-bases.js');
    const root = new DOMParser().parseFromString(content, 'image/svg+xml').documentElement;
    stripResultBaseAttributes(root);
    return new XMLSerializer().serializeToString(root);
  }, (await snapshot(page)).result[0].content));
  expect((await draft(page)).text).toBe('[PRIVATE_DRAFT_SENTINEL');
  await generateAndWaitForResult(page);
  expect((await draft(page)).text).toBe('(?i)NADH');
  expect((await draft(page)).draft).toBe(null);
  expect((await snapshot(page)).canonical).toBe(before.canonical);
  await reject(page);
  await page.evaluate(() => window.__GBDRAW_APP__.undoHistory()); // Undo document replacement drops its field draft only if its target changed; existing checkpoint can retain unchanged rules.
  // Explicit target edit Undo/Redo releases the replaced row's draft.
  await page.evaluate(() => window.__GBDRAW_APP__.setSpecificRuleField(0, 'val', '(?P<enzyme>protein)'));
  await reject(page);
  await page.evaluate(() => window.__GBDRAW_APP__.undoHistory());
  expect((await draft(page)).draft).toBe(null);
  await page.evaluate(() => window.__GBDRAW_APP__.redoHistory());
  expect((await draft(page)).draft).toBe(null);
  await reject(page);
  await load(page, fixture('linear'));
  expect(await draft(page)).toBe(null);
  await evaluateWithRetainedPromise(page, async () => { const a = window.__GBDRAW_APP__; Object.assign(a.newSpecRule, { feat: 'CDS', qual: 'product', val: 'protein', color: '#f01234', cap: '' }); await a.addSpecificRule(); });
  await reject(page);
  await page.evaluate(() => window.__GBDRAW_APP__.resetSettings());
  expect(await draft(page)).toBe(null);
});

for (const boundary of ['drawer', 'mode cycle', 'remove', 'reorder', 'Session', 'new edit', 'new keystroke', 'Worker cancellation']) {
  test(`held real Worker edit stays isolated across ${boundary}`, async ({ page }) => {
    test.setTimeout(180000); await setup(page);
    if (boundary === 'mode cycle') {
      await generateAndWaitForResult(page);
      // Settle the existing mode-keyed mount's stroke binding before freezing
      // the accepted boundary. The held edit must preserve every SVG attribute.
      await showDrawing(page, { kind: 'linear' });
      await showDrawing(page, { kind: 'circular' });
      await snapshot(page);
    }
    // Session: no Load takes over a held edit. A rule edit's only request is
    // its match (`color`), and Save and Load wait for it (OV-377): Load is not
    // available until the edit is applied.
    await evaluateWithRetainedPromise(page, async () => {
      const a = window.__GBDRAW_APP__;
      const send = Worker.prototype.postMessage;
      Worker.prototype.postMessage = function (message, ...args) {
        if (message.operation === 'evaluateCatalogRules') {
          Worker.prototype.postMessage = send;
          window.__heldKind = message.payload?.kind;
          window.__releasePattern = () => send.call(this, message, ...args);
          return;
        }
        return send.call(this, message, ...args);
      };
      window.__pendingPattern = a.setSpecificRuleField(0, 'val', '(?P<enzyme>NADH)');
    });
    await page.waitForFunction(() => window.__releasePattern);
    const before = await snapshot(page);
    expect(await page.evaluate(() => window.__heldKind)).toBe('color');
    expect((await draft(page)).draft.pending).toBe(true);
    if (boundary === 'drawer') await page.evaluate(() => { const a = window.__GBDRAW_APP__; a.openRightDrawerTab('features'); a.closeRightDrawer(); a.openRightDrawerTab('features'); });
    // The drawing switch waits while the rule edit is matched (OV-1100, PD-OI-090 scenario revision 2).
    if (boundary === 'mode cycle') expect(await page.evaluate(() => { const a = window.__GBDRAW_APP__; return [a.selectDrawing('linear').status, a.mode]; })).toEqual(['busy', 'circular']);
    if (boundary === 'remove') await page.evaluate(() => window.__GBDRAW_APP__.removeSpecificRule(0));
    // The Session's products name no "other" and no protein, so the add and the move of the unseen rule each ask
    // Color Rule Not Shown (OV-4245); the move asks once the add has written its row.
    if (boundary === 'reorder') {
      await Promise.all([
        evaluateWithRetainedPromise(page, async () => { const a = window.__GBDRAW_APP__; Object.assign(a.newSpecRule, { feat: 'CDS', qual: 'product', val: 'other', color: '#abcdef', cap: '' }); await a.addSpecificRule(); await a.moveSpecificRuleDown(0); }),
        (async () => {
          await answerChoicePrompt(page, 'Color Rule Not Shown', 'anyway');
          await page.waitForFunction(() => window.__GBDRAW_APP__.manualSpecificRules.length === 2);
          await answerChoicePrompt(page, 'Color Rule Not Shown', 'anyway');
        })()
      ]);
    }
    if (boundary === 'Session') expect(await page.evaluate(() => window.__GBDRAW_APP__.sessionLoadAvailable)).toBe(false);
    // The stored rule `(?i)protein` and the new pattern both color no drawn feature: this edit asks too.
    if (boundary === 'new edit') {
      await Promise.all([
        page.evaluate(() => window.__GBDRAW_APP__.setSpecificRuleField(0, 'val', '(?P<enzyme>protein)')),
        answerChoicePrompt(page, 'Color Rule Not Shown', 'anyway')
      ]);
    }
    if (boundary === 'new keystroke') await page.getByLabel('Regular expression of color rule 1', { exact: true }).fill('[new');
    if (boundary === 'Worker cancellation') await page.evaluate(async () => { const { cancelDiagramGeneration } = await import('/gbdraw/web/js/services/diagram-generation.js'); cancelDiagramGeneration(); await window.__pendingPattern; });
    const current = await snapshot(page);
    if (boundary === 'mode cycle') writeFileSync(test.info().outputPath('mode-boundary.json'), JSON.stringify({ before, current }));
    await page.evaluate(async () => { window.__releasePattern(); await window.__pendingPattern; });
    if (boundary === 'Session') {
      // Nothing crossed the edit, so it is applied, and Load is available again.
      expect(await page.evaluate(() => { const a = window.__GBDRAW_APP__; return [a.manualSpecificRules[0].val, a.sessionLoadAvailable]; })).toEqual(['(?P<enzyme>NADH)', true]);
      expect(await draft(page)).toEqual({ text: '(?P<enzyme>NADH)', draft: null });
      return;
    }
    if (boundary === 'mode cycle') {
      // Nothing switched while it waited, so the edit is applied as one step of its drawing.
      expect(current).toEqual(before);
      expect(await draft(page)).toEqual({ text: '(?P<enzyme>NADH)', draft: null });
      const applied = await snapshot(page);
      expect([JSON.parse(applied.canonical)[0].val, applied.undo]).toEqual(['(?P<enzyme>NADH)', before.undo + 1]);
      return;
    }
    expect(await snapshot(page)).toEqual(current);
    if (boundary === 'drawer') { expect((await draft(page)).text).toBe('(?P<enzyme>NADH)'); expect(await snapshot(page)).toEqual(before); }
    if (boundary === 'reorder') expect(await page.evaluate(() => { const a = window.__GBDRAW_APP__; return a.specificRulePattern(a.manualSpecificRules[1]); })).toBe('(?P<enzyme>NADH)');
    if (boundary === 'remove') expect(await draft(page)).toBe(null);
    if (boundary === 'Worker cancellation') { expect((await draft(page)).draft.error).toBe(null); expect(await snapshot(page)).toEqual(before); }
    if (boundary === 'new keystroke') expect((await draft(page)).text).toBe('[new');
  });
}


test('cold helper cancellation retains its draft and Retry starts the real runtime once', async ({ page }) => {
  test.setTimeout(180000);
  page.on('dialog', d => d.accept()); await openApp(page); await load(page, fixture('circular'));
  await page.evaluate(() => {
    const a = window.__GBDRAW_APP__;
    a.manualSpecificRules.push({ feat: 'CDS', qual: 'product', val: 'NADH', color: '#f01234', cap: '' });
    const send = Worker.prototype.postMessage;
    Worker.prototype.postMessage = function (message, ...args) {
      if (message.type === 'init') { Worker.prototype.postMessage = send; window.__coldInitHeld = true; return; }
      return send.call(this, message, ...args);
    };
    window.__pendingPattern = a.setSpecificRuleField(0, 'val', '(?P<enzyme>NADH)');
  });
  await page.waitForFunction(() => window.__coldInitHeld);
  const before = await snapshot(page);
  await page.evaluate(async () => { const { cancelDiagramGeneration } = await import('/gbdraw/web/js/services/diagram-generation.js'); cancelDiagramGeneration(); await window.__pendingPattern; });
  expect((await draft(page)).text).toBe('(?P<enzyme>NADH)');
  expect((await draft(page)).draft.error).toBe(null);
  expect((await draft(page)).draft.pending).toBe(false);
  expect(await snapshot(page)).toEqual(before);
  await page.evaluate(() => window.__GBDRAW_APP__.retrySpecificRulePattern(window.__GBDRAW_APP__.manualSpecificRules[0]));
  expect((await draft(page)).draft).toBe(null);
  expect((await snapshot(page)).undo).toBe(before.undo + 1);
  expect((await getDiagramWorkerActivity(page)).constructions).toBe(2);
});

// OV-2435: a color rule needs a qualifier, as the CLI color table does. Without
// one, Add is disabled and the form says why; a row edit that clears it is
// refused; a rule a Session holds without one says why on its row.
test('a color rule needs a qualifier: Add is disabled with the reason, a cleared row qualifier comes back, and a saved rule without one says why (OV-2435)', async ({ page }, info) => {
  test.setTimeout(180000);
  const file = await writeGallerySessionFile('HmmtDNA_basic_circular', info.outputPath('rule-without-qualifier.gbdraw'), session => {
    shownSavedDrawing(session).config.rules = [
      { feat: 'CDS', qual: 'product', val: 'NADH', color: '#f01234', cap: '' },
      { feat: 'CDS', qual: '', val: 'dehydrogenase', color: '#123456', cap: '' }
    ];
  });
  page.on('dialog', dialog => dialog.accept());
  await openApp(page);
  await load(page, file);
  const reason = 'Choose or type a qualifier. A rule without one colors nothing.';
  const rows = page.locator('[data-color-rule-row]');
  await expect(rows).toHaveCount(2);
  await reveal(rows.nth(1));
  const savedHint = rows.nth(1).locator('[data-color-rule-qualifier-hint]');
  await expect(savedHint).toBeVisible();
  await expect(savedHint).toHaveText(reason);
  await expect(rows.nth(0).locator('[data-color-rule-qualifier-hint]')).toHaveCount(0);

  const form = page.locator('[data-specific-rule-add]');
  const qualifier = form.getByLabel('Qualifier name', { exact: true });
  const pattern = form.getByLabel('Regular expression of the new color rule', { exact: true });
  const add = form.getByRole('button', { name: 'Add color rule', exact: true });
  const hint = form.locator('[data-specific-rule-qualifier-hint]');
  await pattern.fill('dehydrogenase');
  await expect(add).toBeEnabled();
  await expect(hint).toHaveCount(0);
  for (const text of ['', '   ']) {
    await qualifier.fill(text);
    await expect(add).toBeDisabled();
    await expect(hint).toHaveText(reason);
    const id = await hint.getAttribute('id');
    await expect(qualifier).toHaveAttribute('aria-describedby', id);
    await expect(add).toHaveAttribute('aria-describedby', id);
  }
  await page.screenshot({ path: info.outputPath('add-without-qualifier.png') });
  await expect(pattern).toHaveValue('dehydrogenase');
  await qualifier.fill('product');
  await expect(add).toBeEnabled();
  await expect(hint).toHaveCount(0);

  const undoCount = () => page.evaluate(() => window.__GBDRAW_HISTORY__.getUndoCount());
  const before = await undoCount();
  await rows.nth(0).locator('summary').click();
  const rowQualifier = rows.nth(0).getByLabel('Qualifier name', { exact: true });
  await rowQualifier.fill('');
  await rowQualifier.press('Tab');
  await expect(rowQualifier).toHaveValue('product');
  expect(await page.evaluate(() => window.__GBDRAW_APP__.manualSpecificRules.map(rule => rule.qual))).toEqual(['product', '']);
  expect(await undoCount()).toBe(before);
});
