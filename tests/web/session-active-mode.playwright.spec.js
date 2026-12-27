const { test, expect } = require('@playwright/test');
const fs = require('node:fs/promises');
const path = require('node:path');
const { execFile } = require('node:child_process');
const { createHash } = require('node:crypto');
const { promisify } = require('node:util');
const { showDrawing } = require('./helpers/drawing-bar.cjs');
const { savedDrawing } = require('./helpers/saved-session.cjs');
const { readSessionFile, writeGallerySessionFile } = require('./helpers/session-file.cjs');
const {
  CURRENT_SESSION_VERSION,
  assertLegacyLoadConvertedOnce,
  evaluateWithRetainedPromise,
  generateAndWaitForResult,
  getDiagramWorkerActivity,
  openApp,
  expectSessionLoadedWithoutWarnings,
} = require('./helpers/app-lifecycle.cjs');

// Gallery Sessions as the Session files a user loads, written beside each test's output.
const galleryFile = (info, id) => writeGallerySessionFile(id, info.outputPath(`${id}.gbdraw`));
const linearSource = path.join(process.cwd(), 'tests/fixtures/sessions/cli-web-mito.gb');
const sessionInput = 'input[accept*=".gbdraw"]';

const load = async (page, file) => {
  await page.locator(sessionInput).setInputFiles(file);
  await page.waitForFunction(() => !window.__GBDRAW_APP__.sessionImportPending, null, { timeout: 180_000 });
  const error = await page.evaluate(() => window.__GBDRAW_APP__.errorLog);
  expect(error, `Load ${path.basename(file)} failed`).toBeNull();
  await expectSessionLoadedWithoutWarnings(page);
};

const save = async (page, file) => {
  const downloadPromise = page.waitForEvent('download', { timeout: 180_000 });
  await page.getByRole('banner').getByRole('button', { name: 'Save Session', exact: true }).click();
  await (await downloadPromise).saveAs(file);
  return readSessionFile(file);
};

const snapshot = page => page.evaluate(async () => {
  const { state } = await import('./js/state.js');
  const { buildConfigData, getCommittedCanonicalRenderRequest } = await import('./js/services/config.js');
  const { readFileBytes } = await import('./js/services/file-content-cache.js');
  const digest = async bytes => [...new Uint8Array(await crypto.subtle.digest('SHA-256', bytes))]
    .map(byte => byte.toString(16).padStart(2, '0')).join('');
  const circularDrawing = state.drawingList().find((drawing) => drawing.mode === 'circular');
  const linearDrawing = state.drawingList().find((drawing) => drawing.mode === 'linear');
  const fileInfo = async file => file ? {
    name: file.name, type: file.type, lastModified: file.lastModified,
    bytes: await digest(await readFileBytes(file))
  } : null;
  return {
    mode: state.mode.value,
    generatedDrawingId: state.generatedDrawingId.value,
    config: buildConfigData(state.activeDrawing()),
    request: getCommittedCanonicalRenderRequest(),
    results: window.__GBDRAW_APP__.currentResults().map(result => ({ name: result.name, content: result.content })),
    selectedResultIndex: state.selectedResultIndex.value,
    featurePanelTab: state.featurePanelTab.value,
    downloadDpi: state.downloadDpi.value,
    // null: the project has no drawing of that mode (a one-mode Load makes none for the other mode).
    // A settings-only Session has no File card.
    circularSource: circularDrawing ? await fileInfo(state.inputFiles.fileOf(circularDrawing.circularSources[0]?.gb)) : null,
    linearSource: linearDrawing ? await fileInfo(state.inputFiles.fileOf(linearDrawing.linearSeqs[0]?.gb)) : null,
    history: [window.__GBDRAW_HISTORY__.getUndoCount(), window.__GBDRAW_HISTORY__.getRedoCount()]
  };
});

test('current biological Save, fresh Load, and re-save keep a Linear draft beside a Circular Result', async ({ page, browser }, info) => {
  test.setTimeout(360_000);
  await openApp(page);
  await load(page, await galleryFile(info, 'HmmtDNA_basic_circular'));
  const circular = await snapshot(page);
  await showDrawing(page, { kind: 'linear' });
  await page.getByTestId('linear-genbank-1').setInputFiles(linearSource);
  await page.evaluate(async () => {
    const { state } = await import('./js/state.js');
    await window.__GBDRAW_HISTORY__.runUndoable('Pending Linear scale size', () => {
      state.activeDrawing().adv.scale_font_size = 19;
    });
    state.featurePanelTab.value = 'labels';
  });
  const before = await snapshot(page);
  // E1: Linear shows its own empty Result slot; the Circular Result waits in its slot.
  expect(before.mode).toBe('linear');
  expect(before.generatedDrawingId).toBe('linear');
  expect(before.request).toBeNull();
  expect(before.results).toEqual([]);
  expect(before.config.adv.scale_font_size).toBe(19);
  expect(before.linearSource).toBeTruthy();
  expect(before.history[0]).toBeGreaterThan(0);

  const firstFile = info.outputPath('linear-draft.gbdraw');
  const first = await save(page, firstFile);
  expect(first.version).toBe(CURRENT_SESSION_VERSION);
  expect(first.ui.activeDrawingId).toBe('linear');
  expect(savedDrawing(first, 'circular').renderRequest.mode).toBe('circular');
  // Each drawing keeps its own settings (Session 49).
  expect(savedDrawing(first, 'linear').config.adv.scale_font_size).toBe(19);
  expect(savedDrawing(first, 'circular').config.adv.scale_font_size).not.toBe(19);

  const context = await browser.newContext({
    baseURL: `http://127.0.0.1:${process.env.GBDRAW_WEB_TEST_PORT || 4173}`,
    acceptDownloads: true
  });
  try {
    const fresh = await context.newPage();
    await openApp(fresh);
    await load(fresh, firstFile);
    const loadWorker = await getDiagramWorkerActivity(fresh);
    expect(loadWorker.runs).toBe(0);
    expect(loadWorker.constructions).toBeLessThanOrEqual(1);
    expect(loadWorker.instances.flatMap(instance => instance.helpers.map(helper => helper.operation)))
      .toEqual(loadWorker.helpers ? ['validateConfigOverrides'] : []);
    // PD-OI-090 (Session 49): Load opens the drawing shown at Save, here Linear with its draft.
    const restored = await snapshot(fresh);
    expect(restored.mode).toBe('linear');
    expect(restored.generatedDrawingId).toBe('linear');
    expect(restored.circularSource).toEqual(before.circularSource);
    expect(restored.linearSource).toEqual(before.linearSource);
    // The Linear drawing's own saved request, with no Result drawn from it.
    expect(restored.request).toEqual(savedDrawing(first, 'linear').renderRequest);
    expect(restored.request.mode).toBe('linear');
    expect(restored.results).toEqual([]);
    // Load restores a drawing that holds a request over its request's
    // projection (OV-1786), which reads its track stacks
    // (`resolvedTrackStacks`): a stack the drawing does not draw keeps the
    // unset axis index and slot placements of its draft (OV-3696); only a
    // custom stack the request draws is placed, as Generate places it.
    // The Linear drawing Load added beside the Circular Session is a new
    // drawing at its mode's defaults, whose placements are unset (D-15-120).
    expect(before.config.adv.circular_track_slots_axis_index).toBeNull();
    expect(before.config.adv.linear_track_slots_axis_index).toBeNull();
    const resolvedStacks = await fresh.evaluate(async ({ adv, form }) => {
      const { resolvedTrackStacks } = await import('./js/services/config-field-readers.js');
      const stacks = resolvedTrackStacks(adv, form);
      return {
        circular_track_slots_axis_index: stacks.circularAxis, circular_track_slots: stacks.circularSlots,
        linear_track_slots_axis_index: stacks.linearAxis, linear_track_slots: stacks.linearSlots
      };
    }, before.config);
    expect(resolvedStacks.circular_track_slots_axis_index).toBeNull();
    expect(resolvedStacks.linear_track_slots_axis_index).toBeNull();
    expect(restored.config).toEqual({ ...before.config, adv: { ...before.config.adv, ...resolvedStacks } });
    expect(restored.config.adv.scale_font_size).toBe(19);
    expect(restored.featurePanelTab).toBe(before.featurePanelTab);
    expect(restored.downloadDpi).toBe(before.downloadDpi);
    expect(restored.history).toEqual([0, 0]);
    // The Circular drawing kept its own Result.
    await showDrawing(fresh, { kind: 'circular' });
    const circularResult = await snapshot(fresh);
    expect(circularResult.mode).toBe('circular');
    expect(circularResult.generatedDrawingId).toBe('circular');
    expect(circularResult.request).toEqual(circular.request);
    expect(circularResult.results).toEqual(circular.results);
    expect(circularResult.selectedResultIndex).toBe(circular.selectedResultIndex);
    await showDrawing(fresh, { kind: 'linear' });

    const second = await save(fresh, info.outputPath('linear-draft-resaved.gbdraw'));
    expect(second.ui.activeDrawingId).toBe('linear');
    // Load opens the Linear typography unlinked, as the draft's scale and ruler
    // label sizes differ (the step above set only the scale size).
    expect(savedDrawing(first, 'linear').ui.linearTypographyLinked).toBe(true);
    expect(savedDrawing(second, 'linear').ui.linearTypographyLinked).toBe(false);
    const linked = { ...savedDrawing(second, 'linear'), ui: { ...savedDrawing(second, 'linear').ui, linearTypographyLinked: true } };
    // The re-save writes every drawing back, each with its own request
    // metadata (OV-1872); the Linear draft holds the track stacks Load resolved.
    const firstResolved = first.drawings.map(drawing => (drawing.id === 'linear'
      ? { ...drawing, config: { ...drawing.config, adv: { ...drawing.config.adv, ...resolvedStacks } } }
      : drawing));
    expect(second.drawings.map(drawing => (drawing.id === 'linear' ? linked : drawing))).toEqual(firstResolved);
    expect(savedDrawing(second, 'linear').config.adv.scale_font_size).toBe(19);
    expect(second.resources).toEqual(first.resources);
    expect(savedDrawing(second, 'circular').webFiles.bindings.circularSources).toEqual(savedDrawing(first, 'circular').webFiles.bindings.circularSources);
    expect(savedDrawing(first, 'circular').webFiles.bindings.circularSources[0].gb).toBeTruthy();
    expect(savedDrawing(second, 'linear').webFiles.bindings.linearSeqs[0].gb).toEqual(savedDrawing(first, 'linear').webFiles.bindings.linearSeqs[0].gb);
    expect(second.webFiles?.resourceOriginalNames).toEqual(first.webFiles?.resourceOriginalNames);
    expect(savedDrawing(second, 'circular').ui.selectedResultIndex).toBe(savedDrawing(first, 'circular').ui.selectedResultIndex);

    await generateAndWaitForResult(fresh);
    const generated = await snapshot(fresh);
    expect(generated.mode).toBe('linear');
    expect(generated.generatedDrawingId).toBe('linear');
    expect(generated.request.mode).toBe('linear');
    expect(generated.request.diagramOptions.configOverrides['objects.scale.font_size.short']).toBe(19);
    expect(generated.request.diagramOptions.configOverrides['objects.scale.font_size.long']).toBe(19);
    expect(generated.results[0].content).not.toBe(circular.results[0].content);
    expect(generated.linearSource).toEqual(before.linearSource);
  } finally {
    await context.close();
  }
});

test('each mode keeps its own title and fonts while missing Linear layout starts fresh', async ({ page, browser }, info) => {
  test.setTimeout(360_000);
  await openApp(page);
  await load(page, await galleryFile(info, 'tobacco-chloroplast'));
  const titles = page.locator('summary[aria-label="Titles and Record Labels"]');
  if (!(await titles.evaluate(summary => summary.parentElement.open))) await titles.press('Enter');
  const plotTitle = page.getByRole('textbox', { name: 'Plot Title text', exact: true });
  await plotTitle.fill('Circular title');
  await plotTitle.press('Tab');
  const draft = target => target.evaluate(async () => {
    const { state } = await import('./js/state.js');
    const size = value => (value === null || value === undefined || value === '' ? null : Number(value));
    return {
      title: state.activeDrawing().form.plot_title, titleFont: size(state.activeDrawing().adv.plot_title_font_size),
      definitionFont: size(state.activeDrawing().adv.def_font_size),
      rows: state.activeDrawing().linearRecordLayoutEnabled.value, replicon: state.activeDrawing().adv.linear_show_replicon
    };
  });
  const circular = await draft(page);
  expect(circular).toMatchObject({ title: 'Circular title', titleFont: 32, definitionFont: 28 });

  // The fixture omits config.linearRecordLayout; Linear starts from fresh defaults.
  await showDrawing(page, { kind: 'linear' });
  expect(await draft(page)).toEqual({ title: '', titleFont: null, definitionFont: null, rows: true, replicon: false });
  await expect(plotTitle).toHaveValue('');
  await plotTitle.fill('Linear title');
  await plotTitle.press('Tab');
  await showDrawing(page, { kind: 'circular' });
  expect(await draft(page)).toMatchObject({ title: 'Circular title', titleFont: 32, definitionFont: 28 });

  const file = info.outputPath('per-mode-title.gbdraw');
  const saved = await save(page, file);
  // Each drawing holds its own settings (Session 49).
  expect(savedDrawing(saved, 'circular').config.form.plot_title).toBe('Circular title');
  expect(savedDrawing(saved, 'linear').config.form.plot_title).toBe('Linear title');
  const context = await browser.newContext({
    baseURL: `http://127.0.0.1:${process.env.GBDRAW_WEB_TEST_PORT || 4173}`
  });
  try {
    const fresh = await context.newPage();
    await openApp(fresh);
    await load(fresh, file);
    expect(await draft(fresh)).toMatchObject({ title: 'Circular title', titleFont: 32, definitionFont: 28 });
    await showDrawing(fresh, { kind: 'linear' });
    expect(await draft(fresh)).toEqual({ title: 'Linear title', titleFont: null, definitionFont: null, rows: true, replicon: false });
  } finally {
    await context.close();
  }
});

test('matching current, historical, CLI-origin, and settings-only modes keep their Load behavior', async ({ page, browser }, info) => {
  test.setTimeout(360_000);
  await openApp(page);
  await load(page, await galleryFile(info, 'tobacco-chloroplast'));
  let state = await snapshot(page);
  expect([state.mode, state.generatedDrawingId, state.request.mode]).toEqual(['circular', 'circular', 'circular']);
  const previewWorker = await getDiagramWorkerActivity(page);
  expect(previewWorker.runs).toBe(0);
  expect(previewWorker.constructions).toBeLessThanOrEqual(1);

  const current = await save(page, info.outputPath('matching.gbdraw'));
  expect(current.ui.activeDrawingId).toBe('circular');
  await load(page, info.outputPath('matching.gbdraw'));
  state = await snapshot(page);
  expect([state.mode, state.generatedDrawingId, state.request.mode]).toEqual(['circular', 'circular', 'circular']);

  await load(page, path.join(process.cwd(), 'tests/fixtures/sessions/single.v41-bindings1.json'));
  state = await snapshot(page);
  expect([state.mode, state.generatedDrawingId, state.request.mode]).toEqual(['circular', 'circular', 'circular']);

  const cliPrefix = info.outputPath('cli-origin');
  const cliFile = `${cliPrefix}.gbdraw`;
  await promisify(execFile)('python', ['-m', 'gbdraw.cli', 'circular', '--gbk', linearSource,
    '-o', cliPrefix, '--format', 'svg', '--save_session'], {
    cwd: info.outputDir, env: { ...process.env, PYTHONPATH: process.cwd() }, timeout: 180_000
  });
  const cli = await readSessionFile(cliFile);
  expect(cli.config).toBeUndefined();
  await load(page, cliFile);
  state = await snapshot(page);
  expect([state.mode, state.generatedDrawingId, state.request.mode]).toEqual(['circular', 'circular', 'circular']);

  const settingsFile = path.join(process.cwd(), 'tests/fixtures/sessions/settings-only.v42.json.gz');
  const settings = JSON.parse(require('node:zlib').gunzipSync(await fs.readFile(settingsFile)));
  const context = await browser.newContext({
    baseURL: `http://127.0.0.1:${process.env.GBDRAW_WEB_TEST_PORT || 4173}`
  });
  try {
    const fresh = await context.newPage();
    await openApp(fresh);
    await load(fresh, settingsFile);
    state = await snapshot(fresh);
    expect(state.mode).toBe(settings.ui.mode);
    expect(state.request).toBeNull();
    expect(state.results).toEqual([]);
    // The shown mode takes the saved flat value and the other mode its saved
    // profile value, each in its own drawing.
    const axisColors = await fresh.evaluate(async () => {
      const { state: live } = await import('./js/state.js');
      return { circular: live.drawingOf('circular').adv.axis_stroke_color, linear: live.drawingOf('linear').adv.axis_stroke_color };
    });
    for (const mode of ['circular', 'linear']) {
      expect(axisColors[mode]).toBe(mode === settings.ui.mode
        ? settings.config.adv.axis_stroke_color
        : settings.config.modeProfiles.profiles[mode].values.axis_stroke_color);
    }
    await assertLegacyLoadConvertedOnce(fresh);
  } finally {
    await context.close();
  }
});

test('failed import after draft application restores the prior mode, profiles, sources, and Result', async ({ page }, info) => {
  test.setTimeout(240_000);
  await openApp(page);
  await load(page, await galleryFile(info, 'tobacco-chloroplast'));
  await showDrawing(page, { kind: 'linear' });
  await page.getByTestId('linear-genbank-1').setInputFiles(linearSource);
  const before = await snapshot(page);
  const sessionBytes = (await fs.readFile(await galleryFile(info, 'tobacco-chloroplast'))).toString('base64');
  const failure = await evaluateWithRetainedPromise(page, async (base64) => {
    const name = 'tobacco-chloroplast.gbdraw';
    const file = new File([Uint8Array.from(atob(base64), (c) => c.charCodeAt(0))], name);
    const { importSession } = (await import('/tests/web/helpers/session-caller.mjs')).callerSession(await import('./js/services/config.js'), (await import('./js/state.js')).state, window.__GBDRAW_APP__.sessionImportRollbackState);
    const result = await importSession({ target: { files: [file], value: 'selected' } }, {
      // A Gallery Session loads without a dialog; one would cancel the Load.
      confirmLoadRepairs: async () => false,
      beforePreviewMount: () => { throw new Error('S02 forced rollback'); }
    });
    return { status: result.status, error: result.error };
  }, sessionBytes);
  expect(failure).toMatchObject({ status: 'error', error: { code: 'UNKNOWN', stage: 'request-validation' } });
  expect(JSON.stringify(failure)).not.toContain('S02 forced rollback');
  const restored = await snapshot(page);
  for (const key of ['mode', 'generatedDrawingId', 'config', 'request', 'selectedResultIndex',
    'featurePanelTab', 'downloadDpi', 'circularSource', 'linearSource', 'history']) {
    expect(restored[key], `rollback ${key}`).toEqual(before[key]);
  }
  const canonicalSvgHashes = async results => page.evaluate(async rows => {
    const { sanitizeSvgContent } = await import('./js/services/svg-sanitization.js');
    const { serializeCleanSvg } = await import('./js/services/svg-serialization.js');
    return rows.map(({ content }) => {
      const svg = new DOMParser().parseFromString(
        sanitizeSvgContent(content, window.DOMPurify), 'image/svg+xml'
      ).documentElement;
      svg.removeAttribute('xmlns');
      svg.removeAttribute('xmlns:xlink');
      return serializeCleanSvg(svg);
    });
  }, results);
  const digest = content => createHash('sha256').update(content).digest('hex');
  expect((await canonicalSvgHashes(restored.results)).map(digest))
    .toEqual((await canonicalSvgHashes(before.results)).map(digest));
  const saved = await save(page, info.outputPath('after-rollback.gbdraw'));
  expect(saved.ui.activeDrawingId).toBe('linear');
  expect(savedDrawing(saved, 'circular').renderRequest.mode).toBe('circular');
});
