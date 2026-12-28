const { test, expect } = require('@playwright/test');
const fs = require('node:fs/promises');
const { gunzipSync } = require('node:zlib');
const { CURRENT_REQUEST_SCHEMA, CURRENT_SESSION_VERSION, NEWEST_READ_SESSION_VERSION, assertDiagramWorkerIdle, assertLegacyLoadConvertedOnce, generateAndWaitForResult, openApp, reveal, answerChoicePrompt, answerLoadRepairs, answerSessionTitle, expectSessionLoadedWithoutWarnings } = require('./helpers/app-lifecycle.cjs');
const { capture, assertCoherent, settle } = require('./helpers/visual-state.cjs');
const path = require('node:path');
const { showDrawing } = require('./helpers/drawing-bar.cjs');
const { addBlankLinearFiles } = require('./helpers/linear-inputs.cjs');
const { savedDrawing, shownSavedDrawing } = require('./helpers/saved-session.cjs');
const { circularFileInput } = require('./helpers/circular-inputs.cjs');
const { readSessionFile, readSessionFileEntries, readSessionFileJson, sessionFileBytesOf } = require('./helpers/session-file.cjs');

const snapshot = page => page.evaluate(async () => {
  const { state: s } = await import('./js/state.js');
  const { buildConfigData, getCommittedCanonicalSession } = await import('./js/services/config.js');
  const circular = s.drawingList().find(drawing => drawing.mode === 'circular');
  const linear = s.drawingList().find(drawing => drawing.mode === 'linear');
  return {
    mode: s.mode.value, config: buildConfigData(s.activeDrawing()),
    // A mode the project has no drawing of (a new Session starts with a Circular one) holds no source.
    circularSources: ['gb', 'gff', 'fasta'].map(key => Boolean(circular?.circularSources.some(card => card[key]))),
    linearSources: (linear ? linear.linearSeqs : []).map(row => ['gb', 'gff', 'fasta'].map(key => Boolean(row[key]))),
    results: s.results.value.length, catalog: s.featureCatalog.value,
    committed: getCommittedCanonicalSession(), error: s.errorLog.value
  };
});

const assertSourceFree = state => {
  expect(state.circularSources).toEqual([false, false, false]);
  expect(state.linearSources.flat().some(Boolean)).toBe(false);
  expect(state.results).toBe(0);
  expect(state.catalog).toBeNull();
  expect(state.committed).toBeNull();
};

// `again`: the page already downloaded this Session file name, so the Save asks first.
const save = async (page, testInfo, label, { again = false, title } = {}) => {
  let downloaded;
  const listener = download => { downloaded = download; };
  page.on('download', listener);
  try {
    await page.getByRole('button', { name: 'Save Session', exact: true }).click();
    if (title !== undefined) await answerSessionTitle(page, title);
    if (again) await answerChoicePrompt(page, 'Download the Session again?', 'download');
    // Await operation settlement, then assert once. Preserve the product error
    // as the red witness instead of reporting only a download timeout.
    await expect.poll(async () => Boolean(downloaded || (await snapshot(page)).error), { timeout: 180_000 }).toBe(true);
    const boundary = await snapshot(page);
    await fs.writeFile(testInfo.outputPath(`${label}-save-boundary.json`), JSON.stringify(boundary, null, 2));
    expect(boundary.error, 'Ordinary source-free Save must produce a Session download').toBeNull();
    expect(downloaded).toBeTruthy();
    const file = testInfo.outputPath(`${label}.gbdraw`);
    await downloaded.saveAs(file);
    return { file, document: await readSessionFile(file), entries: (await readSessionFileEntries(file)).resources };
  } finally {
    page.off('download', listener);
  }
};

const loadFile = async (page, file, message = 'Session loaded') => {
  const input = page.locator('input[accept*=".gbdraw"]');
  await input.setInputFiles(file);
  if (typeof message === 'string') {
    // A Session 27-44 Load converts through Python, which starts the diagram Worker first: without
    // the CI Pyodide snapshot that alone takes about 5 s, the expect default.
    await expect(page.locator('[data-app-notice]')).toContainText(message, { timeout: 120_000 });
    await expect(page.locator('[data-app-notice] li')).toHaveCount(0);
    await page.waitForFunction(() => !window.__GBDRAW_APP__.sessionImportPending);
    return;
  }
  // Rejected Load uses the operation alert. Await the import owner's finally
  // boundary before comparing the entire preserved Session below.
  await expect.poll(() => input.inputValue()).toBe('');
  await page.waitForFunction(() => !window.__GBDRAW_APP__.sessionImportPending);
  const actual = await page.evaluate(() => window.__GBDRAW_APP__.errorLog);
  const expected = await page.evaluate(async context => {
    const { normalizeUserFacingError } = await import('./js/utils/error-normalization.js');
    return normalizeUserFacingError({ code: 'INPUT_INVALID', operation: 'session-load', stage: 'request-validation',
      context: { reason: 'FIELDS', ...context } });
  }, message);
  expect(actual).toEqual(expected);
  expect(JSON.stringify(actual)).not.toMatch(
    message.reason === 'SESSION_TOO_NEW' ? /absent|axis_stroke_color|Invalid managed flag/ : /absent|axis_stroke_color|Invalid managed flag|newer than/);
  await expect(page.getByRole('alert', { name: 'Session not loaded' })).toContainText(expected.summary);
  return actual;
};

test('version 42 Linear settings migrate historical Ribbon and label visibility', async ({ page }, testInfo) => {
  const source = JSON.parse(gunzipSync(await fs.readFile(
    path.join(process.cwd(), 'tests/fixtures/sessions/settings-only.v42.json.gz')
  )));
  source.ui.mode = 'linear';
  source.config.modeProfiles.activeMode = 'linear';
  delete source.config.adv.pairwise_match_style;
  delete source.config.adv.linear_show_accession;
  delete source.config.adv.linear_show_length;
  delete source.config.modeProfiles.profiles.linear.values.pairwise_match_style;
  delete source.config.modeProfiles.profiles.linear.managed.pairwise_match_style;
  const missing = testInfo.outputPath('v42-linear-missing-match-style.json');
  await fs.writeFile(missing, JSON.stringify(source));

  page.on('dialog', dialog => dialog.accept());
  await openApp(page);
  await loadFile(page, missing);
  expect((await snapshot(page)).config.adv).toMatchObject({
    pairwise_match_style: 'ribbon',
    linear_accession_visibility: 'show',
    linear_length_visibility: 'show'
  });

  const explicit = structuredClone(source);
  explicit.config.adv.pairwise_match_style = 'curve';
  explicit.config.adv.linear_show_accession = false;
  explicit.config.adv.linear_show_length = true;
  explicit.config.adv.linear_accession_visibility = 'auto';
  const explicitFile = testInfo.outputPath('v42-linear-explicit-curve.json');
  await fs.writeFile(explicitFile, JSON.stringify(explicit));
  await loadFile(page, explicitFile);
  expect((await snapshot(page)).config.adv).toMatchObject({
    pairwise_match_style: 'curve',
    linear_accession_visibility: 'auto',
    linear_length_visibility: 'show'
  });
});

test('settings-only Session preserves non-default Circular and Linear profiles through real Save and fresh Load', async ({ browser, viewport }, testInfo) => {
  test.setTimeout(1_800_000);
  const contexts = [];
  const externalRequests = [];
  const fresh = async () => {
    const context = await browser.newContext({ viewport });
    contexts.push(context);
    await context.route('**/*', route => {
      if (new URL(route.request().url()).hostname === '127.0.0.1') return route.continue();
      externalRequests.push(route.request().url());
      return route.abort();
    });
    const page = await context.newPage();
    page.setDefaultTimeout(20000);
    page.on('dialog', dialog => dialog.accept());
    await openApp(page);
    return page;
  };
  try {
    const page = await fresh();
    assertSourceFree(await snapshot(page));
    await (await reveal(page.locator('#circular-label-mode'))).selectOption('both');
    await (await reveal(page.locator('#circular-track-preset'))).selectOption('middle');
    await showDrawing(page, { kind: 'linear' });
    await (await reveal(page.locator('#linear-show-labels'))).selectOption('all');
    await showDrawing(page, { kind: 'circular' });
    const before = await snapshot(page);
    expect(before.config.form.labels_mode).toBe('both');
    expect(before.config.form.track_type).toBe('middle');
    // Stale run metadata must not turn source-free settings into a committed artifact.
    await page.evaluate(async () => {
      const { state } = await import('./js/state.js');
      state.annotationWarnings.value = [{ code: 'feature_selector_unmatched', setId: 'prior',
        annotationId: 'prior-row', recordId: 'prior-record', recordIndex: 0,
        missingCount: 1, message: 'Prior unmatched selector', resultIndex: 0, resultName: 'prior.svg' }];
      state.trackSlotResolvedGeometry.value = { schema: 1, records: [] };
    });
    const saved = await save(page, testInfo, 'first', { title: 'J08 settings' });
    expect(saved.document.version).toBe(CURRENT_SESSION_VERSION);
    expect(saved.document).not.toHaveProperty('runMetadata');
    // Each drawing's settings are its own (Session 49).
    for (const id of ['circular', 'linear']) {
      expect(savedDrawing(saved.document, id).config.adv).not.toHaveProperty('linear_show_accession');
      expect(savedDrawing(saved.document, id).config.adv).not.toHaveProperty('linear_show_length');
    }
    assertSourceFree(await snapshot(page));
    await assertDiagramWorkerIdle(page);

    const restored = await fresh();
    await restored.locator('input[accept*=".gbdraw"]').setInputFiles(saved.file);
    await expectSessionLoadedWithoutWarnings(restored);
    await restored.waitForFunction(() => !window.__GBDRAW_APP__.sessionImportPending);
    const after = await snapshot(restored);
    assertSourceFree(after);
    expect(after.mode).toBe('circular');
    expect(after.config.form.labels_mode).toBe('both');
    expect(after.config.form.track_type).toBe('middle');
    expect(after.config).toEqual(before.config);
    await assertDiagramWorkerIdle(restored);
    const again = await save(restored, testInfo, 'second');
    expect(again.document.drawings).toEqual(saved.document.drawings);
    expect(again.document.resources).toEqual(saved.document.resources);
    await showDrawing(restored, { kind: 'linear' });
    expect((await snapshot(restored)).config.form.show_labels_linear).toBe('all');
    await showDrawing(restored, { kind: 'circular' });
    expect((await snapshot(restored)).config.form.labels_mode).toBe('both');
    await assertDiagramWorkerIdle(restored);
    // Original J08's real source/Generate/Undo/Redo suffix, with restored
    // non-default settings checked against the resulting request and output.
    const missingSource = await generateAndWaitForResult(restored, { expectedStatus: 'error' });
    expect(missingSource.errorSummary).toMatch(/input|GenBank|file/i);
    assertSourceFree(await snapshot(restored));
    await circularFileInput(restored, 'gb').setInputFiles(
      path.join(process.cwd(), 'tests/fixtures/sessions/cli-web-mito.gb'));
    await restored.waitForFunction(async () =>
      (await import('./js/state.js')).state.drawingList().find((drawing) => drawing.mode === 'circular').circularRecordDiscovery.status !== 'loading');
    await generateAndWaitForResult(restored);
    const generated = await snapshot(restored);
    expect(generated.committed.renderRequest.diagramOptions.configOverrides['canvas.circular.track_type']).toBe('middle');
    expect(generated.committed.renderRequest.diagramOptions.configOverrides['labels.circular.scope']).toBe('both');
    const visual = await capture(restored, testInfo, 'generated-settings');
    await assertCoherent(visual, 'settings applied by Generate');
    expect(await restored.locator('.origin-top svg text[data-label-feature-id]').count()).toBeGreaterThan(0);
    await restored.getByRole('button', { name: 'Undo', exact: true }).click();
    await settle(restored);
    const undone = await snapshot(restored);
    expect(undone.results).toBe(0);
    expect(undone.committed).toBeNull();
    expect(undone.config.form.labels_mode).toBe('both');
    await restored.getByRole('button', { name: 'Redo', exact: true }).click();
    await settle(restored);
    expect((await snapshot(restored)).committed.renderRequest).toEqual(generated.committed.renderRequest);
    const redone = await capture(restored, testInfo, 'redone-settings');
    await assertCoherent(redone, 'Redo Generate');
    expect(redone.completed.selected).toEqual(visual.completed.selected);
    await generateAndWaitForResult(restored);
    const repeated = await capture(restored, testInfo, 'repeated-settings');
    await assertCoherent(repeated, 'repeated Generate');
    expect(repeated.completed.selected).toEqual(visual.completed.selected);
    expect(externalRequests).toEqual([]);
  } finally {
    for (const context of contexts) await context.close();
  }
});

test('settings-only Load replaces existing work, and canceled or refused candidates preserve the complete prior Session', async ({ page }, testInfo) => {
  test.setTimeout(1_800_000);
  page.setDefaultTimeout(20000);
  page.on('dialog', dialog => dialog.accept());
  await openApp(page);
  await loadFile(page, path.join(process.cwd(), 'gbdraw/web/gallery/sessions/HmmtDNA_basic_circular.gbdraw'));
  const runMetadata = await page.evaluate(async () => {
    const { state } = await import('./js/state.js');
    state.annotationWarnings.value = [{ code: 'feature_selector_unmatched', setId: 'annotation-set',
      annotationId: 'missing-selector', recordId: 'record', recordIndex: 0, missingCount: 1,
      message: 'Unmatched annotation selector', resultIndex: 0, resultName: state.results.value[0].name }];
    state.trackSlotResolvedGeometry.value = { schema: 1, records: [] };
    return { annotationWarnings: state.annotationWarnings.value, trackSlotGeometry: state.trackSlotResolvedGeometry.value };
  });
  const committed = (await snapshot(page)).committed.renderRequest;
  // Save writes the loaded Gallery request (schema 8) in the current schema.
  const promoted = { ...committed, schema: CURRENT_REQUEST_SCHEMA,
    diagramOptions: { ...committed.diagramOptions, featureOverrides: [] } };
  await showDrawing(page, { kind: 'linear' });
  await settle(page);
  const inactive = await snapshot(page);
  expect(inactive.circularSources[0]).toBe(true);
  expect(inactive.linearSources.flat().some(Boolean)).toBe(false);
  // E1: Linear has no Result of its own, so it shows and exports none; Save
  // still writes the Circular Result. The Linear drawing shown at Save has no
  // file, changed setting, edit, or Result, so Save does not write it and Load
  // opens the saved drawing of the previous tab, the Circular one (PD-OI-090
  // 〔Save と Load〕, R16-8). Run metadata belongs to each drawing.
  expect(inactive.results).toBe(0);
  expect(await page.locator('.origin-top svg').count()).toBe(0);
  const inactiveSave = await save(page, testInfo, 'inactive-source');
  expect(savedDrawing(inactiveSave.document, 'circular').renderRequest).toEqual(promoted);
  // Save writes every notice list, as the gbdraw command does (`build_run_metadata`).
  expect(savedDrawing(inactiveSave.document, 'circular').runMetadata)
    .toEqual({ ...runMetadata, featureIdentityNotices: [], comparisonWarnings: [] });
  expect(inactiveSave.document.drawings.map(drawing => drawing.id)).toEqual(['circular']);
  expect(inactiveSave.document.ui.activeDrawingId).toBe('circular');
  await loadFile(page, inactiveSave.file);
  const runState = () => page.evaluate(async () => {
    const { state } = await import('./js/state.js');
    return { annotationWarnings: state.annotationWarnings.value, trackSlotGeometry: state.trackSlotResolvedGeometry.value };
  });
  expect(await runState()).toEqual(runMetadata);
  await showDrawing(page, { kind: 'linear' });
  expect(await runState()).toEqual({ annotationWarnings: [], trackSlotGeometry: null });
  await showDrawing(page, { kind: 'circular' });
  expect(await runState()).toEqual(runMetadata);
  expect((await snapshot(page)).circularSources[0]).toBe(true);
  expect((await snapshot(page)).committed.renderRequest).toEqual(promoted);
  const full = await save(page, testInfo, 'full-control', { again: true });
  const before = await snapshot(page);
  const visual = await capture(page, testInfo, 'before-rejected-loads');
  await assertCoherent(visual, 'prior valid Session');
  // A Session 47 with no `renderRequest` key loads as settings only with a
  // row (K22, OV-785; tests/web/stored-request-read.test.mjs), so it is not here.
  // Only the receipt's refusal classes refuse (〔拒否〕: a newer version); a
  // file Load can read in part lists what it cannot restore before it changes
  // anything (BA-D25), and Cancel keeps the prior Session. A retired home that
  // the mode slice fills is dropped with no row (E-OD03), so that file loads as
  // the same Session.
  // A Session 49 Load names a drawing's value by its place in `drawings`.
  const at = id => full.document.drawings.findIndex(drawing => drawing.id === id);
  // A drawing's Load rows name it by its name (OV-4772).
  const drawingName = id => full.document.drawings[at(id)].name;
  expect(full.document.drawings.map(drawing => drawing.id)).toEqual(['circular']);
  expect(savedDrawing(full.document, 'circular').webFiles.bindings.d_color).toBeNull();
  // Each expected row is `{ items, details }`: the list names no place; Details names it (OV-4501).
  const unbound =(slot, id = 'circular') => ({ items: ['Input files: 1 saved entry could not be read and was dropped.'],
    details: [`drawings[${at(id)}].webFiles.bindings.${slot}`] });
  // The drawing stays without its saved diagram, with its settings and the input files they name (OV-3472).
  const requestDropped = { items: [`Saved diagram of the drawing "${drawingName('circular')}": the settings of the saved diagram could not be read.`
    + ' The saved diagram, its Results, the feature list and the run metadata are left out; the drawing keeps its settings and the input files they name.'],
    details: [`drawings[${at('circular')}].renderRequest ("${drawingName('circular')}")`] };
  const cases = [
    ['config', d => { savedDrawing(d, 'circular').config.form = []; }, { items: ['Settings: the saved value "[]" cannot be used; the default is used instead.'], details: [`drawings[${at('circular')}].config.form = "[]"`] }],
    ['binding', d => { savedDrawing(d, 'circular').webFiles.bindings.circularSources[0].gb.resourceId = 'absent'; }, unbound('circularSources[0].gb')],
    ['version', d => { d.version = 999; }, { field: 'schema', reason: 'SESSION_TOO_NEW', sessionVersion: 999, latestSessionVersion: NEWEST_READ_SESSION_VERSION }],
    // A top-level `config` is the pre-49 shape: the file takes the migrated path and opens the Circular drawing, not the one shown at Save.
    // A Session 49 holds each drawing's settings in its drawing only (Session format).
    ['retired-config', d => { d.config = structuredClone(savedDrawing(d, 'circular').config); }, 'Session loaded'],
    // A null request of a file that holds Results reads as a missing one (E-OD29).
    ['null-request-with-result', d => { savedDrawing(d, 'circular').renderRequest = null; }, requestDropped],
    // The Gallery drawing changed none of its palette's colors, so Save binds no
    // Default colors table and only its GenBank input is lost (OV-3257); the
    // unused Linear drawing is not saved (R16-8).
    ['resource', d => { d.resources = {}; }, { items: [...requestDropped.items, ...unbound('circularSources[0].gb').items],
      details: [...unbound('circularSources[0].gb').details, ...requestDropped.details] }]
  ];
  for (const [name, mutate, expected] of cases) {
    // The saved file with its document changed: a Session 51 is a .gbdraw file (receipt session.file-container).
    const candidate = await readSessionFileJson(full.file);
    mutate(candidate);
    const file = testInfo.outputPath(`${name}.gbdraw`);
    await fs.writeFile(file, await sessionFileBytesOf(candidate));
    let error = null;
    if (expected.items) {
      await page.locator('input[accept*=".gbdraw"]').setInputFiles(file);
      await answerLoadRepairs(page, expected.items, 'cancel', { details: expected.details });
      // The Cancel click leaves the pointer over the diagram; its hover is not Session state.
      await page.mouse.move(0, 0);
      await page.waitForFunction(() => !window.__GBDRAW_APP__.sessionImportPending);
    } else {
      error = (await loadFile(page, file, expected)) ?? null;
    }
    // A Load that succeeds opens the saved drawings only; the unused Linear drawing made above is not saved (R16-8),
    // so the loaded project holds none until the next case makes it again.
    const loaded = expected === 'Session loaded';
    expect(await snapshot(page), `${name}: complete state at Load completion`)
      .toEqual({ ...before, error, ...(loaded ? { linearSources: [] } : {}) });
    const after = await capture(page, testInfo, `kept-${name}`);
    await assertCoherent(after, `${name}: canceled, refused or same Load`);
    expect(after.completed.selected).toEqual(visual.completed.selected);
    if (loaded) {
      await showDrawing(page, { kind: 'linear' });
      await showDrawing(page, { kind: 'circular' });
    }
  }
  await loadFile(page, path.join(process.cwd(), 'tests/fixtures/sessions/settings-only.v42.json.gz'));
  const replaced = await snapshot(page);
  assertSourceFree(replaced);
  expect(replaced.config.form.labels_mode).toBe('both');
  expect(replaced.config.form.track_type).toBe('middle');
  expect(await page.locator('.origin-top svg').count()).toBe(0);
  // A Session 27-44 Load makes one Python conversion and no render run.
  await assertLegacyLoadConvertedOnce(page);
  const saved = await save(page, testInfo, 'replacement');
  expect(shownSavedDrawing(saved.document).renderRequest).toBeNull();
  expect(saved.document.resources).toEqual({});
});

test('both modes\' settings and auxiliary file bytes survive settings-only Save Load Save', async ({ page, browser }, testInfo) => {
  test.setTimeout(1_800_000);
  page.setDefaultTimeout(20000);
  page.on('dialog', dialog => dialog.accept());
  await openApp(page);
  // Distinct explicit values in each mode's drawing.
  await page.evaluate(() => { window.__GBDRAW_APP__.adv.axis_stroke_color = '#13579b'; });
  await showDrawing(page, { kind: 'linear' });
  await (await reveal(page.locator('#linear-show-labels'))).selectOption('all');
  await page.evaluate(() => { window.__GBDRAW_APP__.adv.axis_stroke_color = '#2468ac'; });
  // Empty input rows can carry auxiliary depth files and retain their identity.
  await addBlankLinearFiles(page, 2);
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.length)).toBe(2);
  await page.evaluate(async () => {
    const bound = (await import('./js/services/drawing/inputs.js')).registerInputFileTree.bind(null, (await import('./js/state.js')).state.inputFiles);
    window.__GBDRAW_APP__.linearSeqs[1].depth = bound(new File(['chr1\t1\t10\n'], 'depth.tsv', { lastModified: 123 }));
  });
  const bytes = Buffer.from('CDS\tgene,product,locus_tag\r\n');
  await page.getByLabel('Priority File (TSV)', { exact: true }).setInputFiles({
    name: 'priority.tsv', mimeType: 'text/tab-separated-values', buffer: bytes
  });
  const original = await save(page, testInfo, 'profiles', { title: 'Profiles and priority' });
  await assertDiagramWorkerIdle(page);
  const binding = savedDrawing(original.document, 'linear').webFiles.bindings.qualifier_priority;
  expect(original.entries[binding.resourceId].bytes).toEqual(bytes);
  expect(savedDrawing(original.document, 'circular').config.adv.axis_stroke_color).toBe('#13579b');
  expect(savedDrawing(original.document, 'linear').config.adv.axis_stroke_color).toBe('#2468ac');
  const context = await browser.newContext();
  try {
    const restored = await context.newPage();
    restored.on('dialog', dialog => dialog.accept());
    await openApp(restored);
    await loadFile(restored, original.file);
    const state = await snapshot(restored);
    assertSourceFree(state);
    expect(state.mode).toBe('linear');
    expect(state.config.adv.axis_stroke_color).toBe('#2468ac');
    const again = await save(restored, testInfo, 'profiles-again');
    expect(again.document.drawings).toEqual(original.document.drawings);
    expect(again.document.resources).toEqual(original.document.resources);
    expect(again.entries).toEqual(original.entries);
    await showDrawing(restored, { kind: 'circular' });
    expect((await snapshot(restored)).config.adv.axis_stroke_color).toBe('#13579b');
    await showDrawing(restored, { kind: 'linear' });
    expect((await snapshot(restored)).config.adv.axis_stroke_color).toBe('#2468ac');
    await assertDiagramWorkerIdle(restored);
  } finally { await context.close(); }
});
