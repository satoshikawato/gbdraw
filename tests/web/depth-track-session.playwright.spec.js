const { test, expect } = require('@playwright/test');
const { mkdirSync, readFileSync, writeFileSync } = require('node:fs');
const { spawnSync } = require('node:child_process');
const { join, resolve } = require('node:path');
const { showDrawing, showPhonePane, newDrawingFromMenu, drawingTab, shownDrawing } = require('./helpers/drawing-bar.cjs');
const { savedDrawing, shownSavedDrawing } = require('./helpers/saved-session.cjs');
const { gallerySessionBytes, readSessionFile } = require('./helpers/session-file.cjs');
const sessionDocuments = () => import(require('node:url').pathToFileURL(require('node:path').join(__dirname, 'helpers/session-documents.mjs')).href);
const catalogOf = async (tag) => (await import(require('node:url').pathToFileURL(
  join(__dirname, '../../gbdraw/web/js/utils/i18n-catalogs', `${tag}.js`)
).href)).default;
const {
  CURRENT_SESSION_VERSION,
  assertDiagramWorkerIdle,
  assertSingleWorkerRun,
  assertWorkerReuseAcrossHelperAndRender,
  evaluateWithRetainedPromise,
  generateAndWaitForResult,
  getDiagramWorkerActivity,
  openApp,
  openLinearFileCards,
  reveal,
  waitForAppShell,
  expectSessionLoadedWithoutWarnings,
  answerLoadRepairs,
  waitForSessionLoadAtRest,
} = require('./helpers/app-lifecycle.cjs');
const { circularFileInput } = require('./helpers/circular-inputs.cjs');

const repoRoot = resolve(process.env.GBDRAW_REPO || process.cwd());
const bgcSessionPath = join(repoRoot, 'tests/test_inputs/BGC0000708-BGC0000713.gbdraw');
const hmmtDnaPath = join(repoRoot, 'tests/test_inputs/HmmtDNA.gbk');
const repeatRegionGenbankPath = join(repoRoot, 'tests/test_inputs/NC_001454.1.gbk');
const sparseGenbankAPath = join(repoRoot, 'tests/test_inputs/BGC0000708.gbk');
const sparseGenbankBPath = join(repoRoot, 'tests/test_inputs/BGC0000709.gbk');

const storedZipEntryNames = (path) => {
  const bytes = readFileSync(path);
  const names = [];
  let offset = 0;
  while (offset + 30 <= bytes.length && bytes.readUInt32LE(offset) === 0x04034B50) {
    const size = bytes.readUInt32LE(offset + 18);
    const nameLength = bytes.readUInt16LE(offset + 26);
    const extraLength = bytes.readUInt16LE(offset + 28);
    const nameStart = offset + 30;
    const dataStart = nameStart + nameLength + extraLength;
    names.push(bytes.subarray(nameStart, nameStart + nameLength).toString('utf8'));
    offset = dataStart + size;
  }
  return names;
};

test('diagram Worker startup leaves no main-thread Python runtime', { tag: '@pr-smoke' }, async ({ page }) => {
  test.setTimeout(180000);
  const genbank = readFileSync(hmmtDnaPath, 'utf8');
  await openApp(page);
  await assertDiagramWorkerIdle(page);
  expect(await page.evaluate(() => ({
    mainLoaderPresent: typeof window.loadPyodide === 'function',
    mainRuntimeStatePresent: Object.prototype.hasOwnProperty.call(
      window.__GBDRAW_APP__,
      'pyodideReady'
    ),
    repeatRegion: window.__GBDRAW_APP__.currentColors.repeat_region
  }))).toEqual({
    mainLoaderPresent: false,
    mainRuntimeStatePresent: false,
    repeatRegion: '#d3d3d3'
  });

  const helperResult = await page.evaluate(async () => {
    const {
      DIAGRAM_HELPER_OPERATIONS,
      runDiagramHelperOperation
    } = await import('/gbdraw/web/js/services/diagram-generation.js');
    const response = await runDiagramHelperOperation(
      DIAGRAM_HELPER_OPERATIONS.EVALUATE_RULES,
      { features: [], rules: [], kind: 'color' }
    );
    return response.result;
  });
  expect(Array.isArray(helperResult.matches)).toBe(true);
  const helperOnlyActivity = await getDiagramWorkerActivity(page);
  expect({
    constructions: helperOnlyActivity.constructions,
    initializations: helperOnlyActivity.initializations,
    helpers: helperOnlyActivity.helpers,
    runs: helperOnlyActivity.runs,
    settledInitializations: helperOnlyActivity.settledInitializations,
    settledHelpers: helperOnlyActivity.settledHelpers,
    settledRuns: helperOnlyActivity.settledRuns
  }).toEqual({
    constructions: 1,
    initializations: 1,
    helpers: 1,
    runs: 0,
    settledInitializations: 1,
    settledHelpers: 1,
    settledRuns: 0
  });

  const chooser = page.waitForEvent('filechooser');
  await page.getByRole('button', { name: 'Add GenBank/DDBJ files', exact: true }).click();
  await (await chooser).setFiles({
    name: 'simple-worker-only.gbk',
    mimeType: 'text/plain',
    buffer: Buffer.from(genbank)
  });
  await expect.poll(() => page.evaluate(
    () => window.__GBDRAW_APP__.circularRecordList.length
  )).toBe(1);
  expect(await page.evaluate(() => ({
    mainLoaderPresent: typeof window.loadPyodide === 'function',
    mainRuntimeStatePresent: Object.prototype.hasOwnProperty.call(
      window.__GBDRAW_APP__,
      'pyodideReady'
    )
  }))).toEqual({
    mainLoaderPresent: false,
    mainRuntimeStatePresent: false
  });

  const generated = await generateAndWaitForResult(page);
  expect(generated).toMatchObject({
    result: { status: 'ok' },
    errorSummary: '',
    errorDetails: [],
    resultCount: 1,
    committedResult: true
  });
  await assertWorkerReuseAcrossHelperAndRender(page);
  await assertSingleWorkerRun(page);
  expect(await page.evaluate(() => ({
    mainLoaderPresent: typeof window.loadPyodide === 'function',
    mainRuntimeStatePresent: Object.prototype.hasOwnProperty.call(
      window.__GBDRAW_APP__,
      'pyodideReady'
    )
  }))).toEqual({
    mainLoaderPresent: false,
    mainRuntimeStatePresent: false
  });
});

const inspectSparseDepthResult = async (page) => page.evaluate(() => {
  const app = window.__GBDRAW_APP__;
  const content = app.currentResults()[0]?.content || '';
  const svg = new DOMParser().parseFromString(content, 'image/svg+xml').documentElement;
  const depthGroups = (slotId) => [
    ...svg.querySelectorAll(
      `g[data-gbdraw-slot-id="${slotId}"][data-gbdraw-slot-renderer="depth"]`
    )
  ];
  const recordIndexForGroup = (group) => {
    for (
      let sibling = group?.nextElementSibling;
      sibling;
      sibling = sibling.nextElementSibling
    ) {
      if (sibling.matches(
        'g[data-gbdraw-role="record-definition"][data-gbdraw-record-index]'
      )) {
        return Number.parseInt(sibling.getAttribute('data-gbdraw-record-index'), 10);
      }
    }
    return null;
  };
  const depthGroup = (slotId, recordIndex) => depthGroups(slotId)
    .find((group) => recordIndexForGroup(group) === recordIndex);
  const hasAxis = (group) => Boolean(group?.querySelector(':scope > g'));
  const groupFills = (group) => {
    if (!group) return [];
    return [group, ...group.querySelectorAll('[fill]')]
      .map((element) => String(element.getAttribute('fill') || '').toLowerCase())
      .filter(Boolean);
  };
  const depthARecord1 = depthGroup('depth_a', 0);
  const depthARecord2 = depthGroup('depth_a', 1);
  const depthBRecord1 = depthGroup('depth_b', 0);
  const depthBRecord2 = depthGroup('depth_b', 1);
  const args = Array.isArray(app.lastRunInfo?.invocation?.args)
    ? app.lastRunInfo.invocation.args
    : [];
  const depthArgs = [];
  args.forEach((arg, index) => {
    if (arg === '--depth_track') depthArgs.push(args.slice(index + 1, index + 3));
  });
  return {
    resultCount: app.results?.length || 0,
    groups: {
      depthARecord1: Boolean(depthARecord1),
      depthARecord1Axis: hasAxis(depthARecord1),
      depthARecord2: Boolean(depthARecord2),
      depthBRecord1: Boolean(depthBRecord1),
      depthBRecord2: Boolean(depthBRecord2),
      depthBRecord2Axis: hasAxis(depthBRecord2)
    },
    depthAFills: groupFills(depthARecord1),
    depthBFills: groupFills(depthBRecord2),
    depthArgs
  };
});

const inspectCircularSparseDepthResult = async (page) => page.evaluate(() => {
  const app = window.__GBDRAW_APP__;
  const content = app.currentResults()[0]?.content || '';
  const svg = new DOMParser().parseFromString(content, 'image/svg+xml').documentElement;
  const depthGroups = (slotId) => [
    ...svg.querySelectorAll(
      `g[data-gbdraw-slot-id="${slotId}"][data-gbdraw-slot-renderer="depth"]`
    )
  ];
  const recordIndexForGroup = (group) => {
    const featureGroup = group?.parentElement?.querySelector(
      'g[data-gbdraw-slot-renderer="features"][data-gbdraw-record-index]'
    );
    return featureGroup
      ? Number.parseInt(featureGroup.getAttribute('data-gbdraw-record-index'), 10)
      : null;
  };
  const depthGroup = (slotId, recordIndex) => depthGroups(slotId)
    .find((group) => recordIndexForGroup(group) === recordIndex);
  const hasAxis = (group) => Boolean(group?.querySelector(':scope > g'));
  const groupFills = (group) => {
    if (!group) return [];
    return [group, ...group.querySelectorAll('[fill]')]
      .map((element) => String(element.getAttribute('fill') || '').toLowerCase())
      .filter(Boolean);
  };
  const depthARecord1 = depthGroup('depth_1', 0);
  const depthARecord2 = depthGroup('depth_1', 1);
  const depthBRecord1 = depthGroup('depth_2', 0);
  const depthBRecord2 = depthGroup('depth_2', 1);
  const args = Array.isArray(app.lastRunInfo?.invocation?.args)
    ? app.lastRunInfo.invocation.args
    : [];
  const depthArgs = [];
  args.forEach((arg, index) => {
    if (arg === '--depth_track') depthArgs.push(args.slice(index + 1, index + 3));
  });
  return {
    groups: {
      depthARecord1: Boolean(depthARecord1),
      depthARecord1Axis: hasAxis(depthARecord1),
      depthARecord2: Boolean(depthARecord2),
      depthBRecord1: Boolean(depthBRecord1),
      depthBRecord2: Boolean(depthBRecord2),
      depthBRecord2Axis: hasAxis(depthBRecord2)
    },
    depthAFills: groupFills(depthARecord1),
    depthBFills: groupFills(depthBRecord2),
    depthArgs
  };
});

const runDiagramWithDiagnostics = async (page) => evaluateWithRetainedPromise(page, async () => {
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

test('Circular GFF3 mode exposes one Add files zone for its GFF3 and FASTA files', async ({ page }) => {
  await openApp(page, { waitForPalette: false });

  const zone = page.locator('[data-circular-file-add] [role=button]');
  await expect(zone).toHaveAccessibleName('Add GenBank/DDBJ files');
  await page.getByLabel('GFF3 + FASTA', { exact: true }).check();

  await expect(zone).toHaveCount(1);
  await expect(zone).toHaveAccessibleName('Add GFF3 and FASTA files');
  await expect(page.locator('[data-circular-file-add] input[type=file]')).toHaveAttribute('accept', /^\.gff,\.gff3,\.fa,/);
});

test('Circular enabled options render without an undefined-property warning', async ({ page }) => {
  const warnings = [];
  page.on('console', (message) => {
    if (message.type() === 'warning' && message.text().includes('enabledOptionClass')) {
      warnings.push(message.text());
    }
  });
  await openApp(page, { waitForPalette: false });

  for (const name of ['Separate Strands', 'Resolve Overlaps']) {
    const checkbox = await reveal(page.getByRole('checkbox', { name, exact: true, includeHidden: true }));
    await expect(checkbox).toBeEnabled();
    const label = checkbox.locator('..');
    await expect.soft(label).toHaveClass(/\btext-slate-700\b/);
    await expect.soft(label).toHaveClass(/\bcursor-pointer\b/);
  }
  expect(warnings).toEqual([]);
});

test('Show Depth stays disabled until a depth TSV is uploaded', async ({ page }) => {
  await openApp(page, { waitForPalette: false });

  const showDepthCheckbox = await reveal(page.locator('label:has-text("Show Depth") input[type="checkbox"]').first());
  await expect(showDepthCheckbox).toBeDisabled();
  await expect(showDepthCheckbox).not.toBeChecked();

  await page.evaluate(() => {
    window.__GBDRAW_APP__.addCircularDepthTrack();
  });
  await expect(showDepthCheckbox).toBeDisabled();
  await expect(showDepthCheckbox).not.toBeChecked();

  await page.evaluate(() => {
    const file = new File(['position\tdepth\n1\t12\n'], 'depth.tsv', {
      type: 'text/tab-separated-values'
    });
    window.__GBDRAW_APP__.setCircularDepthFile(0, file);
  });
  await expect(showDepthCheckbox).toBeEnabled();
  await expect(showDepthCheckbox).toBeChecked();

  await page.evaluate(() => {
    window.__GBDRAW_APP__.setCircularDepthFile(0, null);
  });
  await expect(showDepthCheckbox).toBeDisabled();
  await expect(showDepthCheckbox).not.toBeChecked();
});

test('Linear Depth above Features generates with repeat_region underlays', async ({ page }) => {
  test.setTimeout(300000);
  const genbank = readFileSync(repeatRegionGenbankPath, 'utf8');
  await openApp(page);

  await showDrawing(page, { kind: 'linear' });
  const outcome = await evaluateWithRetainedPromise(page, async (genbankText) => {
    const app = window.__GBDRAW_APP__;
    const { state } = await import('./js/state.js');
    app.setLinearInputType('gb');
    app.setLinearSeqPrimaryFile(0, 'gb', new File([genbankText], 'repeat-region.gbk', {
      type: 'text/plain',
      lastModified: 19
    }));
    app.setLinearDepthFile(app.linearSeqs[0], 0, new File([
      'reference_name\tposition\tdepth\n' +
      'NC_001454.1\t1\t12\n' +
      'NC_001454.1\t80\t18\n' +
      'NC_001454.1\t160\t9\n'
    ], 'repeat-region-depth.tsv', {
      type: 'text/tab-separated-values',
      lastModified: 20
    }));
    Object.assign(app.form, {
      show_gc: false,
      show_skew: false,
      show_depth: true,
      show_labels_linear: 'none',
      legend: 'none'
    });
    if (!app.adv.features.includes('repeat_region')) {
      app.adv.features.push('repeat_region');
    }
    app.adv.feature_shapes = {
      ...(app.adv.feature_shapes || {}),
      repeat_region: 'underlay'
    };
    app.adv.linear_track_slots.splice(
      0,
      app.adv.linear_track_slots.length,
      {
        id: 'depth_3',
        renderer: 'depth',
        enabled: true,
        side: 'above',
        z: 0,
        params: { track_index: 0 }
      },
      {
        id: 'features',
        renderer: 'features',
        enabled: true,
        side: 'overlay',
        z: 0,
        params: {}
      }
    );
    app.adv.linear_track_slots_axis_index = 1;
    app.adv.linear_track_slots_enabled = true;
    app.results.splice(0, app.results.length);
    state.trackSlotResolvedGeometry.value = null;

    const result = await app.runAnalysis();
    const geometry = state.trackSlotResolvedGeometry.value;
    const firstRecord = geometry?.records?.find((record) => (
      Number(record?.resultIndex ?? 0) === 0 &&
      Number(record?.recordIndex ?? 0) === 0
    ));
    const slots = firstRecord?.slots || [];
    const content = app.currentResults()[0]?.content || '';
    const svg = new DOMParser().parseFromString(content, 'image/svg+xml');
    const underlayPaintIndex = content.indexOf(
      'data-gbdraw-slot-id="__gbdraw_auto_feature_underlay_slot__"'
    );
    const foregroundPaintIndex = content.indexOf(
      'data-gbdraw-slot-id="features"'
    );
    return {
      result,
      errorSummary: String(app.errorLog?.summary || ''),
      errorDetails: Array.isArray(app.errorLog?.details)
        ? app.errorLog.details.map((detail) => String(detail))
        : [],
      resultCount: app.results?.length || 0,
      mode: geometry?.mode || null,
      slotIds: slots.map((slot) => slot.slotId),
      depthSide: slots.find((slot) => slot.slotId === 'depth_3')?.side || null,
      featureSide: slots.find((slot) => slot.slotId === 'features')?.side || null,
      underlayCount: svg.querySelectorAll(
        '[data-gbdraw-auto-feature-underlay="true"]'
      ).length,
      underlayPaintsFirst: (
        underlayPaintIndex >= 0 &&
        foregroundPaintIndex >= 0 &&
        underlayPaintIndex < foregroundPaintIndex
      )
    };
  }, genbank);

  expect(outcome).toMatchObject({
    result: { status: 'ok' },
    errorSummary: '',
    errorDetails: [],
    resultCount: 1,
    mode: 'linear',
    depthSide: 'above',
    featureSide: 'overlay',
    underlayPaintsFirst: true
  });
  expect(outcome.slotIds).toEqual([
    '__gbdraw_auto_feature_underlay_slot__',
    'depth_3',
    'features'
  ]);
  expect(outcome.underlayCount).toBeGreaterThan(0);
});

// Two Depth series nobody named are Depth 1 and Depth 2 wherever the app names
// them, as the figure and the CLI do: the series cards of both modes, the Linear
// File card rows, the Depth row's series options and the Depth row's legend-label
// placeholder (OV-1508). The name is figure text, English in every UI language.
// A Depth row's height edit on a series without stored settings gives it the
// series owner's defaults: no name and the series color (OV-1510).
test('two unnamed Depth series are named Depth 1 and Depth 2 on every surface that names them', async ({ page }) => {
  await openApp(page, { waitForPalette: false });
  const files = () => [1, 2].map((n) => new File([`position\tdepth\n1\t${n}0\n`], `reads-${n}.tsv`, { type: 'text/tab-separated-values' }));
  const names = () => page.evaluate(() => {
    const text = (element) => element?.textContent.replace(/\s+/g, ' ').trim() ?? null;
    const titles = [...document.querySelectorAll('input[aria-label="Depth legend title"], input[aria-label$=" legend title"][aria-label^="Depth "]')]
      .filter((input) => input.offsetParent);
    return {
      cards: titles.map((input) => text(input.closest('.rounded')?.querySelector('.truncate'))),
      placeholders: titles.map((input) => input.placeholder),
      // Each File card lists every series; the rows of all cards name them alike.
      fileRows: [...new Set([...document.querySelectorAll('[data-linear-source-depth-series]')].map((row) => text(row.querySelector('.truncate'))))],
      // Each Depth row's series menu lists every series.
      options: [...new Set([...document.querySelectorAll('select[aria-label^="Depth track index"] option')].map(text))],
      slotPlaceholders: [...document.querySelectorAll('input[aria-label$=" Depth legend label"]')]
        .filter((input) => input.offsetParent).map((input) => [input.value, input.placeholder])
    };
  });
  await showDrawing(page, { kind: 'linear' });
  await page.evaluate((source) => {
    const app = window.__GBDRAW_APP__;
    const [first, second] = new Function(`return (${source})`)()();
    app.addLinearSeq();
    app.setLinearDepthFile(app.linearSeqs[0], 0, first);
    app.addLinearDepthTrack();
    app.setLinearDepthFile(app.linearSeqs[0], 1, second);
    app.setDepthTrackLabel(0, '');
    app.setDepthTrackLabel(1, '');
    app.resetLinearTrackSlotsFromSimpleControls();
    app.setLinearTrackSlotsEnabled(true);
    if (!app.linearTrackSlotsPanelOpen) app.toggleLinearTrackSlotsPanel();
  }, files.toString());
  await openLinearFileCards(page);
  await expect.poll(names).toEqual({
    cards: ['#1 Depth 1', '#2 Depth 2'],
    placeholders: ['Depth 1', 'Depth 2'],
    fileRows: ['#1 Depth 1', '#2 Depth 2'],
    options: [expect.stringMatching(/^0 · Depth 1 · /), expect.stringMatching(/^1 · Depth 2 · /)],
    slotPlaceholders: [['', 'Depth 1'], ['', 'Depth 2']]
  });
  const heightEdit = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    // Series 2 has no stored settings yet, as after a Session that saved one series.
    app.adv.depth_tracks.splice(1);
    const row = app.adv.linear_track_slots.find((slot) => slot.renderer === 'depth' && slot.params.track_index === 1);
    app.setLinearTrackSlotHeight(row, '40');
    return app.adv.depth_tracks.map(({ label, color, height }) => ({ label, color, height }));
  });
  expect(heightEdit).toEqual([
    { label: '', color: expect.any(String), height: null },
    { label: '', color: '#E45756', height: 40 }
  ]);
  await expect.poll(async () => (await names()).cards).toEqual(['#1 Depth 1', '#2 Depth 2']);
  await showDrawing(page, { kind: 'circular' });
  await page.evaluate((source) => {
    const app = window.__GBDRAW_APP__;
    const [first, second] = new Function(`return (${source})`)()();
    app.setCircularDepthFile(0, first);
    app.addCircularDepthTrack();
    app.setCircularDepthFile(1, second);
    app.setDepthTrackLabel(0, '');
    app.setDepthTrackLabel(1, '');
    app.setTrackShown('show_depth', true);
    app.setCircularTrackSlotsEnabled(true);
    if (!app.circularTrackSlotsPanelOpen) app.toggleCircularTrackSlotsPanel();
  }, files.toString());
  await expect.poll(async () => {
    const { cards, placeholders, slotPlaceholders } = await names();
    return { cards, placeholders, slotPlaceholders };
  }).toEqual({
    cards: ['#1 Depth 1', '#2 Depth 2'],
    placeholders: ['Depth 1', 'Depth 2'],
    slotPlaceholders: [['', 'Depth 1'], ['', 'Depth 2']]
  });
});

// Generate stores the Depth series settings a series edit stores (OV-1510): a
// series without settings gets the owner's defaults, so Generate draws series 2
// in its own color, not in series 1's; a Depth row whose series the drawing
// does not have keeps only its own height and adds no series (TK-03).
test('Linear Generate gives Depth series the settings a series edit gives them', async ({ page }) => {
  test.setTimeout(300000);
  const genbank = readFileSync(repeatRegionGenbankPath, 'utf8');
  await openApp(page);
  await showDrawing(page, { kind: 'linear' });
  await page.evaluate((genbankText) => {
    const app = window.__GBDRAW_APP__;
    const depthFile = (n) => new File([
      'reference_name\tposition\tdepth\n' +
      `NC_001454.1\t1\t${n * 10}\n` +
      `NC_001454.1\t80\t${n * 10 + 5}\n`
    ], `series-${n}.tsv`, { type: 'text/tab-separated-values', lastModified: 30 + n });
    app.setLinearInputType('gb');
    app.setLinearSeqPrimaryFile(0, 'gb', new File([genbankText], 'repeat-region.gbk', {
      type: 'text/plain',
      lastModified: 29
    }));
    app.setLinearDepthFile(app.linearSeqs[0], 0, depthFile(1));
    app.addLinearDepthTrack();
    app.setLinearDepthFile(app.linearSeqs[0], 1, depthFile(2));
    Object.assign(app.form, {
      show_gc: false,
      show_skew: false,
      show_depth: true,
      show_labels_linear: 'none',
      legend: 'none'
    });
    app.resetLinearTrackSlotsFromSimpleControls();
    app.setLinearTrackSlotsEnabled(true);
  }, genbank);
  await page.waitForFunction(() => window.__GBDRAW_APP__.adv.depth_tracks.length === 2);
  const generate = (edit) => evaluateWithRetainedPromise(page, async (editName) => {
    const app = window.__GBDRAW_APP__;
    if (editName === 'series-2-without-settings') {
      // Series 2 has no stored settings, as after a Session that saved one series.
      app.adv.depth_tracks.splice(1);
    } else {
      // A switched-off Depth row on a series the drawing does not have.
      app.adv.linear_track_slots.push({
        id: 'depth_far',
        renderer: 'depth',
        enabled: false,
        side: 'above',
        z: 0,
        height: '40px',
        params: { track_index: 3 }
      });
    }
    app.results.splice(0, app.results.length);
    const result = await app.runAnalysis();
    return {
      result,
      errorSummary: String(app.errorLog?.summary || ''),
      tracks: app.adv.depth_tracks.map(({ color, height }) => ({ color, height })),
      farHeight: app.adv.linear_track_slots.find((slot) => slot.id === 'depth_far')?.height ?? null,
      drawsSeries2Color: String(app.currentResults()[0]?.content || '').toUpperCase().includes('#E45756')
    };
  }, edit);
  const tracks = [{ color: '#4A90E2', height: null }, { color: '#E45756', height: null }];
  expect.soft(await generate('series-2-without-settings')).toEqual({
    result: { status: 'ok' }, errorSummary: '', tracks, farHeight: null, drawsSeries2Color: true
  });
  expect.soft(await generate('row-past-the-series')).toEqual({
    result: { status: 'ok' }, errorSummary: '', tracks, farHeight: '40px', drawsSeries2Color: true
  });
});

test('Linear depth add, clear, and remove keep global sparse columns aligned', async ({ page }) => {
  await openApp(page, { waitForPalette: false });

  await showDrawing(page, { kind: 'linear' });
  const result = await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    app.addLinearSeq();
    const first = new File(['position\tdepth\n1\t10\n'], 'sample-a.tsv', {
      type: 'text/tab-separated-values'
    });
    const second = new File(['position\tdepth\n1\t20\n'], 'sample-b.tsv', {
      type: 'text/tab-separated-values'
    });
    app.setLinearDepthFile(app.linearSeqs[0], 0, first);
    app.resetLinearTrackSlotsFromSimpleControls();
    app.setLinearTrackSlotsEnabled(true);
    const clonePlain = (value) => JSON.parse(JSON.stringify(value));
    const depthRows = () => app.adv.linear_track_slots
      .filter((slot) => slot.renderer === 'depth')
      .map((slot) => `${slot.id}:${slot.params.track_index}:${slot.enabled === false ? 'off' : 'on'}`);
    const originalSlots = clonePlain(app.adv.linear_track_slots);
    const originalAxisIndex = app.adv.linear_track_slots_axis_index;
    const originalFeatureSlot = clonePlain(
      app.adv.linear_track_slots.find((slot) => slot.renderer === 'features')
    );
    // PD-OI-058: a row the user disabled stays disabled, and a series that
    // regains its source gets no managed row while a row references it.
    app.adv.linear_track_slots.splice(
      0,
      app.adv.linear_track_slots.length,
      {
        id: 'manual_depth', renderer: 'depth', enabled: false, side: 'above',
        params: { track_index: 0, custom: 'manual' }
      },
      originalFeatureSlot
    );
    app.adv.linear_track_slots_axis_index = 1;
    app.setLinearDepthFile(app.linearSeqs[0], 0, null);
    app.setLinearDepthFile(app.linearSeqs[0], 0, first);
    const preservedSlots = {
      depthRows: depthRows(),
      manualParams: clonePlain(app.adv.linear_track_slots[0].params),
      axisIndex: app.adv.linear_track_slots_axis_index
    };
    app.adv.linear_track_slots.splice(0, app.adv.linear_track_slots.length, ...originalSlots);
    app.adv.linear_track_slots_axis_index = originalAxisIndex;
    app.addLinearDepthTrack();
    const afterAddSeries = depthRows();
    app.setLinearDepthFile(app.linearSeqs[1], 1, second);
    await new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));

    const beforeClear = {
      rows: app.linearSeqs.map((seq) => seq.depth.map((file) => file?.name || null)),
      labels: app.adv.depth_tracks.map((track) => track.label),
      slotIndexes: app.adv.linear_track_slots
        .filter((slot) => slot.renderer === 'depth' && slot.enabled !== false)
        .map((slot) => slot.params.track_index)
    };
    app.setLinearDepthFile(app.linearSeqs[0], 0, null);
    const afterClear = {
      rows: app.linearSeqs.map((seq) => seq.depth.map((file) => file?.name || null)),
      labels: app.adv.depth_tracks.map((track) => track.label),
      slotIndexes: app.adv.linear_track_slots
        .filter((slot) => slot.renderer === 'depth' && slot.enabled !== false)
        .map((slot) => slot.params.track_index)
    };
    const featureSlot = app.adv.linear_track_slots.find((slot) => slot.renderer === 'features');
    // Series 0 lost its last source, so its managed row is gone; rebuild one.
    const trackZeroSlot = {
      id: 'depth', renderer: 'depth', enabled: true, side: 'above', params: { track_index: 0 }
    };
    const trackOneSlot = app.adv.linear_track_slots.find((slot) => (
      slot.renderer === 'depth' && slot.params.track_index === 1
    ));
    const manualSlotSource = {
      id: 'custom_depth',
      renderer: 'depth',
      enabled: true,
      side: 'above',
      params: { track_index: 0, custom: 'keep-manual' }
    };
    app.adv.linear_track_slots.splice(
      0,
      app.adv.linear_track_slots.length,
      manualSlotSource,
      trackZeroSlot,
      featureSlot,
      trackOneSlot
    );
    app.adv.linear_track_slots_axis_index = 2;
    app.removeLinearDepthTrack(0);
    const manualSlot = app.adv.linear_track_slots.find((slot) => slot.id === 'custom_depth');
    const { linearTrackAxisIndexForEnabledSlots } = await import(
      new URL('./js/app/linear-track-slots.js', window.location.href).href
    );
    const afterRemove = {
      rows: app.linearSeqs.map((seq) => seq.depth.map((file) => file?.name || null)),
      labels: app.adv.depth_tracks.map((track) => track.label),
      slotIndexes: app.adv.linear_track_slots
        .filter((slot) => slot.renderer === 'depth' && slot.enabled !== false)
        .map((slot) => slot.params.track_index),
      manualSlot: {
        enabled: manualSlot.enabled,
        trackIndex: manualSlot.params.track_index ?? null,
        error: manualSlot.depth_binding_error
      },
      fullAxisIndex: app.adv.linear_track_slots_axis_index,
      emittedAxisIndex: linearTrackAxisIndexForEnabledSlots(
        app.adv.linear_track_slots,
        app.adv.linear_track_slots_axis_index
      ),
      emittedSlotIds: app.adv.linear_track_slots
        .filter((slot) => slot.enabled !== false)
        .map((slot) => slot.id)
    };
    manualSlot.params.track_index = 0;
    app.syncDepthTrackSlotLabel(manualSlot);
    const afterRepair = {
      enabled: manualSlot.enabled,
      trackIndex: manualSlot.params.track_index,
      error: manualSlot.depth_binding_error ?? null
    };
    return { preservedSlots, afterAddSeries, beforeClear, afterClear, afterRemove, afterRepair };
  });

  expect(result.preservedSlots).toMatchObject({
    depthRows: ['manual_depth:0:off'],
    manualParams: { track_index: 0, custom: 'manual' },
    axisIndex: 1
  });
  expect(result.afterAddSeries).toEqual(['depth:0:on']);
  expect(result.beforeClear.rows).toEqual([
    ['sample-a.tsv', null],
    [null, 'sample-b.tsv']
  ]);
  expect(result.beforeClear.slotIndexes).toEqual([0, 1]);
  expect(result.afterClear.rows).toEqual([
    [null, null],
    [null, 'sample-b.tsv']
  ]);
  expect(result.afterClear.labels).toEqual(result.beforeClear.labels);
  expect(result.afterClear.slotIndexes).toEqual([1]);
  expect(result.afterRemove.rows).toEqual([
    [null],
    ['sample-b.tsv']
  ]);
  expect(result.afterRemove.labels).toHaveLength(1);
  expect(result.afterRemove.slotIndexes).toEqual([0]);
  expect(result.afterRemove.manualSlot.enabled).toBe(false);
  expect(result.afterRemove.manualSlot.trackIndex).toBeNull();
  expect(result.afterRemove.manualSlot.error).toContain('logical track index 0');
  expect(result.afterRemove.fullAxisIndex).toBe(1);
  expect(result.afterRemove.emittedAxisIndex).toBe(0);
  expect(result.afterRemove.emittedSlotIds).toEqual(['features', 'depth_2']);
  expect(result.afterRepair).toEqual({ enabled: false, trackIndex: 0, error: null });
});

test('Linear File-level Depth assignment preserves history, sessions, and regeneration', { tag: '@pr-smoke' }, async ({ page }) => {
  test.setTimeout(300000);
  await page.setViewportSize({ width: 390, height: 844 });
  await openApp(page, { waitForPalette: false });

  await showDrawing(page, { kind: 'linear' });
  await page.evaluate(async () => {
    const bound = (await import('./js/services/drawing/inputs.js')).registerInputFileTree.bind(null, (await import('./js/state.js')).state.inputFiles);
    const app = window.__GBDRAW_APP__;
    app.addLinearSeq();
    app.addLinearSeq();
    const multiRecordFile = new File(['LOCUS       MULTI\n'], 'multi.gbk', { type: 'text/plain' });
    const singleRecordFile = new File(['LOCUS       SINGLE\n'], 'single.gbk', { type: 'text/plain' });
    app.linearSeqs[0].gb = bound(multiRecordFile);
    app.linearSeqs[1].gb = bound(multiRecordFile);
    app.linearSeqs[2].gb = bound(singleRecordFile);
  });

  const firstSource = page.locator('[data-linear-source-depth]').first();
  const firstSourceRecords = page.locator('[data-linear-source-records]').first();
  const firstSourceSummary = firstSource.locator(':scope > summary');
  await expect(firstSource).toBeVisible();
  await expect(firstSource).not.toHaveAttribute('open', '');
  await expect(firstSourceSummary).toHaveText('No depth track attached');
  expect(await firstSourceRecords.evaluate((element) => element.open)).toBe(false);
  await expect(page.locator('[data-linear-depth-settings]')).toHaveCount(0);
  await expect(page.locator('[data-linear-source-records]').nth(1).getByText('Per-record numeric series')).toHaveCount(0);

  const closedHeight = await firstSource.evaluate((element) => element.getBoundingClientRect().height);
  await firstSourceSummary.press('Enter');
  await expect(firstSource).toHaveAttribute('open', '');
  expect(await firstSource.evaluate((element) => element.getBoundingClientRect().height)).toBeGreaterThan(closedHeight);
  await expect(page.getByRole('button', { name: /Add numeric series to all files/ })).toHaveCount(1);

  await page.getByTestId('linear-source-depth-1-1').setInputFiles({
    name: 'common.tsv',
    mimeType: 'text/tab-separated-values',
    buffer: Buffer.from('position\tdepth\n1\t10\n')
  });
  await expect.poll(() => page.evaluate(() => (
    window.__GBDRAW_APP__.linearSeqs.map((sequence) => sequence.depth?.[0]?.name || null)
  ))).toEqual(['common.tsv', 'common.tsv', null]);
  await expect(page.locator('[data-linear-depth-settings]')).toHaveCount(1);
  await expect(firstSourceSummary).toHaveText('1 depth track attached');
  await expect(firstSource.locator('[data-linear-source-depth-state="common"]')).toBeVisible();
  await page.locator('[data-linear-source-depth]').nth(1).locator(':scope > summary').click();
  await expect(page.locator('[data-linear-source-depth]').nth(1).locator('[data-linear-source-depth-state="empty"]')).toBeVisible();

  await page.getByRole('button', {
    name: 'Add numeric series to all files (file 1)', exact: true
  }).click();
  await expect(firstSourceSummary).toHaveText('1 depth track attached');
  expect(await page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.map((sequence) => ({
    width: sequence.depth.length,
    files: sequence.depth.map((file) => file?.name || null)
  })))).toEqual([
    { width: 2, files: ['common.tsv', null] },
    { width: 2, files: ['common.tsv', null] },
    { width: 2, files: [null, null] }
  ]);
  expect(await firstSource.evaluate((element) => element.scrollWidth <= element.clientWidth + 1)).toBe(true);

  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    app.setLinearDepthFile(
      app.linearSeqs[1],
      0,
      new File(['position\tdepth\n1\t20\n'], 'override.tsv', { type: 'text/tab-separated-values' })
    );
  });
  await expect(firstSource.locator('[data-linear-source-depth-state="mixed"]')).toBeVisible();
  await expect(firstSource).toContainText('Attached to some records');
  await expect(firstSource.getByText(/Choosing a file applies it to every record/)).toBeVisible();

  await firstSource.getByRole('button', { name: 'Remove from all records' }).click();
  await expect.poll(() => page.evaluate(() => (
    window.__GBDRAW_APP__.linearSeqs.map((sequence) => sequence.depth?.[0]?.name || null)
  ))).toEqual([null, null, null]);
  await page.evaluate(async () => window.__GBDRAW_APP__.undoHistory());
  await expect.poll(() => page.evaluate(() => (
    window.__GBDRAW_APP__.linearSeqs.map((sequence) => sequence.depth?.[0]?.name || null)
  ))).toEqual(['common.tsv', 'override.tsv', null]);
  await page.evaluate(async () => window.__GBDRAW_APP__.redoHistory());
  await expect.poll(() => page.evaluate(() => (
    window.__GBDRAW_APP__.linearSeqs.map((sequence) => sequence.depth?.[0]?.name || null)
  ))).toEqual([null, null, null]);
  await page.evaluate(async () => window.__GBDRAW_APP__.undoHistory());
  await expect.poll(() => page.evaluate(() => (
    window.__GBDRAW_APP__.linearSeqs.map((sequence) => sequence.depth?.[0]?.name || null)
  ))).toEqual(['common.tsv', 'override.tsv', null]);

  await page.getByTestId('linear-source-depth-1-1').setInputFiles({
    name: 'replacement.tsv',
    mimeType: 'text/tab-separated-values',
    buffer: Buffer.from('position\tdepth\n1\t30\n')
  });
  await expect.poll(() => page.evaluate(() => (
    window.__GBDRAW_APP__.linearSeqs.map((sequence) => sequence.depth?.[0]?.name || null)
  ))).toEqual(['replacement.tsv', 'replacement.tsv', null]);
  await page.evaluate(async () => window.__GBDRAW_APP__.undoHistory());
  await expect.poll(() => page.evaluate(() => (
    window.__GBDRAW_APP__.linearSeqs.map((sequence) => sequence.depth?.[0]?.name || null)
  ))).toEqual(['common.tsv', 'override.tsv', null]);
  await page.evaluate(async () => window.__GBDRAW_APP__.redoHistory());
  await expect.poll(() => page.evaluate(() => (
    window.__GBDRAW_APP__.linearSeqs.map((sequence) => sequence.depth?.[0]?.name || null)
  ))).toEqual(['replacement.tsv', 'replacement.tsv', null]);
  // Continue through the real request, Session, Worker, and renderer path.
  const genbankA = readFileSync(sparseGenbankAPath, 'utf8');
  const genbankB = readFileSync(sparseGenbankBPath, 'utf8');
  const depthRows = (recordId, length, value) => Array.from(
    { length: Math.ceil(length / 1000) },
    (_, index) => `${recordId}\t${Math.min(length, index * 1000 + 1)}\t${value + (index % 3)}`
  );
  const commonDepth = [
    'reference_name\tposition\tdepth',
    ...depthRows('BGC0000708', 40579, 10),
    ...depthRows('BGC0000709', 50466, 30)
  ].join('\n');
  const overrideDepth = [
    'reference_name\tposition\tdepth',
    ...depthRows('BGC0000709', 50466, 50)
  ].join('\n');

  const saveAndReload = async (title) => {
    const downloadPromise = page.waitForEvent('download', { timeout: 60000 });
    await evaluateWithRetainedPromise(page, async (sessionTitle) => {
      const app = window.__GBDRAW_APP__;
      app.sessionTitle = sessionTitle;
      await app.saveSessionWithTitle();
    }, title);
    const savedPath = await (await downloadPromise).path();
    expect(savedPath).toBeTruthy();
    await page.reload({ waitUntil: 'domcontentloaded' });
    await waitForAppShell(page, { waitForPalette: false });
    await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(savedPath);
    await expectSessionLoadedWithoutWarnings(page);
    // A phone Load shows the Preview pane; the file cards are in Settings.
    await showPhonePane(page, 'settings');
    await expect.poll(() => page.evaluate(() => (
      window.__GBDRAW_APP__.mode === 'linear' && window.__GBDRAW_APP__.linearSeqs.length
    ))).toBe(2);
    await openLinearFileCards(page);
  };
  const showDepthRows = async () => {
    const disclosure = page.locator('[data-linear-source-depth]').first();
    if (!(await disclosure.evaluate((element) => element.open))) {
      await disclosure.locator(':scope > summary').click();
    }
  };

  await openApp(page, { waitForPalette: false });
  await showDrawing(page, { kind: 'linear' });
  await page.evaluate(async ({ first, second }) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearInputType('gb');
    app.setLinearSeqPrimaryFile(0, 'gb', new File([first, second], 'multi-depth.gbk', {
      type: 'text/plain', lastModified: 1
    }));
    Object.assign(app.form, {
      legend: 'none', show_gc: false, show_skew: false, show_labels_linear: 'none'
    });
    await app.setLinearComparisonGlobalAction('none');
  }, { first: genbankA, second: genbankB });
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.length)).toBe(2);

  await page.evaluate((text) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearSourceDepthFile(
      app.linearSourceGroups[0],
      0,
      new File([text], 'common.tsv', { type: 'text/tab-separated-values', lastModified: 2 })
    );
  }, commonDepth);
  await showDepthRows();
  await expect(page.locator('[data-linear-source-depth-state="common"]')).toBeVisible();
  expect(await runDiagramWithDiagnostics(page)).toEqual({
    result: { status: 'ok' }, errorSummary: '', errorDetails: []
  });
  expect(await runDiagramWithDiagnostics(page)).toEqual({
    result: { status: 'ok' }, errorSummary: '', errorDetails: []
  });

  await saveAndReload('multi-record-common-depth');
  await showDepthRows();
  await expect(page.locator('[data-linear-source-depth-state="common"]')).toBeVisible();
  expect(await page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.map(
    (sequence) => sequence.depth?.[0]?.name || null
  ))).toEqual(['common.tsv', 'common.tsv']);

  await page.evaluate((text) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearDepthFile(
      app.linearSeqs[1],
      0,
      new File([text], 'override.tsv', { type: 'text/tab-separated-values', lastModified: 3 })
    );
  }, overrideDepth);
  await showDepthRows();
  await expect(page.locator('[data-linear-source-depth-state="mixed"]')).toBeVisible();
  expect(await runDiagramWithDiagnostics(page)).toEqual({
    result: { status: 'ok' }, errorSummary: '', errorDetails: []
  });

  await saveAndReload('multi-record-mixed-depth');
  await showDepthRows();
  await expect(page.locator('[data-linear-source-depth-state="mixed"]')).toBeVisible();
  expect(await page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.map(
    (sequence) => sequence.depth?.[0]?.name || null
  ))).toEqual(['common.tsv', 'override.tsv']);
  expect(await runDiagramWithDiagnostics(page)).toEqual({
    result: { status: 'ok' }, errorSummary: '', errorDetails: []
  });
});

test('Linear custom slot panel and enable state preserve the explicit stack', async ({ page }) => {
  await openApp(page, { waitForPalette: false });

  await showDrawing(page, { kind: 'linear' });
  const result = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    app.adv.linear_track_slots.splice(
      0,
      app.adv.linear_track_slots.length,
      {
        id: 'custom_gc', renderer: 'dinucleotide_content', enabled: true,
        side: 'above', height: '23px', spacing: '4px', params: { nt: 'AT' }
      },
      {
        id: 'features', renderer: 'features', enabled: true,
        side: 'overlay', height: '41px', spacing: '6px', params: {}
      }
    );
    app.adv.linear_track_slots_axis_index = 1;
    app.setLinearTrackSlotsEnabled(true);
    const snapshot = () => JSON.stringify({
      slots: app.adv.linear_track_slots,
      axis: app.adv.linear_track_slots_axis_index,
      specs: app.adv.linear_track_slots.map((slot) => app.linearTrackSlotCliSpec(slot))
    });
    const initial = snapshot();

    app.toggleLinearTrackSlotsPanel();
    const panelOpened = app.linearTrackSlotsPanelOpen;
    const afterOpen = snapshot();
    app.toggleLinearTrackSlotsPanel();
    const panelClosed = app.linearTrackSlotsPanelOpen;
    const afterClose = snapshot();

    app.setLinearTrackSlotsEnabled(false);
    const afterDisable = snapshot();
    app.form.show_gc = false;
    app.form.show_skew = true;
    app.form.show_depth = false;
    app.form.linear_track_layout = 'below';
    const afterSimpleChanges = snapshot();
    app.setLinearTrackSlotsEnabled(true);
    const afterReenable = snapshot();
    app.resetLinearTrackSlotsFromSimpleControls();
    const afterReset = snapshot();

    return {
      initial,
      panelOpened,
      panelClosed,
      afterOpen,
      afterClose,
      afterDisable,
      afterSimpleChanges,
      afterReenable,
      afterReset
    };
  });

  expect(result.panelOpened).toBe(true);
  expect(result.panelClosed).toBe(false);
  expect(result.afterOpen).toBe(result.initial);
  expect(result.afterClose).toBe(result.initial);
  expect(result.afterDisable).toBe(result.initial);
  expect(result.afterSimpleChanges).toBe(result.initial);
  expect(result.afterReenable).toBe(result.initial);
  expect(result.afterReset).not.toBe(result.initial);
});

test('Custom Track disclosure and editable IDs preserve transient row identity in both modes', async ({ page }) => {
  await openApp(page, { waitForPalette: false });
  const circularId = await showDrawing(page, { kind: 'circular' });
  const linearId = await showDrawing(page, { kind: 'linear' });

  const result = await page.evaluate(async (drawingIds) => {
    const app = window.__GBDRAW_APP__;
    const { state } = await import('./js/state.js');
    // Each drawing has its own settings (PD-OI-090): `app.adv` is the shown
    // one, so each part waits until its drawing is shown (a switch waits while busy).
    const showDrawingById = async (drawingId) => {
      for (let tries = 0; tries < 300 && state.activeDrawingId.value !== drawingId; tries += 1) {
        app.selectDrawing(drawingId);
        if (state.activeDrawingId.value !== drawingId) await new Promise((resolve) => setTimeout(resolve, 20));
      }
      if (state.activeDrawingId.value !== drawingId) throw new Error(`The app stays on ${state.activeDrawingId.value}`);
    };
    await showDrawingById(drawingIds.linear);
    app.adv.linear_track_slots.splice(
      0,
      app.adv.linear_track_slots.length,
      {
        id: 'features',
        renderer: 'features',
        enabled: true,
        side: 'overlay',
        height: '',
        spacing: '',
        z: 0,
        params: {}
      },
      {
        id: 'linear_space_a',
        renderer: 'spacer',
        enabled: true,
        side: 'below',
        height: '8px',
        spacing: '',
        z: 0,
        params: {}
      },
      {
        id: 'linear_space_b',
        renderer: 'spacer',
        enabled: true,
        side: 'below',
        height: '9px',
        spacing: '',
        z: 0,
        params: {}
      }
    );
    app.adv.linear_track_slots_axis_index = 0;
    app.setLinearTrackSlotsEnabled(true);
    if (!app.linearTrackSlotsPanelOpen) app.toggleLinearTrackSlotsPanel();
    await window.Vue.nextTick();
    const linearKeyBefore = app.linearTrackSlotEditorKey(app.adv.linear_track_slots[0]);
    const linearInput = document.querySelector(
      '#linear-custom-track-slots-panel input[placeholder="slot_id"]'
    );
    linearInput.focus();
    linearInput.value = 'custom_features';
    linearInput.dispatchEvent(new Event('input', { bubbles: true }));
    await window.Vue.nextTick();
    const linearKeyAfter = app.linearTrackSlotEditorKey(app.adv.linear_track_slots[0]);
    const linearFeatures = app.adv.linear_track_slots[0];
    const linearSpaceA = app.adv.linear_track_slots[1];
    const linearSpaceB = app.adv.linear_track_slots[2];
    const linearOriginalKeys = new Map(
      [linearFeatures, linearSpaceA, linearSpaceB].map((slot) => [
        slot,
        app.linearTrackSlotEditorKey(slot)
      ])
    );
    app.moveLinearTrackSlot(2, 1);
    linearSpaceA.renderer = 'dinucleotide_content';
    app.updateLinearTrackSlotRenderer(linearSpaceA);
    app.duplicateLinearTrackSlot(1);
    const linearDuplicate = app.adv.linear_track_slots[2];
    const linearDuplicateKey = app.linearTrackSlotEditorKey(linearDuplicate);
    app.removeLinearTrackSlot(2);
    const linearLifecycleKeysPreserved = (
      app.adv.linear_track_slots.includes(linearFeatures) &&
      app.adv.linear_track_slots.includes(linearSpaceA) &&
      app.adv.linear_track_slots.includes(linearSpaceB) &&
      [linearFeatures, linearSpaceA, linearSpaceB].every(
        (slot) => app.linearTrackSlotEditorKey(slot) === linearOriginalKeys.get(slot)
      ) &&
      ![...linearOriginalKeys.values()].includes(linearDuplicateKey)
    );

    // The Linear drawing's first row, read while Linear is shown.
    const linearId = app.adv.linear_track_slots[0].id;
    await showDrawingById(drawingIds.circular);
    app.adv.circular_track_slots.splice(
      0,
      app.adv.circular_track_slots.length,
      {
        id: 'features',
        renderer: 'features',
        enabled: true,
        side: 'inside',
        width: null,
        radius: null,
        inner_gap_px: null,
        outer_gap_px: null,
        z: 0,
        params: { lane_direction: 'inside' }
      },
      {
        id: 'circular_space_a',
        renderer: 'spacer',
        enabled: true,
        side: 'inside',
        width: '8px',
        radius: null,
        inner_gap_px: null,
        outer_gap_px: null,
        z: 0,
        params: {}
      },
      {
        id: 'circular_space_b',
        renderer: 'spacer',
        enabled: true,
        side: 'inside',
        width: '9px',
        radius: null,
        inner_gap_px: null,
        outer_gap_px: null,
        z: 0,
        params: {}
      }
    );
    app.adv.circular_track_slots_axis_index = 0;
    app.setCircularTrackSlotsEnabled(true);
    if (!app.circularTrackSlotsPanelOpen) app.toggleCircularTrackSlotsPanel();
    await window.Vue.nextTick();
    const circularKeyBefore = app.circularTrackSlotEditorKey(
      app.adv.circular_track_slots[0]
    );
    const beforeDisclosure = JSON.stringify(app.adv.circular_track_slots);
    for (let index = 0; index < 10; index += 1) {
      app.toggleCircularTrackSlotsPanel();
      app.toggleCircularTrackSlotsPanel();
    }
    app.setCircularTrackSlotsEnabled(false);
    app.setCircularTrackSlotsEnabled(true);
    await window.Vue.nextTick();
    const disclosurePreserved =
      beforeDisclosure === JSON.stringify(app.adv.circular_track_slots);
    const circularInput = document.querySelector(
      '#circular-custom-track-slots-panel input[placeholder="slot_id"]'
    );
    circularInput.focus();
    circularInput.value = 'custom_circular_features';
    circularInput.dispatchEvent(new Event('input', { bubbles: true }));
    await window.Vue.nextTick();
    const circularKeyAfter = app.circularTrackSlotEditorKey(
      app.adv.circular_track_slots[0]
    );
    const circularFeatures = app.adv.circular_track_slots[0];
    const circularSpaceA = app.adv.circular_track_slots[1];
    const circularSpaceB = app.adv.circular_track_slots[2];
    const circularOriginalKeys = new Map(
      [circularFeatures, circularSpaceA, circularSpaceB].map((slot) => [
        slot,
        app.circularTrackSlotEditorKey(slot)
      ])
    );
    app.moveCircularTrackSlot(2, 1);
    app.updateCircularTrackSlotRenderer(circularSpaceA, 'dinucleotide_content');
    app.duplicateCircularTrackSlot(1);
    const circularDuplicate = app.adv.circular_track_slots[2];
    const circularDuplicateKey = app.circularTrackSlotEditorKey(circularDuplicate);
    app.removeCircularTrackSlot(2);
    const circularLifecycleKeysPreserved = (
      app.adv.circular_track_slots.includes(circularFeatures) &&
      app.adv.circular_track_slots.includes(circularSpaceA) &&
      app.adv.circular_track_slots.includes(circularSpaceB) &&
      [circularFeatures, circularSpaceA, circularSpaceB].every(
        (slot) => (
          app.circularTrackSlotEditorKey(slot) === circularOriginalKeys.get(slot)
        )
      ) &&
      ![...circularOriginalKeys.values()].includes(circularDuplicateKey)
    );

    return {
      linearId,
      linearKeyBefore,
      linearKeyAfter,
      linearLifecycleKeysPreserved,
      circularId: app.adv.circular_track_slots[0].id,
      circularKeyBefore,
      circularKeyAfter,
      circularLifecycleKeysPreserved,
      disclosurePreserved
    };
  }, { circular: circularId, linear: linearId });

  expect(result.linearId).toBe('custom_features');
  expect(result.linearKeyAfter).toBe(result.linearKeyBefore);
  expect(result.linearLifecycleKeysPreserved).toBe(true);
  expect(result.circularId).toBe('custom_circular_features');
  expect(result.circularKeyAfter).toBe(result.circularKeyBefore);
  expect(result.circularLifecycleKeysPreserved).toBe(true);
  expect(result.disclosurePreserved).toBe(true);
});

test('Color value controls preserve Auto, None, and named colors', async ({ page }) => {
  await openApp(page, { waitForPalette: false });

  const result = await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    app.editDefaultColor('repeat_region', 'red');
    app.adv.block_stroke_color = 'none';
    app.adv.line_stroke_color = null;
    await window.Vue.nextTick();

    const select = (label) => document.querySelector(`select[aria-label="${label} mode"]`);
    const picker = (label) => document.querySelector(`input[aria-label="${label}"]`);
    const changeMode = async (label, value) => {
      const control = select(label);
      control.value = value;
      control.dispatchEvent(new Event('change', { bubbles: true }));
      await window.Vue.nextTick();
    };
    const snapshot = (label) => ({
      mode: select(label)?.value || '',
      picker: picker(label)?.value || '',
      disabled: Boolean(picker(label)?.disabled)
    });

    const initial = {
      repeat: snapshot('repeat_region feature color'),
      block: snapshot('Block stroke color'),
      line: snapshot('Line stroke color')
    };

    await changeMode('repeat_region feature color', 'none');
    const repeatNone = app.currentColors.repeat_region;
    await changeMode('repeat_region feature color', 'auto');
    const repeatAuto = app.currentColors.repeat_region;

    app.adv.block_stroke_color = 'navy';
    await window.Vue.nextTick();
    const blockNamed = snapshot('Block stroke color');
    await changeMode('Block stroke color', 'none');
    const blockNone = app.adv.block_stroke_color;

    await changeMode('Line stroke color', 'color');
    const lineColor = app.adv.line_stroke_color;
    await changeMode('Line stroke color', 'auto');
    const lineAuto = app.adv.line_stroke_color;

    return {
      initial,
      repeatNone,
      repeatAuto,
      blockNamed,
      blockNone,
      lineColor,
      lineAuto
    };
  });

  expect(result.initial.repeat).toEqual({
    mode: 'color',
    picker: '#ff0000',
    disabled: false
  });
  expect(result.initial.block).toEqual({
    mode: 'none',
    picker: '#000000',
    disabled: true
  });
  expect(result.initial.line).toEqual({
    mode: 'auto',
    picker: '#000000',
    disabled: true
  });
  expect(result.repeatNone).toBe('none');
  expect(result.repeatAuto).toBeNull();
  expect(result.blockNamed).toEqual({
    mode: 'color',
    picker: '#000080',
    disabled: false
  });
  expect(result.blockNone).toBe('none');
  expect(result.lineColor).toBe('#000000');
  expect(result.lineAuto).toBeNull();
});

test('Definition line colors preserve raw values and present named, Auto, and None states', async ({ page }) => {
  await openApp(page, { waitForPalette: false });

  await showDrawing(page, { kind: 'linear' });
  const result = await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    app.adv.linear_definition_line_styles.name.fill = 'red';
    app.adv.linear_definition_line_styles.subtitle.fill = null;
    app.adv.linear_definition_line_styles.replicon.fill = 'none';
    await window.Vue.nextTick();

    const picker = (label) => document.querySelector(
      `input[aria-label="${label} definition line color"]`
    );
    const state = (label) => document.querySelector(
      `[aria-label="${label} definition line color state"]`
    );
    const initial = {
      namePicker: picker('Name / Species')?.value || '',
      nameState: state('Name / Species')?.textContent?.trim() || '',
      nameRaw: app.adv.linear_definition_line_styles.name.fill,
      subtitlePicker: Boolean(picker('Subtitle')),
      subtitleState: state('Subtitle')?.textContent?.trim() || '',
      subtitleRaw: app.adv.linear_definition_line_styles.subtitle.fill,
      repliconPicker: Boolean(picker('Replicon')),
      repliconState: state('Replicon')?.textContent?.trim() || '',
      repliconRaw: app.adv.linear_definition_line_styles.replicon.fill
    };

    const namePicker = picker('Name / Species');
    namePicker.value = '#00ff00';
    namePicker.dispatchEvent(new Event('input', { bubbles: true }));
    await window.Vue.nextTick();

    return {
      initial,
      editedNameRaw: app.adv.linear_definition_line_styles.name.fill
    };
  });

  expect(result.initial).toEqual({
    namePicker: '#ff0000',
    nameState: '',
    nameRaw: 'red',
    subtitlePicker: false,
    subtitleState: 'Auto',
    subtitleRaw: null,
    repliconPicker: false,
    repliconState: 'None',
    repliconRaw: 'none'
  });
  expect(result.editedNameRaw).toBe('#00ff00');
});

test('Invalid Annotation slot is rejected before worker startup and preserves committed state', { tag: '@pr-smoke' }, async ({ page }) => {
  test.setTimeout(240000);
  await page.addInitScript(() => {
    const nativePostMessage = Worker.prototype.postMessage;
    window.__GBDRAW_DIAGRAM_RUN_MESSAGES__ = 0;
    Worker.prototype.postMessage = function instrumentDiagramWorker(message, ...args) {
      if (
        message?.type === 'run' &&
        String(this.__gbdrawWorkerUrl || '').includes('diagram-generation-worker')
      ) {
        window.__GBDRAW_DIAGRAM_RUN_MESSAGES__ += 1;
      }
      return nativePostMessage.call(this, message, ...args);
    };
    const NativeWorker = Worker;
    window.Worker = class InstrumentedWorker extends NativeWorker {
      constructor(url, options) {
        super(url, options);
        this.__gbdrawWorkerUrl = String(url || '');
      }
    };
  });
  page.on('dialog', (dialog) => dialog.accept());
  await openApp(page, { waitForPalette: false });
  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(bgcSessionPath);
  await waitForSessionLoadAtRest(page);
  const svgExport = page.getByRole('button', { name: 'SVG', exact: true });
  await expect(svgExport).toBeEnabled();

  const outcome = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    const featureId = String(app.extractedFeatures?.[0]?.svg_id || 'transaction-feature');
    app.selectedFeatureIds = new Set([featureId]);
    app.selectedFeatureAnchorId = featureId;
    app.featureColorOverrides.__transaction_probe = {
      color: '#123456',
      caption: 'Transaction probe'
    };
    app.featureStrokeOverrides.__transaction_probe = {
      color: '#654321',
      width: 2
    };
    app.legendEntries.push({
      caption: 'Transaction probe',
      color: '#abcdef',
      showStroke: true,
      strokeColor: '#654321',
      strokeWidth: 2
    });
    app.annotationSets.splice(0, app.annotationSets.length);
    app.linearComparisonPlan.mode = 'none';
    app.selectDrawing('linear');
    app.adv.linear_track_slots.splice(
      0,
      app.adv.linear_track_slots.length,
      {
        id: 'features',
        renderer: 'features',
        enabled: true,
        side: 'overlay',
        height: '',
        spacing: '',
        z: 0,
        params: {}
      },
      {
        id: 'invalid_annotation',
        renderer: 'annotations',
        enabled: true,
        side: 'overlay',
        height: '',
        spacing: '',
        z: 1,
        params: {
          set_id: 'missing',
          anchor_slot: 'features',
          layer: 'foreground'
        }
      }
    );
    app.adv.linear_track_slots_axis_index = 0;
    const refused = app.setLinearTrackSlotsEnabled(true);
    if (refused) throw new Error(`Custom track slots stayed off: ${JSON.stringify(refused)}`);
    app.form.plot_title = 'Failed Generate attempt title';
    await window.Vue.nextTick();
    app.editableLabels = [{
      key: 'transaction-label',
      idx: 1,
      text: 'Keep this label',
      sourceText: 'Original label',
      featureId,
      kind: 'regular',
      draftText: 'Keep this label'
    }];
    const settlePreviewFrames = () => new Promise((resolve) => {
      requestAnimationFrame(() => requestAnimationFrame(resolve));
    });
    await settlePreviewFrames();

    const snapshot = () => ({
      results: app.currentResults().map((entry) => ({
        name: entry.name,
        type: entry.type,
        content: entry.content
      })),
      selectedResultIndex: app.selectedResultIndex,
      selectedFeatureIds: [...app.selectedFeatureIds].sort(),
      selectedFeatureAnchorId: app.selectedFeatureAnchorId,
      featureColorOverrides: JSON.parse(JSON.stringify(app.featureColorOverrides)),
      featureStrokeOverrides: JSON.parse(JSON.stringify(app.featureStrokeOverrides)),
      legendEntries: JSON.parse(JSON.stringify(app.legendEntries)),
      editableLabels: JSON.parse(JSON.stringify(app.editableLabels)),
      liveLegend: (
        document.querySelector('svg #legend, svg #feature_legend, svg [id*="legend" i]')
          ?.outerHTML || null
      ),
      liveSvg: document.querySelector('[aria-label="Result Preview"] svg')?.outerHTML || null
    });
    const before = snapshot();
    const workerMessagesBefore = window.__GBDRAW_DIAGRAM_RUN_MESSAGES__;
    const firstResult = await app.runAnalysis();
    const firstPresentation = app.failedGeneratePreservedResult;
    const repeatedAttempt = app.runAnalysis();
    const presentationWhileRepeatedAttemptStarts = app.failedGeneratePreservedResult;
    const repeatedResult = await repeatedAttempt;
    await settlePreviewFrames();
    const after = snapshot();
    const same = (field) => JSON.stringify(after[field]) === JSON.stringify(before[field]);

    return {
      firstResult,
      repeatedResult,
      firstPresentation,
      presentationWhileRepeatedAttemptStarts,
      repeatedPresentation: app.failedGeneratePreservedResult,
      errorSummary: String(app.errorLog?.summary || ''),
      errorCode: app.errorLog?.code,
      errorContext: app.errorLog?.context,
      diagramWorkerMessages:
        window.__GBDRAW_DIAGRAM_RUN_MESSAGES__ - workerMessagesBefore,
      beforeResultCount: before.results.length,
      serializedSvgPreserved:
        after.results[after.selectedResultIndex]?.content ===
        before.results[before.selectedResultIndex]?.content,
      liveSvgPreserved: same('liveSvg'),
      resultsPreserved: same('results'),
      resultSelectionPreserved: same('selectedResultIndex'),
      featureSelectionPreserved:
        same('selectedFeatureIds') && same('selectedFeatureAnchorId'),
      fillOverridesPreserved: same('featureColorOverrides'),
      strokeOverridesPreserved: same('featureStrokeOverrides'),
      legendPreserved: same('legendEntries') && same('liveLegend'),
      editableLabelsPreserved: same('editableLabels')
    };
  });

  expect(outcome.firstResult?.status).toBe('error');
  expect(outcome.repeatedResult?.status).toBe('error');
  expect(outcome.firstPresentation).toBe(true);
  expect(outcome.presentationWhileRepeatedAttemptStarts).toBe(true);
  expect(outcome.repeatedPresentation).toBe(true);
  expect(outcome.errorCode).toBe('TRACK_INVALID');
  expect(outcome.errorContext).toMatchObject({ field: 'set_id', reason: 'ANNOTATION_SET' });
  expect(outcome.errorSummary).toContain('Select an existing annotation set.');
  expect(outcome.errorSummary).not.toContain('missing');
  expect(outcome.errorSummary).not.toContain('invalid_annotation');
  expect(outcome.diagramWorkerMessages).toBe(0);
  expect(outcome.beforeResultCount).toBeGreaterThan(0);
  expect(outcome.serializedSvgPreserved).toBe(true);
  expect(outcome.liveSvgPreserved).toBe(true);
  expect(outcome.resultsPreserved).toBe(true);
  expect(outcome.resultSelectionPreserved).toBe(true);
  expect(outcome.featureSelectionPreserved).toBe(true);
  expect(outcome.fillOverridesPreserved).toBe(true);
  expect(outcome.strokeOverridesPreserved).toBe(true);
  expect(outcome.legendPreserved).toBe(true);
  expect(outcome.editableLabelsPreserved).toBe(true);

  const generationError = page.getByRole('alert', { name: 'Generation Error' });
  await expect(generationError).toBeVisible();
  await expect(generationError).toContainText('Select an existing annotation set.');
  await expect(generationError).not.toContainText('missing');
  await expect(
    page.getByRole('heading', { name: 'Last Successful Result', exact: true })
  ).toBeVisible();
  // The error card says the Result was kept; the separate amber strip is hidden while it shows.
  await expect(generationError).toContainText('Showing the last successful Result; your changes were not applied.');
  await expect(page.getByText('Showing the last successful result.', { exact: true })).toHaveCount(0);
  await expect(svgExport).toBeEnabled();

  const successfulRetry = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    const { state } = await import('./js/state.js');
    const committedContentBefore = app.currentResults()[app.selectedResultIndex]?.content || '';
    const generationKeyBefore = state.resultGenerationKey.value;
    const invalidSlotIndex = app.adv.linear_track_slots.findIndex(
      (slot) => slot.id === 'invalid_annotation'
    );
    app.adv.linear_track_slots.splice(invalidSlotIndex, 1);
    await window.Vue.nextTick();
    const result = await app.runAnalysis();
    return {
      result,
      resultCount: app.results.length,
      committedContentChanged:
        app.currentResults()[app.selectedResultIndex]?.content !== committedContentBefore,
      generationKeyAdvanced: state.resultGenerationKey.value > generationKeyBefore,
      errorLog: app.errorLog,
      failedGeneratePreservedResult: app.failedGeneratePreservedResult
    };
  });

  expect(successfulRetry.result?.status).toBe('ok');
  expect(successfulRetry.resultCount).toBeGreaterThan(0);
  expect(successfulRetry.committedContentChanged).toBe(true);
  expect(successfulRetry.generationKeyAdvanced).toBe(true);
  expect(successfulRetry.errorLog).toBeNull();
  expect(successfulRetry.failedGeneratePreservedResult).toBe(false);
  await expect(generationError).toHaveCount(0);
  await expect(page.getByRole('heading', { name: 'Result Preview', exact: true })).toBeVisible();
  await expect(page.getByText('Showing the last successful result.', { exact: true })).toHaveCount(0);
  await expect(page.getByText('Current changes were not applied.', { exact: true })).toHaveCount(0);
  await expect(svgExport).toBeEnabled();
});

test('preserved Result presentation ignores no-Result Generate failures and non-Generate errors', async ({ page }) => {
  await openApp(page, { waitForPalette: false });

  const noResultFailure = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    const result = await app.runAnalysis();
    return {
      result,
      resultCount: app.results.length,
      failedGeneratePreservedResult: app.failedGeneratePreservedResult
    };
  });

  expect(noResultFailure.result?.status).toBe('error');
  expect(noResultFailure.resultCount).toBe(0);
  expect(noResultFailure.failedGeneratePreservedResult).toBe(false);
  await expect(page.getByRole('alert', { name: 'Generation Error' })).toBeVisible();
  await expect(page.getByRole('heading', { name: 'Last Successful Result', exact: true }))
    .toHaveCount(0);
  await expect(page.getByText('Showing the last successful result.', { exact: true })).toHaveCount(0);
  await expect(page.getByText('Current changes were not applied.', { exact: true })).toHaveCount(0);

  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(bgcSessionPath);
  await waitForSessionLoadAtRest(page);
  await page.evaluate(async () => {
    const { state } = await import('./js/state.js');
    state.errorLog.value = {
      code: 'UNKNOWN', operation: 'evaluateRules', stage: 'helper'
    };
    await window.Vue.nextTick();
  });

  await expect(page.getByRole('alert', { name: 'Rule error' }))
    .toContainText('without recognized diagnostic information');
  await expect(page.getByRole('alert', { name: 'Generation Error' })).toHaveCount(0);
  await expect(page.getByRole('heading', { name: 'Result Preview', exact: true })).toBeVisible();
  await expect(page.getByRole('heading', { name: 'Last Successful Result', exact: true }))
    .toHaveCount(0);
  await expect(page.getByText('Showing the last successful result.', { exact: true })).toHaveCount(0);
  await expect(page.getByText('Current changes were not applied.', { exact: true })).toHaveCount(0);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.failedGeneratePreservedResult))
    .toBe(false);
});

test('Session preflight rejects invalid canonical data without resetting live state', async ({ page }) => {
  await openApp(page, { waitForPalette: false });

  await showDrawing(page, { kind: 'linear' });
  await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    await window.Vue.nextTick();
    app.sessionTitle = 'keep-live-state';
    app.adv.linear_track_slots.splice(
      0,
      app.adv.linear_track_slots.length,
      {
        id: 'keep_gc', renderer: 'dinucleotide_content', enabled: true,
        side: 'above', height: '23px', spacing: '4px', params: { nt: 'AT' }
      },
      {
        id: 'keep_features', renderer: 'features', enabled: true,
        side: 'overlay', height: '41px', spacing: '6px', params: {}
      }
    );
    app.adv.linear_track_slots_axis_index = 1;
    app.setLinearTrackSlotsEnabled(true);
  });

  const snapshot = () => page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    return {
      mode: app.mode,
      title: app.sessionTitle,
      enabled: app.adv.linear_track_slots_enabled,
      axisIndex: app.adv.linear_track_slots_axis_index,
      slots: JSON.parse(JSON.stringify(app.adv.linear_track_slots))
    };
  });
  const before = await snapshot();
  const dialogs = [];
  page.on('dialog', async (dialog) => {
    dialogs.push(dialog.message());
    await dialog.accept();
  });
  await page.evaluate(() => {
    window.__SESSION_REJECTIONS__ = 0;
    window.__GBDRAW_TEST_HOOKS__ = { onSessionLifecycleEvent(event) {
      if (event.name === 'interactiveReady' && event.status === 'error') window.__SESSION_REJECTIONS__++;
    } };
  });
  const input = page.locator('input[accept*=".gbdraw"]').first();

  const invalidCanonicalSession = {
    format: 'gbdraw-session',
    version: 32,
    renderRequest: {
      schema: 2,
      mode: 'linear',
      records: [],
      diagramOptions: {},
      output: { prefix: 'invalid' }
    },
    resources: {}
  };
  await input.setInputFiles({
    name: 'invalid-canonical.gbdraw-session.json',
    mimeType: 'application/json',
    buffer: Buffer.from(JSON.stringify(invalidCanonicalSession))
  });
  const expectSchemaRejection = async (count, reason) => {
    await expect.poll(() => page.evaluate(() => window.__SESSION_REJECTIONS__)).toBe(count);
    await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.sessionImportPending)).toBe(false);
    await expect(page.getByRole('alert', { name: 'Session not loaded' }))
      .toContainText('Load a Session file that this version of gbdraw supports.');
    expect(await page.evaluate(() => window.__GBDRAW_APP__.errorLog)).toMatchObject({
      code: 'INPUT_INVALID', stage: 'request-validation', context: { field: 'schema', reason }
    });
    expect(dialogs).toEqual([]);
  };
  // The one stored-request reader leaves a request with no record (or no
  // layout) unread, and a Session 31 to 41 keeps nothing without it: the
  // Session-fields error, as for a request of schema 5 to 9 (PR-D).
  await expectSchemaRejection(1, 'FIELDS');
  expect(await snapshot()).toEqual(before);

  const recordText = `LOCUS       PREFLIGHT                   4 bp    DNA     linear   UNK 01-JAN-1980
DEFINITION  Session preflight fixture.
ACCESSION   PREFLIGHT
FEATURES             Location/Qualifiers
ORIGIN
        1 atgc
//
`;
  // A schema 2 request in the form its writers stored (every tracks key), which
  // Load reads without a row, so each Session below reaches its own check.
  const writtenTracks = {
    circularTrackSlots: null, circularTrackAxisIndex: null,
    linearTrackSlots: null, linearTrackAxisIndex: null, centerReservedRadius: null
  };
  const readableRequest = {
    schema: 2,
    mode: 'linear',
    records: [{
      recordKey: 'record-1',
      source: { kind: 'genbank', resourceId: 'record-1-genbank' },
      selector: null,
      region: null,
      presentation: {
        label: null, subtitle: null, reverseComplement: false,
        gridRow: null, gridColumn: null
      }
    }],
    diagramOptions: {
      configOverrides: {},
      tracks: {
        ...writtenTracks,
        linearTrackSlots: ['features:features@side=overlay'],
        linearTrackAxisIndex: 0
      }
    },
    layout: {},
    comparisons: [],
    output: {
      prefix: 'preflight', formats: ['interactive_svg'], overwrite: true,
      interactiveMetadataPolicy: 'auto'
    }
  };
  const recordResources = {
    'record-1-genbank': {
      kind: 'genbank', name: 'record.gb', type: 'text/plain',
      size: Buffer.byteLength(recordText), lastModified: 0,
      encoding: 'base64', data: Buffer.from(recordText).toString('base64')
    }
  };

  const invalidSlotSchemaSession = {
    format: 'gbdraw-session',
    version: 33,
    renderRequest: readableRequest,
    resources: {},
    config: {
      adv: {
        linear_track_slots_schema_version: '1',
        linear_track_slots: [{ id: 'features', renderer: 'features', params: {} }]
      }
    }
  };
  await input.setInputFiles({
    name: 'invalid-slot-schema.gbdraw-session.json',
    mimeType: 'application/json',
    buffer: Buffer.from(JSON.stringify(invalidSlotSchemaSession))
  });
  // The slot list of an unknown schema is read in the current schema (OV-758),
  // so it no longer refuses; the request names a record file the Session does
  // not hold, and a Session 31 to 41 keeps nothing without its request: the
  // Session-fields error, before the slot reading changes anything.
  await expectSchemaRejection(2, 'FIELDS');
  expect(await snapshot()).toEqual(before);

  const unknownAuthoritySession = {
    format: 'gbdraw-session',
    version: 33,
    renderRequest: readableRequest,
    resources: recordResources,
    unknownSemanticState: { shouldNotBeAccepted: true },
    config: {
      adv: {
        linear_track_slots_enabled: true,
        linear_track_slots_schema_version: 2,
        linear_track_slots_axis_index: 1,
        linear_track_slots: [
          {
            id: 'invalid_depth', renderer: 'depth', enabled: true,
            side: 'above', z: 0, params: { track_index: 0.5 }
          },
          {
            id: 'features', renderer: 'features', enabled: true,
            side: 'overlay', z: 0, params: {}
          }
        ]
      }
    }
  };
  await input.setInputFiles({
    name: 'unknown-authority.gbdraw-session.json',
    mimeType: 'application/json',
    buffer: Buffer.from(JSON.stringify(unknownAuthoritySession))
  });
  // An unknown top-level field is not a refusal class (receipt 〔拒否〕): Load
  // lists it before it changes anything (BA-D25), and Cancel keeps the work.
  await answerLoadRepairs(page, ['Session file: 1 field could not be read and was left out.'], 'cancel', { details: ['unknownSemanticState'] });
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.sessionImportPending)).toBe(false);
  expect(await page.evaluate(() => window.__SESSION_REJECTIONS__)).toBe(2);
  expect(await snapshot()).toEqual(before);

  const invalidLegacyConfig = {
    form: { multi_record_canvas: true },
    adv: {
      circular_track_slots: [{ id: 'features', renderer: 'features', params: {} }]
    }
  };
  await input.setInputFiles({
    name: 'invalid-legacy-config.json',
    mimeType: 'application/json',
    buffer: Buffer.from(JSON.stringify(invalidLegacyConfig))
  });
  // A Circular slot list without a schema version is an older file's list:
  // the configuration loads with the older-file notice and no dialog.
  await expect(page.locator('[data-app-notice]')).toContainText('Configuration loaded from an older gbdraw.', { timeout: 120_000 });
  expect(await page.evaluate(() => window.__SESSION_REJECTIONS__)).toBe(2);
  expect(dialogs).toEqual([]);

  const repairedCanonicalSession = {
    ...unknownAuthoritySession,
    unknownSemanticState: undefined,
    renderRequest: {
      ...unknownAuthoritySession.renderRequest,
      diagramOptions: {
        configOverrides: { comparison_height: -2 },
        output: {
          outputPrefix: 'preflight',
          legend: 'bottom',
          plotTitlePosition: 'top'
        },
        tracks: writtenTracks
      }
    },
    config: {
      form: { legend: 'right' },
      adv: { comparison_height: 99, plot_title_position: 'bottom' }
    },
    ui: { mode: 'circular', legend: 'left', linearLegendPosition: 'right' }
  };
  expect(repairedCanonicalSession.renderRequest.diagramOptions.output.legend).toBe('bottom');
  await input.setInputFiles({
    name: 'repaired-canonical.gbdraw-session.json',
    mimeType: 'application/json',
    buffer: Buffer.from(JSON.stringify(repairedCanonicalSession))
  });
  // A Session 31 to 33 drew an invalid comparison height; Load lists it
  // before it leaves the height unset (B17, D-OD05).
  await answerLoadRepairs(page, [
    'Other saved values: the saved value "-2" cannot be used; the default is used instead.'
  ], 'load', { details: ['renderRequest.diagramOptions.configOverrides.comparison_height = "-2"'] });
  await expect(page.locator('[data-app-notice]')).toContainText('Session loaded: repaired-canonical.gbdraw-session.json', { timeout: 120_000 });
  await expect(page.locator('[data-app-notice] li')).toHaveCount(0);
  expect(dialogs).toEqual([]);
  expect(await page.evaluate(() => ({
    mode: window.__GBDRAW_APP__.mode,
    comparisonHeight: window.__GBDRAW_APP__.adv.comparison_height,
    legend: window.__GBDRAW_APP__.form.legend,
    plotTitlePosition: window.__GBDRAW_APP__.adv.plot_title_position
  }))).toEqual({
    mode: 'linear',
    comparisonHeight: null,
    legend: 'right',
    plotTitlePosition: 'top'
  });
});

// Each mode's drawing keeps its own layout slot and settings (PR-1); Session 46
// saves each drawing as its mode slice.
test('per-mode layout preferences and settings survive fresh-page export and import', async ({ page }) => {
  test.setTimeout(120000);
  const expectedPreferences = {
    circular: {
      single: { legend: 'right', plotTitlePosition: 'top' },
      multi: { legend: 'upper_left', plotTitlePosition: 'bottom' }
    },
    linear: { legend: 'top', plotTitlePosition: 'center' }
  };
  const recordText = `LOCUS       LAYOUT_PREFS                4 bp    DNA     linear   UNK 01-JAN-1980
DEFINITION  Layout preference session fixture.
ACCESSION   LAYOUT_PREFS
FEATURES             Location/Qualifiers
ORIGIN
        1 atgc
//
`;
  // The drawing of each mode, made after the app opens.
  /** @type {{ circular: string, linear: string }} */
  const drawingIdOf = { circular: '', linear: '' };
  const activeProjection = async (mode, multiRecord) => page.evaluate(
    async ({ drawingId, nextMode, nextMultiRecord }) => {
      const app = window.__GBDRAW_APP__;
      const { state } = await import('./js/state.js');
      app.selectDrawing(drawingId);
      if (nextMode === 'circular') app.form.multi_record_canvas = nextMultiRecord;
      await window.Vue.nextTick();
      await window.Vue.nextTick();
      return {
        active: JSON.parse(JSON.stringify(state.activeDrawing().activeLayoutPreferences.value)),
        formLegend: app.form.legend,
        plotTitlePosition: app.adv.plot_title_position
      };
    },
    { drawingId: drawingIdOf[mode], nextMode: mode, nextMultiRecord: multiRecord }
  );
  const expectActiveProjection = async (mode, multiRecord, expected) => {
    expect(await activeProjection(mode, multiRecord)).toEqual({
      active: expected,
      formLegend: expected.legend,
      plotTitlePosition: expected.plotTitlePosition
    });
  };
  const activeModeProfile = async (mode) => page.evaluate(async (drawingId) => {
    const app = window.__GBDRAW_APP__;
    app.selectDrawing(drawingId);
    await window.Vue.nextTick();
    await window.Vue.nextTick();
    return {
      identity: app.adv.identity,
      axisStrokeColor: app.adv.axis_stroke_color
    };
  }, drawingIdOf[mode]);
  // Each drawing's own slot.
  const layoutPreferenceTree = () => page.evaluate(async (drawingIds) => {
    const { state } = await import('./js/state.js');
    return JSON.parse(JSON.stringify({
      circular: state.drawingOf(drawingIds.circular).layoutPreferences.circular,
      linear: state.drawingOf(drawingIds.linear).layoutPreferences.linear
    }));
  }, drawingIdOf);

  await openApp(page, { waitForPalette: false });
  drawingIdOf.linear = await showDrawing(page, { kind: 'linear' });
  drawingIdOf.circular = await showDrawing(page, { kind: 'circular' });
  await page.evaluate(async ({ genbankText, drawingIds }) => {
    const bound = (await import('./js/services/drawing/inputs.js')).registerInputFileTree.bind(null, (await import('./js/state.js')).state.inputFiles);
    const app = window.__GBDRAW_APP__;
    app.selectDrawing(drawingIds.circular);
    app.form.multi_record_canvas = false;
    await window.Vue.nextTick();
    app.form.legend = 'right';
    app.adv.plot_title_position = 'top';

    app.form.multi_record_canvas = true;
    await window.Vue.nextTick();
    app.form.legend = 'upper_left';
    app.adv.plot_title_position = 'bottom';
    app.adv.identity = 88;
    app.adv.axis_stroke_color = '#123456';

    app.setCircularInputType('gb');
    await (async (file) => { const inputs = await import('./js/services/drawing/inputs.js'); const { state: cardState } = await import('./js/state.js'); const slice = cardState.activeDrawing().slices.inputs; const card = inputs.createCircularSource(); inputs.addCircularSource(slice, card); inputs.bindCircularSourceFile(cardState.inputFiles, slice, card.uid, 'gb', file); })(new File([genbankText], 'layout-preferences.gbk', {
      type: 'text/plain',
      lastModified: 1
    }));

    app.selectDrawing(drawingIds.linear);
    await window.Vue.nextTick();
    app.form.legend = 'top';
    app.adv.plot_title_position = 'center';
    app.adv.identity = 77;
    app.adv.axis_stroke_color = '#654321';
    await window.Vue.nextTick();

    app.sessionTitle = 'layout-preferences-v40';
  }, { genbankText: recordText, drawingIds: drawingIdOf });

  expect(await layoutPreferenceTree()).toEqual(expectedPreferences);
  await expectActiveProjection('circular', false, expectedPreferences.circular.single);
  await expectActiveProjection('circular', true, expectedPreferences.circular.multi);
  await expectActiveProjection('linear', false, expectedPreferences.linear);

  await activeProjection('circular', false);
  await page.evaluate(async (linearId) => {
    const bound = (await import('./js/services/drawing/inputs.js')).registerInputFileTree.bind(null, (await import('./js/state.js')).state.inputFiles);
    const app = window.__GBDRAW_APP__;
    const { state } = await import('./js/state.js');
    state.biologicalFeatures.value = [{ nucleotide_sequence: 'ATGC' }];
    state.drawingOf(linearId).linearSeqs[0].gb = bound(new File(
      [await state.inputFiles.fileOf(state.drawingList().find((drawing) => drawing.mode === 'circular').circularSources[0].gb).arrayBuffer()],
      'inactive-linear-layout.gbk',
      { type: 'application/genbank', lastModified: 22 }
    ));
    state.drawingOf(linearId).linearSeqs[0].definition = 'Inactive Linear draft';
    // The Linear drawing's stack, edited while Circular is shown.
    const linearAdv = state.drawingOf(linearId).adv;
    linearAdv.linear_track_slots.splice(
      0,
      linearAdv.linear_track_slots.length,
      {
        id: 'inactive_spacer',
        renderer: 'spacer',
        enabled: false,
        side: 'below',
        height: '17px',
        spacing: '3px',
        z: 2,
        params: {}
      }
    );
    linearAdv.linear_track_slots_enabled = false;
    linearAdv.linear_track_slots_axis_index = 1;
  }, drawingIdOf.linear);
  const downloadPromise = page.waitForEvent('download', { timeout: 60000 });
  await evaluateWithRetainedPromise(page, async () => window.__GBDRAW_APP__.saveSessionWithTitle());
  const download = await downloadPromise;
  const savedSessionPath = await download.path();
  expect(savedSessionPath).toBeTruthy();

  const exportedSession = await readSessionFile(savedSessionPath);
  const legacyLayoutFields = [
    'legend',
    'circularLegendPosition',
    'linearLegendPosition',
    'circularPlotTitlePosition',
    'linearPlotTitlePosition',
    'circularSingleRecordLegendPosition',
    'circularSingleRecordPlotTitlePosition',
    'circularMultiRecordLegendPosition',
    'circularMultiRecordPlotTitlePosition'
  ];
  expect(exportedSession.version).toBe(CURRENT_SESSION_VERSION);
  expect(exportedSession).not.toHaveProperty('files');
  const circularDrawing = savedDrawing(exportedSession, drawingIdOf.circular);
  const linearDrawing = savedDrawing(exportedSession, drawingIdOf.linear);
  expect(circularDrawing.webFiles).toEqual(expect.any(Object));
  expect(circularDrawing.webFiles.bindings.schema).toBe(2);
  expect(circularDrawing.webFiles.bindings.circularSources[0].gb.name).toBe('layout-preferences.gbk');
  expect(linearDrawing.webFiles.bindings.linearSeqs[0].gb.name).toBe(
    'inactive-linear-layout.gbk'
  );
  // Equal bytes under two names are two resources: a resource is shared only between files of one name, the name the
  // readers read (a depth file's format comes from it).
  expect(circularDrawing.webFiles.bindings.circularSources[0].gb.resourceId).not.toBe(
    linearDrawing.webFiles.bindings.linearSeqs[0].gb.resourceId
  );
  expect(circularDrawing.editorState).toEqual(expect.any(Object));
  expect(circularDrawing.editorState.featureCatalog).toBeNull();
  expect(exportedSession).not.toHaveProperty('config');
  expect(exportedSession).not.toHaveProperty('features');
  for (const drawing of [circularDrawing, linearDrawing]) {
    expect(drawing.features).not.toHaveProperty('extractedFeatures');
    expect(drawing.features).not.toHaveProperty('biologicalFeatures');
  }
  expect(circularDrawing.orthogroupState).not.toHaveProperty('groups');
  const circularConfig = circularDrawing.config;
  const linearConfig = linearDrawing.config;
  expect(circularConfig.adv.circular_track_slots).toEqual(expect.any(Array));
  expect(linearConfig.adv.linear_track_slots).toEqual([
    expect.objectContaining({
      id: 'inactive_spacer',
      renderer: 'spacer',
      enabled: false,
      height: '17px',
      spacing: '3px'
    })
  ]);
  expect(circularConfig.adv).toHaveProperty('circular_track_slots_enabled');
  expect(linearConfig.adv.linear_track_slots_enabled).toBe(false);
  expect(linearConfig.adv.linear_track_slots_axis_index).toBe(1);
  expect(circularConfig).not.toHaveProperty('modeProfiles');
  expect([circularConfig.adv.identity, circularConfig.adv.axis_stroke_color]).toEqual([88, '#123456']);
  expect([linearConfig.adv.identity, linearConfig.adv.axis_stroke_color]).toEqual([77, '#654321']);
  expect(circularDrawing.ui.layoutPreferences).toEqual(expectedPreferences.circular);
  expect(linearDrawing.ui.layoutPreferences).toEqual(expectedPreferences.linear);
  expect(exportedSession.ui).not.toHaveProperty('layoutPreferences');
  expect(legacyLayoutFields.filter((field) => (
    Object.prototype.hasOwnProperty.call(exportedSession.ui, field)
  ))).toEqual([]);
  for (const config of [circularConfig, linearConfig]) {
    expect(config.form).not.toHaveProperty('legend');
    expect(config.adv).not.toHaveProperty('plot_title_position');
  }

  await page.reload({ waitUntil: 'domcontentloaded' });
  await waitForAppShell(page, { waitForPalette: false });
  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(savedSessionPath);
  await expectSessionLoadedWithoutWarnings(page);

  expect(await layoutPreferenceTree()).toEqual(expectedPreferences);
  await expectActiveProjection('circular', false, expectedPreferences.circular.single);
  await expectActiveProjection('circular', true, expectedPreferences.circular.multi);
  await expectActiveProjection('linear', false, expectedPreferences.linear);
  expect(await activeModeProfile('circular')).toEqual({
    identity: 88,
    axisStrokeColor: '#123456'
  });
  expect(await activeModeProfile('linear')).toEqual({
    identity: 77,
    axisStrokeColor: '#654321'
  });
  expect(await page.evaluate(async (linearId) => {
    const { state } = await import('./js/state.js');
    const linearAdv = state.drawingOf(linearId).adv;
    return {
      linearFileName: state.drawingOf(linearId).linearSeqs[0].gb?.name,
      inactiveSlot: JSON.parse(JSON.stringify(
        linearAdv.linear_track_slots.find((slot) => slot.id === 'inactive_spacer')
      )),
      axisIndex: linearAdv.linear_track_slots_axis_index,
      enabled: linearAdv.linear_track_slots_enabled
    };
  }, drawingIdOf.linear)).toEqual({
    linearFileName: 'inactive-linear-layout.gbk',
    inactiveSlot: expect.objectContaining({
      id: 'inactive_spacer',
      renderer: 'spacer',
      enabled: false,
      height: '17px',
      spacing: '3px'
    }),
    axisIndex: 1,
    enabled: false
  });
});

// OV-652 (BA-D07): the Web reads a legend position outside its mode's set
// like an absent one, so the Session loads with the mode's default and the
// request Generate sends is one Python accepts.
test('a Session legend position outside its mode loads as the mode default and generates (OV-652)', async ({ page }) => {
  test.setTimeout(420000);
  const legendPositionFile = await gallerySessionBytes('lambda_basic_linear', (session) => {
    const shown = shownSavedDrawing(session);
    expect(shown.ui.layoutPreferences.legend).toBe('left');
    shown.ui.layoutPreferences.legend = 'Upper_Left';
  });
  await openApp(page);
  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles({
    name: 'legend-position.gbdraw',
    mimeType: 'application/octet-stream',
    buffer: legendPositionFile
  });
  // The file is lossy on purpose: Load lists the position and the one it uses (BA-D25).
  await answerLoadRepairs(page, [
    'Legend: the position "Upper_Left" is not one of its mode\'s positions; bottom is used.'
  ], 'load', { timeout: 180000, details: ['drawings[0].ui.layoutPreferences.legend = "Upper_Left"'] });
  await expectSessionLoadedWithoutWarnings(page, { timeout: 180000 });
  expect(await page.evaluate(() => window.__GBDRAW_APP__.mode)).toBe('linear');
  await expect.soft(await reveal(page.locator('#legend-position'))).toHaveValue('bottom');
  await generateAndWaitForResult(page);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.form.legend)).toBe('bottom');
});

test('P3 Custom Track drafts survive fresh-page session re-save and Reset history', async ({ page }) => {
  test.setTimeout(180000);
  const recordText = readFileSync(hmmtDnaPath, 'utf8');
  const styleOverride = {
    stroke: '#112233',
    strokeWidth: 2,
    hatch: { pattern: 'diagonal', spacing: 4 },
    label: { color: '#445566', fontSize: 9 }
  };
  // The drawing of each mode, made after the app opens.
  /** @type {{ circular: string, linear: string }} */
  const drawingIdOf = { circular: '', linear: '' };
  // Each stack is its drawing's own (Session 51 `drawings[]`, by drawing ID).
  const p3Draft = (session) => ({
    circularEnabled: savedDrawing(session, drawingIdOf.circular).config.adv.circular_track_slots_enabled,
    circularAxis: savedDrawing(session, drawingIdOf.circular).config.adv.circular_track_slots_axis_index,
    circularSlots: savedDrawing(session, drawingIdOf.circular).config.adv.circular_track_slots,
    linearEnabled: savedDrawing(session, drawingIdOf.linear).config.adv.linear_track_slots_enabled,
    linearAxis: savedDrawing(session, drawingIdOf.linear).config.adv.linear_track_slots_axis_index,
    linearSlots: savedDrawing(session, drawingIdOf.linear).config.adv.linear_track_slots
  });
  const readSessionDownload = async (download) => {
    const filePath = await download.path();
    expect(filePath).toBeTruthy();
    return readSessionFile(filePath);
  };
  const loadSession = async (filePath) => {
    await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(filePath);
    await expectSessionLoadedWithoutWarnings(page);
    await page.waitForFunction(() => {
      const app = window.__GBDRAW_APP__;
      return (
        app.mode === 'circular' &&
        app.adv?.circular_track_slots?.some((slot) => slot.id === 'review_overlay')
      );
    }, null, { timeout: 120000 });
    // The Linear stack is the Linear drawing's (PR-1).
    await expect.poll(() => page.evaluate(async (linearId) => (await import('./js/state.js')).state
      .drawingOf(linearId).adv.linear_track_slots.some((slot) => slot.id === 'inactive_overlay'), drawingIdOf.linear)).toBe(true);
  };
  // Each stack from its own mode's drawing.
  const browserDraft = () => page.evaluate(async (drawingIds) => {
    const { state } = await import('./js/state.js');
    const circularAdv = state.drawingOf(drawingIds.circular).adv;
    const linearAdv = state.drawingOf(drawingIds.linear).adv;
    return JSON.parse(JSON.stringify({
      circularEnabled: circularAdv.circular_track_slots_enabled,
      circularAxis: circularAdv.circular_track_slots_axis_index,
      circularSlots: circularAdv.circular_track_slots,
      linearEnabled: linearAdv.linear_track_slots_enabled,
      linearAxis: linearAdv.linear_track_slots_axis_index,
      linearSlots: linearAdv.linear_track_slots
    }));
  }, drawingIdOf);

  await openApp(page, { waitForPalette: false });
  drawingIdOf.linear = await showDrawing(page, { kind: 'linear' });
  drawingIdOf.circular = await showDrawing(page, { kind: 'circular' });
  await page.evaluate(async ({ genbankText, nestedStyle, drawingIds }) => {
    const bound = (await import('./js/services/drawing/inputs.js')).registerInputFileTree.bind(null, (await import('./js/state.js')).state.inputFiles);
    const app = window.__GBDRAW_APP__;
    // The Linear stack belongs to the Linear drawing (PR-1); it uses its own
    // copy of the review annotation set.
    const linearDrawing = (await import('./js/state.js')).state.drawingOf(drawingIds.linear);
    app.setCircularInputType('gb');
    await (async (file) => { const inputs = await import('./js/services/drawing/inputs.js'); const { state: cardState } = await import('./js/state.js'); const slice = cardState.activeDrawing().slices.inputs; const card = inputs.createCircularSource(); inputs.addCircularSource(slice, card); inputs.bindCircularSourceFile(cardState.inputFiles, slice, card.uid, 'gb', file); })(new File([genbankText], 'p3-session.gbk', {
      type: 'application/genbank',
      lastModified: 31
    }));
    app.annotationSets.splice(0, app.annotationSets.length);
    const annotationSet = app.addAnnotationSet('review');
    const annotation = app.addCoordinateAnnotation(annotationSet, { start: 1, end: 20 });
    annotation.label = 'Review';
    annotation.mark = 'line';
    linearDrawing.annotationSets.splice(0, linearDrawing.annotationSets.length,
      JSON.parse(JSON.stringify(annotationSet)));

    app.adv.circular_track_slots_axis_index = 1;
    app.adv.circular_track_slots.splice(
      0,
      app.adv.circular_track_slots.length,
      {
        id: 'disabled_outer_space',
        renderer: 'spacer',
        enabled: false,
        side: 'outside',
        width: '13px',
        radius: null,
        inner_gap_px: '1px',
        outer_gap_px: '2px',
        z: 0,
        params: {}
      },
      {
        id: 'features',
        renderer: 'features',
        enabled: true,
        side: 'inside',
        width: null,
        radius: null,
        inner_gap_px: null,
        outer_gap_px: null,
        z: 0,
        params: { lane_direction: 'inside' }
      },
      {
        id: 'review_overlay',
        renderer: 'annotations',
        enabled: true,
        side: 'overlay',
        width: null,
        radius: null,
        inner_gap_px: null,
        outer_gap_px: null,
        z: 2,
        params: {
          set_id: 'review',
          marks: ['line', 'band'],
          lane_gap_px: 5,
          padding_px: 0,
          overflow: 'error',
          show_labels: true,
          anchor_slot: 'features',
          layer: 'foreground',
          cover_anchor: true,
          style_override: structuredClone(nestedStyle)
        }
      },
      {
        id: 'inner_space',
        renderer: 'spacer',
        enabled: true,
        side: 'inside',
        width: '9px',
        radius: null,
        inner_gap_px: '2px',
        outer_gap_px: '3px',
        z: 0,
        params: {}
      },
      {
        id: 'disabled_annotation',
        renderer: 'annotations',
        enabled: false,
        side: 'inside',
        width: '18px',
        radius: null,
        inner_gap_px: null,
        outer_gap_px: null,
        z: 1,
        params: {
          set_id: 'review',
          marks: ['bracket', 'highlight'],
          lane_gap_px: 7,
          padding_px: 1,
          overflow: 'clip',
          show_labels: false,
          layer: 'underlay',
          style_override: structuredClone(nestedStyle)
        }
      }
    );
    // The Custom Track checkbox's writer turns the stack on and reconciles
    // it (its comparison ring rows and its normalized slots), as the
    // checkbox does.
    app.setCircularTrackSlotsEnabled(true);

    linearDrawing.adv.linear_track_slots_enabled = false;
    linearDrawing.adv.linear_track_slots_axis_index = 2;
    linearDrawing.adv.linear_track_slots.splice(
      0,
      linearDrawing.adv.linear_track_slots.length,
      {
        id: 'inactive_above_space',
        renderer: 'spacer',
        enabled: true,
        side: 'above',
        height: '14px',
        spacing: '3px',
        z: 0,
        params: {}
      },
      {
        id: 'inactive_disabled_annotation',
        renderer: 'annotations',
        enabled: false,
        side: 'above',
        height: '17px',
        spacing: '4px',
        z: 1,
        params: {
          set_id: 'review',
          marks: ['highlight'],
          lane_gap_px: 8,
          padding_px: 1,
          overflow: 'compress',
          show_labels: false,
          layer: 'underlay',
          style_override: structuredClone(nestedStyle)
        }
      },
      {
        id: 'linear_features',
        renderer: 'features',
        enabled: true,
        side: 'below',
        height: '',
        spacing: '',
        z: 0,
        params: {}
      },
      {
        id: 'inactive_overlay',
        renderer: 'annotations',
        enabled: true,
        side: 'overlay',
        height: '',
        spacing: '',
        z: 2,
        params: {
          set_id: 'review',
          marks: ['line', 'bracket', 'band', 'highlight'],
          lane_gap_px: 6,
          padding_px: 0,
          overflow: 'error',
          show_labels: true,
          anchor_slot: 'linear_features',
          layer: 'foreground',
          cover_anchor: true,
          style_override: structuredClone(nestedStyle)
        }
      },
      {
        id: 'inactive_disabled_space',
        renderer: 'spacer',
        enabled: false,
        side: 'below',
        height: '11px',
        spacing: '2px',
        z: 0,
        params: {}
      }
    );
    app.sessionTitle = 'p3-drafts-v40';
  }, { genbankText: recordText, nestedStyle: styleOverride, drawingIds: drawingIdOf });

  await page.locator('summary[aria-label="Layout"]').press('Enter');
  await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    if (!app.circularTrackSlotsPanelOpen) app.toggleCircularTrackSlotsPanel();
    await window.Vue.nextTick();
  });
  const circularAnnotationRow = page.locator(
    '[data-capture="circular-track-slot-review_overlay"]'
  );
  await page.getByRole('textbox', {
    name: 'Circular track slot disabled_outer_space Width value', exact: true
  }).fill('15px');
  await circularAnnotationRow
    .locator('.track-slot-field')
    .filter({ hasText: 'padding' })
    .locator('input[type="number"]')
    .fill('4');
  await circularAnnotationRow
    .locator('label')
    .filter({ hasText: 'Cover anchor' })
    .locator('input[type="checkbox"]')
    .click();
  await circularAnnotationRow
    .getByRole('checkbox', { name: 'Circular track slot review_overlay mark band', exact: true })
    .click();

  await showDrawing(page, { kind: 'linear' });
  await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    if (!app.linearTrackSlotsPanelOpen) app.toggleLinearTrackSlotsPanel();
    await window.Vue.nextTick();
    await window.Vue.nextTick();
  });
  const linearAnnotationRow = page.locator(
    '[data-capture="linear-track-slot-inactive_overlay"]'
  );
  await page.locator(
    '[data-capture="linear-track-slot-inactive_above_space"] input[title="Height"]'
  ).fill('16px');
  await linearAnnotationRow
    .locator('.track-slot-field')
    .filter({ hasText: 'lane gap' })
    .locator('input[type="number"]')
    .fill('7');
  await linearAnnotationRow
    .locator('.track-slot-field')
    .filter({ hasText: 'padding' })
    .locator('input[type="number"]')
    .fill('3');
  await linearAnnotationRow
    .locator('label')
    .filter({ hasText: 'Cover anchor' })
    .locator('input[type="checkbox"]')
    .click();
  await linearAnnotationRow
    .getByRole('checkbox', { name: 'Linear track slot inactive_overlay mark highlight', exact: true })
    .click();
  await showDrawing(page, { kind: 'circular' });
  expect(await page.evaluate(async (linearId) => {
    const app = window.__GBDRAW_APP__;
    const linearAdv = (await import('./js/state.js')).state.drawingOf(linearId).adv;
    const circularSpacer = app.adv.circular_track_slots.find(
      (slot) => slot.id === 'disabled_outer_space'
    );
    const circularAnnotation = app.adv.circular_track_slots.find(
      (slot) => slot.id === 'review_overlay'
    );
    const linearSpacer = linearAdv.linear_track_slots.find(
      (slot) => slot.id === 'inactive_above_space'
    );
    const linearAnnotation = linearAdv.linear_track_slots.find(
      (slot) => slot.id === 'inactive_overlay'
    );
    return {
      circularSpacerWidth: circularSpacer?.width,
      circularAnnotation: {
        marks: circularAnnotation?.params?.marks,
        padding: circularAnnotation?.params?.padding_px,
        coverAnchor: circularAnnotation?.params?.cover_anchor ?? false
      },
      linearSpacerHeight: linearSpacer?.height,
      linearAnnotation: {
        marks: linearAnnotation?.params?.marks,
        laneGap: linearAnnotation?.params?.lane_gap_px,
        padding: linearAnnotation?.params?.padding_px,
        coverAnchor: linearAnnotation?.params?.cover_anchor ?? false
      }
    };
  }, drawingIdOf.linear)).toEqual({
    circularSpacerWidth: { value: '15', unit: 'px' },
    circularAnnotation: {
      marks: ['line'],
      padding: 4,
      coverAnchor: false
    },
    linearSpacerHeight: '16px',
    linearAnnotation: {
      marks: ['line', 'bracket', 'band'],
      laneGap: 7,
      padding: 3,
      coverAnchor: false
    }
  });

  const initialDownloadPromise = page.waitForEvent('download', { timeout: 60000 });
  await evaluateWithRetainedPromise(page, async () => window.__GBDRAW_APP__.saveSessionWithTitle());
  const initialDownload = await initialDownloadPromise;
  const initialPath = await initialDownload.path();
  expect(initialPath).toBeTruthy();
  const initialSession = await readSessionFile(initialPath);
  expect(initialSession.version).toBe(CURRENT_SESSION_VERSION);
  const expectedDraft = p3Draft(initialSession);
  expect(expectedDraft.circularEnabled).toBe(true);
  expect(expectedDraft.linearEnabled).toBe(false);
  expect(expectedDraft.circularSlots.map((slot) => [slot.id, slot.enabled])).toEqual([
    ['disabled_outer_space', false],
    ['features', true],
    ['review_overlay', true],
    ['inner_space', true],
    ['disabled_annotation', false]
  ]);
  expect(expectedDraft.linearSlots.map((slot) => [slot.id, slot.enabled])).toEqual([
    ['inactive_above_space', true],
    ['inactive_disabled_annotation', false],
    ['linear_features', true],
    ['inactive_overlay', true],
    ['inactive_disabled_space', false]
  ]);
  expect(
    expectedDraft.circularSlots.find((slot) => slot.id === 'review_overlay')
      .params.style_override
  ).toEqual(styleOverride);
  expect(
    expectedDraft.linearSlots.find((slot) => slot.id === 'inactive_overlay')
      .params.style_override
  ).toEqual(styleOverride);

  await page.reload({ waitUntil: 'domcontentloaded' });
  await waitForAppShell(page, { waitForPalette: false });
  await loadSession(initialPath);
  expect(await browserDraft()).toEqual(expectedDraft);

  await page.locator('summary[aria-label="Layout"]').press('Enter');
  await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    if (!app.circularTrackSlotsPanelOpen) app.toggleCircularTrackSlotsPanel();
    await window.Vue.nextTick();
  });
  const annotationRow = page.locator(
    '[data-capture="circular-track-slot-review_overlay"]'
  );
  const laneGapInput = annotationRow
    .locator('.track-slot-field')
    .filter({ hasText: 'lane gap' })
    .locator('input[type="number"]');
  await laneGapInput.fill('9');
  await laneGapInput.evaluate((input) => input.blur());
  await page.waitForFunction(() => (
    window.__GBDRAW_HISTORY__?.canUndo() &&
    window.__GBDRAW_APP__.adv.circular_track_slots
      .find((slot) => slot.id === 'review_overlay')?.params.lane_gap_px === 9
  ));
  expect(
    (await browserDraft()).circularSlots
      .find((slot) => slot.id === 'review_overlay').params.style_override
  ).toEqual(styleOverride);

  await page.evaluate(async () => window.__GBDRAW_APP__.undoHistory());
  await page.waitForFunction(() => (
    window.__GBDRAW_HISTORY__?.canRedo() &&
    window.__GBDRAW_APP__.adv.circular_track_slots
      .find((slot) => slot.id === 'review_overlay')?.params.lane_gap_px === 5
  ));
  expect(await browserDraft()).toEqual(expectedDraft);
  await page.evaluate(async () => window.__GBDRAW_APP__.redoHistory());
  await page.waitForFunction(() => (
    window.__GBDRAW_APP__.adv.circular_track_slots
      .find((slot) => slot.id === 'review_overlay')
      ?.params.lane_gap_px === 9
  ));
  expect(
    (await browserDraft()).circularSlots
      .find((slot) => slot.id === 'review_overlay').params.style_override
  ).toEqual(styleOverride);
  await page.evaluate(async () => window.__GBDRAW_APP__.undoHistory());
  await page.waitForFunction(() => (
    window.__GBDRAW_APP__.adv.circular_track_slots
      .find((slot) => slot.id === 'review_overlay')
      ?.params.lane_gap_px === 5
  ));

  await page.evaluate(() => {
    window.__GBDRAW_APP__.sessionTitle = 'p3-drafts-resaved';
  });
  const secondDownloadPromise = page.waitForEvent('download', { timeout: 60000 });
  await evaluateWithRetainedPromise(page, async () => window.__GBDRAW_APP__.saveSessionWithTitle());
  const secondDownload = await secondDownloadPromise;
  const secondPath = await secondDownload.path();
  expect(secondPath).toBeTruthy();
  const secondSession = await readSessionFile(secondPath);
  expect(p3Draft(secondSession)).toEqual(expectedDraft);

  await page.reload({ waitUntil: 'domcontentloaded' });
  await waitForAppShell(page, { waitForPalette: false });
  await loadSession(secondPath);
  expect(await browserDraft()).toEqual(expectedDraft);
  await page.evaluate(() => {
    window.__GBDRAW_APP__.sessionTitle = 'p3-drafts-fresh-resave';
  });
  const thirdDownloadPromise = page.waitForEvent('download', { timeout: 60000 });
  await evaluateWithRetainedPromise(page, async () => window.__GBDRAW_APP__.saveSessionWithTitle());
  const thirdSession = await readSessionDownload(await thirdDownloadPromise);
  expect(p3Draft(thirdSession)).toEqual(expectedDraft);

  await page.locator('summary[aria-label="Layout"]').press('Enter');
  await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    if (!app.circularTrackSlotsPanelOpen) app.toggleCircularTrackSlotsPanel();
    await window.Vue.nextTick();
  });
  await page.locator(
    'button[title="Replace the current custom stack from the simple controls; this is the only action that regenerates it"]:visible'
  ).click();
  await page.waitForFunction(() => (
    !window.__GBDRAW_APP__.adv.circular_track_slots
      .some((slot) => slot.id === 'review_overlay')
  ));
  const resetDraft = await browserDraft();
  expect(resetDraft.linearSlots).toEqual(expectedDraft.linearSlots);
  expect(resetDraft.linearAxis).toBe(expectedDraft.linearAxis);
  expect(resetDraft.linearEnabled).toBe(expectedDraft.linearEnabled);

  await page.evaluate(async () => window.__GBDRAW_APP__.undoHistory());
  await page.waitForFunction(() => (
    window.__GBDRAW_APP__.adv.circular_track_slots
      .some((slot) => slot.id === 'review_overlay')
  ));
  expect(await browserDraft()).toEqual(expectedDraft);
  await page.evaluate(async () => window.__GBDRAW_APP__.redoHistory());
  await page.waitForFunction(() => (
    !window.__GBDRAW_APP__.adv.circular_track_slots
      .some((slot) => slot.id === 'review_overlay')
  ));
  expect(await browserDraft()).toEqual(resetDraft);
});

// Extend to (to_slot, LP-D17 / LP-D65): the slot editor's select stretches an
// Overlay annotation from its anchor to a second slot; Undo restores None, and
// Generate draws the span over both slots' bands. The row's Layer and Extend
// to are set in the editor only: Underlay gives it the z below its anchor in
// the same History step, and Generate accepts it (OV-1297).
for (const mode of ['circular', 'linear']) {
  test(`${mode}: Extend to draws an Overlay annotation from its anchor to the chosen slot`, async ({ page }) => {
    test.setTimeout(300000);
    const Mode = mode === 'circular' ? 'Circular' : 'Linear';
    await openApp(page);
    await showDrawing(page, { kind: mode });
    await page.evaluate(async ({ diagramMode, genbankText }) => {
      const bound = (await import('./js/services/drawing/inputs.js')).registerInputFileTree.bind(null, (await import('./js/state.js')).state.inputFiles);
      const app = window.__GBDRAW_APP__;
      const file = new File([genbankText], 'extend-to.gbk', { type: 'text/plain', lastModified: 41 });
      if (diagramMode === 'circular') {
        app.setCircularInputType('gb');
        await (async (file) => { const inputs = await import('./js/services/drawing/inputs.js'); const { state: cardState } = await import('./js/state.js'); const slice = cardState.activeDrawing().slices.inputs; const card = inputs.createCircularSource(); inputs.addCircularSource(slice, card); inputs.bindCircularSourceFile(cardState.inputFiles, slice, card.uid, 'gb', file); })(file);
      } else {
        app.setLinearInputType('gb');
        app.setLinearSeqPrimaryFile(0, 'gb', file);
      }
      app.annotationSets.splice(0, app.annotationSets.length);
      const set = app.addAnnotationSet('regions');
      app.addCoordinateAnnotation(set, { start: 2000, end: 6000 });
      const off = diagramMode === 'circular' ? 'inside' : 'below';
      const row = (id, renderer, side, z, params) => ({ id, renderer, enabled: true, side, z, params,
        ...(diagramMode === 'circular'
          ? { width: null, radius: null, inner_gap_px: null, outer_gap_px: null }
          : { height: '', spacing: '' }) });
      const slots = app.adv[`${diagramMode}_track_slots`];
      slots.splice(0, slots.length,
        row('features', 'features', 'overlay', 0, diagramMode === 'circular' ? { lane_direction: 'split' } : {}),
        row('gc', 'dinucleotide_content', off, 0, { nt: 'GC' }),
        row('regions', 'annotations', 'overlay', 0,
          { set_id: set.id, anchor_slot: 'features', layer: 'foreground', padding_px: 0, show_labels: false }));
      app.adv[`${diagramMode}_track_slots_axis_index`] = 0;
      app.adv[`${diagramMode}_track_slots_enabled`] = true;
      await window.Vue.nextTick();
    }, { diagramMode: mode, genbankText: readFileSync(hmmtDnaPath, 'utf8') });
    const panelButton = await reveal(page.locator(`button[aria-controls="${mode}-custom-track-slots-panel"]`));
    if (await panelButton.getAttribute('aria-expanded') !== 'true') await panelButton.click();
    const regionsRow = () => page.evaluate((key) => {
      const slot = window.__GBDRAW_APP__.adv[key].find((candidate) => candidate.id === 'regions');
      return { layer: slot.params.layer, z: slot.z };
    }, `${mode}_track_slots`);
    const layer = await reveal(page.getByRole('combobox', { name: `${Mode} track slot regions Annotation layer`, exact: true }));
    await layer.selectOption('underlay');
    await expect.poll(regionsRow).toEqual({ layer: 'underlay', z: -1 });
    await page.getByRole('button', { name: 'Undo', exact: true }).click();
    await expect.poll(regionsRow).toEqual({ layer: 'foreground', z: 0 });
    await page.getByRole('button', { name: 'Redo', exact: true }).click();
    await expect.poll(regionsRow).toEqual({ layer: 'underlay', z: -1 });
    const extendTo = await reveal(page.getByRole('combobox', { name: `${Mode} track slot regions Extend to`, exact: true }));
    const toSlot = () => page.evaluate((key) => window.__GBDRAW_APP__.adv[key]
      .find((slot) => slot.id === 'regions').params.to_slot ?? null, `${mode}_track_slots`);
    // None stands for an unset to_slot; the anchor is not offered (SAME-REJECT, LP-D21).
    await expect(extendTo.locator('option:checked')).toHaveText('None');
    expect(await extendTo.locator('option').evaluateAll((options) => options.map((option) => option.value))).toEqual(['', 'gc']);
    await extendTo.selectOption('gc');
    await expect.poll(toSlot).toBe('gc');
    await page.getByRole('button', { name: 'Undo', exact: true }).click();
    await expect.poll(toSlot).toBe(null);
    await page.getByRole('button', { name: 'Redo', exact: true }).click();
    await expect.poll(toSlot).toBe('gc');
    expect(await regionsRow()).toEqual({ layer: 'underlay', z: -1 });

    await generateAndWaitForResult(page);
    const drawn = await page.evaluate(async (diagramMode) => {
      const app = window.__GBDRAW_APP__;
      const { state } = await import('./js/state.js');
      const record = state.trackSlotResolvedGeometry.value.records[0];
      const slots = Object.fromEntries(record.slots.map((slot) => [slot.slotId, slot]));
      const svg = new DOMParser().parseFromString(app.currentResults()[0].content, 'image/svg+xml');
      const regionGroup = svg.querySelector('[data-gbdraw-slot-id="regions"]');
      if (diagramMode === 'circular') {
        const band = (slot) => {
          const centre = slot.radiusFactor * record.axisRadiusPx;
          return [centre - slot.widthPx / 2, centre + slot.widthPx / 2];
        };
        const path = regionGroup.querySelector('path');
        const radii = [...path.getAttribute('d').matchAll(/A ([0-9.]+),/g)].map((match) => Number(match[1]));
        return { features: band(slots.features), gc: band(slots.gc), regions: band(slots.regions),
          drawn: [Math.min(...radii), Math.max(...radii)] };
      }
      const band = (slot) => (slot.renderer === 'features'
        ? [slot.paintBand.topPx, slot.paintBand.bottomPx]
        : slot.renderer === 'annotations'
          ? [slot.resolvedOriginPx, slot.resolvedOriginPx + slot.heightPx]
          : [slot.resolvedOriginPx - slot.heightPx / 2, slot.resolvedOriginPx + slot.heightPx / 2]);
      const rect = regionGroup.querySelector('rect');
      return { features: band(slots.features), gc: band(slots.gc), regions: band(slots.regions),
        drawnHeight: Number(rect.getAttribute('height')) };
    }, mode);
    // The span runs from the far edge of gc over the whole features slot.
    // Circular: gc lies inside the features ring, whose recorded band is its
    // primary band; the span covers every feature lane (LANES-ALL, LP-D21), so
    // it reaches at least that band's outer edge. Linear: gc lies below the
    // axis, and the features paint band holds every lane; a deviation-mode gc
    // slot keeps no border room, so it may meet that band.
    if (mode === 'circular') {
      expect(drawn.gc[1]).toBeLessThan(drawn.features[0]);
      expect(drawn.regions[0]).toBeCloseTo(drawn.gc[0], 3);
      expect(drawn.regions[1]).toBeGreaterThanOrEqual(drawn.features[1] - 1e-6);
      drawn.drawn.forEach((edge, index) => expect(edge).toBeCloseTo(drawn.regions[index], 2));
    } else {
      expect(drawn.features[1]).toBeLessThanOrEqual(drawn.gc[0] + 1e-6);
      expect(drawn.regions[0]).toBeCloseTo(drawn.features[0], 3);
      expect(drawn.regions[1]).toBeCloseTo(drawn.gc[1], 3);
      expect(drawn.drawnHeight).toBeCloseTo(drawn.regions[1] - drawn.regions[0], 2);
    }
  });
}

test('Session commit failure restores the pre-import state', async ({ page }) => {
  await openApp(page, { waitForPalette: false });

  const recordText = `LOCUS       ROLLBACK                    4 bp    DNA     linear   UNK 01-JAN-1980
DEFINITION  Session rollback fixture.
ACCESSION   ROLLBACK
FEATURES             Location/Qualifiers
ORIGIN
        1 atgc
//
`;
  const session = {
    format: 'gbdraw-session',
    version: 33,
    title: 'replacement',
    renderRequest: {
      schema: 2,
      mode: 'linear',
      records: [{
        recordKey: 'record-1',
        source: { kind: 'genbank', resourceId: 'record-1-genbank' },
        selector: null,
        region: null,
        presentation: {
          label: null, subtitle: null, reverseComplement: false,
          gridRow: null, gridColumn: null
        }
      }],
      // Every tracks key, as the schema 2 writers stored them: Load reads the
      // request without a row and reaches the commit.
      diagramOptions: {
        configOverrides: {},
        tracks: {
          circularTrackSlots: null, circularTrackAxisIndex: null,
          linearTrackSlots: null, linearTrackAxisIndex: null, centerReservedRadius: null
        }
      },
      layout: {},
      comparisons: [],
      output: {
        prefix: 'rollback', formats: ['interactive_svg'], overwrite: true,
        interactiveMetadataPolicy: 'auto'
      }
    },
    resources: {
      'record-1-genbank': {
        kind: 'genbank', name: 'rollback.gb', type: 'text/plain',
        size: Buffer.byteLength(recordText), lastModified: 0,
        encoding: 'base64', data: Buffer.from(recordText).toString('base64')
      }
    }
  };

  await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    const { state } = await import('./js/state.js');
    app.selectDrawing('circular');
    app.sessionTitle = 'keep-after-rollback';
    app.form.legend = 'left';
    app.adv.comparison_height = 37;
    // The commit's first applied-palette write throws once (a Load commits new
    // drawing states, so the shown drawing's own refs are not written), then the ref behaves normally again.
    const accessor = Object.getOwnPropertyDescriptor(Object.getPrototypeOf(state.appliedPaletteName), 'value');
    Object.defineProperty(state.appliedPaletteName, 'value', {
      configurable: true,
      get() { return accessor.get.call(this); },
      set() {
        delete state.appliedPaletteName.value;
        throw new Error('Injected session commit failure');
      }
    });
  });
  const dialogs = [];
  page.on('dialog', async (dialog) => {
    dialogs.push(dialog.message());
    await dialog.accept();
  });
  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles({
    name: 'rollback.gbdraw-session.json',
    mimeType: 'application/json',
    buffer: Buffer.from(JSON.stringify(session))
  });
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.sessionImportPending)).toBe(false);
  await expect(page.getByRole('alert', { name: 'Session not loaded' })).toBeVisible();
  expect(await page.evaluate(() => window.__GBDRAW_APP__.errorLog)).toMatchObject({
    code: 'UNKNOWN', operation: 'session-load', stage: 'request-validation'
  });
  await expect(page.getByRole('alert', { name: 'Session not loaded' })).not.toContainText('Injected session commit failure');
  expect(dialogs).toEqual([]);
  await expect(page.locator('[data-app-notice]', { hasText: 'Session loaded' })).toHaveCount(0);
  expect(await page.evaluate(() => ({
    mode: window.__GBDRAW_APP__.mode,
    title: window.__GBDRAW_APP__.sessionTitle,
    legend: window.__GBDRAW_APP__.form.legend,
    comparisonHeight: window.__GBDRAW_APP__.adv.comparison_height
  }))).toEqual({
    mode: 'circular',
    title: 'keep-after-rollback',
    legend: 'left',
    comparisonHeight: 37
  });
});

test('HmmtDNA middle overlap layout keeps feature, GC, and skew bands disjoint', async ({ page }) => {
  test.setTimeout(240000);
  const genbank = readFileSync(hmmtDnaPath, 'utf8');

  await openApp(page, { waitForPalette: false });
  await showDrawing(page, { kind: 'linear' });
  await page.evaluate((genbankText) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearInputType('gb');
    app.setLinearSeqPrimaryFile(0, 'gb', new File([genbankText], 'HmmtDNA.gbk', {
      type: 'text/plain', lastModified: 1
    }));
    Object.assign(app.form, {
      linear_track_layout: 'middle',
      separate_strands: true,
      show_gc: true,
      show_skew: true,
      show_depth: false,
      show_labels_linear: 'none',
      legend: 'none'
    });
    app.adv.resolve_overlaps = true;
    app.setLinearTrackSlotsEnabled(false);
  }, genbank);

  const generated = await runDiagramWithDiagnostics(page);
  expect(generated).toEqual({
    result: { status: 'ok' },
    errorSummary: '',
    errorDetails: []
  });
  await page.waitForFunction(() => {
    const feature = document.querySelector(
      '[data-gbdraw-feature-id][data-gbdraw-record-id="NC_012920.1"]'
    );
    const svg = feature?.ownerSVGElement;
    return Boolean(svg?.querySelector('[data-gbdraw-slot-renderer="dinucleotide_content"]')
      && svg?.querySelector('[data-gbdraw-slot-renderer="dinucleotide_skew"]'));
  });

  const geometry = await page.evaluate(() => {
    const featureSelector = '[data-gbdraw-feature-id][data-gbdraw-record-id="NC_012920.1"]';
    const feature = document.querySelector(featureSelector);
    const svg = feature?.ownerSVGElement;
    if (!svg) throw new Error('Live HmmtDNA SVG was not found.');
    const features = Array.from(svg.querySelectorAll(featureSelector));
    // The one GC content and the one GC skew slot group of the record, found by their slot tags.
    const gcGroups = Array.from(svg.querySelectorAll('[data-gbdraw-slot-renderer="dinucleotide_content"]'));
    const skewGroups = Array.from(svg.querySelectorAll('[data-gbdraw-slot-renderer="dinucleotide_skew"]'));
    if (features.length === 0 || gcGroups.length !== 1 || skewGroups.length !== 1) {
      throw new Error('Expected live feature geometry and one GC content and one GC skew group.');
    }
    const [gc] = gcGroups;
    const [skew] = skewGroups;

    const clientBand = (elements) => {
      const rects = elements.map((element) => element.getBoundingClientRect());
      return {
        top: Math.min(...rects.map((rect) => rect.top)),
        bottom: Math.max(...rects.map((rect) => rect.bottom))
      };
    };
    const bboxBand = (elements) => {
      let top = Number.POSITIVE_INFINITY;
      let bottom = Number.NEGATIVE_INFINITY;
      elements.forEach((element) => {
        const box = element.getBBox();
        const matrix = element.getCTM();
        if (!matrix) throw new Error(`Missing SVG transform for ${element.id || element.tagName}.`);
        [
          [box.x, box.y],
          [box.x + box.width, box.y],
          [box.x, box.y + box.height],
          [box.x + box.width, box.y + box.height]
        ].forEach(([x, y]) => {
          const point = new DOMPoint(x, y).matrixTransform(matrix);
          top = Math.min(top, point.y);
          bottom = Math.max(bottom, point.y);
        });
      });
      return { top, bottom };
    };
    const args = Array.isArray(window.__GBDRAW_APP__.lastRunInfo?.invocation?.args)
      ? window.__GBDRAW_APP__.lastRunInfo.invocation.args
      : [];
    return {
      client: {
        features: clientBand(features),
        gc: clientBand([gc]),
        skew: clientBand([skew])
      },
      bbox: {
        features: bboxBand(features),
        gc: bboxBand([gc]),
        skew: bboxBand([skew])
      },
      args,
      settings: {
        separateStrands: window.__GBDRAW_APP__.form.separate_strands,
        resolveOverlaps: window.__GBDRAW_APP__.adv.resolve_overlaps,
        showGc: window.__GBDRAW_APP__.form.show_gc,
        showSkew: window.__GBDRAW_APP__.form.show_skew
      },
      reproducibilityLevel: window.__GBDRAW_APP__.lastRunInfo?.reproducibility?.level,
      exactReplayCommand: window.__GBDRAW_APP__.lastRunInfo?.exactReplay?.command || ''
    };
  });

  expect(geometry.settings).toEqual({
    separateStrands: true,
    resolveOverlaps: true,
    showGc: true,
    showSkew: true
  });
  expect(geometry.args).toContain('--gbk');
  expect(geometry.args).toContain('HmmtDNA.gbk');
  expect(geometry.args).toContain('--separate_strands');
  expect(geometry.args).toContain('--resolve_overlaps');
  expect(geometry.exactReplayCommand).toBe('gbdraw linear --session out.gbdraw');
  expect(geometry.reproducibilityLevel).toBe('exact-uploaded-files');
  await page.evaluate(() => { window.__GBDRAW_APP__.resultPanelTab = 'run-info'; });
  await expect(page.locator('.run-info-panel').getByText('Source recipe', { exact: true })).toBeVisible();
  await expect(page.locator('.run-info-panel').getByText('Exact replay', { exact: true })).toBeVisible();
  await expect(
    page.locator('.run-info-panel').getByText('Reproducibility files', { exact: true })
  ).toBeVisible();
  // The tab shows no download description and no note a reader does not act on (ui-copy-diet 2026-11-02);
  // the Run info keeps them.
  await expect(page.locator('.run-info-panel')).not.toContainText(
    'The Source recipe uses only the original source files.'
  );
  await expect(page.locator('.run-info-panel')).not.toContainText('Exact replay file:');
  await expect(page.locator('.run-info-panel')).not.toContainText('Source recipe helper file');
  const sourceCopy = page.locator('.run-info-panel').getByTitle('Copy command');
  const replayCopy = page.locator('.run-info-panel').getByTitle('Copy exact replay command');
  await sourceCopy.click();
  await expect(sourceCopy).toContainText('Copied');
  await replayCopy.click();
  await expect(replayCopy).toContainText('Copied');
  const expectedReproducibilityFiles = await page.evaluate(() => (
    window.__GBDRAW_APP__.lastRunInfo.helperFiles.map(({ name }) => name).sort()
  ));
  const reproducibilityDownload = page.waitForEvent('download', { timeout: 60000 });
  await page.locator('.run-info-panel').getByRole('button', {
    name: 'Download reproducibility files'
  }).click();
  const downloadedBundle = await reproducibilityDownload;
  const downloadedBundlePath = await downloadedBundle.path();
  expect(downloadedBundlePath).toBeTruthy();
  expect(storedZipEntryNames(downloadedBundlePath).sort()).toEqual(expectedReproducibilityFiles);

  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    app.lastRunInfo = {
      ...app.lastRunInfo,
      sourceRecipe: {
        ...app.lastRunInfo.sourceRecipe,
        helperFiles: [{ name: 'browser-comparison.tsv' }]
      },
      downloadBundle: {
        ...app.lastRunInfo.downloadBundle,
        description:
          'Source recipe helper file: browser-comparison.tsv. Exact replay file: out.gbdraw-session.json.',
        descriptionParts: [
          {
            text: 'Source recipe helper file: {files}.',
            params: { files: { text: 'browser-comparison.tsv', verbatim: true } }
          },
          {
            text: 'Exact replay file: {files}.',
            params: { files: { text: 'out.gbdraw-session.json', verbatim: true } }
          }
        ]
      }
    };
  });
  await expect(page.locator('.run-info-panel')).not.toContainText(
    'Source recipe helper file: browser-comparison.tsv.'
  );

  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    app.lastRunInfo = {
      ...app.lastRunInfo,
      command: '',
      sourceRecipe: {
        ...app.lastRunInfo.sourceRecipe,
        available: false,
        command: '',
        commandArgs: [],
        invocation: null,
        helperFiles: [],
        unavailableReason:
          'Source recipe unavailable: multiple uploaded inputs use the visible filename "genome.gbk".',
        unavailableReasonParts: [{
          text: 'Source recipe unavailable: {reason}',
          params: {
            reason: {
              text: 'multiple uploaded inputs use the visible filename "{name}".',
              params: { name: 'genome.gbk' }
            }
          }
        }]
      },
      downloadBundle: {
        ...app.lastRunInfo.downloadBundle,
        description: 'The Source recipe is unavailable. Exact replay file: out.gbdraw-session.json.',
        descriptionParts: [
          { text: 'The Source recipe is unavailable.' },
          {
            text: 'Exact replay file: {files}.',
            params: { files: { text: 'out.gbdraw-session.json', verbatim: true } }
          }
        ]
      }
    };
  });
  // Without a Source recipe the tab has no Source recipe section; in its place it shows why, as one muted line
  // in the UI language (the Owner's choice of 2026-11-19, which replaces ui-copy-diet rows 91 and 93 for this line).
  const unavailableLine = page.locator('.run-info-panel [data-run-info-source-recipe-unavailable]');
  await expect(unavailableLine).toHaveText(
    'Source recipe unavailable: multiple uploaded inputs use the visible filename "genome.gbk".'
  );
  await expect(page.locator('.run-info-panel').getByText('Source recipe', { exact: true })).toHaveCount(0);
  await expect(page.locator('.run-info-panel').getByTitle('Copy command')).toHaveCount(0);
  await expect(page.locator('.run-info-panel').getByTitle('Copy exact replay command')).toBeVisible();
  const ja = await catalogOf('ja');
  await page.locator('header select[data-ui-language]').selectOption('ja');
  await expect.poll(() => page.evaluate(() => document.documentElement.lang)).toBe('ja');
  await expect(unavailableLine).toHaveText(ja['Source recipe unavailable: {reason}'].replace(
    '{reason}', ja['multiple uploaded inputs use the visible filename "{name}".'].replace('{name}', 'genome.gbk')
  ));
  for (const bands of [geometry.client, geometry.bbox]) {
    for (const band of Object.values(bands)) {
      expect(Number.isFinite(band.top)).toBe(true);
      expect(Number.isFinite(band.bottom)).toBe(true);
      expect(band.bottom).toBeGreaterThan(band.top);
    }
    expect(bands.features.bottom).toBeLessThanOrEqual(bands.gc.top + 0.5);
    expect(bands.gc.bottom).toBeLessThanOrEqual(bands.skew.top + 0.5);
  }
});

test('Linear sparse diagonal depth generates and survives a session round trip', async ({ page }) => {
  test.setTimeout(240000);
  const genbankA = readFileSync(sparseGenbankAPath, 'utf8');
  const genbankB = readFileSync(sparseGenbankBPath, 'utf8');
  const makeDepthTsv = (recordId, length, depth) => [
    'reference_name\tposition\tdepth',
    ...Array.from(
      { length: Math.ceil(length / 1000) },
      (_, index) => `${recordId}\t${Math.min(length, index * 1000 + 1)}\t${depth + (index % 3)}`
    ),
    `${recordId}\t${length}\t${depth}`
  ].join('\n');
  const depthA = makeDepthTsv('BGC0000711', 30837, 10);
  const depthB = makeDepthTsv('BGC0000713', 31892, 50);

  await openApp(page, { waitForPalette: false });

  const linearId = await showDrawing(page, { kind: 'linear' });
  await page.evaluate(({ genbankAText, genbankBText, depthAText, depthBText }) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearInputType('gb');
    app.addLinearSeq();
    app.setLinearSeqPrimaryFile(0, 'gb', new File([genbankAText], 'BGC0000711.gbk', {
      type: 'text/plain', lastModified: 1
    }));
    app.setLinearSeqPrimaryFile(1, 'gb', new File([genbankBText], 'BGC0000713.gbk', {
      type: 'text/plain', lastModified: 2
    }));
    app.setLinearDepthFile(app.linearSeqs[0], 0, new File([depthAText], 'sample-a.tsv', {
      type: 'text/tab-separated-values', lastModified: 3
    }));
    app.addLinearDepthTrack();
    app.setLinearDepthFile(app.linearSeqs[1], 1, new File([depthBText], 'sample-b.tsv', {
      type: 'text/tab-separated-values', lastModified: 4
    }));
    Object.assign(app.adv.depth_tracks[0], {
      label: 'Sample A', color: '#112233', height: 12
    });
    Object.assign(app.adv.depth_tracks[1], {
      label: 'Sample B', color: '#445566', height: 18
    });
    app.form.show_gc = false;
    app.form.show_skew = false;
    app.form.legend = 'none';
    app.setLinearTrackSlotsEnabled(true);
    app.adv.linear_track_slots.splice(
      0,
      app.adv.linear_track_slots.length,
      {
        id: 'depth_a', renderer: 'depth', enabled: true, side: 'above', height: '12px',
        params: { track_index: 0, legend_label: 'Sample A' }
      },
      {
        id: 'depth_b', renderer: 'depth', enabled: true, side: 'above', height: '18px',
        params: { track_index: 1, legend_label: 'Sample B' }
      },
      { id: 'features', renderer: 'features', enabled: true, side: 'below', params: {} }
    );
    app.adv.linear_track_slots_axis_index = 2;
    app.sessionTitle = 'sparse-depth-e2e';
  }, {
    genbankAText: genbankA,
    genbankBText: genbankB,
    depthAText: depthA,
    depthBText: depthB
  });

  const firstRun = await runDiagramWithDiagnostics(page);
  expect(firstRun).toEqual({
    result: { status: 'ok' },
    errorSummary: '',
    errorDetails: []
  });
  const firstResult = await inspectSparseDepthResult(page);
  expect(firstResult.resultCount).toBe(1);
  expect(firstResult.groups).toEqual({
    depthARecord1: true,
    depthARecord1Axis: true,
    depthARecord2: false,
    depthBRecord1: false,
    depthBRecord2: true,
    depthBRecord2Axis: true
  });
  expect(firstResult.depthAFills).toContain('#112233');
  expect(firstResult.depthBFills).toContain('#445566');
  expect(firstResult.depthArgs).toEqual([
    ['sample-a.tsv', ''],
    ['', 'sample-b.tsv']
  ]);
  const firstRecipe = await page.evaluate(() => ({
    available: window.__GBDRAW_APP__.lastRunInfo?.sourceRecipe?.available,
    args: window.__GBDRAW_APP__.lastRunInfo?.sourceRecipe?.invocation?.args || [],
    exactReplay: window.__GBDRAW_APP__.lastRunInfo?.exactReplay?.command || ''
  }));
  expect(firstRecipe.available).toBe(true);
  expect(firstRecipe.args).toContain('BGC0000711.gbk');
  expect(firstRecipe.args).toContain('BGC0000713.gbk');
  expect(firstRecipe.exactReplay).toContain('--session');

  const downloadPromise = page.waitForEvent('download', { timeout: 60000 });
  await evaluateWithRetainedPromise(page, async () => window.__GBDRAW_APP__.saveSessionWithTitle());
  const download = await downloadPromise;
  const savedSessionPath = await download.path();
  expect(savedSessionPath).toBeTruthy();
  const savedSession = await readSessionFile(savedSessionPath);
  expect(savedDrawing(savedSession, linearId).webFiles.bindings.linearSeqs[0].depth[0].name).toBe('sample-a.tsv');
  expect(savedDrawing(savedSession, linearId).webFiles.bindings.linearSeqs[1].depth[1].name).toBe('sample-b.tsv');

  await page.reload({ waitUntil: 'domcontentloaded' });
  await waitForAppShell(page, { waitForPalette: false });
  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(savedSessionPath);
  await expectSessionLoadedWithoutWarnings(page);
  await page.waitForFunction(() => {
    const app = window.__GBDRAW_APP__;
    return app.mode === 'linear' &&
      app.linearSeqs?.length === 2 &&
      app.adv?.linear_track_slots_axis_index === 2;
  }, null, { timeout: 120000 });

  const restoredState = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    return {
      sparseRows: app.linearSeqs.map((seq) => seq.depth.map(Boolean)),
      depthNames: app.linearSeqs.map((seq) => seq.depth.map((file) => file?.name || '')),
      labels: app.adv.depth_tracks.map((track) => track.label),
      colors: app.adv.depth_tracks.map((track) => track.color.toLowerCase()),
      slotIds: app.adv.linear_track_slots.map((slot) => slot.id),
      slotIndexes: app.adv.linear_track_slots
        .filter((slot) => slot.renderer === 'depth')
        .map((slot) => slot.params.track_index),
      axisIndex: app.adv.linear_track_slots_axis_index
    };
  });
  expect(restoredState).toEqual({
    sparseRows: [[true, false], [false, true]],
    depthNames: [['sample-a.tsv', ''], ['', 'sample-b.tsv']],
    labels: ['Sample A', 'Sample B'],
    colors: ['#112233', '#445566'],
    slotIds: ['depth_a', 'depth_b', 'features'],
    slotIndexes: [0, 1],
    axisIndex: 2
  });

  const secondRun = await runDiagramWithDiagnostics(page);
  expect(secondRun).toEqual({
    result: { status: 'ok' },
    errorSummary: '',
    errorDetails: []
  });
  const secondResult = await inspectSparseDepthResult(page);
  expect(secondResult.groups).toEqual(firstResult.groups);
  expect(secondResult.depthAFills).toContain('#112233');
  expect(secondResult.depthBFills).toContain('#445566');
  expect(secondResult.depthArgs).toEqual(firstResult.depthArgs);
  const secondRecipe = await page.evaluate(() => ({
    available: window.__GBDRAW_APP__.lastRunInfo?.sourceRecipe?.available,
    args: window.__GBDRAW_APP__.lastRunInfo?.sourceRecipe?.invocation?.args || [],
    exactReplay: window.__GBDRAW_APP__.lastRunInfo?.exactReplay?.command || ''
  }));
  expect(secondRecipe).toEqual(firstRecipe);
});

test('Circular sparse diagonal depth survives a session round trip and track removal', async ({ page }) => {
  test.setTimeout(240000);
  const genbankA = readFileSync(sparseGenbankAPath, 'utf8');
  const genbankB = readFileSync(sparseGenbankBPath, 'utf8');
  const makeDepthTsv = (recordId, length, depth) => [
    'reference_name\tposition\tdepth',
    ...Array.from(
      { length: Math.ceil(length / 1000) },
      (_, index) => `${recordId}\t${Math.min(length, index * 1000 + 1)}\t${depth + (index % 3)}`
    ),
    `${recordId}\t${length}\t${depth}`
  ].join('\n');
  const depthA = makeDepthTsv('BGC0000708', 40579, 10);
  const depthB = makeDepthTsv('BGC0000709', 50466, 50);

  await openApp(page, { waitForPalette: false });
  await page.evaluate(async ({ genbankAText, genbankBText, depthAText, depthBText }) => {
    const bound = (await import('./js/services/drawing/inputs.js')).registerInputFileTree.bind(null, (await import('./js/state.js')).state.inputFiles);
    const app = window.__GBDRAW_APP__;
    app.selectDrawing('circular');
    app.setCircularInputType('gb');
    const combinedFile = new File([`${genbankAText}\n${genbankBText}`], 'combined.gbk', {
      type: 'text/plain', lastModified: 1
    });
    const originalArrayBuffer = combinedFile.arrayBuffer.bind(combinedFile);
    let primaryReadCount = 0;
    Object.defineProperty(combinedFile, 'arrayBuffer', {
      value: () => {
        primaryReadCount += 1;
        return originalArrayBuffer();
      }
    });
    window.__GBDRAW_PRIMARY_READ_COUNT__ = () => primaryReadCount;
    await (async (file) => { const inputs = await import('./js/services/drawing/inputs.js'); const { state: cardState } = await import('./js/state.js'); const slice = cardState.activeDrawing().slices.inputs; const card = inputs.createCircularSource(); inputs.addCircularSource(slice, card); inputs.bindCircularSourceFile(cardState.inputFiles, slice, card.uid, 'gb', file); })(combinedFile);
    app.files.c_depth = bound([
      [new File([depthAText], 'sample-a.tsv', {
        type: 'text/tab-separated-values', lastModified: 2
      }), null],
      [null, new File([depthBText], 'sample-b.tsv', {
        type: 'text/tab-separated-values', lastModified: 3
      })]
    ]);
    Object.assign(app.form, {
      multi_record_canvas: true,
      show_depth: true,
      suppress_gc: true,
      suppress_skew: true,
      labels_mode: 'none',
      legend: 'none'
    });
    app.adv.depth_tracks.splice(
      0,
      app.adv.depth_tracks.length,
      { label: 'Sample A', color: '#112233', large_tick_interval: null, small_tick_interval: null, tick_font_size: null },
      { label: 'Sample B', color: '#445566', large_tick_interval: null, small_tick_interval: null, tick_font_size: null }
    );
    app.resetCircularTrackSlotsFromSimpleControls();
    app.setCircularTrackSlotsEnabled(true);
    app.sessionTitle = 'circular-sparse-depth-e2e';
  }, {
    genbankAText: genbankA,
    genbankBText: genbankB,
    depthAText: depthA,
    depthBText: depthB
  });

  const firstRun = await runDiagramWithDiagnostics(page);
  expect(firstRun).toEqual({
    result: { status: 'ok' },
    errorSummary: '',
    errorDetails: []
  });
  await page.waitForFunction(() => window.__GBDRAW_APP__?.circularRecordList?.length === 2, null, {
    timeout: 120000
  });
  expect(await page.evaluate(() => window.__GBDRAW_PRIMARY_READ_COUNT__())).toBe(1);
  const firstResult = await inspectCircularSparseDepthResult(page);
  expect(firstResult.groups).toEqual({
    depthARecord1: true,
    depthARecord1Axis: true,
    depthARecord2: false,
    depthBRecord1: false,
    depthBRecord2: true,
    depthBRecord2Axis: true
  });
  expect(firstResult.depthAFills).toContain('#112233');
  expect(firstResult.depthBFills).toContain('#445566');
  expect(firstResult.depthArgs).toEqual([
    ['sample-a.tsv', ''],
    ['', 'sample-b.tsv']
  ]);

  const downloadPromise = page.waitForEvent('download', { timeout: 60000 });
  await evaluateWithRetainedPromise(page, async () => window.__GBDRAW_APP__.saveSessionWithTitle());
  const download = await downloadPromise;
  const savedSessionPath = await download.path();
  expect(savedSessionPath).toBeTruthy();

  await page.reload({ waitUntil: 'domcontentloaded' });
  await waitForAppShell(page, { waitForPalette: false });
  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(savedSessionPath);
  await expectSessionLoadedWithoutWarnings(page);
  await page.waitForFunction(() => {
    const app = window.__GBDRAW_APP__;
    return app.mode === 'circular' &&
      Array.isArray(app.files?.c_depth) &&
      app.files.c_depth.length === 2;
  }, null, { timeout: 120000 });
  expect(await page.evaluate(() => window.__GBDRAW_APP__.circularRecordList?.length)).toBe(0);

  const restoredState = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    return {
      sparseRows: app.files.c_depth.map((row) => row.map(Boolean)),
      labels: app.adv.depth_tracks.map((track) => track.label),
      colors: app.adv.depth_tracks.map((track) => track.color.toLowerCase())
    };
  });
  expect(restoredState).toEqual({
    sparseRows: [[true, false], [false, true]],
    labels: ['Sample A', 'Sample B'],
    colors: ['#112233', '#445566']
  });

  const secondRun = await runDiagramWithDiagnostics(page);
  expect(secondRun).toEqual({
    result: { status: 'ok' },
    errorSummary: '',
    errorDetails: []
  });
  await page.waitForFunction(() => window.__GBDRAW_APP__?.circularRecordList?.length === 2);
  const secondResult = await inspectCircularSparseDepthResult(page);
  expect(secondResult.groups).toEqual(firstResult.groups);
  expect(secondResult.depthAFills).toContain('#112233');
  expect(secondResult.depthBFills).toContain('#445566');
  expect(secondResult.depthArgs).toEqual(firstResult.depthArgs);

  await page.evaluate(() => window.__GBDRAW_APP__.removeCircularDepthTrack(1));
  await page.waitForFunction(() => {
    const app = window.__GBDRAW_APP__;
    const remainingFiles = app.files.c_depth.flat().filter(Boolean);
    return remainingFiles.length === 1 &&
      app.adv.circular_track_slots
        .filter((slot) => slot?.renderer === 'depth' && slot.enabled !== false)
        .every((slot) => Number(slot.params?.track_index) < 1);
  });

  const afterRemoval = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    return {
      names: app.files.c_depth.flat().filter(Boolean).map((file) => file.name),
      labels: app.adv.depth_tracks.map((track) => track?.label || ''),
      slots: app.adv.circular_track_slots
        .filter((slot) => slot?.renderer === 'depth')
        .map((slot) => ({
          id: slot.id,
          enabled: slot.enabled !== false,
          trackIndex: slot.params?.track_index,
          legendLabel: slot.params?.legend_label
        }))
    };
  });

  expect(afterRemoval.names).toEqual(['sample-a.tsv']);
  expect(afterRemoval.labels).toEqual(['Sample A']);
  expect(afterRemoval.slots.filter((slot) => slot.enabled).map((slot) => slot.trackIndex)).toEqual([0]);
  expect(afterRemoval.slots.some((slot) => Number(slot.trackIndex) >= 1)).toBe(false);
  expect(afterRemoval.slots.filter((slot) => slot.enabled).map((slot) => slot.legendLabel)).toEqual([
    'Sample A'
  ]);
});

// The Web app's Python is 32-bit (Pyodide), where an index array of int64
// raises; a bedGraph failed every Generate there and nowhere else (OV-3741).
test('a bedGraph and a two-column Depth file draw as the per-base file of the same values', async ({ page }) => {
  test.setTimeout(240000);
  const genbank = readFileSync(sparseGenbankAPath, 'utf8');
  const length = 40579;
  const runs = [];
  for (let start = 0, index = 0; start < length; index += 1) {
    const end = Math.min(length, start + 1 + ((index * 37) % 400));
    runs.push([start, end, (index * 13) % 90]);
    start = end;
  }
  const perBase = runs.flatMap(([start, end, value]) => Array.from(
    { length: end - start }, (_, offset) => `BGC0000708\t${start + offset + 1}\t${value}`
  ));
  const forms = {
    perBase: perBase.join('\n'),
    bedGraph: ['track type=bedGraph', ...runs.map(([start, end, value]) => `BGC0000708\t${start}\t${end}\t${value}`)].join('\n'),
    twoColumns: perBase.map((line) => line.slice(line.indexOf('\t') + 1)).join('\n')
  };

  await openApp(page, { waitForPalette: false });
  const depthGroups = await evaluateWithRetainedPromise(page, async ({ genbankText, texts }) => {
    const app = window.__GBDRAW_APP__;
    const bound = (await import('./js/services/drawing/inputs.js')).registerInputFileTree.bind(null, (await import('./js/state.js')).state.inputFiles);
    app.selectDrawing('circular');
    app.setCircularInputType('gb');
    await (async (file) => { const inputs = await import('./js/services/drawing/inputs.js'); const { state: cardState } = await import('./js/state.js'); const slice = cardState.activeDrawing().slices.inputs; const card = inputs.createCircularSource(); inputs.addCircularSource(slice, card); inputs.bindCircularSourceFile(cardState.inputFiles, slice, card.uid, 'gb', file); })(new File([genbankText], 'BGC0000708.gbk', { type: 'text/plain', lastModified: 1 }));
    Object.assign(app.form, { show_depth: true, labels_mode: 'none', legend: 'none' });
    const drawn = {};
    for (const [form, text] of Object.entries(texts)) {
      // One name for every form: the reader tells them apart by their columns.
      app.files.c_depth = bound([new File([text], 'coverage.txt', { type: 'text/plain', lastModified: 2 })]);
      const result = await app.runAnalysis();
      const svg = new DOMParser().parseFromString(app.currentResults()[0]?.content || '', 'image/svg+xml');
      const group = svg.querySelector('g[data-gbdraw-slot-renderer="depth"]');
      drawn[form] = { status: result?.status, error: app.errorLog ? String(app.errorLog.summary || '') : null, group: group ? group.outerHTML : '' };
    }
    return drawn;
  }, { genbankText: genbank, texts: forms });

  for (const drawn of Object.values(depthGroups)) {
    expect(drawn.error).toBeNull();
    expect(drawn.status).toBe('ok');
  }
  expect(depthGroups.perBase.group).toContain('<path');
  expect(depthGroups.bedGraph.group).toBe(depthGroups.perBase.group);
  expect(depthGroups.twoColumns.group).toBe(depthGroups.perBase.group);
});

// Numeric series settings: a series' Format, Style, Negative color, Baseline,
// Max and Unit, set in its controls, reach Python in the request (a staged file
// has no name to tell its format by). The file is a samtools depth file of two
// signed samples without a header: Auto reads its four columns as bedGraph and
// refuses it, so the Format reaches the reader or nothing draws (review r1 I1).
// The global Depth Min is negative (review r1 H1) and the series' Max is Auto
// (its own top, above the global Depth Max; review r1 M2). The Source recipe of
// that Generate gives them as CLI flags and the CLI draws the Result; the CLI's
// own flags write the same request fields. Save then Load keeps every setting
// and draws the same series.
test('a signed samtools depth file set as a line with a negative color, a baseline, its own Max and no unit draws as the CLI draws it', async ({ page }, testInfo) => {
  test.setTimeout(600000);
  const genbank = readFileSync(sparseGenbankAPath, 'utf8');
  const rows = [];
  for (let start = 0, index = 0; start < 40579; index += 1) {
    const end = Math.min(40579, start + 1 + ((index * 37) % 400));
    const value = (((index * 13) % 90) - 45) / 10;
    for (let position = start + 1; position <= end; position += 1) rows.push(`BGC0000708\t${position}\t${value}\t99`);
    start = end;
  }
  const samples = `${rows.join('\n')}\n`;
  const directory = testInfo.outputPath('numeric-series');
  mkdirSync(directory, { recursive: true });
  const inputs = [join(directory, 'BGC0000708.gbk'), join(directory, 'samples.depth.tsv')];
  writeFileSync(inputs[0], genbank);
  writeFileSync(inputs[1], samples);
  const replayEnv = { ...process.env };
  delete replayEnv.PYTHONPATH;
  delete replayEnv.PYTHONHOME;
  const settingsOf = (track) => Object.fromEntries(['format', 'agg', 'style', 'negativeColor', 'baseline', 'minValue', 'maxValue', 'unit']
    .filter((key) => Object.hasOwn(track, key)).map((key) => [key, track[key]]));
  const expectedSettings = { format: 'samtools', style: 'line', negativeColor: '#d62728', baseline: 0.5, maxValue: 'auto', unit: '' };
  const cli = spawnSync(process.env.GBDRAW_PYTHON || 'python', [
    '-m', 'gbdraw.cli', 'circular', '--gbk', 'BGC0000708.gbk', '--depth_track', 'samples.depth.tsv',
    '--depth_track_format', 'samtools', '--depth_track_style', 'line', '--depth_track_negative_color', '#d62728',
    '--depth_track_baseline', '0.5', '--depth_track_max', 'auto', '--depth_track_unit', '', '--depth_min', '-3',
    '--depth_max', '2', '-f', 'svg', '-o', 'cli', '--save_session'
  ], { cwd: directory, encoding: 'utf8', env: { ...process.env, PYTHONPATH: repoRoot } });
  expect(cli.status, cli.stderr).toBe(0);
  const cliRequest = (await readSessionFile(join(directory, 'cli.gbdraw'))).drawings[0].renderRequest;
  expect(settingsOf(cliRequest.diagramOptions.depthTracks[0])).toEqual(expectedSettings);

  await openApp(page, { waitForPalette: false });
  await evaluateWithRetainedPromise(page, async ({ genbankText, signalText }) => {
    const app = window.__GBDRAW_APP__;
    app.selectDrawing('circular');
    app.setCircularInputType('gb');
    await (async (file) => { const inputs = await import('./js/services/drawing/inputs.js'); const { state: cardState } = await import('./js/state.js'); const slice = cardState.activeDrawing().slices.inputs; const card = inputs.createCircularSource(); inputs.addCircularSource(slice, card); inputs.bindCircularSourceFile(cardState.inputFiles, slice, card.uid, 'gb', file); })(new File([genbankText], 'BGC0000708.gbk', { type: 'text/plain', lastModified: 1 }));
    app.setCircularDepthFile(0, new File([signalText], 'samples.depth.tsv', { type: 'text/plain', lastModified: 2 }));
    await window.Vue.nextTick();
  }, { genbankText: genbank, signalText: samples });
  const control = async (name) => reveal(page.getByLabel(name, { exact: true }));
  await (await control('Depth format')).selectOption('samtools');
  const generated = async (name) => {
    await generateAndWaitForResult(page);
    const result = await page.evaluate(() => {
      const app = window.__GBDRAW_APP__;
      const source = app.lastRunInfo?.sourceRecipe || {};
      const svg = app.currentResults()[0].content;
      return {
        svg,
        groups: [...new DOMParser().parseFromString(svg, 'image/svg+xml').querySelectorAll('g[data-gbdraw-slot-renderer="depth"]')].map((group) => group.outerHTML),
        recipe: { available: source.available, command: source.command || '', reason: source.unavailableReason || '' },
        draft: { ...app.adv.depth_tracks[0] }
      };
    });
    const file = join(directory, `${name}.gui.svg`);
    writeFileSync(file, result.svg);
    return { ...result, file };
  };
  const before = await generated('samtools');

  // The series' own controls and the global range, as a user sets them.
  await (await control('Depth style')).selectOption('line');
  await (await control('Depth baseline')).selectOption('value');
  const baselineValue = await control('Depth baseline value');
  await expect(baselineValue).toHaveValue('0');
  await baselineValue.fill('0.5');
  await baselineValue.press('Enter');
  await (await control('Depth negative color')).fill('#d62728');
  const unit = await control('Depth unit');
  await expect(unit).toHaveValue('x');
  await unit.fill('');
  await unit.press('Enter');
  await expect(page.getByRole('button', { name: 'Use the series color below the Depth baseline', exact: true })).toBeEnabled();
  const seriesMax = await control('Depth series max');
  await expect(seriesMax).toHaveValue('shared');
  await seriesMax.selectOption('auto');
  for (const [name, value] of [['Depth Min', '-3'], ['Depth Max', '2']]) {
    const field = await reveal(page.getByRole('spinbutton', { name, exact: true }));
    await field.fill(value);
    await field.press('Enter');
  }

  const web = await generated('settings');
  expect(web.draft).toMatchObject({ format: 'samtools', style: 'line', negative_color: '#d62728', baseline: 0.5, max_value: 'auto', unit: '' });
  expect(web.groups).toHaveLength(1);
  expect(web.groups[0]).toContain('#d62728');
  expect(web.recipe.available, web.recipe.reason).toBe(true);
  for (const flag of ['--depth_track_format samtools', '--depth_track_style line', "--depth_track_negative_color '#d62728'",
    '--depth_track_baseline 0.5', '--depth_track_max auto', "--depth_track_unit ''", '--depth_min -3', '--depth_max 2']) {
    expect(web.recipe.command).toContain(flag);
  }
  const replay = spawnSync(process.env.GBDRAW_PYTHON || 'python', [
    join(repoRoot, 'tests/web/helpers/source-recipe-replay.py'), join(directory, 'replay'), web.recipe.command,
    web.file, before.file, '-', ...inputs
  ], { encoding: 'utf8', env: replayEnv });
  expect(replay.status, `${web.recipe.command}\n${replay.stdout}${replay.stderr}`).toBe(0);

  // Save, then Load in a fresh page: the request, the draft and the controls keep every setting, and Generate draws the same series.
  const downloadPromise = page.waitForEvent('download', { timeout: 60000 });
  await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    app.sessionTitle = 'numeric-series';
    await app.saveSessionWithTitle();
  });
  const savedSessionPath = await (await downloadPromise).path();
  const saved = await readSessionFile(savedSessionPath);
  expect(settingsOf(saved.drawings.find((drawing) => drawing.mode === 'circular').renderRequest.diagramOptions.depthTracks[0]))
    .toEqual(settingsOf(cliRequest.diagramOptions.depthTracks[0]));
  await page.reload({ waitUntil: 'domcontentloaded' });
  await waitForAppShell(page, { waitForPalette: false });
  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(savedSessionPath);
  await expectSessionLoadedWithoutWarnings(page);
  await showDrawing(page, { kind: 'circular' });
  await expect(await control('Depth format')).toHaveValue('samtools');
  await expect(await control('Depth style')).toHaveValue('line');
  await expect(await control('Depth series min')).toHaveValue('shared');
  await expect(await control('Depth series max')).toHaveValue('auto');
  await expect(await reveal(page.getByRole('spinbutton', { name: 'Depth Min', exact: true }))).toHaveValue('-3');
  await expect(await reveal(page.getByRole('spinbutton', { name: 'Depth Max', exact: true }))).toHaveValue('2');
  await expect(await control('Depth baseline')).toHaveValue('value');
  await expect(await control('Depth baseline value')).toHaveValue('0.5');
  await expect(await control('Depth negative color')).toHaveValue('#d62728');
  await expect(await control('Depth unit')).toHaveValue('');
  const reloaded = await generated('reloaded');
  expect(reloaded.draft).toMatchObject({ format: 'samtools', style: 'line', negative_color: '#d62728', baseline: 0.5, max_value: 'auto', unit: '' });
  expect(reloaded.groups).toEqual(web.groups);
});

// OV-3885, OV-3886 and the words of the series controls: at the desktop sidebar each
// Depth setting shows its words whole and on one line, inside its box.
test('the Depth settings show their words whole in both modes (OV-3885)', async ({ page }) => {
  test.setTimeout(300000);
  const genbank = readFileSync(sparseGenbankAPath, 'utf8');
  const bedGraph = 'BGC0000708\t0\t20000\t-1.5\nBGC0000708\t20000\t40579\t2\n';
  await openApp(page, { waitForPalette: false });
  // The lines of an element's text (a flex item has one client rect however
  // many lines its text takes, so count the line boxes of the text itself),
  // whether an ellipsis cuts it (its text is wider than the room inside its
  // padding; its scroll width leaves the end padding out, so it misses a text
  // that runs into that padding), and whether it or the help tip after it ends
  // past the bordered box that holds it.
  const cutByEllipsis = (element) => {
    const range = document.createRange();
    range.selectNodeContents(element);
    const style = getComputedStyle(element);
    const room = element.clientWidth - parseFloat(style.paddingLeft) - parseFloat(style.paddingRight);
    return range.getBoundingClientRect().width > room + 0.5;
  };
  await page.evaluate(`window.cutByEllipsis = ${cutByEllipsis.toString()};`);
  const shownWhole = (locator) => locator.evaluate((element) => {
    const range = document.createRange();
    range.selectNodeContents(element);
    const tops = new Set(Array.from(range.getClientRects(), (rect) => Math.round(rect.top)));
    const tip = element.closest('label')?.nextElementSibling;
    const right = Math.max(element.getBoundingClientRect().right, tip ? tip.getBoundingClientRect().right : 0);
    return {
      text: element.textContent.trim(),
      lines: tops.size,
      cut: window.cutByEllipsis(element),
      outside: right > element.parentElement.closest('.rounded').getBoundingClientRect().right + 0.5
    };
  });
  for (const mode of ['circular', 'linear']) {
    if (mode === 'circular') {
      await evaluateWithRetainedPromise(page, async ({ genbankText, signalText }) => {
        const app = window.__GBDRAW_APP__;
        app.selectDrawing('circular');
        app.setCircularInputType('gb');
        const inputs = await import('./js/services/drawing/inputs.js');
        const { state: cardState } = await import('./js/state.js');
        const slice = cardState.activeDrawing().slices.inputs;
        const card = inputs.createCircularSource();
        inputs.addCircularSource(slice, card);
        inputs.bindCircularSourceFile(cardState.inputFiles, slice, card.uid, 'gb', new File([genbankText], 'BGC0000708.gbk', { type: 'text/plain', lastModified: 1 }));
        app.setCircularDepthFile(0, new File([signalText], 'signal.bedgraph', { type: 'text/plain', lastModified: 2 }));
        await window.Vue.nextTick();
      }, { genbankText: genbank, signalText: bedGraph });
    } else {
      await showDrawing(page, { kind: 'linear' });
      await evaluateWithRetainedPromise(page, async ({ genbankText, signalText }) => {
        const app = window.__GBDRAW_APP__;
        app.setLinearSeqPrimaryFile(0, 'gb', new File([genbankText], 'BGC0000708.gbk', { type: 'text/plain', lastModified: 1 }));
        app.setLinearDepthFile(app.linearSeqs[0], 0, new File([signalText], 'signal.bedgraph', { type: 'text/plain', lastModified: 2 }));
        await window.Vue.nextTick();
      }, { genbankText: genbank, signalText: bedGraph });
    }
    const sharedAxis = await reveal(page.getByRole('checkbox', { name: 'Shared Y-axis', exact: true, includeHidden: true }));
    await expect(sharedAxis).toBeVisible();
    expect(await shownWhole(sharedAxis.locator('xpath=following-sibling::span[1]')), mode)
      .toEqual({ text: 'Shared Y-axis', lines: 1, cut: false, outside: false });
    // An empty field's automatic value is its hint (OV-4014), cut or not by textFit of app/field-hint.js.
    const depthMin = page.getByRole('spinbutton', { name: 'Depth Min', exact: true });
    expect(await depthMin.evaluate(async (field) => {
      const { textFit } = await import(new URL('js/app/field-hint.js', document.baseURI).href);
      return {
        text: field.placeholder,
        cut: textFit(field)?.cut,
        outside: field.getBoundingClientRect().right > field.parentElement.closest('.rounded').getBoundingClientRect().right + 0.5
      };
    }), mode).toEqual({ text: '0 or below (auto)', cut: false, outside: false });
    const negativeColor = await reveal(page.getByLabel('Depth negative color', { exact: true }));
    const negativeState = negativeColor.locator('xpath=following-sibling::span[1]');
    expect(await shownWhole(negativeState), mode).toEqual({ text: 'Default', lines: 1, cut: false, outside: false });
    await negativeColor.fill('#d62728');
    await expect(negativeState).toHaveText('Custom');
    expect(await shownWhole(negativeState), mode).toEqual({ text: 'Custom', lines: 1, cut: false, outside: false });
    // OV-3886: every auto text of the Depth settings box and of the series row shows whole, without an ellipsis.
    const autoTexts = await page.evaluate(async (shownMode) => {
      await document.fonts.ready;
      const { textFit } = await import(new URL('js/app/field-hint.js', document.baseURI).href);
      const box = document.querySelector(`input[type=checkbox][aria-describedby="help-${shownMode}-shared-y-axis"]`).closest('div.rounded');
      const series = document.querySelector(`select[aria-describedby^="help-${shownMode}-depth-format-"]`).closest('.rounded.border');
      return [box, series].flatMap((root) => Array.from(root.querySelectorAll('.auto-value-input:placeholder-shown'), (field) => ({
        field: field.getAttribute('aria-label'),
        text: field.placeholder,
        cut: textFit(field)?.cut
      })));
    }, mode);
    expect(autoTexts.filter((row) => row.cut), mode).toEqual([]);
    expect(autoTexts, mode).toEqual(expect.arrayContaining([
      { field: 'Depth Max', text: 'from data (auto)', cut: false },
      { field: 'Depth large tick', text: 'ends (auto)', cut: false },
      ...(mode === 'circular'
        ? [{ field: 'Depth Window', text: 'by length (auto)', cut: false }]
        : [{ field: 'Depth height', text: '10 px (auto)', cut: false }])
    ]));
  }
});

test('BGC session keeps restored feature metadata selectable in the preview', async ({ page }) => {
  page.on('dialog', (dialog) => dialog.accept());
  await openApp(page, { waitForPalette: false });
  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(bgcSessionPath);
  await waitForSessionLoadAtRest(page);

  const summary = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    const svg =
      document.querySelector('[data-gbdraw-feature-id]')?.ownerSVGElement ||
      document.querySelector('svg');
    const renderedIds = Array.from(
      svg?.querySelectorAll('[data-gbdraw-feature-id], path[id^="f"], polygon[id^="f"], rect[id^="f"]') || []
    )
      .map((el) => el.getAttribute('data-gbdraw-feature-id') || el.id || '')
      .filter(Boolean);
    const uniqueRenderedIds = Array.from(new Set(renderedIds));
    const featureIds = new Set(
      (Array.isArray(app.extractedFeatures) ? app.extractedFeatures : [])
        .map((feature) => String(feature?.svg_id || '').trim())
        .filter(Boolean)
    );
    return {
      extractedCount: Array.isArray(app.extractedFeatures) ? app.extractedFeatures.length : 0,
      uniqueRenderedCount: uniqueRenderedIds.length,
      matchedCount: uniqueRenderedIds.filter((id) => featureIds.has(id)).length
    };
  });

  expect(summary.extractedCount).toBeGreaterThan(0);
  expect(summary.uniqueRenderedCount).toBeGreaterThan(0);
  expect(summary.matchedCount).toBe(summary.uniqueRenderedCount);

  const target = await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    const svg =
      document.querySelector('[data-gbdraw-feature-id]')?.ownerSVGElement ||
      document.querySelector('svg');
    const features = Array.isArray(app.extractedFeatures) ? app.extractedFeatures : [];
    const targetFeature = features.find((feature) => String(feature?.orthogroupId || '').trim() === 'og_1');
    const targetFeatureId = String(targetFeature?.svg_id || '').trim();
    const element = Array.from(
      svg.querySelectorAll('[data-gbdraw-feature-id], path[id^="f"], polygon[id^="f"], rect[id^="f"]')
    ).find((candidate) => {
      const candidateId = candidate.getAttribute('data-gbdraw-feature-id') || candidate.id || '';
      return targetFeatureId && candidateId === targetFeatureId;
    });
    if (!element) throw new Error('Rendered og_1 feature was not found');
    element.scrollIntoView({ block: 'center', inline: 'center' });
    await new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
    const rect = element.getBoundingClientRect();
    return {
      id: element.getAttribute('data-gbdraw-feature-id') || element.id || '',
      x: rect.left + rect.width / 2,
      y: rect.top + rect.height / 2
    };
  });

  await page.mouse.click(target.x, target.y);
  await page.waitForFunction(
    (featureId) => {
      const feature = window.__GBDRAW_APP__?.clickedFeature;
      return feature?.svg_id === featureId && feature?.orthogroupId === 'og_1';
    },
    target.id
  );
  await expect(page.locator('.feature-popup')).toBeVisible();
  await expect(page.locator('.feature-popup').getByRole('button', { name: 'Align…', exact: true })).toBeVisible();
});

test('BGC session selected feature Hide undo redo keeps visibility and legend stable', async ({ page }) => {
  page.on('dialog', (dialog) => dialog.accept());
  await openApp(page, { waitForPalette: false });
  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(bgcSessionPath);
  await waitForSessionLoadAtRest(page);

  const featureIds = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    const svg = document.querySelector('[data-gbdraw-feature-id]')?.ownerSVGElement || document.querySelector('svg');
    const renderedIds = new Set(
      Array.from(svg?.querySelectorAll('[data-gbdraw-feature-id], path[id^="f"], polygon[id^="f"], rect[id^="f"]') || [])
        .map((el) => String(el.getAttribute('data-gbdraw-feature-id') || el.id || '').replace(/__part\d+$/, ''))
        .filter(Boolean)
    );
    return (Array.isArray(app.extractedFeatures) ? app.extractedFeatures : [])
      .map((feature) => String(feature?.svg_id || '').trim())
      .filter((id) => renderedIds.has(id))
      .slice(0, 2);
  });
  expect(featureIds.length).toBeGreaterThanOrEqual(2);

  const legendTransformBefore = await page.evaluate(() => {
    const svg = document.querySelector('svg');
    const legend = svg?.querySelector('#legend, #feature_legend, [id*="legend" i]');
    return legend ? legend.getAttribute('transform') || '' : null;
  });
  expect(legendTransformBefore).not.toBeNull();

  const getStates = async () => page.evaluate((ids) => {
    const collect = (root) => ids.map((id) => {
      const elements = Array.from(
        root?.querySelectorAll?.('[data-gbdraw-feature-id], path[id^="f"], polygon[id^="f"], rect[id^="f"]') || []
      ).filter((el) => String(el.getAttribute('data-gbdraw-feature-id') || el.id || '').replace(/__part\d+$/, '') === id);
      return {
        id,
        count: elements.length,
        hidden: elements.length > 0 && elements.every((el) => el.getAttribute('display') === 'none')
      };
    });

    const app = window.__GBDRAW_APP__;
    const liveSvg = document.querySelector('svg');
    const content = app.currentResults()[app.selectedResultIndex]?.content || '';
    const parsedSvg = new DOMParser().parseFromString(content, 'image/svg+xml').querySelector('svg');
    return {
      live: collect(liveSvg),
      serialized: collect(parsedSvg),
      serializedContent: content
    };
  }, featureIds);

  await page.evaluate(async (ids) => {
    const app = window.__GBDRAW_APP__;
    app.selectedFeatureBulkVisibility = 'off';
    app.selectedFeatureIds = new Set(ids);
    app.selectedFeatureAnchorId = ids[0];
    await app.applySelectedFeatureVisibility();
    await new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
  }, featureIds);
  let states = await getStates();
  expect(states.live.every((state) => state.count > 0 && state.hidden)).toBe(true);
  expect(states.serialized.every((state) => state.count > 0 && state.hidden)).toBe(true);
  expect(states.serializedContent).not.toContain('gbdraw-feature-selected');

  await page.evaluate(async () => {
    await window.__GBDRAW_APP__.undoHistory();
    await new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
  });
  states = await getStates();
  expect(states.live.every((state) => state.count > 0 && !state.hidden)).toBe(true);
  expect(states.serialized.every((state) => state.count > 0 && !state.hidden)).toBe(true);

  const legendTransformAfterUndo = await page.evaluate(() => {
    const svg = document.querySelector('svg');
    const legend = svg?.querySelector('#legend, #feature_legend, [id*="legend" i]');
    return legend ? legend.getAttribute('transform') || '' : null;
  });
  expect(legendTransformAfterUndo).toBe(legendTransformBefore);

  await page.evaluate(async () => {
    await window.__GBDRAW_APP__.redoHistory();
    await new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
  });
  states = await getStates();
  expect(states.live.every((state) => state.count > 0 && state.hidden)).toBe(true);
  expect(states.serialized.every((state) => state.count > 0 && state.hidden)).toBe(true);
  expect(states.serializedContent).not.toContain('gbdraw-feature-selected');
});

// TK-03 (gui-fix rv/tracks.md): a Custom Track Slots row's track index that
// passes through an index with no Depth series must not add series. With two
// series, ArrowUp then ArrowDown on `depth_2` leaves two series, and Generate
// and Save Session succeed (before: the render added "Depth 3", and both failed
// with DEPTH_INVALID "Depth series 3").
// BA-OD94: Load keeps the Depth state the app keeps without a Depth file. A
// series Add Depth track added and a Depth row with geometry whose file was
// cleared load as saved, with no dialog, and the Depth panel shows both series.
test('a Circular Session keeps a Depth series without a file and a row whose file was cleared (BA-OD94)', async ({ page }) => {
  test.setTimeout(300_000);
  await openApp(page);
  await circularFileInput(page, 'gb').setInputFiles(hmmtDnaPath);
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.circularRecordList.length), { timeout: 60_000 })
    .toBeGreaterThan(0);
  const depthTsv = Array.from({ length: 6 }, (_, index) => `NC_012920.1\t${index * 3000 + 1}\t${10 + index}`).join('\n');
  const depthState = () => page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    return {
      series: app.adv.depth_tracks.map(({ label }) => label),
      panel: app.circularDepthTrackRows.length,
      rows: app.adv.circular_track_slots.filter((slot) => slot?.renderer === 'depth')
        .map(({ id, enabled, width, params }) => ({ id, enabled: enabled !== false, width, trackIndex: params?.track_index }))
    };
  });
  await page.evaluate(async (text) => {
    const app = window.__GBDRAW_APP__;
    app.setCircularDepthFile(0, new File([text], 'depth_a.tsv', { type: 'text/tab-separated-values' }));
    await window.Vue.nextTick();
    app.resetCircularTrackSlotsFromSimpleControls();
    app.setCircularTrackSlotsEnabled(true);
    // A width makes the managed row the user's; clearing the file keeps it in
    // the saved stack (with Use custom stack on, Save asks for its file).
    app.adv.circular_track_slots.find((slot) => slot?.renderer === 'depth').width = '12';
    app.setCircularTrackSlotsEnabled(false);
    app.setCircularDepthFile(0, null);
    app.addCircularDepthTrack();
    app.setDepthTrackLabel(1, 'Coverage B');
    await window.Vue.nextTick();
  }, depthTsv);
  const before = await depthState();
  expect(before.series).toHaveLength(2);
  expect(before.series[1]).toBe('Coverage B');
  expect(before.panel).toBe(2);
  expect(before.rows).toEqual([{ id: 'depth', enabled: true, width: '12', trackIndex: 0 }]);
  const pending = page.waitForEvent('download');
  const saved = await evaluateWithRetainedPromise(page, async () => {
    window.__GBDRAW_APP__.sessionTitle = 'ba-od94-depth';
    return await window.__GBDRAW_APP__.saveSessionWithTitle();
  });
  expect(saved.status, JSON.stringify(saved)).toBe('saved');
  const savedPath = await (await pending).path();
  await page.reload({ waitUntil: 'domcontentloaded' });
  await waitForAppShell(page);
  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(savedPath);
  await expectSessionLoadedWithoutWarnings(page);
  expect(await depthState()).toEqual(before);
});

// OV-2240: Save refuses a Session whose settings and results are over the cap
// that Load enforces: nothing is downloaded, and the notice names their size and
// the cap. The inputs are entries of the Session file and count toward no cap
// (receipt session.file-container). The cap is the test hook's small stand-in
// for 512 MiB.
test('Save Session over the Load size cap downloads nothing and names the size of the settings and results (OV-2240)', async ({ page }) => {
  test.setTimeout(180_000);
  await openApp(page);
  await circularFileInput(page, 'gb').setInputFiles(hmmtDnaPath);
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.circularRecordList.length), { timeout: 60_000 })
    .toBeGreaterThan(0);
  const depthTsv = Array.from({ length: 2000 }, (_, index) => `NC_012920.1\t${index * 8 + 1}\t${10 + (index % 7)}`).join('\n');
  await page.evaluate(async (text) => {
    const app = window.__GBDRAW_APP__;
    app.setCircularDepthFile(0, new File([text], 'My depth (run 1).tsv', { type: 'text/tab-separated-values' }));
    await window.Vue.nextTick();
  }, depthTsv);
  const downloads = [];
  page.on('download', (download) => downloads.push(download.suggestedFilename()));
  const capBytes = 4096;
  await page.evaluate((cap) => {
    window.__GBDRAW_TEST_HOOKS__ = { ...(window.__GBDRAW_TEST_HOOKS__ || {}), maxExpandedSessionBytes: cap };
  }, capBytes);
  const saved = await evaluateWithRetainedPromise(page, async () => {
    window.__GBDRAW_APP__.sessionTitle = 'ov-2240-over-cap';
    const result = await window.__GBDRAW_APP__.saveSessionWithTitle();
    return { status: result.status, error: window.__GBDRAW_APP__.errorLog };
  });
  expect(saved.status).toBe('error');
  expect(saved.error.code).toBe('SESSION_SIZE_LIMIT');
  expect([saved.error.operation, saved.error.stage]).toEqual(['session-save', 'write']);
  expect(saved.error.context.sessionByteLimit).toBe(capBytes);
  expect(saved.error.context.sessionBytes).toBeGreaterThan(capBytes);
  expect(saved.error.context.largestInputs).toBeUndefined();
  expect(saved.error.summary).toContain('The Session was not saved: its settings and results are');
  expect(saved.error.summary).not.toContain('My depth (run 1).tsv');
  expect(saved.error.actions).toEqual(['select-input']);
  await page.waitForTimeout(500);
  expect(downloads).toEqual([]);
});

test('a Load takes the loaded Session\'s Depth series, not the previous document\'s (OV-1164)', async ({ page }) => {
  test.setTimeout(180_000);
  await openApp(page);
  const depthTsv = 'NC_012920.1\t1\t10\nNC_012920.1\t3001\t11';
  await page.evaluate(async (text) => {
    const app = window.__GBDRAW_APP__;
    app.setCircularDepthFile(0, new File([text], 'depth_a.tsv', { type: 'text/tab-separated-values' }));
    app.addCircularDepthTrack();
    app.addCircularDepthTrack();
    await window.Vue.nextTick();
  }, depthTsv);
  const depthState = () => page.evaluate(() => ({
    series: window.__GBDRAW_APP__.adv.depth_tracks.length,
    panel: window.__GBDRAW_APP__.circularDepthTrackRows.length
  }));
  expect(await depthState()).toEqual({ series: 3, panel: 3 });
  await page.locator('input[accept*=".gbdraw"]').first()
    .setInputFiles(join(repoRoot, 'gbdraw/web/gallery/sessions/HmmtDNA_basic_circular.gbdraw'));
  await expectSessionLoadedWithoutWarnings(page);
  await page.evaluate(() => window.Vue.nextTick());
  expect(await depthState()).toEqual({ series: 1, panel: 1 });
});

// OV-2200: each Circular drawing's Depth panel shows its own series, and Reset
// this drawing keeps the other drawing's (R17-5, D-15-78). Before: one count for
// the Circular mode, so drawing B showed A's three rows and B's reset set A's to one.
test('each Circular drawing keeps its own Depth series count, and Reset this drawing keeps the other (OV-2200)', async ({ page }) => {
  test.setTimeout(180_000);
  await openApp(page);
  const panel = () => page.evaluate(() => window.__GBDRAW_APP__.circularDepthTrackRows.length);
  /** @param {string} id */
  const showById = async (id) => {
    await drawingTab(page, id).click();
    await expect.poll(async () => (await shownDrawing(page)).id).toBe(id);
  };
  await page.evaluate(async () => {
    window.__GBDRAW_APP__.addCircularDepthTrack();
    window.__GBDRAW_APP__.addCircularDepthTrack();
    await window.Vue.nextTick();
  });
  expect(await panel()).toBe(3);
  const drawingB = await newDrawingFromMenu(page, 'circular');
  expect(await panel(), 'a new Circular drawing shows its own one series').toBe(1);
  await page.evaluate(async () => {
    window.__GBDRAW_APP__.addCircularDepthTrack();
    await window.Vue.nextTick();
  });
  expect(await panel()).toBe(2);
  await showById('circular');
  expect(await panel(), 'drawing A keeps its three series').toBe(3);
  await showById(drawingB);
  await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.resetShownDrawing());
  await page.evaluate(() => window.Vue.nextTick());
  expect(await panel(), 'Reset this drawing returns B to one series').toBe(1);
  await evaluateWithRetainedPromise(page, () => window.__GBDRAW_HISTORY__.undo());
  await page.evaluate(() => window.Vue.nextTick());
  expect(await panel(), 'its Undo gives B its two series back').toBe(2);
  await showById('circular');
  expect(await panel(), 'Reset this drawing on B keeps A').toBe(3);
});

test('TK-03: stepping a Depth row track index past the series adds no series', async ({ page }) => {
  test.setTimeout(300_000);
  await openApp(page);
  await circularFileInput(page, 'gb').setInputFiles(hmmtDnaPath);
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.circularRecordList.length), { timeout: 60_000 })
    .toBeGreaterThan(0);
  const depthTsv = (base) => Array.from({ length: 6 }, (_, index) => `NC_012920.1\t${index * 3000 + 1}\t${base + index}`).join('\n');
  await page.evaluate(async ({ a, b }) => {
    const app = window.__GBDRAW_APP__;
    app.setCircularDepthFile(0, new File([a], 'depth_a.tsv', { type: 'text/tab-separated-values' }));
    app.addCircularDepthTrack();
    app.setCircularDepthFile(1, new File([b], 'depth_b.tsv', { type: 'text/tab-separated-values' }));
    await window.Vue.nextTick();
  }, { a: depthTsv(10), b: depthTsv(20) });
  const seriesCount = () => page.evaluate(() => window.__GBDRAW_APP__.adv.depth_tracks.length);
  await expect.poll(seriesCount).toBe(2);
  const toggle = await reveal(page.locator('button[aria-controls="circular-custom-track-slots-panel"]'));
  if (await page.locator('#circular-custom-track-slots-panel').count() === 0) await toggle.click();
  await page.getByRole('checkbox', { name: 'Use custom stack', exact: true }).check();
  const trackIndex = page.getByLabel('Depth track index depth_2', { exact: true });
  await expect(trackIndex).toHaveValue('1');
  await trackIndex.click();
  await page.keyboard.press('ArrowUp');
  await expect(trackIndex).toHaveValue('2');
  expect(await seriesCount(), 'after ArrowUp').toBe(2);
  await page.keyboard.press('ArrowDown');
  await expect(trackIndex).toHaveValue('1');
  await trackIndex.press('Tab');
  expect(await seriesCount(), 'after ArrowDown').toBe(2);
  await generateAndWaitForResult(page);
  expect(await seriesCount(), 'after Generate').toBe(2);
  const pending = page.waitForEvent('download');
  const saved = await evaluateWithRetainedPromise(page, async () => {
    window.__GBDRAW_APP__.sessionTitle = 'tk-03-depth-track-index';
    return await window.__GBDRAW_APP__.saveSessionWithTitle();
  });
  expect(saved.status, JSON.stringify(saved)).toBe('saved');
  await pending;
});

// While Show Depth is off the draft still holds the Depth file: the page keeps its
// bytes staged and the Worker its parsed table and stages, for the drawing that
// renders (gbdraw/web/CLAUDE.md, Runtime data flow). Show Depth after hide stages
// nothing and builds no Depth stage, and its Result equals the one before the hide.
test('Show Depth after hide reuses the held Depth file and its stages', async ({ page }) => {
  test.setTimeout(240000);
  const genbank = readFileSync(sparseGenbankAPath, 'utf8');
  const depthTsv = [
    'reference_name\tposition\tdepth',
    ...Array.from({ length: 41 }, (_, index) => `BGC0000708\t${Math.min(40579, index * 1000 + 1)}\t${10 + (index % 5)}`)
  ].join('\n');
  await page.addInitScript(() => {
    window.__HELD_DEPTH_RUNS__ = [];
    window.__GBDRAW_TEST_HOOKS__ = {
      ...(window.__GBDRAW_TEST_HOOKS__ || {}),
      onSessionLifecycleEvent: (event) => {
        if (event?.name === 'python-diagnostics') window.__HELD_DEPTH_RUNS__.at(-1).metrics = event.metrics || {};
      },
      onStructuralMetric: (metric) => {
        if (metric?.name === 'resourceMaterializationCount') window.__HELD_DEPTH_RUNS__.at(-1)?.staged.push(metric.resourceId);
      }
    };
  });
  await openApp(page, { waitForPalette: false });
  await page.evaluate(async ({ genbankText, depthText }) => {
    const app = window.__GBDRAW_APP__;
    // A drawing's file slots hold refs into the project's input file store.
    const bound = (await import('./js/services/drawing/inputs.js')).registerInputFileTree.bind(null, (await import('./js/state.js')).state.inputFiles);
    window.__HELD_DEPTH_BIND__ = bound;
    app.selectDrawing('circular');
    app.setCircularInputType('gb');
    await (async (file) => { const inputs = await import('./js/services/drawing/inputs.js'); const { state: cardState } = await import('./js/state.js'); const slice = cardState.activeDrawing().slices.inputs; const card = inputs.createCircularSource(); inputs.addCircularSource(slice, card); inputs.bindCircularSourceFile(cardState.inputFiles, slice, card.uid, 'gb', file); })(new File([genbankText], 'BGC0000708.gbk', { type: 'text/plain', lastModified: 1 }));
    window.__HELD_DEPTH_FILE__ = new File([depthText], 'reads.depth.tsv', {
      type: 'text/tab-separated-values', lastModified: 2
    });
    app.files.c_depth = bound([window.__HELD_DEPTH_FILE__]);
    Object.assign(app.form, { show_depth: true, labels_mode: 'none', legend: 'none' });
  }, { genbankText: genbank, depthText: depthTsv });
  // One Generate with the draft as it is now: its staged resource ids, its
  // Depth stage builds, and the Result text.
  const generate = (form = {}) => evaluateWithRetainedPromise(page, async (formValues) => {
    const app = window.__GBDRAW_APP__;
    Object.assign(app.form, formValues);
    window.__HELD_DEPTH_RUNS__.push({ staged: [], metrics: {} });
    const result = await app.runAnalysis();
    const run = window.__HELD_DEPTH_RUNS__.at(-1);
    return {
      result,
      errorLog: app.errorLog,
      staged: run.staged,
      depthFrameBuilds: run.metrics['renderStageBuild:depth_frame'] || 0,
      svg: app.currentResults()[0]?.content || ''
    };
  }, form);
  const ok = (run) => {
    expect(run.result).toEqual({ status: 'ok' });
    expect(run.errorLog).toBeNull();
    return run;
  };

  const shown = ok(await generate());
  expect(shown.staged).toContain('depth-tracks-1-source');
  expect(shown.depthFrameBuilds).toBe(1);
  const hidden = ok(await generate({ show_depth: false }));
  expect(hidden.svg).not.toBe(shown.svg);
  const again = ok(await generate({ show_depth: true }));
  expect(again.staged).toEqual([]);
  expect(again.depthFrameBuilds).toBe(0);
  expect(again.svg).toBe(shown.svg);
  // An edit while hidden, then Show Depth: still nothing staged and no Depth frame built.
  ok(await generate({ show_depth: false }));
  ok(await generate({ suppress_gc: true }));
  const afterEdit = ok(await generate({ show_depth: true }));
  expect(afterEdit.staged).toEqual([]);
  expect(afterEdit.depthFrameBuilds).toBe(0);

  // Removing the file while hidden releases it: adding it back stages it again.
  ok(await generate({ show_depth: false }));
  await page.evaluate(() => { window.__GBDRAW_APP__.files.c_depth = []; });
  ok(await generate());
  ok(await generate());
  await page.evaluate(() => { window.__GBDRAW_APP__.files.c_depth = window.__HELD_DEPTH_BIND__([window.__HELD_DEPTH_FILE__]); });
  const restaged = ok(await generate({ show_depth: true }));
  expect(restaged.staged).toContain('depth-tracks-1-source');
  expect(restaged.depthFrameBuilds).toBe(1);

  // An invalid Depth setup with Show Depth off still Generates: a second track without a source.
  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    app.adv.depth_tracks.splice(0, app.adv.depth_tracks.length,
      { label: 'Reads', color: '#112233', large_tick_interval: null, small_tick_interval: null, tick_font_size: null },
      { label: 'Unsourced', color: '#445566', large_tick_interval: null, small_tick_interval: null, tick_font_size: null });
  });
  ok(await generate({ show_depth: false }));
});

// Owner decision D-220 (2026-10-30): one Depth file added to two series, as two
// uploads of the same bytes, is stored once by Save Session; Load gives both
// series the file, and Load + Generate draws the Result Save held.
test('Save Session stores one Depth file used by two series once (D-220)', async ({ page }) => {
  test.setTimeout(300_000);
  await openApp(page);
  await circularFileInput(page, 'gb').setInputFiles(hmmtDnaPath);
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.circularRecordList.length), { timeout: 60_000 })
    .toBeGreaterThan(0);
  const depthTsv = Array.from({ length: 16569 }, (_, index) => `NC_012920.1\t${index + 1}\t${10 + (index % 37)}`).join('\n');
  await page.evaluate(async (text) => {
    const app = window.__GBDRAW_APP__;
    const upload = () => new File([text], 'reads.depth.tsv', { type: 'text/tab-separated-values', lastModified: 1 });
    app.setCircularDepthFile(0, upload());
    app.addCircularDepthTrack();
    app.setCircularDepthFile(1, upload());
    app.setTrackShown('show_depth', true);
    await window.Vue.nextTick();
  }, depthTsv);
  await generateAndWaitForResult(page);
  const shown = () => page.evaluate(() => String(window.__GBDRAW_APP__.currentResults()[0]?.content || ''));
  const generated = await shown();
  expect(generated).toContain('<svg');

  const pending = page.waitForEvent('download');
  const saved = await evaluateWithRetainedPromise(page, async () => {
    window.__GBDRAW_APP__.sessionTitle = 'd220-depth-once';
    return await window.__GBDRAW_APP__.saveSessionWithTitle();
  });
  expect(saved.status, JSON.stringify(saved)).toBe('saved');
  const savedPath = await (await pending).path();
  const bytes = readFileSync(savedPath);
  const session = await (await sessionDocuments()).readSavedSession(new Blob([bytes]));
  const text = JSON.stringify(session);
  test.info().annotations.push({ type: 'session-size', description: `expanded ${text.length}, file ${bytes.length}` });
  const depthIds = Object.keys(session.resources).filter((id) => session.resources[id].kind === 'depth-track-file');
  expect(depthIds).toHaveLength(1);
  expect(shownSavedDrawing(session).renderRequest.diagramOptions.depthTracks.flatMap((track) => [track.source].flat().map((s) => s.resourceId ?? s)))
    .toEqual([depthIds[0], depthIds[0]]);
  expect(shownSavedDrawing(session).webFiles.bindings.c_depth.flat().map((binding) => binding.resourceId)).toEqual([depthIds[0], depthIds[0]]);
  // One base64 copy of the TSV: before D-220 the Session held two.
  const copy = Buffer.byteLength(Buffer.from(depthTsv).toString('base64'));
  expect(text.length).toBeLessThan(1.5 * copy + 400_000);

  await page.reload({ waitUntil: 'domcontentloaded' });
  await waitForAppShell(page);
  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(savedPath);
  await expectSessionLoadedWithoutWarnings(page);
  await waitForSessionLoadAtRest(page);
  expect(await page.evaluate(async () => {
    const { readSessionResourceBytes } = await import('/gbdraw/web/js/services/session-resource-backing.js');
    const { state } = await import('/gbdraw/web/js/state.js');
    return Promise.all(state.activeDrawing().files.c_depth.flat().map(async (ref) => {
      const file = state.inputFiles.fileOf(ref);
      return [file.name, (await readSessionResourceBytes(file)).byteLength];
    }));
  })).toEqual([['reads.depth.tsv', Buffer.byteLength(depthTsv)], ['reads.depth.tsv', Buffer.byteLength(depthTsv)]]);
  expect(await shown()).toBe(generated);
  await generateAndWaitForResult(page);
  expect(await shown()).toBe(generated);
});
