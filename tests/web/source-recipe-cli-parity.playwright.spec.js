// G-E (Web GUI audit 2026-09-30; GE-03, TR-07, CO-07 class): the Run Info
// Source recipe reproduces the Result. One probe per option family changes one
// setting and generates; the recipe then runs with the CLI in a fresh
// directory, and its SVG must equal the GUI Result
// (tests/utils/svg_compare.compare_svgs, interactive binding metadata ignored).
// The CLI SVG must also differ from the Result before the change, so a setting
// that does not reach the drawing, or a comparison that misses it, fails. A
// lossy recipe must be unavailable with a reason (P10) instead of running.
// The full sweep stays an audit tool (remediation/W8_verification_workflow.md).
const { test, expect } = require('@playwright/test');
const { spawnSync } = require('node:child_process');
const { readFileSync, writeFileSync } = require('node:fs');
const path = require('node:path');
const { gzipSync } = require('node:zlib');
const { evaluateWithRetainedPromise, generateAndWaitForResult, reveal } = require('./helpers/app-lifecycle.cjs');
const { BATCH_FIXTURE, loadSessionFile, openFresh, settle } = require('./helpers/audit-browser.cjs');
const { showDrawing } = require('./helpers/drawing-bar.cjs');
const { circularFileInput } = require('./helpers/circular-inputs.cjs');
const { linearFileAdd } = require('./helpers/linear-inputs.cjs');

test.describe.configure({ retries: 0 });

const [TESTA, TESTB] = readFileSync(BATCH_FIXTURE, 'utf8').split(/^\/\/\s*$/m)
  .map((chunk) => chunk.trim()).filter((chunk) => chunk.startsWith('LOCUS')).map((chunk) => `${chunk}\n//\n`);
// TESTA and TESTB carry the same CDS at the same coordinates.
const BLAST = ['TESTA\tTESTB\t100.0\t300\t0\t0\t301\t600\t301\t600\t1e-80\t550',
  'TESTA\tTESTB\t95.0\t200\t10\t0\t2001\t2200\t2001\t2200\t1e-60\t300'].join('\n') + '\n';
const replayEnv = { ...process.env };
delete replayEnv.PYTHONPATH;
delete replayEnv.PYTHONHOME;

// A ring on TESTA from TESTB (TESTA is the subject, so Auto takes it as the reference).
const RING_BLAST = ['TESTB\tTESTA\t100.0\t600\t0\t0\t301\t900\t301\t900\t1e-80\t900',
  'TESTB\tTESTA\t85.0\t400\t20\t0\t2001\t2400\t2001\t2400\t1e-60\t500'].join('\n') + '\n';
// A long page promise awaited inside page.evaluate can be collected by the inspector (OV-327).
const setApp = (page, body) => evaluateWithRetainedPromise(page, body);
const slotLabel = async (page, slot, text) => {
  const field = await reveal(page.getByRole('group', { name: `Circular track slot ${slot}`, exact: true })
    .getByRole('textbox', { name: 'Track legend label', includeHidden: true }));
  await field.fill(text);
  await field.press('Tab');
};

const useCustomStack = async (page, mode = 'circular') => {
  const button = page.locator(`button[aria-controls="${mode}-custom-track-slots-panel"]`);
  await reveal(button);
  if (await button.getAttribute('aria-expanded') !== 'true') await button.click();
  await page.getByText('Use custom stack', { exact: true }).locator('visible=true').locator('input').check();
};

// Two feature density tracks of the drawing (#199): a heatmap of CDS counts and a histogram of CDS coverage.
const DENSITY_TRACKS = [
  { id: 'cds', query: { featureType: 'CDS', qualifier: null, value: null, minLength: null, maxLength: null },
    metric: 'count', style: 'heatmap', window: 1000, step: 250, color: null, caption: null, empty: 'draw' },
  { id: 'cover', query: { featureType: 'CDS', qualifier: 'product', value: 'protein', minLength: 100, maxLength: null },
    metric: 'coverage', style: 'histogram', window: 1000, step: 250, color: '#d9944a', caption: 'CDS cover', empty: 'draw' }
];
const setDensityTracks = (page) => page.evaluate((tracks) => { window.__GBDRAW_APP__.adv.feature_density_tracks = tracks; }, DENSITY_TRACKS);
const densityRows = (page, mode) => page.evaluate((key) => window.__GBDRAW_APP__.adv[key]
  .filter((slot) => slot.renderer === 'feature_density').map((slot) => slot.params.track), `${mode}_track_slots`);

// [name, change, { lossy }]. A lossy probe must yield an unavailable recipe.
const CIRCULAR = [
  ['definition font size', (page) => setApp(page, () => { window.__GBDRAW_APP__.adv.def_font_size = 30; })],
  ['track type', (page) => setApp(page, () => { window.__GBDRAW_APP__.form.track_type = 'middle'; })],
  ['GC window and step', (page) => setApp(page, () => {
    Object.assign(window.__GBDRAW_APP__.adv, { window_size: 200, step_size: 50 });
  })],
  ['legend position', (page) => setApp(page, () => { window.__GBDRAW_APP__.form.legend = 'upper_right'; })],
  ['label blacklist', (page) => setApp(page, () => {
    const app = window.__GBDRAW_APP__;
    app.setLabelFilterMode('Blacklist');
    app.setBlacklistText('duplicate');
  })],
  ['feature color rule', (page) => setApp(page, async () => {
    const app = window.__GBDRAW_APP__;
    Object.assign(app.newSpecRule, { feat: 'CDS', qual: 'product', val: 'gtg start', color: '#c83366', cap: 'GTG start' });
    await app.addSpecificRule();
  })],
  // OV-3009: the custom stack's comparison ring row carries the Web's bookkeeping, which the recipe leaves out.
  ['comparison ring in a custom stack', async (page, testInfo) => {
    const table = testInfo.outputPath('testb-ring.tsv');
    writeFileSync(table, RING_BLAST);
    await setApp(page, () => { window.__GBDRAW_APP__.circularConservation.source = 'upload'; });
    await page.getByLabel('BLAST outfmt 6/7 files', { exact: true }).setInputFiles(table);
    await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.circularConservation.enabled)).toBe(true);
    await useCustomStack(page);
    await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.adv.circular_track_slots
      .some((slot) => slot.renderer === 'sequence_conservation' && slot.params?.managed))).toBe(true);
    return [table];
  }],
  // #199 E4, OV-3118: feature density rows added in the custom stack, and their tracks, replay in the CLI.
  ['feature density tracks in a custom stack', async (page) => {
    await setDensityTracks(page);
    await setApp(page, () => {
      const app = window.__GBDRAW_APP__;
      app.addCircularTrackSlot('feature_density');
      app.addCircularTrackSlot('feature_density');
    });
    await expect.poll(() => densityRows(page, 'circular')).toEqual(['cds', 'cover']);
  }],
  ['track legend label with "," and " #"', async (page) => {
    await useCustomStack(page);
    await slotLabel(page, 'gc_skew', 'GC skew (1 kb, AT-rich)');
    await slotLabel(page, 'gc_content', 'GC content #1');
  }, { lossy: true }]
];
const LINEAR = [
  ['uploaded BLAST table', async (page, testInfo) => {
    const table = testInfo.outputPath('testa-testb.tsv');
    writeFileSync(table, BLAST);
    await page.getByRole('button', { name: 'Upload BLAST TSV for all adjacent pairs', exact: true }).click();
    await page.locator('input[type="file"][aria-label="BLAST TSV for #1 to #2"]').setInputFiles(table);
    return [table];
  }],
  ['record crop and reverse complement', (page) => setApp(page, () => {
    const app = window.__GBDRAW_APP__;
    app.setLinearCardWindow(app.linearSeqs[0], 0, 'start', 201);
    app.setLinearCardWindow(app.linearSeqs[0], 0, 'end', 3800);
    app.linearSeqs[1].region_reverse = true;
  })],
  // #199 E4, OV-3174: Use custom stack keeps the feature density tracks the simple stack drew, and the recipe replays
  // them (OV-3118).
  ['feature density tracks in a custom stack', async (page) => {
    await setDensityTracks(page);
    await useCustomStack(page, 'linear');
    await expect.poll(() => densityRows(page, 'linear')).toEqual(['cds', 'cover']);
  }],
  // Without a ruler-label font the CLI ruler labels follow --scale_font_size.
  ['ruler scale font without a ruler-label font', (page) => setApp(page, () => {
    const app = window.__GBDRAW_APP__;
    app.form.scale_style = 'ruler';
    app.adv.scale_font_size = 10;
  }), { lossy: true }]
];

const MODES = [
  {
    name: 'Circular',
    probes: CIRCULAR,
    open: async (page, testInfo) => {
      const input = testInfo.outputPath('testa.gb');
      writeFileSync(input, TESTA);
      await openFresh(page);
      await circularFileInput(page, 'gb').setInputFiles(input);
      await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.circularRecordList.length)).toBe(1);
      // Labels on, so the label probes change the drawing.
      await page.evaluate(() => { window.__GBDRAW_APP__.form.labels_mode = 'out'; });
      return [input];
    }
  },
  {
    name: 'Linear',
    probes: LINEAR,
    open: async (page, testInfo) => {
      const inputs = [TESTA, TESTB].map((text, index) => {
        const file = testInfo.outputPath(`record-${index}.gb`);
        writeFileSync(file, text);
        return file;
      });
      await openFresh(page);
      await showDrawing(page, { kind: 'linear' });
      await page.waitForFunction(() => window.__GBDRAW_APP__?.mode === 'linear');
      await page.getByTestId('linear-genbank-1').setInputFiles(inputs[0]);
      await linearFileAdd(page).setInputFiles(inputs[1]);
      await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.map((seq) => seq.gb?.name)))
        .toEqual(['record-0.gb', 'record-1.gb']);
      return inputs;
    }
  }
];

const generated = async (page, testInfo, name) => {
  await settle(page);
  await generateAndWaitForResult(page);
  await settle(page);
  const { svg, recipe } = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    const source = app.lastRunInfo?.sourceRecipe || {};
    return { svg: app.currentResults()[0].content, recipe: { available: source.available, command: source.command || '', reason: source.unavailableReason || '' } };
  });
  const file = testInfo.outputPath(`${name.replace(/\W+/g, '-')}.gui.svg`);
  writeFileSync(file, svg);
  return { file, recipe };
};

const bundle = async (page, testInfo, name) => {
  if (!await page.evaluate(() => window.__GBDRAW_APP__.runInfoHasCliHelperFiles)) return '-';
  const button = page.getByRole('button', { name: /Download reproducibility files/ });
  if (!await button.isVisible()) await page.getByRole('button', { name: /Run info/i }).click();
  const pending = page.waitForEvent('download');
  await button.click();
  const target = testInfo.outputPath(`${name.replace(/\W+/g, '-')}.bundle.zip`);
  await (await pending).saveAs(target);
  return target;
};

for (const mode of MODES) {
  test(`${mode.name}: each Source recipe probe replays in the CLI to the GUI Result`, async ({ page }, testInfo) => {
    test.setTimeout(900_000);
    const inputs = await mode.open(page, testInfo);
    let previous = await generated(page, testInfo, `${mode.name} baseline`);
    expect(previous.recipe.available, previous.recipe.reason).toBe(true);
    for (const [name, change, { lossy = false } = {}] of mode.probes) {
      await test.step(name, async () => {
        inputs.push(...(await change(page, testInfo) || []));
        const current = await generated(page, testInfo, `${mode.name} ${name}`);
        if (lossy) {
          expect.soft(current.recipe.available, `${name}: lossy recipe`).toBe(false);
          expect.soft(current.recipe.reason, `${name}: unavailable reason`).toMatch(/^Source recipe unavailable: /);
          // The Run info tab shows the reason as one line where the Source recipe would be (D-215).
          const reasonLine = page.locator('[data-run-info-source-recipe-unavailable]');
          if (!await reasonLine.isVisible()) await page.getByRole('button', { name: /Run info/i }).click();
          await expect.soft(reasonLine, `${name}: reason in the Run info tab`).toHaveText(current.recipe.reason);
          previous = current;
          return;
        }
        expect(current.recipe.available, `${name}: ${current.recipe.reason}`).toBe(true);
        const archive = await bundle(page, testInfo, `${mode.name} ${name}`);
        const replay = spawnSync(process.env.GBDRAW_PYTHON || 'python', [
          path.resolve('tests/web/helpers/source-recipe-replay.py'),
          testInfo.outputPath(`${name.replace(/\W+/g, '-')}-cli`), current.recipe.command,
          current.file, previous.file, archive, ...new Set(inputs)
        ], { encoding: 'utf8', env: replayEnv });
        expect.soft(replay.status, `${mode.name} ${name}: ${current.recipe.command}\n${replay.stdout}${replay.stderr}`).toBe(0);
        previous = current;
      });
    }
  });
}

// The CLI writes a one-record Circular drawing as a single drawing (OV-3297). Loaded and Generated in the Web, it draws
// the CLI's SVG and has a Source recipe that the CLI replays to it (OV-3191).
test('a one-record Circular CLI Session draws the CLI SVG on Generate and its Source recipe replays to it', async ({ page }, testInfo) => {
  test.setTimeout(900_000);
  const input = testInfo.outputPath('testa.gb');
  writeFileSync(input, TESTA);
  const prefix = testInfo.outputPath('testa-cli');
  const cli = spawnSync(process.env.GBDRAW_PYTHON || 'python', ['-m', 'gbdraw.cli', 'circular', '--gbk', input, '-o', prefix,
    '-f', 'svg', '--labels', 'none', '--save_session'], { encoding: 'utf8', env: replayEnv });
  expect(cli.status, cli.stderr).toBe(0);
  await openFresh(page);
  await loadSessionFile(page, `${prefix}.gbdraw`);
  const current = await generated(page, testInfo, 'cli session');
  expect(current.recipe.available, current.recipe.reason).toBe(true);
  const archive = await bundle(page, testInfo, 'cli session');
  const nothing = testInfo.outputPath('nothing.svg');
  writeFileSync(nothing, '<svg xmlns="http://www.w3.org/2000/svg"/>');
  // The recipe's SVG equals the Web Result, then the CLI's own SVG: so the Result equals the CLI's.
  for (const [name, expected] of [['web', current.file], ['cli', `${prefix}.svg`]]) {
    const replay = spawnSync(process.env.GBDRAW_PYTHON || 'python', [
      path.resolve('tests/web/helpers/source-recipe-replay.py'), testInfo.outputPath(`replay-${name}`),
      current.recipe.command, expected, nothing, archive, input
    ], { encoding: 'utf8', env: replayEnv });
    expect.soft(replay.status, `${name}: ${current.recipe.command}\n${replay.stdout}${replay.stderr}`).toBe(0);
  }
});

// A records-table row that crops and reverses one record of a two-record file: the CLI saves the one record it drew as
// a single drawing (OV-3297), so Load shows that record in the Record select and its crop in the single-record crop
// fields, and Generate draws the CLI's SVG.
test('a CLI Session of one cropped records-table record opens on that record and draws the CLI SVG', async ({ page }, testInfo) => {
  test.setTimeout(900_000);
  const input = testInfo.outputPath('two.gb');
  writeFileSync(input, `${TESTA}${TESTB}`);
  const table = testInfo.outputPath('records.tsv');
  writeFileSync(table, 'gbk\trecord_id\tregion\treverse_complement\trecord_label\ntwo.gb\tTESTB\t500-3000\t1\tMyB\n');
  const prefix = testInfo.outputPath('crop-cli');
  const cli = spawnSync(process.env.GBDRAW_PYTHON || 'python', ['-m', 'gbdraw.cli', 'circular', '--records_table', table,
    '-o', prefix, '-f', 'svg', '--labels', 'none', '--save_session'], { encoding: 'utf8', env: replayEnv });
  expect(cli.status, cli.stderr).toBe(0);
  await openFresh(page);
  await loadSessionFile(page, `${prefix}.gbdraw`);
  const select = page.getByLabel('Circular record', { exact: true });
  await expect(select.locator('option:checked')).toHaveText('TESTB (not inspected)');
  await page.getByRole('button', { name: 'Inspect source records', exact: true }).click();
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.circularRecordDiscoveryState.status)).toBe('ready');
  await expect(select.locator('option:checked')).toHaveText('TESTB (4,000 bp)');
  await expect(page.getByLabel('Circular region start')).toHaveValue('500');
  await expect(page.getByLabel('Circular region end')).toHaveValue('3000');
  await expect(page.getByLabel('Circular region start')).toBeEnabled();
  const current = await generated(page, testInfo, 'cli crop session');
  expect(current.recipe.available, current.recipe.reason).toBe(true);
  const archive = await bundle(page, testInfo, 'cli crop session');
  const nothing = testInfo.outputPath('nothing.svg');
  writeFileSync(nothing, '<svg xmlns="http://www.w3.org/2000/svg"/>');
  // The recipe's SVG equals the Web Result, then the CLI's own SVG: so the Result equals the CLI's.
  for (const [name, expected] of [['web', current.file], ['cli', `${prefix}.svg`]]) {
    const replay = spawnSync(process.env.GBDRAW_PYTHON || 'python', [
      path.resolve('tests/web/helpers/source-recipe-replay.py'), testInfo.outputPath(`crop-replay-${name}`),
      current.recipe.command, expected, nothing, archive, input
    ], { encoding: 'utf8', env: replayEnv });
    expect.soft(replay.status, `${name}: ${current.recipe.command}\n${replay.stdout}${replay.stderr}`).toBe(0);
  }
});

// OV-3590: two Linear records compared by LOSATP Pairwise with a changed setting have a Source recipe (`--losat losatp`
// and the setting), and the CLI's run of it draws the Web Result.
test('a LOSATP Pairwise Linear Result has a Source recipe that the CLI replays to it', async ({ page }, testInfo) => {
  test.setTimeout(900_000);
  // Two clusters whose proteins match, so the search draws protein links.
  const inputs = ['BGC0000708', 'BGC0000709'].map((name) => path.resolve('tests', 'test_inputs', `${name}.gbk`));
  await openFresh(page);
  await showDrawing(page, { kind: 'linear' });
  await page.waitForFunction(() => window.__GBDRAW_APP__?.mode === 'linear');
  await page.getByTestId('linear-genbank-1').setInputFiles(inputs[0]);
  await linearFileAdd(page).setInputFiles(inputs[1]);
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.map((seq) => seq.gb?.name)))
    .toEqual(['BGC0000708.gbk', 'BGC0000709.gbk']);
  const previous = await generated(page, testInfo, 'linear without comparison');
  await setApp(page, async () => {
    const app = window.__GBDRAW_APP__;
    await app.setLinearComparisonGlobalAction('losat');
    app.setLinearComparisonLosatMode('blastp');
    app.setLinearComparisonLosatpMode('pairwise');
    app.losat.blastp.maxHits = 3;
    // Chromium here has no SharedArrayBuffer for threaded LOSAT.
    app.losatExecution.executionMode = 'serial';
  });
  const current = await generated(page, testInfo, 'linear losatp pairwise');
  expect(current.recipe.available, current.recipe.reason).toBe(true);
  expect(current.recipe.command).toContain('--losat losatp --losatp_mode pairwise --losatp_max_hits 3');
  const archive = await bundle(page, testInfo, 'linear losatp pairwise');
  await page.getByText('CLI rerun', { exact: true }).first().scrollIntoViewIfNeeded();
  await page.screenshot({ path: testInfo.outputPath('run-info-cli-rerun.png') });
  const replay = spawnSync(process.env.GBDRAW_PYTHON || 'python', [
    path.resolve('tests/web/helpers/source-recipe-replay.py'), testInfo.outputPath('losatp-replay'),
    current.recipe.command, current.file, previous.file, archive, ...inputs
  ], { encoding: 'utf8', env: replayEnv });
  expect.soft(replay.status, `${current.recipe.command}\n${replay.stdout}${replay.stderr}`).toBe(0);
});

// OV-3688: three Linear records, an uploaded BLAST table for #1-#2 and LOSATP Pairwise for #2-#3, have a Source recipe
// (one comparisons table with a `source=table` row and a `source=losat` row), and the CLI's run of it draws the Web Result.
test('a BLAST table beside a LOSATP Pairwise pair has a Source recipe that the CLI replays to it', async ({ page }, testInfo) => {
  test.setTimeout(900_000);
  const inputs = ['BGC0000708', 'BGC0000709', 'BGC0000711'].map((name) => path.resolve('tests', 'test_inputs', `${name}.gbk`));
  const table = testInfo.outputPath('pair.tsv');
  writeFileSync(table, 'BGC0000708\tBGC0000709\t90\t100\t0\t0\t1\t100\t1\t100\t1e-20\t200\n');
  await openFresh(page);
  await showDrawing(page, { kind: 'linear' });
  await page.waitForFunction(() => window.__GBDRAW_APP__?.mode === 'linear');
  for (const [index, input] of inputs.entries()) {
    await (index > 0 ? linearFileAdd(page) : page.getByTestId('linear-genbank-1')).setInputFiles(input);
  }
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.map((seq) => seq.gb?.name)))
    .toEqual(['BGC0000708.gbk', 'BGC0000709.gbk', 'BGC0000711.gbk']);
  const previous = await generated(page, testInfo, 'three records without comparison');
  await setApp(page, async () => {
    const app = window.__GBDRAW_APP__;
    await app.setLinearComparisonGlobalAction('losat');
    app.setLinearComparisonLosatMode('blastp');
    app.setLinearComparisonLosatpMode('pairwise');
    // Chromium here has no SharedArrayBuffer for threaded LOSAT.
    app.losatExecution.executionMode = 'serial';
  });
  const tableText = readFileSync(table, 'utf8');
  await page.evaluate((text) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearComparisonCardFile(app.linearComparisonResolution.edges[0].edgeKey,
      new File([text], 'pair.tsv', { type: 'text/tab-separated-values' }));
  }, tableText);
  const current = await generated(page, testInfo, 'blast table beside losatp pairwise');
  // The table's ribbon for #1-#2 and the search's protein matches for #2-#3.
  const groups = [...readFileSync(current.file, 'utf8').matchAll(/<g [^>]*id="comparison\d+"[^>]*>/g)]
    .map(([tag]) => tag.match(/data-query-record-index="(\d)"[^>]*data-subject-record-index="(\d)"/).slice(1).join('-'));
  expect(groups).toEqual(['0-1', '1-2']);
  expect(readFileSync(current.file, 'utf8')).toContain('data-query-protein-id');
  expect(current.recipe.available, current.recipe.reason).toBe(true);
  expect(current.recipe.command).toContain('--losat losatp --losatp_mode pairwise');
  expect(current.recipe.command).toContain('--comparisons_table');
  const archive = await bundle(page, testInfo, 'blast table beside losatp pairwise');
  const replay = spawnSync(process.env.GBDRAW_PYTHON || 'python', [
    path.resolve('tests/web/helpers/source-recipe-replay.py'), testInfo.outputPath('table-beside-losatp-replay'),
    current.recipe.command, current.file, previous.file, archive, ...inputs, table
  ], { encoding: 'utf8', env: replayEnv });
  expect.soft(replay.status, `${current.recipe.command}\n${replay.stdout}${replay.stderr}`).toBe(0);
});

// OV-3590: a CLI Session of two Linear records and a -b table, loaded and Generated, has a Source recipe; its run draws
// the Web Result and the CLI's own SVG.
test('a Linear CLI -b Session draws the CLI SVG on Generate and its Source recipe replays to it', async ({ page }, testInfo) => {
  test.setTimeout(900_000);
  const inputs = [TESTA, TESTB].map((text, index) => {
    const file = testInfo.outputPath(`record-${index}.gb`);
    writeFileSync(file, text);
    return file;
  });
  const table = testInfo.outputPath('testa-testb.tsv');
  writeFileSync(table, BLAST);
  const prefix = testInfo.outputPath('blast-cli');
  const cli = spawnSync(process.env.GBDRAW_PYTHON || 'python', ['-m', 'gbdraw.cli', 'linear', '--gbk', ...inputs,
    '-b', table, '-o', prefix, '-f', 'svg', '--save_session'], { encoding: 'utf8', env: replayEnv });
  expect(cli.status, cli.stderr).toBe(0);
  await openFresh(page);
  await loadSessionFile(page, `${prefix}.gbdraw`);
  // A read-only imported comparison (-b) is reused through Inherit (D-04).
  const resolution = page.locator('[data-imported-comparison-resolution]');
  await resolution.getByRole('button', { name: 'Inherit saved comparison' }).click();
  await expect(resolution).toContainText('INHERIT');
  const current = await generated(page, testInfo, 'cli blast session');
  expect(current.recipe.available, current.recipe.reason).toBe(true);
  const archive = await bundle(page, testInfo, 'cli blast session');
  const nothing = testInfo.outputPath('nothing.svg');
  writeFileSync(nothing, '<svg xmlns="http://www.w3.org/2000/svg"/>');
  for (const [name, expected] of [['web', current.file], ['cli', `${prefix}.svg`]]) {
    const replay = spawnSync(process.env.GBDRAW_PYTHON || 'python', [
      path.resolve('tests/web/helpers/source-recipe-replay.py'), testInfo.outputPath(`blast-replay-${name}`),
      current.recipe.command, expected, nothing, archive, ...inputs, table
    ], { encoding: 'utf8', env: replayEnv });
    expect.soft(replay.status, `${name}: ${current.recipe.command}\n${replay.stdout}${replay.stderr}`).toBe(0);
  }
});

// The Worker reads each staged input where it lies (a WORKERFS node over the page's copy), not from bytes copied
// into its own memory. A real-size GenBank file and a gzip FASTA read in place draw what the CLI draws from the same
// files on disk, so a read at the wrong offset or a truncated read fails here.
test('Generates of MG1655 GenBank and of a GFF3 with a gzip FASTA, read in place, replay in the CLI to the GUI Result', async ({ page }, testInfo) => {
  test.setTimeout(900_000);
  const fastaGz = testInfo.outputPath('NC_013668.fasta.gz');
  writeFileSync(fastaGz, gzipSync(readFileSync('tests/test_inputs/NC_013668.fasta')));
  const gff = path.resolve('tests/test_inputs/NC_013668.gff3');
  const cases = [
    ['MG1655 GenBank', [path.resolve('tests/test_inputs/MG1655.gbk')], async (inputs) => {
      await circularFileInput(page, 'gb').setInputFiles(inputs[0]);
    }],
    ['GFF3 and gzip FASTA', [gff, fastaGz], async (inputs) => {
      await page.getByLabel('GFF3 + FASTA', { exact: true }).check();
      await circularFileInput(page, 'gff').setInputFiles(inputs[0]);
      await circularFileInput(page, 'fasta').setInputFiles(inputs[1]);
    }]
  ];
  const nothing = testInfo.outputPath('nothing.svg');
  writeFileSync(nothing, '<svg xmlns="http://www.w3.org/2000/svg"/>');
  for (const [name, inputs, choose] of cases) {
    await test.step(name, async () => {
      await openFresh(page);
      await choose(inputs);
      await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.circularRecordList.length), { timeout: 120_000 }).toBe(1);
      const current = await generated(page, testInfo, name);
      expect(current.recipe.available, current.recipe.reason).toBe(true);
      const archive = await bundle(page, testInfo, name);
      const replay = spawnSync(process.env.GBDRAW_PYTHON || 'python', [
        path.resolve('tests/web/helpers/source-recipe-replay.py'), testInfo.outputPath(`${name.replace(/\W+/g, '-')}-cli`),
        current.recipe.command, current.file, nothing, archive, ...inputs
      ], { encoding: 'utf8', env: replayEnv });
      expect.soft(replay.status, `${name}: ${current.recipe.command}\n${replay.stdout}${replay.stderr}`).toBe(0);
    });
  }
});
