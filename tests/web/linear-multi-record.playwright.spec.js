const { test, expect } = require('@playwright/test');
const { readFileSync, writeFileSync } = require('node:fs');
const { execFile } = require('node:child_process');
const { promisify } = require('node:util');
const { join, resolve } = require('node:path');
const { gunzipSync } = require('node:zlib');
const { showDrawing, showPhonePane, shownDrawing } = require('./helpers/drawing-bar.cjs');
const { createHash } = require('node:crypto');
const { CURRENT_REQUEST_SCHEMA, answerLoadRepairs, answerSessionTitle, openApp, waitForAppShell, evaluateWithRetainedPromise, getDiagramWorkerActivity, settleLive, expectSessionLoadedWithoutWarnings, fetchRoute, openLinearFileCards, routeCrossOriginIsolated, reveal } = require('./helpers/app-lifecycle.cjs');
const { generate: generateFromButton } = require('./helpers/mode-transition.cjs');
const { savedDrawing, shownSavedDrawing } = require('./helpers/saved-session.cjs');
const { readSessionFile } = require('./helpers/session-file.cjs');
const sessionDocuments = () => import(require('node:url').pathToFileURL(require('node:path').join(__dirname, 'helpers/session-documents.mjs')).href);

const repoRoot = resolve(process.env.GBDRAW_REPO || process.cwd());

test.describe.configure({ retries: 0 });

const makeComparisonGenbank = (recordId, base = 'atg', repeats = 100) => {
  const sequence = base.repeat(repeats);
  const origin = sequence.match(/.{1,60}/g).map((chunk, index) => {
    const groups = chunk.match(/.{1,10}/g).join(' ');
    return `${String(index * 60 + 1).padStart(9)} ${groups}`;
  }).join('\n');
  return `LOCUS       ${recordId.padEnd(24)} ${sequence.length} bp    DNA     linear   UNA 01-JAN-2000
DEFINITION  linear comparison browser test.
ACCESSION   ${recordId}
VERSION     ${recordId}
KEYWORDS    .
SOURCE      synthetic construct
  ORGANISM  synthetic construct
            .
FEATURES             Location/Qualifiers
     CDS             1..90
                     /product="comparison test protein"
ORIGIN
${origin}
//
`;
};

const makeDerivedOptionGenbank = (recordId, base = 'atg') => {
  const sequence = base.repeat(120);
  const origin = sequence.match(/.{1,60}/g).map((chunk, index) => {
    const groups = chunk.match(/.{1,10}/g).join(' ');
    return `${String(index * 60 + 1).padStart(9)} ${groups}`;
  }).join('\n');
  const cds = [
    [1, 90, 'a'],
    [121, 210, 'b'],
    [241, 330, 'c']
  ].map(([start, end, suffix]) => `     CDS             ${start}..${end}
                     /locus_tag="${recordId}_${suffix}"
                     /protein_id="${recordId}_${suffix}"
                     /translation="MKKKKKKKKK"`).join('\n');
  return `LOCUS       ${recordId.padEnd(24)} 360 bp    DNA     linear   UNA 01-JAN-2000
DEFINITION  derived option browser test.
ACCESSION   ${recordId}
VERSION     ${recordId}
KEYWORDS    .
SOURCE      synthetic construct
  ORGANISM  synthetic construct
            .
FEATURES             Location/Qualifiers
${cds}
ORIGIN
${origin}
//
`;
};

const makeDefinitionGenbank = (id, qualifiers = '', repeats = 100) => makeComparisonGenbank(id, 'atg', repeats)
  .replace(/FEATURES[^\n]*\n/, `FEATURES             Location/Qualifiers
     source          1..${3 * repeats}
                     /organism="Aeromonas hydrophila"
                     /strain="A1"
${qualifiers}`);

const definitionLines = (page) => page.evaluate(() => {
  const svg = window.__GBDRAW_APP__.currentResults()[0]?.content || '';
  const doc = new DOMParser().parseFromString(svg, 'image/svg+xml');
  return [...doc.querySelectorAll('text[data-definition-line-kind]')].map((text) => ({
    kind: text.dataset.definitionLineKind, text: text.textContent,
    fill: text.getAttribute('fill'), weight: text.getAttribute('font-weight'),
    size: Number(text.getAttribute('font-size'))
  }));
});

const loadDefinitionSession = async (page, path) => {
  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(path);
  await expectSessionLoadedWithoutWarnings(page);
};

test('Linear automatic replicon names follow Generate and preserve saved subtitles', async ({ page }, testInfo) => {
  test.setTimeout(120000);
  // The case counts the wheel requests of the prefetch and the Worker's boot. The cold boot after a snapshot that
  // fails to restore, and the wheel that boot downloads, are pyodide-snapshot-boot.playwright.spec.js's.
  const wheelResponses = [];
  await page.context().route(/\/gbdraw-[^/]+\.whl(?:\?|$)/, async route => {
    const response = await fetchRoute(route);
    const body = await response.body();
    if (route.request().method() === 'GET') {
      wheelResponses.push({url: response.url(), sha256: createHash('sha256').update(body).digest('hex')});
    }
    await route.fulfill({ response, body });
  });
  await installDiagramRequestObserver(page);
  await openApp(page);
  await showDrawing(page, { kind: 'linear' });
  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    Object.assign(app.form, { legend: 'none', show_gc: false, show_skew: false, show_labels_linear: 'none' });
    Object.assign(app.adv, {
      linear_show_replicon: false,
      linear_accession_visibility: 'hide',
      linear_length_visibility: 'hide'
    });
  });
  const source = makeDefinitionGenbank('P1', '                     /plasmid="p1"\n')
    + makeDefinitionGenbank('C')
    + makeDefinitionGenbank('P2', '                     /plasmid="p2"\n')
    + makeDefinitionGenbank('O', '                     /organelle="plastid:chloroplast"\n');
  const upload = page.locator('[data-linear-source-card] input[type="file"]').first();
  await upload.setInputFiles({ name: 'replicons.gb', mimeType: 'text/plain', buffer: Buffer.from(source) });
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.length)).toBe(4);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.map((s) => s.record_subtitle)))
    .toEqual(['', '', '', '']);
  await page.locator('summary[aria-label="Titles and Record Labels"]').press('Enter');
  const show = page.getByRole('checkbox', { name: 'Show Replicon', exact: true });
  for (const enabled of [false, true, false]) {
    await show.setChecked(enabled);
    expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
    const lines = await definitionLines(page);
    expect(lines.filter((line) => line.kind === 'subtitle')).toEqual([]);
    expect(lines.filter((line) => line.kind === 'replicon').map((line) => line.text))
      .toEqual(enabled ? ['p1', 'p2', 'Plastid:chloroplast'] : []);
  }
  // One Worker serves every Generate. The page downloads the wheel when the
  // file is chosen, and the Worker downloads it again (a routed request
  // bypasses the HTTP cache), whether it boots cold or restores the served
  // snapshot (measured 2026-11-10: two downloads either way).
  expect((await getDiagramWorkerActivity(page)).constructions).toBe(1);
  const servedWheels = wheelResponses;
  expect(servedWheels).toHaveLength(2);
  for (const served of servedWheels) {
    const wheelPath = new URL(served.url).pathname.replace(/^\//, '');
    expect(served.sha256).toBe(createHash('sha256').update(readFileSync(join(repoRoot, wheelPath))).digest('hex'));
  }
  await testInfo.attach('browser-wheel.json', { body: JSON.stringify(servedWheels), contentType: 'application/json' });
  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    app.moveLinearRecordWithinRow(app.linearSeqs[0].uid, 1);
  });
  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  expect((await definitionLines(page)).filter(line => ['subtitle', 'replicon'].includes(line.kind))).toEqual([]);
  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    app.moveLinearRecordWithinRow(app.linearSeqs[1].uid, -1);
  });
  await page.locator('[data-linear-source-records] > summary').click();
  await page.locator('[data-linear-record-options]').first().locator('summary').first().click();
  await page.getByLabel('Subtitle / title for sequence 1', { exact: true }).fill('p1');
  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    app.setDefinitionLineStyleColor('replicon', '#ff0000');
    app.setDefinitionLineStyleWeight('replicon', 'bold');
    app.setDefinitionLineStyleSize('replicon', '15');
    app.setDefinitionLineStyleColor('subtitle', '#0000ff');
    app.setDefinitionLineStyleSize('subtitle', '11');
  });
  await show.check();
  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  const styled = await definitionLines(page);
  expect(styled.filter((line) => line.kind === 'subtitle')).toMatchObject([
    { text: 'p1', fill: '#0000ff', size: 11 }
  ]);
  expect(styled.filter((line) => line.kind === 'replicon')).toMatchObject([
    { text: 'p1', fill: '#ff0000', weight: 'bold', size: 15 },
    { text: 'p2', fill: '#ff0000', weight: 'bold', size: 15 },
    { text: 'Plastid:chloroplast', fill: '#ff0000', weight: 'bold', size: 15 }
  ]);
  // Save a draft with Replicon off while the committed preview still has it on.
  await show.uncheck();
  const download = page.waitForEvent('download');
  await evaluateWithRetainedPromise(page, async () => {
    window.__GBDRAW_APP__.sessionTitle = 'replicon-display';
    await window.__GBDRAW_APP__.saveSessionWithTitle();
  });
  const saved = await (await download).path();
  await page.reload();
  await waitForAppShell(page);
  await loadDefinitionSession(page, saved);
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.results.length)).toBe(1);
  expect(await definitionLines(page)).toEqual(styled);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.adv.linear_show_replicon)).toBe(false);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.linearSeqs[0].record_subtitle)).toBe('p1');
  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  expect((await definitionLines(page)).filter((line) => line.kind === 'replicon')).toEqual([]);
  expect((await definitionLines(page)).filter((line) => line.kind === 'subtitle')).toMatchObject([{ text: 'p1' }]);
  // An explicit clear returns to the file default, including after another load.
  await openLinearFileCards(page);
  await page.getByLabel('Subtitle / title for file 1').fill('File default');
  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    app.linearSeqs[0].record_subtitle = '';
  });
  expect(await page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.map(s => s.file_subtitle)))
    .toEqual(['File default', 'File default', 'File default', 'File default']);
  const clearedDownload = page.waitForEvent('download');
  await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.saveSessionWithTitle());
  const cleared = await (await clearedDownload).path();
  await page.reload();
  await waitForAppShell(page);
  await loadDefinitionSession(page, cleared);
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.length)).toBe(4);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.linearSeqs[0].record_subtitle)).toBe('');
  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  expect((await definitionLines(page)).filter((line) => line.kind === 'subtitle')).toMatchObject([{ text: 'File default' }]);
  await page.locator('[data-linear-source-card] input[type="file"]').first().setInputFiles({
    name: 'single.gb', mimeType: 'text/plain', buffer: Buffer.from(makeDefinitionGenbank('P1', '                     /plasmid="p1"\n'))
  });
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.length)).toBe(1);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.linearSeqs[0].record_subtitle)).toBe('');
});

for (const [fixture, locked] of [
  ['BGC0000708-BGC0000713.v40-schema5.json', true],
  ['lambda_basic_linear.v40-schema5.json', false],
  ['rendered-v27.v40-schema6.json.gz', false]
]) {
test(`Released Linear ${fixture} preserves Lock, subtitles, and preview until Generate`, async ({ page }, testInfo) => {
  test.setTimeout(120000);
  const fixturePath = join(repoRoot, 'tests/fixtures/sessions', fixture);
  const bytes = readFileSync(fixturePath);
  const session = JSON.parse(fixture.endsWith('.gz') ? gunzipSync(bytes) : bytes);
  // A released v40 fixture: the file keeps its own (pre-49) layout.
  const subtitles = session.renderRequest.records.map(record => record.presentation?.subtitle || '');
  await installDiagramRequestObserver(page);
  await openApp(page);
  await loadDefinitionSession(page, fixturePath);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.form.keep_definition_left_aligned)).toBe(locked);
  // Normal ingestion removes XML headers and adds editor metadata. Compare all
  // displayed primitives, text, and geometry instead of serialized SVG bytes.
  const previews = await page.evaluate(saved => {
    const snapshot = source => {
      const doc = new DOMParser().parseFromString(source, 'image/svg+xml');
      const attrs = ['transform', 'd', 'x', 'y', 'x1', 'y1', 'x2', 'y2', 'width', 'height',
        'viewBox', 'points', 'r', 'cx', 'cy', 'fill', 'stroke', 'stroke-width', 'style',
        'font-family', 'font-size', 'font-weight', 'font-style', 'text-anchor'];
      return [...doc.querySelectorAll('svg,g,path,text,tspan,line,rect,circle,ellipse,polygon,polyline')]
        .map(el => [el.tagName, el.tagName === 'text' ? el.textContent : '',
          attrs.map(attr => el.getAttribute(attr))]);
    };
    return [snapshot(saved), snapshot(window.__GBDRAW_APP__.currentResults()[0].content)];
  }, session.results[0].content);
  expect(previews[1]).toEqual(previews[0]);
  expect(await page.evaluate(() => window.__GBDRAW_DIAGRAM_RUNS__.length)).toBe(0);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.map(s => s.record_subtitle))).toEqual(subtitles);
  await page.evaluate(() => {
    window.__GBDRAW_APP__.adv.linear_show_replicon = false;
  });
  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  expect((await definitionLines(page)).filter(line => line.kind === 'subtitle').map(line => line.text)).toEqual(subtitles.filter(Boolean));
  expect((await definitionLines(page)).filter(line => line.kind === 'replicon')).toEqual([]);
  if (fixture.startsWith('BGC')) {
    expect(await page.evaluate(async () => {
      const { state } = await import('/gbdraw/web/js/state.js');
      return state.similarityAlignmentPlan.value?.schema;
    })).toBe(2);
    await page.evaluate(async () => {
      const app = window.__GBDRAW_APP__;
      app.adv.linear_accession_visibility = 'hide';
      app.adv.linear_length_visibility = 'hide';
      await app.setLinearRecordLayoutEnabled(true);
    });
    const measurements = [];
    for (const rows of [[1, 2, 3, 4, 5], [1, 1, 1, 2, 2], [1, 2, 2, 3, 4]]) {
      await page.evaluate(rows => {
        const app = window.__GBDRAW_APP__;
        app.linearSeqs.forEach((seq, index) => {
          app.setLinearRecordRow(seq.uid, rows[index]);
          seq.definition = rows[index] === 1 ? 'Streptomyces comparison' : 'Streptomyces sp.';
          seq.record_subtitle = rows[index] === 1 ? 'Reference cluster' : 'Target';
        });
      }, rows);
      for (const locked of [false, true]) {
        await page.getByRole('checkbox', { name: 'Lock Definition Column', exact: true }).setChecked(locked);
        expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
        const geometry = await measureDefinitionColumns(page);
        expect(geometry.headings).toHaveLength(new Set(rows).size);
        expectDefinitionColumns(geometry, locked, 20);
        expect(await page.evaluate(() => window.__GBDRAW_DIAGRAM_RUNS__.at(-1).layout.similarityAlignment.schema)).toBe(2);
        measurements.push({ rows, locked, ...geometry });
      }
    }
    writeFileSync(testInfo.outputPath('similarity-definition-measurements.json'), JSON.stringify(measurements, null, 2));
  }
});

}

const measureDefinitionColumns = (page) => page.evaluate(async () => {
    const host = document.createElement('div');
    host.style.cssText = 'position:absolute;left:-10000px;visibility:hidden';
    host.innerHTML = window.__GBDRAW_APP__.currentResults()[0].content;
    document.body.append(host);
    await document.fonts.ready;
    const svg = host.querySelector('svg');
    const box = el => {
      const b = el.getBBox(), m = svg.getCTM().inverse().multiply(el.getCTM());
      const left = new DOMPoint(b.x, b.y).matrixTransform(m).x;
      const right = new DOMPoint(b.x + b.width, b.y).matrixTransform(m).x;
      return { left, right, center: (left + right) / 2 };
    };
    const axes = [...svg.querySelectorAll('g[data-gbdraw-record-index]:not([data-gbdraw-definition-part])')].map(axis => {
      const line = axis.querySelector(':scope > line');
      if (!line) throw new Error('Missing displayed sequence axis');
      return { index: axis.dataset.gbdrawRecordIndex, translation: Number(axis.dataset.recordTranslationX),
        ...box(line) };
    });
    const headings = [...svg.querySelectorAll('g[data-gbdraw-role^="record-definition"]')].filter(g => g.querySelector(':scope > text[data-definition-line-kind="name"]')).map(g => ({
      index: g.dataset.gbdrawRecordIndex, ...box(g), lines: [...g.querySelectorAll('text')].map(box)
    }));
    const locals = [...svg.querySelectorAll('g[data-gbdraw-role="record-definition"]')]
      .filter(g => g.querySelector('text') && !g.querySelector(':scope > text[data-definition-line-kind="name"]'))
      .map(g => ({ index: g.dataset.gbdrawRecordIndex, ...box(g) }));
    host.remove();
    return { axes, headings, locals };
  });

const expectDefinitionColumns = (geometry, locked, gap) => {
  const { axes, headings, locals } = geometry;
  expect(headings.length).toBeGreaterThan(0);
  const coord = box => locked ? box.left : box.center;
  const first = headings[0];
  const firstAxis = axes.find(axis => axis.index === first.index);
  for (const heading of headings) {
    const sequence = axes.find(axis => axis.index === heading.index);
    const shift = locked ? 0 : sequence.left - firstAxis.left;
    expect(Math.abs(coord(heading) - coord(first) - shift)).toBeLessThanOrEqual(1);
    for (const line of heading.lines) {
      expect(Math.abs(coord(line) - coord(heading.lines[0]))).toBeLessThanOrEqual(1);
    }
    expect(sequence.left - heading.right).toBeGreaterThanOrEqual(gap - 1);
  }
  if (locked) {
    const nearestGap = Math.min(...axes.map(axis => axis.left))
      - Math.max(...headings.map(heading => heading.right));
    expect(nearestGap).toBeGreaterThanOrEqual(gap - 1);
    expect(nearestGap).toBeLessThanOrEqual(gap + 1);
  }
  for (const local of locals) {
    const sequence = axes.find(axis => axis.index === local.index);
    expect(Math.abs(local.center - sequence.center)).toBeLessThanOrEqual(1);
  }
};

test('Web fresh/reset Lock ON preserves explicit drafts, Result on Load, and regeneration', async ({ page }, testInfo) => {
  test.setTimeout(120000);
  await installDiagramRequestObserver(page);
  await openApp(page);
  const linearId = await showDrawing(page, { kind: 'linear' });
  const lock = page.getByRole('checkbox', { name: 'Lock Definition Column', exact: true });
  await expect(lock).toBeChecked();
  // PD-OI-024 revision 3: one text source feeds the help-tip and the
  // checkbox's accessible description instead of an always-on paragraph.
  await expect(lock).toHaveAttribute('aria-describedby', 'linear-definition-lock-help linear-definition-lock-timing');
  await expect(lock).toHaveAccessibleDescription(new RegExp(['ON aligns Linear definitions in a common left column',
    'OFF centers them in a common column width and follows row offsets'].join('.*')));
  const helpButton = page.locator('.help-tip > button[aria-describedby="linear-definition-lock-help"]');
  const tooltip = page.locator('[role="tooltip"]:not(.feature-hover-summary)');
  await expect(tooltip).toHaveCount(0);
  await lock.focus();
  await page.keyboard.press('Tab');
  await expect(helpButton).toBeFocused();
  await expect(tooltip).toContainText('ON aligns Linear definitions in a common left column');
  await page.keyboard.press('Escape');
  await expect(tooltip).toHaveCount(0);
  await helpButton.hover();
  await expect(tooltip).toBeVisible();
  await page.mouse.move(0, 0);
  await expect(tooltip).toHaveCount(0);
  await helpButton.click();
  await page.mouse.move(0, 0);
  await expect(tooltip).toBeVisible();
  await expect(lock).toBeChecked();
  await lock.focus();
  await expect(tooltip).toHaveCount(0);
  await lock.uncheck();
  await page.getByRole('button', { name: 'Reset Settings', exact: true }).click();
  await page.locator('[data-choice-prompt] [data-choice-prompt-action="reset"]').click();
  await expect(lock).toBeChecked();
  await page.locator('[data-linear-source-card] input[type="file"]').first().setInputFiles({
    name: 'definition-draft.gb', mimeType: 'text/plain',
    buffer: Buffer.from(makeDefinitionGenbank('A') + makeDefinitionGenbank('B', '', 60))
  });
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.length)).toBe(2);
  await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    Object.assign(app.form, { align_center: true, legend: 'none', show_gc: false, show_skew: false });
    await app.setLinearRecordLayoutEnabled(true);
    app.linearSeqs.forEach((seq, index) => app.setLinearRecordRow(seq.uid, index + 1));
    app.linearSeqs[0].definition = 'Aeromonas hydrophila';
    app.linearSeqs[1].definition = 'Short';
  });
  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  for (const locked of [false, true]) {
    const shown = await measureDefinitionColumns(page);
    const committedRequest = () => page.evaluate(async () => (await import('/gbdraw/web/js/services/config.js')).getCommittedCanonicalRenderRequest());
    await lock.setChecked(locked);
    // Lock is live (PD-OI-103 G1): the Result redraws without Generate, and
    // the committed request equals the one a Generate builds from the draft.
    await expect.poll(async () => (await committedRequest()).diagramOptions.configOverrides['canvas.linear.keep_definition_left_aligned']).toBe(locked);
    await settleLive(page);
    const before = await measureDefinitionColumns(page);
    expect(before).not.toEqual(shown);
    const requestBefore = await committedRequest();
    expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
    expect(await committedRequest()).toEqual(requestBefore);
    expect(await measureDefinitionColumns(page)).toEqual(before);
    await page.evaluate(() => { window.__GBDRAW_APP__.sessionTitle = 'definition-draft'; });
    const download = page.waitForEvent('download');
    expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.saveSessionWithTitle())).toMatchObject({ status: 'saved' });
    const savedPath = await (await download).path();
    const { readSavedSession, sessionFileOf } = await sessionDocuments();
    const saved = await readSavedSession(new Blob([readFileSync(savedPath)]));
    expect(savedDrawing(saved, linearId).config.form.keep_definition_left_aligned).toBe(locked);
    expect(shownSavedDrawing(saved).renderRequest).toEqual(requestBefore);
    // The untouched Circular drawing has no file, changed setting, edit, or
    // Result, so Save does not write it (PD-OI-090 〔Save と Load〕, R16-8);
    // a Load names a value by the drawing's place in `drawings`.
    expect(saved.drawings.map((drawing) => drawing.id)).toEqual([linearId]);
    const linearAt = saved.drawings.findIndex((drawing) => drawing.id === linearId);
    await page.reload();
    await waitForAppShell(page);
    await loadDefinitionSession(page, savedPath);
    await expect(lock).toBeChecked({ checked: locked });
    expect(await measureDefinitionColumns(page)).toEqual(before);
    expect(await page.evaluate(() => window.__GBDRAW_DIAGRAM_RUNS__.length)).toBe(0);
    expect(await page.evaluate(async () => (await import('/gbdraw/web/js/services/config.js')).getCommittedCanonicalRenderRequest())).toEqual(requestBefore);
    expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
    const regenerated = await measureDefinitionColumns(page);
    writeFileSync(testInfo.outputPath(`roundtrip-${locked}.json`), JSON.stringify(regenerated, null, 2));
    expectDefinitionColumns(regenerated, locked, 20);
    expect(await page.evaluate(() => window.__GBDRAW_DIAGRAM_RUNS__.at(-1).diagramOptions.configOverrides[
      'canvas.linear.keep_definition_left_aligned'
    ])).toBe(locked);
    // A stored value that is not a boolean is not a refusal class (receipt
    // 〔拒否〕): Load lists it with the value it uses (BA-D25), and Cancel keeps
    // the current work. A null holds nothing: it loads with no row (E-OD06),
    // so it goes last.
    for (const malformed of ['false', 0, {}, null]) {
      const invalid = structuredClone(saved);
      savedDrawing(invalid, linearId).config.form.keep_definition_left_aligned = malformed;
      const stable = await measureDefinitionColumns(page);
      const runs = await page.evaluate(() => window.__GBDRAW_DIAGRAM_RUNS__.length);
      const pending = evaluateWithRetainedPromise(page, async raw => {
        const result = await window.__GBDRAW_APP__.importSession({
          target: { files: [new File([Uint8Array.from(atob(raw), (character) => character.charCodeAt(0))], 'malformed.gbdraw')], value: 'selected' }
        });
        return { status: result.status, error: result.error };
      }, Buffer.from(await (await sessionFileOf(invalid)).arrayBuffer()).toString('base64'));
      if (malformed === null) {
        // A null reads like an omission, the historical OFF (importSessionDocument).
        expect((await pending).status).toBe('ok');
        await expect(lock).toBeChecked({ checked: false });
        continue;
      }
      const stored = typeof malformed === 'string' ? malformed : JSON.stringify(malformed);
      await answerLoadRepairs(page, [`Lock Definition Column: the saved value "${stored}" cannot be used; true is used instead.`], 'cancel',
        { details: [`drawings[${linearAt}].config.form.keep_definition_left_aligned = "${stored}"`] });
      expect((await pending).status).toBe('canceled');
      await expect(lock).toBeChecked({ checked: locked });
      expect(await measureDefinitionColumns(page)).toEqual(stable);
      expect(await page.evaluate(() => window.__GBDRAW_DIAGRAM_RUNS__.length)).toBe(runs);
    }
  }
  const beforeReset = await measureDefinitionColumns(page);
  await lock.uncheck();
  await page.getByRole('button', { name: 'Reset Settings', exact: true }).click();
  await page.locator('[data-choice-prompt] [data-choice-prompt-action="reset"]').click();
  await expect(lock).toBeChecked();
  expect(await measureDefinitionColumns(page)).toEqual(beforeReset);
  await page.setViewportSize({ width: 390, height: 844 });
  // Generate showed the Preview pane; the Lock help tip is in Settings.
  await showPhonePane(page, 'settings');
  await helpButton.scrollIntoViewIfNeeded();
  await helpButton.click();
  await expect(tooltip).toContainText('ON aligns Linear definitions in a common left column');
  // The tip sits beside the checkbox label; capture the row that holds both.
  await helpButton.locator('xpath=ancestor::div[1]').screenshot({ path: testInfo.outputPath('definition-lock-help.png') });
});

test('Linear Lock Definition Column measures single, shared, and mixed rows after unequal translations', async ({ page }, testInfo) => {
  test.setTimeout(120000);
  await openApp(page);
  await showDrawing(page, { kind: 'linear' });
  const source = ['A', 'B', 'C', 'D'].map((id, index) =>
    makeDefinitionGenbank(id, `                     /plasmid="${id}"\n`, 100 - 20 * index)).join('');
  await page.locator('[data-linear-source-card] input[type="file"]').first().setInputFiles({
    name: 'definition-rows.gb', mimeType: 'text/plain', buffer: Buffer.from(source)
  });
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.length)).toBe(4);
  await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    Object.assign(app.form, { legend: 'none', show_gc: false, show_skew: false, show_labels_linear: 'none' });
    Object.assign(app.adv, { linear_show_replicon: true, linear_accession_visibility: 'hide', linear_length_visibility: 'hide' });
    await app.setLinearRecordLayoutEnabled(true);
    const { state } = await import('/gbdraw/web/js/state.js');
    state.activeDrawing().unmanagedConfigOverrides['canvas.linear.definition_gap'] = 37;
    state.linearRecordTranslations.value = app.linearSeqs.map((seq, index) => ({
      recordKey: seq.uid, x: [-85, 40, -35, 75][index], y: 0
    }));
  });
  const measurements = [];
  for (const rows of [[1, 2, 3, 4], [1, 1, 2, 2], [1, 2, 2, 3]]) {
    await page.evaluate(rows => {
      const app = window.__GBDRAW_APP__;
      app.linearSeqs.forEach((seq, index) => {
        app.setLinearRecordRow(seq.uid, rows[index]);
        seq.definition = rows[index] === 1 ? 'Aeromonas hydrophila' : 'Aeromonas sp.';
        seq.record_subtitle = rows[index] === 1 ? 'A1' : 'B';
      });
    }, rows);
    for (const centered of [false, true]) {
      await page.evaluate(centered => { window.__GBDRAW_APP__.form.align_center = centered; }, centered);
      for (const locked of [false, true]) {
        await page.getByRole('checkbox', { name: 'Lock Definition Column', exact: true }).setChecked(locked);
        expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
        const geometry = await measureDefinitionColumns(page);
        expect(geometry.axes.map(axis => axis.translation)).toEqual([-85, 40, -35, 75]);
        expect(geometry.headings).toHaveLength(new Set(rows).size);
        const shared = new Set(rows).size < rows.length;
        expect(geometry.locals).toHaveLength(shared ? 4 : 0);
        for (const heading of geometry.headings) expect(heading.lines).toHaveLength(shared ? 2 : 3);
        expectDefinitionColumns(geometry, locked, 37);
        measurements.push({ rows, centered, locked, ...geometry });
      }
    }
  }
  writeFileSync(testInfo.outputPath('definition-column-measurements.json'), JSON.stringify(measurements, null, 2));
  const beforeSave = await measureDefinitionColumns(page);
  writeFileSync(testInfo.outputPath('locked-definition.svg'), await page.evaluate(() => window.__GBDRAW_APP__.currentResults()[0].content));
  await page.evaluate(() => { window.__GBDRAW_APP__.sessionTitle = 'translated-definition-columns'; });
  const download = page.waitForEvent('download');
  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.saveSessionWithTitle())).toMatchObject({ status: 'saved' });
  const saved = await (await download).path();
  await page.reload();
  await waitForAppShell(page);
  await loadDefinitionSession(page, saved);
  expect(await measureDefinitionColumns(page)).toEqual(beforeSave);
  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  expect(await measureDefinitionColumns(page)).toEqual(beforeSave);
});

const linearRecordCard = (page, uid) => (
  page.locator(`[data-linear-record-card="${uid}"]`)
);

const linearComparisonBoundary = (page, upperRow, lowerRow) => (
  page.locator(`[data-linear-comparison-boundary="${upperRow}->${lowerRow}"]`)
);

const linearComparisonPair = (page, edgeKey) => (
  page.locator(`fieldset[data-edge-key="${edgeKey}"]`)
);

const linearSelectedPairs = (page) => (
  page.locator('details[data-linear-comparison-disclosure="selected-pairs"]')
);

const openLinearSelectedPairs = async (page) => {
  const details = linearSelectedPairs(page);
  await expect(details).toHaveCount(1);
  if (!await details.evaluate((element) => element.open)) {
    await details.locator(':scope > summary').press('Enter');
  }
  await expect(details).toHaveAttribute('open', '');
  return details;
};

// The Raw LOSAT filename sits in a closed "File name" disclosure of its pair row.
const openRawFilename = async (rawResult) => {
  const details = rawResult.locator('details');
  if (!await details.evaluate((element) => element.open)) {
    await details.locator('summary').click();
  }
  await expect(details).toHaveAttribute('open', '');
};
const expectExactEdgeKeys = async (container, expectedKeys) => {
  const pairs = container.locator('fieldset[data-edge-key]');
  await expect(pairs).toHaveCount(expectedKeys.length);
  const actualKeys = await pairs.evaluateAll((elements) => (
    elements.map((element) => element.dataset.edgeKey)
  ));
  expect(new Set(actualKeys).size).toBe(actualKeys.length);
  expect([...actualKeys].sort()).toEqual([...expectedKeys].sort());
};

const focusLastTabStop = async (container) => {
  await container.evaluate((element) => {
    const candidates = [...element.querySelectorAll(
      'a[href], button, input, select, textarea, [tabindex]'
    )].filter((candidate) => (
      !candidate.disabled &&
      candidate.tabIndex >= 0 &&
      candidate.getClientRects().length > 0
    ));
    const target = candidates.at(-1);
    if (!target) throw new Error('Expected at least one tab stop.');
    target.focus();
  });
};

const installDiagramRequestObserver = async (page) => {
  await page.addInitScript(() => {
    window.__GBDRAW_DIAGRAM_RUNS__ = [];
    window.__GBDRAW_RUNTIME_URLS__ = { fetches: [], workers: [] };
    const nativeFetch = window.fetch.bind(window);
    window.fetch = (...args) => {
      window.__GBDRAW_RUNTIME_URLS__.fetches.push(String(args[0]?.url || args[0] || ''));
      return nativeFetch(...args);
    };
    const NativeWorker = window.Worker;
    window.Worker = new Proxy(NativeWorker, {
      construct(target, args) {
        const worker = Reflect.construct(target, args, target);
        const workerUrl = String(args[0] || '');
        window.__GBDRAW_RUNTIME_URLS__.workers.push(workerUrl);
        if (workerUrl.includes('diagram-generation-worker.js')) {
          const nativePostMessage = worker.postMessage.bind(worker);
          worker.postMessage = (message, transfer) => {
            if (message?.type === 'run' && message?.payload?.request) {
              window.__GBDRAW_DIAGRAM_RUNS__.push(
                JSON.parse(JSON.stringify(message.payload.request))
              );
            }
            if (transfer === undefined) return nativePostMessage(message);
            return nativePostMessage(message, transfer);
          };
        }
        return worker;
      }
    });
  });
};

test('Pairwise pointer feedback commits selection and preserves keyboard focus', async ({ page }) => {
  await openApp(page, { waitForPalette: false });

  await showDrawing(page, { kind: 'linear' });
  await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    const { admitLegacyImportedResults, createLegacyImportResultSource } = await import(
      '/gbdraw/web/js/services/svg-result-ingestion.js'
    );
    const committed = admitLegacyImportedResults(createLegacyImportResultSource([{
      name: 'pairwise-selection.svg',
      content: `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 100 80">
        <path data-gbdraw-pairwise-match-id="match-1" data-match-kind="orthogroup"
          data-orthogroup-id="og-1"
          data-query-record-id="query" data-subject-record-id="subject"
          data-qstart="1" data-qend="20" data-sstart="5" data-send="24"
          fill="#94a3b8" d="M 5 20 L 25 20 L 25 60 L 5 60 Z" />
        <path data-gbdraw-pairwise-match-id="match-2" data-match-kind="orthogroup"
          data-orthogroup-id="og-1" fill="#94a3b8"
          d="M 35 20 L 50 20 L 50 60 L 35 60 Z" />
        <path data-gbdraw-pairwise-match-id="match-3" data-match-kind="orthogroup"
          data-orthogroup-id="og-2" fill="#94a3b8"
          d="M 60 20 L 75 20 L 75 60 L 60 60 Z" />
        <path data-gbdraw-pairwise-match-id="match-4" data-match-kind="pairwise"
          data-orthogroup-id="og-1"
          fill="#94a3b8" d="M 82 20 L 95 20 L 95 60 L 82 60 Z" />
      </svg>`
    }]), { displayChecks: null });
    app.results.splice(0, app.results.length, committed[0]);
    app.selectedResultIndex = 0;
  });

  const firstOgMatch = page.getByRole('button', { name: 'Pairwise match 1', exact: true });
  const secondOgMatch = page.getByRole('button', { name: 'Pairwise match 2', exact: true });
  const otherOgMatch = page.getByRole('button', { name: 'Pairwise match 3', exact: true });
  const pairwiseMatch = page.getByRole('button', { name: 'Pairwise match 4', exact: true });
  await expect(firstOgMatch).toBeVisible();

  await page.evaluate(() => {
    const button = document.createElement('button');
    button.id = 'match-focus-modality-probe';
    button.textContent = 'focus';
    button.style.cssText = 'position:fixed;top:0;left:0;z-index:99999;padding:8px';
    document.body.appendChild(button);
  });
  await page.locator('#match-focus-modality-probe').click();
  await page.locator('#match-focus-modality-probe').evaluate((button) => button.remove());
  await firstOgMatch.evaluate((element) => element.focus());
  expect(await firstOgMatch.evaluate((element) => ({
    focused: element === document.activeElement,
    focusVisible: element.matches(':focus-visible'),
    outlineStyle: getComputedStyle(element).outlineStyle
  }))).toEqual({ focused: true, focusVisible: false, outlineStyle: 'none' });

  await firstOgMatch.dispatchEvent('pointerdown', {
    bubbles: true,
    button: 0,
    isPrimary: true,
    pointerId: 1,
    pointerType: 'mouse'
  });
  const pendingStyle = await firstOgMatch.evaluate((element) => {
    const style = getComputedStyle(element);
    return {
      outlineStyle: style.outlineStyle,
      stroke: style.stroke
    };
  });
  expect(pendingStyle).toEqual({
    outlineStyle: 'none',
    stroke: 'rgb(245, 158, 11)'
  });
  await expect(firstOgMatch).toHaveClass(/\bgbdraw-match-pending\b/);
  await expect(firstOgMatch).not.toHaveClass(/\bgbdraw-match-selected\b/);
  await expect(page.getByRole('dialog', { name: 'Pairwise match details' })).toHaveCount(0);
  await firstOgMatch.dispatchEvent('pointercancel', {
    bubbles: true,
    button: 0,
    isPrimary: true,
    pointerId: 1,
    pointerType: 'mouse'
  });
  await expect(firstOgMatch).not.toHaveClass(/\bgbdraw-match-pending\b/);

  await firstOgMatch.dispatchEvent('pointerdown', {
    bubbles: true,
    button: 0,
    isPrimary: true,
    pointerId: 2,
    pointerType: 'mouse'
  });
  await otherOgMatch.dispatchEvent('pointerdown', {
    bubbles: true,
    button: 0,
    isPrimary: true,
    pointerId: 3,
    pointerType: 'mouse'
  });
  await expect(firstOgMatch).not.toHaveClass(/\bgbdraw-match-pending\b/);
  await expect(otherOgMatch).toHaveClass(/\bgbdraw-match-pending\b/);
  await otherOgMatch.dispatchEvent('pointerup', {
    bubbles: true,
    button: 0,
    isPrimary: true,
    pointerId: 3,
    pointerType: 'mouse'
  });
  await expect(otherOgMatch).not.toHaveClass(/\bgbdraw-match-pending\b/);
  await otherOgMatch.dispatchEvent('pointerdown', {
    bubbles: true,
    button: 0,
    isPrimary: true,
    pointerId: 4,
    pointerType: 'mouse'
  });
  await otherOgMatch.dispatchEvent('pointercancel', {
    bubbles: true,
    button: 0,
    isPrimary: true,
    pointerId: 4,
    pointerType: 'mouse'
  });
  await expect(otherOgMatch).not.toHaveClass(/\bgbdraw-match-pending\b/);

  await firstOgMatch.dispatchEvent('click', { bubbles: true });

  await expect(page.getByRole('dialog', { name: 'Pairwise match details' })).toBeVisible();
  await expect(firstOgMatch).toHaveClass(/\bgbdraw-match-selected\b/);
  await expect(secondOgMatch).toHaveClass(/\bgbdraw-match-selected\b/);
  await expect(otherOgMatch).not.toHaveClass(/\bgbdraw-match-selected\b/);
  await expect(pairwiseMatch).not.toHaveClass(/\bgbdraw-match-selected\b/);

  await page.getByRole('button', { name: 'Close match popup' }).click();
  await expect(page.getByRole('dialog', { name: 'Pairwise match details' })).toHaveCount(0);
  await expect(firstOgMatch).not.toHaveClass(/\bgbdraw-match-selected\b/);
  await expect(secondOgMatch).not.toHaveClass(/\bgbdraw-match-selected\b/);

  await firstOgMatch.focus();
  await page.keyboard.press('Shift+Tab');
  await page.keyboard.press('Tab');
  await expect(firstOgMatch).toBeFocused();
  const keyboardFocusStyle = await firstOgMatch.evaluate((element) => {
    const style = getComputedStyle(element);
    return {
      focusVisible: element.matches(':focus-visible'),
      outlineColor: style.outlineColor,
      outlineStyle: style.outlineStyle,
      outlineWidth: style.outlineWidth
    };
  });
  expect(keyboardFocusStyle).toEqual({
    focusVisible: true,
    outlineColor: 'rgb(37, 99, 235)',
    outlineStyle: 'solid',
    outlineWidth: '2px'
  });
  await firstOgMatch.press('Enter');
  await expect(page.getByRole('dialog', { name: 'Pairwise match details' })).toBeVisible();
  await expect(firstOgMatch).toHaveClass(/\bgbdraw-match-selected\b/);
  await expect.poll(() => firstOgMatch.evaluate((element) => getComputedStyle(element).outlineStyle))
    .toBe('solid');
  await page.getByRole('button', { name: 'Close match popup' }).click();

  await pairwiseMatch.focus();
  await pairwiseMatch.press('Space');
  await expect(page.getByRole('dialog', { name: 'Pairwise match details' })).toBeVisible();
  await expect(pairwiseMatch).toHaveClass(/\bgbdraw-match-selected\b/);
  await expect(firstOgMatch).not.toHaveClass(/\bgbdraw-match-selected\b/);
  await expect(secondOgMatch).not.toHaveClass(/\bgbdraw-match-selected\b/);
});

test('Linear record rows and N-to-M comparison batches remain keyed by sequence uid', async ({ page }) => {
  await openApp(page, { waitForPalette: false });

  await showDrawing(page, { kind: 'linear' });
  const setup = await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    app.addLinearSeq();
    app.addLinearSeq();
    app.addLinearSeq();
    app.files.linearCanonicalComparisons = [{ id: 'stale' }];
    app.losatCacheInfo = [
      { edgeKey: 'stale->edge', key: 'linear-cache' },
      { key: 'circular-cache' }
    ];
    app.setLinearRecordLayoutEnabled(true);
    app.setLinearRecordRow(app.linearSeqs[0].uid, 1);
    app.setLinearRecordRow(app.linearSeqs[1].uid, 1);
    app.setLinearRecordRow(app.linearSeqs[2].uid, 2);
    app.setLinearRecordRow(app.linearSeqs[3].uid, 2);
    await app.setLinearComparisonGlobalAction('losat');
    return {
      uids: app.linearSeqs.map((item) => item.uid),
      tokens: app.linearLayoutTokens,
      comparisonMode: app.linearComparisonPlan.mode,
      uniqueUids: new Set(app.linearSeqs.map((item) => item.uid)).size,
      canonicalComparisonCount: app.files.linearCanonicalComparisons.length,
      cacheInfo: app.losatCacheInfo.map((entry) => entry.key)
    };
  });

  const [uidA, uidB, uidC, uidD] = setup.uids;
  const crossProductEdgeKeys = [
    `${uidA}->${uidC}`, `${uidA}->${uidD}`,
    `${uidB}->${uidC}`, `${uidB}->${uidD}`
  ];
  const boundary = linearComparisonBoundary(page, 1, 2);

  expect(setup.tokens).toEqual(['#1@1', '#2@1', '#3@2', '#4@2']);
  expect(setup.comparisonMode).toBe('adjacent');
  expect(setup.uniqueUids).toBe(4);
  expect(setup.canonicalComparisonCount).toBe(0);
  expect(setup.cacheInfo).toEqual(['circular-cache']);
  const advancedComparison = page.locator(
    'details[data-linear-comparison-disclosure="advanced"]'
  );
  await advancedComparison.locator(':scope > summary').press('Enter');
  await expect(page.getByRole('spinbutton', {
    name: /^Linear record row for #\d+ /
  })).toHaveCount(4);
  await expect(page.locator('[data-linear-source-card]')).toHaveCount(4);
  await expect(page.locator('[data-linear-comparison-boundary]')).toHaveCount(1);
  await expectExactEdgeKeys(boundary, crossProductEdgeKeys);

  await openLinearSelectedPairs(page);
  const editedPair = linearComparisonPair(page, `${uidA}->${uidC}`);
  await editedPair.getByRole('radio', { name: 'Upload BLAST TSV' }).check();
  const materialized = await page.evaluate(() => ({
    mode: window.__GBDRAW_APP__.linearComparisonPlan.mode,
    edges: window.__GBDRAW_APP__.linearComparisonPlan.edges
      .filter((edge) => edge.included)
      .map((edge) => [
        `${edge.queryUid}->${edge.subjectUid}`,
        edge.source
      ])
  }));
  expect(materialized.mode).toBe('selected');
  expect(Object.fromEntries(materialized.edges)).toEqual({
    [`${uidA}->${uidC}`]: 'upload',
    [`${uidA}->${uidD}`]: 'losat',
    [`${uidB}->${uidC}`]: 'losat',
    [`${uidB}->${uidD}`]: 'losat'
  });

  await page.getByRole('button', {
    name: 'All adjacent-row pairs (cross-product)', exact: true
  }).click();
  await expectExactEdgeKeys(boundary, crossProductEdgeKeys);
  const state = await page.evaluate(() => ({
    comparisonMode: window.__GBDRAW_APP__.linearComparisonPlan.mode,
    comparisonCount: window.__GBDRAW_APP__.linearComparisonPlan.edges
      .filter((item) => item.included).length,
    endpoints: window.__GBDRAW_APP__.linearComparisonPlan.edges
      .filter((item) => item.included)
      .map((item) => [item.queryUid, item.subjectUid])
  }));
  expect(state.comparisonMode).toBe('selected');
  expect(state.comparisonCount).toBe(4);
  expect(new Set(state.endpoints.map((pair) => pair.join('->'))).size).toBe(4);

  const globalComparisonControls = page.getByRole('group', {
    name: 'Set all adjacent comparisons'
  });
  await expect(globalComparisonControls.getByRole('button', {
    name: 'Set no comparison'
  })).toBeVisible();
  await expect(globalComparisonControls.getByRole('button', {
    name: 'Run LOSAT for all adjacent pairs'
  })).toBeVisible();
  await expect(globalComparisonControls.getByRole('button', {
    name: 'Upload BLAST TSV for all adjacent pairs'
  })).toBeVisible();
  await globalComparisonControls.getByRole('button', {
    name: 'Set no comparison'
  }).click();
  const optedOut = await page.evaluate(() => ({
    mode: window.__GBDRAW_APP__.linearComparisonPlan.mode,
    retainedDrafts: window.__GBDRAW_APP__.linearComparisonPlan.edges.length,
    resolvedEdges: window.__GBDRAW_APP__.linearComparisonResolution.edges.length
  }));
  expect(optedOut).toEqual({ mode: 'none', retainedDrafts: 4, resolvedEdges: 0 });
  await expect(page.getByRole('group', { name: 'LOSAT Mode' })).toHaveCount(0);
  await expect(page.getByRole('combobox', { name: 'LOSATP mode' })).toHaveCount(0);
});

test('Linear records precede comparison pairs in DOM and keyboard order at narrow width', async ({ page }) => {
  await page.setViewportSize({ width: 390, height: 844 });
  await openApp(page, { waitForPalette: false });

  await showDrawing(page, { kind: 'linear' });
  const uids = await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    while (app.linearSeqs.length < 5) app.addLinearSeq();
    app.linearSeqs.forEach((sequence, index) => {
      sequence.definition = `Timeline record ${index + 1}`;
    });
    await app.setLinearComparisonGlobalAction('losat');
    return app.linearSeqs.map((sequence) => sequence.uid);
  });
  const edgeKeys = uids.slice(0, -1).map((uid, index) => `${uid}->${uids[index + 1]}`);
  const expectedTimelineTokens = [
    ...uids.map((uid) => `record:${uid}`),
    ...uids.slice(0, -1).map((_, index) => `boundary:${index + 1}->${index + 2}`)
  ];

  const sources = page.locator('[data-linear-source-card]');
  const boundaries = page.locator('[data-linear-comparison-boundary]');
  await expect(sources).toHaveCount(5);
  await expect(boundaries).toHaveCount(4);
  expect(await boundaries.evaluateAll((elements) => (
    elements.map((element) => element.dataset.linearComparisonBoundary)
  ))).toEqual(['1->2', '2->3', '3->4', '4->5']);
  const timelineTokens = await page.locator(
    '[data-linear-record-card], [data-linear-comparison-boundary]'
  ).evaluateAll((elements) => elements.map((element) => (
    element.dataset.linearRecordCard
      ? `record:${element.dataset.linearRecordCard}`
      : `boundary:${element.dataset.linearComparisonBoundary}`
  )));
  expect(timelineTokens).toEqual(expectedTimelineTokens);
  for (let index = 0; index < edgeKeys.length; index += 1) {
    await expectExactEdgeKeys(linearComparisonBoundary(page, index + 1, index + 2), [edgeKeys[index]]);
  }

  const recordList = page.locator('[data-linear-record-list]');
  await expect(recordList.locator('[data-linear-comparison-boundary]')).toHaveCount(0);
  await expect(recordList.locator('[data-edge-key]')).toHaveCount(0);
  await expect(linearSelectedPairs(page)).not.toHaveAttribute('open', '');

  await focusLastTabStop(linearRecordCard(page, uids[0]));
  await page.keyboard.press('Tab');
  expect(await page.evaluate(() => ({
    edgeKey: document.activeElement?.closest('[data-edge-key]')?.dataset.edgeKey || '',
    recordUid: document.activeElement?.closest('[data-linear-record-card]')
      ?.dataset.linearRecordCard || ''
  }))).toMatchObject({ edgeKey: '' });

  await page.getByRole('button', { name: 'Add sequence' }).last().focus();
  const focusTrail = [];
  for (let step = 0; step < 5; step += 1) {
    await page.keyboard.press('Tab');
    focusTrail.push(await page.evaluate(() => ({
      edgeKey: document.activeElement?.closest('[data-edge-key]')?.dataset.edgeKey || '',
      command: document.activeElement?.getAttribute('aria-label') || ''
    })));
    if (focusTrail.at(-1).command === 'Set no comparison') break;
  }
  expect(focusTrail.some((entry) => entry.edgeKey)).toBe(false);
  expect(focusTrail.at(-1).command).toBe('Set no comparison');

  const overflow = await page.locator('.settings-pane').evaluate((settingsPane) => {
    const comparison = settingsPane.querySelector('[data-linear-comparison-card]');
    return {
      paneClientWidth: settingsPane.clientWidth,
      paneScrollWidth: settingsPane.scrollWidth,
      comparisonClientWidth: comparison?.clientWidth || 0,
      comparisonScrollWidth: comparison?.scrollWidth || 0
    };
  });
  expect(overflow.paneScrollWidth).toBeLessThanOrEqual(overflow.paneClientWidth + 1);
  expect(overflow.comparisonScrollWidth).toBeLessThanOrEqual(
    overflow.comparisonClientWidth + 1
  );
});

test('Linear region controls do not overlap at supported sidebar widths', async ({ page }) => {
  await openApp(page, { waitForPalette: false });
  await showDrawing(page, { kind: 'linear' });

  const recordOptions = page.locator('details[data-linear-record-options]').first();
  await expect(recordOptions).toHaveCount(1);
  if (!await recordOptions.evaluate((element) => element.open)) {
    await recordOptions.locator(':scope > summary').press('Enter');
  }
  await expect(recordOptions).toHaveAttribute('open', '');

  const recordSelector = page.getByRole('combobox', {
    name: 'Record selector for sequence 1', exact: true
  });
  const reverseComplement = page.getByRole('checkbox', {
    name: 'Reverse complement for sequence 1', exact: true
  });
  await expect(recordSelector).toBeVisible();
  await expect(reverseComplement).toBeVisible();

  for (const width of [320, 240]) {
    await page.evaluate((sidebarWidth) => {
      window.__GBDRAW_APP__.sidebarWidth = sidebarWidth;
    }, width);
    await expect.poll(
      () => page.evaluate(() => window.__GBDRAW_APP__.sidebarWidth)
    ).toBe(width);

    const [selectorGeometry, reverseGeometry] = await Promise.all([
      recordSelector.evaluate((select) => {
        const cell = select.parentElement;
        const grid = cell?.parentElement;
        const bounds = (element) => {
          const rect = element?.getBoundingClientRect();
          return rect ? {
            x: rect.x, y: rect.y, width: rect.width, height: rect.height
          } : null;
        };
        return { control: bounds(select), cell: bounds(cell), grid: bounds(grid) };
      }),
      reverseComplement.evaluate((checkbox) => {
        let label = checkbox.parentElement;
        while (label && String(label.tagName || '').toLowerCase() !== 'label') {
          label = label.parentElement;
        }
        const rect = label?.getBoundingClientRect();
        return {
          label: rect ? {
            x: rect.x, y: rect.y, width: rect.width, height: rect.height
          } : null,
          clientWidth: label?.clientWidth || 0,
          scrollWidth: label?.scrollWidth || 0
        };
      })
    ]);
    const selectorBox = selectorGeometry.control;
    const selectorCellBox = selectorGeometry.cell;
    const gridBox = selectorGeometry.grid;
    const reverseBox = reverseGeometry.label;
    expect(selectorBox).not.toBeNull();
    expect(selectorCellBox).not.toBeNull();
    expect(gridBox).not.toBeNull();
    expect(reverseBox).not.toBeNull();
    const intersects = (
      selectorBox.x < reverseBox.x + reverseBox.width
      && selectorBox.x + selectorBox.width > reverseBox.x
      && selectorBox.y < reverseBox.y + reverseBox.height
      && selectorBox.y + selectorBox.height > reverseBox.y
    );
    expect(intersects, `Region controls overlap at ${width}px`).toBe(false);
    expect(selectorBox.x).toBeGreaterThanOrEqual(selectorCellBox.x - 1);
    expect(selectorBox.x + selectorBox.width).toBeLessThanOrEqual(
      selectorCellBox.x + selectorCellBox.width + 1
    );
    expect(reverseGeometry.scrollWidth).toBeLessThanOrEqual(
      reverseGeometry.clientWidth + 1
    );
    expect(selectorCellBox.x).toBeGreaterThanOrEqual(gridBox.x - 1);
    expect(reverseBox.x + reverseBox.width).toBeLessThanOrEqual(
      gridBox.x + gridBox.width + 1
    );
  }
});

test('Selected pairs focuses Add and repairs an unplaced draft in its boundary', async ({ page }) => {
  await openApp(page, { waitForPalette: false });

  await showDrawing(page, { kind: 'linear' });
  const uids = await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    app.addLinearSeq();
    app.addLinearSeq();
    app.linearSeqs.forEach((sequence, index) => {
      sequence.definition = `Advanced record ${index + 1}`;
    });
    await app.setLinearComparisonGlobalAction('losat');
    app.clearSelectedLinearComparisons();
    return app.linearSeqs.map((sequence) => sequence.uid);
  });
  const [uidA, uidB, uidC] = uids;
  await openLinearSelectedPairs(page);
  await page.getByRole('button', { name: 'Add pair', exact: true }).click();

  const addedPair = linearComparisonPair(page, `${uidA}->${uidB}`);
  await expect(addedPair).toBeVisible();
  expect(await addedPair.evaluate((element) => element.contains(document.activeElement))).toBe(true);
  expect(await page.evaluate(() => ({
    mode: window.__GBDRAW_APP__.linearComparisonPlan.mode,
    included: window.__GBDRAW_APP__.linearComparisonPlan.edges.filter((edge) => edge.included).length
  }))).toEqual({ mode: 'selected', included: 1 });

  await page.evaluate(({ queryUid, subjectUid }) => {
    const app = window.__GBDRAW_APP__;
    app.linearComparisonPlan.mode = 'selected';
    // A Session may hold a draft id with spaces (it is only trimmed): the ids its name references stay one token each.
    app.linearComparisonPlan.edges.splice(0, app.linearComparisonPlan.edges.length, {
      id: 'non-adjacent browser draft',
      queryUid,
      subjectUid,
      included: true,
      fileActive: false,
      losatFilenameActive: false,
      source: 'losat',
      file: null,
      losatFilename: ''
    });
  }, { queryUid: uidA, subjectUid: uidC });

  await expect(linearComparisonPair(page, `${uidA}->${uidC}`)).toHaveCount(0);
  const unplacedDraft = page.locator(
    '[data-linear-unplaced-draft="non-adjacent browser draft"]'
  );
  await expect(unplacedDraft).toBeVisible();
  await expect(unplacedDraft).toContainText(/adjacent (display )?rows/i);
  await unplacedDraft.getByRole('combobox', {
    name: 'Unplaced draft To record for comparison non-adjacent browser draft',
    exact: true
  }).selectOption(uidB);

  await expect(unplacedDraft).toHaveCount(0);
  await expectExactEdgeKeys(linearComparisonBoundary(page, 1, 2), [`${uidA}->${uidB}`]);
  await expect(addedPair.getByRole('radio', { name: 'Run LOSAT' })).toBeChecked();
  expect(await page.evaluate(() => ({
    valid: window.__GBDRAW_APP__.linearComparisonResolution.valid,
    edgeKeys: window.__GBDRAW_APP__.linearComparisonResolution.edges.map((edge) => edge.edgeKey)
  }))).toEqual({ valid: true, edgeKeys: [`${uidA}->${uidB}`] });
});

test('Comparison card actions target the active owner of duplicate directional drafts', async ({ page }) => {
  await openApp(page, { waitForPalette: false });

  await showDrawing(page, { kind: 'linear' });
  const [uidA, uidB] = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    app.addLinearSeq();
    const [first, second] = app.linearSeqs;
    app.linearComparisonPlan.mode = 'selected';
    app.linearComparisonPlan.defaultSource = 'losat';
    app.linearComparisonPlan.edges.splice(0, app.linearComparisonPlan.edges.length,
      {
        id: 'inactive-first-duplicate', queryUid: first.uid, subjectUid: second.uid,
        included: false, fileActive: false, losatFilenameActive: false,
        source: 'losat', file: null, losatFilename: 'inactive-first.tsv'
      },
      {
        id: 'active-second-duplicate', queryUid: first.uid, subjectUid: second.uid,
        included: true, fileActive: false, losatFilenameActive: true,
        source: 'losat', file: null, losatFilename: 'active-second.tsv'
      }
    );
    return [first.uid, second.uid];
  });
  const edgeKey = `${uidA}->${uidB}`;
  await openLinearSelectedPairs(page);
  const pair = linearComparisonPair(page, edgeKey);
  await expect(pair).toBeVisible();
  expect(await page.evaluate((key) => {
    const app = window.__GBDRAW_APP__;
    const owner = app.linearComparisonTimeline.rows
      .flatMap((row) => row.boundaryAfter?.pairs || [])
      .find((entry) => entry.edgeKey === key);
    return [
      owner?.edgeId,
      owner?.draft?.id,
      owner?.resolved?.id,
      app.linearComparisonTimeline.unplacedDrafts.map((entry) => entry.draft.id)
    ];
  }, edgeKey)).toEqual([
    'active-second-duplicate',
    'active-second-duplicate',
    'active-second-duplicate',
    ['inactive-first-duplicate']
  ]);

  await pair.getByRole('radio', { name: 'Upload BLAST TSV' }).check();
  expect(await page.evaluate(() => window.__GBDRAW_APP__.linearComparisonPlan.edges.map((edge) => [
    edge.id, edge.included, edge.source, edge.fileActive, edge.file?.name || '', edge.losatFilename
  ]))).toEqual([
    ['inactive-first-duplicate', false, 'losat', false, '', 'inactive-first.tsv'],
    ['active-second-duplicate', true, 'upload', false, '', 'active-second.tsv']
  ]);

  await pair.locator('input[type="file"][aria-label="BLAST TSV for #1 to #2"]').setInputFiles({
    name: 'active-second-upload.tsv',
    mimeType: 'text/tab-separated-values',
    buffer: Buffer.from('A\tB\t100\t30\t0\t0\t1\t30\t1\t30\t1e-20\t90\n')
  });
  expect(await page.evaluate(() => window.__GBDRAW_APP__.linearComparisonPlan.edges.map((edge) => [
    edge.id, edge.included, edge.source, edge.fileActive, edge.file?.name || '', edge.losatFilename
  ]))).toEqual([
    ['inactive-first-duplicate', false, 'losat', false, '', 'inactive-first.tsv'],
    ['active-second-duplicate', true, 'upload', true, 'active-second-upload.tsv', 'active-second.tsv']
  ]);
});

test('Normalize Record Lengths rejects a shared Linear row and remains recoverable', async ({ page }) => {
  test.setTimeout(300000);
  await installDiagramRequestObserver(page);
  await openApp(page, { waitForPalette: false });
  await showDrawing(page, { kind: 'linear' });
  const sharedRowUids = await page.evaluate(async (records) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearInputType('gb');
    app.addLinearSeq();
    records.forEach((content, index) => app.setLinearSeqPrimaryFile(index, 'gb', new File(
      [content], `normalize-record-${index + 1}.gbk`, {
        type: 'text/plain',
        lastModified: index + 1
      }
    )));
    Object.assign(app.form, {
      legend: 'none',
      show_gc: false,
      show_skew: false,
      show_depth: false,
      show_labels_linear: 'none',
      normalize_length: true
    });
    await app.setLinearComparisonGlobalAction('none');
    app.setLinearRecordLayoutEnabled(true);
    app.setLinearRecordRow(app.linearSeqs[0].uid, 1);
    app.setLinearRecordRow(app.linearSeqs[1].uid, 1);
    return app.linearSeqs.map((sequence) => sequence.uid);
  }, [
    makeComparisonGenbank('NormalizeRecA', 'atg'),
    makeComparisonGenbank('NormalizeRecB', 'gct')
  ]);

  await expect(page.locator('[data-linear-source-card]')).toHaveCount(2);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.linearRecordRows.map(({ row }) => row)))
    .toEqual([1, 1]);
  await expect(page.locator('[data-linear-comparison-boundary]')).toHaveCount(0);
  await expect(linearRecordCard(page, sharedRowUids[0])).toBeVisible();
  await expect(linearRecordCard(page, sharedRowUids[1])).toBeVisible();

  const invalid = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    const result = await app.runAnalysis();
    return {
      result,
      errorSummary: String(app.errorLog?.summary || ''),
      errorDetails: Array.isArray(app.errorLog?.details)
        ? app.errorLog.details.map((detail) => detail.text)
        : [],
      dispatchedRequests: window.__GBDRAW_DIAGRAM_RUNS__.length,
      normalizeLength: app.form.normalize_length
    };
  });
  expect(invalid.result.status).toBe('error');
  expect([invalid.errorSummary, ...invalid.errorDetails].join(' ')).toMatch(
    /Turn Normalize Record Lengths off or assign each record to a separate Linear row/
  );
  expect(invalid.dispatchedRequests).toBe(0);
  expect(invalid.normalizeLength).toBe(true);

  const recovered = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    app.form.normalize_length = false;
    const result = await app.runAnalysis();
    return {
      result,
      errorSummary: String(app.errorLog?.summary || ''),
      dispatchedRequests: window.__GBDRAW_DIAGRAM_RUNS__.length,
      normalizeLength: app.form.normalize_length
    };
  });
  expect(recovered).toEqual({
    result: { status: 'ok' },
    errorSummary: '',
    dispatchedRequests: 1,
    normalizeLength: false
  });
});

test('No comparison completes a real render without touching dormant comparison work', { tag: '@pr-smoke' }, async ({ page }) => {
  test.setTimeout(300000);
  await installDiagramRequestObserver(page);
  await page.addInitScript(() => {
    window.__GBDRAW_LOSAT_EXECUTOR_CALLS__ = 0;
    window.__GBDRAW_LOSAT_EXECUTOR__ = async () => {
      window.__GBDRAW_LOSAT_EXECUTOR_CALLS__ += 1;
      throw new Error('No comparison must not execute LOSAT.');
    };
  });
  await openApp(page, { waitForPalette: false });
  await showDrawing(page, { kind: 'linear' });
  const dormantEdgeKey = await page.evaluate(async (records) => {
    const app = window.__GBDRAW_APP__;
    const { state } = await import('./js/state.js');
    app.setLinearInputType('gb');
    app.addLinearSeq();
    app.addLinearSeq();
    records.forEach((content, index) => app.setLinearSeqPrimaryFile(index, 'gb', new File(
      [content], `none-record-${index + 1}.gbk`, { type: 'text/plain', lastModified: index + 1 }
    )));
    Object.assign(app.form, {
      legend: 'bottom', show_gc: false, show_skew: false,
      show_depth: false, show_labels_linear: 'none'
    });
    const dormant = new File([
      'DormantA\tDormantB\t100\t30\t0\t0\t1\t30\t1\t30\t1e-20\t100\n'
    ], 'dormant-comparison.tsv', { type: 'text/tab-separated-values', lastModified: 99 });
    const nativeArrayBuffer = dormant.arrayBuffer.bind(dormant);
    window.__GBDRAW_DORMANT_READS__ = 0;
    dormant.arrayBuffer = () => {
      window.__GBDRAW_DORMANT_READS__ += 1;
      return nativeArrayBuffer();
    };
    const [first, second] = app.linearSeqs;
    app.linearComparisonPlan.edges.splice(0, app.linearComparisonPlan.edges.length, {
      id: 'dormant-none-edge', queryUid: first.uid, subjectUid: second.uid,
      included: true, fileActive: true, losatFilenameActive: true,
      source: 'upload', file: dormant, losatFilename: 'dormant-losat-name.tsv'
    });
    await app.setLinearComparisonGlobalAction('none');
    const rawCache = new Map([['dormant-cache', { text: 'must remain unread' }]]);
    const nativeGet = rawCache.get.bind(rawCache);
    window.__GBDRAW_CACHE_LOOKUPS__ = 0;
    rawCache.get = (key) => {
      window.__GBDRAW_CACHE_LOOKUPS__ += 1;
      return nativeGet(key);
    };
    state.losatCache.value = window.Vue.markRaw(rawCache);
    return `${first.uid}->${second.uid}`;
  }, [
    makeComparisonGenbank('NoneRecA', 'atg'),
    makeComparisonGenbank('NoneRecB', 'gct'),
    makeComparisonGenbank('NoneRecC', 'tta')
  ]);

  const outcome = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    const { state } = await import('./js/state.js');
    const result = await app.runAnalysis();
    const request = window.__GBDRAW_DIAGRAM_RUNS__.at(-1);
    const svg = new DOMParser().parseFromString(app.currentResults()[0].content, 'image/svg+xml');
    return {
      result,
      error: app.errorLog,
      request: [request.records.length, request.comparisons.length],
      planMode: app.linearComparisonPlan.mode,
      timelineSource: app.linearComparisonTimeline.rows[0].boundaryAfter.pairs[0].source,
      resolution: [Object.isFrozen(app.linearComparisonResolution), app.linearComparisonResolution.edges.length],
      draft: app.linearComparisonPlan.edges.map((edge) => [
        edge.id, edge.included, edge.fileActive, edge.losatFilenameActive,
        edge.file?.name, edge.losatFilename
      ]),
      skipped: [
        window.__GBDRAW_DORMANT_READS__, window.__GBDRAW_CACHE_LOOKUPS__,
        window.__GBDRAW_LOSAT_EXECUTOR_CALLS__
      ],
      cacheSize: state.losatCache.value.size,
      losatRuntimeUrls: [
        ...window.__GBDRAW_RUNTIME_URLS__.fetches,
        ...window.__GBDRAW_RUNTIME_URLS__.workers
      ].filter((url) => url.includes('losat')),
      comparisonSvgNodes: svg.querySelectorAll(
        '[data-query-row], [data-subject-row], [data-gbdraw-role="comparison-legend"], #pairwise_legend'
      ).length
    };
  });
  expect(outcome).toEqual({
    result: { status: 'ok' }, error: null, request: [3, 0], planMode: 'none', timelineSource: 'none',
    resolution: [true, 0],
    draft: [['dormant-none-edge', true, true, true, 'dormant-comparison.tsv', 'dormant-losat-name.tsv']],
    skipped: [0, 0, 0], cacheSize: 1, losatRuntimeUrls: [], comparisonSvgNodes: 0
  });
  await expect(page.getByText('Raw LOSAT results', { exact: true })).toHaveCount(0);

  await openLinearSelectedPairs(page);
  const dormantPair = linearComparisonPair(page, dormantEdgeKey);
  await expect(dormantPair).toBeVisible();
  const dormantUpload = dormantPair.locator(
    'input[type="file"][aria-label="BLAST TSV for #1 to #2"]'
  );
  await expect(dormantUpload).toHaveCount(0);
  await expect(dormantPair.getByRole('textbox', {
    name: 'Raw LOSAT filename for #1 to #2'
  })).toHaveCount(0);
  await expect(dormantPair.getByRole('button', {
    name: 'Save Raw LOSAT TSV for #1 to #2'
  })).toHaveCount(0);
  await expect(dormantPair).toContainText('Not used · dormant-comparison.tsv');

  const dormantRawResult = page.locator(`[data-linear-raw-result="${dormantEdgeKey}"]`);
  await expect(dormantRawResult).toContainText(
    'Not used · dormant-losat-name.tsv'
  );

  await dormantPair.getByRole('button', { name: 'Reuse TSV for #1 to #2' }).click();
  await expect(dormantUpload).toHaveCount(1);
  await expect(dormantPair).toContainText('dormant-comparison.tsv');
  expect(await page.evaluate(() => {
    const edge = window.__GBDRAW_APP__.linearComparisonPlan.edges[0];
    return [
      window.__GBDRAW_APP__.linearComparisonPlan.mode,
      edge.included,
      edge.source,
      edge.fileActive,
      edge.file?.name
    ];
  })).toEqual(['selected', true, 'upload', true, 'dormant-comparison.tsv']);

  await dormantPair.getByRole('radio', { name: 'No comparison' }).check();
  await expect(dormantUpload).toHaveCount(0);
  await expect(dormantPair).toContainText('Not used · dormant-comparison.tsv');
  expect(await page.evaluate(() => {
    const edge = window.__GBDRAW_APP__.linearComparisonPlan.edges[0];
    return [edge.included, edge.fileActive, edge.file?.name, edge.losatFilename];
  })).toEqual([false, true, 'dormant-comparison.tsv', 'dormant-losat-name.tsv']);

  await dormantRawResult.getByRole('button', {
    name: 'Reuse name of the Raw LOSAT TSV for #1 to #2'
  }).click();
  await openRawFilename(dormantRawResult);
  await expect(dormantRawResult.getByRole('textbox', {
    name: 'Raw LOSAT filename for #1 to #2'
  })).toHaveValue('dormant-losat-name.tsv');
  // Save Raw LOSAT TSV appears only once the result is cached.
  await expect(dormantRawResult.getByRole('button', {
    name: 'Save Raw LOSAT TSV for #1 to #2'
  })).toHaveCount(0);
});

test('Automatic Linear renders every record from one GenBank source and survives session reload', async ({ page }) => {
  test.setTimeout(300000);
  await installDiagramRequestObserver(page);
  await openApp(page);

  const sourceName = 'automatic-multi-record.gbk';
  await showDrawing(page, { kind: 'linear' });
  await page.evaluate(async ({ content, name }) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearInputType('gb');
    const source = new File(
      [content], name, { type: 'text/plain', lastModified: 1 }
    );
    const nativeArrayBuffer = source.arrayBuffer.bind(source);
    window.__GBDRAW_SOURCE_READS__ = 0;
    source.arrayBuffer = () => {
      window.__GBDRAW_SOURCE_READS__ += 1;
      return nativeArrayBuffer();
    };
    app.setLinearSeqPrimaryFile(0, 'gb', source);
    Object.assign(app.form, {
      legend: 'none',
      show_gc: false,
      show_skew: false,
      show_depth: false,
      show_labels_linear: 'none'
    });
    await app.setLinearComparisonGlobalAction('none');
    app.sessionTitle = 'automatic-multi-record';
  }, {
    content: makeComparisonGenbank('AutomaticA', 'atg') +
      makeComparisonGenbank('AutomaticB', 'gct'),
    name: sourceName
  });
  await expect.poll(() => page.evaluate(() => (
    window.__GBDRAW_APP__.linearRecordOptions(window.__GBDRAW_APP__.linearSeqs[0]).length
  ))).toBe(3);
  // The source is read once when chosen: that read writes its copy, and the page then drops its bytes.
  expect(await page.evaluate(() => window.__GBDRAW_SOURCE_READS__)).toBe(1);
  await page.getByRole('button', { name: 'Advanced comparison and layout', exact: true }).press('Enter');
  await expect(page.getByLabel('Arrange in rows')).toBeChecked();
  expect(await page.evaluate(() => window.__GBDRAW_APP__.linearRecordRows.map(({ row }) => row)))
    .toEqual([1, 1]);
  await page.getByRole('button', { name: 'Set no comparison' }).click();

  await page.evaluate(() => {
    window.__GBDRAW_AUTOMATIC_RUN__ = { done: false, result: null, error: '' };
    window.__GBDRAW_APP__.runAnalysis().then((result) => {
      Object.assign(window.__GBDRAW_AUTOMATIC_RUN__, { done: true, result });
    }).catch((error) => {
      Object.assign(window.__GBDRAW_AUTOMATIC_RUN__, {
        done: true,
        error: error?.message || String(error)
      });
    });
  });
  await page.waitForFunction(() => window.__GBDRAW_AUTOMATIC_RUN__?.done === true);
  const generated = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    const run = window.__GBDRAW_AUTOMATIC_RUN__;
    if (run.error) throw new Error(run.error);
    const request = window.__GBDRAW_DIAGRAM_RUNS__.at(-1);
    return {
      result: run.result,
      error: app.errorLog,
      sourceReads: window.__GBDRAW_SOURCE_READS__,
      cardCount: app.linearSeqs.length,
      selector: app.linearSeqs[0].region_record_id,
      grouping: request.grouping,
      schema: request.schema,
      cardinalities: request.records.map((record) => record.cardinality),
      rows: request.records.map((record) => record.presentation.gridRow),
      selectors: request.records.map((record) => record.selector),
      sharedResourceCount: new Set(
        request.records.map((record) => record.source.resourceId)
      ).size
    };
  });
  expect(generated).toEqual({
    result: { status: 'ok' },
    error: null,
    // Generate reads the source's copy (PD-OI-121), once for both records, and never the source again.
    sourceReads: 1,
    cardCount: 2,
    selector: 'AutomaticA',
    grouping: 'single',
    schema: CURRENT_REQUEST_SCHEMA,
    cardinalities: ['exactly_one', 'exactly_one'],
    rows: [1, 1],
    selectors: [{ kind: 'recordId', value: 'AutomaticA' }, { kind: 'recordId', value: 'AutomaticB' }],
    sharedResourceCount: 1
  });

  await expect(page.locator('[data-linear-source-card]')).toHaveCount(1);
  await expect(page.getByRole('button', { name: 'Choose GenBank / DDBJ File' })).toHaveCount(1);
  const sessionDownloadPromise = page.waitForEvent('download', { timeout: 120000 });
  expect((await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.saveSessionWithTitle())).status)
    .toBe('saved');
  const sessionPath = await (await sessionDownloadPromise).path();
  const session = await readSessionFile(sessionPath);
  expect(shownSavedDrawing(session).webFiles.bindings.linearSeqs).toHaveLength(2);
  expect(shownSavedDrawing(session).webFiles.bindings.linearSeqs[0].region_record_id).toBe('AutomaticA');
  expect(shownSavedDrawing(session).renderRequest.records.map((record) => record.cardinality)).toEqual(['exactly_one', 'exactly_one']);
  expect(shownSavedDrawing(session).renderRequest.records.map((record) => record.selector)).toEqual([{ kind: 'recordId', value: 'AutomaticA' }, { kind: 'recordId', value: 'AutomaticB' }]);
  expect(shownSavedDrawing(session).config.linearRecordLayout.rows.map((entry) => entry.row)).toEqual([1, 1]);
  expect(new Set(
    shownSavedDrawing(session).renderRequest.records.map((record) => record.source.resourceId)
  ).size).toBe(1);

  await page.addInitScript(() => {
    window.__GBDRAW_RECORD_RESOURCE_READS__ = 0;
    window.__GBDRAW_TEST_HOOKS__ = {
      onStructuralMetric(metric) {
        if (metric.name === 'resourceByteReadCount') {
          window.__GBDRAW_RECORD_RESOURCE_READS__ += metric.value;
        }
      }
    };
  });
  await page.reload({ waitUntil: 'domcontentloaded' });
  await waitForAppShell(page);
  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(sessionPath);
  await expectSessionLoadedWithoutWarnings(page);
  expect(await page.evaluate(() => window.__GBDRAW_RECORD_RESOURCE_READS__)).toBe(0);

  await page.evaluate(() => {
    window.__GBDRAW_AUTOMATIC_RELOAD_RUN__ = { done: false, error: '' };
    window.__GBDRAW_APP__.runAnalysis().then(() => {
      window.__GBDRAW_AUTOMATIC_RELOAD_RUN__.done = true;
    }).catch((error) => {
      Object.assign(window.__GBDRAW_AUTOMATIC_RELOAD_RUN__, {
        done: true,
        error: error?.message || String(error)
      });
    });
  });
  await page.waitForFunction(() => window.__GBDRAW_AUTOMATIC_RELOAD_RUN__?.done === true);
  expect(await page.evaluate(() => window.__GBDRAW_AUTOMATIC_RELOAD_RUN__.error)).toBe('');
  expect(await page.evaluate(() => window.__GBDRAW_RECORD_RESOURCE_READS__)).toBe(1);
  expect(await page.evaluate(() => window.__GBDRAW_DIAGRAM_RUNS__.length)).toBe(1);
  await openLinearFileCards(page);
  await expect(page.locator('[data-linear-source-card]')).toHaveCount(1);
  await expect(page.getByRole('button', { name: 'Choose GenBank / DDBJ File' })).toHaveCount(1);

  const restored = await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    const { state } = await import('./js/state.js');
    const request = window.__GBDRAW_DIAGRAM_RUNS__.at(-1);
    return {
      error: state.labelReflowLastError.value,
      cardCount: app.linearSeqs.length,
      selector: app.linearSeqs[0].region_record_id,
      optionCount: app.linearRecordOptions(app.linearSeqs[0]).length,
      layoutEnabled: app.linearRecordLayoutEnabled,
      layoutRows: app.linearRecordRows.map((entry) => entry.row),
      cardinalities: request.records.map((record) => record.cardinality),
      selectors: request.records.map((record) => record.selector),
      sharedResource: new Set(
        request.records.map((record) => record.source.resourceId)
      ).size
    };
  });
  expect(restored).toEqual({
    error: null,
    cardCount: 2,
    selector: 'AutomaticA',
    optionCount: 3,
    layoutEnabled: true,
    layoutRows: [1, 1],
    cardinalities: ['exactly_one', 'exactly_one'],
    selectors: [{ kind: 'recordId', value: 'AutomaticA' }, { kind: 'recordId', value: 'AutomaticB' }],
    sharedResource: 1
  });
});

test('Automatic Linear per-record rows survive fresh Load with contiguous biological columns', async ({ page, browser }) => {
  test.setTimeout(420000);
  const browserErrors = [];
  page.on('console', (message) => {
    if (message.type() === 'error') browserErrors.push(message.text());
  });
  page.on('pageerror', (error) => browserErrors.push(error.message));
  await installDiagramRequestObserver(page);
  await openApp(page);

  await showDrawing(page, { kind: 'linear' });
  const sources = [
    {
      name: 'automatic-card-a.gbk',
      content: makeComparisonGenbank('CardA1', 'atg') +
        makeComparisonGenbank('CardA2', 'gct')
    },
    {
      name: 'automatic-card-b.gbk',
      content: makeComparisonGenbank('CardB1', 'tta') +
        makeComparisonGenbank('CardB2', 'cga')
    }
  ];
  const chooseSource = async (index) => {
    const chooserPromise = page.waitForEvent('filechooser');
    await page.getByRole('button', { name: 'Choose GenBank / DDBJ File' }).nth(index).click();
    const chooser = await chooserPromise;
    await chooser.setFiles({
      name: sources[index].name,
      mimeType: 'text/plain',
      buffer: Buffer.from(sources[index].content)
    });
  };
  await chooseSource(0);
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.length)).toBe(2);
  await page.getByRole('button', { name: 'Add sequence' }).first().click();
  await chooseSource(1);
  await expect.poll(() => page.evaluate(() => (
    window.__GBDRAW_APP__.linearSeqs.map((sequence) => (
      window.__GBDRAW_APP__.linearRecordOptions(sequence).length
    ))
  ))).toEqual([3, 3, 3, 3]);

  await page.getByRole('button', { name: 'Advanced comparison and layout', exact: true }).press('Enter');
  await page.getByLabel('Arrange in rows').check();
  await page.getByLabel(/^Linear record row for #1 /).fill('1');
  await page.getByLabel(/^Linear record row for #2 /).fill('1');
  await page.getByLabel(/^Linear record row for #3 /).fill('2');
  await page.getByLabel(/^Linear record row for #4 /).fill('2');
  await page.getByRole('button', { name: 'Set no comparison' }).click();
  const rowControls = page.getByRole('spinbutton', {
    name: /^Linear record row for #\d+ /
  });
  await expect.poll(() => rowControls.evaluateAll((elements) => (
    elements.map((element) => element.value)
  ))).toEqual(['1', '1', '2', '2']);

  await page.getByRole('button', { name: 'Generate Diagram' }).click();
  await expect.poll(() => page.evaluate(() => ({
    processing: window.__GBDRAW_APP__.processing,
    resultCount: window.__GBDRAW_APP__.results.length
  })), { timeout: 300000 }).toEqual({ processing: false, resultCount: 1 });

  const inspectRun = (targetPage) => targetPage.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    const request = window.__GBDRAW_DIAGRAM_RUNS__.at(-1);
    const svg = new DOMParser().parseFromString(
      app.currentResults()[app.selectedResultIndex].content,
      'image/svg+xml'
    );
    const placements = [...svg.querySelectorAll('[data-record-row]')].map((group) => ({
      key: group.getAttribute('data-record-key'),
      row: Number(group.getAttribute('data-record-row')),
      column: Number(group.getAttribute('data-record-column'))
    }));
    const recordKeys = request.records.map((record) => record.recordKey);
    return {
      error: app.errorLog,
      processing: app.processing,
      cardCount: app.linearSeqs.length,
      selectors: app.linearSeqs.map((sequence) => sequence.region_record_id),
      layoutRows: app.linearRecordRows.map((entry) => entry.row),
      requestRecordCount: request.records.length,
      cardinalities: request.records.map((record) => record.cardinality),
      requestRows: request.records.map((record) => record.presentation.gridRow),
      sourceCount: new Set(request.records.map((record) => record.source.resourceId)).size,
      placements,
      expectedKeys: recordKeys
    };
  });
  const expectedPlacement = (keys) => [
    { key: keys[0], row: 0, column: 0 },
    { key: keys[1], row: 0, column: 1 },
    { key: keys[2], row: 1, column: 0 },
    { key: keys[3], row: 1, column: 1 }
  ];
  const generated = await inspectRun(page);
  expect(generated).toMatchObject({
    error: null,
    processing: false,
    cardCount: 4,
    selectors: ['CardA1', 'CardA2', 'CardB1', 'CardB2'],
    layoutRows: [1, 1, 2, 2],
    requestRecordCount: 4,
    cardinalities: ['exactly_one', 'exactly_one', 'exactly_one', 'exactly_one'],
    requestRows: [1, 1, 2, 2],
    sourceCount: 2
  });
  expect(generated.placements).toEqual(expectedPlacement(generated.expectedKeys));

  const sessionDownloadPromise = page.waitForEvent('download', { timeout: 120000 });
  await page.getByRole('button', { name: 'Save Session' }).click();
  await answerSessionTitle(page, 'automatic-source-card-rows');
  const sessionPath = await (await sessionDownloadPromise).path();

  const restoredContext = await browser.newContext();
  const restoredPage = await restoredContext.newPage();
  const restoredErrors = [];
  restoredPage.on('console', (message) => {
    if (message.type() === 'error') restoredErrors.push(message.text());
  });
  restoredPage.on('pageerror', (error) => restoredErrors.push(error.message));
  await installDiagramRequestObserver(restoredPage);
  const appUrl = new URL('/gbdraw/web/index.html', page.url()).href;
  await openApp(restoredPage, { path: appUrl });
  const chooserPromise = restoredPage.waitForEvent('filechooser');
  await restoredPage.getByRole('button', { name: 'Load Session' }).click();
  const chooser = await chooserPromise;
  await chooser.setFiles(sessionPath);
  await expectSessionLoadedWithoutWarnings(restoredPage);

  await expect(restoredPage.locator('[data-linear-record-card]')).toHaveCount(4);
  await restoredPage.getByRole('button', {
    name: 'Advanced comparison and layout',
    exact: true
  }).press('Enter');
  const restoredRows = restoredPage.getByRole('spinbutton', {
    name: /^Linear record row for #\d+ /
  });
  await expect.poll(() => restoredRows.evaluateAll((elements) => (
    elements.map((element) => element.value)
  ))).toEqual(['1', '1', '2', '2']);
  await restoredPage.getByRole('button', { name: 'Generate Diagram' }).click();
  await expect.poll(() => restoredPage.evaluate(() => ({
    processing: window.__GBDRAW_APP__.processing,
    resultCount: window.__GBDRAW_APP__.results.length,
    requestCount: window.__GBDRAW_DIAGRAM_RUNS__.length
  })), { timeout: 300000 }).toEqual({ processing: false, resultCount: 1, requestCount: 1 });

  const restored = await inspectRun(restoredPage);
  expect(restored).toMatchObject({
    error: null,
    processing: false,
    cardCount: 4,
    selectors: ['CardA1', 'CardA2', 'CardB1', 'CardB2'],
    layoutRows: [1, 1, 2, 2],
    requestRecordCount: 4,
    cardinalities: ['exactly_one', 'exactly_one', 'exactly_one', 'exactly_one'],
    requestRows: [1, 1, 2, 2],
    sourceCount: 2
  });
  expect(restored.placements).toEqual(expectedPlacement(restored.expectedKeys));

  await restoredPage.getByLabel('Linear record gap').fill('16');
  await restoredPage.getByRole('button', { name: 'Generate Diagram' }).click();
  await expect.poll(() => restoredPage.evaluate(() => ({
    processing: window.__GBDRAW_APP__.processing,
    requestCount: window.__GBDRAW_DIAGRAM_RUNS__.length
  })), { timeout: 300000 }).toEqual({ processing: false, requestCount: 2 });
  expect(await restoredPage.evaluate(() => window.__GBDRAW_APP__.errorLog)).toBeNull();
  expect(browserErrors).toEqual([]);
  expect(restoredErrors).toEqual([]);
  await restoredContext.close();
});

test('Sparse upload and mixed selected renders keep snapshots and raw cache identity stable', async ({ page }) => {
  test.setTimeout(420000);
  await installDiagramRequestObserver(page);
  await page.addInitScript(() => {
    window.__GBDRAW_LOSAT_EXECUTOR_CALLS__ = 0;
    window.__GBDRAW_LOSAT_EXECUTOR_JOBS__ = [];
    window.__GBDRAW_LOSAT_EXECUTOR__ = async (jobs) => {
      window.__GBDRAW_LOSAT_EXECUTOR_CALLS__ += 1;
      window.__GBDRAW_LOSAT_EXECUTOR_JOBS__.push(jobs.map((job) => [
        job.edgeKey, job.ordinal, job.queryIndex, job.subjectIndex, job.cacheKey
      ]));
      if (window.__GBDRAW_LOSAT_EXECUTOR_CALLS__ > 1) {
        throw new Error('A content-addressed cache hit must not execute another LOSAT job.');
      }
      await new Promise((resolve) => { window.__GBDRAW_RELEASE_LOSAT__ = resolve; });
      return jobs.map((job) => ({
        cacheKey: job.cacheKey,
        text: 'MixedRecB\tMixedRecC\t100\t60\t0\t0\t1\t60\t1\t60\t1e-30\t150\n'
      }));
    };
  });
  await openApp(page, { waitForPalette: false });
  await showDrawing(page, { kind: 'linear' });
  const [uidA, uidB, uidC] = await page.evaluate(async (records) => {
    const bound = (await import('./js/services/drawing/inputs.js')).registerInputFileTree.bind(null, (await import('./js/state.js')).state.inputFiles);
    const app = window.__GBDRAW_APP__;
    app.setLinearInputType('gb');
    app.setLinearRecordLayoutEnabled(false);
    app.addLinearSeq();
    app.addLinearSeq();
    records.forEach((content, index) => app.setLinearSeqPrimaryFile(index, 'gb', new File(
      [content], `mixed-record-${index + 1}.gbk`, { type: 'text/plain', lastModified: index + 10 }
    )));
    Object.assign(app.form, {
      legend: 'bottom', show_gc: false, show_skew: false,
      show_depth: false, show_labels_linear: 'none'
    });
    await app.setLinearComparisonGlobalAction('losat');
    app.setLinearComparisonLosatMode('blastp');
    app.setLinearComparisonLosatpMode('collinear');
    app.setLinearComparisonLosatMode('blastn');
    app.losatExecution.executionMode = 'serial';
    const [first, second, third] = app.linearSeqs;
    const blastRow = 'MixedRecA\tMixedRecB\t100\t60\t0\t0\t1\t60\t1\t60\t1e-30\t150\n';
    app.linearComparisonPlan.mode = 'adjacent';
    app.linearComparisonPlan.defaultSource = 'upload';
    app.linearComparisonPlan.edges.splice(0, app.linearComparisonPlan.edges.length,
      {
        id: 'upload-a-b', queryUid: first.uid, subjectUid: second.uid,
        included: false, fileActive: true, losatFilenameActive: false, source: 'upload',
        file: bound(new File([blastRow], 'mixed-a-to-b.tsv')), losatFilename: ''
      },
      {
        id: 'retained-b-c', queryUid: second.uid, subjectUid: third.uid,
        included: false, fileActive: false, losatFilenameActive: false, source: 'upload',
        file: bound(new File([blastRow], 'retained-b-to-c.tsv')), losatFilename: ''
      }
    );
    return [first.uid, second.uid, third.uid];
  }, [
    makeComparisonGenbank('MixedRecA', 'atg'),
    makeComparisonGenbank('MixedRecB', 'gct'),
    makeComparisonGenbank('MixedRecC', 'tta')
  ]);
  const requestPairs = (entries) => entries.map((entry) => [
    entry.kind, entry.queryRecordIndex, entry.subjectRecordIndex
  ]);
  const sparseUpload = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    const result = await app.runAnalysis();
    return {
      result,
      comparisons: window.__GBDRAW_DIAGRAM_RUNS__.at(-1).comparisons,
      executorCalls: window.__GBDRAW_LOSAT_EXECUTOR_CALLS__
    };
  });
  expect(sparseUpload.result).toEqual({ status: 'ok' });
  expect(requestPairs(sparseUpload.comparisons)).toEqual([['nucleotideBlast', 0, 1]]);
  expect(sparseUpload.executorCalls).toBe(0);

  const independentReuse = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    app.setLinearComparisonLosatFilename('retained-b-c', 'retained-name.tsv');
    app.deactivateLinearComparisonLosatFilename('retained-b-c');
    app.reuseLinearComparisonFile('retained-b-c');
    const afterFile = app.linearComparisonPlan.edges.find((edge) => edge.id === 'retained-b-c');
    const fileOnly = [afterFile.fileActive, afterFile.losatFilenameActive, afterFile.source];
    app.deactivateLinearComparisonFile('retained-b-c');
    app.reuseLinearComparisonLosatFilename('retained-b-c');
    const afterName = app.linearComparisonPlan.edges.find((edge) => edge.id === 'retained-b-c');
    return [fileOnly, [afterName.fileActive, afterName.losatFilenameActive, afterName.source]];
  });
  expect(independentReuse).toEqual([[true, false, 'upload'], [false, true, 'losat']]);

  const selectedResolution = await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    const { buildPairwiseLosatJobSpecs, resolveLinearComparisonPlan } = await import(
      './js/services/linear-comparisons.js'
    );
    const [first, second, third] = app.linearSeqs;
    const upload = app.linearComparisonPlan.edges.find((edge) => edge.id === 'upload-a-b').file;
    app.linearComparisonPlan.mode = 'selected';
    app.linearComparisonPlan.defaultSource = 'losat';
    app.linearComparisonPlan.edges.splice(0, app.linearComparisonPlan.edges.length,
      {
        id: 'selected-upload-a-b', queryUid: first.uid, subjectUid: second.uid,
        included: true, fileActive: true, losatFilenameActive: false,
        source: 'upload', file: upload, losatFilename: ''
      },
      {
        id: 'selected-losat-b-c', queryUid: second.uid, subjectUid: third.uid,
        included: true, fileActive: false, losatFilenameActive: true,
        source: 'losat', file: null, losatFilename: 'selected-b-to-c.tsv'
      },
      {
        id: 'omitted-a-c', queryUid: first.uid, subjectUid: third.uid,
        included: false, fileActive: false, losatFilenameActive: false,
        source: 'upload', file: null, losatFilename: ''
      }
    );
    const programJobs = ['blastn', 'tblastx', 'blastp'].map((program) => {
      const resolution = resolveLinearComparisonPlan({
        plan: app.linearComparisonPlan,
        sequences: app.linearSeqs,
        losatProgram: program,
        blastpMode: 'pairwise'
      });
      return buildPairwiseLosatJobSpecs({ resolution, program, blastpMode: 'pairwise' })
        .map((job) => [job.program, job.edgeKey, job.queryIndex, job.subjectIndex]);
    });
    return [app.linearComparisonResolution.valid, Object.isFrozen(app.linearComparisonResolution),
      app.linearRecordLayoutEnabled,
      app.linearComparisonResolution.edges.map((edge) => [edge.edgeKey, edge.ordinal, edge.source]),
      programJobs];
  });
  expect(selectedResolution).toEqual([true, true, false, [
    [`${uidA}->${uidB}`, 0, 'upload'], [`${uidB}->${uidC}`, 1, 'losat']
  ], [
    [['blastn', `${uidB}->${uidC}`, 1, 2]],
    [['tblastx', `${uidB}->${uidC}`, 1, 2]],
    [['blastp', `${uidB}->${uidC}`, 1, 2]]
  ]]);

  await page.evaluate(() => { window.__GBDRAW_MIXED_RUN__ = window.__GBDRAW_APP__.runAnalysis(); });
  await page.waitForFunction(() => window.__GBDRAW_LOSAT_EXECUTOR_CALLS__ === 1);
  await page.evaluate(async () => {
    await window.__GBDRAW_APP__.setLinearComparisonGlobalAction('none');
    window.__GBDRAW_RELEASE_LOSAT__();
  });
  const firstMixed = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    const result = await window.__GBDRAW_MIXED_RUN__;
    return {
      result,
      modeAndDrafts: [app.linearComparisonPlan.mode, app.linearComparisonPlan.edges.length],
      comparisons: window.__GBDRAW_DIAGRAM_RUNS__.at(-1).comparisons,
      cacheInfo: app.losatCacheInfo.map((entry) => [
        entry.edgeKey, entry.ordinal, entry.queryIndex, entry.subjectIndex, entry.filename
      ]),
      telemetry: app.lastRunInfo.losatTelemetry,
      jobs: window.__GBDRAW_LOSAT_EXECUTOR_JOBS__
    };
  });
  expect(firstMixed.result).toEqual({ status: 'ok' });
  expect(firstMixed.modeAndDrafts).toEqual(['none', 3]);
  expect(requestPairs(firstMixed.comparisons)).toEqual([
    ['nucleotideBlast', 0, 1], ['nucleotideBlast', 1, 2]
  ]);
  expect(firstMixed.cacheInfo).toEqual([[
    `${uidB}->${uidC}`, 1, 1, 2, 'selected-b-to-c.tsv'
  ]]);
  expect(firstMixed.telemetry).toMatchObject({ cacheHits: 0, cacheMisses: 1, uniqueJobs: 1 });
  expect(firstMixed.jobs[0][0].slice(0, 4)).toEqual([`${uidB}->${uidC}`, 1, 1, 2]);
  expect(firstMixed.jobs[0][0][4]).not.toBe('');

  const reordered = await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    app.linearComparisonPlan.mode = 'selected';
    await app.setLinearRecordLayoutEnabled(true);
    await app.moveLinearSource(2, -1);
    await app.moveLinearSource(1, -1);
    return [app.linearSeqs.map((record) => record.uid), app.linearComparisonResolution.edges.map(
      (edge) => [edge.edgeKey, edge.queryIndex, edge.subjectIndex]
    ), app.losatCacheInfo.map(
      (entry) => [entry.edgeKey, entry.ordinal, entry.queryIndex, entry.subjectIndex]
    )];
  });
  expect(reordered).toEqual([[uidC, uidA, uidB], [
    [`${uidA}->${uidB}`, 1, 2], [`${uidB}->${uidC}`, 2, 0]
  ], [
    [`${uidB}->${uidC}`, 1, 2, 0]
  ]]);
  await openLinearSelectedPairs(page);
  const uploadPair = linearComparisonPair(page, `${uidA}->${uidB}`);
  const losatPair = linearComparisonPair(page, `${uidB}->${uidC}`);
  const losatRawResult = page.locator(
    `[data-linear-raw-result="${uidB}->${uidC}"]`
  );
  const losatUnplaced = page.locator('[data-linear-unplaced-draft="selected-losat-b-c"]');
  const losatRawUnplaced = page.locator('[data-linear-raw-unplaced="selected-losat-b-c"]');
  await expect(uploadPair).toBeVisible();
  await expect(losatUnplaced).toBeVisible();
  expect(await uploadPair.evaluate((element) => (
    element.closest('[data-linear-comparison-boundary]')
      ?.dataset.linearComparisonBoundary
  ))).toBe('2->3');
  await expect(uploadPair.locator(
    'input[type="file"][aria-label="BLAST TSV for #2 to #3"]'
  )).toHaveCount(1);
  await expect(uploadPair).toContainText('mixed-a-to-b.tsv');
  await expect(losatRawUnplaced.getByRole('textbox', {
    name: 'Retained Raw LOSAT filename for unplaced comparison selected-losat-b-c'
  })).toHaveValue('selected-b-to-c.tsv');

  await page.evaluate((uid) => window.__GBDRAW_APP__.setLinearRecordRow(uid, 2), uidC);
  await expect(losatPair).toBeVisible();
  expect(await losatPair.evaluate((element) => (
    element.closest('[data-linear-comparison-boundary]')
      ?.dataset.linearComparisonBoundary
  ))).toBe('2->3');
  await openRawFilename(losatRawResult);
  await expect(losatRawResult.getByRole('textbox', {
    name: 'Raw LOSAT filename for #3 to #1'
  })).toHaveValue('selected-b-to-c.tsv');
  await expect(losatRawResult.getByRole('button', {
    name: 'Save Raw LOSAT TSV for #3 to #1'
  })).toBeEnabled();

  const movedWithinRow = await page.evaluate((uid) => {
    const app = window.__GBDRAW_APP__;
    app.moveLinearRecordWithinRow(uid, -1);
    return [
      app.linearSeqs.map((record) => record.uid),
      app.losatCacheInfo.map(
        (entry) => [entry.edgeKey, entry.ordinal, entry.queryIndex, entry.subjectIndex]
      )
    ];
  }, uidA);
  expect(movedWithinRow).toEqual([[uidA, uidC, uidB], [
    [`${uidB}->${uidC}`, 1, 2, 1]
  ]]);
  await expect(losatRawResult.getByRole('button', {
    name: 'Save Raw LOSAT TSV for #3 to #2'
  })).toBeEnabled();
  await page.evaluate((uid) => window.__GBDRAW_APP__.moveLinearRecordWithinRow(uid, 1), uidA);
  await expect(losatRawResult.getByRole('button', {
    name: 'Save Raw LOSAT TSV for #3 to #1'
  })).toBeEnabled();

  await page.evaluate((uid) => window.__GBDRAW_APP__.setLinearRecordRow(uid, 4), uidC);
  expect(await losatPair.evaluate((element) => (
    element.closest('[data-linear-comparison-boundary]')
      ?.dataset.linearComparisonBoundary
  ))).toBe('3->4');
  await expect(losatRawResult.getByRole('button', {
    name: 'Save Raw LOSAT TSV for #3 to #1'
  })).toBeEnabled();
  const rawBeforeRerunPromise = page.waitForEvent('download', { timeout: 120000 });
  await losatRawResult.getByRole('button', {
    name: 'Save Raw LOSAT TSV for #3 to #1'
  }).click();
  const rawBeforeRerun = await rawBeforeRerunPromise;
  expect(rawBeforeRerun.suggestedFilename()).toBe('selected-b-to-c.tsv');
  expect(readFileSync(await rawBeforeRerun.path(), 'utf8')).toBe(
    'MixedRecB\tMixedRecC\t100\t60\t0\t0\t1\t60\t1\t60\t1e-30\t150\n'
  );
  expect(await page.evaluate(() => window.__GBDRAW_LOSAT_EXECUTOR_CALLS__)).toBe(1);

  const cachedRun = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    const result = await app.runAnalysis();
    return {
      result,
      comparisons: window.__GBDRAW_DIAGRAM_RUNS__.at(-1).comparisons,
      executorCalls: window.__GBDRAW_LOSAT_EXECUTOR_CALLS__,
      telemetry: app.lastRunInfo.losatTelemetry,
      cacheInfo: app.losatCacheInfo.map((entry) => [
        entry.edgeKey, entry.queryIndex, entry.subjectIndex, entry.filename
      ])
    };
  });
  expect(cachedRun.result).toEqual({ status: 'ok' });
  expect(cachedRun.executorCalls).toBe(1);
  expect(cachedRun.telemetry).toMatchObject({ cacheHits: 1, cacheMisses: 0, uniqueJobs: 0 });
  expect(requestPairs(cachedRun.comparisons)).toEqual([
    ['nucleotideBlast', 1, 2], ['nucleotideBlast', 2, 0]
  ]);
  expect(cachedRun.cacheInfo).toEqual([[
    `${uidB}->${uidC}`, 2, 0, 'selected-b-to-c.tsv'
  ]]);
  await expect(losatRawResult.getByRole('button', {
    name: 'Save Raw LOSAT TSV for #3 to #1'
  })).toBeEnabled();

  await page.evaluate(() => { window.__GBDRAW_APP__.sessionTitle = 'linear-comparison-browser-matrix'; });
  const sessionDownloadPromise = page.waitForEvent('download', { timeout: 120000 });
  expect((await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.saveSessionWithTitle())).status).toBe('saved');
  const sessionPath = await (await sessionDownloadPromise).path();
  await page.reload({ waitUntil: 'domcontentloaded' });
  await waitForAppShell(page, { waitForPalette: false });
  await page.locator('input[accept*=".gbdraw"]').setInputFiles(sessionPath);
  await expectSessionLoadedWithoutWarnings(page);
  await page.waitForFunction(() => window.__GBDRAW_APP__?.losatCacheInfo?.length === 1);
  const restored = await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    const { state } = await import('./js/state.js');
    return {
      mode: app.linearComparisonPlan.mode,
      resolution: app.linearComparisonResolution.edges.map(
        (edge) => [edge.edgeKey, edge.queryIndex, edge.subjectIndex]
      ),
      cache: app.losatCacheInfo.map((entry) => [
        entry.edgeKey, entry.ordinal, entry.queryUid, entry.subjectUid,
        entry.queryIndex, entry.subjectIndex, entry.filename
      ]),
      cacheSize: state.losatCache.value.size,
      ui: {
        intent: app.linearComparisonUi.intentKey,
        losatMode: app.linearComparisonUi.activeLosatModeKey,
        losatpMode: app.linearComparisonUi.activeLosatpModeKey,
        filterSummary: app.linearComparisonUi.filterSummary,
        settings: app.linearComparisonUi.sectionKeys.settings
      }
    };
  });
  expect(restored).toEqual({
    mode: 'selected',
    resolution: [[`${uidA}->${uidB}`, 1, 2], [`${uidB}->${uidC}`, 2, 0]],
    cache: [[`${uidB}->${uidC}`, 1, uidB, uidC, 2, 0, 'selected-b-to-c.tsv']],
    cacheSize: 1,
    ui: {
      intent: 'custom',
      losatMode: 'blastn',
      losatpMode: 'collinear',
      filterSummary: expect.stringContaining('E-value ≤ '),
      // The Settings disclosure's display order: Performance comes last.
      settings: [
        'losat-mode', 'blastn-task',
        'result-filters', 'comparison-appearance', 'losat-runtime'
      ]
    }
  });
  const restoredComparisonCard = page.locator('[data-linear-comparison-card]');
  const restoredCommands = restoredComparisonCard.getByRole('group', {
    name: 'Set all adjacent comparisons'
  });
  await expect(restoredCommands.getByRole('button')).toHaveCount(3);
  // A restored custom plan presses no bulk command and shows the Custom badge.
  for (const button of await restoredCommands.getByRole('button').all()) {
    await expect(button).toHaveAttribute('aria-pressed', 'false');
  }
  await expect(restoredComparisonCard.getByRole('status')).toContainText('Custom');
  await expect(linearSelectedPairs(page).locator(':scope > summary')).toContainText(
    'Selected pairs (2)'
  );
  await openLinearSelectedPairs(page);
  const restoredUploadPair = linearComparisonPair(page, `${uidA}->${uidB}`);
  const restoredLosatRawResult = page.locator(
    `[data-linear-raw-result="${uidB}->${uidC}"]`
  );
  await expect(restoredUploadPair).toContainText('mixed-a-to-b.tsv');
  await openRawFilename(restoredLosatRawResult);
  await expect(restoredLosatRawResult.getByRole('textbox', {
    name: 'Raw LOSAT filename for #3 to #1'
  })).toHaveValue('selected-b-to-c.tsv');
  const rawDownloadPromise = page.waitForEvent('download', { timeout: 120000 });
  await restoredLosatRawResult.getByRole('button', {
    name: 'Save Raw LOSAT TSV for #3 to #1'
  }).click();
  const rawDownload = await rawDownloadPromise;
  expect(rawDownload.suggestedFilename()).toBe('selected-b-to-c.tsv');
  expect(readFileSync(await rawDownload.path(), 'utf8')).toBe(
    'MixedRecB\tMixedRecC\t100\t60\t0\t0\t1\t60\t1\t60\t1e-30\t150\n'
  );
});

// The BGC Gallery Session imported once for three cases: the restored cache and the File name disclosure are read
// first (at the disclosure's own 1440 px viewport), then the last File is removed.
// OV-2291: the BGC Gallery Session holds a Similarity alignment plan and one record
// translation per record. Removing its last File clears the plan but not the
// translations; Generate then failed with UNKNOWN at the request projection. The
// request now carries the translations of the records it draws
// (`recordTranslationsFor` in services/linear-record-layout.js).
// OV-499: the open disclosure stayed in the column beside Save Raw LOSAT TSV,
// about 75 px of a 320 px sidebar, so its label wrapped one word per line.
test('BGC Gallery Session: edge-owned raw LOSAT cache, the File name disclosure row, and Generate after its last File is removed', async ({ page }) => {
  test.setTimeout(420000);
  page.on('dialog', (dialog) => dialog.accept());
  await openApp(page, { waitForPalette: false });
  await test.step('Existing Gallery session restores edge-owned raw LOSAT cache', async () => {

    const imported = await evaluateWithRetainedPromise(page, async () => {
      const response = await fetch(
        '/gbdraw/web/gallery/sessions/BGC0000708-BGC0000713.gbdraw'
      );
      const blob = await response.blob();
      const { readSessionContainer } = await import('./js/services/session-container.js');
      const session = (await readSessionContainer(blob)).document;
      const shown = session.drawings.find((entry) => entry.id === session.ui.activeDrawingId);
      const sourceVisibleEntries = shown.losatCache.entries.filter(
        (entry) => entry.display !== false
      );
      const file = new File(
        [blob],
        'BGC0000708-BGC0000713.gbdraw',
        { type: 'application/octet-stream' }
      );
      const result = await window.__GBDRAW_APP__.importSession({
        target: { files: [file], value: '' }
      });
      return {
        status: result?.status,
        sourceHasNoEdgeIdentity: sourceVisibleEntries.every(
          (entry) => !entry.edgeKey && !entry.queryUid && !entry.subjectUid
        ),
        restoredEdgeKeys: window.__GBDRAW_APP__.losatCacheInfo.map(
          (entry) => entry.edgeKey
        )
      };
    });

    expect(imported).toEqual({
      status: 'ok',
      sourceHasNoEdgeIdentity: true,
      restoredEdgeKeys: [
        'record-1->record-2',
        'record-2->record-3',
        'record-3->record-4',
        'record-4->record-5'
      ]
    });
    await openLinearSelectedPairs(page);
    const firstRawResult = page.locator(
      '[data-linear-raw-result="record-1->record-2"]'
    );
    // Save Raw LOSAT TSV is shown only for a cached result.
    await expect(firstRawResult.getByRole('button', {
      name: 'Save Raw LOSAT TSV for #1 to #2'
    })).toBeEnabled();
  });
  await test.step('OV-499: an open pair File name disclosure takes the whole row under Save Raw LOSAT TSV', async () => {
    const viewport = page.viewportSize();
    await page.setViewportSize({ width: 1440, height: 900 });
    const rawResult = page.locator('[data-linear-raw-result]').first();
    await rawResult.evaluate((element) => {
      for (let owner = element.closest('details'); owner; owner = owner.parentElement?.closest('details')) owner.open = true;
    });
    await expect(rawResult.getByRole('button', { name: /^Save Raw LOSAT TSV/ })).toBeVisible();
    await openRawFilename(rawResult);
    const widths = await rawResult.evaluate((element) => ({
      row: element.clientWidth,
      field: element.querySelector('details input[type="text"]').getBoundingClientRect().width
    }));
    expect(widths.field).toBeGreaterThan(widths.row - 8);
    await page.setViewportSize(viewport);
  });
  await test.step('OV-2291: Generate draws after the last File of an aligned Gallery Session is removed', async () => {
    await generateFromButton(page);
    const layoutState = () => page.evaluate(async () => {
      const { state } = await import('./js/state.js');
      const { getCommittedCanonicalSession } = await import('./js/services/config.js');
      const request = getCommittedCanonicalSession().renderRequest;
      return {
        records: request.records.map((record) => record.recordKey),
        requestTranslations: (request.layout.recordTranslations || []).map((entry) => entry.recordKey),
        pageTranslations: state.linearRecordTranslations.value.map((entry) => entry.recordKey),
        plan: state.similarityAlignmentPlan.value ? state.similarityAlignmentPlan.value.records.map((entry) => entry.recordKey) : null,
        files: window.__GBDRAW_APP__.linearSeqs.map((seq) => seq.gb?.name ?? null)
      };
    });
    const five = ['record-1', 'record-2', 'record-3', 'record-4', 'record-5'];
    expect(await layoutState()).toEqual({
      records: five, requestTranslations: five, pageTranslations: five, plan: five,
      files: ['BGC0000708.gbk', 'BGC0000709.gbk', 'BGC0000711.gbk', 'BGC0000712.gbk', 'BGC0000713.gbk']
    });

    // Remove the last File through its controls.
    const removeLast = page.getByRole('button', { name: 'Remove last sequence', exact: true });
    await reveal(removeLast);
    await removeLast.click();
    const dialog = page.locator('[data-linear-source-removal-dialog]');
    await expect(dialog).toBeVisible();
    await expect(dialog.getByRole('heading')).toHaveText('Remove BGC0000713.gbk?');
    await dialog.getByRole('button', { name: 'Remove file', exact: true }).click();
    await expect(dialog).toHaveCount(0);
    await settleLive(page);
    // The plan is cleared; the page keeps its translations.
    expect(await layoutState()).toMatchObject({ pageTranslations: five, plan: null, files: ['BGC0000708.gbk', 'BGC0000709.gbk', 'BGC0000711.gbk', 'BGC0000712.gbk'] });

    // Generate draws the four remaining records; the request carries their translations only,
    // and the page keeps its list (a record turned off keeps its place).
    await generateFromButton(page);
    const four = five.slice(0, 4);
    expect(await layoutState()).toEqual({
      records: four, requestTranslations: four, pageTranslations: five, plan: null,
      files: ['BGC0000708.gbk', 'BGC0000709.gbk', 'BGC0000711.gbk', 'BGC0000712.gbk']
    });
    expect(await page.evaluate(async () => (await import('./js/state.js')).state.results.value.length)).toBe(1);
  });
});

test('Candidate render post-processing sanitizes and reapplies stable styles before commit', async ({ page }) => {
  await openApp(page, { waitForPalette: false });

  const outcome = await page.evaluate(async () => {
    const [
      { prepareCandidateRenderCommit },
      { FEATURE_CATALOG_SCHEMA, admitFeatureCatalog },
      { markCurrentWorkerGenerationResponse }
    ] = await Promise.all([
      import('./js/app/candidate-render.js'),
      import('./js/services/feature-catalog.js'),
      import('./js/services/current-worker-result-source.js')
    ]);
    const stableKey = `record-1\u0000feature-1`;
    const sourceResult = {
      name: 'candidate.svg',
      format: 'svg',
      content: [
        '<svg xmlns="http://www.w3.org/2000/svg">',
        '<script>throw new Error("unsafe")</script>',
        '<path id="rendered-1" data-gbdraw-feature-id="shared-feature"',
        ' data-gbdraw-rendered-feature-id="rendered-1"',
        ' data-gbdraw-feature-part="block" fill="#000000" stroke="#000000" stroke-width="1"/>',
        '<path id="rendered-2" data-gbdraw-feature-id="shared-feature"',
        ' data-gbdraw-rendered-feature-id="rendered-2"',
        ' data-gbdraw-feature-part="block" fill="#000000" stroke="#000000" stroke-width="1"/>',
        '</svg>'
      ].join('')
    };
    // A current Worker writes the current catalog schema, whose rendered
    // features record their drawn selector values.
    const catalog = {
      schema: FEATURE_CATALOG_SCHEMA,
      items: [{
        resultIndex: 0,
        resultName: 'candidate.svg',
        recordKeys: ['record-1'],
        features: [{
          svgId: 'rendered-1',
          recordKey: 'record-1',
          biologicalFeatureId: 'feature-1',
          drawnSelector: { hash: 'stable-feature-1', location: '0..10', recordLocation: 'record-1:0..10:+' }
        }, {
          svgId: 'rendered-2',
          recordKey: 'record-1',
          biologicalFeatureId: 'feature-2',
          drawnSelector: { hash: 'stable-feature-2', location: '20..30', recordLocation: 'record-1:20..30:+' }
        }],
        biologicalFeatures: [{
          recordKey: 'record-1',
          biologicalFeatureId: 'feature-1',
          stableFeatureId: 'stable-feature-1',
          type: 'CDS',
          record_idx: 0,
          record_id: 'record-1',
          start: 0,
          end: 10,
          strand: 1,
          anchorProfile: {
            precision: 'exact', operator: 'single', partOrder: 'biological', strand: '+'
          },
          qualifiers: {}
        }, {
          recordKey: 'record-1',
          biologicalFeatureId: 'feature-2',
          stableFeatureId: 'stable-feature-2',
          type: 'CDS',
          record_idx: 0,
          record_id: 'record-1',
          start: 20,
          end: 30,
          strand: 1,
          anchorProfile: {
            precision: 'exact', operator: 'single', partOrder: 'biological', strand: '+'
          },
          qualifiers: {}
        }],
        orthogroups: [],
        annotations: [],
        comparisonMatches: []
      }]
    };
    const catalogAdmission = admitFeatureCatalog(catalog, [sourceResult], {
      adopt: true,
      mode: 'linear'
    });
    const generationResponse = markCurrentWorkerGenerationResponse({
      results: [sourceResult],
      metadata: { featureCatalog: catalog }
    });
    const prepared = prepareCandidateRenderCommit({
      generationResponse,
      catalogAdmission,
      featureColorOverrides: {
        [stableKey]: { color: '#ff00ff', caption: 'Candidate style' }
      },
      featureStrokeOverrides: {
        [stableKey]: { strokeColor: '#ff00ff', strokeWidth: 5 }
      }
    });
    const svg = new DOMParser().parseFromString(
      prepared.results[0].content,
      'image/svg+xml'
    );
    const feature = svg.getElementById('rendered-1');
    const sibling = svg.getElementById('rendered-2');
    return {
      sourceUnchanged:
        sourceResult.content.includes('<script>')
        && sourceResult.content.includes('fill="#000000"'),
      scriptRemoved: !prepared.results[0].content.includes('<script>'),
      fill: feature?.getAttribute('fill'),
      stroke: feature?.getAttribute('stroke'),
      strokeWidth: feature?.getAttribute('stroke-width'),
      siblingFill: sibling?.getAttribute('fill'),
      renderedBindingPreserved:
        feature?.getAttribute('data-gbdraw-rendered-feature-id') === 'rendered-1',
      featureCount: prepared.featureState.extractedFeatures.length
    };
  });

  expect(outcome).toEqual({
    sourceUnchanged: true,
    scriptRemoved: true,
    fill: '#ff00ff',
    stroke: '#ff00ff',
    strokeWidth: '5',
    siblingFill: '#000000',
    renderedBindingPreserved: true,
    featureCount: 2
  });
});

test('Label-scoped feature colors and legends survive linear regeneration', async ({ page }) => {
  test.setTimeout(240000);
  const makeGenbank = (recordId) => {
    const sequence = 'atg'.repeat(100);
    const origin = sequence.match(/.{1,60}/g).map((chunk, index) => {
      const groups = chunk.match(/.{1,10}/g).join(' ');
      return `${String(index * 60 + 1).padStart(9)} ${groups}`;
    }).join('\n');
    return `LOCUS       ${recordId.padEnd(24)} 300 bp    DNA     linear   UNA 01-JAN-2000
DEFINITION  feature color regeneration test.
ACCESSION   ${recordId}
VERSION     ${recordId}
KEYWORDS    .
SOURCE      synthetic construct
  ORGANISM  synthetic construct
            .
FEATURES             Location/Qualifiers
     CDS             1..90
                     /product="wsv360-like protein"
ORIGIN
${origin}
//
`;
  };

  await openApp(page, { waitForPalette: false });

  await showDrawing(page, { kind: 'linear' });
  await page.evaluate(({ firstRecord, secondRecord }) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearInputType('gb');
    app.addLinearSeq();
    app.setLinearSeqPrimaryFile(0, 'gb', new File([firstRecord], 'record-a.gbk', {
      type: 'text/plain', lastModified: 1
    }));
    app.setLinearSeqPrimaryFile(1, 'gb', new File([secondRecord], 'record-b.gbk', {
      type: 'text/plain', lastModified: 2
    }));
    Object.assign(app.form, {
      legend: 'bottom',
      show_gc: false,
      show_skew: false,
      show_depth: false,
      show_labels_linear: 'none'
    });
  }, {
    firstRecord: makeGenbank('ColorRecA'),
    secondRecord: makeGenbank('ColorRecB')
  });
  const firstRun = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    const result = await app.runAnalysis();
    return { result, errorLog: app.errorLog };
  });
  expect(firstRun).toEqual({ result: { status: 'ok' }, errorLog: null });

  const edited = await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    const target = app.extractedFeatures.find((feature) => feature.product === 'wsv360-like protein');
    if (!target) throw new Error('Expected product feature was not extracted.');
    await app.requestFeatureColorChange(target, '#ff00ff');
    const dialog = {
      displayLabel: app.featureStyleScopeDialog.displayLabel,
      displayLabelSiblingCount: app.featureStyleScopeDialog.displayLabelSiblingCount
    };
    await app.handleColorScopeChoice('displayLabel');
    app.extractedFeatures
      .filter((feature) => feature.product === 'wsv360-like protein')
      .forEach((feature) => {
        const key = String(feature.stable_override_key || feature.id || '');
        if (!key) throw new Error('Expected a stable feature override key.');
        app.featureStrokeOverrides[key] = {
          strokeColor: '#ff00ff',
          strokeWidth: 5
        };
      });
    return {
      dialog,
      rules: app.manualSpecificRules.map(({ feat, qual, val, color, cap }) => ({
        feat, qual, val, color, cap
      }))
    };
  });
  expect(edited.dialog).toEqual({
    displayLabel: 'wsv360-like protein',
    displayLabelSiblingCount: 1
  });
  expect(edited.rules).toEqual([{
    feat: 'CDS',
    qual: 'product',
    val: '^wsv360-like protein$',
    color: '#ff00ff',
    cap: 'wsv360-like protein'
  }]);

  const secondRun = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    app.editableLabels = [{
      key: 'stale-label',
      idx: 1,
      text: 'stale',
      sourceText: 'stale',
      featureId: 'stale-feature',
      kind: 'regular',
      draftText: 'stale'
    }];
    const result = await app.runAnalysis();
    await window.Vue.nextTick();
    await window.Vue.nextTick();
    return {
      result,
      errorLog: app.errorLog,
      hasStaleEditableLabel: app.editableLabels.some(
        (entry) => entry.key === 'stale-label'
      )
    };
  });
  expect(secondRun).toEqual({
    result: { status: 'ok' },
    errorLog: null,
    hasStaleEditableLabel: false
  });

  const regenerated = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    const svgText = app.currentResults()[0]?.content || '';
    const svg = new DOMParser().parseFromString(svgText, 'image/svg+xml').documentElement;
    const featureIds = app.extractedFeatures
      .filter((feature) => feature.product === 'wsv360-like protein')
      .map((feature) => feature.svg_id);
    const featureStyles = featureIds.map((featureId) => {
      const roots = [...svg.querySelectorAll('[data-gbdraw-feature-id]')]
        .filter((element) => element.getAttribute('data-gbdraw-feature-id') === featureId);
      const elements = [...roots, ...roots.flatMap((root) => [...root.querySelectorAll('*')])];
      return {
        fills: elements
          .map((element) => String(element.getAttribute('fill') || '').toLowerCase())
          .filter((fill) => fill && fill !== 'none'),
        strokeColors: elements
          .map((element) => String(element.getAttribute('stroke') || '').toLowerCase())
          .filter(Boolean),
        strokeWidths: elements
          .map((element) => String(element.getAttribute('stroke-width') || ''))
          .filter(Boolean)
      };
    });
    const legendEntries = [...svg.querySelectorAll('[data-legend-key]')]
      .filter((entry) => entry.getAttribute('data-legend-key') === 'wsv360-like protein');
    const legendFills = legendEntries.flatMap((entry) => [...entry.querySelectorAll('[fill]')])
      .map((element) => String(element.getAttribute('fill') || '').toLowerCase())
      .filter((fill) => fill && fill !== 'none');
    return {
      featureIds,
      featureStyles,
      legendEntryCount: legendEntries.length,
      legendFills,
      rules: app.manualSpecificRules.map(({ feat, qual, val, color, cap }) => ({
        feat, qual, val, color, cap
      }))
    };
  });

  expect(regenerated.featureIds).toHaveLength(2);
  regenerated.featureStyles.forEach(({ fills, strokeColors, strokeWidths }) => {
    expect(fills).toContain('#ff00ff');
    expect(strokeColors).toContain('#ff00ff');
    expect(strokeWidths).toContain('5');
  });
  expect(regenerated.legendEntryCount).toBeGreaterThan(0);
  expect(regenerated.legendFills).toContain('#ff00ff');
  expect(regenerated.rules).toEqual(edited.rules);

  const postprocessingFailure = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    const targetId = String(app.extractedFeatures?.[0]?.svg_id || '');
    app.selectedFeatureIds = new Set(targetId ? [targetId] : []);
    app.selectedFeatureAnchorId = targetId;
    app.editableLabels = [{
      key: 'postprocess-rollback-label',
      idx: 1,
      text: 'Keep after post-processing failure',
      sourceText: 'Original rollback label',
      featureId: targetId,
      kind: 'regular',
      draftText: 'Keep after post-processing failure'
    }];
    const snapshot = () => JSON.stringify({
      results: app.currentResults(),
      resultGenerationKey: app.resultGenerationKey,
      selectedResultIndex: app.selectedResultIndex,
      selectedFeatureIds: [...app.selectedFeatureIds].sort(),
      selectedFeatureAnchorId: app.selectedFeatureAnchorId,
      featureColorOverrides: app.featureColorOverrides,
      featureStrokeOverrides: app.featureStrokeOverrides,
      extractedFeatures: app.extractedFeatures,
      featureCatalog: app.featureCatalog,
      legendEntries: app.legendEntries,
      lastRunInfo: app.lastRunInfo,
      appliedPaletteName: app.appliedPaletteName,
      appliedPaletteColors: app.appliedPaletteColors,
      pendingPaletteName: app.pendingPaletteName,
      pendingPaletteColors: app.pendingPaletteColors,
      editableLabels: app.editableLabels
    });
    const before = snapshot();
    const originalSanitize = window.DOMPurify.sanitize;
    const hooks = window.__GBDRAW_TEST_HOOKS__ ||= {};
    const priorLifecycle = hooks.onSessionLifecycleEvent;
    let admissionStarted = false;
    let sanitizeRejected = false;
    hooks.onSessionLifecycleEvent = event => {
      priorLifecycle?.(event);
      if (event.name === 'result-admission-start') admissionStarted = true;
    };
    let result;
    try {
      window.DOMPurify.sanitize = (...args) => {
        if (admissionStarted && !sanitizeRejected) {
          sanitizeRejected = true;
          window.DOMPurify.sanitize = originalSanitize;
          throw Object.assign(new Error('Forced candidate post-processing failure.'), {
            code: 'UNKNOWN', stage: 'result-admission'
          });
        }
        return originalSanitize(...args);
      };
      result = await app.runAnalysis();
    } finally {
      window.DOMPurify.sanitize = originalSanitize;
      hooks.onSessionLifecycleEvent = priorLifecycle;
    }
    await window.Vue.nextTick();
    const beforeState = JSON.parse(before);
    const afterState = JSON.parse(snapshot());
    return {
      result,
      errorSummary: String(app.errorLog?.summary || ''),
      sanitizeRejected,
      snapshotPreserved: JSON.stringify(afterState) === before,
      changedFields: Object.keys(beforeState).filter(
        (key) => JSON.stringify(beforeState[key]) !== JSON.stringify(afterState[key])
      )
    };
  });
  expect(postprocessingFailure).toMatchObject({
    result: { status: 'error', error: {
      code: 'UNKNOWN', operation: 'generate', stage: 'result-admission'
    } },
    errorSummary: expect.stringContaining('without recognized diagnostic information'),
    sanitizeRejected: true,
    snapshotPreserved: true,
    changedFields: []
  });
  expect(postprocessingFailure.errorSummary).not.toContain('Forced candidate post-processing failure.');

  const staleResponse = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    app.errorLog = null;
    const snapshot = () => JSON.stringify({
      results: app.currentResults(),
      resultGenerationKey: app.resultGenerationKey,
      selectedResultIndex: app.selectedResultIndex,
      selectedFeatureIds: [...app.selectedFeatureIds].sort(),
      selectedFeatureAnchorId: app.selectedFeatureAnchorId,
      featureColorOverrides: app.featureColorOverrides,
      featureStrokeOverrides: app.featureStrokeOverrides,
      extractedFeatures: app.extractedFeatures,
      featureCatalog: app.featureCatalog,
      legendEntries: app.legendEntries,
      lastRunInfo: app.lastRunInfo,
      appliedPaletteName: app.appliedPaletteName,
      appliedPaletteColors: app.appliedPaletteColors,
      pendingPaletteName: app.pendingPaletteName,
      pendingPaletteColors: app.pendingPaletteColors,
      editableLabels: app.editableLabels
    });
    const before = snapshot();
    const originalPostMessage = Worker.prototype.postMessage;
    let delayedRunObserved = false;
    Worker.prototype.postMessage = function delayedFirstRun(message, transfer) {
      if (!delayedRunObserved && message?.type === 'run') {
        delayedRunObserved = true;
        window.setTimeout(() => {
          originalPostMessage.call(this, message, transfer);
        }, 1500);
        return;
      }
      originalPostMessage.call(this, message, transfer);
    };

    let firstResult;
    let secondResult;
    try {
      const firstRun = app.runAnalysis();
      for (let attempt = 0; attempt < 500 && !delayedRunObserved; attempt += 1) {
        await new Promise((resolve) => window.setTimeout(resolve, 2));
      }
      if (!delayedRunObserved) throw new Error('The first worker request was not observed.');
      const secondRun = app.runAnalysis();
      [firstResult, secondResult] = await Promise.all([firstRun, secondRun]);
    } finally {
      Worker.prototype.postMessage = originalPostMessage;
    }
    await window.Vue.nextTick();
    const beforeState = JSON.parse(before);
    const afterState = JSON.parse(snapshot());
    return {
      firstResult,
      secondResult,
      errorLog: app.errorLog,
      snapshotPreserved: JSON.stringify(afterState) === before,
      changedFields: Object.keys(beforeState).filter(
        (key) => JSON.stringify(beforeState[key]) !== JSON.stringify(afterState[key])
      )
    };
  });
  expect(staleResponse).toMatchObject({
    firstResult: { status: 'stale' },
    secondResult: { status: 'error', recovery: 'preserved', error: {
      code: 'GENERATION_BUSY', operation: 'generate', stage: 'render'
    } },
    errorLog: {
      code: 'GENERATION_BUSY', operation: 'generate', stage: 'render',
      summary: expect.stringContaining('Wait for it to finish before retrying.')
    },
    snapshotPreserved: true,
    changedFields: []
  });
  expect(staleResponse.secondResult.error).toEqual(staleResponse.errorLog);

  const reset = await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    const target = app.extractedFeatures.find((feature) => feature.product === 'wsv360-like protein');
    if (!target) throw new Error('Expected a feature to reset.');
    const defaultColor = app.appliedPaletteColors.CDS;
    app.clickedFeature = {
      svg_id: target.svg_id,
      feat: target,
      color: '#ff00ff'
    };
    app.resetColorDialog.caption = 'wsv360-like protein';
    await app.handleResetColorChoice('this');
    return {
      defaultColor,
      targetId: target.svg_id,
      // The feature instance Python composes from the catalog identity.
      targetInstance: `${target.biological_feature_id}@${target.record_key}`,
      rules: app.manualSpecificRules.map(({ feat, qual, val, color, cap }) => ({
        feat, qual, val, color, cap
      }))
    };
  });
  expect(reset.rules).toContainEqual({
    feat: 'CDS',
    qual: 'hash',
    // PD-OI-069 revision 2: "this" names the feature instance.
    val: `^${reset.targetInstance}$`,
    // PD-OI-2201: "This feature only" writes the type color value without a Legend name, never the palette's hex
    // named "other proteins"; Generate draws it in the type's color (below).
    color: 'palette',
    cap: ''
  });
  expect(reset.rules).toContainEqual(edited.rules[0]);

  const thirdRun = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    const result = await app.runAnalysis();
    const svg = new DOMParser().parseFromString(app.currentResults()[0]?.content || '', 'image/svg+xml').documentElement;
    const fillsById = Object.fromEntries(
      app.extractedFeatures
        .filter((feature) => feature.product === 'wsv360-like protein')
        .map((feature) => {
          const roots = [...svg.querySelectorAll('[data-gbdraw-feature-id]')]
            .filter((element) => element.getAttribute('data-gbdraw-feature-id') === feature.svg_id);
          const fills = [...roots, ...roots.flatMap((root) => [...root.querySelectorAll('[fill]')])]
            .map((element) => String(element.getAttribute('fill') || '').toLowerCase())
            .filter((fill) => fill && fill !== 'none');
          return [feature.svg_id, fills];
        })
    );
    return { result, errorLog: app.errorLog, fillsById };
  });
  expect(thirdRun.result).toEqual({ status: 'ok' });
  expect(thirdRun.errorLog).toBeNull();
  expect(thirdRun.fillsById[reset.targetId]).toContain(reset.defaultColor.toLowerCase());
  const siblingFills = Object.entries(thirdRun.fillsById)
    .filter(([featureId]) => featureId !== reset.targetId)
    .flatMap(([, fills]) => fills);
  expect(siblingFills).toContain('#ff00ff');
});

test('Region annotations expose and persist an explicit target-record selection', async ({ page }) => {
  await openApp(page, { waitForPalette: false });

  const genbank = `LOCUS       RecA                      10 bp    DNA     linear   UNA 01-JAN-2000
DEFINITION  first.
ACCESSION   RecA
VERSION     RecA
KEYWORDS    .
SOURCE      synthetic construct
  ORGANISM  synthetic construct
            .
FEATURES             Location/Qualifiers
ORIGIN
        1 aaaaaaaaaa
//
LOCUS       RecB                      12 bp    DNA     linear   UNA 01-JAN-2000
DEFINITION  second.
ACCESSION   RecB
VERSION     RecB
KEYWORDS    .
SOURCE      synthetic construct
  ORGANISM  synthetic construct
            .
FEATURES             Location/Qualifiers
ORIGIN
        1 cccccccccccc
//
`;
  await showDrawing(page, { kind: 'linear' });
  await page.evaluate((content) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearInputType('gb');
    app.setLinearSeqPrimaryFile(0, 'gb', new File([content], 'two-records.gb', {
      type: 'text/plain',
      lastModified: 1
    }));
    const set = app.addAnnotationSet('review');
    app.addCoordinateAnnotation(set, { start: 1, end: 10 });
  }, genbank);

  await page.locator('summary[aria-label="Region Annotations"]').press('Enter');
  const selector = page.locator('[data-setting="region-annotations"]').getByRole('combobox', { name: /^Target record/ });
  await expect(selector).toHaveCount(1);
  await expect(selector).toHaveValue('');
  await expect(selector.locator('option')).toHaveText([
    'Select target record',
    '#1 · RecA · 10 bp',
    '#2 · RecB · 12 bp'
  ], { timeout: 60000 });
  await expect(page.getByText('Choose the record that this annotation targets.')).toBeVisible();

  const rejected = await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis());
  expect(rejected.status).toBe('error');
  await expect(page.getByRole('alert', { name: 'Generation Error' }))
    .toContainText('Choose an available target record.');
  expect(rejected.error).toMatchObject({ code: 'ANNOTATION_TARGET',
    context: { reason: 'TARGET_RECORD' } });

  await selector.selectOption({ label: '#2 · RecB · 12 bp' });
  await expect(page.getByText('Choose the record that this annotation targets.')).toHaveCount(0);
  const target = await page.evaluate(() => (
    window.__GBDRAW_APP__.annotationSets[0].annotations[0].target.record
  ));
  expect(target).toEqual({ kind: 'recordId', value: 'RecB' });
});

// OV-3068: a field the user types into shows its model's value through `v-committed-value`. A render of the page
// that does not change the value (here a new Session title) leaves the text typed into the field, also during an IME
// composition; when the commit ends the field shows the stored value, with or without focus, once the commit has
// settled; a refused or normalized value is never left on screen.
const renderPageWithTitle = (page, title) => page.evaluate(async (next) => {
  window.__GBDRAW_APP__.sessionTitle = next;
  await new Promise((done) => { requestAnimationFrame(() => done()); });
}, title);
const annotationId = (page) => page.evaluate(() => window.__GBDRAW_APP__.annotationSets[0].annotations[0].id);
const openRegionAnnotationId = async (page) => {
  await openApp(page, { waitForPalette: false });
  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    app.addCoordinateAnnotation(app.addAnnotationSet('review'));
  });
  await page.locator('summary[aria-label="Region Annotations"]').press('Enter');
  return page.locator('[data-annotation-row]').getByLabel('Name', { exact: true });
};
/** Tab out of the field; its value in the first frame after it lost focus. */
const tabAndReadFirstFrame = async (locator) => {
  await locator.evaluate((field) => {
    field.__firstFrameAfterBlur = new Promise((done) => {
      field.addEventListener('blur', () => { requestAnimationFrame(() => done(field.value)); }, { once: true });
    });
  });
  await locator.press('Tab');
  return locator.evaluate((field) => field.__firstFrameAfterBlur);
};

// The Region annotation id field of one page, in an order that gives each step the value it starts from: the trimmed
// commit first (the id is still `region_1`), then typing through a render, an IME composition, and continuous typing.
test('Region annotation id: a kept commit, typing and an IME composition through a render of the page, and continuous typing', async ({ page }) => {
  const idInput = await openRegionAnnotationId(page);
  await test.step('A field whose commit keeps the old value shows that value once it loses focus', async () => {
    await idInput.selectText();
    // The id is stored trimmed, so the commit leaves `region_1` as it was.
    await idInput.pressSequentially('  region_1  ');
    await idInput.press('Tab');
    await expect(idInput).not.toBeFocused();
    await expect(idInput).toHaveValue('region_1');
    expect(await annotationId(page)).toBe('region_1');
  });
  await test.step('A text field that commits on change keeps typed text through a render of the page', async () => {
    await idInput.selectText();
    await idInput.pressSequentially('Repeat');
    await renderPageWithTitle(page, 'Render while typing');
    await expect(idInput).toBeFocused();
    await expect(idInput).toHaveValue('Repeat');
    expect(await annotationId(page)).toBe('region_1');
    await idInput.press('Tab');
    await expect.poll(() => annotationId(page)).toBe('Repeat');
    await expect(idInput).toHaveValue('Repeat');
  });
  await test.step('A field keeps the text of an IME composition through a render of the page', async () => {
    const cdp = await page.context().newCDPSession(page);
    await idInput.selectText();
    await cdp.send('Input.imeSetComposition', { text: 'かめ', selectionStart: 2, selectionEnd: 2 });
    await renderPageWithTitle(page, 'Render while composing');
    await cdp.send('Input.insertText', { text: '亀' });
    await expect(idInput).toBeFocused();
    await expect(idInput).toHaveValue('亀');
    await idInput.press('Tab');
    await expect.poll(() => annotationId(page)).toBe('亀');
  });
  await test.step('Region annotation IDs accept continuous typing without losing focus', async () => {
    await idInput.selectText();
    await idInput.pressSequentially('Repeat');
    await expect(idInput).toBeFocused();
    await expect(idInput).toHaveValue('Repeat');
    await idInput.press('Tab');
    await expect.poll(() => annotationId(page)).toBe('Repeat');
  });
});

test('A number field that commits on change keeps typed text through a render of the page', async ({ page }) => {
  await openApp(page, { waitForPalette: false });
  const scale = () => page.evaluate(() => window.__GBDRAW_APP__.adv.identity_scale);
  const min = page.locator('#circular-identity-scale-min');
  await min.evaluate((field) => { for (let at = field.closest('details'); at; at = at.parentElement.closest('details')) at.open = true; });
  await min.click();
  await min.pressSequentially('40');
  await renderPageWithTitle(page, 'Render while typing a number');
  await expect(min).toBeFocused();
  await expect(min).toHaveValue('40');
  expect(await scale()).toBeFalsy();
  await min.press('Tab');
  await expect.poll(async () => (await scale())?.[0]).toBe(40);
  await expect(min).toHaveValue('40');
});

// The Linear record row stores each keystroke; an empty row is refused, so the next render used to put the old row
// back while the field was empty, and the 3 typed next made 23.
test('A field that stores each keystroke keeps a refused text through a render of the page', async ({ page }) => {
  await openApp(page, { waitForPalette: false });
  await showDrawing(page, { kind: 'linear' });
  await page.evaluate((records) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearInputType('gb');
    app.addLinearSeq();
    records.forEach((content, index) => app.setLinearSeqPrimaryFile(index, 'gb', new File(
      [content], `typed-row-${index + 1}.gbk`, { type: 'text/plain', lastModified: index + 1 })));
    app.setLinearRecordLayoutEnabled(true);
  }, [makeComparisonGenbank('TypedRowA', 'atg'), makeComparisonGenbank('TypedRowB', 'gct')]);
  const row = page.getByLabel(/^Linear record row for #2 /);
  await (await reveal(row)).scrollIntoViewIfNeeded();
  await expect(row).toHaveValue('2');
  const stored = () => page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    return app.linearRecordRowFor(app.linearSeqs[1].uid, 2);
  });
  await row.selectText();
  await row.press('Backspace');
  await renderPageWithTitle(page, 'Render while the row is empty');
  await expect(row).toHaveValue('');
  await row.pressSequentially('3');
  await expect(row).toHaveValue('3');
  await expect.poll(stored).toBe(3);
  await row.selectText();
  await row.press('Backspace');
  await row.press('Tab');
  await expect(row, 'the refused empty row shows the stored row once the field is left').toHaveValue('3');
});

const loadCircularSession = async (page) => {
  page.on('dialog', (dialog) => dialog.accept());
  await openApp(page);
  await page.locator('input[accept*=".gbdraw"]').setInputFiles(
    join(repoRoot, 'gbdraw/web/gallery/sessions/HmmtDNA_ATskew.gbdraw'));
  await page.waitForFunction(() => !window.__GBDRAW_APP__.sessionImportPending
    && window.__GBDRAW_APP__.results.length > 0, null, { timeout: 180000 });
};

// The rule's write waits for a running rerender; while it waits, the field shows the typed name (the stored one
// would read as a refused edit), and after it the stored name.
test('A color rule legend name committed while a rerender runs never shows the old name', async ({ page }) => {
  test.setTimeout(300000);
  await loadCircularSession(page);
  await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    // The rule colors the cytochrome genes: a rule that colors no drawn feature asks Color Rule Not Shown (OV-4245),
    // also at each edit of it.
    Object.assign(app.newSpecRule, { feat: 'CDS', qual: 'product', val: 'cytochrome', color: '#112233', cap: 'Kinase' });
    await app.addSpecificRule();
  });
  const name = page.getByLabel('Color rule 1 legend name', { exact: true });
  await (await reveal(name)).scrollIntoViewIfNeeded();
  await expect(name).toHaveValue('Kinase');
  const rerendering = (busy) => page.evaluate(async (value) => {
    const { state } = await import('./js/state.js');
    state.labelReflowProcessing.value = value;
  }, busy);
  await rerendering(true);
  await name.click();
  await name.press('End');
  await name.pressSequentially('s');
  expect(await tabAndReadFirstFrame(name), 'the first frame after Tab').toBe('Kinases');
  await renderPageWithTitle(page, 'Render while the rule waits');
  await expect(name).toHaveValue('Kinases');
  const cap = () => page.evaluate(() => window.__GBDRAW_APP__.manualSpecificRules[0].cap);
  expect(await cap()).toBe('Kinase');
  await rerendering(false);
  await expect.poll(cap).toBe('Kinases');
  await expect(name).toHaveValue('Kinases');
});

/** The Legend list's names and the History's Undo count. */
const legendNamesAndUndoCount = (page) => page.evaluate(() => ({
  names: window.__GBDRAW_APP__.legendEntries.map((entry) => entry.caption),
  undoCount: window.__GBDRAW_HISTORY__.getUndoCount()
}));
/** Records the text of each `change` event the field receives, as the Legend name's own handler reads it. */
const recordChanges = (locator) => locator.evaluate((field) => {
  field.__changes = [];
  // A capture listener runs before the template's handler and the directive's settle.
  field.addEventListener('change', () => { field.__changes.push(field.value); }, true);
});

// One Load of the Gallery Session for three field journeys, in an order that leaves each the state it starts from:
// the refused name changes nothing, the rename changes only the CDS row, and Display start is another control.
test('Legend names committed by Enter, refused and accepted, and Display start, on one loaded Session', async ({ page }) => {
  test.setTimeout(300000);
  await loadCircularSession(page);
  await page.evaluate(() => window.__GBDRAW_APP__.openRightDrawerTab('legend'));
  // Enter commits the Legend name; a refused (empty) name shows the stored one again at once, while the field keeps
  // focus, so the row never looks deleted. The commit ran: the field's `change` carried the empty name, and the refusal
  // left the list and the History as they were.
  await test.step('A refused Legend name committed by Enter shows the stored name while the field keeps focus', async () => {
    const name = page.getByLabel('Legend entry CDS name', { exact: true });
    await expect(name).toHaveValue('CDS');
    const before = await legendNamesAndUndoCount(page);
    await recordChanges(name);
    await name.selectText();
    await name.press('Backspace');
    await name.press('Enter');
    await expect(name).toBeFocused();
    await expect(name).toHaveValue('CDS');
    expect(await name.evaluate((field) => field.__changes), 'the Enter committed the empty name').toEqual(['']);
    expect(await legendNamesAndUndoCount(page)).toEqual(before);
  });
  // Enter in the Legend name, which has no Enter handler of its own, commits by the browser's `change`: a valid name
  // renames the row and stays in the field, which keeps focus.
  await test.step('A Legend name committed by Enter renames the row and stays in the field', async () => {
    const name = page.getByLabel('Legend entry CDS name', { exact: true });
    await expect(name).toHaveValue('CDS');
    const row = (await legendNamesAndUndoCount(page)).names.indexOf('CDS');
    const field = page.locator('[data-legend-drawer-row]').nth(row).getByRole('textbox');
    await name.selectText();
    await name.pressSequentially('Coding');
    await field.press('Enter');
    await expect.poll(async () => (await legendNamesAndUndoCount(page)).names[row], { timeout: 60000 }).toBe('Coding');
    await expect(field).toBeFocused();
    await expect(field).toHaveValue('Coding');
  });
  // Display start commits after an await; an out-of-range start is refused with its error and the stored start shows.
  await test.step('Display start shows a valid start at once and the stored start after a refused one', async () => {
    await page.locator('[data-circular-inspect]').click();
    const start = page.getByLabel(/^Display start NC_012920\.1/);
    await expect(start).toBeVisible({ timeout: 180000 });
    await expect(start).toHaveValue('1');
    await start.selectText();
    await start.pressSequentially('100');
    expect(await tabAndReadFirstFrame(start), 'the first frame after Tab').toBe('100');
    await expect(start).toHaveValue('100');
    await start.selectText();
    await start.pressSequentially('99999999');
    await start.press('Tab');
    await expect(start).toHaveValue('100');
  });
});

// A rename of a Legend row that a color rule draws gives the row a new key and moves it (OV-3070); the list keys its
// rows by an identity the rename keeps, so the focus that Tab moved to the row's Stroke options stays on that control.
test('A renamed color rule row of the Legend list keeps the focus Tab moved to its own control', async ({ page }) => {
  test.setTimeout(300000);
  await loadCircularSession(page);
  await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    Object.assign(app.newSpecRule, { feat: 'CDS', qual: 'product', val: 'cytochrome', color: '#112233', cap: 'Cytochrome' });
    await app.addSpecificRule();
    app.openRightDrawerTab('legend');
  });
  const name = page.getByLabel('Legend entry Cytochrome name', { exact: true });
  await expect(name).toHaveValue('Cytochrome', { timeout: 180000 });
  await name.click();
  await name.press('End');
  await name.pressSequentially('s');
  await name.press('Tab');
  await expect(page.getByLabel('Legend entry Cytochromes name', { exact: true })).toHaveValue('Cytochromes');
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.manualSpecificRules[0].cap)).toBe('Cytochromes');
  await expect.poll(() => page.evaluate(() => {
    const focused = document.activeElement;
    return focused?.closest('[data-legend-drawer-row]') ? focused.getAttribute('aria-label') : null;
  }), 'focus stays on the renamed row\'s own Stroke options').toBe('Stroke options for Cytochromes');
});

// A row the Legend list moves while its name is being typed keeps the typed name and the focus (OV-3070): the move,
// here the grip's drop ("Move legend item"), neither commits the name nor shows another row's name in the field. Tab
// then renames that row once, in a step of its own. History joins an action without an owner, such as the drop, to
// the step that is open, which is the name field's, so the move is that step and Undo takes the rename back first.
test('A Legend name typed while the list moves its row keeps the typed name and the focus', async ({ page }) => {
  test.setTimeout(300000);
  await loadCircularSession(page);
  await page.evaluate(() => window.__GBDRAW_APP__.openRightDrawerTab('legend'));
  const name = page.getByLabel('Legend entry CDS name', { exact: true });
  await expect(name).toHaveValue('CDS');
  const before = await legendNamesAndUndoCount(page);
  const from = before.names.indexOf('CDS');
  const to = from === 0 ? before.names.length - 1 : 0;
  await recordChanges(name);
  await name.evaluate((field) => { field.__typedRow = true; });
  await name.selectText();
  await name.pressSequentially('Coding');
  // The grip's drop, called without a pointer so that the field keeps the focus.
  await page.evaluate(([at, place]) => {
    const app = window.__GBDRAW_APP__;
    app.legendReorder.from = at;
    app.dropLegendReorder(new DragEvent('drop', { cancelable: true }), place);
  }, [from, to]);
  await expect.poll(async () => (await legendNamesAndUndoCount(page)).names[to]).toBe('CDS');
  expect(await page.evaluate(() => document.activeElement?.__typedRow === true), 'the typed field keeps the focus').toBe(true);
  const field = page.locator('[data-legend-drawer-row]').nth(to).getByRole('textbox');
  await expect(field).toHaveValue('Coding');
  expect(await field.evaluate((input) => input.__changes), 'the move committed nothing').toEqual([]);
  await field.press('Tab');
  await expect.poll(async () => (await legendNamesAndUndoCount(page)).names[to], { timeout: 60000 }).toBe('Coding');
  expect(await field.evaluate((input) => input.__changes), 'one commit of the typed name').toEqual(['Coding']);
  // The Undo list, newest first: the rename, then the step that holds the move.
  const newSteps = () => page.evaluate((count) => {
    const undo = window.__GBDRAW_HISTORY__.timeline().undo;
    return undo.slice(0, undo.length - count).map((step) => step.label);
  }, before.undoCount);
  await expect.poll(newSteps).toHaveLength(2);
  expect((await newSteps())[0]).toBe('Rename legend item');
  await evaluateWithRetainedPromise(page, () => window.__GBDRAW_HISTORY__.undo());
  await expect.poll(async () => (await legendNamesAndUndoCount(page)).names[to], 'Undo takes the rename back').toBe('CDS');
  await evaluateWithRetainedPromise(page, () => window.__GBDRAW_HISTORY__.undo());
  await expect.poll(async () => (await legendNamesAndUndoCount(page)).names, 'and then the move').toEqual(before.names);
});

// The Legend list's focus hold (app/list-focus.js) on a keyed list of its own. When the focus does not come back to
// the held field after the render, because a dialog the render mounts took it, the field's edit ends then: its held
// `change` commits the typed name to its own row, and its `focusout` reaches the page, where History ends the field's
// step. A row the render removes takes its typed name with it (OV-3255): nothing is committed, neither into it nor
// into the row that takes its place, and no listener is left on its field.
const LIST_FOCUS_PAGE = `<!doctype html><html><body>
<div id="app">
  <div v-if="dialog" v-takes-focus><button id="dialog-button">OK</button></div>
  <div v-keeps-list-focus>
    <div v-for="(row, idx) in rows" :key="row.id">
      <input :aria-label="'name ' + row.id" v-committed-value="row.name" @change="commit(idx, $event.target.value)">
    </div>
  </div>
  <button id="outside">outside</button>
</div>
<script src="./vendor/vue/vue.global.prod.js"></script>
<script type="module">
import { keepsListFocus } from './js/app/list-focus.js';
import { committedValue } from './js/app/committed-value.js';
const state = window.S = Vue.reactive({
  rows: [{ id: 'a', name: 'Alpha' }, { id: 'b', name: 'Beta' }, { id: 'c', name: 'Gamma' }], dialog: false
});
window.commits = [];
window.focusouts = [];
// Every \`change\`, the browser's included, seen before the list can hold it back.
window.changes = [];
document.addEventListener('change', (event) => window.changes.push(event.target.getAttribute('aria-label')), true);
// A commit by the row's place, as the Legend list's rename makes it.
const commit = (idx, value) => {
  const row = state.rows[idx];
  window.commits.push([row ? row.id : null, value]);
  if (row) row.name = value;
};
const app = Vue.createApp({ setup: () => ({ ...Vue.toRefs(state), commit }) });
app.directive('keeps-list-focus', keepsListFocus);
app.directive('committed-value', committedValue);
app.directive('takes-focus', { mounted: (element) => element.querySelector('button').focus() });
app.mount('#app');
document.getElementById('app').addEventListener('focusout', (event) => window.focusouts.push(event.target.getAttribute('aria-label')));
window.ready = true;
</script></body></html>`;

test('A Legend list field ends its edit when a dialog takes its focus, and commits nothing when its row leaves', async ({ page }) => {
  await page.route('**/gbdraw/web/list-focus-test.html', (route) => route.fulfill({ contentType: 'text/html', body: LIST_FOCUS_PAGE }));
  const open = async () => {
    await page.goto('/gbdraw/web/list-focus-test.html');
    await page.waitForFunction(() => window.ready === true);
  };
  const typeX = async () => {
    const field = page.getByLabel('name a', { exact: true });
    await field.click();
    await field.press('End');
    await field.pressSequentially('X');
  };

  await open();
  await typeX();
  await page.evaluate(() => { window.S.dialog = true; });
  await expect.poll(() => page.evaluate(() => window.commits), 'the typed name commits to its row').toEqual([['a', 'AlphaX']]);
  expect(await page.evaluate(() => [document.activeElement.id, window.focusouts])).toEqual(['dialog-button', ['name a']]);

  // The row leaves the list, at once or after a move that left its typed name owed.
  for (const moveFirst of [false, true]) {
    await open();
    await typeX();
    if (moveFirst) {
      // Row a goes to the end, so Vue moves its element: the browser's `change` is held back and owed.
      await page.evaluate(() => { window.S.rows.push(window.S.rows.shift()); });
      await expect(page.getByLabel('name a', { exact: true })).toBeFocused();
      expect(await page.evaluate(() => [window.changes, window.commits]), 'a change was held back').toEqual([['name a'], []]);
    }
    await page.evaluate(() => {
      window.removed = document.activeElement;
      window.S.rows.splice(window.S.rows.findIndex((row) => row.id === 'a'), 1);
    });
    await expect(page.getByLabel('name a', { exact: true })).toHaveCount(0);
    await page.locator('#outside').click();
    // A blur of the removed field, as a later one would come, finds no listener that commits.
    await page.evaluate(() => window.removed.dispatchEvent(new FocusEvent('blur')));
    expect(await page.evaluate(() => window.commits), `nothing is committed (moved first: ${moveFirst})`).toEqual([]);
    await expect(page.getByLabel('name b', { exact: true })).toHaveValue('Beta');
  }
});

test('@comparison-contract GFF annotation targets follow FASTA record order', async ({ page }) => {
  await openApp(page, { waitForPalette: false });

  const gff = `##gff-version 3
##sequence-region RecB 1 12
RecB\ttest\tgene\t1\t3\t.\t+\t.\tID=gene_b
##sequence-region RecA 1 10
RecA\ttest\tgene\t2\t4\t.\t+\t.\tID=gene_a
`;
  const fasta = `>RecB
CCCCCCCCCCCC
>RecA
AAAAAAAAAA
`;
  await showDrawing(page, { kind: 'linear' });
  await page.evaluate(({ gffText, fastaText }) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearInputType('gff');
    app.setLinearSeqPrimaryFile(0, 'gff', new File([gffText], 'records.gff3', {
      type: 'text/plain',
      lastModified: 2
    }));
    app.setLinearSeqPrimaryFile(0, 'fasta', new File([fastaText], 'records.fasta', {
      type: 'text/plain',
      lastModified: 3
    }));
    const set = app.addAnnotationSet('gff-review');
    app.addCoordinateAnnotation(set, { start: 1, end: 3 });
  }, { gffText: gff, fastaText: fasta });

  await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    await app.refreshLinearRecordSelectors();
    await app.setLinearRecordLayoutEnabled(true);
    await app.setLinearComparisonGlobalAction('losat');
  });
  expect(await page.evaluate(() => window.__GBDRAW_APP__.linearSeqs
    .map((seq) => seq.region_record_id))).toEqual(['RecB', 'RecA']);
  await expect(page.locator('[data-linear-source-card]')).toHaveCount(1);
  await expect(page.locator('[data-linear-source-card]').getByRole('button', { name: /^Choose (GenBank \/ DDBJ File|GFF3|FASTA)$/ })).toHaveCount(2);
  await page.locator('summary[aria-label="Region Annotations"]').press('Enter');
  await expect(page.locator('[data-setting="region-annotations"]').getByRole('combobox', { name: /^Target record/ }).locator('option')).toHaveText([
    'Select target record',
    '#1 · RecB · 12 bp',
    '#2 · RecA · 10 bp'
  ], { timeout: 60000 });
});

test('protein raw cache survives cancellation and derived options preserve search identity', { tag: '@comparison-contract' }, async ({
  page
}) => {
  test.setTimeout(420000);
  await installDiagramRequestObserver(page);
  await page.addInitScript(() => {
    window.__GBDRAW_DERIVED_EXECUTOR_CALLS__ = 0;
    const nativePostMessage = Worker.prototype.postMessage;
    Worker.prototype.postMessage = function (message, transfer) {
      if (message?.operation === 'convertLosatpPairsToGenomicPayload'
          && window.__GBDRAW_PAUSE_PROTEIN_CONVERSION__) {
        window.__GBDRAW_PROTEIN_CONVERSION_PAUSED__ = true;
        return;
      }
      return nativePostMessage.call(this, message, transfer);
    };
    window.__GBDRAW_LOSAT_EXECUTOR__ = async (jobs, options) => {
      window.__GBDRAW_DERIVED_EXECUTOR_CALLS__ += 1;
      const fastaIds = (text) => [...String(text || '').matchAll(/^>([^\s]+)/gm)]
        .map((match) => match[1]);
      return jobs.map((job) => {
        const queryIds = fastaIds(options.sequences.get(job.querySequenceKey));
        const subjectIds = fastaIds(options.sequences.get(job.subjectSequenceKey));
        const rows = queryIds.flatMap((queryId) => subjectIds.map((subjectId, index) => [
          queryId,
          subjectId,
          '90',
          '10',
          '0',
          '0',
          '1',
          '10',
          '1',
          '10',
          '1e-20',
          String(300 - index)
        ].join('\t')));
        return { cacheKey: job.cacheKey, text: `${rows.join('\n')}\n` };
      });
    };
  });
  await openApp(page, { waitForPalette: false });

  await showDrawing(page, { kind: 'linear' });
  await page.evaluate(async (records) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearInputType('gb');
    app.addLinearSeq();
    records.forEach((content, index) => app.setLinearSeqPrimaryFile(
      index,
      'gb',
      new File([content], `derived-${index + 1}.gbk`, {
        type: 'text/plain',
        lastModified: index + 1
      })
    ));
    Object.assign(app.form, {
      legend: 'bottom',
      show_gc: false,
      show_skew: false,
      show_depth: false,
      show_labels_linear: 'none'
    });
    await app.setLinearComparisonGlobalAction('losat');
    app.setLinearComparisonLosatMode('blastp');
    app.setLinearComparisonLosatpMode('collinear');
    app.losatExecution.executionMode = 'serial';
    app.losat.blastp.collinearInferOrthogroups = true;
    for (const field of [
      'orthogroupMembershipMode',
      'orthogroupMemberMaxHits',
      'collinearMinAnchors',
      'collinearMaxUnitGap',
      'collinearMaxDiagonalDrift',
      'collinearMaxConflictsInMergeGap',
      'collinearMaxParalogLinksPerOrthogroup',
      'collinearUnitMode',
      'collinearAnchorMode',
      'collinearMergeOrientation',
      'collinearColorMode',
      'collinearSearchScope'
    ]) delete app.losat.blastp[field];
  }, [
    makeDerivedOptionGenbank('DerivedA', 'atg'),
    makeDerivedOptionGenbank('DerivedB', 'gct')
  ]);

  const runAndInspect = () => evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    const { state } = await import('/gbdraw/web/js/state.js');
    const plain = (value) => JSON.parse(JSON.stringify(value ?? null));
    const result = await app.runAnalysis();
    const selected = app.currentResults()[app.selectedResultIndex];
    const svg = String(selected?.content || '');
    const latestDerived = [...state.losatDerivedCache.value.values()].at(-1);
    return {
      result,
      errorSummary: String(app.errorLog?.summary || ''),
      executorCalls: Number(window.__GBDRAW_DERIVED_EXECUTOR_CALLS__ || 0),
      rawKeys: [...state.losatCache.value.keys()].sort(),
      derivedCacheSize: state.losatDerivedCache.value.size,
      provenance: plain(latestDerived?.payload?.provenance),
      telemetry: plain(app.lastRunInfo?.losatTelemetry),
      svg,
      matchCount: (svg.match(/data-gbdraw-match-id=/g) || []).length
    };
  });

  const cancelAfterRawSearch = async () => {
    await page.evaluate(() => {
      window.__GBDRAW_PROTEIN_CONVERSION_PAUSED__ = false;
      window.__GBDRAW_PAUSE_PROTEIN_CONVERSION__ = true;
      window.__GBDRAW_CANCELED_PROTEIN_RUN__ = window.__GBDRAW_APP__.runAnalysis();
    });
    await page.waitForFunction(() => window.__GBDRAW_PROTEIN_CONVERSION_PAUSED__);
    await page.getByRole('button', { name: /Cancel$/ }).click();
    const outcome = await evaluateWithRetainedPromise(page, async () => {
      window.__GBDRAW_PAUSE_PROTEIN_CONVERSION__ = false;
      return window.__GBDRAW_CANCELED_PROTEIN_RUN__;
    });
    expect(outcome).toEqual({ status: 'canceled' });
  };

  // A completed raw search must survive cancellation before the first Result.
  await cancelAfterRawSearch();
  expect(await page.evaluate(async () => {
    const { state } = await import('/gbdraw/web/js/state.js');
    return {
      calls: window.__GBDRAW_DERIVED_EXECUTOR_CALLS__,
      committedRaw: state.losatCache.value.size,
      results: state.results.value.length,
      processing: state.processing.value
    };
  })).toEqual({ calls: 1, committedRaw: 0, results: 0, processing: false });
  await page.evaluate(() => {
    window.__GBDRAW_APP__.losat.blastp.orthogroupMemberMaxHits = 5;
  });
  // Repeated cancellation must not consume the retained raw entries either.
  await cancelAfterRawSearch();
  const recovered = await runAndInspect();
  expect(recovered.result, recovered.errorSummary).toEqual({ status: 'ok' });
  expect(recovered.executorCalls).toBe(1);
  expect(recovered.rawKeys).toHaveLength(4);
  expect(recovered.matchCount).toBeGreaterThan(0);
  expect(recovered.provenance.orthogroup.memberMaxHits).toBe(5);
  expect(recovered.telemetry).toMatchObject({ cacheMisses: 0, proteinDerivedPayloadCacheMisses: 1 });

  // A changed search setting must miss; canceling it preserves the prior Result.
  await page.evaluate(() => { window.__GBDRAW_APP__.losat.blastp.candidateLimit = 7; });
  await cancelAfterRawSearch();
  expect(await page.evaluate(() => window.__GBDRAW_APP__.currentResults()[0].content)).toBe(recovered.svg);
  const changedSearch = await runAndInspect();
  expect(changedSearch.result, changedSearch.errorSummary).toEqual({ status: 'ok' });
  expect(changedSearch.executorCalls).toBe(2);

  // Explicit clearing invalidates both committed and unfinished-generation reuse.
  await page.evaluate(() => { window.__GBDRAW_APP__.losat.blastp.candidateLimit = 9; });
  await cancelAfterRawSearch();
  await page.evaluate(() => window.__GBDRAW_APP__.clearLosatCache());
  const cleared = await runAndInspect();
  expect(cleared.result, cleared.errorSummary).toEqual({ status: 'ok' });
  expect(cleared.executorCalls).toBe(4);

  // A different protein input cannot inherit the canceled run's raw evidence.
  await page.evaluate(() => { window.__GBDRAW_APP__.losat.blastp.candidateLimit = 11; });
  await cancelAfterRawSearch();
  await page.evaluate((content) => {
    window.__GBDRAW_APP__.setLinearSeqPrimaryFile(0, 'gb', new File(
      [content], 'changed-proteins.gbk', { type: 'text/plain', lastModified: 3 }
    ));
  }, makeDerivedOptionGenbank('DerivedA', 'atg').replaceAll('MKKKKKKKKK', 'MAAAAAAAAA'));
  const changedInput = await runAndInspect();
  expect(changedInput.result, changedInput.errorSummary).toEqual({ status: 'ok' });
  expect(changedInput.executorCalls).toBe(6);
  await page.evaluate(() => Object.assign(window.__GBDRAW_APP__.losat.blastp, {
    candidateLimit: null,
    orthogroupMemberMaxHits: null
  }));

  const omittedDefaults = await runAndInspect();
  expect(omittedDefaults.result).toEqual({ status: 'ok' });
  expect(omittedDefaults.errorSummary).toBe('');
  expect(omittedDefaults.executorCalls).toBeGreaterThan(0);
  expect(omittedDefaults.provenance.collinear.unitMode).toEqual({
    requested: 'auto',
    effectiveKinds: ['locus']
  });
  const rawExecutorCalls = omittedDefaults.executorCalls;
  const rawKeys = omittedDefaults.rawKeys;

  await page.evaluate(() => Object.assign(window.__GBDRAW_APP__.losat.blastp, {
    orthogroupMembershipMode: 'anchor_core_v1',
    orthogroupMemberMaxHits: null,
    collinearMinAnchors: 1,
    collinearMaxUnitGap: 0,
    collinearMaxDiagonalDrift: 0,
    collinearMaxConflictsInMergeGap: 1,
    collinearMaxParalogLinksPerOrthogroup: 2,
    collinearUnitMode: 'auto',
    collinearAnchorMode: 'rbh',
    collinearMergeOrientation: 'strand',
    collinearColorMode: 'orientation',
    collinearSearchScope: 'adjacent'
  }));
  const explicitDefaults = await runAndInspect();
  expect(explicitDefaults.result).toEqual({ status: 'ok' });
  expect(explicitDefaults.svg).toBe(omittedDefaults.svg);
  expect(explicitDefaults.executorCalls).toBe(rawExecutorCalls);
  expect(explicitDefaults.rawKeys).toEqual(rawKeys);

  await page.evaluate(() => Object.assign(window.__GBDRAW_APP__.losat.blastp, {
    collinearUnitMode: 'cds',
    collinearAnchorMode: 'all',
    collinearMergeOrientation: 'strand'
  }));
  const nonDefaultCollinear = await runAndInspect();
  expect(nonDefaultCollinear.result).toEqual({ status: 'ok' });
  expect(nonDefaultCollinear.executorCalls).toBe(rawExecutorCalls);
  expect(nonDefaultCollinear.rawKeys).toEqual(rawKeys);
  expect(nonDefaultCollinear.telemetry).toMatchObject({
    cacheMisses: 0,
    proteinDerivedPayloadCacheHits: 0,
    proteinDerivedPayloadCacheMisses: 1
  });
  expect(nonDefaultCollinear.provenance.collinear).toMatchObject({
    unitMode: { requested: 'cds', effectiveKinds: ['cds'] },
    anchorMode: 'all',
    parameters: { mergeOrientation: 'strand' }
  });

  await page.evaluate(() => {
    window.__GBDRAW_APP__.losat.blastp.orthogroupMemberMaxHits = 1;
  });
  const memberLimit = await runAndInspect();
  expect(memberLimit.result).toEqual({ status: 'ok' });
  expect(memberLimit.executorCalls).toBe(rawExecutorCalls);
  expect(memberLimit.rawKeys).toEqual(rawKeys);
  expect(memberLimit.provenance.orthogroup.memberMaxHits).toBe(1);
  expect(memberLimit.telemetry).toMatchObject({
    cacheMisses: 0,
    proteinDerivedPayloadCacheMisses: 1
  });

  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    app.setLinearComparisonLosatpMode('pairwise');
    app.losat.blastp.maxHits = 1;
  });
  const pairwiseOne = await runAndInspect();
  expect(pairwiseOne.result).toEqual({ status: 'ok' });
  const pairwiseExecutorCalls = pairwiseOne.executorCalls;
  const pairwiseRawKeys = pairwiseOne.rawKeys;
  await page.evaluate(() => {
    window.__GBDRAW_APP__.losat.blastp.maxHits = 2;
  });
  const pairwiseTwo = await runAndInspect();
  expect(pairwiseTwo.result).toEqual({ status: 'ok' });
  expect(pairwiseTwo.executorCalls).toBe(pairwiseExecutorCalls);
  expect(pairwiseTwo.rawKeys).toEqual(pairwiseRawKeys);
  expect(pairwiseTwo.matchCount).toBeGreaterThan(pairwiseOne.matchCount);

  const rejected = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    const selectedBefore = String(app.currentResults()[app.selectedResultIndex]?.content || '');
    app.losat.blastp.maxHits = 0;
    const executorCallsBefore = window.__GBDRAW_DERIVED_EXECUTOR_CALLS__;
    const result = await app.runAnalysis();
    return {
      result,
      errorSummary: String(app.errorLog?.summary || ''),
      executorCallsUnchanged:
        window.__GBDRAW_DERIVED_EXECUTOR_CALLS__ === executorCallsBefore,
      committedResultPreserved:
        String(app.currentResults()[app.selectedResultIndex]?.content || '') === selectedBefore
    };
  });
  expect(rejected).toMatchObject({
    result: { status: 'error' },
    executorCallsUnchanged: true,
    committedResultPreserved: true
  });
  expect(rejected.errorSummary).toMatch(/Pairwise display max hits/i);
});

// OIC-015: observe the jobs submitted to LOSAT and the resulting typed render,
// so a file-card count or an All label cannot stand in for record coverage.
const installCompleteRecordComparisonExecutor = async (page) => {
  await installDiagramRequestObserver(page);
  await page.addInitScript(() => {
    window.__GBDRAW_COMPLETE_RECORD_JOBS__ = [];
    window.__GBDRAW_LOSAT_EXECUTOR__ = async (jobs, options) => {
      window.__GBDRAW_COMPLETE_RECORD_JOBS__.push(jobs.map((job) => ({
        query: [...job.queryRecordIndexes].sort((a, b) => a - b),
        subject: [...job.subjectRecordIndexes].sort((a, b) => a - b),
        pairs: job.recordPairs
      })));
      const ids = (key) => [...options.sequences.get(key).matchAll(/^>([^\s]+)/gm)]
        .map((match) => match[1]);
      return jobs.map((job) => ({
        cacheKey: job.cacheKey,
        text: ids(job.querySequenceKey).flatMap((query) => ids(job.subjectSequenceKey)
          .map((subject) => [query, subject, 99, 10, 0, 0, 1, 10, 1, 10, '1e-30', 150]
            .join('\t'))).join('\n') + '\n'
      }));
    };
  });
};

const uploadCompleteRecordSources = async (page, contents =
  ['UpperA', 'UpperB', 'LowerA', 'LowerB', 'LowerC'].map((id) => makeDerivedOptionGenbank(id))
) => {
  await showDrawing(page, { kind: 'linear' });
  await page.evaluate(async (contents) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearInputType('gb');
    const upload = async (index, chunks, name) => {
      app.setLinearSeqPrimaryFile(index, 'gb', new File(chunks, name, {
        type: 'text/plain', lastModified: 1
      }));
      await app.refreshLinearRecordSelectors();
    };
    await upload(0, contents.slice(0, 2), 'upper.gbff');
    app.addLinearSeq();
    await upload(app.linearSeqs.length - 1, contents.slice(2), 'lower.gbff');
    Object.assign(app.form, {
      show_gc: false, show_skew: false, show_depth: false,
      show_labels_linear: 'none', legend: 'bottom'
    });
    Object.assign(app.adv, { min_bitscore: 0, evalue: 1, identity: 0, alignment_length: 0 });
    app.losatExecution.executionMode = 'serial';
    await app.setLinearRecordLayoutEnabled(true);
    app.linearSeqs.forEach((seq, index) => app.setLinearRecordRow(seq.uid, index < 2 ? 1 : 2));
    await app.setLinearComparisonGlobalAction('losat');
  }, contents);
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.linearSeqs
    .map((seq) => seq.region_record_id))).toEqual([
    'UpperA', 'UpperB', 'LowerA', 'LowerB', 'LowerC'
  ]);
};

const completeComparisonSnapshot = (page) => page.evaluate(() => {
  const app = window.__GBDRAW_APP__;
  const request = window.__GBDRAW_DIAGRAM_RUNS__.at(-1);
  const svg = new DOMParser().parseFromString(app.currentResults()[0].content, 'image/svg+xml');
  const pairKeys = [...svg.querySelectorAll('[data-pairwise-match-style]')].map((node) => [
    Number(node.getAttribute('data-query-record-index')),
    Number(node.getAttribute('data-subject-record-index'))
  ].join('->'));
  return {
    error: app.errorLog,
    // LOSAT rows carry the displayed record IDs, so they never raise the PD-OI-074 notice.
    comparisonWarnings: app.comparisonWarnings,
    selectors: request.records.map((record) => record.selector.value),
    rows: request.records.map((record) => record.presentation.gridRow),
    pairs: request.comparisons.filter((comparison) => comparison.kind === 'nucleotideBlast')
      .map((comparison) => [comparison.queryRecordIndex, comparison.subjectRecordIndex]),
    svgPairs: [...new Set(pairKeys)].sort(),
    sourceCount: new Set(request.records.map((record) => record.source.resourceId)).size,
    jobs: window.__GBDRAW_COMPLETE_RECORD_JOBS__
  };
});

test('@comparison-contract File source order moves multi-record blocks through pointer, keyboard, Generate, and Session Load', async ({ page }, testInfo) => {
  test.setTimeout(300000);
  await installCompleteRecordComparisonExecutor(page);
  await openApp(page);
  await uploadCompleteRecordSources(page);
  await page.evaluate(() => window.__GBDRAW_APP__.setLinearComparisonLosatMode('blastn'));
  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });

  const sources = page.locator('[data-linear-source-card]');
  await expect(sources).toHaveCount(2);
  await expect(sources.nth(0).locator('[data-linear-record-card]')).toHaveCount(2);
  await expect(sources.nth(1).locator('[data-linear-record-card]')).toHaveCount(3);
  await expect(sources.nth(0).locator('[data-linear-source-records]')).not.toHaveAttribute('open', '');
  await expect(page.getByLabel('Arrange in rows')).toBeChecked();
  await expect(page.getByRole('button', { name: 'Move File 1 up' })).toBeDisabled();
  await expect(page.getByRole('button', { name: 'Move File 2 down' })).toBeDisabled();

  const before = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    window.__GBDRAW_RESULT_BEFORE_SOURCE_MOVE__ = app.currentResults()[0].content;
    return {
      selectors: app.linearSeqs.map((seq) => seq.region_record_id),
      uids: app.linearSeqs.map((seq) => seq.uid),
      rows: Object.fromEntries(app.linearRecordRows.map(({ uid, row }) => [uid, row])),
      edges: app.linearComparisonResolution.edges.map(({ edgeKey }) => edgeKey).sort(),
      cache: app.losatCacheInfo.map(({ edgeKey, queryIndex, subjectIndex }) => (
        [edgeKey, queryIndex, subjectIndex]
      )).sort(([left], [right]) => left.localeCompare(right)),
      undoCount: window.__GBDRAW_HISTORY__.getUndoCount(),
      runCount: window.__GBDRAW_DIAGRAM_RUNS__.length
    };
  });
  expect(before.selectors).toEqual(['UpperA', 'UpperB', 'LowerA', 'LowerB', 'LowerC']);
  const upperRow = before.rows[before.uids[0]];
  const lowerRow = before.rows[before.uids[2]];
  const expectedMovedRows = Object.fromEntries([
    ...before.uids.slice(2).map((uid) => [uid, upperRow]),
    ...before.uids.slice(0, 2).map((uid) => [uid, lowerRow])
  ]);
  const expectedMovedEdges = before.uids.slice(2).flatMap((queryUid) => (
    before.uids.slice(0, 2).map((subjectUid) => `${queryUid}->${subjectUid}`)
  )).sort();

  await page.getByRole('button', { name: 'Move File 2 up' }).click();
  await expect(sources.nth(0)).toContainText('lower.gbff');
  await expect(sources.nth(1)).toContainText('upper.gbff');
  const moved = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    return {
      selectors: app.linearSeqs.map((seq) => seq.region_record_id),
      uids: app.linearSeqs.map((seq) => seq.uid),
      groups: app.linearSourceGroups.map((source) => source.records.map(({ sequence }) => sequence.region_record_id)),
      domUids: [...document.querySelectorAll('[data-linear-source-card]')]
        .map((card) => card.dataset.linearSourceCard),
      sourceUids: app.linearSourceGroups.map((source) => source.uid),
      rows: Object.fromEntries(app.linearRecordRows.map(({ uid, row }) => [uid, row])),
      edges: app.linearComparisonResolution.edges.map(({ edgeKey }) => edgeKey).sort(),
      cache: app.losatCacheInfo.map(({ edgeKey, queryIndex, subjectIndex }) => (
        [edgeKey, queryIndex, subjectIndex]
      )).sort(([left], [right]) => left.localeCompare(right)),
      canonicalComparisonCount: app.files.linearCanonicalComparisons.length,
      undoCount: window.__GBDRAW_HISTORY__.getUndoCount(),
      resultPreserved: app.currentResults()[0].content === window.__GBDRAW_RESULT_BEFORE_SOURCE_MOVE__,
      runCount: window.__GBDRAW_DIAGRAM_RUNS__.length
    };
  });
  expect(moved).toMatchObject({
    selectors: ['LowerA', 'LowerB', 'LowerC', 'UpperA', 'UpperB'],
    groups: [['LowerA', 'LowerB', 'LowerC'], ['UpperA', 'UpperB']],
    domUids: moved.sourceUids,
    rows: expectedMovedRows,
    edges: expectedMovedEdges,
    canonicalComparisonCount: 0,
    undoCount: before.undoCount + 1,
    resultPreserved: true,
    runCount: before.runCount
  });
  expect(moved.uids).toEqual([...before.uids.slice(2), ...before.uids.slice(0, 2)]);
  expect(moved.cache.map(([edgeKey]) => edgeKey)).toEqual(before.cache.map(([edgeKey]) => edgeKey));
  expect(moved.cache).not.toEqual(before.cache);

  await evaluateWithRetainedPromise(page, () => window.__GBDRAW_HISTORY__.undo());
  await expect.poll(() => page.evaluate(() => ({
    uids: window.__GBDRAW_APP__.linearSeqs.map((seq) => seq.uid),
    rows: Object.fromEntries(window.__GBDRAW_APP__.linearRecordRows.map(({ uid, row }) => [uid, row]))
  }))).toEqual({ uids: before.uids, rows: before.rows });
  await evaluateWithRetainedPromise(page, () => window.__GBDRAW_HISTORY__.redo());
  await expect.poll(() => page.evaluate(() => ({
    uids: window.__GBDRAW_APP__.linearSeqs.map((seq) => seq.uid),
    rows: Object.fromEntries(window.__GBDRAW_APP__.linearRecordRows.map(({ uid, row }) => [uid, row]))
  }))).toEqual({ uids: moved.uids, rows: expectedMovedRows });

  await page.getByRole('button', { name: 'Move File 1 down' }).press('Space');
  await expect(sources.nth(0)).toContainText('upper.gbff');
  await page.getByRole('button', { name: 'Move File 2 up' }).press('Enter');
  await expect(sources.nth(0)).toContainText('lower.gbff');
  await expect(page.getByRole('button', { name: 'Move File 1 up' })).toBeDisabled();
  await expect(page.getByRole('button', { name: 'Move File 2 down' })).toBeDisabled();

  await page.setViewportSize({ width: 390, height: 844 });
  // Generate and Load showed the Preview pane; the File cards are in Settings.
  await showPhonePane(page, 'settings');
  await sources.first().scrollIntoViewIfNeeded();
  await expect(page.getByRole('button', { name: 'Move File 1 down' })).toBeVisible();
  await expect(sources.first().getByRole('button', { name: 'Remove' })).toBeVisible();
  expect(await sources.evaluateAll((cards) => cards.every((card) => card.scrollWidth <= card.clientWidth))).toBe(true);
  await page.screenshot({ path: testInfo.outputPath('file-source-order-mobile.png') });
  await page.setViewportSize({ width: 1280, height: 900 });

  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  const generated = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    const request = window.__GBDRAW_DIAGRAM_RUNS__.at(-1);
    const svg = new DOMParser().parseFromString(app.currentResults()[0].content, 'image/svg+xml');
    return {
      selectors: request.records.map((record) => record.selector.value),
      rows: request.records.map((record) => record.presentation.gridRow),
      sourceIds: request.records.map((record) => record.source.resourceId),
      svgRows: [...svg.querySelectorAll('[data-record-row]')].map((group) => ({
        key: group.getAttribute('data-record-key'),
        row: Number(group.getAttribute('data-record-row'))
      }))
    };
  });
  expect(generated.selectors).toEqual(['LowerA', 'LowerB', 'LowerC', 'UpperA', 'UpperB']);
  expect(generated.rows).toEqual([upperRow, upperRow, upperRow, lowerRow, lowerRow]);
  expect(generated.svgRows.map(({ row }) => row)).toEqual([0, 0, 0, 1, 1]);
  expect(new Set(generated.sourceIds.slice(0, 3)).size).toBe(1);
  expect(new Set(generated.sourceIds.slice(3)).size).toBe(1);
  expect(generated.sourceIds[0]).not.toBe(generated.sourceIds[3]);

  const saved = page.waitForEvent('download');
  await evaluateWithRetainedPromise(page, async () => {
    window.__GBDRAW_APP__.sessionTitle = 'linear-source-order';
    await window.__GBDRAW_APP__.saveSessionWithTitle();
  });
  const savedPath = await (await saved).path();
  expect(readFileSync(savedPath, 'utf8')).not.toContain('"fileOrder"');

  await page.reload({ waitUntil: 'domcontentloaded' });
  await waitForAppShell(page);
  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(savedPath);
  await expectSessionLoadedWithoutWarnings(page);
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.linearSeqs
    .map((seq) => seq.region_record_id))).toEqual(['LowerA', 'LowerB', 'LowerC', 'UpperA', 'UpperB']);
  await expect(page.locator('[data-linear-source-card]').nth(0)).toContainText('lower.gbff');
  await expect(page.locator('[data-linear-source-card]').nth(1)).toContainText('upper.gbff');
  expect(await page.evaluate(() => Object.fromEntries(window.__GBDRAW_APP__.linearRecordRows
    .map(({ uid, row }) => [uid, row])))).toEqual(expectedMovedRows);
  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  expect(await page.evaluate(() => {
    const request = window.__GBDRAW_DIAGRAM_RUNS__.at(-1);
    return {
      selectors: request.records.map((record) => record.selector.value),
      rows: request.records.map((record) => record.presentation.gridRow)
    };
  })).toEqual({
    selectors: ['LowerA', 'LowerB', 'LowerC', 'UpperA', 'UpperB'],
    rows: [upperRow, upperRow, upperRow, lowerRow, lowerRow]
  });

  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    app.setLinearRecordRow(app.linearSeqs[0].uid, app.linearRecordRows.at(-1).row);
  });
  await expect(page.locator('[data-linear-source-move-blocked]')).toContainText('does not give each File its own consecutive rows');
  await expect(page.getByRole('button', { name: 'Move File 1 down' })).toBeDisabled();
  await expect(page.getByRole('button', { name: 'Move File 2 up' })).toBeDisabled();
  await page.evaluate(() => window.__GBDRAW_APP__.setLinearRecordLayoutEnabled(false));
  await expect(page.getByLabel('Arrange in rows')).not.toBeChecked();
  await expect(page.locator('[data-linear-source-move-blocked]')).toContainText('does not give each File its own consecutive rows');
  await expect(page.getByRole('button', { name: 'Move File 1 down' })).toBeDisabled();
  await expect(page.getByRole('button', { name: 'Move File 2 up' })).toBeDisabled();

  const customBefore = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    return {
      uids: app.linearSeqs.map((seq) => seq.uid),
      rows: app.linearRecordRows.map(({ uid, row }) => [uid, row]),
      comparisonPlan: JSON.stringify(app.linearComparisonPlan),
      resolvedEdges: app.linearComparisonResolution.edges.map(({ edgeKey }) => edgeKey),
      canonicalComparisons: JSON.stringify(app.files.linearCanonicalComparisons),
      cache: app.losatCacheInfo.map(({ edgeKey, queryIndex, subjectIndex }) => (
        [edgeKey, queryIndex, subjectIndex]
      )),
      result: app.currentResults()[0].content,
      history: window.__GBDRAW_HISTORY__.getUndoCount()
    };
  });
  const customAfter = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    app.moveLinearSource(1, -1);
    return {
      uids: app.linearSeqs.map((seq) => seq.uid),
      rows: app.linearRecordRows.map(({ uid, row }) => [uid, row]),
      comparisonPlan: JSON.stringify(app.linearComparisonPlan),
      resolvedEdges: app.linearComparisonResolution.edges.map(({ edgeKey }) => edgeKey),
      canonicalComparisons: JSON.stringify(app.files.linearCanonicalComparisons),
      cache: app.losatCacheInfo.map(({ edgeKey, queryIndex, subjectIndex }) => (
        [edgeKey, queryIndex, subjectIndex]
      )),
      result: app.currentResults()[0].content,
      history: window.__GBDRAW_HISTORY__.getUndoCount()
    };
  });
  expect(customAfter).toEqual(customBefore);
});

// The CLI draws each record of a multi-record file on its own row, so a CLI
// Session loads File 2 (two records) on rows 2 and 3. Those are consecutive
// rows of one File: File order stays available and moves the whole block.
test('CLI per-record rows keep File order available and move whole File blocks', async ({ page }, testInfo) => {
  test.setTimeout(300000);
  const session = testInfo.outputPath('cli-file-blocks.gbdraw');
  await promisify(execFile)('python', [
    '-m', 'gbdraw.cli', 'linear', '--gbk',
    join(repoRoot, 'tests/fixtures/regex_rules.gb'),
    join(repoRoot, 'tests/fixtures/web_batch_two_records.gb'),
    '-o', testInfo.outputPath('cli-file-blocks'), '--session_output', session
  ], { cwd: testInfo.outputDir, env: { ...process.env, PYTHONPATH: repoRoot }, timeout: 300000, maxBuffer: 1_000_000 });
  await openApp(page);
  await loadDefinitionSession(page, session);
  await expect.poll(() => page.evaluate(() => !window.__GBDRAW_APP__.sessionImportPending)).toBe(true);

  const sources = page.locator('[data-linear-source-card]');
  await expect(sources).toHaveCount(2);
  await expect(sources.nth(1).locator('[data-linear-record-card]')).toHaveCount(2);
  await expect(page.locator('[data-linear-source-move-blocked]')).toHaveCount(0);
  await expect(page.getByRole('button', { name: 'Move File 2 up' })).toBeEnabled();

  await page.getByRole('button', { name: 'Move File 2 up' }).click();
  await expect(sources.nth(0)).toContainText('web_batch_two_records.gb');
  await expect(sources.nth(1)).toContainText('regex_rules.gb');
  await expect(page.locator('[data-linear-source-move-blocked]')).toHaveCount(0);
  await expect(page.getByRole('button', { name: 'Move File 2 up' })).toBeEnabled();

  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  const drawnOrder = await page.evaluate(() => {
    const svg = new DOMParser().parseFromString(window.__GBDRAW_APP__.currentResults()[0].content, 'image/svg+xml');
    return [...svg.querySelectorAll('[data-record-key]')]
      .map((group) => ({
        y: Number(group.getAttribute('data-record-translation-y')),
        id: group.querySelector('[data-gbdraw-record-id]')?.getAttribute('data-gbdraw-record-id')
      }))
      .sort((left, right) => left.y - right.y)
      .map(({ id }) => id);
  });
  expect(drawnOrder).toEqual(['TESTA', 'TESTB', 'REGEX.1']);
});

/**
 * A Session whose Linear card draws a whole multi-record File (two-records.gb, cardinality all, no record chosen) beside
 * regex_rules.gb, with a saved comparison that names the File's records one by one (a hand-edited or older Session), so
 * Load asks for a decision on it. A test may name the table's two records, write the saved comparisons its own way, and
 * add a third card after regex_rules.gb (a GenBank file under tests/).
 * @param {import('@playwright/test').TestInfo} testInfo
 * @param {{ query?: string, subject?: string, editComparisons?: (comparisons: Array<Record<string, unknown>>) => void,
 *   thirdGenbank?: string }} [options]
 */
const writeWholeCardSession = async (testInfo, {
  query = 'TESTB',
  subject = 'REGEX.1',
  editComparisons = (comparisons) => {
    Object.assign(comparisons.find((comparison) => comparison.kind === 'nucleotideBlast'),
      { queryRecordIndex: 1, subjectRecordIndex: 2 });
  },
  thirdGenbank = undefined
} = {}) => {
  const blast = testInfo.outputPath('testb-regex.tsv');
  writeFileSync(blast, `${query}\t${subject}\t100\t300\t0\t0\t1\t300\t1\t300\t1e-30\t500\n`);
  const cliSession = testInfo.outputPath('whole-card-cli.gbdraw');
  await promisify(execFile)('python', [
    '-m', 'gbdraw.cli', 'linear', '--gbk',
    join(repoRoot, 'tests/fixtures/web_batch_two_records.gb'),
    join(repoRoot, 'tests/fixtures/regex_rules.gb'),
    ...(thirdGenbank ? [join(repoRoot, thirdGenbank)] : []),
    '-b', blast, '-o', testInfo.outputPath('whole-card-cli'), '--session_output', cliSession
  ], { cwd: testInfo.outputDir, env: { ...process.env, PYTHONPATH: repoRoot }, timeout: 300000, maxBuffer: 1_000_000 });
  // The CLI writes one card per record; this one draws the whole File, and its comparison names record #2 (TESTB)
  // and record #3 (REGEX.1) of the File's records.
  const { readSavedSession, sessionFileOf } = await sessionDocuments();
  const session = await readSavedSession(new Blob([readFileSync(cliSession)]));
  const saved = shownSavedDrawing(session).renderRequest;
  Object.assign(saved.records[0], { cardinality: 'all', selector: null });
  editComparisons(saved.comparisons);
  const wholeSession = testInfo.outputPath('whole-card.gbdraw');
  writeFileSync(wholeSession, Buffer.from(await (await sessionFileOf(session)).arrayBuffer()));
  return wholeSession;
};

// OV-3324: a Session whose Linear card draws a whole multi-record File, with a saved comparison that names the File's
// records one by one (a hand-edited or older Session), asks for a decision on Load. After Replace, Generate splits the
// card as it does for an editable comparison, so LOSATP searches every record of the File and the figure draws.
test('Replace on a loaded whole multi-record card splits it on Generate and searches every record', async ({ page }, testInfo) => {
  test.setTimeout(300000);
  const wholeSession = await writeWholeCardSession(testInfo);
  await page.addInitScript(() => {
    window.__WHOLE_CARD_SEARCHED__ = [];
    // Each protein matches the subject's protein of the same place over their whole length.
    window.__GBDRAW_LOSAT_EXECUTOR__ = async (jobs, options) => {
      const proteins = (key) => [...String(options.sequences.get(key) || '').matchAll(/^>([^\n]*)\n([^>]*)/gm)]
        .map((match) => ({ header: match[1], id: match[1].split(/\s/)[0], length: match[2].replace(/\s+/g, '').length }));
      return jobs.map((job) => {
        const [query, subject] = [proteins(job.querySequenceKey), proteins(job.subjectSequenceKey)];
        window.__WHOLE_CARD_SEARCHED__.push(...query.map(({ header }) => header), ...subject.map(({ header }) => header));
        const rows = query.slice(0, subject.length).map((protein, index) => {
          const length = Math.min(protein.length, subject[index].length);
          return [protein.id, subject[index].id, '100', length, '0', '0', '1', length, '1', length, '1e-30', '500'].join('\t');
        });
        return { cacheKey: job.cacheKey, text: `${rows.join('\n')}\n` };
      });
    };
  });
  await openApp(page);
  await loadDefinitionSession(page, wholeSession);
  const cards = () => page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.map((seq) => seq.region_record_id));
  expect(await cards()).toEqual(['', '']);
  const resolution = page.locator('[data-imported-comparison-resolution]');
  await expect(resolution).toContainText('Saved comparison needs a decision');
  await page.locator('[data-linear-comparison-card]').getByRole('group', { name: 'Set all adjacent comparisons' })
    .getByRole('button', { name: 'Run LOSAT for all adjacent pairs' }).click();
  await page.getByRole('group', { name: 'LOSAT Mode' }).getByRole('button', { name: 'LOSATP', exact: true }).click();
  await resolution.getByRole('button', { name: 'Replace with current controls' }).click();
  await expect(resolution).toContainText('REPLACE');

  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  expect(await cards()).toEqual(['TESTA', 'TESTB', '']);
  const searched = await page.evaluate(() => window.__WHOLE_CARD_SEARCHED__.join('\n'));
  // TESTA_*, TESTB_* and R* are the proteins of TESTA, TESTB and REGEX.1.
  for (const protein of [' TESTA_0001', ' TESTB_0001', ' R0']) expect(searched).toContain(protein);
  // Every drawn record has ribbons: those of TESTB come from its own search.
  const ribbonRecords = await page.evaluate(() => {
    const svg = new DOMParser().parseFromString(window.__GBDRAW_APP__.currentResults()[0].content, 'image/svg+xml');
    return [...new Set([...svg.querySelectorAll('[data-pairwise-match-style]')].flatMap((ribbon) => [
      ribbon.getAttribute('data-query-record-index'), ribbon.getAttribute('data-subject-record-index')]))].sort();
  });
  expect(ribbonRecords).toEqual(['0', '1', '2']);
});

// OV-4713: Clear keeps no saved comparison, so Generate splits the same card as Replace does, and a crop set on the
// whole card goes to its first record (as for an editable comparison) instead of being refused.
test('Clear on a loaded whole multi-record card splits it on Generate and crops its first record', async ({ page }, testInfo) => {
  test.setTimeout(300000);
  const wholeSession = await writeWholeCardSession(testInfo);
  await openApp(page);
  await loadDefinitionSession(page, wholeSession);
  const cards = () => page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.map(
    (seq) => [seq.region_record_id, seq.region_start, seq.region_end]));
  // The crop fields' own handler.
  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    app.setLinearCardWindow(app.linearSeqs[0], 0, 'start', '100');
    app.setLinearCardWindow(app.linearSeqs[0], 0, 'end', '1200');
  });
  const resolution = page.locator('[data-imported-comparison-resolution]');
  await expect(resolution).toContainText('Saved comparison needs a decision');
  await resolution.getByRole('button', { name: 'Clear comparison' }).click();

  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  expect(await cards()).toEqual([['TESTA', 100, 1200], ['TESTB', null, null], ['', null, null]]);
  const drawn = await page.evaluate(() => {
    const svg = new DOMParser().parseFromString(window.__GBDRAW_APP__.currentResults()[0].content, 'image/svg+xml');
    return {
      records: [...new Set([...svg.querySelectorAll('[data-gbdraw-record-id]')].map(
        (node) => node.getAttribute('data-gbdraw-record-id')))],
      ribbons: svg.querySelectorAll('[data-pairwise-match-style]').length
    };
  });
  expect(drawn).toEqual({ records: ['TESTA', 'TESTB', 'REGEX.1'], ribbons: 0 });
  // The CLI wrote no rows, so Load leaves "Arrange linear records in rows" off and each record is drawn on a row of
  // its own. With the rows on, the figure draws the rows the split wrote: the split records share the card's row and
  // the next card takes the next drawn row, the rows of tests/fixtures/linear-record-split-vectors.json, which its
  // node test does not compare. data-record-row is the 0-based row the figure draws a record group in.
  expect(await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    await app.setLinearRecordLayoutEnabled(true);
    return app.runAnalysis();
  })).toEqual({ status: 'ok' });
  const drawnRows = await page.evaluate(() => {
    const svg = new DOMParser().parseFromString(window.__GBDRAW_APP__.currentResults()[0].content, 'image/svg+xml');
    return [...svg.querySelectorAll('[data-record-row]')].map((group) => [
      group.querySelector('[data-gbdraw-record-id]')?.getAttribute('data-gbdraw-record-id'),
      Number(group.getAttribute('data-record-row')) + 1
    ]);
  });
  expect(drawnRows).toEqual([['TESTA', 1], ['TESTB', 1], ['REGEX.1', 2]]);
});

// OV-4766: a Generate that splits the whole card and then commits nothing (here cancelled during its preparation)
// gives the cards back as it found them, so Inherit afterwards draws the saved comparison instead of failing.
test('A cancelled Generate after Replace gives a loaded whole multi-record card back, and Inherit then draws', async ({ page }, testInfo) => {
  test.setTimeout(300000);
  // The comparison of the File's records TESTA and TESTB (record indexes 0 and 1), saved twice: Load keeps it read-only
  // and offers Inherit.
  const wholeSession = await writeWholeCardSession(testInfo, {
    query: 'TESTA',
    subject: 'TESTB',
    editComparisons: (comparisons) => { comparisons.splice(1, 0, structuredClone(comparisons[0])); }
  });
  await page.addInitScript(() => {
    window.__GBDRAW_LOSAT_EXECUTOR__ = async (jobs) => jobs.map((job) => ({ cacheKey: job.cacheKey, text: '' }));
  });
  await openApp(page);
  await loadDefinitionSession(page, wholeSession);
  const cards = () => page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.map((seq) => [seq.uid, seq.region_record_id]));
  const loaded = await cards();
  expect(loaded.map(([, record]) => record)).toEqual(['', '']);
  const resolution = page.locator('[data-imported-comparison-resolution]');
  await expect(resolution.getByRole('button', { name: 'Inherit saved comparison' })).toBeVisible();
  await page.locator('[data-linear-comparison-card]').getByRole('group', { name: 'Set all adjacent comparisons' })
    .getByRole('button', { name: 'Run LOSAT for all adjacent pairs' }).click();
  await resolution.getByRole('button', { name: 'Replace with current controls' }).click();

  // Cancel as soon as Generate's preparation has split the card.
  const cancelled = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    const before = app.linearSeqs.length;
    const run = app.runAnalysis();
    while (app.linearSeqs.length === before) await new Promise((resolveTick) => setTimeout(resolveTick, 0));
    app.cancelGeneration();
    return { split: app.linearSeqs.length, outcome: (await run).status };
  });
  expect(cancelled).toEqual({ split: 3, outcome: 'canceled' });
  expect(await cards()).toEqual(loaded);

  await page.keyboard.press('Escape');
  await resolution.getByRole('button', { name: 'Inherit saved comparison' }).click();
  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  expect(await cards()).toEqual(loaded);
  const drawn = await page.evaluate(() => {
    const svg = new DOMParser().parseFromString(window.__GBDRAW_APP__.currentResults()[0].content, 'image/svg+xml');
    return {
      records: [...new Set([...svg.querySelectorAll('[data-gbdraw-record-id]')].map(
        (node) => node.getAttribute('data-gbdraw-record-id')))],
      ribbonRecords: [...new Set([...svg.querySelectorAll('[data-pairwise-match-style]')].map((ribbon) =>
        `${ribbon.getAttribute('data-query-record-index')}-${ribbon.getAttribute('data-subject-record-index')}`))]
    };
  });
  expect(drawn).toEqual({ records: ['TESTA', 'TESTB', 'REGEX.1'], ribbonRecords: ['0-1'] });
});

// OV-4766: a splitting Generate that stops to ask for missing BLAST tables keeps its split, as a committed one does, so
// a table chosen in the dialog stays on its pair; the dialog's Cancel takes nothing back either. The pair that asks
// for a table joins the two cards after the whole one, so it stays a pair of adjacent cards after the split; the
// whole card's own pair is left out (a chosen pair keeps its cards, and the split moves the whole card's records
// apart).
test('A Generate after Replace that asks for missing BLAST tables keeps the split of a loaded whole multi-record card', async ({ page }, testInfo) => {
  test.setTimeout(300000);
  const wholeSession = await writeWholeCardSession(testInfo, {
    query: 'TESTA',
    subject: 'TESTB',
    editComparisons: (comparisons) => { comparisons.splice(1, 0, structuredClone(comparisons[0])); },
    thirdGenbank: 'tests/fixtures/feature_location_search.gb'
  });
  await openApp(page);
  await loadDefinitionSession(page, wholeSession);
  const cards = () => page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.map((seq) => [seq.uid, seq.region_record_id]));
  const loaded = await cards();
  expect(loaded.map(([, record]) => record)).toEqual(['', '', '']);
  const resolution = page.locator('[data-imported-comparison-resolution]');
  await expect(resolution.getByRole('button', { name: 'Inherit saved comparison' })).toBeVisible();
  await page.locator('[data-linear-comparison-card]').getByRole('group', { name: 'Set all adjacent comparisons' })
    .getByRole('button', { name: 'Run LOSAT for all adjacent pairs' }).click();
  await resolution.getByRole('button', { name: 'Replace with current controls' }).click();
  await expect(resolution).toContainText('REPLACE');
  // Pair #2 -> #3 (regex_rules.gb -> feature_location_search.gb) then takes an uploaded table, none chosen yet;
  // pair #1 -> #2 is left out and needs none.
  const [wholeUid, regexUid, thirdUid] = loaded.map(([uid]) => uid);
  const setPair = (queryUid, subjectUid, action) => page.evaluate(([query, subject, gapAction]) => {
    const app = window.__GBDRAW_APP__;
    const edge = app.linearComparisonResolution.edges.find(
      (candidate) => candidate.queryUid === query && candidate.subjectUid === subject);
    if (edge) app.setLinearComparisonGapAction(edge.edgeKey, gapAction);
    return Boolean(edge);
  }, [queryUid, subjectUid, action]);
  expect(await setPair(regexUid, thirdUid, 'upload')).toBe(true);
  expect(await setPair(wholeUid, regexUid, 'none')).toBe(true);
  await expect(resolution).toContainText('REPLACE');

  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis()))
    .toEqual({ status: 'blocked', reason: 'missing-blast-tsv' });
  const dialog = page.getByRole('dialog', { name: 'BLAST TSV missing' });
  await expect(dialog).toBeVisible();
  const split = await cards();
  expect(split.map(([, record]) => record)).toEqual(['TESTA', 'TESTB', '', '']);
  expect(split.slice(2)).toEqual(loaded.slice(1));

  await dialog.getByRole('button', { name: 'Cancel' }).click();
  await expect(dialog).toHaveCount(0);
  expect(await cards()).toEqual(split);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.errorLog)).toBeNull();
});

test('@comparison-contract source order survives pending multi-record discovery', async ({ page }) => {
  await openApp(page, { waitForPalette: false });
  await showDrawing(page, { kind: 'linear' });
  await page.evaluate(async ({ readyText, delayedText }) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearInputType('gb');
    app.setLinearSeqPrimaryFile(0, 'gb', new File([readyText], 'ready.gbff', {
      type: 'text/plain', lastModified: 1
    }));
    await app.refreshLinearRecordSelectors();
    app.addLinearSeq();

    const delayedBytes = new TextEncoder().encode(delayedText).buffer;
    const delayedFile = new File([delayedText], 'delayed.gbff', {
      type: 'text/plain', lastModified: 2
    });
    delayedFile.arrayBuffer = () => new Promise((resolve) => {
      window.__GBDRAW_RELEASE_DELAYED_DISCOVERY__ = () => resolve(delayedBytes);
    });
    app.setLinearSeqPrimaryFile(app.linearSeqs.length - 1, 'gb', delayedFile);
    window.__GBDRAW_DELAYED_DISCOVERY__ = app.refreshLinearRecordSelectors();
  }, {
    readyText: makeDerivedOptionGenbank('Ready'),
    delayedText: makeDerivedOptionGenbank('DelayedA') + makeDerivedOptionGenbank('DelayedB')
  });

  await page.getByRole('button', { name: 'Move File 2 up' }).click();
  await expect(page.locator('[data-linear-source-card]').first()).toContainText('delayed.gbff');
  await page.evaluate(async () => {
    window.__GBDRAW_RELEASE_DELAYED_DISCOVERY__();
    await window.__GBDRAW_DELAYED_DISCOVERY__;
  });
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.linearSeqs
    .map((seq) => seq.region_record_id))).toEqual(['DelayedA', 'DelayedB', '']);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.linearSourceGroups
    .map((source) => source.records.map(({ sequence }) => sequence.region_record_id))))
    .toEqual([['DelayedA', 'DelayedB'], ['']]);
});

test('@comparison-contract GFF3 and FASTA source order moves both bindings with every record', async ({ page }) => {
  await openApp(page, { waitForPalette: false });
  const sourceText = (ids) => ({
    gff: `##gff-version 3\n${ids.map((id) => `##sequence-region ${id} 1 12\n${id}\ttest\tgene\t1\t3\t.\t+\t.\tID=${id}_gene`).join('\n')}\n`,
    fasta: `${ids.map((id) => `>${id}\nACGTACGTACGT`).join('\n')}\n`
  });
  await showDrawing(page, { kind: 'linear' });
  await page.evaluate(async ({ first, second }) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearInputType('gff');
    const upload = async (index, source, stem) => {
      app.setLinearSeqPrimaryFile(index, 'gff', new File([source.gff], `${stem}.gff3`, {
        type: 'text/plain', lastModified: 1
      }));
      app.setLinearSeqPrimaryFile(index, 'fasta', new File([source.fasta], `${stem}.fasta`, {
        type: 'text/plain', lastModified: 2
      }));
      await app.refreshLinearRecordSelectors();
    };
    await upload(0, first, 'first');
    app.addLinearSeq();
    await upload(app.linearSeqs.length - 1, second, 'second');
  }, { first: sourceText(['GffA', 'GffB']), second: sourceText(['GffC']) });

  const sources = page.locator('[data-linear-source-card]');
  await expect(sources).toHaveCount(2);
  await expect(sources.getByRole('button', { name: /^Choose (GFF3|FASTA)$/ })).toHaveCount(4);
  await page.getByRole('button', { name: 'Move File 2 up' }).click();
  await expect(sources.nth(0)).toContainText('second.gff3');
  await expect(sources.nth(0)).toContainText('second.fasta');
  expect(await page.evaluate(() => ({
    selectors: window.__GBDRAW_APP__.linearSeqs.map((seq) => seq.region_record_id),
    files: window.__GBDRAW_APP__.linearSourceGroups.map((source) => ({
      gff: source.sequence.gff.name,
      fasta: source.sequence.fasta.name,
      bindingsPreserved: source.records.every(({ sequence }) => (
        sequence.gff === source.sequence.gff && sequence.fasta === source.sequence.fasta
      ))
    }))
  }))).toEqual({
    selectors: ['', 'GffA', 'GffB'],
    files: [
      { gff: 'second.gff3', fasta: 'second.fasta', bindingsPreserved: true },
      { gff: 'first.gff3', fasta: 'first.fasta', bindingsPreserved: true }
    ]
  });
});

test('@comparison-contract real LOSAT Wasm searches two multi-record sources in one job offline', async ({ page }) => {
  test.setTimeout(300000);
  await page.context().route('**/*', (route) => (
    new URL(route.request().url()).hostname === '127.0.0.1'
      ? route.continue() : route.abort()
  ));
  await installDiagramRequestObserver(page);
  await page.addInitScript(() => {
    window.__GBDRAW_COMPLETE_RECORD_JOBS__ = [];
    window.__GBDRAW_LOSAT_EXECUTOR__ = async (jobs, options) => {
      window.__GBDRAW_COMPLETE_RECORD_JOBS__.push(jobs.map((job) => job.recordPairs));
      const { runLosatPairsParallel } = await import('/gbdraw/web/js/services/losat.js');
      return runLosatPairsParallel(jobs, options);
    };
  });
  let seed = 761;
  const sequence = Array.from({ length: 360 }, () => {
    seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0;
    return 'acgt'[seed >>> 30];
  }).join('');
  const contents = ['UpperA', 'UpperB', 'LowerA', 'LowerB', 'LowerC'].map((id) =>
    makeDerivedOptionGenbank(id).replace(/ORIGIN[\s\S]*$/, `ORIGIN\n        1 ${sequence}\n//\n`));
  await openApp(page);
  await uploadCompleteRecordSources(page, contents);
  await page.evaluate(() => window.__GBDRAW_APP__.setLinearComparisonLosatMode('blastn'));
  const result = await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis());
  expect(result, JSON.stringify(await page.evaluate(() => window.__GBDRAW_APP__.errorLog)))
    .toEqual({ status: 'ok' });
  const snapshot = await completeComparisonSnapshot(page);
  const pairs = [[0, 2], [0, 3], [0, 4], [1, 2], [1, 3], [1, 4]];
  expect(snapshot.jobs).toEqual([[pairs]]);
  expect(snapshot.svgPairs).toEqual(pairs.map((pair) => pair.join('->')).sort());
});

// Both engines pass the genome pair's -searchsp (the serial engine reads it through LOSAT's web ABI).
for (const engine of ['threaded', 'serial']) test(`@comparison-contract a cropped LOSATN pair searches with the search space of its two whole genomes (${engine})`, async ({ page }) => {
  test.setTimeout(300000);
  await routeCrossOriginIsolated(page.context());
  await page.addInitScript(() => {
    window.__GBDRAW_LOSATN_ARGS__ = [];
    window.__GBDRAW_LOSAT_EXECUTOR__ = async (jobs, options) => {
      window.__GBDRAW_LOSATN_ARGS__.push(jobs.map((job) => job.extraArgs));
      const { runLosatPairsParallel } = await import('/gbdraw/web/js/services/losat.js');
      return runLosatPairsParallel(jobs, options);
    };
  });
  let seed = 977;
  const sequence = Array.from({ length: 360 }, () => {
    seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0;
    return 'acgt'[seed >>> 30];
  }).join('');
  const contents = ['GenomeA', 'GenomeB'].map((id) =>
    makeDerivedOptionGenbank(id).replace(/ORIGIN[\s\S]*$/, `ORIGIN\n        1 ${sequence}\n//\n`));
  await openApp(page);
  expect(await page.evaluate(() => crossOriginIsolated)).toBe(true);
  await showDrawing(page, { kind: 'linear' });
  await page.evaluate(async ({ contents, engine }) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearInputType('gb');
    for (const [index, text] of contents.entries()) {
      if (index > 0) app.addLinearSeq();
      app.setLinearSeqPrimaryFile(index, 'gb', new File([text], `genome${index}.gbff`, { type: 'text/plain', lastModified: 1 }));
      await app.refreshLinearRecordSelectors();
    }
    Object.assign(app.form, { show_gc: false, show_skew: false, show_depth: false, show_labels_linear: 'none' });
    Object.assign(app.adv, { min_bitscore: 0, evalue: 1, identity: 0, alignment_length: 0 });
    app.losatExecution.executionMode = engine;
    await app.setLinearComparisonGlobalAction('losat');
    app.setLinearComparisonLosatMode('blastn');
  }, { contents, engine });
  const run = async () => {
    const result = await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis());
    expect(result, JSON.stringify(await page.evaluate(() => window.__GBDRAW_APP__.errorLog))).toEqual({ status: 'ok' });
    return page.evaluate(() => window.__GBDRAW_LOSATN_ARGS__.at(-1));
  };
  // The whole one-record pair keeps LOSAT's own scale: no -searchsp.
  const [whole] = await run();
  expect(whole).not.toContain('--searchsp');
  // A crop of GenomeA searches 200 of its 360 bases; the E-values stay on the scale of the two genomes.
  await page.evaluate(() => Object.assign(window.__GBDRAW_APP__.linearSeqs[0], { region_start: 1, region_end: 200 }));
  const [cropped] = await run();
  expect(cropped.slice(cropped.indexOf('--searchsp'), cropped.indexOf('--searchsp') + 2))
    .toEqual(['--searchsp', String(360 * 360)]);
});

// LOSATP passes the proteins of the subject genome as -dbsize (PD-OI-018 revision 6), which Python plans for the
// drawing's request. Threaded only: the serial engine refuses -dbsize until the vendored losat.wasm reads it (OV-3251).
// Both engines pass the subject genome's -dbsize.
for (const engine of ['threaded', 'serial']) test(`@comparison-contract a cropped LOSATP pair searches with the proteins of its subject genome (${engine})`, async ({ page }) => {
  test.setTimeout(300000);
  await routeCrossOriginIsolated(page.context());
  await page.addInitScript(() => {
    window.__GBDRAW_LOSATP_ARGS__ = [];
    window.__GBDRAW_LOSAT_EXECUTOR__ = async (jobs, options) => {
      window.__GBDRAW_LOSATP_ARGS__.push(jobs.map((job) => job.extraArgs));
      const { runLosatPairsParallel } = await import('/gbdraw/web/js/services/losat.js');
      return runLosatPairsParallel(jobs, options);
    };
  });
  const contents = ['GenomeA', 'GenomeB'].map((id) => makeDerivedOptionGenbank(id));
  await openApp(page);
  expect(await page.evaluate(() => crossOriginIsolated)).toBe(true);
  await showDrawing(page, { kind: 'linear' });
  await page.evaluate(async ({ contents, engine }) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearInputType('gb');
    for (const [index, text] of contents.entries()) {
      if (index > 0) app.addLinearSeq();
      app.setLinearSeqPrimaryFile(index, 'gb', new File([text], `protein${index}.gbff`, { type: 'text/plain', lastModified: 1 }));
      await app.refreshLinearRecordSelectors();
    }
    Object.assign(app.form, { show_gc: false, show_skew: false, show_depth: false, show_labels_linear: 'none' });
    Object.assign(app.adv, { min_bitscore: 0, evalue: 1, identity: 0, alignment_length: 0 });
    app.losatExecution.executionMode = engine;
    await app.setLinearComparisonGlobalAction('losat');
    app.setLinearComparisonLosatMode('blastp');
    app.setLinearComparisonLosatpMode('pairwise');
  }, { contents, engine });
  const run = async () => {
    const result = await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis());
    expect(result, JSON.stringify(await page.evaluate(() => window.__GBDRAW_APP__.errorLog))).toEqual({ status: 'ok' });
    return page.evaluate(() => window.__GBDRAW_LOSATP_ARGS__.at(-1));
  };
  // The whole one-record pair keeps LOSAT's own database size: no -dbsize.
  const [whole] = await run();
  expect(whole).not.toContain('--dbsize');
  // A crop of GenomeA searches GenomeB's three proteins of ten letters each as the database, as the CLI does.
  await page.evaluate(() => Object.assign(window.__GBDRAW_APP__.linearSeqs[0], { region_start: 1, region_end: 200 }));
  const [cropped] = await run();
  expect(cropped.slice(cropped.indexOf('--dbsize'), cropped.indexOf('--dbsize') + 2)).toEqual(['--dbsize', '30']);
});

test('@comparison-contract OIC-015: multi-record Adjacent searches all six pairs and preserves independent rows through Save and Load', async ({ page }, testInfo) => {
  test.setTimeout(300000);
  await page.context().route('**/*', (route) => (
    new URL(route.request().url()).hostname === '127.0.0.1'
      ? route.continue() : route.abort()
  ));
  await installCompleteRecordComparisonExecutor(page);
  await openApp(page);
  await uploadCompleteRecordSources(page);
  await page.evaluate(() => window.__GBDRAW_APP__.setLinearComparisonLosatMode('blastn'));
  await page.getByRole('button', { name: 'Advanced comparison and layout', exact: true }).click();
  const controls = page.getByRole('spinbutton', { name: /^Linear record row for #\d+ / });
  await expect(controls).toHaveCount(5);
  await expect(page.locator('[data-linear-source-card]')).toHaveCount(2);
  await expect(page.getByRole('button', { name: 'Choose GenBank / DDBJ File' })).toHaveCount(2);
  const expectedPairs = [[0, 2], [0, 3], [0, 4], [1, 2], [1, 3], [1, 4]];
  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  const generated = await completeComparisonSnapshot(page);
  expect(generated).toMatchObject({
    error: null,
    selectors: ['UpperA', 'UpperB', 'LowerA', 'LowerB', 'LowerC'],
    rows: [1, 1, 2, 2, 2], pairs: expectedPairs,
    svgPairs: expectedPairs.map((pair) => pair.join('->')).sort(),
    sourceCount: 2, jobs: [[{ query: [0, 1], subject: [2, 3, 4], pairs: expectedPairs }]]
  });
  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  expect((await completeComparisonSnapshot(page)).jobs).toEqual(generated.jobs);

  // A single placement edit must target a biological record, not its whole file.
  await controls.nth(4).fill('3');
  const saved = page.waitForEvent('download');
  await evaluateWithRetainedPromise(page, async () => {
    window.__GBDRAW_APP__.sessionTitle = 'complete-record-comparison';
    await window.__GBDRAW_APP__.saveSessionWithTitle();
  });
  const savedPath = await (await saved).path();
  await page.reload({ waitUntil: 'domcontentloaded' });
  await waitForAppShell(page);
  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(savedPath);
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.linearRecordRows
    .map((entry) => entry.row))).toEqual([1, 1, 2, 2, 3]);
  await page.getByRole('button', { name: 'Advanced comparison and layout', exact: true }).click();
  await expect(controls).toHaveCount(5);
  await openLinearFileCards(page);
  await expect(page.locator('[data-linear-source-card]')).toHaveCount(2);
  await expect(page.getByRole('button', { name: 'Choose GenBank / DDBJ File' })).toHaveCount(2);
  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  const restored = await completeComparisonSnapshot(page);
  expect(restored.rows).toEqual([1, 1, 2, 2, 3]);
  expect(restored.pairs).toEqual([[0, 2], [0, 3], [1, 2], [1, 3], [2, 4], [3, 4]]);
  expect(restored.error).toBeNull();
  expect(restored.comparisonWarnings).toEqual([]);
  expect(restored.sourceCount).toBe(2);
  await page.setViewportSize({ width: 390, height: 844 });
  // Generate and Load showed the Preview pane; the record rows are in Settings.
  await showPhonePane(page, 'settings');
  await controls.last().scrollIntoViewIfNeeded();
  await page.screenshot({ path: testInfo.outputPath('per-record-layout-mobile.png') });
});

// PD-OI-018 revision 4 plan for the five-record, two-file fixture (records 0-1 | 2-4)
// when every ordered record pair, self pairs included, is requested: the query
// file searches the whole subject file (2 jobs), a within-file comparison
// searches that file without the query record (5 jobs, one per query), and a
// requested self comparison searches the record alone (5 jobs). No job searches
// a database that holds its own query record unless it is the requested self job.
const REVISION_4_ALL_PAIR_JOBS = (() => {
  const job = (query, subject) => ({
    query, subject, pairs: query.flatMap((q) => subject.map((s) => [q, s]))
  });
  return [
    job([0, 1], [2, 3, 4]), job([2, 3, 4], [0, 1]),
    ...[0, 1, 2, 3, 4].map((index) => job([index], [index])),
    job([0], [1]), job([1], [0]), job([2], [3, 4]), job([3], [2, 4]), job([4], [2, 3])
  ];
})();
const describeLosatJob = (job) => JSON.stringify([
  job.query, job.subject, [...job.pairs].sort((a, b) => a[0] - b[0] || a[1] - b[1])
]);

for (const mode of ['orthogroup', 'collinear']) {
  test(`@comparison-contract OIC-015: ${mode} all-record evidence includes same-row and non-adjacent records`, async ({ page }) => {
    test.setTimeout(300000);
    await installCompleteRecordComparisonExecutor(page);
    await openApp(page);
    await uploadCompleteRecordSources(page);
    await page.evaluate((mode) => {
      const app = window.__GBDRAW_APP__;
      app.setLinearComparisonLosatMode('blastp');
      app.setLinearComparisonLosatpMode(mode);
      app.losat.blastp.collinearInferOrthogroups = true;
      app.losat.blastp.collinearSearchScope = 'all';
      app.linearSeqs.forEach((seq, index) => app.setLinearRecordRow(seq.uid,
        index < 2 ? 1 : index === 2 ? 2 : 3));
    }, mode);
    expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
    const snapshot = await completeComparisonSnapshot(page);
    expect(snapshot.selectors).toHaveLength(5);
    expect(snapshot.jobs).toHaveLength(1);
    expect(snapshot.jobs[0]).toHaveLength(12);
    expect(snapshot.jobs[0].map(describeLosatJob).sort())
      .toEqual(REVISION_4_ALL_PAIR_JOBS.map(describeLosatJob).sort());
    for (const job of snapshot.jobs[0]) {
      const searchesQuery = job.query.some((index) => job.subject.includes(index));
      expect(searchesQuery, JSON.stringify(job)).toBe(
        job.query.length === 1 && job.subject.length === 1 && job.query[0] === job.subject[0]
      );
    }
    const pairs = snapshot.jobs.flat().flatMap((job) => job.pairs).map((pair) => pair.join('->')).sort();
    const allPairs = Array.from({ length: 5 }, (_, q) => Array.from({ length: 5 }, (_, s) => `${q}->${s}`)).flat().sort();
    expect(pairs).toEqual(allPairs);
    expect(snapshot.sourceCount).toBe(2);
    expect(snapshot.error).toBeNull();
    expect(snapshot.comparisonWarnings).toEqual([]);
    if (mode === 'orthogroup') {
      expect(snapshot.svgPairs).toEqual(['0->2', '1->2', '2->3', '2->4']);
    }
    await page.evaluate(() => {
      const app = window.__GBDRAW_APP__;
      app.linearSeqs.forEach((seq, index) => app.setLinearRecordRow(seq.uid, index < 2 ? 2 : 1));
    });
    expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
    if (mode === 'orthogroup') {
      expect((await completeComparisonSnapshot(page)).svgPairs).toEqual([
        '2->0', '2->1', '3->0', '3->1', '4->0', '4->1'
      ]);
    }
    await page.evaluate(() => {
      const app = window.__GBDRAW_APP__;
      app.linearSeqs.forEach((seq) => app.setLinearRecordRow(seq.uid, 1));
    });
    expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
    const oneRow = await completeComparisonSnapshot(page);
    expect(oneRow.rows).toEqual([1, 1, 1, 1, 1]);
    expect(oneRow.svgPairs).toEqual([]);
    // Swapping the rows keeps each file a genome of its own, so that Generate reuses the stored results. One row
    // joins both files into one genome: the database size of every LOSATP search changes, and all pairs search again.
    expect(oneRow.jobs).toHaveLength(2);
    for (const run of oneRow.jobs) {
      expect(run.flatMap((job) => job.pairs).map((pair) => pair.join('->')).sort()).toEqual(allPairs);
    }
  });
}

test('@comparison-contract multi-record defaults render a shared Circular canvas and preserve saved opt-outs', async ({ page }) => {
  test.setTimeout(300000);
  await installDiagramRequestObserver(page);
  await openApp(page);
  // A new Session starts with the Circular drawing alone; the Linear drawing
  // is made through the offer tab below.
  const circularId = (await shownDrawing(page)).id;
  expect(await page.evaluate(async (id) => {
    const { state } = await import('./js/state.js');
    return state.drawingOf(id).form.multi_record_canvas;
  }, circularId)).toBe(true);
  await page.evaluate(async (content) => {
    const app = window.__GBDRAW_APP__;
    void app.addCircularSourceFiles([new File([content], 'shared.gb', { type: 'text/plain', lastModified: 1 })]);
    Object.assign(app.form, { suppress_gc: true, suppress_skew: true, labels_mode: 'none' });
  }, makeComparisonGenbank('CircularA') + makeComparisonGenbank('CircularB'));
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.circularRecordList.length)).toBe(2);
  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  expect(await page.evaluate(() => ({
    grouping: window.__GBDRAW_DIAGRAM_RUNS__.at(-1).grouping,
    count: window.__GBDRAW_APP__.results.length,
    both: ['CircularA', 'CircularB'].every((id) => window.__GBDRAW_APP__.currentResults()[0].content.includes(id))
  }))).toEqual({ grouping: 'grid', count: 1, both: true });
  await uploadCompleteRecordSources(page);
  const linearId = (await shownDrawing(page)).id;
  expect(await page.evaluate(() => window.__GBDRAW_APP__.linearRecordRows.map(({ row }) => row)))
    .toEqual([1, 1, 2, 2, 2]);
  // Each mode has its own drawing (PD-OI-090): the Circular opt-out is the
  // Circular drawing's, set while Linear is shown.
  await page.evaluate(async (id) => {
    const app = window.__GBDRAW_APP__;
    const { state } = await import('./js/state.js');
    state.drawingOf(id).form.multi_record_canvas = false;
    await app.setLinearRecordLayoutEnabled(false);
    app.sessionTitle = 'explicit-layout-opt-outs';
  }, circularId);
  const saved = page.waitForEvent('download');
  await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.saveSessionWithTitle());
  const savedPath = await (await saved).path();
  await page.reload({ waitUntil: 'domcontentloaded' });
  await waitForAppShell(page);
  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(savedPath);
  await expect(page.locator('[data-app-notice]')).toContainText('Session loaded', { timeout: 120_000 });
  expect(await page.evaluate(async ([circularId, linearId]) => {
    const { state } = await import('./js/state.js');
    return {
      circular: state.drawingOf(circularId).form.multi_record_canvas,
      linear: state.drawingOf(linearId).linearRecordLayoutEnabled.value
    };
  }, [circularId, linearId])).toEqual({ circular: false, linear: false });
  await page.evaluate(() => window.__GBDRAW_APP__.resetSettings());
  expect(await page.evaluate(async ([circularId, linearId]) => {
    const { state } = await import('./js/state.js');
    return {
      circular: state.drawingOf(circularId).form.multi_record_canvas,
      linear: state.drawingOf(linearId).linearRecordLayoutEnabled.value
    };
  }, [circularId, linearId])).toEqual({ circular: true, linear: true });
});

test('@comparison-contract one uploaded source stays one file card through record moves, replacement, and removal', async ({ page }, testInfo) => {
  await openApp(page);
  await uploadCompleteRecordSources(page);
  const sources = page.locator('[data-linear-source-card]');
  await expect(sources).toHaveCount(2);
  await expect(sources.nth(0).locator('[data-linear-record-card]')).toHaveCount(2);
  await expect(sources.nth(1).locator('[data-linear-record-card]')).toHaveCount(3);
  await expect(sources.getByRole('button', { name: /^Choose (GenBank \/ DDBJ File|GFF3|FASTA)$/ })).toHaveCount(2);
  const recordList = sources.first().locator('[data-linear-source-records]');
  const recordSummary = recordList.locator(':scope > summary');
  await expect(recordSummary).toHaveText('Number of records: 2 · 2 drawn');
  await expect(recordList).not.toHaveAttribute('open', '');
  await expect(sources.first().getByRole('button', { name: 'Record options for sequence 1' })).not.toBeVisible();
  await recordSummary.press('Enter');
  await expect(sources.first().getByRole('button', { name: 'Record options for sequence 1' })).toBeVisible();
  await expect(sources.nth(0)).toContainText('UpperA');
  await expect(sources.nth(0)).toContainText('UpperB');
  await recordSummary.press('Space');
  await expect(recordList).not.toHaveAttribute('open', '');
  await page.evaluate(() => { window.__GBDRAW_APP__.setLinearInputType('gff'); });
  await expect(sources).toHaveCount(2);
  await expect(sources.getByRole('button', { name: /^Choose (GenBank \/ DDBJ File|GFF3|FASTA)$/ })).toHaveCount(4);
  await page.evaluate(() => { window.__GBDRAW_APP__.setLinearInputType('gb'); });
  await expect(sources).toHaveCount(2);
  await expect(sources.getByRole('button', { name: /^Choose (GenBank \/ DDBJ File|GFF3|FASTA)$/ })).toHaveCount(2);
  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    app.setLinearRecordRow(app.linearSeqs.at(-1).uid, 3);
  });
  await expect(sources).toHaveCount(2);
  await page.setViewportSize({ width: 390, height: 844 });
  await sources.first().scrollIntoViewIfNeeded();
  await page.screenshot({ path: testInfo.outputPath('one-file-with-two-records-mobile.png') });
  await page.setViewportSize({ width: 1280, height: 900 });
  await sources.first().scrollIntoViewIfNeeded();
  await page.screenshot({ path: testInfo.outputPath('source-files-and-records-desktop.png') });

  const chooserPromise = page.waitForEvent('filechooser');
  await sources.nth(1).getByRole('button', { name: 'Choose GenBank / DDBJ File' }).click();
  await (await chooserPromise).setFiles({
    // The name deliberately matches the first source; distinct uploads remain distinct.
    name: 'upper.gbff', mimeType: 'text/plain',
    buffer: Buffer.from(makeComparisonGenbank('Replacement'))
  });
  await expect.poll(() => page.evaluate(() => ({
    ids: window.__GBDRAW_APP__.linearSeqs.map((seq) => seq.region_record_id),
    discovered: window.__GBDRAW_APP__.linearRecordOptions(window.__GBDRAW_APP__.linearSeqs.at(-1))
      .map((option) => option.value)
  }))).toEqual({ ids: ['UpperA', 'UpperB', ''], discovered: ['', 'Replacement'] });
  await expect(sources).toHaveCount(2);
  await expect(sources.nth(1).locator('[data-linear-record-card]')).toHaveCount(1);
  await sources.nth(1).getByRole('button', { name: 'Remove GenBank / DDBJ File', exact: true }).click();
  const removalDialog = page.getByRole('dialog', { name: /^Remove .*\?$/ });
  await expect(removalDialog).toContainText('upper.gbff');
  await removalDialog.getByRole('button', { name: 'Remove file', exact: true }).click();
  await expect(sources).toHaveCount(1);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.linearSeqs
    .map((seq) => seq.region_record_id))).toEqual(['UpperA', 'UpperB']);
  await sources.first().getByRole('button', { name: 'Remove GenBank / DDBJ File', exact: true }).click();
  await expect(removalDialog.getByRole('button', { name: 'Remove file', exact: true })).toBeDisabled();
  await removalDialog.getByRole('button', { name: 'Empty this slot', exact: true }).click();
  await expect(sources).toHaveCount(1);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.linearSeqs
    .map((seq) => ({ file: seq.gb, selector: seq.region_record_id }))))
    .toEqual([{ file: null, selector: '' }]);
});

test('@comparison-contract LOSAT Settings preserve execution controls and unbounded members through Save and Load', async ({ page }, testInfo) => {
  await openApp(page);
  expect(await page.evaluate(() => window.__GBDRAW_APP__.losatExecution.executionMode)).toBe('threaded');
  await uploadCompleteRecordSources(page);
  const settings = page.locator('[data-linear-comparison-disclosure="settings"]');
  await expect(settings).toHaveAttribute('open', '');
  const labels = ['LOSAT execution', 'LOSAT total threads', 'LOSAT parallel runs', 'LOSAT threads per run'];
  for (const mode of ['blastn', 'tblastx', 'blastp']) {
    await page.evaluate((value) => window.__GBDRAW_APP__.setLinearComparisonLosatMode(value), mode);
    for (const name of labels) await expect(settings.getByRole('combobox', { name, exact: true })).toBeVisible();
  }
  await settings.getByRole('combobox', { name: 'LOSAT execution', exact: true }).selectOption('threaded');
  await settings.getByRole('combobox', { name: 'LOSAT total threads', exact: true }).selectOption('2');
  await settings.getByRole('combobox', { name: 'LOSAT parallel runs', exact: true }).selectOption('1');
  await settings.getByRole('combobox', { name: 'LOSAT threads per run', exact: true }).selectOption('2');
  await page.evaluate(() => window.__GBDRAW_APP__.setLinearComparisonLosatpMode('orthogroup'));
  const member = settings.getByRole('spinbutton', { name: 'Max hits per protein for groups', exact: true });
  await expect(member).toHaveValue('');
  await expect(member).toHaveAttribute('placeholder', 'Unbounded');
  await member.fill('7');
  await member.fill('');
  for (const mode of ['blastn', 'tblastx', 'blastp']) {
    await page.evaluate((value) => window.__GBDRAW_APP__.setLinearComparisonLosatMode(value), mode);
  }
  await page.setViewportSize({ width: 1280, height: 900 });
  await settings.getByRole('combobox', { name: 'LOSAT execution', exact: true }).scrollIntoViewIfNeeded();
  await page.screenshot({ path: testInfo.outputPath('losat-settings-execution-controls.png') });
  for (const execution of ['auto', 'serial', 'threaded']) {
    await settings.getByRole('combobox', { name: 'LOSAT execution', exact: true }).selectOption(execution);
    const saved = page.waitForEvent('download');
    await evaluateWithRetainedPromise(page, async () => {
      window.__GBDRAW_APP__.sessionTitle = 'losat-settings';
      await window.__GBDRAW_APP__.saveSessionWithTitle();
    });
    const path = await (await saved).path();
    await page.reload({ waitUntil: 'domcontentloaded' });
    await waitForAppShell(page);
    await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(path);
    await expect(settings).toHaveAttribute('open', '');
    for (const [index, name] of labels.entries()) {
      await expect(settings.getByRole('combobox', { name, exact: true })).toHaveValue([execution, '2', '1', '2'][index]);
    }
    await expect(member).toHaveValue('');
    expect(await page.evaluate(() => window.__GBDRAW_APP__.losat.blastp.orthogroupMemberMaxHits)).toBeNull();
  }
  await page.evaluate(() => window.__GBDRAW_APP__.resetSettings());
  expect(await page.evaluate(() => window.__GBDRAW_APP__.losatExecution.executionMode)).toBe('threaded');
});

test('@comparison-contract record rotation adds zero LOSATP source jobs and survives reverse complement and fresh Load', async ({ page }) => {
  test.setTimeout(300000);
  await installCompleteRecordComparisonExecutor(page);
  await openApp(page);
  await uploadCompleteRecordSources(page);
  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    app.setLinearComparisonLosatMode('blastp');
    app.setLinearComparisonLosatpMode('orthogroup');
  });
  const run = () => evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    const result = await app.runAnalysis();
    const request = window.__GBDRAW_DIAGRAM_RUNS__.at(-1);
    const svg = new DOMParser().parseFromString(app.currentResults()[0]?.content || '', 'image/svg+xml');
    return {
      result, error: app.errorLog, firstRecord: request?.records[0],
      jobCount: window.__GBDRAW_COMPLETE_RECORD_JOBS__.flat().length,
      geometry: [...svg.querySelectorAll('path')].map((path) => path.getAttribute('d')).join('\n')
    };
  });
  const original = await run();
  expect(original.result).toEqual({ status: 'ok' });
  expect(original.jobCount).toBe(12);
  await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    const row = app.recordDisplayControls.rowsFor(app.linearSeqs[0].uid)[0];
    await app.recordDisplayControls.setTopology(row, true);
    await app.recordDisplayControls.setStart(row, 31);
  });
  const shifted = await run();
  expect(shifted.result).toEqual({ status: 'ok' });
  expect(shifted.jobCount).toBe(12);
  expect(shifted.firstRecord.display).toMatchObject({
    isCircular: true,
    startCoordinate: 31
  });
  const beforePopupRequest = await page.evaluate(() => (
    JSON.parse(JSON.stringify(window.__GBDRAW_DIAGRAM_RUNS__.at(-1)))
  ));
  const search = page.getByRole('searchbox', { name: 'Search features', exact: true });
  await search.fill('UpperA_a');
  await search.press('Enter');
  await page.getByRole('button', { name: 'Open active feature', exact: true }).click();
  await page.getByRole('button', { name: 'Rotate record using this feature', exact: true }).click();
  const actions = page.getByRole('region', { name: 'Rotate record using this feature', exact: true });
  await actions.getByRole('radio', { name: 'Custom position', exact: true }).check();
  await actions.getByLabel('Record starts at', { exact: true }).selectOption('midpoint');
  await actions.getByLabel('Shifted by (bp)', { exact: true }).fill('2');
  const popupStart = await page.evaluate(() => (
    window.__GBDRAW_APP__.featureRecordRotationDraft.startCoordinate
  ));
  await actions.getByRole('button', { name: 'Apply now' }).click();
  await page.waitForFunction(() => !window.__GBDRAW_APP__.processing, null, {
    timeout: 240000
  });
  await expect(actions.locator('[aria-live="polite"]')).toContainText(
    'Record rotation applied and regenerated.'
  );
  const popup = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    const request = window.__GBDRAW_DIAGRAM_RUNS__.at(-1);
    const svg = new DOMParser().parseFromString(app.currentResults()[0]?.content || '', 'image/svg+xml');
    return {
      firstRecord: request.records[0],
      records: request.records,
      comparisons: request.comparisons,
      resources: request.resources,
      jobCount: window.__GBDRAW_COMPLETE_RECORD_JOBS__.flat().length,
      geometry: [...svg.querySelectorAll('path')]
        .map((path) => path.getAttribute('d')).join('\n')
    };
  });
  expect(popup.jobCount).toBe(12);
  expect(popup.firstRecord.display.startCoordinate).toBe(popupStart);
  expect(popup.records.slice(1)).toEqual(beforePopupRequest.records.slice(1));
  expect(popup.comparisons).toEqual(beforePopupRequest.comparisons);
  expect(popup.resources).toEqual(beforePopupRequest.resources);
  expect(popup.geometry).not.toBe(shifted.geometry);
  await page.getByRole('button', { name: 'Close feature popup', exact: true }).click();
  await evaluateWithRetainedPromise(page, () => window.__GBDRAW_HISTORY__.undo());
  await expect.poll(() => page.evaluate(() => (
    window.__GBDRAW_APP__.recordDisplayControls
      .draftFor(window.__GBDRAW_APP__.recordDisplayControls
        .rowsFor(window.__GBDRAW_APP__.linearSeqs[0].uid)[0]).startCoordinate
  ))).toBe(31);
  await expect.poll(() => page.evaluate(() => {
    const svg = new DOMParser().parseFromString(
      window.__GBDRAW_APP__.currentResults()[0]?.content || '',
      'image/svg+xml'
    );
    return [...svg.querySelectorAll('path')]
      .map((path) => path.getAttribute('d')).join('\n');
  })).toBe(shifted.geometry);
  await page.evaluate(() => {
    window.__GBDRAW_APP__.linearSeqs[0].region_reverse = true;
  });
  const reversed = await run();
  expect(reversed.result, JSON.stringify(reversed.error)).toEqual({ status: 'ok' });
  expect(reversed.jobCount).toBe(12);
  expect(reversed.geometry).not.toBe(shifted.geometry);
  const saved = page.waitForEvent('download');
  await evaluateWithRetainedPromise(page, async () => {
    window.__GBDRAW_APP__.sessionTitle = 'losat-display-cache';
    await window.__GBDRAW_APP__.saveSessionWithTitle();
  });
  const path = await (await saved).path();
  await page.reload({ waitUntil: 'domcontentloaded' });
  await waitForAppShell(page);
  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(path);
  await expect(page.locator('[data-app-notice]')).toContainText('Session loaded', { timeout: 120_000 });
  const restored = await run();
  expect(restored.result, JSON.stringify(restored.error)).toEqual({ status: 'ok' });
  expect(restored.jobCount).toBe(0);
  expect(restored.geometry).toBe(reversed.geometry);
  expect(restored.firstRecord.display.startCoordinate).toBe(31);
  await page.evaluate(() => Object.assign(window.__GBDRAW_APP__.linearSeqs[0], {
    region_start: 1, region_end: 210
  }));
  const cropped = await run();
  expect(cropped.result, JSON.stringify(cropped.error)).toEqual({ status: 'ok' });
  // Cropping record 0 changes the database or query of every job that holds
  // it: both between-file jobs, its self job, 0 against 1, and 1 against 0.
  expect(cropped.jobCount).toBe(5);
  expect(cropped.firstRecord.windows).toEqual([{ start: 1, end: 210, reverseComplement: true, column: null }]);
});

test('@comparison-contract Total threads reallocates Auto runs and threads in real threaded LOSATP', async ({ page }) => {
  test.setTimeout(300000);
  await routeCrossOriginIsolated(page.context());
  await page.addInitScript(() => {
    Object.defineProperty(navigator, 'hardwareConcurrency', { get: () => 64 });
    window.__THREAD_DISPATCHES__ = [];
    window.__THREAD_STATUSES__ = [];
    const NativeWorker = window.Worker;
    window.Worker = class extends NativeWorker {
      constructor(url, options) {
        super(url, options);
        this.isThreadedLosat = String(url).includes('losat-threaded-worker.js');
      }
      postMessage(message, ...rest) {
        if (this.isThreadedLosat && message.type === 'run') {
          window.__THREAD_DISPATCHES__.push(message.threadsPerJob);
        }
        return super.postMessage(message, ...rest);
      }
    };
    window.__GBDRAW_LOSAT_EXECUTOR__ = async (jobs, options) => {
      const { runLosatPairsParallel } = await import('/gbdraw/web/js/services/losat.js');
      return runLosatPairsParallel(jobs, { ...options, onRuntimeStatus(status) {
        window.__THREAD_STATUSES__.push(status);
        options.onRuntimeStatus?.(status);
      } });
    };
  });
  await openApp(page);
  expect(await page.evaluate(() => crossOriginIsolated)).toBe(true);
  await uploadCompleteRecordSources(page);
  await page.evaluate(() => window.__GBDRAW_APP__.setLinearComparisonLosatMode('blastp'));
  const settings = page.locator('[data-linear-comparison-disclosure="settings"]');
  const total = settings.getByRole('combobox', { name: 'LOSAT total threads', exact: true });
  const runs = settings.getByRole('combobox', { name: 'LOSAT parallel runs', exact: true });
  const threads = settings.getByRole('combobox', { name: 'LOSAT threads per run', exact: true });
  await settings.getByRole('combobox', { name: 'LOSAT execution', exact: true }).selectOption('threaded');
  // The PD-OI-018 revision 4 plan has 12 source jobs for these two files (2
  // between-file, 5 within-file, 5 requested self searches), so Auto runs are
  // min(12, budget) and Auto threads are floor(budget / runs).
  expect(await page.evaluate(() => window.__GBDRAW_APP__.losatEstimatedJobCount)).toBe(12);
  for (const [budget, parallel, perRun] of [
    ['32', 12, 2], ['16', 12, 1], ['2', 2, 1], ['8', 8, 1], ['24', 12, 2]
  ]) {
    await total.selectOption(budget);
    await expect(runs.locator('option:checked')).toHaveText(`Auto (${parallel} parallel runs)`);
    await expect(threads.locator('option:checked')).toHaveText(`Auto (${perRun})`);
  }
  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  expect(await page.evaluate(() => window.__THREAD_DISPATCHES__)).toEqual(Array(12).fill(2));
  expect(await page.evaluate(() => window.__THREAD_STATUSES__.find(status => status.state === 'running')))
    .toMatchObject({ mode: 'threaded', pairWorkers: 12, threadsPerJob: 2, totalBudget: 24 });

  await total.selectOption('32');
  await runs.selectOption('2');
  await expect(threads.locator('option:checked')).toHaveText('Auto (16)');
  await threads.selectOption('8');
  await total.selectOption('4');
  await expect(runs).toHaveValue('2');
  await expect(threads).toHaveValue('8');
  await expect(runs.locator('option:checked')).toContainText('1 effective');
  await expect(threads.locator('option:checked')).toContainText('4 effective');
  await page.evaluate(() => { window.__GBDRAW_APP__.sessionTitle = 'thread-budget'; });
  // Awaiting Save inside evaluate intermittently fails with the DevTools error
  // "Promise was collected"; click Save and wait for its download instead.
  const [saved] = await Promise.all([
    page.waitForEvent('download'),
    page.getByRole('banner').getByRole('button', { name: 'Save Session', exact: true }).click()
  ]);
  const savedPath = await saved.path();
  await page.reload({ waitUntil: 'domcontentloaded' });
  await waitForAppShell(page);
  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(savedPath);
  await expect(total).toHaveValue('4');
  await expect(runs).toHaveValue('2');
  await expect(threads).toHaveValue('8');
  await expect(runs.locator('option:checked')).toContainText('1 effective');
  await expect(threads.locator('option:checked')).toContainText('4 effective');
  await total.selectOption('32');
  await expect(runs.locator('option:checked')).toHaveText('2 parallel runs');
  await expect(threads.locator('option:checked')).toHaveText('8');
  await runs.selectOption({ index: 0 });
  await threads.selectOption('auto');
  await total.selectOption('16');
  expect(await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  expect(await page.evaluate(() => window.__THREAD_DISPATCHES__)).toEqual([]);
});


test('Collinear inference checkbox skips self searches and reuses matching evidence', { tag: '@comparison-contract' }, async ({ page }) => {
  test.setTimeout(300000);
  await installCompleteRecordComparisonExecutor(page);
  await openApp(page);
  await uploadCompleteRecordSources(page);
  await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    app.setLinearComparisonLosatMode('blastp');
    app.setLinearComparisonLosatpMode('collinear');
    app.losat.blastp.collinearSearchScope = 'all';
  });
  const checkbox = page.getByRole('checkbox', { name: 'Build similarity groups with within-record searches' });
  await expect(checkbox).not.toBeChecked();
  const run = () => evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    const { state } = await import('/gbdraw/web/js/state.js');
    const status = await app.runAnalysis();
    const provenance = [...state.losatDerivedCache.value.values()].at(-1)?.payload?.provenance;
    return { status, error: app.errorLog, provenance,
      calls: window.__GBDRAW_COMPLETE_RECORD_JOBS__.length,
      cache: app.lastRunInfo?.losatTelemetry };
  });
  const off = await run();
  expect(off.status, JSON.stringify(off.error)).toEqual({ status: 'ok' });
  expect(off.provenance.collinear.inferOrthogroups).toBe(false);
  const snapshot = await completeComparisonSnapshot(page);
  for (const job of snapshot.jobs.flat()) {
    expect(job.query.some((record) => job.subject.includes(record))).toBe(false);
  }
  // Without inference the stored All records changes nothing (D-17): only the
  // displayed pairs between the two rows are searched, in both directions.
  const pairs = snapshot.jobs.flat().flatMap((job) => job.pairs);
  const displayed = [0, 1].flatMap((upper) => [2, 3, 4].flatMap((lower) => [[upper, lower], [lower, upper]]));
  const byPair = (left, right) => left[0] - right[0] || left[1] - right[1];
  expect([...pairs].sort(byPair)).toEqual(displayed.sort(byPair));
  await checkbox.check();
  const on = await run();
  expect(on.status, JSON.stringify(on.error)).toEqual({ status: 'ok' });
  expect(on.provenance.collinear.inferOrthogroups).toBe(true);
  expect(on.calls).toBe(off.calls + 1);
  const selfJobs = await page.evaluate(() => window.__GBDRAW_COMPLETE_RECORD_JOBS__.at(-1));
  expect(selfJobs.some((job) => job.pairs.some(([query, subject]) => query === subject))).toBe(true);
  await checkbox.uncheck();
  const restored = await run();
  expect(restored.status, JSON.stringify(restored.error)).toEqual({ status: 'ok' });
  expect(restored.calls).toBe(on.calls);
  expect(restored.cache.proteinDerivedPayloadCacheHits).toBe(1);
});

test('File-level default organism and subtitle apply across records and allow per-record override', async ({ page }) => {
  test.setTimeout(120000);
  await installDiagramRequestObserver(page);
  await openApp(page);

  await showDrawing(page, { kind: 'linear' });
  await page.evaluate(async ({ content, name }) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearInputType('gb');
    const source = new File([content], name, { type: 'text/plain', lastModified: 1 });
    app.setLinearSeqPrimaryFile(0, 'gb', source);
    Object.assign(app.form, {
      legend: 'none',
      show_gc: false,
      show_skew: false,
      show_depth: false,
      show_labels_linear: 'none'
    });
    await app.setLinearComparisonGlobalAction('none');
  }, {
    content: makeComparisonGenbank('DefTestA', 'atg') + makeComparisonGenbank('DefTestB', 'gct'),
    name: 'file-default-test.gbk'
  });

  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.linearSeqs.length)).toBe(2);

  const defInput = page.getByLabel('Organism / strain for file 1');
  const subInput = page.getByLabel('Subtitle / title for file 1');
  await expect(defInput).toBeVisible();
  await expect(subInput).toBeVisible();

  await defInput.fill('<i>Escherichia coli</i> O157:H7');
  await subInput.fill('Default Cluster');

  const defaultValues = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    const group = app.linearSourceGroups[0];
    return {
      definition: app.getLinearSourceDefaultDefinition(group),
      subtitle: app.getLinearSourceDefaultSubtitle(group),
      seq1_file_def: app.linearSeqs[0].file_definition,
      seq2_file_def: app.linearSeqs[1].file_definition,
      seq1_file_sub: app.linearSeqs[0].file_subtitle,
      seq2_file_sub: app.linearSeqs[1].file_subtitle
    };
  });
  expect(defaultValues.definition).toBe('<i>Escherichia coli</i> O157:H7');
  expect(defaultValues.subtitle).toBe('Default Cluster');
  expect(defaultValues.seq1_file_def).toBe('<i>Escherichia coli</i> O157:H7');
  expect(defaultValues.seq2_file_def).toBe('<i>Escherichia coli</i> O157:H7');
  expect(defaultValues.seq1_file_sub).toBe('Default Cluster');
  expect(defaultValues.seq2_file_sub).toBe('Default Cluster');

  await page.evaluate(() => {
    const sourceRecords = document.querySelector('[data-linear-source-records]');
    if (sourceRecords) sourceRecords.open = true;
    const options = document.querySelector('[data-linear-record-options]');
    if (options) options.open = true;
  });

  const record1Card = page.locator('[data-linear-record-card]').first();
  const record1DefInput = page.getByLabel('Organism / strain for sequence 1');
  await expect(record1DefInput).toHaveAttribute('placeholder', '<i>Escherichia coli</i> O157:H7');
  await expect(record1Card.getByText('Using file default').first()).toBeVisible();

  await record1DefInput.fill('<i>Custom Strain Override</i>');
  await expect(record1Card.getByRole('button', { name: 'Reset to default' }).first()).toBeVisible();

  const resolved = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    return app.linearSeqs.map((seq) => ({
      label: app.resolveLinearRecordEffectiveDefinition(seq),
      subtitle: app.resolveLinearRecordEffectiveSubtitle(seq)
    }));
  });
  expect(resolved[0]).toEqual({ label: '<i>Custom Strain Override</i>', subtitle: 'Default Cluster' });
  expect(resolved[1]).toEqual({ label: '<i>Escherichia coli</i> O157:H7', subtitle: 'Default Cluster' });

  await record1Card.getByRole('button', { name: 'Reset to default' }).first().click();
  await expect(record1DefInput).toHaveValue('');
  await expect(record1Card.getByText('Using file default').first()).toBeVisible();

  const resetResolved = await page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    return app.linearSeqs.map((seq) => ({
      label: app.resolveLinearRecordEffectiveDefinition(seq),
      subtitle: app.resolveLinearRecordEffectiveSubtitle(seq)
    }));
  });
  expect(resetResolved[0]).toEqual({ label: '<i>Escherichia coli</i> O157:H7', subtitle: 'Default Cluster' });
  expect(resetResolved[1]).toEqual({ label: '<i>Escherichia coli</i> O157:H7', subtitle: 'Default Cluster' });
});

test('GenBank file upload infers each record definition and leaves the file defaults empty', async ({ page }) => {
  await openApp(page);
  await showDrawing(page, { kind: 'linear' });
  await page.evaluate(() => {
  });

  const sampleGenbank = `LOCUS       NC_002695            1000 bp    DNA     circular BCT 12-FEB-2021
DEFINITION  Escherichia coli O157:H7 str. Sakai DNA, complete genome.
ACCESSION   NC_002695
VERSION     NC_002695.2
FEATURES             Location/Qualifiers
     source          1..1000
                     /organism="Escherichia coli O157:H7 str. Sakai"
                     /mol_type="genomic DNA"
                     /strain="Sakai"
                     /sub_strain="RIMD 0509952"
                     /serovar="O157:H7"
     gene            1..100
                     /gene="testA"
     CDS             1..100
                     /gene="testA"
                     /product="test protein"
//
`;

  await page.evaluate((content) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearSeqPrimaryFile(0, 'gb', new File([content], 'Sakai_sample.gbk', { type: 'text/plain' }));
  }, sampleGenbank);

  // D-12 (PD-OI-067): the record gets its own inferred definition; both file
  // defaults stay empty, so nothing is marked as a file default.
  await expect.poll(() => page.evaluate(() => {
    const app = window.__GBDRAW_APP__;
    const group = app.linearSourceGroups[0];
    const seq = app.linearSeqs[0];
    return {
      fileDefinition: app.getLinearSourceDefaultDefinition(group),
      fileSubtitle: app.getLinearSourceDefaultSubtitle(group),
      inferred: seq.inferred_definition,
      effective: app.resolveLinearRecordEffectiveDefinition(seq, group)
    };
  })).toEqual({
    fileDefinition: '',
    fileSubtitle: '',
    inferred: '<i>Escherichia coli</i> O157:H7 str. Sakai',
    effective: '<i>Escherichia coli</i> O157:H7 str. Sakai'
  });

  await expect(page.getByLabel('Organism / strain for file 1')).toHaveValue('');
  await expect(page.getByLabel('Subtitle / title for file 1')).toHaveValue('');
  await expect(page.getByText('Using file default')).toHaveCount(0);
  // A blank record Definition previews what Generate draws: the inferred value.
  await expect(page.getByLabel('Organism / strain for sequence 1'))
    .toHaveAttribute('placeholder', '<i>Escherichia coli</i> O157:H7 str. Sakai');
});
