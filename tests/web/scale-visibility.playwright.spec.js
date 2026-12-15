const { test, expect } = require('@playwright/test');
const { readFileSync } = require('node:fs');
const { join, resolve } = require('node:path');
const { evaluateWithRetainedPromise, generateAndWaitForResult, openApp, expectSessionLoadedWithoutWarnings, reveal, settleLive } = require('./helpers/app-lifecycle.cjs');
const { showDrawing } = require('./helpers/drawing-bar.cjs');

const repoRoot = resolve(process.env.GBDRAW_REPO || process.cwd());
const genbankPath = join(repoRoot, 'tests/test_inputs/HmmtDNA.gbk');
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

const inspectResultSvg = async (page) => page.evaluate(() => {
  const content = window.__GBDRAW_APP__.currentResults()[0]?.content || '';
  const svg = new DOMParser().parseFromString(content, 'image/svg+xml').documentElement;
  // A Linear record's group is its features slot group, or a record group when no slot draws features.
  const recordGroups = [...svg.querySelectorAll('g[data-gbdraw-record-index]')]
    .filter((group) => group.getAttribute('data-gbdraw-slot-renderer') === 'features' || String(group.id || '').startsWith('record_group_'));
  return {
    axis: Boolean(svg.querySelector('[id="Axis"], [id^="Axis_"]')),
    ticks: Boolean(svg.querySelector('[data-gbdraw-slot-renderer="ticks"]')),
    lengthBar: Boolean(svg.getElementById('length_bar')),
    recordAxisCount: recordGroups.filter(
      (group) => Boolean(group.querySelector(':scope > line'))
    ).length
  };
});

test('coordinate scale visibility follows simple controls and explicit Circular Ticks slots', async ({ page }) => {
  test.setTimeout(300000);
  const genbank = readFileSync(genbankPath, 'utf8');

  await openApp(page);

  await showDrawing(page, { kind: 'circular' });
  await page.evaluate(async (genbankText) => {
    const bound = (await import('./js/services/drawing/inputs.js')).registerInputFileTree.bind(null, (await import('./js/state.js')).state.inputFiles);
    const app = window.__GBDRAW_APP__;
    app.setCircularInputType('gb');
    await app.addCircularSourceFiles([bound(new File([genbankText], 'HmmtDNA.gbk', {
      type: 'text/plain',
      lastModified: 1
    }))]);
    app.form.show_scale = true;
    app.form.labels_mode = 'none';
    app.setCircularTrackSlotsEnabled(false);
    await window.Vue.nextTick();
  }, genbank);

  expect(await runDiagram(page)).toEqual({
    result: { status: 'ok' },
    errorSummary: '',
    errorDetails: []
  });
  expect(await inspectResultSvg(page)).toMatchObject({
    axis: true,
    ticks: true
  });

  await page.evaluate(() => {
    window.__GBDRAW_APP__.form.show_scale = false;
  });
  expect(await runDiagram(page)).toEqual({
    result: { status: 'ok' },
    errorSummary: '',
    errorDetails: []
  });
  expect(await inspectResultSvg(page)).toMatchObject({
    axis: true,
    ticks: false
  });

  await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    app.setCircularTrackSlotsEnabled(true);
    await window.Vue.nextTick();
  });
  const circularAxisCard = page.locator('summary').filter({ hasText: 'Axis & Scale' });
  await circularAxisCard.press('Enter');
  await expect(page.getByLabel('Show Coordinate Scale (Circular)')).toBeDisabled();
  await expect(page.locator('[data-scale-visibility-note]')).toHaveText('Show Ticks slot');
  // Use custom stack builds a new drawing's stack from the simple controls (PD-OI-126, OV-3276): with Show
  // Coordinate Scale off, it has no Ticks row, so the figure stays as the simple stack drew it.
  expect(await page.evaluate(() => window.__GBDRAW_APP__.adv.circular_track_slots
    .some((slot) => slot.renderer === 'ticks'))).toBe(false);
  await expect(page.getByLabel('Circular scale interval')).toBeDisabled();
  // An explicit Ticks slot then draws the scale while Show Coordinate Scale stays off.
  await page.evaluate(async () => {
    window.__GBDRAW_APP__.addCircularTrackSlot('ticks');
    await window.Vue.nextTick();
  });
  await expect(page.getByLabel('Show Coordinate Scale (Circular)')).not.toBeChecked();
  await expect(page.getByLabel('Circular scale interval')).toBeEnabled();

  expect(await runDiagram(page)).toEqual({
    result: { status: 'ok' },
    errorSummary: '',
    errorDetails: []
  });
  expect(await inspectResultSvg(page)).toMatchObject({
    axis: true,
    ticks: true
  });

  await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    const tick = app.adv.circular_track_slots.find((slot) => slot.renderer === 'ticks');
    app.setCircularTrackSlotEnabled(tick, false);
    await window.Vue.nextTick();
  });
  await expect(page.getByLabel('Circular scale interval')).toBeDisabled();

  await showDrawing(page, { kind: 'linear' });
  await page.evaluate(async (genbankText) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearInputType('gb');
    app.setLinearSeqPrimaryFile(0, 'gb', new File([genbankText], 'HmmtDNA.gbk', {
      type: 'text/plain',
      lastModified: 2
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

  expect(await runDiagram(page)).toEqual({
    result: { status: 'ok' },
    errorSummary: '',
    errorDetails: []
  });
  const visibleLinearScale = await inspectResultSvg(page);
  expect(visibleLinearScale.lengthBar).toBe(true);
  expect(visibleLinearScale.recordAxisCount).toBeGreaterThan(0);

  await page.evaluate(() => {
    window.__GBDRAW_APP__.form.show_scale = false;
  });
  const linearAxisCard = page.locator('summary').filter({ hasText: 'Axis & Scale' });
  await linearAxisCard.press('Enter');
  await expect(page.getByLabel('Linear scale style')).toBeDisabled();
  await expect(page.getByLabel('Axis stroke color mode')).toBeEnabled();

  expect(await runDiagram(page)).toEqual({
    result: { status: 'ok' },
    errorSummary: '',
    errorDetails: []
  });
  const hiddenLinearScale = await inspectResultSvg(page);
  expect(hiddenLinearScale.lengthBar).toBe(false);
  expect(hiddenLinearScale.recordAxisCount).toBeGreaterThan(0);
});

// D-24 (2026-11-08): the GC Percent axis draws one range label by default; Numbered Ticks prints a
// number on each large tick, as the CLI's --gc_content_axis_labels numbered does.
test('Numbered Ticks in the GC Percent settings draws a number on each large tick', async ({ page }) => {
  test.setTimeout(300000);
  const genbank = readFileSync(genbankPath, 'utf8');
  await openApp(page);
  await showDrawing(page, { kind: 'circular' });
  await page.evaluate(async (genbankText) => {
    const bound = (await import('./js/services/drawing/inputs.js')).registerInputFileTree.bind(null, (await import('./js/state.js')).state.inputFiles);
    const app = window.__GBDRAW_APP__;
    app.setCircularInputType('gb');
    await app.addCircularSourceFiles([bound(new File([genbankText], 'HmmtDNA.gbk', { type: 'text/plain', lastModified: 1 }))]);
    app.form.labels_mode = 'none';
    app.adv.gc_content_mode = 'percent';
    await window.Vue.nextTick();
  }, genbank);
  const percentLabels = () => page.evaluate(() => {
    const content = window.__GBDRAW_APP__.currentResults()[0]?.content || '';
    const svg = new DOMParser().parseFromString(content, 'image/svg+xml').documentElement;
    return [...svg.querySelectorAll('text')].map((text) => text.textContent.trim()).filter((text) => text.endsWith('%]') || /^\d+%$/.test(text));
  });
  const generated = { result: { status: 'ok' }, errorSummary: '', errorDetails: [] };

  expect(await runDiagram(page)).toEqual(generated);
  expect(await percentLabels()).toEqual(['[0–100%]']);

  const numbered = await reveal(page.getByRole('checkbox', { name: 'Numbered Ticks', exact: true, includeHidden: true })
    .and(page.locator('[aria-describedby="help-gc-percent-numbered-ticks"]')));
  await expect(numbered).not.toBeChecked();
  await numbered.check();
  expect(await runDiagram(page)).toEqual(generated);
  const labels = await percentLabels();
  expect(labels.length).toBeGreaterThan(1);
  expect(labels.every((text) => /^\d+%$/.test(text))).toBe(true);
});

// The Dinucleotide content/skew card sets the style and the baseline of the GC
// content and GC skew tracks and the GC content colour below its baseline. A request at defaults states
// none of them; a set value reaches the request, the Source recipe and the drawn figure, and a live edit
// of another setting (Window) draws what the next Generate draws.
const GC_SERIES_LEAVES = [
  'objects.gc_content.style', 'objects.gc_content.baseline', 'objects.gc_content.negative_color',
  'objects.gc_skew.style', 'objects.gc_skew.baseline'
];
const committedOverrides = (page) => page.evaluate(async () => {
  const { getCommittedCanonicalSession } = await import('./js/services/config.js');
  return JSON.parse(JSON.stringify(getCommittedCanonicalSession().renderRequest.diagramOptions.configOverrides || {}));
});
// The GC content and GC skew tracks of the displayed Result: per track, its paths in drawing order with
// their paint, and how many of 400 points along each path lie inside the clip of the part below the
// baseline (the clipped copy's clip; null for a track drawn in one paint).
const drawnGcSeries = (page) => page.evaluate(() => {
  const svg = window.__GBDRAW_APP__.svgContainer.querySelector('svg');
  return Object.fromEntries(['gc_content', 'gc_skew'].map((slot) => {
    const group = svg.querySelector(`g[data-gbdraw-slot-id="${slot}"]`);
    if (!group) return [slot, null];
    const paths = [...group.querySelectorAll(':scope > path')];
    const clipId = paths.map((path) => path.getAttribute('clip-path')).find(Boolean)?.match(/#([^)]+)/)?.[1];
    const clip = clipId ? group.querySelector(`clipPath[id="${clipId}"] > path`) : null;
    const pointsInClip = (path) => {
      if (!clip) return null;
      const length = path.getTotalLength();
      let inside = 0;
      for (let step = 0; step < 400; step += 1) {
        const point = path.getPointAtLength((length * step) / 399);
        if (clip.isPointInFill(new DOMPoint(point.x, point.y))) inside += 1;
      }
      return inside;
    };
    return [slot, paths.map((path) => ({
      fill: path.getAttribute('fill'),
      stroke: path.getAttribute('stroke'),
      clipped: path.hasAttribute('clip-path'),
      pointsInClip: pointsInClip(path),
      d: path.getAttribute('d')
    }))];
  }));
});

const gcSeriesLineCase = async (page, mode) => {
  test.setTimeout(300000);
  const genbank = readFileSync(genbankPath, 'utf8');
  await openApp(page);
  await showDrawing(page, { kind: mode });
  await page.evaluate(async ({ genbankText, kind }) => {
    const file = new File([genbankText], 'HmmtDNA.gbk', { type: 'text/plain', lastModified: 1 });
    const app = window.__GBDRAW_APP__;
    if (kind === 'circular') {
      const bound = (await import('./js/services/drawing/inputs.js')).registerInputFileTree.bind(null, (await import('./js/state.js')).state.inputFiles);
      app.setCircularInputType('gb');
      await app.addCircularSourceFiles([bound(file)]);
      app.form.labels_mode = 'none';
    } else {
      app.setLinearInputType('gb');
      app.setLinearSeqPrimaryFile(0, 'gb', file);
      Object.assign(app.form, { show_gc: true, show_skew: true, show_labels_linear: 'none' });
    }
    await window.Vue.nextTick();
  }, { genbankText: genbank, kind: mode });

  await generateAndWaitForResult(page);
  const defaults = await committedOverrides(page);
  expect(GC_SERIES_LEAVES.filter((leaf) => leaf in defaults), 'a request at defaults states no GC series leaf').toEqual([]);
  const areaFigure = await drawnGcSeries(page);
  expect(areaFigure.gc_content[0].fill, 'the default GC content track is an area').not.toBe('none');

  const contentStyle = await reveal(page.locator('select[aria-label="GC Content Style"]'));
  await contentStyle.selectOption('line');
  // HmmtDNA's 1 kb windows all hold under 50 % GC (mean 44 %), and its GC skew is below 0 in every window:
  // a GC content baseline of 44 % and the mean GC skew have each line on both sides of its baseline.
  await page.locator('select[aria-label="GC Content Baseline"]').selectOption('value');
  await page.locator('input[aria-label="GC Content Baseline value"]').fill('44');
  await page.locator('input[aria-label="GC Content Baseline value"]').press('Tab');
  const negativeColor = page.locator('input[type="color"][aria-label="GC Content Negative Color"]');
  await expect(negativeColor, 'unset, the field shows the color the track draws').toHaveValue(areaFigure.gc_content[0].fill.toLowerCase());
  await negativeColor.fill('#ff0000');
  await page.locator('select[aria-label="GC Skew Style"]').selectOption('line');
  await page.locator('select[aria-label="GC Skew Baseline"]').selectOption('mean');

  await generateAndWaitForResult(page);
  const overrides = await committedOverrides(page);
  expect(Object.fromEntries(GC_SERIES_LEAVES.map((leaf) => [leaf, overrides[leaf]]))).toEqual({
    'objects.gc_content.style': 'line',
    'objects.gc_content.baseline': 44,
    'objects.gc_content.negative_color': '#ff0000',
    'objects.gc_skew.style': 'line',
    'objects.gc_skew.baseline': 'mean'
  });
  const recipe = await page.evaluate(() => {
    const args = window.__GBDRAW_APP__.lastRunInfo.sourceRecipe.invocation.args;
    return Object.fromEntries(['--gc_content_style', '--gc_content_baseline', '--gc_content_negative_color',
      '--gc_skew_style', '--gc_skew_baseline'].map((flag) => [flag, args[args.indexOf(flag) + 1] ?? null]));
  });
  expect(recipe).toEqual({
    '--gc_content_style': 'line',
    '--gc_content_baseline': '44',
    '--gc_content_negative_color': '#ff0000',
    '--gc_skew_style': 'line',
    '--gc_skew_baseline': 'mean'
  });

  const colors = await page.evaluate(() => {
    const { gc_content: content, skew_high: high, skew_low: low } = window.__GBDRAW_APP__.currentColors;
    return { content, high, low };
  });
  const lineFigure = await drawnGcSeries(page);
  // Each track: the line in its colour (part of it above the baseline), then a copy clipped to the part
  // below the baseline in the negative colour (part of it below).
  for (const [slot, above, below] of [['gc_content', colors.content, '#ff0000'], ['gc_skew', colors.high, colors.low]]) {
    const [line, low] = lineFigure[slot];
    expect(lineFigure[slot].length, slot).toBe(2);
    expect({ fill: line.fill, stroke: line.stroke, clipped: line.clipped }, slot).toEqual({ fill: 'none', stroke: above, clipped: false });
    expect({ fill: low.fill, stroke: low.stroke, clipped: low.clipped, d: low.d }, slot).toEqual({ fill: 'none', stroke: below, clipped: true, d: line.d });
    expect(line.pointsInClip, `${slot}: the line rises above its baseline`).toBeLessThan(400);
    expect(low.pointsInClip, `${slot}: the line falls below its baseline`).toBeGreaterThan(0);
  }

  // Window is a live setting: the automatic rerender redraws the shown Result from the draft, which
  // keeps the line, its baseline and its negative colour; Generate then draws the same.
  const windowSize = page.getByRole('spinbutton', { name: 'Window', exact: true });
  await windowSize.fill('300');
  await windowSize.press('Tab');
  await settleLive(page);
  const live = await drawnGcSeries(page);
  expect(live.gc_content[0].d, 'the live edit redrew the GC content track').not.toBe(lineFigure.gc_content[0].d);
  await generateAndWaitForResult(page);
  await settleLive(page);
  expect(await drawnGcSeries(page), 'live preview and Generate draw the same GC tracks').toEqual(live);
};

test('GC Content Style and GC Skew Style draw a line with a set baseline and negative colour (Circular)', async ({ page }) => {
  await gcSeriesLineCase(page, 'circular');
});

test('GC Content Style and GC Skew Style draw a line with a set baseline and negative colour (Linear)', async ({ page }) => {
  await gcSeriesLineCase(page, 'linear');
});

// D-03 (ui-copy-diet 2026-11-02): with Custom Track Slots on, the coordinate scale follows the Ticks
// slot; a link beside the disabled Show Coordinate Scale reveals that row, or the Custom Track Slots
// panel when the stack has no Ticks row. It changes no setting.
test('Show Ticks slot reveals the Ticks row of the custom stack, or the panel without one', async ({ page }) => {
  await openApp(page);
  await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    app.selectDrawing('circular');
    app.setCircularTrackSlotsEnabled(true);
    await window.Vue.nextTick();
  });
  const tick = await page.evaluate(() => window.__GBDRAW_APP__.adv.circular_track_slots.find((slot) => slot.renderer === 'ticks').id);
  const settingsBefore = await page.evaluate(() => JSON.stringify([window.__GBDRAW_APP__.form, window.__GBDRAW_APP__.adv]));
  await page.locator('summary').filter({ hasText: 'Axis & Scale' }).press('Enter');
  const link = page.getByRole('button', { name: 'Show Ticks slot' });
  await expect(page.locator('#circular-custom-track-slots-panel')).toHaveCount(0);
  await link.click();
  const row = page.locator(`[data-capture="circular-track-slot-${tick}"]`);
  await expect(row).toBeInViewport();
  expect(await row.evaluate((element) => element.contains(document.activeElement))).toBe(true);
  expect(await page.evaluate(() => JSON.stringify([window.__GBDRAW_APP__.form, window.__GBDRAW_APP__.adv]))).toBe(settingsBefore);

  await page.evaluate(async () => {
    const app = window.__GBDRAW_APP__;
    app.adv.circular_track_slots = app.adv.circular_track_slots.filter((slot) => slot.renderer !== 'ticks');
    app.circularTrackSlotsPanelOpen = false;
    await window.Vue.nextTick();
  });
  await page.locator('summary').filter({ hasText: 'Axis & Scale' }).scrollIntoViewIfNeeded();
  await link.click();
  await expect(page.locator('#circular-custom-track-slots-panel')).toBeInViewport();
  await expect(page.getByRole('button', { name: 'Custom Track Slots', exact: true })).toBeFocused();
});

test('Arrow controls render in both modes and survive a session round trip', async ({ page }) => {
  test.setTimeout(300000);
  const genbank = readFileSync(genbankPath, 'utf8');

  await openApp(page);

  await showDrawing(page, { kind: 'circular' });
  await page.evaluate(async (genbankText) => {
    const bound = (await import('./js/services/drawing/inputs.js')).registerInputFileTree.bind(null, (await import('./js/state.js')).state.inputFiles);
    const app = window.__GBDRAW_APP__;
    app.setCircularInputType('gb');
    await app.addCircularSourceFiles([bound(new File([genbankText], 'HmmtDNA.gbk', {
      type: 'text/plain',
      lastModified: 31
    }))]);
    app.adv.features.splice(0, app.adv.features.length, 'CDS');
    app.form.labels_mode = 'none';
    app.form.suppress_gc = true;
    app.form.suppress_skew = true;
    await window.Vue.nextTick();
  }, genbank);

  const featuresCard = page.locator('.card').filter({
    has: page.locator('summary').filter({ hasText: 'Features' })
  }).first();
  await featuresCard.locator('summary').press('Enter');
  const rendering = page.getByLabel('Rendering for CDS');
  const headRatio = page.getByLabel('Arrow head length ratio');
  const shaftRatio = page.getByLabel('Arrow shaft width ratio');
  expect(await rendering.locator('option').evaluateAll((options) => (
    options.map((option) => ({ value: option.value, text: option.textContent.trim() }))
  ))).toEqual([
    { value: 'arrow', text: 'Arrow' },
    { value: 'rectangle', text: 'Rectangle' },
    { value: 'underlay', text: 'Underlay' }
  ]);
  await expect(rendering).toHaveValue('arrow');
  await expect(headRatio).toHaveAttribute('min', '0.05');
  await expect(headRatio).toHaveAttribute('step', '0.05');
  expect(await headRatio.getAttribute('max')).toBeNull();
  await expect(shaftRatio).toHaveAttribute('min', '0.05');
  await expect(shaftRatio).toHaveAttribute('max', '1');
  await expect(shaftRatio).toHaveAttribute('step', '0.05');
  await expect(shaftRatio).toHaveValue('1');

  await headRatio.fill('1.25');
  await headRatio.press('ArrowUp');
  await expect(headRatio).toHaveValue('1.3');
  await headRatio.press('ArrowDown');
  await expect(headRatio).toHaveValue('1.25');
  await shaftRatio.fill('0.25');
  await shaftRatio.press('ArrowUp');
  await expect(shaftRatio).toHaveValue('0.3');
  await shaftRatio.press('ArrowDown');
  await expect(shaftRatio).toHaveValue('0.25');

  await headRatio.fill('0');
  const invalidRun = await runDiagram(page);
  expect(invalidRun.result.status).toBe('error');
  expect(invalidRun.errorSummary).toContain(
    'Field: Arrow head length ratio. Use Auto or a finite value greater than zero.'
  );
  expect(await page.evaluate(() => window.__GBDRAW_APP__.errorLog)).toMatchObject({
    code: 'INPUT_INVALID', operation: 'generate', stage: 'request-validation',
    context: { field: 'arrow_head_length_ratio', reason: 'POSITIVE_OR_AUTO' }
  });
  await headRatio.fill('1.25');
  await shaftRatio.fill('0.25');
  await expect(rendering).toHaveValue('arrow');
  await expect(headRatio).toHaveValue('1.25');
  await expect(shaftRatio).toHaveValue('0.25');

  expect(await runDiagram(page)).toEqual({
    result: { status: 'ok' },
    errorSummary: '',
    errorDetails: []
  });
  expect(await page.evaluate(() => {
    const content = window.__GBDRAW_APP__.currentResults()[0]?.content || '';
    const svg = new DOMParser().parseFromString(content, 'image/svg+xml').documentElement;
    return svg.querySelectorAll('path[data-gbdraw-feature-part="block"]').length;
  })).toBeGreaterThan(0);

  await showDrawing(page, { kind: 'linear' });
  await page.evaluate(async (genbankText) => {
    const app = window.__GBDRAW_APP__;
    app.setLinearInputType('gb');
    app.setLinearSeqPrimaryFile(0, 'gb', new File([genbankText], 'HmmtDNA.gbk', {
      type: 'text/plain',
      lastModified: 32
    }));
    app.adv.features.splice(0, app.adv.features.length, 'CDS');
    Object.assign(app.form, {
      show_gc: false,
      show_skew: false,
      show_depth: false,
      show_labels_linear: 'none'
    });
    await window.Vue.nextTick();
  }, genbank);

  // Arrow settings are per mode (PD-OI-090): Linear starts at the defaults,
  // and its controls set its own values.
  const arrowSettings = () => page.evaluate(() => ({
    shape: window.__GBDRAW_APP__.adv.feature_shapes.CDS,
    head: window.__GBDRAW_APP__.adv.arrow_head_length_ratio,
    shaft: window.__GBDRAW_APP__.adv.arrow_shaft_width_ratio
  }));
  expect(await arrowSettings()).toEqual({ shape: 'arrow', head: null, shaft: 1 });
  await expect(rendering).toHaveValue('arrow');
  await expect(shaftRatio).toHaveValue('1');
  await headRatio.fill('1.25');
  await shaftRatio.fill('0.25');
  expect(await arrowSettings()).toEqual({ shape: 'arrow', head: 1.25, shaft: 0.25 });
  expect(await runDiagram(page)).toEqual({
    result: { status: 'ok' },
    errorSummary: '',
    errorDetails: []
  });

  const linearGeometry = await page.evaluate(() => {
    const content = window.__GBDRAW_APP__.currentResults()[0]?.content || '';
    const svg = new DOMParser().parseFromString(content, 'image/svg+xml').documentElement;
    const numberPattern = '[+-]?(?:\\d+\\.?\\d*|\\.\\d+)(?:e[+-]?\\d+)?';
    const vertexPattern = new RegExp(`[ML]\\s*(${numberPattern})\\s*,\\s*(${numberPattern})`, 'gi');
    for (const path of svg.querySelectorAll('path[data-gbdraw-feature-part="block"]')) {
      const vertices = [...String(path.getAttribute('d') || '').matchAll(vertexPattern)]
        .map((match) => ({ x: Number(match[1]), y: Number(match[2]) }));
      if (vertices.length !== 7) continue;
      const fullWidth = Math.abs(vertices[4].y - vertices[2].y);
      return {
        d: path.getAttribute('d'),
        vertexCount: vertices.length,
        headRatio: Math.abs(vertices[3].x - vertices[2].x) / fullWidth,
        shaftRatio: Math.abs(vertices[6].y - vertices[0].y) / fullWidth
      };
    }
    return null;
  });
  expect(linearGeometry).not.toBeNull();
  expect(linearGeometry.vertexCount).toBe(7);
  expect(linearGeometry.headRatio).toBeCloseTo(1.25, 6);
  expect(linearGeometry.shaftRatio).toBeCloseTo(0.25, 6);

  await page.evaluate(() => {
    window.__GBDRAW_APP__.sessionTitle = 'arrow-browser-round-trip';
  });
  const sessionDownloadPromise = page.waitForEvent('download', { timeout: 120000 });
  expect((await evaluateWithRetainedPromise(page, () => window.__GBDRAW_APP__.saveSessionWithTitle())).status)
    .toBe('saved');
  const sessionPath = await (await sessionDownloadPromise).path();

  await page.reload({ waitUntil: 'domcontentloaded' });
  await page.waitForFunction(() => window.__GBDRAW_APP__);
  await page.locator('input[accept*=".gbdraw"]').first().setInputFiles(sessionPath);
  await expectSessionLoadedWithoutWarnings(page);
  await page.waitForFunction(
    () => (
      window.__GBDRAW_APP__?.mode === 'linear'
      && window.__GBDRAW_APP__?.adv?.arrow_head_length_ratio === 1.25
      && window.__GBDRAW_APP__?.adv?.arrow_shaft_width_ratio === 0.25
    )
  );
  expect(await page.evaluate(() => ({
    mode: window.__GBDRAW_APP__.mode,
    shape: window.__GBDRAW_APP__.adv.feature_shapes.CDS,
    head: window.__GBDRAW_APP__.adv.arrow_head_length_ratio,
    shaft: window.__GBDRAW_APP__.adv.arrow_shaft_width_ratio,
    content: window.__GBDRAW_APP__.currentResults()[0]?.content || ''
  }))).toMatchObject({
    mode: 'linear',
    shape: 'arrow',
    head: 1.25,
    shaft: 0.25
  });
  expect(await page.evaluate((expectedPath) => (
    String(window.__GBDRAW_APP__.currentResults()[0]?.content || '').includes(expectedPath)
  ), linearGeometry.d)).toBe(true);
  await showDrawing(page, { kind: 'circular' });
  await page.evaluate(async () => {
    await window.Vue.nextTick();
  });
  expect(await arrowSettings()).toEqual({ shape: 'arrow', head: 1.25, shaft: 0.25 });

  expect(await page.evaluate(() => {
    window.__GBDRAW_APP__.resetSettings();
    return {
      shape: window.__GBDRAW_APP__.adv.feature_shapes.CDS,
      head: window.__GBDRAW_APP__.adv.arrow_head_length_ratio,
      shaft: window.__GBDRAW_APP__.adv.arrow_shaft_width_ratio
    };
  })).toEqual({ shape: 'arrow', head: null, shaft: 1.0 });
});
