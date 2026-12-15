// R2, residual R-1 of the override-precedence audit: a Gallery Session's
// Linear record and a Circular grid of the same file both use the record key
// `record-1`, so the same feature has the same [recordKey, feature ID] in both
// modes. A Feature placement (Main) and a Feature visibility edit made in
// Circular apply only to Circular requests; the Linear Generate draws the
// feature with neither, and the edits wait in the draft for Circular.
const { test, expect } = require('@playwright/test');
const { readFileSync } = require('node:fs');
const { basename } = require('node:path');
const { generateAndWaitForResult, evaluateWithRetainedPromise } = require('./helpers/app-lifecycle.cjs');
const { openFresh, loadSessionFile, settle } = require('./helpers/audit-browser.cjs');
const { download } = require('./helpers/mode-transition.cjs');
const { showDrawing } = require('./helpers/drawing-bar.cjs');
const { savedDrawing } = require('./helpers/saved-session.cjs');
const { circularFileInput } = require('./helpers/circular-inputs.cjs');
const { readSessionFile } = require('./helpers/session-file.cjs');

const LINEAR_SESSION = 'gbdraw/web/gallery/sessions/lambda_basic_linear.gbdraw';
const LAMBDA = 'tests/test_inputs/NC_001416.gb';

const committed = (page, id) => page.evaluate(async (featureId) => {
  const { getCommittedCanonicalRenderRequest } = await import('./js/services/config.js');
  const { state } = await import('./js/state.js');
  const request = getCommittedCanonicalRenderRequest();
  return {
    mode: request.mode,
    recordKeys: request.records.map((record) => record.recordKey),
    featurePlacements: request.diagramOptions.featurePlacements,
    featureOverrides: request.diagramOptions.featureOverrides,
    drawn: state.extractedFeatures.value.filter((feature) => feature.biological_feature_id === featureId).length,
    drafts: [Object.keys(state.activeDrawing().featurePlacementOverrides), Object.keys(state.activeDrawing().featureOverrides)]
  };
}, id);

const switchMode = async (page, mode) => {
  await showDrawing(page, { kind: mode });
  await settle(page);
};

test('a Circular Main placement and Feature visibility edit stay out of Linear requests with the same record key', async ({ page }) => {
  test.setTimeout(360_000);
  await openFresh(page);
  await loadSessionFile(page, LINEAR_SESSION);
  await switchMode(page, 'circular');
  // The Circular File card has the uid `record-1`, as the card of a CLI
  // Session does (a Web upload's card has a uid of its own): its one record's
  // key is `record-1`, as the Linear Session's is.
  await page.evaluate(async () => {
    const { state } = await import('./js/state.js');
    const { addCircularSource, createCircularSource } = await import('./js/services/drawing/inputs.js');
    addCircularSource(state.activeDrawing().slices.inputs, createCircularSource({ uid: 'record-1' }));
  });
  await circularFileInput(page, 'gb').setInputFiles(LAMBDA);
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.circularRecordList.length)).toBeGreaterThan(0);
  // A one-record grid names its record `record-1`, as the Linear Session does.
  await page.evaluate(() => { window.__GBDRAW_APP__.form.multi_record_canvas = true; });
  await settle(page);
  await generateAndWaitForResult(page);

  const target = await evaluateWithRetainedPromise(page, async () => {
    const app = window.__GBDRAW_APP__;
    const feature = app.extractedFeatures.find((item) => item.type === 'CDS');
    await app.featurePlacementActions.setPlacement([feature], 'main');
    await app.openFeatureEditorFromList(feature, null);
    app.clickedFeature.featureVisibility = 'off';
    await app.updateClickedFeatureVisibility('off');
    if (app.featureVisibilityScopeDialog.show) await app.handleFeatureVisibilityScopeChoice('feature');
    app.clickedFeature = null;
    return { recordKey: feature.record_key, id: feature.biological_feature_id };
  });
  await settle(page);
  expect(target.recordKey).toBe('record-1');
  const key = JSON.stringify([target.recordKey, target.id]);
  const circularRows = {
    featurePlacements: [{ recordKey: target.recordKey, biologicalFeatureId: target.id, placement: { kind: 'main' } }],
    featureOverrides: [{ recordKey: target.recordKey, biologicalFeatureId: target.id,
      featureVisibility: 'off', labelVisibility: null, labelText: null }]
  };

  await switchMode(page, 'linear');
  await generateAndWaitForResult(page);
  const linear = await committed(page, target.id);
  expect(linear).toMatchObject({ mode: 'linear', recordKeys: ['record-1'], featurePlacements: [], featureOverrides: [] });
  // The Linear Result draws the feature; the feature reads no edit of its own,
  // through the owners the popup and the Features list read.
  expect(linear.drawn).toBeGreaterThan(0);
  expect(await page.evaluate(async (id) => {
    const app = window.__GBDRAW_APP__;
    const { state } = await import('./js/state.js');
    const { getFeatureVisibilityOverride } = await import('./js/services/feature-visibility.js');
    const feature = app.extractedFeatures.find((item) => item.biological_feature_id === id);
    return [
      feature.scope,
      app.featurePlacementActions.valueFor(feature),
      getFeatureVisibilityOverride(state.activeDrawing().featureOverrides, feature),
      app.featureListState(feature).drawn
    ];
  }, target.id)).toEqual(['linear', 'auto', 'default', true]);
  // A mode change and the Linear Generate keep the Circular rows in the
  // Circular drawing (R2, PD-OI-090); the Linear drawing has none.
  expect(linear.drafts).toEqual([[], []]);
  expect(await page.evaluate(async () => {
    const { state } = await import('./js/state.js');
    const drawing = state.drawingOf('circular');
    return [Object.keys(drawing.featurePlacementOverrides), Object.keys(drawing.featureOverrides)];
  })).toEqual([[key], [key]]);

  await switchMode(page, 'circular');
  await generateAndWaitForResult(page);
  const circular = await committed(page, target.id);
  expect(circular).toMatchObject({ mode: 'circular', recordKeys: ['record-1'], ...circularRows, drawn: 0 });
});

// OV-84 (R2, OIPC-C06): a per-feature stroke is keyed `recordKey\0featureId`
// in the drawing of its mode (PR-1). A Generate of the other mode neither draws
// nor removes it; a saved Session keeps each mode's strokes in its slice, and
// the next Generate of the stroke's mode draws it again.
const STROKE_FIXTURE = 'tests/fixtures/forced_label_underlay.gb';
const STROKE = { strokeColor: '#ff0000', strokeWidth: 3 };

const loadStrokeInput = async (page, mode, path = STROKE_FIXTURE) => {
  if (mode === 'circular') {
    await circularFileInput(page, 'gb').setInputFiles(path);
    await expect.poll(() => page.evaluate(() => window.__GBDRAW_APP__.circularRecordList.length)).toBeGreaterThan(0);
  } else {
    await page.evaluate(async ({ text, name }) => {
      window.__GBDRAW_APP__.setLinearSeqPrimaryFile(0, 'gb', new File([text], name, { type: 'text/plain', lastModified: 1000 }));
      await window.Vue.nextTick();
    }, { text: readFileSync(path, 'utf8'), name: basename(path) });
  }
  await settle(page);
};

// Sets the stroke of the first CDS from its popup ("This feature only").
const strokeFirstCds = (page) => evaluateWithRetainedPromise(page, async ({ strokeColor, strokeWidth }) => {
  const app = window.__GBDRAW_APP__;
  const feature = app.extractedFeatures.find((item) => item.type === 'CDS');
  await app.openFeatureEditorFromList(feature, null);
  await window.Vue.nextTick();
  if (await app.updateClickedFeatureStroke(strokeColor, strokeWidth) !== true) throw new Error('stroke not applied');
  app.clickedFeature = null;
  return feature.stable_override_key;
}, STROKE);

// The draft's stroke on `key`, and whether the displayed Result draws it.
const strokeOf = (page, key) => page.evaluate(async ({ strokeKey, strokeColor, strokeWidth }) => {
  const { getFeatureElements } = await import('./js/services/feature-dom.js');
  const app = window.__GBDRAW_APP__;
  const feature = app.extractedFeatures.find((item) => item.stable_override_key === strokeKey);
  const content = String(app.currentResults()[app.selectedResultIndex]?.content || '');
  const svg = new DOMParser().parseFromString(content, 'image/svg+xml').documentElement;
  const elements = feature ? getFeatureElements(svg, feature.svg_id) : [];
  const override = app.featureStrokeOverrides[strokeKey];
  return {
    override: override ? { strokeColor: override.strokeColor, strokeWidth: override.strokeWidth } : null,
    drawn: elements.length > 0 && elements.every((element) => element.getAttribute('stroke') === strokeColor
      && element.getAttribute('stroke-width') === String(strokeWidth))
  };
}, { strokeKey: key, ...STROKE });

// Saves the Session and loads it into a fresh page; returns the loaded strokes.
const strokesAfterSessionRoundTrip = async (page, browser, testInfo, keys, name) => {
  const saved = testInfo.outputPath(`${name}.gbdraw`);
  await download(page, 'Save Session', saved, { title: '' });
  const context = await browser.newContext({ baseURL: new URL(page.url()).origin });
  try {
    const fresh = await context.newPage();
    await openFresh(fresh);
    await fresh.locator('input[accept*=".gbdraw"]').setInputFiles(saved);
    await fresh.waitForFunction(() => !window.__GBDRAW_APP__.sessionImportPending
      && window.__GBDRAW_APP__.results.length > 0, null, { timeout: 180_000 });
    await settle(fresh);
    return Object.fromEntries(await Promise.all(keys.map(async (key) => [key, (await strokeOf(fresh, key)).override])));
  } finally {
    await context.close();
  }
};

for (const [mode, otherMode] of [['circular', 'linear'], ['linear', 'circular']]) {
  test(`a ${mode} feature stroke survives a ${otherMode} Generate and a Session saved after it (OV-84)`,
    async ({ page, browser }, testInfo) => {
      test.setTimeout(360_000);
      await openFresh(page);
      if (mode === 'linear') await switchMode(page, 'linear');
      await loadStrokeInput(page, mode);
      await generateAndWaitForResult(page);
      const key = await strokeFirstCds(page);
      await settle(page);
      expect(await strokeOf(page, key)).toEqual({ override: STROKE, drawn: true });

      await switchMode(page, otherMode);
      await loadStrokeInput(page, otherMode);
      await generateAndWaitForResult(page);
      // The other mode draws the same file under its own record key, and its
      // drawing holds no stroke of the first mode.
      expect(await page.evaluate((strokeKey) => window.__GBDRAW_APP__.extractedFeatures
        .some((item) => item.stable_override_key === strokeKey), key)).toBe(false);
      expect(await strokeOf(page, key)).toEqual({ override: null, drawn: false });
      // A stroke of each mode: the Session keeps each in its drawing.
      const otherKey = await strokeFirstCds(page);
      await settle(page);
      expect(otherKey).not.toBe(key);
      const strokePath = testInfo.outputPath(`${mode}-stroke.gbdraw`);
      await download(page, 'Save Session', strokePath, { title: '' });
      const saved = await readSessionFile(strokePath);
      expect(savedDrawing(saved, mode).editorState.featureStrokes.overrides[key]).toMatchObject(STROKE);
      expect(savedDrawing(saved, otherMode).editorState.featureStrokes.overrides[otherKey]).toMatchObject(STROKE);
      expect(savedDrawing(saved, otherMode).editorState.featureStrokes.overrides[key]).toBeUndefined();
      expect(await strokesAfterSessionRoundTrip(page, browser, testInfo, [otherKey], `${mode}-stroke-loaded`))
        .toEqual({ [otherKey]: STROKE });

      await switchMode(page, mode);
      await generateAndWaitForResult(page);
      expect(await strokeOf(page, key)).toEqual({ override: STROKE, drawn: true });
      expect(await strokeOf(page, otherKey)).toEqual({ override: null, drawn: false });
    });
}

// OV-4495: the stroke None of the feature popup, given to every feature of the
// Legend row, stays None after Save Session and Load Session, and Load asks
// nothing (it listed each stroke as a value that cannot be used and drew the
// stroke again).
test('a linear stroke set to None for a Legend row stays None after Save and Load, with no Load question (OV-4495)',
  async ({ page, browser }, testInfo) => {
    test.setTimeout(360_000);
    await openFresh(page);
    await switchMode(page, 'linear');
    await loadStrokeInput(page, 'linear');
    await generateAndWaitForResult(page);
    await evaluateWithRetainedPromise(page, async () => {
      const app = window.__GBDRAW_APP__;
      await app.openFeatureEditorFromList(app.extractedFeatures.find((item) => item.type === 'CDS'), null);
      await window.Vue.nextTick();
      if (await app.setClickedFeatureStrokeColorValue('none') !== true
        && !(app.featureStyleScopeDialog.show && await app.handleFeatureStyleScopeChoice('caption') === true)) {
        throw new Error('stroke None not applied');
      }
      app.clickedFeature = null;
    });
    await settle(page);
    const drawnStrokes = (target) => target.evaluate(() => {
      const app = window.__GBDRAW_APP__;
      return Object.fromEntries(Object.entries(app.featureStrokeOverrides).map(([key, { strokeColor }]) => {
        const feature = app.extractedFeatures.find((item) => item.stable_override_key === key);
        const shown = feature ? [...document.querySelectorAll(`[data-gbdraw-feature-id="${feature.svg_id}"]`)] : [];
        return [key, { strokeColor, drawn: [...new Set(shown.map((element) => element.getAttribute('stroke')))] }];
      }));
    });
    const before = await drawnStrokes(page);
    expect(Object.keys(before).length).toBeGreaterThan(1);
    expect(Object.values(before).every(({ strokeColor, drawn }) => strokeColor === 'none' && drawn.includes('none'))).toBe(true);

    const saved = testInfo.outputPath('stroke-none.gbdraw');
    await download(page, 'Save Session', saved, { title: '' });
    const context = await browser.newContext({ baseURL: new URL(page.url()).origin });
    try {
      const fresh = await context.newPage();
      await openFresh(fresh);
      await fresh.locator('input[accept*=".gbdraw"]').setInputFiles(saved);
      await fresh.waitForFunction(() => window.__GBDRAW_APP__.choicePrompt.show
        || (!window.__GBDRAW_APP__.sessionImportPending && window.__GBDRAW_APP__.results.length > 0), null, { timeout: 180_000 });
      expect(await fresh.evaluate(() => (window.__GBDRAW_APP__.choicePrompt.show
        ? [...window.__GBDRAW_APP__.choicePrompt.items] : []))).toEqual([]);
      await settle(fresh);
      expect(await drawnStrokes(fresh)).toEqual(before);
    } finally {
      await context.close();
    }
  });

// OV-84 (Owner-delegated 2026-10-07): a source replacement retires the stroke
// of a feature the new file does not have, as it does the feature's label
// edits; Generate and Save Session do not fail, and the stroke does not return
// with the old file.
test('a feature stroke on a replaced Circular file is retired without failing Generate or Save Session (OV-84)',
  async ({ page, browser }, testInfo) => {
    test.setTimeout(360_000);
    await openFresh(page);
    await loadStrokeInput(page, 'circular');
    await generateAndWaitForResult(page);
    const key = await strokeFirstCds(page);
    await settle(page);

    await loadStrokeInput(page, 'circular', LAMBDA);
    await generateAndWaitForResult(page);
    expect(await strokeOf(page, key)).toEqual({ override: null, drawn: false });
    expect(await page.evaluate(() => window.__GBDRAW_APP__.currentResults()[0].content.includes('stroke="#ff0000"'))).toBe(false);
    expect(await strokesAfterSessionRoundTrip(page, browser, testInfo, [key], 'replaced-stroke'))
      .toEqual({ [key]: null });

    await loadStrokeInput(page, 'circular');
    await generateAndWaitForResult(page);
    expect(await strokeOf(page, key)).toEqual({ override: null, drawn: false });
  });
