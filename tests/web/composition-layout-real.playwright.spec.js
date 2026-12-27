const { test, expect } = require('@playwright/test');
const { readFileSync } = require('node:fs');
const { join, resolve } = require('node:path');
const { readSessionFile } = require('./helpers/session-file.cjs');
const { evaluateWithRetainedPromise, openApp, expectSessionLoadedWithoutWarnings } = require('./helpers/app-lifecycle.cjs');
const { loadEditorLegendRows } = require('./helpers/mode-transition.cjs');
const { shownSavedDrawing } = require('./helpers/saved-session.cjs');
const { showDrawing } = require('./helpers/drawing-bar.cjs');
const { settle } = require('./helpers/audit-browser.cjs');

const repoRoot = resolve(process.env.GBDRAW_REPO || process.cwd());
const genbankPath = join(repoRoot, 'tests', 'test_inputs', 'HmmtDNA.gbk');
const renamedLegendCaption = [
  'WP5 renamed browser composition legend entry with deliberately wide text',
  'that forces the live legend to be measured and reflowed'
].join(' ');
// The key of the editor row the test adds; renamed, the row keeps its key
// (D-25) and draws `renamedLegendCaption`.
const addedLegendKey = 'WP5 legend entry';
// A generated row deleted after the drags: another measured reflow that keeps
// the manual composition deltas.
const postDragDeletedCaption = 'rRNA';
const legendColor = '#336699';

const blockExternalHttpRequests = async (page, baseURL) => {
  const appOrigin = new URL(baseURL).origin;
  const externalRequests = [];
  await page.context().route(/^https?:\/\//, async (route) => {
    const url = route.request().url();
    if (new URL(url).origin !== appOrigin) {
      externalRequests.push(url);
      await route.abort('blockedbyclient');
      return;
    }
    await route.continue();
  });
  return externalRequests;
};

const renderRealDiagram = async (
  page,
  mode,
  genbankText,
  { legendSide = 'right' } = {}
) => {
  await showDrawing(page, { kind: mode });
  const outcome = await evaluateWithRetainedPromise(page, async ({ diagramMode, source, requestedLegendSide }) => {
    const bound = (await import('./js/services/drawing/inputs.js')).registerInputFileTree.bind(null, (await import('./js/state.js')).state.inputFiles);
    const app = window.__GBDRAW_APP__;
    await window.Vue.nextTick();
    app.form.prefix = `wp5-real-${diagramMode}`;
    app.form.plot_title = `WP5 real ${diagramMode} composition`;
    app.form.multi_record_canvas = false;
    app.form.legend = requestedLegendSide;
    app.form.labels_mode = 'none';
    app.form.show_labels_linear = 'none';
    app.form.suppress_gc = true;
    app.form.suppress_skew = true;
    app.form.show_gc = false;
    app.form.show_skew = false;
    app.form.show_depth = false;
    app.adv.plot_title_position = 'top';
    app.sessionTitle = `WP5 real ${diagramMode} composition`;

    const input = new File([source], `wp5-${diagramMode}-HmmtDNA.gbk`, {
      type: 'text/plain',
      lastModified: diagramMode === 'circular' ? 51 : 52
    });
    if (diagramMode === 'circular') {
      app.setCircularInputType('gb');
      await (async (file) => { const inputs = await import('./js/services/drawing/inputs.js'); const { state: cardState } = await import('./js/state.js'); const slice = cardState.activeDrawing().slices.inputs; const card = cardState.activeDrawing().circularSources[0] ?? inputs.createCircularSource(); if (!cardState.activeDrawing().circularSources.includes(card)) inputs.addCircularSource(slice, card); inputs.bindCircularSourceFile(cardState.inputFiles, slice, card.uid, 'gb', file); })(input);
      app.setCircularTrackSlotsEnabled(false);
    } else {
      app.setLinearInputType('gb');
      app.setLinearSeqPrimaryFile(0, 'gb', input);
      await app.setLinearComparisonGlobalAction('none');
      app.setLinearTrackSlotsEnabled(false);
    }
    await window.Vue.nextTick();
    const result = await app.runAnalysis();
    return {
      result,
      errorSummary: String(app.errorLog?.summary || ''),
      errorDetails: Array.isArray(app.errorLog?.details)
        ? app.errorLog.details.map((detail) => String(detail))
        : [],
      resultCount: app.results?.length || 0
    };
  }, { diagramMode: mode, source: genbankText, requestedLegendSide: legendSide });

  expect(outcome, JSON.stringify(outcome, null, 2)).toEqual({
    result: { status: 'ok' },
    errorSummary: '',
    errorDetails: [],
    resultCount: 1
  });
  await page.waitForFunction((expectedLegendSide) => {
    const svg = document.querySelector(
      'svg[data-gbdraw-composition-schema="1"][data-gbdraw-composition]'
    );
    if (!svg) return false;
    const metadata = JSON.parse(svg.getAttribute('data-gbdraw-composition'));
    const hasExpectedLegend = expectedLegendSide === 'none'
      ? metadata?.legend === null &&
        metadata?.legendReflow === null &&
        !svg.querySelector('[data-gbdraw-composition-role="legend"]')
      : metadata?.legend &&
        metadata?.legendReflow &&
        svg.querySelector('[data-gbdraw-composition-role="legend"]');
    return Boolean(
      metadata?.legendSide === expectedLegendSide &&
      metadata?.primary &&
      metadata?.title &&
      hasExpectedLegend &&
      svg.querySelector('[data-gbdraw-composition-role="primary"]') &&
      svg.querySelector('[data-gbdraw-composition-role="title"]')
    );
  }, legendSide, { timeout: 120000 });
};

const inspectLiveComposition = async (page, key = addedLegendKey) => (
  page.evaluate(async (expectedKey) => {
    const app = window.__GBDRAW_APP__;
    const composition = await import('./js/app/legend-layout/composition-actions.js');
    const svg = app.svgContainer?.querySelector?.('svg') || document.querySelector(
      'svg[data-gbdraw-composition-schema="1"]'
    );
    if (!svg) return { error: 'The live composition SVG is unavailable.' };

    const binding = composition.bindCompositionMetadata(svg);
    const deltas = composition.compositionUserDeltas(svg);
    // Zero shift: the Legend's recorded local bounds are the bounds the Legend
    // layout owner gives its rows (Python's layout), not its painted box.
    const { createLegendLayoutActions } = await import('./js/app/legend/layout-actions.js');
    const legendLayout = createLegendLayoutActions({ readRegisteredFontFaces: () => [] });
    await legendLayout.prepareLegendLayout();
    const laidOut = svg.getElementById('legend')
      ? legendLayout.layOutLegend(new DOMParser().parseFromString(
        new XMLSerializer().serializeToString(svg), 'image/svg+xml'
      ).documentElement)
      : null;
    const layoutLegendBounds = laidOut && {
      x: laidOut.minX, y: laidOut.minY, width: laidOut.maxX - laidOut.minX, height: laidOut.maxY - laidOut.minY
    };
    const transformPoint = (matrix, x, y) => ({
      x: matrix.a * x + matrix.c * y + matrix.e,
      y: matrix.b * x + matrix.d * y + matrix.f
    });
    const boundsInRootSvg = (target) => {
      const bounds = target.getBBox();
      const matrix = target.getCTM();
      if (!matrix || !['a', 'b', 'c', 'd', 'e', 'f'].every(
        (key) => Number.isFinite(matrix[key])
      )) {
        throw new Error('A composition target has no finite root-SVG transform matrix.');
      }
      const corners = [
        transformPoint(matrix, bounds.x, bounds.y),
        transformPoint(matrix, bounds.x + bounds.width, bounds.y),
        transformPoint(matrix, bounds.x, bounds.y + bounds.height),
        transformPoint(matrix, bounds.x + bounds.width, bounds.y + bounds.height)
      ];
      const x = Math.min(...corners.map((point) => point.x));
      const y = Math.min(...corners.map((point) => point.y));
      const right = Math.max(...corners.map((point) => point.x));
      const bottom = Math.max(...corners.map((point) => point.y));
      return { x, y, width: right - x, height: bottom - y };
    };
    const translated = (bounds, dx, dy) => bounds && ({
      x: bounds.x + dx,
      y: bounds.y + dy,
      width: bounds.width,
      height: bounds.height
    });
    const union = (boundsList) => {
      const present = boundsList.filter(Boolean);
      if (!present.length) return null;
      const x = Math.min(...present.map((bounds) => bounds.x));
      const y = Math.min(...present.map((bounds) => bounds.y));
      const right = Math.max(...present.map((bounds) => bounds.x + bounds.width));
      const bottom = Math.max(...present.map((bounds) => bounds.y + bounds.height));
      return { x, y, width: right - x, height: bottom - y };
    };
    const primaryTargetBounds = binding.primary.targets.map(boundsInRootSvg);
    const actualBounds = {
      primary: union(primaryTargetBounds),
      legend: binding.legend.targets[0]
        ? boundsInRootSvg(binding.legend.targets[0])
        : null,
      title: binding.title.targets[0]
        ? boundsInRootSvg(binding.title.targets[0])
        : null
    };
    const automaticBounds = {
      primary: union(primaryTargetBounds.map((bounds, index) => translated(
        bounds,
        -(deltas.primary[index]?.[0] || 0),
        -(deltas.primary[index]?.[1] || 0)
      ))),
      legend: actualBounds.legend && translated(
        actualBounds.legend,
        -(deltas.legend?.[0] || 0),
        -(deltas.legend?.[1] || 0)
      ),
      title: actualBounds.title && translated(
        actualBounds.title,
        -(deltas.title?.[0] || 0),
        -(deltas.title?.[1] || 0)
      )
    };
    const localBounds = {
      legend: actualBounds.legend && translated(
        actualBounds.legend,
        -(binding.metadata.legend.automaticTranslation[0] + (deltas.legend?.[0] || 0)),
        -(binding.metadata.legend.automaticTranslation[1] + (deltas.legend?.[1] || 0))
      ),
      title: actualBounds.title && translated(
        actualBounds.title,
        -(binding.metadata.title.automaticTranslation[0] + (deltas.title?.[0] || 0)),
        -(binding.metadata.title.automaticTranslation[1] + (deltas.title?.[1] || 0))
      )
    };
    const boundsError = (actual, expected) => {
      if (!actual || !expected) return actual === expected ? 0 : Number.POSITIVE_INFINITY;
      return Math.max(...['x', 'y', 'width', 'height'].map(
        (key) => Math.abs(actual[key] - expected[key])
      ));
    };
    const containmentError = (inner, outer) => {
      if (!inner || !outer) return inner === outer ? 0 : Number.POSITIVE_INFINITY;
      return Math.max(
        0,
        outer.x - inner.x,
        outer.y - inner.y,
        inner.x + inner.width - (outer.x + outer.width),
        inner.y + inner.height - (outer.y + outer.height)
      );
    };
    const dockGap = (() => {
      const primary = automaticBounds.primary;
      const legend = automaticBounds.legend;
      if (!primary || !legend) return null;
      if (binding.metadata.legendSide === 'left') {
        return primary.x - (legend.x + legend.width);
      }
      if (binding.metadata.legendSide === 'right') {
        return legend.x - (primary.x + primary.width);
      }
      if (binding.metadata.legendSide === 'top') {
        return primary.y - (legend.y + legend.height);
      }
      if (binding.metadata.legendSide === 'bottom') {
        return legend.y - (primary.y + primary.height);
      }
      return null;
    })();
    const resultText = String(app.currentResults()[app.selectedResultIndex]?.content || '');
    const resultDocument = new DOMParser().parseFromString(resultText, 'image/svg+xml');
    const resultSvg = resultDocument.documentElement;
    const resultDeltas = resultDocument.querySelector('parsererror')
      ? null
      : composition.compositionUserDeltas(resultSvg);
    const legendTarget = binding.legend.targets[0] || null;
    const entry = Array.from(
      legendTarget?.querySelectorAll('g[data-legend-key]') || []
    ).find((group) => group.getAttribute('data-legend-key') === expectedKey) || null;
    const entryText = entry?.querySelector('text') || null;
    const entryFill = Array.from(entry?.querySelectorAll('path[fill]') || [])
      .map((path) => String(path.getAttribute('fill') || '').toLowerCase())
      .find((fill) => fill && fill !== 'none' && !fill.startsWith('url(')) || '';
    const viewBox = String(svg.getAttribute('viewBox') || '').trim().split(/\s+/).map(Number);
    const paintedBounds = union(Object.values(actualBounds));
    const viewBoxContainmentError = paintedBounds && viewBox.length === 4
      ? Math.max(
          0,
          viewBox[0] - paintedBounds.x,
          viewBox[1] - paintedBounds.y,
          paintedBounds.x + paintedBounds.width - (viewBox[0] + viewBox[2]),
          paintedBounds.y + paintedBounds.height - (viewBox[1] + viewBox[3])
        )
      : Number.POSITIVE_INFINITY;
    const eventAttributes = [svg, ...svg.querySelectorAll('*')].flatMap((element) => (
      element.getAttributeNames().filter((name) => /^on/i.test(name))
    ));
    return {
      error: '',
      schema: svg.getAttribute(composition.COMPOSITION_SCHEMA_ATTRIBUTE),
      metadata: binding.metadata,
      deltas,
      resultDeltas,
      resultSchema: resultSvg.getAttribute(composition.COMPOSITION_SCHEMA_ATTRIBUTE),
      actualBounds,
      automaticBounds,
      dockGap,
      legendBox: actualBounds.legend,
      metadataBoundsErrors: {
        primary: boundsError(automaticBounds.primary, binding.metadata.primary.finalBounds),
        legend: boundsError(localBounds.legend, binding.metadata.legend?.localBounds || null),
        legendLayout: boundsError(layoutLegendBounds, binding.metadata.legend?.localBounds || null),
        title: boundsError(localBounds.title, binding.metadata.title?.localBounds || null)
      },
      primaryMetadataContainmentError: containmentError(
        automaticBounds.primary,
        binding.metadata.primary.finalBounds
      ),
      entry: entry
        ? {
            caption: entry.getAttribute('data-legend-key'),
            fill: entryFill,
            text: entryText?.textContent || '',
            textWidth: entryText?.getBBox?.().width || 0
          }
        : null,
      roleCounts: {
        primary: binding.primary.targets.length,
        legend: binding.legend.targets.length,
        title: binding.title.targets.length
      },
      viewBox,
      viewBoxContainmentError,
      safePreview: !svg.querySelector('script') && eventAttributes.length === 0
    };
  }, key)
);

const deletePostDragLegendEntry = async (page) => {
  await evaluateWithRetainedPromise(page, async (caption) => {
    const app = window.__GBDRAW_APP__;
    await app.deleteLegendEntry(app.legendEntries.findIndex((entry) => entry.caption === caption));
  }, postDragDeletedCaption);
  await page.waitForFunction((caption) => {
    const app = window.__GBDRAW_APP__;
    const svg = document.querySelector('svg[data-gbdraw-composition-schema="1"]');
    return !app.legendEntries.some((entry) => entry.caption === caption) &&
      Array.from(svg?.querySelectorAll('g[data-legend-key]') || [])
        .filter((entry) => entry.getAttribute('data-legend-key') === caption)
        .every((entry) => entry.getAttribute('display') === 'none');
  }, postDragDeletedCaption, { timeout: 180000 });
};

const loadAndRenameLegendEntry = async (page) => {
  const addedCaption = addedLegendKey;
  // An editor row from a Session (R15-2 retired Add legend item).
  await loadEditorLegendRows(page, [[addedCaption, legendColor]]);
  await page.waitForFunction((caption) => (
    window.__GBDRAW_APP__.legendEntries.some((entry) => entry.caption === caption) &&
    Array.from(document.querySelectorAll('g[data-legend-key]'))
      .some((entry) => entry.getAttribute('data-legend-key') === caption)
  ), addedCaption, { timeout: 180000 });
  const added = await inspectLiveComposition(page, addedCaption);

  const addedIndex = await page.evaluate((caption) => (
    window.__GBDRAW_APP__.legendEntries.findIndex((entry) => entry.caption === caption)
  ), addedCaption);
  expect(addedIndex).toBeGreaterThanOrEqual(0);
  await page.evaluate(async ({ index, caption }) => {
    await window.__GBDRAW_APP__.renameLegendEntry(index, caption);
  }, { index: addedIndex, caption: renamedLegendCaption });
  await page.waitForFunction(({ key, caption }) => (
    window.__GBDRAW_APP__.legendEntries.some((entry) => entry.caption === caption) &&
    Array.from(document.querySelectorAll('g[data-legend-key]'))
      .some((entry) => entry.getAttribute('data-legend-key') === key && entry.querySelector('text')?.textContent === caption)
  ), { key: addedCaption, caption: renamedLegendCaption }, { timeout: 180000 });
  const renamed = await inspectLiveComposition(page);

  expect(added.entry).toMatchObject({
    caption: addedCaption,
    fill: legendColor,
    text: addedCaption
  });
  expect(renamed.entry).toMatchObject({
    caption: addedLegendKey,
    fill: legendColor,
    text: renamedLegendCaption
  });
  expect(renamed.entry.textWidth).toBeGreaterThan(added.entry.textWidth);
  expect(
    renamed.legendBox.width !== added.legendBox.width ||
    renamed.legendBox.height !== added.legendBox.height
  ).toBe(true);
  expect(renamed.metadataBoundsErrors.legendLayout).toBeLessThan(1e-9);
  expect(renamed.metadata.legend.localBounds).not.toEqual(added.metadata.legend.localBounds);
  return { added, renamed };
};

const dragCompositionRole = async (page, role, dx, dy) => {
  await page.evaluate(async ({ targetRole, deltaX, deltaY }) => {
    const app = window.__GBDRAW_APP__;
    app.layoutRepositionMode = true;
    await window.Vue.nextTick();
    const svg = app.svgContainer.querySelector('svg');
    const candidates = Array.from(
      svg.querySelectorAll(`[data-gbdraw-composition-role="${targetRole}"]`)
    );
    const target = targetRole === 'primary'
      ? candidates.find((element) => element.id !== 'length_bar') || candidates[0]
      : candidates[0];
    if (!target) throw new Error(`No ${targetRole} composition drag target was found.`);

    const bounds = target.getBoundingClientRect();
    const startX = Number.isFinite(bounds.left) ? bounds.left + Math.min(bounds.width / 2, 8) : 100;
    const startY = Number.isFinite(bounds.top) ? bounds.top + Math.min(bounds.height / 2, 8) : 100;
    const event = (type, x, y, buttons) => new MouseEvent(type, {
      bubbles: true,
      cancelable: true,
      clientX: x,
      clientY: y,
      buttons,
      view: window
    });

    target.dispatchEvent(event('mousedown', startX, startY, 1));
    await new Promise((resolveFrame) => requestAnimationFrame(resolveFrame));
    const moveTarget = targetRole === 'legend' ? svg : document;
    moveTarget.dispatchEvent(event('mousemove', startX + deltaX, startY + deltaY, 1));
    await new Promise((resolveFrame) => requestAnimationFrame(resolveFrame));
    moveTarget.dispatchEvent(event('mouseup', startX + deltaX, startY + deltaY, 0));
    await new Promise((resolveWait) => setTimeout(resolveWait, 100));
  }, { targetRole: role, deltaX: dx, deltaY: dy });

  const expectedLabel = role === 'primary' ? 'Move diagram' : `Move ${role === 'title' ? 'plot title' : role}`;
  await expect.poll(
    () => page.evaluate(() => window.__GBDRAW_HISTORY__?.timeline().undo[0]?.label || ''),
    { timeout: 30000 }
  ).toBe(expectedLabel);
};

const saveSession = async (page) => {
  const downloadPromise = page.waitForEvent('download', { timeout: 120000 });
  const outcome = await evaluateWithRetainedPromise(page, async () => ({
    result: await window.__GBDRAW_APP__.saveSessionWithTitle(),
    errorLog: window.__GBDRAW_APP__.errorLog
  }));
  expect(outcome, JSON.stringify(outcome, null, 2)).toMatchObject({
    result: { status: 'saved' },
    errorLog: null
  });
  const download = await downloadPromise;
  const path = await download.path();
  expect(path).toBeTruthy();
  const buffer = readFileSync(path);
  const session = await readSessionFile(path);
  return {
    file: {
      name: download.suggestedFilename(),
      mimeType: 'application/gzip',
      buffer
    },
    session
  };
};

const reloadSession = async (page, file, mode, legendSide) => {
  await page.reload({ waitUntil: 'domcontentloaded' });
  await page.waitForFunction(() => window.__GBDRAW_APP__);
  await page.evaluate(() => {
    const history = window.__GBDRAW_HISTORY__;
    if (!history?.initializeIntentBaseline) {
      throw new Error('The session-import history boundary is unavailable.');
    }
    const originalInitializeIntentBaseline = history.initializeIntentBaseline;
    window.__GBDRAW_SESSION_IMPORT_COMPLETE__ = null;
    history.initializeIntentBaseline = async (label, ...args) => {
      try {
        const result = await originalInitializeIntentBaseline(label, ...args);
        if (label === 'Loaded session') {
          history.initializeIntentBaseline = originalInitializeIntentBaseline;
          window.__GBDRAW_SESSION_IMPORT_COMPLETE__ = { status: 'ok', label };
        }
        return result;
      } catch (error) {
        history.initializeIntentBaseline = originalInitializeIntentBaseline;
        window.__GBDRAW_SESSION_IMPORT_COMPLETE__ = {
          status: 'error',
          message: String(error?.message || error)
        };
        throw error;
      }
    };
  });
  const sessionInput = page.locator(
    'input[type="file"][accept*=".gbdraw"]'
  );
  await expect(sessionInput).toHaveCount(1);
  await sessionInput.setInputFiles(file);
  await expectSessionLoadedWithoutWarnings(page, { timeout: 180000 });
  await page.waitForFunction(
    () => window.__GBDRAW_SESSION_IMPORT_COMPLETE__ !== null,
    null,
    { timeout: 180000 }
  );
  const importCompletion = await page.evaluate(() => window.__GBDRAW_SESSION_IMPORT_COMPLETE__);
  expect(importCompletion).toEqual({ status: 'ok', label: 'Loaded session' });
  await page.waitForFunction(({ expectedMode, expectedLegendSide, key, caption }) => {
    const app = window.__GBDRAW_APP__;
    const svg = document.querySelector('svg[data-gbdraw-composition-schema="1"]');
    if (!svg) return false;
    const liveMetadata = JSON.parse(svg.getAttribute('data-gbdraw-composition'));
    const resultText = String(app?.currentResults()[app.selectedResultIndex]?.content || '');
    const resultDocument = new DOMParser().parseFromString(resultText, 'image/svg+xml');
    const resultSvg = resultDocument.documentElement;
    const resultMetadata = resultDocument.querySelector('parsererror')
      ? null
      : JSON.parse(resultSvg.getAttribute('data-gbdraw-composition'));
    return Boolean(
      app?.mode === expectedMode &&
      app?.results?.length === 1 &&
      app.form.legend === expectedLegendSide &&
      liveMetadata.legendSide === expectedLegendSide &&
      resultMetadata?.legendSide === expectedLegendSide &&
      Array.from(document.querySelectorAll('g[data-legend-key]'))
        .some((entry) => entry.getAttribute('data-legend-key') === key && entry.querySelector('text')?.textContent === caption)
    );
  }, {
    expectedMode: mode,
    expectedLegendSide: legendSide,
    key: addedLegendKey,
    caption: renamedLegendCaption
  }, { timeout: 180000 });
};

const downloadPlainSvg = async (page) => {
  const downloadPromise = page.waitForEvent('download', { timeout: 120000 });
  await page.evaluate(() => window.__GBDRAW_APP__.downloadSVG());
  const download = await downloadPromise;
  expect(download.suggestedFilename()).toMatch(/\.svg$/i);
  const path = await download.path();
  expect(path).toBeTruthy();
  return readFileSync(path, 'utf8');
};

const inspectExportedComposition = async (page, svgText) => (
  page.evaluate(async ({ source, key }) => {
    const composition = await import('./js/app/legend-layout/composition-actions.js');
    const documentNode = new DOMParser().parseFromString(source, 'image/svg+xml');
    const svg = documentNode.documentElement;
    if (documentNode.querySelector('parsererror')) return { error: 'Exported SVG parse error.' };
    const binding = composition.bindCompositionMetadata(svg);
    const entry = Array.from(svg.querySelectorAll('g[data-legend-key]'))
      .find((group) => group.getAttribute('data-legend-key') === key) || null;
    const fill = Array.from(entry?.querySelectorAll('path[fill]') || [])
      .map((path) => String(path.getAttribute('fill') || '').toLowerCase())
      .find((value) => value && value !== 'none' && !value.startsWith('url(')) || '';
    const eventAttributeCount = [svg, ...svg.querySelectorAll('*')]
      .flatMap((element) => element.getAttributeNames())
      .filter((name) => /^on/i.test(name)).length;
    return {
      error: '',
      schema: svg.getAttribute(composition.COMPOSITION_SCHEMA_ATTRIBUTE),
      metadata: binding.metadata,
      deltas: composition.compositionUserDeltas(svg),
      entry: entry ? { caption: entry.getAttribute('data-legend-key'), text: entry.querySelector('text')?.textContent || '', fill } : null,
      hasScript: Boolean(svg.querySelector('script')),
      eventAttributeCount,
      viewBox: String(svg.getAttribute('viewBox') || '').trim().split(/\s+/).map(Number)
    };
  }, { source: svgText, key: addedLegendKey })
);

const expectValidComposition = (
  snapshot,
  { legendSide = 'bottom', hasLegend = legendSide !== 'none' } = {}
) => {
  expect(snapshot.error || '').toBe('');
  expect(snapshot.schema).toBe('1');
  expect(snapshot.resultSchema).toBe('1');
  expect(snapshot.metadata).toMatchObject({
    legendSide,
    titleSide: 'top',
    spacing: {
      dockGapPx: expect.any(Number),
      edgePaddingPx: expect.any(Number),
      overlayClearancePx: expect.any(Number),
      stackGapPx: expect.any(Number),
      titleGapPx: expect.any(Number)
    }
  });
  if (hasLegend) {
    expect(snapshot.metadata.legend).toEqual(expect.any(Object));
    // Python's Legend layout inputs survive every edit, History step, Session
    // round trip, and export below.
    expect(snapshot.metadata.legendReflow).toMatchObject({
      colorRectSize: expect.any(Number),
      fontFile: 'LiberationSans-Regular',
      fontSize: expect.any(Number),
      lineHeight: expect.any(Number),
      primaryLocalBounds: {
        minX: expect.any(Number),
        minY: expect.any(Number),
        maxX: expect.any(Number),
        maxY: expect.any(Number)
      },
      textXOffset: expect.any(Number),
      wrapWidth: expect.any(Number)
    });
    expect(snapshot.roleCounts.legend).toBe(1);
    if (['left', 'right', 'top', 'bottom'].includes(legendSide)) {
      expect(snapshot.dockGap).toBeGreaterThanOrEqual(snapshot.metadata.spacing.dockGapPx);
    }
  } else {
    expect(snapshot.metadata.legend).toBeNull();
    expect(snapshot.metadata.legendReflow).toBeNull();
    expect(snapshot.roleCounts.legend).toBe(0);
    expect(snapshot.dockGap).toBeNull();
    expect(snapshot.metadataBoundsErrors.legend).toBe(0);
  }
  expect(snapshot.roleCounts.primary).toBeGreaterThan(0);
  expect(snapshot.roleCounts.title).toBe(1);
  expect(snapshot.actualBounds.primary.width).toBeGreaterThan(0);
  expect(snapshot.actualBounds.primary.height).toBeGreaterThan(0);
  expect(snapshot.primaryMetadataContainmentError).toBeLessThan(1);
  expect(snapshot.viewBox).toHaveLength(4);
  expect(snapshot.viewBox.every(Number.isFinite)).toBe(true);
  expect(snapshot.viewBox[2]).toBeGreaterThan(0);
  expect(snapshot.viewBox[3]).toBeGreaterThan(0);
  expect(snapshot.viewBoxContainmentError).toBeLessThan(1);
  expect(snapshot.safePreview).toBe(true);
};

const expectDeltasClose = (actual, expected) => {
  expect(actual.primary).toHaveLength(expected.primary.length);
  actual.primary.forEach((vector, index) => {
    expect(vector[0]).toBeCloseTo(expected.primary[index][0], 5);
    expect(vector[1]).toBeCloseTo(expected.primary[index][1], 5);
  });
  for (const role of ['legend', 'title']) {
    if (expected[role] === null) {
      expect(actual[role]).toBeNull();
      continue;
    }
    expect(actual[role]).toHaveLength(2);
    expect(actual[role][0]).toBeCloseTo(expected[role][0], 5);
    expect(actual[role][1]).toBeCloseTo(expected[role][1], 5);
  }
};

const expectZeroDeltas = (deltas) => {
  expect(deltas.primary.length).toBeGreaterThan(0);
  deltas.primary.forEach((vector) => {
    expect(vector[0]).toBeCloseTo(0, 8);
    expect(vector[1]).toBeCloseTo(0, 8);
  });
  for (const role of ['legend', 'title']) {
    if (deltas[role] === null) continue;
    expect(deltas[role][0]).toBeCloseTo(0, 8);
    expect(deltas[role][1]).toBeCloseTo(0, 8);
  }
};

const expectRenamedEntry = (snapshot) => {
  expect(snapshot.entry).toMatchObject({
    caption: addedLegendKey,
    fill: legendColor,
    text: renamedLegendCaption
  });
};

for (const mode of ['circular', 'linear']) {
  test(`${mode} real render preserves composition edits through history, session, reset, and plain SVG export`, async ({ page, baseURL }) => {
    test.setTimeout(600000);
    const externalRequests = await blockExternalHttpRequests(page, baseURL);
    const genbankText = readFileSync(genbankPath, 'utf8');

    await openApp(page);
    // A legend side applies on Generate in both modes (D-30, PD-OI-084).
    const initialLegendSide = 'bottom';
    await renderRealDiagram(page, mode, genbankText, { legendSide: initialLegendSide });
    const fresh = await inspectLiveComposition(page, '');
    expectValidComposition(fresh, { legendSide: initialLegendSide });
    expectZeroDeltas(fresh.deltas);
    const baselineDeltas = fresh.deltas;

    const { renamed } = await loadAndRenameLegendEntry(page);
    expectValidComposition(renamed);

    await dragCompositionRole(page, 'legend', 8, -7);
    await dragCompositionRole(page, 'primary', 6, 5);
    const beforeTitleDrag = await inspectLiveComposition(page);
    await dragCompositionRole(page, 'title', 5, 6);
    const moved = await inspectLiveComposition(page);
    expectValidComposition(moved);
    expectRenamedEntry(moved);
    expect(moved.deltas.legend.some((value) => Math.abs(value) > 0.1)).toBe(true);
    expect(moved.deltas.primary.every(
      (vector) => vector.some((value) => Math.abs(value) > 0.1)
    )).toBe(true);
    expect(moved.deltas.title.some((value) => Math.abs(value) > 0.1)).toBe(true);

    await page.evaluate(async () => window.__GBDRAW_APP__.undoHistory());
    await expect.poll(
      async () => {
        const title = (await inspectLiveComposition(page)).deltas.title;
        return Math.max(...title.map((value, index) => (
          Math.abs(value - beforeTitleDrag.deltas.title[index])
        )));
      },
      { timeout: 30000 }
    ).toBeLessThan(1e-6);
    const undone = await inspectLiveComposition(page);
    expectValidComposition(undone);
    expectDeltasClose(undone.deltas, beforeTitleDrag.deltas);
    expectRenamedEntry(undone);

    await page.evaluate(async () => window.__GBDRAW_APP__.redoHistory());
    await expect.poll(
      async () => {
        const title = (await inspectLiveComposition(page)).deltas.title;
        return Math.max(...title.map((value, index) => (
          Math.abs(value - moved.deltas.title[index])
        )));
      },
      { timeout: 30000 }
    ).toBeLessThan(1e-6);
    const redone = await inspectLiveComposition(page);
    expectValidComposition(redone);
    expectDeltasClose(redone.deltas, moved.deltas);
    expectRenamedEntry(redone);

    await deletePostDragLegendEntry(page);
    const reflowedAfterDrag = await inspectLiveComposition(page);
    expectValidComposition(reflowedAfterDrag);
    expectDeltasClose(reflowedAfterDrag.deltas, moved.deltas);
    expectRenamedEntry(reflowedAfterDrag);
    expect(reflowedAfterDrag.metadataBoundsErrors.legendLayout).toBeLessThan(1e-9);

    const saved = await saveSession(page);
    expect(saved.session.format).toBe('gbdraw-session');
    const shown = shownSavedDrawing(saved.session);
    expect(shown.renderRequest.diagramOptions.output.legend).toBe(initialLegendSide);
    expect(shown.ui.generatedLegendPosition).toBe('bottom');
    expect(shown.results).toHaveLength(1);
    expect(shown.results[0].content).toContain('data-gbdraw-composition-schema="1"');
    expect(shown.results[0].content).toContain(renamedLegendCaption);
    const savedComposition = await inspectExportedComposition(
      page,
      shown.results[0].content
    );
    expect(savedComposition.error || '').toBe('');
    expect(savedComposition.metadata.legendSide).toBe('bottom');
    expectDeltasClose(savedComposition.deltas, moved.deltas);

    await reloadSession(page, saved.file, mode, 'bottom');
    const loaded = await inspectLiveComposition(page);
    expectValidComposition(loaded);
    expectDeltasClose(loaded.deltas, moved.deltas);
    expectRenamedEntry(loaded);

    const exportedText = await downloadPlainSvg(page);
    const exported = await inspectExportedComposition(page, exportedText);
    expect(exported.error || '').toBe('');
    expect(exported).toMatchObject({
      schema: '1',
      entry: { caption: addedLegendKey, text: renamedLegendCaption, fill: legendColor },
      hasScript: false,
      eventAttributeCount: 0
    });
    expect(exported.viewBox).toEqual(loaded.viewBox);
    expect(exported.metadata).toEqual(loaded.metadata);
    expectDeltasClose(exported.deltas, moved.deltas);

    await page.evaluate(async () => {
      window.__GBDRAW_APP__.resetLayout();
      await window.Vue.nextTick();
    });
    const reset = await inspectLiveComposition(page);
    expectValidComposition(reset);
    expectDeltasClose(reset.deltas, baselineDeltas);
    expectRenamedEntry(reset);

    expect(externalRequests).toEqual([]);
  });
}

test('real Circular render without a legend serializes diagram/title drags and Reset', async ({ page, baseURL }) => {
  test.setTimeout(600000);
  const externalRequests = await blockExternalHttpRequests(page, baseURL);
  const genbankText = readFileSync(genbankPath, 'utf8');

  await openApp(page);
  await renderRealDiagram(page, 'circular', genbankText, { legendSide: 'none' });
  const fresh = await inspectLiveComposition(page, '');
  expectValidComposition(fresh, { legendSide: 'none', hasLegend: false });
  expectZeroDeltas(fresh.deltas);

  await dragCompositionRole(page, 'primary', 6, 5);
  await dragCompositionRole(page, 'title', 5, 6);
  const moved = await inspectLiveComposition(page, '');
  expectValidComposition(moved, { legendSide: 'none', hasLegend: false });
  expect(moved.deltas.primary.every(
    (vector) => vector.some((value) => Math.abs(value) > 0.1)
  )).toBe(true);
  expect(moved.deltas.legend).toBeNull();
  expect(moved.deltas.title.some((value) => Math.abs(value) > 0.1)).toBe(true);
  expectDeltasClose(moved.resultDeltas, moved.deltas);

  await page.evaluate(async () => {
    window.__GBDRAW_APP__.resetLayout();
    await window.Vue.nextTick();
  });
  const reset = await inspectLiveComposition(page, '');
  expectValidComposition(reset, { legendSide: 'none', hasLegend: false });
  expectZeroDeltas(reset.deltas);
  expectZeroDeltas(reset.resultDeltas);
  expect(reset.metadata.legend).toBeNull();
  expect(reset.metadata.legendReflow).toBeNull();
  expect(externalRequests).toEqual([]);
});

// OV-1605 (R3) under PD-OI-2224: a row rename widens an Upper Left Legend past
// its corner. The live replan keeps the Legend at its corner's height, moves it
// out sideways beside the record and grows the canvas sideways, never above
// the record onto the top title's side; the title stays outside the Legend, and
// Generate draws the same composition.
test('real Circular render keeps a top title outside an Upper Left Legend that a renamed row widens past its corner', async ({ page, baseURL }) => {
  test.setTimeout(600000);
  const externalRequests = await blockExternalHttpRequests(page, baseURL);
  await openApp(page);
  await renderRealDiagram(page, 'circular', readFileSync(genbankPath, 'utf8'), { legendSide: 'upper_left' });
  const viewBox = () => page.evaluate(() => (
    window.__GBDRAW_APP__.svgContainer.querySelector('svg').getAttribute('viewBox').split(' ').map(Number)
  ));
  const [, , cornerWidth, cornerHeight] = await viewBox();
  const { added, renamed: live } = await loadAndRenameLegendEntry(page);
  expectValidComposition(live, { legendSide: 'upper_left' });
  const overlaps = (first, second) => (
    first.x < second.x + second.width && second.x < first.x + first.width &&
    first.y < second.y + second.height && second.y < first.y + first.height
  );
  const { primary, legend, title } = live.automaticBounds;
  expect(legend.y, 'the Legend keeps its corner\'s height').toBeCloseTo(added.automaticBounds.legend.y, 2);
  expect(legend.x + legend.width, 'the Legend moved out beside the record').toBeLessThanOrEqual(primary.x);
  const [, , grownWidth, grownHeight] = await viewBox();
  expect(grownWidth, 'the canvas grew sideways').toBeGreaterThan(cornerWidth);
  expect(grownHeight, 'the canvas did not grow above the record').toBeCloseTo(cornerHeight, 2);
  expect(overlaps(title, legend), 'the live title clears the Legend').toBe(false);
  expect(title.y + title.height).toBeLessThanOrEqual(legend.y);

  const outcome = await evaluateWithRetainedPromise(page, async () => window.__GBDRAW_APP__.runAnalysis());
  expect(outcome).toEqual({ status: 'ok' });
  const generated = await inspectLiveComposition(page);
  expectValidComposition(generated, { legendSide: 'upper_left' });
  expectRenamedEntry(generated);
  for (const role of ['legend', 'title']) {
    generated.metadata[role].automaticTranslation.forEach((value, index) => {
      expect(value, `${role} translation ${index}: live equals Generate`)
        .toBeCloseTo(live.metadata[role].automaticTranslation[index], 6);
    });
  }
  expect(overlaps(generated.automaticBounds.title, generated.automaticBounds.legend)).toBe(false);
  expect(externalRequests).toEqual([]);
});

// The root canvas, the Legend's box from its metadata at its translate, its
// offset, and the saved Result's root.
const canvasState = (page) => page.evaluate(async () => {
  const app = window.__GBDRAW_APP__;
  const composition = await import('./js/app/legend-layout/composition-actions.js');
  const svg = app.svgContainer.querySelector('svg');
  const binding = composition.bindCompositionMetadata(svg);
  const legend = binding.legend.targets[0];
  const [, lx, ly] = /translate\(\s*([^,\s)]+)[\s,]+([^)\s]+)\s*\)/.exec(legend.getAttribute('transform')).map(Number);
  const local = binding.metadata.legend.localBounds;
  const rootOf = (root) => ({
    viewBox: root.getAttribute('viewBox'), width: root.getAttribute('width'), height: root.getAttribute('height')
  });
  const saved = new DOMParser().parseFromString(app.currentResults()[0].content, 'image/svg+xml').documentElement;
  return {
    root: rootOf(svg),
    saved: rootOf(saved),
    base: svg.getAttribute('data-original-view-box'),
    legendBox: { x: local.x + lx, y: local.y + ly, width: local.width, height: local.height },
    legendTransform: legend.getAttribute('transform'),
    delta: composition.compositionUserDeltas(svg).legend,
    edge: binding.metadata.spacing.edgePaddingPx,
    screenOverflow: legend.getBoundingClientRect().left - svg.getBoundingClientRect().left
  };
});
const expectHoldsLegend = (state) => {
  const [x, y, width, height] = state.root.viewBox.split(' ').map(Number);
  const box = state.legendBox;
  expect(box.x - state.edge, JSON.stringify(state)).toBeGreaterThanOrEqual(x - 1e-6);
  expect(box.y - state.edge).toBeGreaterThanOrEqual(y - 1e-6);
  expect(box.x + box.width + state.edge).toBeLessThanOrEqual(x + width + 1e-6);
  expect(box.y + box.height + state.edge).toBeLessThanOrEqual(y + height + 1e-6);
  expect(state.saved, 'the saved Result has the shown canvas').toEqual(state.root);
};

// OV-1631 (Owner 2026-10-23: the canvas grows so a moved item stays inside
// it): a Legend dragged past the left edge, then moved to Top, keeps its
// offset; the canvas holds it with the edge padding when it is dropped and
// when Generate places it, a second Generate draws the same canvas, the saved
// Result has the shown size, and Reset Layout returns the automatic canvas.
test('real Circular render grows the canvas to hold a Legend dragged off the edge, on the drop and on Generate', async ({ page, baseURL }) => {
  test.setTimeout(600000);
  const externalRequests = await blockExternalHttpRequests(page, baseURL);
  await openApp(page);
  await renderRealDiagram(page, 'circular', readFileSync(genbankPath, 'utf8'), { legendSide: 'right' });
  const fresh = await canvasState(page);
  expect(fresh.base).toBeNull();
  // Drag the Legend so its left edge lands 60 screen px left of the canvas.
  await dragCompositionRole(page, 'legend', -(fresh.screenOverflow + 60), 67);
  const dropped = await canvasState(page);
  expect(Number(dropped.root.viewBox.split(' ')[0]), 'the canvas grew to the left').toBeLessThan(0);
  expectHoldsLegend(dropped);

  await page.evaluate(async () => { window.__GBDRAW_APP__.form.legend = 'top'; await window.Vue.nextTick(); });
  expect(await evaluateWithRetainedPromise(page, async () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  await page.waitForFunction(() => JSON.parse(
    document.querySelector('svg[data-gbdraw-composition]').getAttribute('data-gbdraw-composition')
  ).legendSide === 'top', null, { timeout: 120000 });
  const top = await canvasState(page);
  dropped.delta.forEach((value, index) => expect(top.delta[index], 'the offset is kept').toBeCloseTo(value, 6));
  expectHoldsLegend(top);

  expect(await evaluateWithRetainedPromise(page, async () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  const again = await canvasState(page);
  expect({ root: again.root, legend: again.legendTransform }, 'Generate again draws the same canvas')
    .toEqual({ root: top.root, legend: top.legendTransform });

  await page.evaluate(async () => { window.__GBDRAW_APP__.resetLayout(); await window.Vue.nextTick(); });
  await expect.poll(async () => (await canvasState(page)).delta.every((value) => value === 0), { timeout: 30000 }).toBe(true);
  const reset = await canvasState(page);
  expect(reset.base, 'the automatic canvas keeps no record of the growth').toBeNull();
  expect(reset.saved).toEqual(reset.root);
  expect(await evaluateWithRetainedPromise(page, async () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  expect((await canvasState(page)).root, 'Reset Layout returns the automatic canvas Generate draws').toEqual(reset.root);
  expect(externalRequests).toEqual([]);
});

// Review M1 (PR-D2): Python draws the Canvas padding into the root. On an Auto figure a Legend dragged into that
// padding still grows the canvas, and the padding goes outside it (Owner 2026-10-23: the canvas holds each moved
// decoration, then the padding), live and through the decoration offsets the next Generate carries.
test('real Circular render with Canvas padding: a Legend dragged into the padding keeps the padding outside it', async ({ page, baseURL }) => {
  test.setTimeout(600000);
  const externalRequests = await blockExternalHttpRequests(page, baseURL);
  await openApp(page);
  await renderRealDiagram(page, 'circular', readFileSync(genbankPath, 'utf8'), { legendSide: 'right' });
  const PADDING = 40;
  await page.evaluate(() => { window.__GBDRAW_APP__.showCanvasControls = true; });
  const right = page.locator('#canvas-padding-right');
  // D-59: the field stores a side the canvas draws; a typed -5 shows and draws 0.
  await right.fill('-5');
  await right.press('Tab');
  await expect(right).toHaveValue('0');
  expect(await page.evaluate(() => window.__GBDRAW_APP__.canvasPadding.right)).toBe(0);
  await right.fill(String(PADDING));
  await right.press('Tab');
  expect(await evaluateWithRetainedPromise(page, async () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  const padded = await canvasState(page);
  const rightGap = (state) => {
    const [x, , width] = state.root.viewBox.split(' ').map(Number);
    return x + width - (state.legendBox.x + state.legendBox.width);
  };
  expect(padded.base, 'Python drew the padding: the Web adds none').toBeNull();
  // Drag the Legend 30 user units right: past the canvas without padding, inside the padding Python drew.
  const scale = await page.evaluate(() => {
    const svg = window.__GBDRAW_APP__.svgContainer.querySelector('svg');
    return svg.getBoundingClientRect().width / Number(svg.getAttribute('viewBox').split(' ')[2]);
  });
  await dragCompositionRole(page, 'legend', 30 * scale, 0);
  const dropped = await canvasState(page);
  expect(dropped.delta[0], 'the Legend moved right').toBeGreaterThan(20);
  expect(rightGap(padded) - dropped.delta[0], 'the drag ends inside the padding Python drew').toBeGreaterThan(dropped.edge);
  expect(rightGap(dropped), 'the canvas holds the moved Legend with its edge padding, then the Canvas padding')
    .toBeCloseTo(dropped.edge + PADDING, 6);
  expectHoldsLegend(dropped);

  expect(await evaluateWithRetainedPromise(page, async () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  const generated = await canvasState(page);
  expect(rightGap(generated), 'Generate keeps the Canvas padding outside the moved Legend').toBeCloseTo(generated.edge + PADDING, 6);
  const extent = (state) => state.root.viewBox.split(' ').slice(2).map(Number);
  extent(generated).forEach((value, index) => expect(value, 'Generate draws the canvas the drop showed').toBeCloseTo(extent(dropped)[index], 6));
  expect(externalRequests).toEqual([]);
});

// OV-3709: Undo and Redo of a step that changes the Canvas padding (a padding field, Reset Layout, Reset this drawing,
// Reset all drawings) restore the padding and show it on the displayed Result, as the step did: the figure shows the
// padding Generate draws for the restored state. A copy made while padded and shown again after Reset all drawings
// shows its own padding, unpadded and uncropped.
test('real Circular render: Undo and Redo of Canvas padding steps show the restored padding on the figure', async ({ page, baseURL }) => {
  test.setTimeout(600000);
  const externalRequests = await blockExternalHttpRequests(page, baseURL);
  await openApp(page);
  await renderRealDiagram(page, 'circular', readFileSync(genbankPath, 'utf8'), { legendSide: 'right' });
  // The padding the figure shows on each side: the drawn frame (the automatic canvas less the padding Python drew,
  // which its composition metadata records) to the shown viewBox.
  const shown = () => page.evaluate(() => {
    const svg = window.__GBDRAW_APP__.svgContainer.querySelector('svg');
    const numbers = (text) => text.split(/\s+/).map(Number);
    const viewBox = numbers(svg.getAttribute('viewBox'));
    const [bx, by, bw, bh] = numbers(svg.getAttribute('data-original-view-box') || svg.getAttribute('viewBox'));
    const drawn = { top: 0, right: 0, bottom: 0, left: 0, ...JSON.parse(svg.getAttribute('data-gbdraw-composition')).spacing.canvasPadding };
    const [fx, fy] = [bx + drawn.left, by + drawn.top];
    const [fw, fh] = [bw - drawn.left - drawn.right, bh - drawn.top - drawn.bottom];
    const round = (value) => Math.round(value * 1e6) / 1e6;
    return {
      padding: { ...window.__GBDRAW_APP__.canvasPadding },
      shownPadding: {
        top: round(fy - viewBox[1]), right: round(viewBox[0] + viewBox[2] - fx - fw),
        bottom: round(viewBox[1] + viewBox[3] - fy - fh), left: round(fx - viewBox[0])
      },
      viewBox,
      size: [svg.getAttribute('width'), svg.getAttribute('height')].map((value) => Number.parseFloat(value))
    };
  });
  const act = async (fn, arg) => { await evaluateWithRetainedPromise(page, fn, arg); await settle(page); };
  const undo = () => act(() => window.__GBDRAW_HISTORY__.undo());
  const redo = () => act(() => window.__GBDRAW_HISTORY__.redo());
  const loaded = await shown();
  const [x, y, width, height] = loaded.viewBox;
  // The figure the Web shows for a padding of `top` and `left` on the drawn figure.
  const padded = (top, left) => ({ viewBox: [x - left, y - top, width + left, height + top], size: [width + left, height + top] });
  const expectShowsPadding = async (message) => {
    const figure = await shown();
    expect(figure.shownPadding, `${message}: the figure shows the drawing's padding (${JSON.stringify(figure)})`)
      .toEqual(figure.padding);
    return figure;
  };
  const expectUnpadded = async (message) => {
    const figure = await expectShowsPadding(message);
    expect(figure.padding, message).toEqual({ top: 0, right: 0, bottom: 0, left: 0 });
    return figure;
  };
  // Every figure shows the drawing's padding; `expected` is the figure of that padding, or its extent only for a
  // figure Python drew with the padding.
  /** @param {{ viewBox: number[], size: number[] }} expected */
  const expectFigure = async (expected, message, extentOnly = false) => {
    const figure = await expectShowsPadding(message);
    const [vx, vy, ...extent] = figure.viewBox;
    (extentOnly ? extent : [vx, vy, ...extent]).forEach((value, index) => expect(value, `${message}: ${JSON.stringify(figure)}`)
      .toBeCloseTo((extentOnly ? expected.viewBox.slice(2) : expected.viewBox)[index], 6));
    figure.size.forEach((value, index) => expect(value, message).toBeCloseTo(expected.size[index], 6));
    return figure;
  };
  await page.evaluate(() => { window.__GBDRAW_APP__.showCanvasControls = true; });
  for (const [side, value] of [['top', 40], ['left', 30]]) {
    const field = page.locator(`#canvas-padding-${side}`);
    await field.fill(String(value));
    await field.press('Tab');
    await settle(page);
  }
  await expectFigure(padded(40, 30), 'the padding edits show at once');
  expect(await evaluateWithRetainedPromise(page, async () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  await settle(page);
  await expectFigure(padded(40, 30), 'Generate draws the canvas the edits showed', true);
  await undo();

  await undo();
  await expectFigure(padded(40, 0), 'Undo of the Left edit shows the Top padding alone');
  await undo();
  await expectFigure(loaded, 'Undo of the Top edit shows the figure as drawn');
  await redo();
  await expectFigure(padded(40, 0), 'Redo of the Top edit');
  await redo();
  await expectFigure(padded(40, 30), 'Redo of the Left edit');

  await act(() => window.__GBDRAW_APP__.resetLayout());
  await expectFigure(loaded, 'Reset Layout shows the figure as drawn');
  await undo();
  await expectFigure(padded(40, 30), 'Undo of Reset Layout');
  await redo();
  await expectFigure(loaded, 'Redo of Reset Layout');
  await undo();

  await act(() => window.__GBDRAW_APP__.resetShownDrawing());
  const reset = await expectUnpadded('Reset this drawing');
  await undo();
  await expectFigure(padded(40, 30), 'Undo of Reset this drawing shows the padding Generate draws', true);
  await redo();
  await expectFigure({ viewBox: reset.viewBox, size: reset.size }, 'Redo of Reset this drawing');
  await undo();

  const source = await page.evaluate(async () => (await import('./js/state.js')).state.activeDrawingId.value);
  const copy = await page.evaluate((id) => window.__GBDRAW_APP__.drawingList.duplicateDrawing(id).drawingId, source);
  await settle(page);
  await expectFigure(padded(40, 30), 'the copy shows the padding it was made with', true);
  await act((id) => window.__GBDRAW_APP__.selectDrawing(id), source);
  await expectFigure(padded(40, 30), 'the source shows its padding again', true);
  await act(() => window.__GBDRAW_APP__.resetSettings());
  await expectUnpadded('Reset all drawings: the source');
  await act((id) => window.__GBDRAW_APP__.selectDrawing(id), copy);
  await expectUnpadded('Reset all drawings: the copy, shown again');
  await expectFigure(loaded, 'the copy shows its drawn figure without padding, uncropped', true);
  expect(externalRequests).toEqual([]);
});

// R3: a Legend edit on the live Result (the in-place JS replan, no render)
// with a Legend dragged off the edge grows the canvas exactly as Generate of
// the same draft does.
test('real Circular render: the live canvas of a moved Legend equals Generate after an in-place Legend edit', async ({ page, baseURL }) => {
  test.setTimeout(600000);
  const externalRequests = await blockExternalHttpRequests(page, baseURL);
  await openApp(page);
  await renderRealDiagram(page, 'circular', readFileSync(genbankPath, 'utf8'), { legendSide: 'right' });
  await loadEditorLegendRows(page, [[addedLegendKey, legendColor]]);
  await page.waitForFunction((key) => Array.from(document.querySelectorAll('g[data-legend-key]'))
    .some((entry) => entry.getAttribute('data-legend-key') === key), addedLegendKey, { timeout: 180000 });
  const fresh = await canvasState(page);
  await dragCompositionRole(page, 'legend', -(fresh.screenOverflow + 60), 67);
  await page.evaluate(() => {
    window.__q3Renders = 0;
    window.__GBDRAW_TEST_HOOKS__ = {
      ...window.__GBDRAW_TEST_HOOKS__,
      beforeDiagramGenerationResponse: () => { window.__q3Renders += 1; }
    };
  });
  await page.evaluate(async ({ key, caption }) => {
    const app = window.__GBDRAW_APP__;
    await app.renameLegendEntry(app.legendEntries.findIndex((entry) => entry.caption === key), caption);
  }, { key: addedLegendKey, caption: renamedLegendCaption });
  await page.waitForFunction(({ key, caption }) => Array.from(document.querySelectorAll('g[data-legend-key]'))
    .some((entry) => entry.getAttribute('data-legend-key') === key && entry.querySelector('text')?.textContent === caption),
  { key: addedLegendKey, caption: renamedLegendCaption }, { timeout: 180000 });
  const live = await canvasState(page);
  expect(await page.evaluate(() => window.__q3Renders), 'the Legend edit replans in place').toBe(0);
  expect(Number(live.root.viewBox.split(' ')[0]), 'the live canvas grew to the left').toBeLessThan(0);
  expectHoldsLegend(live);

  expect(await evaluateWithRetainedPromise(page, async () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  await page.waitForFunction((key) => Array.from(document.querySelectorAll('g[data-legend-key]'))
    .some((entry) => entry.getAttribute('data-legend-key') === key), addedLegendKey, { timeout: 180000 });
  const generated = await canvasState(page);
  const numbers = (state) => [
    ...state.root.viewBox.split(' ').map(Number),
    Number.parseFloat(state.root.width), Number.parseFloat(state.root.height),
    state.legendBox.x, state.legendBox.y, state.legendBox.width, state.legendBox.height
  ];
  numbers(generated).forEach((value, index) => {
    expect(value, `canvas/Legend value ${index}: live equals Generate`).toBeCloseTo(numbers(live)[index], 6);
  });
  live.delta.forEach((value, index) => expect(generated.delta[index]).toBeCloseTo(value, 6));
  expect(externalRequests).toEqual([]);
});

// PD-OI-052 scenario revision 2 (Owner, 2026-10-23): a Linear scale dragged
// past the bottom edge grows the canvas on the drop, by the bounds Python
// records for it; Generate of the same draft draws the same canvas and keeps
// the offset, and Undo restores the stored Result byte for byte.
const scaleState = (page) => page.evaluate(async () => {
  const app = window.__GBDRAW_APP__;
  const composition = await import('./js/app/legend-layout/composition-actions.js');
  const svg = app.svgContainer.querySelector('svg');
  const binding = composition.bindCompositionMetadata(svg);
  const scale = svg.querySelector('#length_bar');
  const [, lx, ly] = /translate\(\s*([^,\s)]+)[\s,]+([^)\s]+)\s*\)/.exec(scale.getAttribute('transform')).map(Number);
  const local = binding.metadata.lengthBar.localBounds;
  const index = binding.primary.targets.indexOf(scale);
  return {
    root: { viewBox: svg.getAttribute('viewBox'), width: svg.getAttribute('width'), height: svg.getAttribute('height') },
    stored: app.currentResults()[0].content,
    scaleBox: { x: local.x + lx, y: local.y + ly, width: local.width, height: local.height },
    delta: composition.compositionUserDeltas(svg).primary[index],
    edge: binding.metadata.spacing.edgePaddingPx,
    screenBelow: svg.getBoundingClientRect().bottom - scale.getBoundingClientRect().top
  };
});
const dragLengthBar = async (page, dy) => {
  await page.evaluate(async (deltaY) => {
    const app = window.__GBDRAW_APP__;
    app.layoutRepositionMode = true;
    await window.Vue.nextTick();
    const target = app.svgContainer.querySelector('svg #length_bar');
    const bounds = target.getBoundingClientRect();
    const x = bounds.left + Math.min(bounds.width / 2, 8);
    const y = bounds.top + Math.min(bounds.height / 2, 8);
    const event = (type, clientY, buttons) => new MouseEvent(type, {
      bubbles: true, cancelable: true, clientX: x, clientY, buttons, view: window
    });
    target.dispatchEvent(event('mousedown', y, 1));
    await new Promise((resolveFrame) => requestAnimationFrame(resolveFrame));
    document.dispatchEvent(event('mousemove', y + deltaY, 1));
    await new Promise((resolveFrame) => requestAnimationFrame(resolveFrame));
    document.dispatchEvent(event('mouseup', y + deltaY, 0));
  }, dy);
  await expect.poll(() => page.evaluate(() => window.__GBDRAW_HISTORY__?.timeline().undo[0]?.label || ''), { timeout: 30000 })
    .toBe('Move length bar');
};
const expectHoldsScale = (state) => {
  const [x, y, width, height] = state.root.viewBox.split(' ').map(Number);
  const box = state.scaleBox;
  expect(box.x - state.edge, JSON.stringify(state.root)).toBeGreaterThanOrEqual(x - 1e-6);
  expect(box.y - state.edge).toBeGreaterThanOrEqual(y - 1e-6);
  expect(box.x + box.width + state.edge).toBeLessThanOrEqual(x + width + 1e-6);
  expect(box.y + box.height + state.edge).toBeLessThanOrEqual(y + height + 1e-6);
};

test('real Linear render grows the canvas to hold a scale dragged past the bottom edge; live equals Generate; Undo restores it', async ({ page, baseURL }) => {
  test.setTimeout(600000);
  const externalRequests = await blockExternalHttpRequests(page, baseURL);
  await openApp(page);
  await renderRealDiagram(page, 'linear', readFileSync(genbankPath, 'utf8'), { legendSide: 'right' });
  // The first edit of a Result replaces Python's serialization with the
  // browser's, so the byte comparison starts from an edited Result.
  await dragLengthBar(page, -4);
  await page.evaluate(async () => { await window.__GBDRAW_APP__.undoHistory(); });
  await expect.poll(async () => (await scaleState(page)).delta[1], { timeout: 30000 }).toBe(0);
  const fresh = await scaleState(page);
  await dragLengthBar(page, fresh.screenBelow + 40);
  const dropped = await scaleState(page);
  expect(Number(dropped.root.viewBox.split(' ')[3]), 'the canvas grew downward')
    .toBeGreaterThan(Number(fresh.root.viewBox.split(' ')[3]));
  expect(dropped.delta[1]).toBeGreaterThan(0);
  expectHoldsScale(dropped);

  expect(await evaluateWithRetainedPromise(page, async () => window.__GBDRAW_APP__.runAnalysis())).toEqual({ status: 'ok' });
  const generated = await scaleState(page);
  const numbers = (state) => [
    ...state.root.viewBox.split(' ').map(Number), Number.parseFloat(state.root.width), Number.parseFloat(state.root.height),
    state.scaleBox.x, state.scaleBox.y, ...state.delta
  ];
  numbers(generated).forEach((value, index) => {
    expect(value, `canvas/scale value ${index}: live equals Generate`).toBeCloseTo(numbers(dropped)[index], 6);
  });

  await page.evaluate(async () => { await window.__GBDRAW_APP__.undoHistory(); });
  await expect.poll(async () => (await scaleState(page)).delta[1], { timeout: 30000 }).toBeGreaterThan(0);
  await page.evaluate(async () => { await window.__GBDRAW_APP__.undoHistory(); });
  await expect.poll(async () => (await scaleState(page)).stored === fresh.stored, { timeout: 30000 })
    .toBe(true);
  expect(externalRequests).toEqual([]);
});
