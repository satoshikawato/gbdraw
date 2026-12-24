const { test, expect } = require('@playwright/test');
const { readFileSync, writeFileSync } = require('node:fs');
const { basename, resolve } = require('node:path');
const { openApp, evaluateWithRetainedPromise } = require('../helpers/app-lifecycle.cjs');
const { compareSvgFiles } = require('../helpers/svg-semantic-compare.cjs');

const repoRoot = resolve(process.env.GBDRAW_REPO || process.cwd());
const examples = JSON.parse(readFileSync(
  resolve(repoRoot, 'gbdraw/web/gallery/examples.json'),
  'utf8'
));
const isolatedExamples = new Set([
  'vibrio-harveyi-group-collinear'
]);
// Each Session this spec loads: every Gallery example (but the isolated one) and the test input Session whose stored
// LOSATP results carry other keys than the Gallery BGC example's (other record instance keys and runtime bindings).
const sessionCases = [
  ...examples.filter(({ id }) => !isolatedExamples.has(id))
    .map(({ id, session }) => ({ id, url: `/gbdraw/web/gallery/${session.replace(/^\.\//, '')}` })),
  { id: 'test-input-BGC0000708-BGC0000713', url: '/tests/test_inputs/BGC0000708-BGC0000713.gbdraw' }
];

/**
 * The failure text of LOSAT searches a Generate queued: the Session, the LOSAT build of this page and the builds that
 * made the stored raw entries, then each search's key, arguments and pairs (record indexes for a Linear source
 * batch, sequence hashes for a ring search).
 * @param {string} id
 * @param {{ current: string, stored: readonly string[] }} builds
 * @param {readonly { cacheKey: string, args: readonly string[], pairs: readonly string[] }[]} jobs
 */
const searchedAgainText = (id, builds, jobs) => [
  `${id}: Generate searched again instead of reading the stored LOSAT results: a stored raw key or its arguments are`,
  'no longer the planner\'s, or another LOSAT build made the entries (isReusableLosatEntry). Refresh the Session',
  `with tools/refresh_gallery_sessions.py. This build: ${builds.current}; stored entries: ${builds.stored.join(', ')}.`,
  ...jobs.map(({ cacheKey, args, pairs }) => `  search ${cacheKey} args ${JSON.stringify(args)} pairs ${pairs.join(', ')}`)
].join('\n');

test.describe.configure({ mode: 'serial' });

for (const example of sessionCases) {
  test(`${example.id} preserves committed SVG semantics on first Generate`, async ({
    browser
  }, testInfo) => {
    test.setTimeout(600_000);
    const context = await browser.newContext();
    const page = await context.newPage();
    const externalRequests = [];
    const browserErrors = [];
    page.on('console', (message) => {
      if (message.type() === 'error') browserErrors.push(message.text());
    });
    page.on('pageerror', (error) => browserErrors.push(error.message));
    page.on('request', (request) => {
      const hostname = new URL(request.url()).hostname;
      if (!['127.0.0.1', 'localhost'].includes(hostname)) {
        externalRequests.push(request.url());
      }
    });
    page.on('dialog', (dialog) => dialog.accept());
    await page.addInitScript(() => {
      window.__GBDRAW_GALLERY_LOSAT_CALLS__ = 0;
      window.__GBDRAW_GALLERY_LOSAT_JOBS__ = [];
      window.__GBDRAW_LOSAT_EXECUTOR__ = async (jobs) => {
        window.__GBDRAW_GALLERY_LOSAT_CALLS__ += 1;
        // A Linear job searches a source batch under the batch's key, not a raw key: the runner gets it without its
        // member searches (`runSearchableLosatSourceJobs` drops `members`), and `recordPairs` names them. A ring job is
        // one raw search under its raw key.
        window.__GBDRAW_GALLERY_LOSAT_JOBS__.push(...jobs.map((search) => ({
          cacheKey: String(search.cacheKey),
          args: [...(search.extraArgs || [])],
          pairs: search.recordPairs
            ? search.recordPairs.map(([query, subject]) => `record ${query} -> ${subject}`)
            : [`${search.queryCanonicalHash} -> ${search.subjectCanonicalHash}`]
        })));
        throw new Error('Published Gallery replay must use its committed cache.');
      };
    });

    try {
      await openApp(page, { waitForPalette: false });
      const loaded = await evaluateWithRetainedPromise(page, async ({ url, id }) => {
        const response = await fetch(url);
        if (!response.ok) throw new Error(`Could not load ${id}: ${response.status}`);
        const bytes = await response.arrayBuffer();
        const file = new File(
          [bytes],
          url.split('/').pop(),
          { type: url.endsWith('.gz') ? 'application/gzip' : 'application/json' }
        );
        // The Linear drawings whose stored LOSAT raw results the Session holds, read from the file by the app's reader.
        const { readSessionContainer } = await import('/gbdraw/web/js/services/session-container.js');
        const { document } = await readSessionContainer(file);
        const storedSearchDrawingIds = document.drawings
          .filter((drawing) => drawing.mode === 'linear'
            && drawing.losatCache.entries.some((entry) => entry.kind === 'raw-losat'))
          .map((drawing) => drawing.id);
        // The runtimes that made the stored raw entries, for the failure text (`null`: a Wasm of gbdraw 0.14.4 or earlier).
        const { LOSAT_WASM_BUILD } = await import('/gbdraw/web/js/services/losat-build.generated.js');
        const storedBuilds = [...new Set(document.drawings.flatMap((drawing) => drawing.losatCache.entries)
          .filter((entry) => entry.kind === 'raw-losat')
          .map((entry) => (entry.runtime ? `${entry.runtime.source} ${entry.runtime.version}` : 'no runtime record')))];
        const result = await window.__GBDRAW_APP__.importSession({
          target: { files: [file], value: '' }
        });
        const app = window.__GBDRAW_APP__;
        const { state } = await import('/gbdraw/web/js/state.js');
        const selected = app.currentResults()[app.selectedResultIndex];
        return {
          status: result?.status,
          storedSearchDrawingIds,
          builds: { current: LOSAT_WASM_BUILD.version, stored: storedBuilds },
          svg: String(selected?.content || ''),
          mode: state.mode.value,
          recordCount: state.mode.value === 'linear'
            ? state.activeDrawing().linearSeqs.length
            : state.activeDrawing().circularRecordList.value.length,
          slotIds: state.activeDrawing().adv.circular_track_slots.map(({ id }) => id),
          annotationSetIds: state.activeDrawing().annotationSets.map(({ id: setId }) => setId),
          legend: state.activeDrawing().form.legend,
          arrowShaftWidthRatio: state.activeDrawing().adv.arrow_shaft_width_ratio,
          ruleCaptions: state.activeDrawing().manualSpecificRules.map(({ cap }) => cap).filter(Boolean)
        };
      }, example);
      expect(loaded.status).toBe('ok');
      expect(loaded.svg).toContain('<svg');

      if (example.id === 'HmmtDNA_ATskew') {
        expect(loaded.slotIds).toEqual([
          'features', 'gc_content', 'gc_skew', 'a_skew_2', 'ticks'
        ]);
      } else if (example.id === 'tobacco-chloroplast') {
        expect(loaded.annotationSetIds).toEqual(['plastome_regions', 'plastome_tint']);
        expect(loaded.slotIds).toEqual(['features', 'plastome_tint', 'plastome_regions', 'gc_content']);
        expect(loaded.legend).toBe('upper_left');
      } else if (example.id === 'majanivirus_orthogroup') {
        expect(loaded.recordCount).toBe(9);
        expect(Number(loaded.arrowShaftWidthRatio)).toBe(1);
        expect(loaded.ruleCaptions).toHaveLength(3);
      }

      const generated = await evaluateWithRetainedPromise(page, async () => {
        const app = window.__GBDRAW_APP__;
        const result = await app.runAnalysis();
        const { state } = await import('/gbdraw/web/js/state.js');
        const error = state.errorLog.value;
        const selected = app.currentResults()[app.selectedResultIndex];
        const svg = String(selected?.content || '');
        return {
          status: result?.status,
          error: result?.error?.message || result?.message
            || app.similarityAlignmentRepair?.reason || result?.reason || error?.summary
            || error?.message || (error ? JSON.stringify(error) : null),
          svg,
          matchCount: (svg.match(/data-gbdraw-match-id=/g) || []).length,
          losatCalls: window.__GBDRAW_GALLERY_LOSAT_CALLS__,
          losatJobs: window.__GBDRAW_GALLERY_LOSAT_JOBS__
        };
      });
      // First: a search makes the stub throw, and the Generate then fails with a message that names no search.
      expect(generated.losatCalls, searchedAgainText(example.id, loaded.builds, generated.losatJobs)).toBe(0);
      expect(
        generated.status,
        [generated.error, ...browserErrors]
          .filter(Boolean).join('\n')
      ).toBe('ok');
      expect(generated.error).toBeNull();
      expect(externalRequests).toEqual([]);
      if (example.id === 'majanivirus_orthogroup') {
        expect(generated.matchCount).toBe(627);
      }

      const loadedPath = testInfo.outputPath(`${basename(example.id)}-loaded.svg`);
      const generatedPath = testInfo.outputPath(`${basename(example.id)}-generated.svg`);
      writeFileSync(loadedPath, loaded.svg, 'utf8');
      writeFileSync(generatedPath, generated.svg, 'utf8');
      const comparison = compareSvgFiles(loadedPath, generatedPath, { repoRoot });
      expect(comparison.status, comparison.report).toBe(0);

      // A loaded Linear Session's first Generate reuses its stored protein results without planning a search (the
      // stored-result reuse rule, `canReuseResolvedProteinArtifacts`), so it reads no raw key. A changed minimum
      // identity declines that reuse, and the planner then looks every search up by its raw key: the identity filters
      // the converted rows only, and no raw key holds it (the key holds the program, outfmt, the arguments
      // `proteinLosatArgs` or `nucleotideLosatArgs` build, the sequence identities and the search context). So this
      // Generate searches again exactly when a stored key or its arguments are no longer the planner's, or when the
      // reuse check refuses the entries' LOSAT build (`isReusableLosatEntry`). Circular rings
      // are planned and looked up on every Generate, so the first Generate above already checks them.
      for (const drawingId of loaded.storedSearchDrawingIds) {
        const refiltered = await evaluateWithRetainedPromise(page, async (id) => {
          const app = window.__GBDRAW_APP__;
          const { state } = await import('/gbdraw/web/js/state.js');
          const { resolveComparisonThresholds } = await import('/gbdraw/web/js/mode-profiles.js');
          if (state.activeDrawingId.value !== id) await app.selectDrawing(id);
          const drawing = state.activeDrawing();
          const { identity } = resolveComparisonThresholds(drawing.adv, 'linear');
          drawing.adv.identity = identity >= 1 ? identity - 1 : identity + 1;
          window.__GBDRAW_GALLERY_LOSAT_CALLS__ = 0;
          window.__GBDRAW_GALLERY_LOSAT_JOBS__ = [];
          const startedAt = performance.now();
          const result = await app.runAnalysis();
          const telemetry = app.lastRunInfo?.losatTelemetry;
          return {
            status: result?.status,
            error: result?.error?.message || result?.message || state.errorLog.value?.summary || null,
            milliseconds: Math.round(performance.now() - startedAt),
            plannedPairs: telemetry?.totalPairs ?? 0,
            cacheMisses: telemetry?.cacheMisses ?? null,
            losatCalls: window.__GBDRAW_GALLERY_LOSAT_CALLS__,
            losatJobs: window.__GBDRAW_GALLERY_LOSAT_JOBS__
          };
        }, drawingId);
        testInfo.annotations.push({
          type: 'refiltered Generate',
          description: `${drawingId}: ${refiltered.milliseconds} ms, ${refiltered.plannedPairs} pairs looked up`
        });
        const where = `${example.id} drawing ${drawingId}`;
        expect(refiltered.losatCalls, searchedAgainText(where, loaded.builds, refiltered.losatJobs)).toBe(0);
        expect(refiltered.status, [where, refiltered.error, ...browserErrors].filter(Boolean).join('\n')).toBe('ok');
        // The planner ran: a Generate that reused the stored results again would check no key.
        expect(refiltered.plannedPairs, `${where}: the changed identity did not make Generate plan its searches`)
          .toBeGreaterThan(0);
        expect(refiltered.cacheMisses).toBe(0);
      }
    } finally {
      await context.close();
    }
  });
}
