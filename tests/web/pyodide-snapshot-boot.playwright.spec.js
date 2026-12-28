// The diagram Worker's boot. A chosen file makes the page download the Worker's
// boot files (services/pyodide-assets.js), and the first Generate's Worker
// reads them from the HTTP cache.
//
// The Pyodide snapshot boot (docs/internal/SELECTIVE_CI.md,
// "Pyodide snapshot"): with GBDRAW_TEST_PYODIDE_SNAPSHOT_DIR set, the test
// server serves a snapshot and the Worker restores it; on any restore error the
// page discards that Worker and boots one cold: when the snapshot files fail
// to download, when they were built from other inputs, and when a side module
// is not linked after the restore. A snapshot that stops restoring, after a
// Pyodide upgrade for example, fails this test instead of silently making
// every other spec boot cold. Without a served snapshot, as the app ships, the
// first Worker on an address keeps the snapshot it made and the next restores it.
const { test, expect } = require('@playwright/test');
const { spawn } = require('node:child_process');
const { createHash } = require('node:crypto');
const { readFileSync, rmSync } = require('node:fs');
const { join } = require('node:path');
const { fetchRoute, openApp, waitForAppShell } = require('./helpers/app-lifecycle.cjs');
const { generate } = require('./helpers/mode-transition.cjs');
const { PYODIDE_SNAPSHOT_TEST_PATH, forceColdPyodideBoot } = require('./helpers/pyodide-snapshot-test-server.cjs');
const { circularFileInput } = require('./helpers/circular-inputs.cjs');

const SESSION = join(process.cwd(), 'gbdraw/web/gallery/sessions/HmmtDNA_basic_circular.gbdraw');
const GENBANK = join(process.cwd(), 'tests/fixtures/sessions/cli-web-mito.gb');

// Serves the snapshot's state.json changed by `change`.
const changeSnapshotState = (page, change) => page.route(
  (url) => url.pathname === `${PYODIDE_SNAPSHOT_TEST_PATH}state.json`,
  async (route) => {
    const response = await fetchRoute(route);
    const state = await response.json();
    change(state);
    await route.fulfill({ response, json: state });
  }
);

// Records the sha256 of each wheel the page's requests download (GET), into
// `served`. A routed request bypasses the HTTP cache.
const recordWheels = (page, served) => page.context().route(/\/gbdraw-[^/]+\.whl(?:\?|$)/, async (route) => {
  const response = await fetchRoute(route);
  const body = await response.body();
  if (route.request().method() === 'GET') {
    served.push({ url: response.url(), sha256: createHash('sha256').update(body).digest('hex') });
  }
  await route.fulfill({ response, body });
});

// Drops numpy's side modules from the restore: the snapshot memory still
// holds numpy, imported, with its function table slots empty.
const unlinkNumpy = (state) => {
  const numpy = new Set(state.libs.filter(({ name }) => name.includes('/numpy/')).map(({ name }) => name));
  if (!numpy.size) throw new Error('The snapshot links no numpy side module.');
  state.libs = state.libs.filter(({ name }) => !numpy.has(name));
  state.extraSlots = state.extraSlots.filter(([, library]) => !numpy.has(library));
};

// Records the Worker boots the page reports in `window.__WORKER_BOOTS__`, from
// each load of the page on.
const recordWorkerBoots = (page) => page.addInitScript(() => {
  window.__WORKER_BOOTS__ = [];
  window.__GBDRAW_TEST_HOOKS__ = {
    onStructuralMetric: (metric) => {
      if (metric.name === 'workerBoot') window.__WORKER_BOOTS__.push(metric.boot);
    }
  };
});

// Opens the app in `page` (`open`), loads a saved Circular Session (no Worker
// yet), Generates, and returns the Worker boots the page reported and the
// generated SVG.
const loadSessionAndGenerate = async (page, open = openApp) => {
  await open(page);
  await page.locator('input[accept*=".gbdraw"]').setInputFiles(SESSION);
  await expect.poll(() => page.evaluate(() => !window.__GBDRAW_APP__.sessionImportPending
    && window.__GBDRAW_APP__.extractedFeatures.length > 0), { timeout: 180_000 }).toBe(true);
  await generate(page);
  return await page.evaluate(async () => {
    const { state } = await import('./js/state.js');
    return { boots: window.__WORKER_BOOTS__, svg: state.svgContainer.value?.querySelector('svg')?.outerHTML || '' };
  });
};

// The message with which the Worker refuses a snapshot of another key
// (workers/pyodide-snapshot.js), read from the module the app serves.
const readKeyMismatchMessage = async (browser) => {
  const context = await browser.newContext();
  try {
    const page = await context.newPage();
    await page.goto('/gbdraw/web/js/config.js');
    return await page.evaluate(async () => (await import('./workers/pyodide-snapshot.js')).PYODIDE_SNAPSHOT_KEY_MISMATCH);
  } finally {
    await context.close();
  }
};

// `loadSessionAndGenerate` in a fresh context. `prepare` runs before the app
// opens.
const bootAndGenerate = async (browser, prepare = async () => {}) => {
  const context = await browser.newContext({ viewport: { width: 1600, height: 1000 } });
  const page = await context.newPage();
  try {
    await recordWorkerBoots(page);
    await prepare(page);
    page.on('dialog', (dialog) => dialog.dismiss());
    return await loadSessionAndGenerate(page);
  } finally {
    await context.close();
  }
};

test('the diagram Worker restores the served Pyodide snapshot and boots cold when it cannot', async ({ browser }) => {
  test.skip(!process.env.GBDRAW_TEST_PYODIDE_SNAPSHOT_DIR, 'The test server serves no Pyodide snapshot.');
  test.setTimeout(600_000);
  const restored = await bootAndGenerate(browser);
  expect(restored.boots).toEqual(['snapshot']);
  expect(restored.svg).toContain('<svg');
  const keyMismatch = await readKeyMismatchMessage(browser);

  // The wheels of the cold boot after a snapshot that fails to download.
  const coldWheels = [];
  for (const [name, prepare, reason] of [
    ['snapshot files that fail to download', async (page) => {
      await forceColdPyodideBoot(page);
      await recordWheels(page, coldWheels);
    }, /^cold after snapshot error: /],
    [
      'a snapshot built from other inputs',
      (page) => changeSnapshotState(page, (state) => { state.key = '0'.repeat(64); }),
      new RegExp(`^cold after snapshot error: ${RegExp.escape(keyMismatch)}$`)
    ],
    ['a side module not linked after the restore', (page) => changeSnapshotState(page, unlinkNumpy), /^cold after snapshot error: /]
  ]) {
    await test.step(name, async () => {
      const fallback = await bootAndGenerate(browser, prepare);
      expect(fallback.boots).toHaveLength(1);
      expect(fallback.boots[0]).toMatch(reason);
      expect(fallback.svg).toBe(restored.svg);
    });
  }
  // The Worker that boots cold installs the wheel the test server serves: each
  // download is the file on disk. The page downloads it when the Session is
  // chosen, and the cold Worker again (a routed request bypasses the HTTP
  // cache); the Worker that cannot restore the snapshot keys it from the
  // wheel's sidecar and downloads no wheel.
  expect(coldWheels).toHaveLength(2);
  for (const served of coldWheels) {
    const wheelPath = new URL(served.url).pathname.replace(/^\//, '');
    expect(served.sha256, wheelPath).toBe(createHash('sha256').update(readFileSync(join(process.cwd(), wheelPath))).digest('hex'));
  }
});

// The snapshot this browser keeps: with no snapshot served, the first
// Worker on an address boots cold and keeps the snapshot it made in Cache
// Storage once its first run that drew a figure has returned; after a reload the page's Worker restores it,
// and both draw the same figure. config.js is served as the app ships it
// (PYODIDE_SNAPSHOT_URL null), also where the test server serves a snapshot.
const KEPT_SNAPSHOT_CACHE = 'gbdraw-pyodide-snapshot';
test('the diagram Worker keeps the snapshot its cold boot made and restores it after a reload', async ({ browser }) => {
  test.setTimeout(600_000);
  const context = await browser.newContext({ viewport: { width: 1600, height: 1000 } });
  try {
    await context.route((url) => url.pathname.endsWith('/js/config.js'), async (route) => {
      const response = await fetchRoute(route);
      const body = (await response.text()).replace(/export const PYODIDE_SNAPSHOT_URL = [^;]*;/, 'export const PYODIDE_SNAPSHOT_URL = null;');
      await route.fulfill({ response, body });
    });
    const page = await context.newPage();
    await recordWorkerBoots(page);
    page.on('dialog', (dialog) => dialog.dismiss());
    const first = await loadSessionAndGenerate(page);
    expect(first.boots).toEqual(['cold']);
    expect(first.svg).toContain('<svg');
    // The Worker writes the snapshot after the reply of its first run that drew a figure, while the page goes on.
    await expect.poll(() => page.evaluate(async (name) => (
      (await caches.has(name)) ? (await (await caches.open(name)).keys()).length : 0
    ), KEPT_SNAPSHOT_CACHE), { timeout: 120_000 }).toBe(1);
    const second = await loadSessionAndGenerate(page, async (reloaded) => {
      await reloaded.reload({ waitUntil: 'domcontentloaded' });
      await waitForAppShell(reloaded);
    });
    expect(second.boots).toEqual(['snapshot']);
    expect(second.svg).toBe(first.svg);
  } finally {
    await context.close();
  }
});

// The repository on a plain `python3 -m http.server` at a free port, every
// file fresh for an hour so that no response depends on a file's modification
// time: its origin, and a function that stops it. Rejects when the server
// exits or stays silent for 10 s.
const PLAIN_SERVER = [
  'import http.server',
  'class Handler(http.server.SimpleHTTPRequestHandler):',
  '    def end_headers(self):',
  '        self.send_header("Cache-Control", "max-age=3600")',
  '        super().end_headers()',
  'http.server.test(HandlerClass=Handler, port=0, bind="127.0.0.1")'
].join('\n');

const startPlainServer = () => new Promise((resolveServer, rejectServer) => {
  const server = spawn('python3', ['-u', '-c', PLAIN_SERVER], { cwd: process.cwd(), stdio: ['ignore', 'pipe', 'ignore'] });
  const fail = (message) => { server.kill(); rejectServer(new Error(message)); };
  const timer = setTimeout(() => fail('The test server printed no port.'), 10_000);
  server.once('error', (error) => { clearTimeout(timer); rejectServer(error); });
  server.once('exit', (code) => { clearTimeout(timer); rejectServer(new Error(`The test server exited (${code}) before printing its port.`)); });
  server.stdout.on('data', (chunk) => {
    const port = /port (\d+)/.exec(String(chunk))?.[1];
    if (!port) return;
    clearTimeout(timer);
    resolveServer({ origin: `http://127.0.0.1:${port}`, stop: () => server.kill() });
  });
});

// As a page on gbdraw.app loads: a browser profile with its disk cache (the
// off-the-record cache of a test context keeps no entry as large as
// pyodide.asm.wasm), no routing (a routed request bypasses the HTTP cache) and
// no snapshot.
test('the first Worker boots from the files the page prefetched when a file was chosen', async ({ playwright }, testInfo) => {
  test.setTimeout(300_000);
  const server = await startPlainServer();
  const profile = testInfo.outputPath('profile');
  let context;
  try {
    context = await playwright.chromium.launchPersistentContext(profile, {
      baseURL: server.origin, viewport: { width: 1280, height: 900 }
    });
    const page = context.pages()[0] || await context.newPage();
    await page.addInitScript(() => performance.setResourceTimingBufferSize(10_000));
    await openApp(page);
    const bootUrls = await page.evaluate(async () => (
      await import('./js/services/pyodide-assets.js')).resolvePyodideBootAssetUrls());
    await circularFileInput(page, 'gb').setInputFiles(GENBANK);
    // The prefetch has finished once the page has a resource entry (written at
    // the end of the body) for every boot file.
    await expect.poll(() => page.evaluate((urls) => {
      const loaded = new Set(performance.getEntriesByType('resource').map(({ name }) => name));
      return urls.filter((url) => !loaded.has(url));
    }, bootUrls), { timeout: 180_000 }).toEqual([]);
    await generate(page);
    const worker = page.workers().find((candidate) => candidate.url().includes('/diagram-generation-worker.js'));
    expect(worker).toBeDefined();
    const requests = await /** @type {import('@playwright/test').Worker} */ (worker).evaluate(() => (
      performance.getEntriesByType('resource').map((entry) => {
        const { name, transferSize, encodedBodySize } = /** @type {PerformanceResourceTiming} */ (entry);
        return { name, transferSize, encodedBodySize };
      })));
    // Everything the Worker requested besides its own modules is a boot file,
    // each requested once.
    const boot = requests.filter(({ name }) => !new URL(name).pathname.startsWith('/gbdraw/web/js/'));
    expect(boot.map(({ name }) => name).sort()).toEqual([...bootUrls].sort());
    // From the HTTP cache: no body crossed the network (a cache hit transfers
    // nothing, a revalidation only headers).
    expect(boot.filter(({ transferSize, encodedBodySize }) => transferSize !== 0 && transferSize >= encodedBodySize)).toEqual([]);
  } finally {
    try {
      await context?.close();
    } finally {
      server.stop();
      rmSync(profile, { recursive: true, force: true });
    }
  }
});
