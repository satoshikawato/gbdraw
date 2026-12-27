// The diagram Worker's boot files (services/pyodide-assets.js): the list the
// page downloads into the HTTP cache when a file is chosen, before any Worker
// exists, and that prefetch's rules: once per page, two at a time, never on
// Save-Data, and a failed download is dropped without an unhandled rejection.
import assert from 'node:assert/strict';
import { test } from 'node:test';
import {
  GBDRAW_WHEEL_NAME, PYODIDE_INDEX_URL, PYODIDE_LOCAL_WHEELS, PYODIDE_RUNTIME_FILES, PYODIDE_RUNTIME_WHEELS,
  RUNTIME_INPUTS_SIDECAR_SUFFIX
} from '../../gbdraw/web/js/config.js';

const BASE = 'http://test.invalid/app/';
const ASSETS = new URL('../../gbdraw/web/js/services/pyodide-assets.js', import.meta.url).href;
// A fresh module instance: a page that has not prefetched yet.
let instance = 0;
const freshAssets = () => import(`${ASSETS}?page=${instance += 1}`);

/**
 * Runs `prefetch` with fetch recorded and Save-Data set as given; returns the requests.
 * `before` runs on the same module instance first.
 */
const prefetchWith = async ({ saveData = false, respond = () => new Response('bytes'), before = () => {} } = {}) => {
  const assets = await freshAssets();
  const { prefetchPyodideBootAssets } = assets;
  before(assets);
  const requests = [];
  const originals = { fetch: globalThis.fetch, location: globalThis.location, navigator: Object.getOwnPropertyDescriptor(globalThis, 'navigator') };
  globalThis.fetch = async (url, options) => { requests.push([String(url), options]); return respond(); };
  globalThis.location = { href: BASE };
  Object.defineProperty(globalThis, 'navigator', { value: { connection: { saveData } }, configurable: true });
  try {
    prefetchPyodideBootAssets();
    prefetchPyodideBootAssets();
    await new Promise((resolve) => setTimeout(resolve, 10));
  } finally {
    globalThis.fetch = originals.fetch;
    globalThis.location = originals.location;
    Object.defineProperty(globalThis, 'navigator', originals.navigator);
  }
  return requests;
};

// The page prefetches what the Worker's boot requests: every file the manifest
// names (all but the Pyodide folder and the snapshot source) is a boot file, so
// a file added to the manifest is prefetched too.
test('the boot files are every file of the Worker manifest plus the Pyodide runtime files and distribution wheels', async () => {
  const { buildPyodideAssetManifest, resolvePyodideBootAssetUrls } = await freshAssets();
  const { pyodideIndexUrl, pyodideSnapshotSource, ...files } = await buildPyodideAssetManifest(true, BASE);
  const manifestFiles = Object.values(files).flat();
  const bootFiles = resolvePyodideBootAssetUrls(BASE);
  assert.equal(new Set(bootFiles).size, bootFiles.length);
  assert.deepEqual(new Set(bootFiles), new Set([
    ...manifestFiles,
    ...PYODIDE_RUNTIME_FILES.map((file) => new URL(file, pyodideIndexUrl).toString()),
    ...PYODIDE_RUNTIME_WHEELS.map((path) => new URL(path, BASE).toString())
  ]));
  assert.equal(pyodideIndexUrl, new URL(PYODIDE_INDEX_URL, BASE).toString());
  assert.equal(pyodideSnapshotSource.kind, 'kept');
  assert.equal(files.localWheelUrls.length, PYODIDE_LOCAL_WHEELS.length);
  assert.match(files.gbdrawWheelUrl, new RegExp(`/${GBDRAW_WHEEL_NAME.replaceAll('.', '\\.')}(\\?|$)`));
});

// The Worker's snapshot inputs (workers/pyodide-snapshot.js): the gbdraw wheel's
// sidecar, at the wheel's URL with the same `?v=` token, and the snapshot
// source: the one this browser keeps, with what the page found where it lives,
// or the folder a test server serves; none after this page's restore failed.
test('the manifest names the wheel sidecar and the kept snapshot as the source', async () => {
  const { buildPyodideAssetManifest } = await freshAssets();
  const manifest = await buildPyodideAssetManifest(true, BASE);
  const wheel = new URL(manifest.gbdrawWheelUrl);
  const sidecar = new URL(manifest.runtimeInputsUrl);
  assert.equal(sidecar.pathname, `${wheel.pathname}${RUNTIME_INPUTS_SIDECAR_SUFFIX}`);
  assert.equal(sidecar.search, wheel.search);
  // No Cache Storage here.
  assert.deepEqual(manifest.pyodideSnapshotSource, { kind: 'kept', presence: { found: 'unavailable' } });
  assert.equal('pyodideSnapshotUrl' in manifest, false);
  assert.deepEqual((await buildPyodideAssetManifest(false, BASE)).pyodideSnapshotSource, { kind: 'none' });
});

test('a test server snapshot folder is the served source, resolved against the page, and nothing kept is looked up', async () => {
  const { pyodideSnapshotSourceFor } = await freshAssets();
  globalThis.caches = { match: async () => { throw new Error('the served source looked up the kept snapshot'); } };
  try {
    assert.deepEqual(await pyodideSnapshotSourceFor('./snapshot/', BASE, true), { kind: 'served', folderUrl: `${BASE}snapshot/` });
  } finally {
    delete globalThis.caches;
  }
});

// The page reads only the kept entry's headers (no body) and keeps no answer
// but the one its first Worker takes (tests/web/diagram-worker-snapshot-source.test.mjs).
test('the page finds the kept snapshot by its headers alone: absent, present with its key, or unavailable', async () => {
  const { KEPT_PYODIDE_SNAPSHOT, findKeptPyodideSnapshot } = await freshAssets();
  assert.equal(KEPT_PYODIDE_SNAPSHOT.request, new URL('../../gbdraw/web/js/workers/gbdraw-pyodide-snapshot.bin', import.meta.url).href);
  const bodyReads = [];
  const entry = (headers) => {
    const response = new Response('body', { headers });
    for (const read of ['arrayBuffer', 'blob', 'text', 'json']) response[read] = async () => { bodyReads.push(read); };
    return response;
  };
  const cases = [
    [async () => undefined, { found: 'absent' }],
    [async () => entry({ [KEPT_PYODIDE_SNAPSHOT.keyHeader]: 'a key' }), { found: 'present', key: 'a key' }],
    [async () => entry({}), { found: 'present', key: null }],
    [async () => { throw new DOMException('denied', 'SecurityError'); }, { found: 'unavailable' }]
  ];
  try {
    for (const [match, expected] of cases) {
      const lookups = [];
      globalThis.caches = { match: (url, options) => { lookups.push([url, options]); return match(); } };
      assert.deepEqual(await findKeptPyodideSnapshot(), expected);
      assert.deepEqual(lookups, [[KEPT_PYODIDE_SNAPSHOT.request, { cacheName: KEPT_PYODIDE_SNAPSHOT.cache }]]);
    }
    delete globalThis.caches;
    assert.deepEqual(await findKeptPyodideSnapshot(), { found: 'unavailable' });
  } finally {
    delete globalThis.caches;
  }
  assert.deepEqual(bodyReads, []);
});

test('a page prefetches every boot file once, in order, at low priority', async () => {
  const { resolvePyodideBootAssetUrls } = await freshAssets();
  const requests = await prefetchWith();
  assert.deepEqual(requests, resolvePyodideBootAssetUrls(BASE).map((url) => [url, { priority: 'low' }]));
});

test('the prefetch keeps two downloads in flight', async () => {
  const { prefetchPyodideBootAssets } = await freshAssets();
  const started = [];
  const finish = [];
  const originals = { fetch: globalThis.fetch, location: globalThis.location };
  globalThis.fetch = (url) => new Promise((resolve) => { started.push(String(url)); finish.push(() => resolve(new Response('bytes'))); });
  globalThis.location = { href: BASE };
  try {
    prefetchPyodideBootAssets();
    assert.equal(started.length, 2);
    finish.shift()();
    await new Promise((resolve) => setTimeout(resolve, 10));
    assert.equal(started.length, 3);
  } finally {
    globalThis.fetch = originals.fetch;
    globalThis.location = originals.location;
  }
});

test('Save-Data prefetches nothing', async () => {
  assert.deepEqual(await prefetchWith({ saveData: true }), []);
});

// The diagram Worker downloads its boot files itself once its manifest is built
// (its `init` message): a file chosen after a Generate prefetches nothing.
test('a page whose diagram Worker has started booting prefetches nothing', async () => {
  assert.deepEqual(await prefetchWith({ before: ({ buildPyodideAssetManifest }) => { void buildPyodideAssetManifest(true, BASE); } }), []);
});

test('a failed boot file download is dropped without an unhandled rejection', async () => {
  const rejections = [];
  const record = (reason) => rejections.push(reason);
  process.on('unhandledRejection', record);
  try {
    const requests = await prefetchWith({ respond: () => { throw new TypeError('Failed to fetch'); } });
    // Each lane stops at its failure: no retry and no request storm.
    assert.equal(requests.length, 2);
    await new Promise((resolve) => setTimeout(resolve, 10));
  } finally {
    process.off('unhandledRejection', record);
  }
  assert.deepEqual(rejections, []);
});

// A body read as a stream leaves each chunk as a new ArrayBuffer in the page, garbage that stays until the page
// is next collected (about 33 MiB after a Session Load, OV-3343). Read as a Blob, a large body stays in the
// browser's blob storage, and the HTTP cache is filled all the same.
test('a prefetched body is read as a Blob, never as chunks in the page', async () => {
  let blobs = 0;
  let streamed = 0;
  const response = () => ({
    blob: async () => { blobs += 1; return new Blob([]); },
    get body() { streamed += 1; return new Response('bytes').body; }
  });
  const requests = await prefetchWith({ respond: response });
  assert.ok(requests.length > 0);
  assert.equal(blobs, requests.length, 'every body is read whole, as a Blob');
  assert.equal(streamed, 0, 'no body is read as a stream');
});
