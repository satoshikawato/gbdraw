import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { readFile } from 'node:fs/promises';
import { join } from 'node:path';

const workerSource = await readFile(
  join(process.cwd(), 'gbdraw', 'web', 'cloudflare-worker.js'),
  'utf8'
);
const workerModuleUrl = `data:text/javascript;base64,${Buffer.from(workerSource).toString('base64')}`;
const { default: worker } = await import(workerModuleUrl);

// The two files over the static assets' size limit today: an interactive SVG and a Session.
const RELAYED = 'gallery/examples/large.svg';
const RELAYED_SESSION = 'gallery/sessions/large.gbdraw-session.json.gz';
const RELAY_SOURCE = `https://raw.test/commit/${RELAYED}`;
const SESSION_SOURCE = `https://raw.test/commit/${RELAYED_SESSION}`;
const assetRequests = [];
const env = {
  ASSETS: {
    fetch: async (request) => {
      const { pathname, search } = new URL(request.url);
      if (pathname === '/gallery/remote-assets.json') return Response.json({ [RELAYED]: RELAY_SOURCE, [RELAYED_SESSION]: SESSION_SOURCE });
      assetRequests.push({ method: request.method, address: pathname + search });
      return new Response(`asset:${pathname}`);
    },
  },
};
const upstreamRequests = [];
globalThis.fetch = async (request) => {
  upstreamRequests.push({ method: request.method, url: request.url, range: request.headers.get('range') });
  return new Response('<svg/>', { headers: { 'content-type': 'text/plain', 'x-frame-options': 'deny' } });
};

const dispatch = (path, options = {}) =>
  worker.fetch(new Request(`https://gbdraw.test${path}`, options), env);

// The static assets answer every page and file of the bundle, a missing one included.
for (const [address, method] of [
  ['/gallery/', 'GET'],
  ['/gallery/HmmtDNA_basic_circular?tags=Circular', 'GET'],
  ['/gallery/HmmtDNA_basic_circular/', 'GET'],
  ['/gallery/palettes?palette=orchid', 'GET'],
  ['/gallery/palettes/', 'HEAD'],
  ['/gallery/no-such-example', 'GET'],
  ['/gallery/examples/small.svg', 'GET'],
  [`/${RELAYED}`, 'POST'],
]) {
  const response = await dispatch(address, { method });
  assert.equal(response.status, 200);
  assert.deepEqual(assetRequests.pop(), { method, address });
}
assert.equal(upstreamRequests.length, 0);

// A file over the static assets' size limit comes from the commit that remote-assets.json names.
{
  const response = await dispatch(`/${RELAYED}`, { headers: { range: 'bytes=0-9' } });
  assert.equal(await response.text(), '<svg/>');
  assert.equal(response.headers.get('content-type'), 'image/svg+xml; charset=utf-8');
  assert.match(response.headers.get('content-security-policy'), /frame-ancestors 'self'/);
  assert.equal(response.headers.get('x-frame-options'), null);
  assert.deepEqual(upstreamRequests.pop(), { method: 'GET', url: RELAY_SOURCE, range: 'bytes=0-9' });
}
{
  const response = await dispatch(`/${RELAYED_SESSION}`);
  assert.equal(response.headers.get('content-security-policy'), null);
  assert.deepEqual(upstreamRequests.pop(), { method: 'GET', url: SESSION_SOURCE, range: null });
}
assert.equal(upstreamRequests.length, 0);
assert.equal(assetRequests.length, 0);

// --- Gallery outputs relayed from the Release (gallery/remote-assets.json) ---
//
// A Release download answers 302 to a signed URL that expires in about an hour,
// and the signed URL answers `Content-Disposition: attachment` with
// `application/octet-stream`. The Worker caches only a final 200, under the
// content-addressed asset URL, and serves it with its own headers.

const SHA = {
  svg: 'a'.repeat(64),
  session: 'b'.repeat(64),
  webp: 'c'.repeat(64),
};
const RELEASE = 'https://github.com/satoshikawato/gbdraw/releases/download/gallery-assets';
const remoteAssets = {
  'gallery/examples/example.svg': { url: `${RELEASE}/aaaaaaaaaaaa-example.svg`, sha256: SHA.svg },
  'gallery/sessions/example.gbdraw': { url: `${RELEASE}/bbbbbbbbbbbb-example.gbdraw`, sha256: SHA.session },
  'gallery/media/example/step.webp': { url: `${RELEASE}/cccccccccccc-step.webp`, sha256: SHA.webp },
};
const BODY = 'release bytes 0123456789';

/** The Release as the runtime's fetch sees it: a status, the signed URL's headers, and a body. */
let releaseAnswer = { status: 200 };
const upstreamCalls = [];
globalThis.fetch = async (input, init = {}) => {
  const request = new Request(input, init);
  upstreamCalls.push({ url: request.url, method: request.method, range: request.headers.get('range'), init });
  if (releaseAnswer.status !== 200) {
    return new Response(null, {
      status: releaseAnswer.status,
      headers: { location: 'https://release-assets.githubusercontent.com/signed?expires=3600', 'cache-control': 'no-cache' },
    });
  }
  const range = request.headers.get('range');
  const headers = {
    'content-type': 'application/octet-stream',
    'content-disposition': 'attachment; filename=asset',
    'cache-control': 'no-cache',
    'x-ms-request-id': 'signed-url-only',
  };
  if (range) {
    const [, start, end] = range.match(/^bytes=(\d+)-(\d+)$/);
    return new Response(BODY.slice(Number(start), Number(end) + 1), {
      status: 206,
      headers: { ...headers, 'content-range': `bytes ${start}-${end}/${BODY.length}`, 'accept-ranges': 'bytes' },
    });
  }
  return new Response(BODY, { status: 200, headers: { ...headers, 'accept-ranges': 'bytes' } });
};

/** The Cache API: keyed by URL; a Range request on a stored entry answers 206, as Cloudflare's does. */
const cached = new Map();
const cacheCalls = [];
globalThis.caches = {
  default: {
    match: async (request) => {
      cacheCalls.push({ op: 'match', url: request.url, method: request.method, range: request.headers.get('range') });
      const entry = cached.get(request.url);
      if (!entry) return undefined;
      const range = request.headers.get('range');
      if (!range) return new Response(entry.body, { status: 200, headers: entry.headers });
      const [, start, end] = range.match(/^bytes=(\d+)-(\d+)$/);
      const headers = new Headers(entry.headers);
      headers.set('content-range', `bytes ${start}-${end}/${entry.body.length}`);
      return new Response(entry.body.slice(Number(start), Number(end) + 1), { status: 206, headers });
    },
    put: async (request, response) => {
      cacheCalls.push({ op: 'put', url: request.url, status: response.status });
      cached.set(request.url, { body: await response.text(), headers: new Headers(response.headers) });
    },
  },
};

const pending = [];
const ctx = { waitUntil: (promise) => pending.push(promise) };
const settle = async () => {
  while (pending.length) await pending.shift();
};
const relayEnv = {
  ASSETS: {
    fetch: async (request) => {
      const url = new URL(request.url);
      if (url.pathname === '/gallery/remote-assets.json') {
        return new Response(JSON.stringify(remoteAssets), { headers: { 'content-type': 'application/json' } });
      }
      return new Response(`asset:${url.pathname}`, { status: 200 });
    },
  },
};
const relay = (path, options = {}) =>
  worker.fetch(new Request(`https://gbdraw.test${path}`, options), relayEnv, ctx);
const reset = () => {
  upstreamCalls.length = 0;
  cacheCalls.length = 0;
  cached.clear();
  releaseAnswer = { status: 200 };
};

{
  // A first request goes to the Release; the answer drops the attachment header,
  // takes its type from the extension, carries the manifest sha256 as ETag, and
  // the final 200 is cached under the asset URL.
  reset();
  const response = await relay('/gallery/examples/example.svg');
  await settle();
  assert.equal(response.status, 200);
  assert.equal(await response.text(), BODY);
  assert.equal(response.headers.get('content-disposition'), null);
  assert.equal(response.headers.get('x-ms-request-id'), null);
  assert.equal(response.headers.get('content-type'), 'image/svg+xml; charset=utf-8');
  assert.equal(response.headers.get('etag'), `"${SHA.svg}"`);
  assert.match(response.headers.get('content-security-policy'), /frame-ancestors 'self'/);
  assert.equal(response.headers.get('cross-origin-embedder-policy'), 'require-corp');
  assert.equal(response.headers.get('cross-origin-opener-policy'), 'same-origin');
  assert.equal(response.headers.get('cross-origin-resource-policy'), 'same-origin');
  // The browser revalidates every load, so a deploy that changes the file is seen at once.
  assert.equal(response.headers.get('cache-control'), 'public, no-cache');
  assert.deepEqual(upstreamCalls.map(({ url, method }) => [url, method]), [[remoteAssets['gallery/examples/example.svg'].url, 'GET']]);
  // No edge cache rule on the subrequest: it would keep the 302 and its signed URL.
  assert.equal(upstreamCalls[0].init.cf, undefined);
  assert.deepEqual(cacheCalls.filter(({ op }) => op === 'put'), [
    { op: 'put', url: remoteAssets['gallery/examples/example.svg'].url, status: 200 },
  ]);

  // A repeat request is served from the cache, with the same headers, and never
  // reaches the Release (whose signed URL may have expired by then).
  upstreamCalls.length = 0;
  const again = await relay('/gallery/examples/example.svg');
  assert.equal(again.status, 200);
  assert.equal(await again.text(), BODY);
  assert.equal(again.headers.get('content-type'), 'image/svg+xml; charset=utf-8');
  assert.equal(again.headers.get('etag'), `"${SHA.svg}"`);
  assert.equal(again.headers.get('cache-control'), 'public, no-cache');
  assert.equal(again.headers.get('content-disposition'), null);
  assert.deepEqual(upstreamCalls, []);
}

{
  // Types by extension, the Session file included; only SVG gets the SVG CSP.
  reset();
  for (const [path, type] of [
    ['/gallery/sessions/example.gbdraw', 'application/octet-stream'],
    ['/gallery/media/example/step.webp', 'image/webp'],
  ]) {
    const response = await relay(path);
    await settle();
    assert.equal(response.status, 200, path);
    assert.equal(response.headers.get('content-type'), type, path);
    assert.equal(response.headers.get('content-security-policy'), null, path);
    assert.equal(response.headers.get('content-disposition'), null, path);
  }
}

{
  // A 3xx the runtime did not follow is passed on uncached, never stored.
  reset();
  releaseAnswer = { status: 302 };
  const response = await relay('/gallery/sessions/example.gbdraw');
  await settle();
  assert.equal(response.status, 302);
  assert.equal(response.headers.get('cache-control'), 'no-store');
  assert.deepEqual(cacheCalls.filter(({ op }) => op === 'put'), []);
  assert.equal(cached.size, 0);
}

{
  // If-None-Match with the manifest sha256 answers 304 without a subrequest.
  reset();
  for (const value of [`"${SHA.webp}"`, `W/"${SHA.webp}"`, `"other", "${SHA.webp}"`, '*']) {
    const response = await relay('/gallery/media/example/step.webp', { headers: { 'if-none-match': value } });
    assert.equal(response.status, 304, value);
    assert.equal(response.headers.get('etag'), `"${SHA.webp}"`);
    assert.equal(response.headers.get('cache-control'), 'public, no-cache');
    assert.equal(await response.text(), '');
  }
  assert.deepEqual(upstreamCalls, []);
  const changed = await relay('/gallery/media/example/step.webp', { headers: { 'if-none-match': `"${SHA.svg}"` } });
  await settle();
  assert.equal(changed.status, 200);
  assert.equal(await changed.text(), BODY);
}

{
  // Range: before the file is cached the range goes to the Release (and a full
  // copy fills the cache); afterwards the cache answers it.
  reset();
  const first = await relay('/gallery/media/example/step.webp', { headers: { range: 'bytes=0-3' } });
  await settle();
  assert.equal(first.status, 206);
  assert.equal(await first.text(), BODY.slice(0, 4));
  assert.equal(first.headers.get('content-range'), `bytes 0-3/${BODY.length}`);
  assert.equal(first.headers.get('content-type'), 'image/webp');
  assert.equal(first.headers.get('content-disposition'), null);
  assert.deepEqual(upstreamCalls.map(({ range }) => range), ['bytes=0-3', null]);
  assert.deepEqual(cacheCalls.filter(({ op }) => op === 'put').map(({ status }) => status), [200]);

  upstreamCalls.length = 0;
  const second = await relay('/gallery/media/example/step.webp', { headers: { range: 'bytes=4-7' } });
  assert.equal(second.status, 206);
  assert.equal(await second.text(), BODY.slice(4, 8));
  assert.equal(second.headers.get('content-range'), `bytes 4-7/${BODY.length}`);
  assert.equal(second.headers.get('etag'), `"${SHA.webp}"`);
  assert.deepEqual(upstreamCalls, []);
}

{
  // HEAD answers the headers of the cached file without a body.
  reset();
  await relay('/gallery/examples/example.svg');
  await settle();
  upstreamCalls.length = 0;
  const response = await relay('/gallery/examples/example.svg', { method: 'HEAD' });
  assert.equal(response.status, 200);
  assert.equal(response.headers.get('etag'), `"${SHA.svg}"`);
  assert.equal(response.headers.get('content-type'), 'image/svg+xml; charset=utf-8');
  assert.equal(await response.text(), '');
  assert.deepEqual(upstreamCalls, []);
}

{
  // A path the relay map does not name is a static asset.
  reset();
  const response = await relay('/gallery/media/not-in-the-release.webp');
  assert.equal(await response.text(), 'asset:/gallery/media/not-in-the-release.webp');
  assert.deepEqual(upstreamCalls, []);
}

/**
 * A Worker module of its own, so its relay map is read afresh.
 * @param {string} tag
 */
const freshWorker = async (tag) => {
  const source = `${workerSource}\n// ${tag}\n`;
  const { default: fresh } = await import(`data:text/javascript;base64,${Buffer.from(source).toString('base64')}`);
  return fresh;
};

{
  // A failed read of the relay map is tried again by the next request, not
  // kept for the isolate's life: the first request is served as a static
  // asset, the next one is relayed from the Release.
  reset();
  const fresh = await freshWorker('map read retry');
  let mapReads = 0;
  const flakyEnv = {
    ASSETS: {
      fetch: async (request) => {
        const url = new URL(request.url);
        if (url.pathname === '/gallery/remote-assets.json') {
          mapReads += 1;
          if (mapReads === 1) return new Response('unavailable', { status: 503 });
          return new Response(JSON.stringify(remoteAssets), { headers: { 'content-type': 'application/json' } });
        }
        return new Response(`asset:${url.pathname}`, { status: 200 });
      },
    },
  };
  const request = () => fresh.fetch(new Request('https://gbdraw.test/gallery/examples/example.svg'), flakyEnv, ctx);
  const first = await request();
  assert.equal(await first.text(), 'asset:/gallery/examples/example.svg');
  assert.deepEqual(upstreamCalls, []);
  const second = await request();
  await settle();
  assert.equal(mapReads, 2);
  assert.equal(second.status, 200);
  assert.equal(await second.text(), BODY);
  assert.equal(second.headers.get('etag'), `"${SHA.svg}"`);
  assert.deepEqual(upstreamCalls.map(({ url }) => url), [remoteAssets['gallery/examples/example.svg'].url]);
}

{
  // The relay map's path and row fields are Python's (tools/gallery_artifact_manifest.py
  // REMOTE_MANIFEST_PATH and remote_assets(), which tools/prepare_cloudflare_pages.py
  // writes into the bundle); the Worker copies them by hand (the twin
  // constant:gallery-remote-assets in tools/twins.json). The Worker reads the map at
  // Python's path only and relays one row per Release folder by Python's fields.
  const oracle = spawnSync(
    process.env.PYTHON || 'python',
    [
      '-c',
      [
        'import json',
        'from tools.gallery_artifact_manifest import RELEASE_FOLDERS, REMOTE_MANIFEST_PATH, remote_assets',
        'rows = remote_assets()',
        'picked = {f: next(p for p in sorted(rows) if p.startswith(f"gallery/{f}/")) for f in RELEASE_FOLDERS}',
        'print(json.dumps({"path": REMOTE_MANIFEST_PATH.as_posix(), "map": {p: rows[p] for p in picked.values()}}))',
      ].join('\n'),
    ],
    { cwd: process.cwd(), encoding: 'utf8' }
  );
  assert.equal(oracle.status, 0, oracle.stderr);
  const { path: mapPath, map: pythonMap } = JSON.parse(oracle.stdout);
  const fresh = await freshWorker('python relay map');
  const pythonEnv = {
    ASSETS: {
      fetch: async (request) => {
        const url = new URL(request.url);
        if (url.pathname === `/${mapPath}`) {
          return new Response(JSON.stringify(pythonMap), { headers: { 'content-type': 'application/json' } });
        }
        return new Response(`asset:${url.pathname}`, { status: 200 });
      },
    },
  };
  assert.equal(Object.keys(pythonMap).length, 4);
  for (const [path, row] of Object.entries(pythonMap)) {
    reset();
    const response = await fresh.fetch(new Request(`https://gbdraw.test/${path}`), pythonEnv, ctx);
    await settle();
    assert.equal(response.status, 200, path);
    assert.equal(await response.text(), BODY, path);
    assert.equal(response.headers.get('etag'), `"${row.sha256}"`, path);
    assert.deepEqual(upstreamCalls.map(({ url }) => url), [row.url], path);
  }
}
