import assert from 'node:assert/strict';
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
  // The Gallery page loads the figure into a sandboxed frame, whose origin is opaque: Firefox
  // refuses a same-origin figure there (OV-5001).
  assert.equal(response.headers.get('cross-origin-resource-policy'), 'cross-origin');
  assert.deepEqual(upstreamRequests.pop(), { method: 'GET', url: RELAY_SOURCE, range: 'bytes=0-9' });
}
{
  const response = await dispatch(`/${RELAYED_SESSION}`);
  assert.equal(response.headers.get('content-security-policy'), null);
  assert.equal(response.headers.get('cross-origin-resource-policy'), 'same-origin');
  assert.deepEqual(upstreamRequests.pop(), { method: 'GET', url: SESSION_SOURCE, range: null });
}
assert.equal(upstreamRequests.length, 0);
assert.equal(assetRequests.length, 0);
