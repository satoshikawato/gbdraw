// The Gallery outputs kept in the gallery-assets Release, relayed by this
// Worker: `tools/prepare_cloudflare_pages.py` writes the relay map from the
// Gallery manifest, `{ "<path under gbdraw/web/>": { url, sha256 } }`. The
// path and the row fields copy tools/gallery_artifact_manifest.py (the twin
// constant:gallery-remote-assets in tools/twins.json).
const REMOTE_ASSET_MANIFEST_PATH = '/gallery/remote-assets.json';
const REMOTE_GALLERY_PREFIXES = [
  '/gallery/examples/',
  '/gallery/sessions/',
  '/gallery/sources/',
  '/gallery/media/',
];
const GALLERY_ROOT_PATH = '/gallery/';
const PALETTE_EXPLORER_PATH = '/gallery/palettes';
const PALETTE_EXPLORER_ASSET_PATH = '/gallery/palettes/';
const GALLERY_STATIC_SEGMENTS = new Set([
  'examples',
  'files',
  'media',
  'palettes',
  'sessions',
  'sources',
  'thumbnails',
  'tutorials',
]);
// The browser revalidates every load (answered by ETag, without a
// subrequest), so a deploy that changes a file is seen at once.
const REMOTE_CACHE_CONTROL = 'public, no-cache';
// The edge cache keeps the file under its content-addressed asset URL.
const EDGE_CACHE_CONTROL = 'public, max-age=31536000, immutable';
// The headers of a Release answer that describe the bytes; every other one
// (Content-Disposition, the signed URL's own) is dropped.
const RELAYED_BODY_HEADERS = ['content-length', 'content-range', 'accept-ranges'];
const CONTENT_TYPES = [
  ['.svg', 'image/svg+xml; charset=utf-8'],
  ['.json', 'application/json; charset=utf-8'],
  ['.webp', 'image/webp'],
  ['.mp4', 'video/mp4'],
  ['.webm', 'video/webm'],
  ['.ogg', 'video/ogg'],
  // A Session file; downloaded as is, as the static assets served it.
  ['.gbdraw', 'application/octet-stream'],
];
const SVG_CONTENT_SECURITY_POLICY = [
  "default-src 'self' data: blob:",
  "script-src 'unsafe-inline'",
  "style-src 'unsafe-inline'",
  "img-src 'self' data: blob:",
  "frame-ancestors 'self'",
].join('; ');

let remoteAssetsPromise;

const isRemoteGalleryCandidate = (pathname) =>
  REMOTE_GALLERY_PREFIXES.some((prefix) => pathname.startsWith(prefix));

const isGalleryViewRoute = (pathname) => {
  const match = pathname.match(/^\/gallery\/([^/.]+)\/?$/);
  return Boolean(match && !GALLERY_STATIC_SEGMENTS.has(match[1].toLowerCase()));
};

const redirectToPath = (request, pathname) => {
  const redirectUrl = new URL(request.url);
  redirectUrl.pathname = pathname;
  redirectUrl.hash = '';
  return Response.redirect(redirectUrl.toString(), 308);
};

const fetchAssetAtPath = (request, env, pathname) => {
  const assetUrl = new URL(request.url);
  assetUrl.pathname = pathname;
  assetUrl.search = '';
  assetUrl.hash = '';
  return env.ASSETS.fetch(new Request(assetUrl, request));
};

const fetchGalleryShell = (request, env) => fetchAssetAtPath(request, env, GALLERY_ROOT_PATH);

const fetchPaletteExplorer = (request, env) =>
  fetchAssetAtPath(request, env, PALETTE_EXPLORER_ASSET_PATH);

const contentTypeOf = (pathname) =>
  CONTENT_TYPES.find(([extension]) => pathname.endsWith(extension))?.[1] ?? 'application/octet-stream';

/**
 * One row of the relay map.
 * @typedef {{ url: string, sha256: string }} RemoteAsset
 */

/** @param {unknown} row @returns {row is RemoteAsset} */
const isRemoteAsset = (row) =>
  Boolean(row) && typeof row.url === 'string' && typeof row.sha256 === 'string';

/** @returns {Promise<Record<string, RemoteAsset>>} */
const getRemoteAssets = async (request, env) => {
  if (!remoteAssetsPromise) {
    const manifestUrl = new URL(REMOTE_ASSET_MANIFEST_PATH, request.url);
    remoteAssetsPromise = env.ASSETS.fetch(new Request(manifestUrl, { method: 'GET' })).then(
      async (response) => {
        if (!response.ok) throw new Error(`${REMOTE_ASSET_MANIFEST_PATH}: ${response.status}`);
        const payload = await response.json();
        return payload && typeof payload === 'object' && !Array.isArray(payload) ? payload : {};
      }
    );
    // A failed read is tried again by the next request, not kept for the isolate's life.
    remoteAssetsPromise.catch(() => {
      remoteAssetsPromise = undefined;
    });
  }
  return remoteAssetsPromise.catch(() => ({}));
};

/** The headers the browser gets for a relayed file, whatever the Release or the cache sent. */
const relayHeaders = (pathname, etag, source = new Headers()) => {
  const headers = new Headers();
  for (const name of RELAYED_BODY_HEADERS) {
    const value = source.get(name);
    if (value) headers.set(name, value);
  }
  headers.set('Content-Type', contentTypeOf(pathname));
  headers.set('ETag', etag);
  headers.set('Cache-Control', REMOTE_CACHE_CONTROL);
  headers.set('Cross-Origin-Embedder-Policy', 'require-corp');
  headers.set('Cross-Origin-Opener-Policy', 'same-origin');
  headers.set('Cross-Origin-Resource-Policy', 'same-origin');
  if (pathname.endsWith('.svg')) {
    headers.set('Content-Security-Policy', SVG_CONTENT_SECURITY_POLICY);
  }
  return headers;
};

const matchesEtag = (ifNoneMatch, etag) =>
  Boolean(ifNoneMatch) &&
  ifNoneMatch
    .split(',')
    .map((tag) => tag.trim().replace(/^W\//, ''))
    .some((tag) => tag === '*' || tag === etag);

const relayed = (request, pathname, etag, response) =>
  new Response(request.method === 'HEAD' ? null : response.body, {
    status: response.status,
    headers: relayHeaders(pathname, etag, response.headers),
  });

/**
 * Store a full answer of the Release under the content-addressed asset URL.
 * Only a 200 is stored: a redirect carries a signed URL that expires in about an hour.
 */
const storeInEdgeCache = (cacheKey, response) => {
  const headers = new Headers({ 'Cache-Control': EDGE_CACHE_CONTROL });
  for (const name of RELAYED_BODY_HEADERS) {
    const value = response.headers.get(name);
    if (value) headers.set(name, value);
  }
  return caches.default.put(cacheKey, new Response(response.body, { status: 200, headers }));
};

/**
 * Serve a Gallery output from the Release. The download URL answers 302 to a
 * signed URL; the runtime follows it, and only the final 200 is cached, under
 * the asset URL, which names the file's content.
 */
const fetchRemoteAsset = async (request, pathname, asset, ctx) => {
  const etag = `"${asset.sha256}"`;
  if (matchesEtag(request.headers.get('if-none-match'), etag)) {
    return new Response(null, { status: 304, headers: relayHeaders(pathname, etag) });
  }
  const range = request.headers.get('range');
  const cacheKey = new Request(asset.url, { method: 'GET' });
  const lookup = range ? new Request(asset.url, { method: 'GET', headers: { range } }) : cacheKey;
  const hit = await caches.default.match(lookup);
  if (hit) return relayed(request, pathname, etag, hit);

  const upstream = await fetch(asset.url, {
    method: request.method,
    headers: range ? { range } : {},
  });
  if (upstream.status === 200 && request.method === 'GET') {
    const [served, stored] = upstream.body.tee();
    ctx.waitUntil(storeInEdgeCache(cacheKey, new Response(stored, upstream)));
    return relayed(request, pathname, etag, new Response(served, upstream));
  }
  if (upstream.status === 206 && request.method === 'GET') {
    // Fill the cache with the whole file, so later ranges come from it.
    ctx.waitUntil(
      fetch(asset.url).then((full) =>
        full.status === 200 ? storeInEdgeCache(cacheKey, full) : full.body?.cancel()
      )
    );
  }
  if (upstream.status === 200 || upstream.status === 206) {
    return relayed(request, pathname, etag, upstream);
  }
  // A redirect the runtime did not follow, or an error: passed on, never stored.
  const headers = new Headers(upstream.headers);
  headers.set('Cache-Control', 'no-store');
  headers.delete('Content-Disposition');
  return new Response(upstream.body, { status: upstream.status, headers });
};

export default {
  async fetch(request, env, ctx) {
    const url = new URL(request.url);
    const isReadRequest = request.method === 'GET' || request.method === 'HEAD';
    if (isReadRequest && url.pathname === PALETTE_EXPLORER_PATH) {
      return redirectToPath(request, `${PALETTE_EXPLORER_PATH}/`);
    }
    if (isReadRequest && url.pathname === PALETTE_EXPLORER_ASSET_PATH) {
      return fetchPaletteExplorer(request, env);
    }
    if (isReadRequest && isGalleryViewRoute(url.pathname)) {
      if (url.pathname.endsWith('/')) {
        return redirectToPath(request, url.pathname.slice(0, -1));
      }
      return fetchGalleryShell(request, env);
    }
    if (isReadRequest && isRemoteGalleryCandidate(url.pathname)) {
      const remoteAssets = await getRemoteAssets(request, env);
      const asset = remoteAssets[url.pathname.replace(/^\/+/, '')];
      if (isRemoteAsset(asset)) {
        return fetchRemoteAsset(request, url.pathname, asset, ctx);
      }
    }
    return env.ASSETS.fetch(request);
  },
};
