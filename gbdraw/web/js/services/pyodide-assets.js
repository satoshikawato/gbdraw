// @ts-check
import {
  GBDRAW_WHEEL_CACHE_BUST,
  GBDRAW_WHEEL_NAME,
  PYODIDE_INDEX_URL,
  PYODIDE_LOCAL_WHEELS,
  PYODIDE_RUNTIME_FILES,
  PYODIDE_RUNTIME_WHEELS,
  PYODIDE_SNAPSHOT_URL,
  RUNTIME_INPUTS_SIDECAR_SUFFIX
} from '../config.js';
/** @import { PyodideAssetManifest, PyodideSnapshotSource } from './diagram-worker-protocol.js' */

const getDefaultBaseUrl = () => globalThis.window?.location?.href || globalThis.location?.href || './';

/**
 * @param {string} path
 * @param {string} [baseUrl]
 */
export const resolveAssetUrl = (path, baseUrl = getDefaultBaseUrl()) =>
  new URL(path, baseUrl).toString();

export const resolvePyodideIndexUrl = (baseUrl = getDefaultBaseUrl()) =>
  resolveAssetUrl(PYODIDE_INDEX_URL, baseUrl);

export const resolvePyodideModuleUrl = (baseUrl = getDefaultBaseUrl()) =>
  new URL('pyodide.mjs', resolvePyodideIndexUrl(baseUrl)).toString();

export const resolveLocalDependencyWheelUrls = (baseUrl = getDefaultBaseUrl()) =>
  PYODIDE_LOCAL_WHEELS.map((path) => resolveAssetUrl(path, baseUrl));

/**
 * The URL of `name` next to the page, with the gbdraw wheel's `?v=` token.
 * @param {string} name
 * @param {string} baseUrl
 */
const wheelVersionedUrl = (name, baseUrl) => {
  const url = new URL(name, baseUrl);
  if (GBDRAW_WHEEL_CACHE_BUST) {
    url.searchParams.set('v', GBDRAW_WHEEL_CACHE_BUST);
  }
  return url.toString();
};

export const resolveGbdrawWheelUrl = (baseUrl = getDefaultBaseUrl()) =>
  wheelVersionedUrl(GBDRAW_WHEEL_NAME, baseUrl);

// The gbdraw wheel's sidecar (its runtime inputs digest), which changes with the wheel.
export const resolveRuntimeInputsUrl = (baseUrl = getDefaultBaseUrl()) =>
  wheelVersionedUrl(`${GBDRAW_WHEEL_NAME}${RUNTIME_INPUTS_SIDECAR_SUFFIX}`, baseUrl);

/**
 * The snapshot source of a page whose test server serves a snapshot at
 * `snapshotUrl` (config.js PYODIDE_SNAPSHOT_URL), or the snapshot this browser
 * keeps when it serves none.
 * @param {string | null} snapshotUrl
 * @param {string} baseUrl
 * @returns {PyodideSnapshotSource}
 */
export const pyodideSnapshotSourceFor = (snapshotUrl, baseUrl) => (
  snapshotUrl ? { kind: 'served', folderUrl: resolveAssetUrl(snapshotUrl, baseUrl) } : { kind: 'kept' }
);

// Whether this page has asked for the diagram Worker's boot files: by the
// prefetch, or by a Worker boot (its manifest).
let bootAssetsRequested = false;

/**
 * The diagram Worker's boot manifest for a page at `baseUrl`: the one place
 * that names the URLs the Worker gets and, with them, the files the page
 * prefetches (resolvePyodideBootAssetUrls).
 * @param {string} baseUrl
 * @returns {PyodideAssetManifest}
 */
const pyodideAssetManifestAt = (baseUrl) => ({
  pyodideIndexUrl: resolvePyodideIndexUrl(baseUrl),
  pyodideModuleUrl: resolvePyodideModuleUrl(baseUrl),
  gbdrawWheelUrl: resolveGbdrawWheelUrl(baseUrl),
  localWheelUrls: resolveLocalDependencyWheelUrls(baseUrl),
  runtimeInputsUrl: resolveRuntimeInputsUrl(baseUrl),
  pyodideSnapshotSource: pyodideSnapshotSourceFor(PYODIDE_SNAPSHOT_URL, baseUrl)
});

/**
 * The diagram Worker's boot manifest (its `init` message). The Worker then
 * downloads the boot files itself, so a later prefetch on this page is skipped.
 * @param {string} [baseUrl]
 * @returns {PyodideAssetManifest}
 */
export const buildPyodideAssetManifest = (baseUrl = getDefaultBaseUrl()) => {
  bootAssetsRequested = true;
  return pyodideAssetManifestAt(baseUrl);
};

/**
 * Every file the diagram Worker's boot downloads: the manifest's Pyodide
 * module, dependency wheels, gbdraw wheel and its sidecar (from which every
 * boot keys the snapshot), and the Pyodide runtime files and distribution
 * wheels that the module and its package loader request.
 * @param {string} [baseUrl]
 * @returns {string[]}
 */
export const resolvePyodideBootAssetUrls = (baseUrl = getDefaultBaseUrl()) => {
  const manifest = pyodideAssetManifestAt(baseUrl);
  return [
    manifest.pyodideModuleUrl,
    ...PYODIDE_RUNTIME_FILES.map((file) => new URL(file, manifest.pyodideIndexUrl).toString()),
    ...PYODIDE_RUNTIME_WHEELS.map((path) => resolveAssetUrl(path, baseUrl)),
    ...manifest.localWheelUrls,
    manifest.gbdrawWheelUrl,
    manifest.runtimeInputsUrl
  ];
};

/** @typedef {{ connection?: { saveData?: boolean } }} SaveDataNavigator */

// Two downloads at a time leave the browser's other connections to the host
// (six over HTTP/1.1) free for the files the page loads meanwhile.
const BOOT_ASSET_PREFETCH_LANES = 2;

/**
 * Downloads the diagram Worker's boot files into the HTTP cache once per page,
 * without starting the Worker, so a later first Generate reads them from the
 * cache. The requests use the Worker's URLs at low priority, which the HTTP
 * cache does not key on. A lane stops at its first network error; the Worker
 * requests a file the cache lacks again. Nothing is downloaded when the
 * browser asks to save data, or once a diagram Worker has started booting.
 * Each body is read as a Blob and dropped: the browser keeps a large Blob's
 * bytes in its own storage, so the prefetch leaves nothing in the page's
 * memory. Read as a stream, each chunk became an ArrayBuffer of the page,
 * tens of MiB of garbage that stayed until the page was next collected,
 * often during the Generate that follows (OV-3343).
 */
export const prefetchPyodideBootAssets = () => {
  if (bootAssetsRequested) return;
  bootAssetsRequested = true;
  if (/** @type {SaveDataNavigator} */ (globalThis.navigator).connection?.saveData === true) return;
  const pending = resolvePyodideBootAssetUrls();
  const next = () => {
    const url = pending.shift();
    if (!url) return;
    fetch(url, { priority: 'low' })
      .then((response) => response.blob())
      .then(next, () => {});
  };
  for (let lane = 0; lane < BOOT_ASSET_PREFETCH_LANES; lane += 1) next();
};
