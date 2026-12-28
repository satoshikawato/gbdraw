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
/** @import { KeptSnapshotPresence, PyodideAssetManifest, PyodideSnapshotSource } from './diagram-worker-protocol.js' */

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

/**
 * Where a diagram Worker keeps the snapshot it made
 * (workers/pyodide-snapshot.js keepPyodideSnapshot): one Cache Storage entry,
 * so storage never holds two (the write deletes the cache first) and two tabs
 * that keep one at once leave one whole entry. Its header names the key of
 * the snapshot in its body. `channel` is the BroadcastChannel on which the
 * Worker announces the key it wrote (announceKeptPyodideSnapshot).
 */
export const KEPT_PYODIDE_SNAPSHOT = Object.freeze({
  cache: 'gbdraw-pyodide-snapshot',
  request: new URL('../workers/gbdraw-pyodide-snapshot.bin', import.meta.url).href,
  keyHeader: 'x-gbdraw-snapshot-key',
  channel: 'gbdraw-pyodide-snapshot-kept'
});

/**
 * What a diagram Worker posts on KEPT_PYODIDE_SNAPSHOT.channel once its write
 * of the kept snapshot has resolved.
 * @typedef {object} KeptSnapshotAnnouncement
 * @property {string} key The key of the snapshot it wrote.
 */

/**
 * Tells the other pages of this origin that the kept snapshot now has `key`,
 * so a page whose idle-time check found none, or another key, before this
 * write gives its first Worker this answer instead (checkKeptPyodideSnapshotWhenIdle).
 * Without BroadcastChannel nothing is announced.
 * @param {string} key
 */
export const announceKeptPyodideSnapshot = (key) => {
  if (typeof globalThis.BroadcastChannel !== 'function') return;
  const channel = new BroadcastChannel(KEPT_PYODIDE_SNAPSHOT.channel);
  /** @type {KeptSnapshotAnnouncement} */
  const announcement = { key };
  channel.postMessage(announcement);
  channel.close();
};

/**
 * What this browser keeps where KEPT_PYODIDE_SNAPSHOT lives, from the entry's
 * headers alone: its body is not read.
 * @returns {Promise<KeptSnapshotPresence>}
 */
export const findKeptPyodideSnapshot = async () => {
  try {
    const response = await globalThis.caches.match(KEPT_PYODIDE_SNAPSHOT.request, { cacheName: KEPT_PYODIDE_SNAPSHOT.cache });
    return response ? { found: 'present', key: response.headers.get(KEPT_PYODIDE_SNAPSHOT.keyHeader) } : { found: 'absent' };
  } catch {
    return { found: 'unavailable' };
  }
};

// The check of the kept snapshot that the page's first diagram Worker takes
// (checkKeptPyodideSnapshotWhenIdle), whether a Worker has taken one, and the
// channel that replaces that check's answer with a key another page's Worker
// wrote, open until a Worker takes it.
/** @type {Promise<KeptSnapshotPresence> | null} */
let idleKeptSnapshotCheck = null;
let keptSnapshotCheckTaken = false;
/** @type {BroadcastChannel | null} */
let keptSnapshotAnnouncements = null;

/**
 * Listens on KEPT_PYODIDE_SNAPSHOT.channel: an announced key becomes the
 * answer the first Worker takes, in place of a check that has not started,
 * is still running or has answered. Without BroadcastChannel the check's own
 * answer stays.
 */
const listenForKeptSnapshotAnnouncements = () => {
  if (typeof globalThis.BroadcastChannel !== 'function') return;
  const channel = new BroadcastChannel(KEPT_PYODIDE_SNAPSHOT.channel);
  // Another sender's message on the channel name, of another shape, changes nothing.
  /** @param {MessageEvent<KeptSnapshotAnnouncement | null>} event */
  channel.onmessage = ({ data }) => {
    if (typeof data?.key === 'string') idleKeptSnapshotCheck = Promise.resolve({ found: 'present', key: data.key });
  };
  keptSnapshotAnnouncements = channel;
};

/**
 * Starts, in idle time once the page has loaded, the check of the kept
 * snapshot (findKeptPyodideSnapshot) that the page's first diagram Worker
 * takes, so that Worker need not wait for Cache Storage to open: a first call
 * took seconds in Firefox, and the Worker's boot cannot start before it. The
 * page starts that Worker only at its first use (a chosen file, a loaded
 * Session, a Generate). A snapshot another page of this origin keeps while
 * no Worker has taken the check replaces its answer, from the time this is
 * called (listenForKeptSnapshotAnnouncements). Nothing is checked when a test
 * server serves the snapshot, or once a Worker has taken a check. The app
 * calls it once, when it mounts.
 */
export const checkKeptPyodideSnapshotWhenIdle = () => {
  if (PYODIDE_SNAPSHOT_URL) return;
  listenForKeptSnapshotAnnouncements();
  const check = () => {
    if (!keptSnapshotCheckTaken) idleKeptSnapshotCheck ??= findKeptPyodideSnapshot();
  };
  const whenIdle = () => { (globalThis.requestIdleCallback ?? setTimeout)(check); };
  if (document.readyState === 'complete') whenIdle();
  else globalThis.addEventListener('load', whenIdle, { once: true });
};

/**
 * The snapshot source of the next diagram Worker: none after a Worker of this
 * page failed to restore one (`snapshotAllowed` false), the folder a test
 * server serves at `snapshotUrl` (config.js PYODIDE_SNAPSHOT_URL), or the
 * snapshot this browser keeps, with what the page found there: the first
 * Worker takes the check started in idle time, or starts it; a later Worker
 * checks again, as an earlier one may have kept a snapshot since.
 * @param {string | null} snapshotUrl
 * @param {string} baseUrl
 * @param {boolean} snapshotAllowed
 * @returns {Promise<PyodideSnapshotSource>}
 */
export const pyodideSnapshotSourceFor = async (snapshotUrl, baseUrl, snapshotAllowed) => {
  if (!snapshotAllowed) return { kind: 'none' };
  if (snapshotUrl) return { kind: 'served', folderUrl: resolveAssetUrl(snapshotUrl, baseUrl) };
  const check = idleKeptSnapshotCheck ?? findKeptPyodideSnapshot();
  idleKeptSnapshotCheck = null;
  keptSnapshotCheckTaken = true;
  keptSnapshotAnnouncements?.close();
  keptSnapshotAnnouncements = null;
  return { kind: 'kept', presence: await check };
};

// Whether this page has asked for the diagram Worker's boot files: by the
// prefetch, or by a Worker boot (its manifest).
let bootAssetsRequested = false;

/**
 * The URLs of the diagram Worker's boot manifest for a page at `baseUrl`: the
 * one place that names the URLs the Worker gets and, with them, the files the
 * page prefetches (resolvePyodideBootAssetUrls).
 * @param {string} baseUrl
 * @returns {Omit<PyodideAssetManifest, 'pyodideSnapshotSource'>}
 */
const pyodideBootUrlsAt = (baseUrl) => ({
  pyodideIndexUrl: resolvePyodideIndexUrl(baseUrl),
  pyodideModuleUrl: resolvePyodideModuleUrl(baseUrl),
  gbdrawWheelUrl: resolveGbdrawWheelUrl(baseUrl),
  localWheelUrls: resolveLocalDependencyWheelUrls(baseUrl),
  // The gbdraw wheel's sidecar (its runtime inputs digest), which changes with the wheel.
  runtimeInputsUrl: wheelVersionedUrl(`${GBDRAW_WHEEL_NAME}${RUNTIME_INPUTS_SIDECAR_SUFFIX}`, baseUrl)
});

/**
 * The diagram Worker's boot manifest (its `init` message), with its snapshot
 * source (pyodideSnapshotSourceFor). The Worker then downloads the boot files
 * itself, so a later prefetch on this page is skipped.
 * @param {boolean} snapshotAllowed false after a Worker of this page failed to restore a snapshot.
 * @param {string} [baseUrl]
 * @returns {Promise<PyodideAssetManifest>}
 */
export const buildPyodideAssetManifest = async (snapshotAllowed, baseUrl = getDefaultBaseUrl()) => {
  bootAssetsRequested = true;
  return {
    ...pyodideBootUrlsAt(baseUrl),
    pyodideSnapshotSource: await pyodideSnapshotSourceFor(PYODIDE_SNAPSHOT_URL, baseUrl, snapshotAllowed)
  };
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
  const manifest = pyodideBootUrlsAt(baseUrl);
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
