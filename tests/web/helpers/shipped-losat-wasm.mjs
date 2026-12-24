// The shipped LOSAT Wasm files, as a stubbed `fetch` serves them and as a test compiles them. They are stored
// gzip-compressed (`losat.wasm.gz`, `losat-threaded.wasm.gz`); the page expands a fetched file and compiles only the
// module its build records for that file (services/losat-runtime.js `compileLosatWasm`), so a test that runs the
// page's LOSAT loader serves the stored file by its name, whatever the test's Workers then do with the module.
import { readFileSync } from 'node:fs';
import { gunzipSync } from 'node:zlib';

const wasmRoot = new URL('../../../gbdraw/web/wasm/losat/', import.meta.url);
/** @type {Map<string, Uint8Array>} */
const stored = new Map();

/**
 * The module (`losat.wasm` or `losat-threaded.wasm`) whose stored file the URL's last path segment names, with or
 * without its `.gz`.
 * @param {string | URL} url
 */
const moduleName = (url) => {
  const name = new URL(String(url), 'https://example.test/').pathname.split('/').pop()?.replace(/\.gz$/, '');
  if (name !== 'losat.wasm' && name !== 'losat-threaded.wasm') throw new Error(`no shipped LOSAT file named ${name}`);
  return name;
};

/**
 * The stored gzip file of the module the URL names.
 * @param {string | URL} url
 * @returns {Uint8Array}
 */
const storedLosatWasm = (url) => {
  const name = moduleName(url);
  if (!stored.has(name)) stored.set(name, new Uint8Array(readFileSync(new URL(`${name}.gz`, wasmRoot))));
  return /** @type {Uint8Array} */ (stored.get(name));
};

/**
 * The shipped module the URL names (`losat.wasm` or `losat-threaded.wasm`, with or without `.gz`), expanded.
 * @param {string | URL} url
 * @returns {Uint8Array}
 */
export const shippedLosatWasm = (url) => new Uint8Array(gunzipSync(storedLosatWasm(url)));

/**
 * A `fetch` that answers the stored LOSAT file a URL names, as the server sends it.
 * @param {string | URL} url
 */
export const fetchShippedLosatWasm = async (url) => {
  const bytes = storedLosatWasm(url);
  return { ok: true, arrayBuffer: async () => bytes.slice().buffer };
};
