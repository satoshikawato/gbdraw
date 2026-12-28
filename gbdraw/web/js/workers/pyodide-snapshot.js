// @ts-check
// The diagram Worker's package recipe (runtimeWheelDownloads and
// installRuntimePackages), which its cold boot and
// tools/build_pyodide_snapshot.mjs both run, and the Pyodide memory
// snapshot of that runtime: the Wasm memory of a runtime that already holds the
// packages, the gbdraw wheel and the imported Worker helpers, so a Worker
// restores it instead of installing them (about 0.5 s instead of 5 s). A
// Worker restores one of two sources (PyodideSnapshotSource): the snapshot
// this browser keeps, which the first cold boot on an address makes
// (keepPyodideSnapshot), or the files a test server serves
// (docs/internal/SELECTIVE_CI.md, "Pyodide snapshot"; config.js
// PYODIDE_SNAPSHOT_URL). Both restore through one path (pendingSnapshot), and
// the Worker boots cold whenever there is none or a restore fails.
//
// Pyodide 0.29's makeMemorySnapshot() keeps only the Wasm memory. Two things
// live outside it and this module carries them in state.json and fs.bin:
//   1. the side modules (.so) loadPackage linked: their code, their function
//      table slots, the GOT globals and the dynamic-linker tables (LDSO);
//      without them the first numpy call traps ("table index is out of bounds");
//   2. MEMFS (site-packages files), which a later import or a package-data
//      read needs.
// The restore re-instantiates each side module at its recorded memory and
// table base, puts the snapshot bytes of its data region back, and rebuilds
// the table slots and GOT values. It uses Emscripten internals that Pyodide
// exports on its module (LDSO, GOT, GOTHandler, getDylinkMetadata, wasmTable,
// newDSO, mergeLibSymbols, setWasmTableEntry, updateTableMap) and the dlopen
// handle layout (HANDLE_OFFSETS): a Pyodide upgrade must rebuild and verify it.
//
// This module loads no runtime and has no Python runner of its own; the
// Worker and tools/build_pyodide_snapshot.mjs load the runtime and pass it in,
// with the runner finishSnapshotBoot runs the helper source through.

import { sha256Hex } from '../services/byte-utils.js';
import { diagnosticError } from '../utils/error-normalization.js';
import { PYODIDE_RUNTIME_WHEELS } from '../config.js';
import { KEPT_PYODIDE_SNAPSHOT, announceKeptPyodideSnapshot } from '../services/pyodide-assets.js';

/**
 * The version of the recipe and of the snapshot files. It is part of the
 * validity key, so an older snapshot cannot restore. Raise it with a change to
 * any step that makes or reads a snapshot: the cold boot before the capture
 * (the Pyodide load with `_makeSnapshot` and installRuntimePackages, which the
 * diagram Worker's initializeRuntime and main in
 * tools/build_pyodide_snapshot.mjs both run, then finishSnapshotBoot, the one
 * place the rest of the recipe lives: the helpers and a garbage collection in
 * one call, and capturePyodideSnapshot), the kept entry's layout
 * (keepPyodideSnapshot) and the restore. The helper source and the wheels need
 * no change here: the key holds them (pyodideSnapshotKey).
 */
const PYODIDE_SNAPSHOT_FORMAT = 4;

/** How long one snapshot input may take to download before the Worker boots cold. */
const SNAPSHOT_FETCH_TIMEOUT_MS = 60_000;

/**
 * The kept entry's body: KEPT_HEADER_WORDS little-endian u32 (the format and
 * the lengths of memory, files and state.json), then those three parts. The
 * memory starts at a multiple of 4 bytes, as Pyodide reads it as u32 words.
 */
const KEPT_HEADER_WORDS = 4;

/** @import { PyodideSnapshotSource } from '../services/diagram-worker-protocol.js' */

/** The files of one snapshot, by role. */
export const PYODIDE_SNAPSHOT_FILES = Object.freeze({
  memory: 'snapshot.bin',
  state: 'state.json',
  files: 'fs.bin'
});

// Emscripten's dlopen handle (`struct dso`): byte offsets of its fields.
const HANDLE_OFFSETS = Object.freeze({ allocated: 8, memAddr: 12, memSize: 16, tableAddr: 20, tableSize: 24 });

/** @typedef {(...args: unknown[]) => unknown} WasmFunction */
/**
 * Emscripten's record of one loaded library.
 * @typedef {object} DynamicLibrary
 * @property {Record<string, unknown>} exports
 * @property {boolean} [global]
 * @property {number} [refcount]
 */
/**
 * @typedef {object} EmscriptenFs
 * @property {(path: string) => string[]} readdir
 * @property {(path: string) => { mode: number, size: number }} stat
 * @property {(mode: number) => boolean} isDir
 * @property {(path: string) => Uint8Array} readFile
 * @property {(path: string, flags: 'r') => unknown} open
 * @property {(stream: unknown, buffer: Uint8Array, offset: number, length: number, position: number) => number} read
 * @property {(stream: unknown) => void} close
 * @property {(path: string) => void} mkdirTree
 * @property {(path: string, data: Uint8Array, options: { canOwn: boolean }) => void} writeFile
 */
/**
 * The Emscripten internals Pyodide 0.29 exports on `pyodide._module`.
 * @typedef {object} EmscriptenModule
 * @property {Int8Array} HEAP8
 * @property {Uint32Array} HEAPU32
 * @property {EmscriptenFs} FS
 * @property {WebAssembly.Table} wasmTable
 * @property {{ loadedLibsByName: Record<string, DynamicLibrary>, loadedLibsByHandle: Record<string, DynamicLibrary> }} LDSO
 * @property {Record<string, WebAssembly.Global>} GOT
 * @property {ProxyHandler<object>} GOTHandler
 * @property {(binary: Uint8Array) => { tableSize: number, memorySize: number }} getDylinkMetadata
 * @property {(symbol: string) => { sym: WasmFunction | undefined }} resolveGlobalSymbol
 * @property {(name: string, handle: undefined, state: string) => DynamicLibrary} newDSO
 * @property {(exports: Record<string, unknown>, name: string) => void} mergeLibSymbols
 * @property {(index: number, fn: unknown) => void} setWasmTableEntry
 * @property {(fn: WasmFunction) => number} getFunctionAddress
 * @property {(offset: number, count: number) => void} updateTableMap
 */
/**
 * The part of a Pyodide runtime the snapshot reads and writes.
 * @typedef {object} PyodideRuntime
 * @property {EmscriptenModule} _module
 * @property {{ sitePackages?: string, config: Record<string, unknown> } & Record<string, unknown>} _api
 * @property {Record<string, string>} loadedPackages
 * @property {(options: { serializer: (value: unknown) => HolderDescriptor }) => Uint8Array} makeMemorySnapshot
 */
/**
 * The part of a Pyodide runtime the package recipe uses.
 * @typedef {object} PyodideInstaller
 * @property {(names: string[]) => Promise<unknown>} loadPackage
 * @property {(name: 'micropip') => { install: (requirements: string[]) => Promise<unknown> }} pyimport
 * @property {Pick<EmscriptenFs, 'mkdirTree' | 'writeFile'> & { unlink: (path: string) => void, rmdir: (path: string) => void }} FS
 */
/**
 * One wheel the recipe installs. `source` is its URL (the Worker) or file
 * path (the snapshot builder); the last path segment is the wheel's file name.
 * @typedef {object} RuntimeWheel
 * @property {string} source
 * @property {Promise<Uint8Array> | Uint8Array} bytes
 */
/**
 * The wheels the recipe installs, by role.
 * @typedef {object} RuntimeWheels
 * @property {readonly RuntimeWheel[]} localWheels the dependency wheels, in recipe order.
 * @property {RuntimeWheel} gbdrawWheel the gbdraw browser wheel, installed last.
 */
/**
 * Where a JS object that Python still references lives: a named property of
 * globalThis, of the public Pyodide API or of its internal API, or the holder
 * itself. A null holder restores as null.
 * @typedef {{ holder: 'public' | 'api' | 'global' | null, name?: string }} HolderDescriptor
 */
/**
 * @typedef {object} SideModule
 * @property {string} name
 * @property {number[]} handles
 * @property {boolean} global
 * @property {number} memoryBase
 * @property {number} memorySize
 * @property {number} tableBase
 * @property {number} tableSize
 */
/**
 * state.json: the validity key and the dynamic-linker state.
 * @typedef {object} PyodideSnapshotState
 * @property {string} key See pyodideSnapshotKey.
 * @property {SideModule[]} libs
 * @property {Array<[number, string, string]>} extraSlots Table slots outside the side modules' ranges: [index, library, export].
 * @property {number[]} unknownSlots
 * @property {Record<string, number>} got
 * @property {number} tableLength
 * @property {number} firstLibTable
 * @property {Record<string, string>} loadedPackages
 * @property {string[]} unknownHiwire JS references no holder names; a
 *   snapshot that has one, or an entry in unknownSlots, does not restore.
 */

/**
 * A snapshot that cannot be made or restored: a Worker start failure, after
 * which the page starts a Worker that boots cold.
 * @param {string} detail
 */
const snapshotFailure = (detail) => diagnosticError(
  'WORKER_INIT', { reason: 'pyodide-snapshot', detail }, { stage: 'initialization' }
);

/**
 * The detail of a snapshot failure, or null for any other error, which is an
 * ordinary Worker start failure (OV-1021).
 * @param {unknown} error
 * @returns {string | null}
 */
export const pyodideSnapshotFailureDetail = (error) => {
  const context = /** @type {{ context?: { reason?: unknown, detail?: unknown } } | null} */ (error)?.context;
  return context?.reason === 'pyodide-snapshot' ? String(context.detail || 'unknown') : null;
};

/**
 * Runs one step of a snapshot restore: whatever it throws is a snapshot failure.
 * @template T
 * @param {() => T | Promise<T>} step
 * @returns {Promise<T>}
 */
export const pyodideSnapshotStep = async (step) => {
  try {
    return await step();
  } catch (error) {
    if (pyodideSnapshotFailureDetail(error) !== null) throw error;
    throw snapshotFailure(String(/** @type {{ message?: unknown } | null} */ (error)?.message || error));
  }
};

const textEncoder = new TextEncoder();
const textDecoder = new TextDecoder();

/** @param {string} urlOrPath */
const fileName = (urlOrPath) => urlOrPath.split(/[?#]/, 1)[0].split('/').pop() || '';

/**
 * The Pyodide distribution packages the recipe loads by name before micropip
 * runs: micropip and what the dependency wheels require from the
 * distribution (pandas' tzdata). Each name is the name field of its wheel's
 * file name (PEP 427).
 */
const DISTRIBUTION_PACKAGES = Object.freeze(PYODIDE_RUNTIME_WHEELS.map((path) => fileName(path).split('-', 1)[0]));

/** Where the recipe writes the wheels micropip installs (`emfs:` paths). */
const WHEEL_FOLDER = '/tmp/gbdraw-runtime-wheels';

/**
 * Starts downloading one wheel. A download that fails, by its HTTP status or
 * on the network, rejects with an error that names the wheel. The rejection is
 * marked observed here: a consumer awaits the download only when the recipe or
 * the snapshot check needs it, and another download may fail first.
 * @param {string} source
 * @param {string} label
 * @returns {RuntimeWheel}
 */
const wheelDownload = (source, label) => {
  /** @returns {Promise<Uint8Array | string>} The bytes, or why there are none. */
  const read = async () => {
    try {
      const response = await fetch(source);
      return response.ok ? new Uint8Array(await response.arrayBuffer()) : String(response.status);
    } catch (error) {
      return String(error);
    }
  };
  const bytes = read().then((result) => {
    if (typeof result === 'string') throw new Error(`Missing packaged asset: ${label} (${result}) at ${source}`);
    return result;
  });
  bytes.catch(() => {});
  return { source, bytes };
};

/**
 * Starts downloading the wheels the recipe installs from the page's server,
 * all at once.
 * @param {{ localWheelUrls: readonly string[], gbdrawWheelUrl: string }} urls
 * @returns {RuntimeWheels}
 */
export const runtimeWheelDownloads = ({ localWheelUrls, gbdrawWheelUrl }) => ({
  localWheels: localWheelUrls.map((url, index) => wheelDownload(url, `Pyodide dependency wheel #${index + 1}`)),
  gbdrawWheel: wheelDownload(gbdrawWheelUrl, 'gbdraw browser wheel')
});

/**
 * Installs the diagram Worker's packages: the distribution packages
 * (DISTRIBUTION_PACKAGES), then the dependency wheels and the gbdraw wheel
 * in one micropip call from the Emscripten file system. micropip raises on
 * any failure. A Worker's cold boot and the snapshot builder both run it, so
 * a snapshot holds what a cold boot installs.
 * @param {PyodideInstaller} pyodide
 * @param {{ wheels: RuntimeWheels, beforeInstall?: (wheels: readonly RuntimeWheel[]) => Promise<void> }} inputs
 *   beforeInstall runs once micropip is loaded, with the wheels in install order (the dependency wheels, then the
 *   gbdraw wheel).
 */
export const installRuntimePackages = async (pyodide, { wheels, beforeInstall }) => {
  await pyodide.loadPackage([...DISTRIBUTION_PACKAGES]);
  const micropip = pyodide.pyimport('micropip');
  const installOrder = [...wheels.localWheels, wheels.gbdrawWheel];
  await beforeInstall?.(installOrder);
  const files = await Promise.all(installOrder.map(async ({ source, bytes }) => (
    /** @type {const} */ ([`${WHEEL_FOLDER}/${fileName(source)}`, await bytes])
  )));
  /** @type {string[]} */
  const written = [];
  const removeWheelFiles = () => {
    written.forEach((path) => pyodide.FS.unlink(path));
    pyodide.FS.rmdir(WHEEL_FOLDER);
  };
  pyodide.FS.mkdirTree(WHEEL_FOLDER);
  try {
    files.forEach(([path, data]) => {
      pyodide.FS.writeFile(path, data, { canOwn: true });
      written.push(path);
    });
    await micropip.install(files.map(([path]) => `emfs:${path}`));
  } catch (error) {
    // The install's error is the one to report, whatever the cleanup meets.
    try { removeWheelFiles(); } catch { /* the folder stays in /tmp */ }
    throw error;
  }
  removeWheelFiles();
};

/**
 * The WebAssembly engine a snapshot belongs to: with JSPI
 * (WebAssembly.Suspending) Pyodide adds a function table entry at start, so a
 * snapshot made with JSPI does not restore without it, and the other way round.
 * @returns {'jspi' | 'no-jspi'}
 */
export const snapshotEngine = () => (
  typeof (/** @type {Record<string, unknown>} */ (/** @type {unknown} */ (WebAssembly))).Suspending === 'function'
    ? 'jspi' : 'no-jspi'
);

/**
 * What a snapshot depends on besides the Pyodide build (whose BUILD_ID
 * makeMemorySnapshot writes into snapshot.bin and Pyodide checks on restore):
 * PYODIDE_SNAPSHOT_FORMAT, the engine (snapshotEngine), the runtime inputs
 * digest of the gbdraw wheel's sidecar (runtimeInputsDigestOf: the Pyodide
 * folder, the dependency wheels and the gbdraw wheel, by name and bytes) and
 * the helper source the runtime ran before the capture (PYTHON_HELPERS of
 * app/python-helpers.js, as the caller imported it). No wheel is downloaded
 * to compute it.
 * @param {{ runtimeInputs: string, engine: string, helpers: string }} inputs
 * @returns {Promise<string>} Hex SHA-256.
 */
export const pyodideSnapshotKey = async ({ runtimeInputs, engine, helpers }) => {
  const helperBytes = textEncoder.encode(helpers);
  const header = textEncoder.encode(`${JSON.stringify({
    format: PYODIDE_SNAPSHOT_FORMAT, engine, runtimeInputs, helpers: helperBytes.length
  })}\n`);
  const bytes = new Uint8Array(header.length + helperBytes.length);
  bytes.set(header);
  bytes.set(helperBytes, header.length);
  return sha256Hex(bytes);
};

/**
 * @param {EmscriptenFs} FS
 * @param {string} root
 * @param {string[]} [out]
 * @returns {string[]}
 */
const walkFiles = (FS, root, out = []) => {
  FS.readdir(root).forEach((entry) => {
    if (entry === '.' || entry === '..') return;
    const path = `${root}/${entry}`;
    if (FS.isDir(FS.stat(path).mode)) walkFiles(FS, path, out);
    else out.push(path);
  });
  return out;
};

// fs.bin: a little-endian u32 header length, a JSON header of [path, size]
// pairs, then the file bytes in header order. The bundle is sized from
// FS.stat and each file is read straight into it, so no file is copied twice.
/** @param {EmscriptenFs} FS @param {string[]} paths */
const packFiles = (FS, paths) => {
  const sizes = paths.map((path) => FS.stat(path).size);
  const header = textEncoder.encode(JSON.stringify(paths.map((path, i) => [path, sizes[i]])));
  const out = new Uint8Array(4 + header.length + sizes.reduce((sum, size) => sum + size, 0));
  new DataView(out.buffer).setUint32(0, header.length, true);
  out.set(header, 4);
  let offset = 4 + header.length;
  paths.forEach((path, i) => {
    const stream = FS.open(path, 'r');
    try {
      if (FS.read(stream, out, offset, sizes[i], 0) !== sizes[i]) throw snapshotFailure(`Short read of ${path}`);
    } finally {
      FS.close(stream);
    }
    offset += sizes[i];
  });
  return out;
};

/**
 * @param {EmscriptenFs} FS
 * @param {Uint8Array} bundle
 * @returns {Map<string, Uint8Array>} The written files, as views of the bundle.
 */
const unpackFiles = (FS, bundle) => {
  const headerLength = new DataView(bundle.buffer, bundle.byteOffset, bundle.byteLength).getUint32(0, true);
  /** @type {Array<[string, number]>} */
  const entries = JSON.parse(textDecoder.decode(bundle.subarray(4, 4 + headerLength)));
  let offset = 4 + headerLength;
  /** @type {Map<string, Uint8Array>} */
  const files = new Map();
  entries.forEach(([path, size]) => {
    const data = bundle.subarray(offset, offset + size);
    offset += size;
    FS.mkdirTree(path.slice(0, path.lastIndexOf('/')));
    FS.writeFile(path, data, { canOwn: false });
    files.set(path, data);
  });
  return files;
};

/**
 * A snapshot restores only when every table slot and every JS reference it
 * holds has a recorded owner.
 * @param {PyodideSnapshotState} state
 */
const assertRestorable = (state) => {
  if (state.unknownSlots.length || state.unknownHiwire.length) {
    throw snapshotFailure(`Pyodide snapshot holds ${state.unknownSlots.length} table slots and `
      + `${state.unknownHiwire.length} JS references it cannot restore: ${state.unknownHiwire.slice(0, 3).join('; ')}`);
  }
};

/** @param {PyodideRuntime} pyodide @returns {Array<[Exclude<HolderDescriptor['holder'], null>, unknown]>} */
const namedHolders = (pyodide) => [['public', pyodide], ['api', pyodide._api], ['global', globalThis]];

/**
 * @param {PyodideRuntime} pyodide
 * @param {unknown} value
 * @param {string[]} unknown Collects the values no holder names.
 * @returns {HolderDescriptor}
 */
const describeHeldObject = (pyodide, value, unknown) => {
  const holders = namedHolders(pyodide);
  for (const [holder, object] of holders) {
    if (value === object) return { holder };
  }
  for (const [holder, object] of holders) {
    if (!object || typeof object !== 'object') continue;
    for (const name of Object.getOwnPropertyNames(object)) {
      let property;
      try { property = /** @type {Record<string, unknown>} */ (object)[name]; } catch { continue; }
      if (property === value) return { holder, name };
    }
  }
  unknown.push(`${typeof value} ${String(value).slice(0, 60)}`);
  return { holder: null };
};

/**
 * Records the dynamic-linker state, the site-packages files and the Wasm
 * memory of a runtime loaded with `_makeSnapshot: true`. The caller has
 * finished its setup and collected Python garbage.
 * @param {PyodideRuntime} pyodide
 * @param {string} key See pyodideSnapshotKey.
 * @returns {PyodideSnapshotParts}
 */
export const capturePyodideSnapshot = (pyodide, key) => {
  const M = pyodide._module;
  const { LDSO } = M;
  /** @type {Map<DynamicLibrary, number[]>} */
  const handlesByLibrary = new Map();
  Object.entries(LDSO.loadedLibsByHandle).forEach(([handle, library]) => {
    handlesByLibrary.set(library, [...(handlesByLibrary.get(library) || []), Number(handle)]);
  });
  /** @type {SideModule[]} */
  const libs = [];
  Object.entries(LDSO.loadedLibsByName).forEach(([name, library]) => {
    if (name === '__main__') return;
    const handles = handlesByLibrary.get(library) || [];
    const handle = handles.find((h) => M.HEAP8[h + HANDLE_OFFSETS.allocated] === 1);
    if (handle === undefined) throw snapshotFailure(`No dlopen handle records the bases of ${name}`);
    /** @param {number} offset */
    const u32 = (offset) => M.HEAPU32[(handle + offset) >>> 2];
    libs.push({
      name, handles, global: Boolean(library.global),
      memoryBase: u32(HANDLE_OFFSETS.memAddr), memorySize: u32(HANDLE_OFFSETS.memSize),
      tableBase: u32(HANDLE_OFFSETS.tableAddr), tableSize: u32(HANDLE_OFFSETS.tableSize)
    });
  });
  // Every table slot outside the side modules' own ranges that holds a
  // side-module export (GOT.func and dlsym slots), by identity.
  /** @type {Map<unknown, [string, string]>} */
  const owners = new Map();
  libs.forEach((lib) => {
    Object.entries(LDSO.loadedLibsByName[lib.name].exports || {}).forEach(([symbol, value]) => {
      if (typeof value === 'function' && !owners.has(value)) owners.set(value, [lib.name, symbol]);
    });
  });
  /** @param {number} index */
  const inLibraryRange = (index) => libs.some((lib) => index >= lib.tableBase && index < lib.tableBase + lib.tableSize);
  const tabled = libs.filter((lib) => lib.tableSize > 0);
  const firstLibTable = tabled.length ? Math.min(...tabled.map((lib) => lib.tableBase)) : M.wasmTable.length;
  /** @type {Array<[number, string, string]>} */
  const extraSlots = [];
  /** @type {number[]} */
  const unknownSlots = [];
  for (let index = firstLibTable; index < M.wasmTable.length; index += 1) {
    if (inLibraryRange(index)) continue;
    const fn = M.wasmTable.get(index);
    if (!fn) continue;
    const owner = owners.get(fn);
    if (owner) extraSlots.push([index, ...owner]);
    else unknownSlots.push(index);
  }
  /** @type {Record<string, number>} */
  const got = {};
  Object.entries(M.GOT).forEach(([symbol, global]) => { got[symbol] = Number(global.value); });
  const files = packFiles(M.FS, walkFiles(M.FS, pyodide._api.sitePackages || '/lib/python3.13/site-packages'));

  // Pyodide 0.29 serializes hiwire slot 6 (pyodide.loadedPackages) only while
  // it is empty, and loadPackage fills it: empty it around the call.
  const loaded = pyodide.loadedPackages;
  const loadedPackages = { ...loaded };
  Object.keys(loaded).forEach((name) => { delete loaded[name]; });
  /** @type {string[]} */
  const unknownHiwire = [];
  let memory;
  try {
    memory = pyodide.makeMemorySnapshot({ serializer: (value) => describeHeldObject(pyodide, value, unknownHiwire) });
  } finally {
    Object.assign(loaded, loadedPackages);
  }
  /** @type {PyodideSnapshotState} */
  const state = {
    key, libs, extraSlots, unknownSlots, got, tableLength: M.wasmTable.length, firstLibTable,
    loadedPackages, unknownHiwire
  };
  assertRestorable(state);
  return { memory, state, files };
};

/**
 * The end of a cold boot that makes a snapshot, for the Worker and the
 * snapshot builder alike: the helper source and a garbage collection in one
 * call of `runSource` (the caller's Python runner), so the copied memory holds
 * no garbage the helpers left, then capturePyodideSnapshot. An error of the
 * helpers is thrown; a failed capture returns no snapshot and its error,
 * because the runtime is whole either way (the capture only copies memory).
 * @param {PyodideRuntime} pyodide Loaded with `_makeSnapshot: true`, its packages installed (installRuntimePackages).
 * @param {string} key See pyodideSnapshotKey; made from `helpers`.
 * @param {string} helpers
 * @param {(source: string) => Promise<unknown>} runSource
 * @returns {Promise<{ snapshot: PyodideSnapshotParts, error: null } | { snapshot: null, error: unknown }>}
 */
export const finishSnapshotBoot = async (pyodide, key, helpers, runSource) => {
  await runSource(`${helpers}\nimport gc\ngc.collect()\n`);
  try {
    return { snapshot: capturePyodideSnapshot(pyodide, key), error: null };
  } catch (error) {
    return { snapshot: null, error };
  }
};

/**
 * @param {EmscriptenModule} M
 * @param {Uint8Array} binary
 * @param {SideModule} lib
 */
const instantiateSideModule = async (M, binary, lib) => {
  const metadata = M.getDylinkMetadata(binary);
  const wasmImports = /** @type {Record<string, unknown>} */ (M.LDSO.loadedLibsByName.__main__.exports);
  const { memoryBase, tableBase } = lib;
  if (metadata.tableSize !== lib.tableSize || metadata.memorySize !== lib.memorySize) {
    throw snapshotFailure(`Dylink metadata of ${lib.name} differs from the snapshot`);
  }
  if (metadata.tableSize) {
    if (M.wasmTable.length > tableBase) {
      throw snapshotFailure(`Table already longer (${M.wasmTable.length}) than ${lib.name}'s base ${tableBase}`);
    }
    if (M.wasmTable.length < tableBase) M.wasmTable.grow(tableBase - M.wasmTable.length);
    M.wasmTable.grow(metadata.tableSize);
  }
  /** @type {Record<string, unknown> | null} */
  const localScope = lib.global ? null : {};
  /** @type {Record<string, unknown>} */
  let moduleExports = {};
  /** @param {string} symbol @returns {WasmFunction | undefined} */
  const resolveSymbol = (symbol) => {
    const resolved = M.resolveGlobalSymbol(symbol).sym || localScope?.[symbol] || moduleExports[symbol];
    return typeof resolved === 'function' ? /** @type {WasmFunction} */ (resolved) : undefined;
  };
  /** @type {Record<string, unknown>} */
  const stubs = {};
  const env = new Proxy(stubs, {
    get(target, property) {
      if (typeof property !== 'string') return undefined;
      if (property === '__memory_base') return memoryBase;
      if (property === '__table_base') return tableBase;
      const imported = /** @type {{ stub?: boolean } | undefined} */ (wasmImports[property]);
      if (property in wasmImports && !imported?.stub) return imported;
      if (!(property in target)) {
        /** @type {WasmFunction | undefined} */
        let resolved;
        target[property] = (/** @type {unknown[]} */ ...args) => {
          resolved ||= resolveSymbol(property);
          if (!resolved) throw snapshotFailure(`Dynamic linking error: cannot resolve symbol ${property}`);
          return resolved(...args);
        };
      }
      return target[property];
    }
  });
  // Proxies resolve each import by name when the module asks for it.
  const imports = /** @type {WebAssembly.Imports} */ (/** @type {unknown} */ ({
    'GOT.mem': new Proxy({}, M.GOTHandler),
    'GOT.func': new Proxy({}, M.GOTHandler),
    env,
    wasi_snapshot_preview1: env
  }));
  const { instance } = await WebAssembly.instantiate(/** @type {Uint8Array<ArrayBuffer>} */ (binary), imports);
  // Relocate the exports without updateGOT (its addFunction calls would add
  // table slots in another order); the GOT values come from the snapshot.
  moduleExports = {};
  Object.entries(instance.exports).forEach(([name, value]) => {
    const raw = value instanceof WebAssembly.Global ? value.value : value;
    moduleExports[name] = typeof raw === 'number' ? raw + memoryBase : raw;
  });
  if ('__start_em_asm' in moduleExports || Object.keys(moduleExports).some((name) => name.startsWith('__em_js__'))) {
    throw snapshotFailure(`${lib.name} uses EM_ASM/EM_JS, which the snapshot restore does not support`);
  }
  // __wasm_apply_data_relocs and __wasm_call_ctors stay uncalled: their
  // effects are in the snapshot memory. Instantiation rewrote the data
  // segments; the caller puts the snapshot bytes back.
  const library = M.newDSO(lib.name, undefined, 'loading');
  library.refcount = Infinity;
  library.global = lib.global;
  if (library.global) M.mergeLibSymbols(moduleExports, lib.name);
  library.exports = moduleExports;
  lib.handles.forEach((handle) => { M.LDSO.loadedLibsByHandle[handle] = library; });
};

/**
 * @param {string} url
 * @returns {Promise<Uint8Array>}
 */
const fetchBytes = async (url) => {
  try {
    const response = await fetch(url, { signal: AbortSignal.timeout(SNAPSHOT_FETCH_TIMEOUT_MS) });
    if (!response.ok) throw snapshotFailure(`Pyodide snapshot input missing (${response.status}) at ${url}`);
    return new Uint8Array(await response.arrayBuffer());
  } catch (error) {
    if (error instanceof DOMException && error.name === 'TimeoutError') {
      throw snapshotFailure(`Pyodide snapshot input took longer than ${SNAPSHOT_FETCH_TIMEOUT_MS / 1000} s at ${url}`);
    }
    throw error;
  }
};

/**
 * The runtime inputs digest in the gbdraw wheel's sidecar, whose whole text
 * is that digest in hex and a newline (gbdraw/_build_support.py
 * write_runtime_inputs_digest). Any other text, such as an older form of the
 * sidecar, holds no digest: it throws, and no key is made from it.
 * @param {Uint8Array} sidecar
 * @param {string} where The sidecar's URL or path.
 * @returns {string}
 */
const runtimeInputsDigestOf = (sidecar, where) => {
  const match = /^([0-9a-f]{64})\n$/.exec(textDecoder.decode(sidecar));
  if (!match) throw snapshotFailure(`No runtime inputs digest at ${where}`);
  return match[1];
};

/**
 * The key (pyodideSnapshotKey) of a snapshot of this engine, from the bytes of
 * the gbdraw wheel's sidecar and the helper source the runtime ran: the one
 * derivation the Worker and tools/build_pyodide_snapshot.mjs both use. It
 * throws when the sidecar holds no runtime inputs digest.
 * @param {{ sidecar: Uint8Array, helpers: string, where: string }} inputs `where`: the sidecar's URL or path.
 * @returns {Promise<string>}
 */
export const pyodideSnapshotKeyOf = async ({ sidecar, helpers, where }) => pyodideSnapshotKey({
  runtimeInputs: runtimeInputsDigestOf(sidecar, where), engine: snapshotEngine(), helpers
});

/**
 * The key of the snapshot this Worker restores or makes (pyodideSnapshotKeyOf):
 * from the gbdraw wheel's sidecar and the helper source the Worker runs. The
 * sidecar is requested as the gbdraw wheel is, with its `?v=` token and the
 * same HTTP caching, so the key describes the wheel this Worker installs, and
 * the page's boot file prefetch (services/pyodide-assets.js) serves it from
 * the HTTP cache. It throws when the sidecar is missing or holds no digest.
 * @param {string} runtimeInputsUrl
 * @param {string} helpers
 * @returns {Promise<string>}
 */
export const expectedPyodideSnapshotKey = async (runtimeInputsUrl, helpers) => pyodideSnapshotKeyOf({
  sidecar: await fetchBytes(runtimeInputsUrl), helpers, where: runtimeInputsUrl
});

/**
 * Why a snapshot whose key is not this Worker's is refused: its recipe
 * (PYODIDE_SNAPSHOT_FORMAT), runtime inputs (the sidecar's digest), engine
 * (snapshotEngine) or helper source differs (pyodideSnapshotKey).
 */
export const PYODIDE_SNAPSHOT_KEY_MISMATCH = 'Pyodide snapshot was made from another recipe, runtime, engine or helper source';

/**
 * One snapshot, from either source or from capturePyodideSnapshot.
 * @typedef {object} PyodideSnapshotParts
 * @property {Uint8Array} memory snapshot.bin
 * @property {PyodideSnapshotState} state state.json
 * @property {Uint8Array} files fs.bin
 */

/**
 * The checks every snapshot passes before it restores: its key is the one
 * this Worker expects, and it holds nothing it cannot restore.
 * @param {PyodideSnapshotState} state
 * @param {string} key
 */
const checkSnapshotState = (state, key) => {
  if (state.key !== key) throw snapshotFailure(PYODIDE_SNAPSHOT_KEY_MISMATCH);
  assertRestorable(state);
};

/**
 * The test server's snapshot in `folderUrl`. state.json is fetched and checked
 * first, so a missing, blocked or stale snapshot fails before the large files
 * download.
 * @param {string} folderUrl
 * @param {string} key
 * @returns {Promise<PyodideSnapshotParts>}
 */
const readServedSnapshot = async (folderUrl, key) => {
  /** @param {string} name */
  const file = (name) => new URL(name, folderUrl.endsWith('/') ? folderUrl : `${folderUrl}/`).toString();
  /** @type {PyodideSnapshotState} */
  const state = JSON.parse(textDecoder.decode(await fetchBytes(file(PYODIDE_SNAPSHOT_FILES.state))));
  checkSnapshotState(state, key);
  const [memory, files] = await Promise.all([
    fetchBytes(file(PYODIDE_SNAPSHOT_FILES.memory)), fetchBytes(file(PYODIDE_SNAPSHOT_FILES.files))
  ]);
  return { memory, state, files };
};

/** Deletes the snapshot this browser keeps, if any. */
export const forgetKeptPyodideSnapshot = async () => {
  try {
    await globalThis.caches?.delete(KEPT_PYODIDE_SNAPSHOT.cache);
  } catch {
    // No Cache Storage here: nothing is kept.
  }
};

/**
 * The parts of a kept entry's body (KEPT_HEADER_WORDS); memory and files are
 * views of `body`.
 * @param {Uint8Array} body
 * @returns {PyodideSnapshotParts}
 */
const splitKeptSnapshot = (body) => {
  const headerBytes = KEPT_HEADER_WORDS * 4;
  if (body.byteLength < headerBytes) throw snapshotFailure('The kept Pyodide snapshot is truncated');
  const header = new DataView(body.buffer, body.byteOffset, headerBytes);
  const [format, memoryLength, filesLength] = [0, 1, 2].map((word) => header.getUint32(word * 4, true));
  const filesEnd = headerBytes + memoryLength + filesLength;
  if (format !== PYODIDE_SNAPSHOT_FORMAT || filesEnd + header.getUint32(12, true) !== body.byteLength) {
    throw snapshotFailure('The kept Pyodide snapshot is truncated or of another format');
  }
  return {
    memory: body.subarray(headerBytes, headerBytes + memoryLength),
    files: body.subarray(headerBytes + memoryLength, filesEnd),
    state: JSON.parse(textDecoder.decode(body.subarray(filesEnd)))
  };
};

/**
 * The snapshot this browser keeps, when its key is `key`: its parts, `null`
 * when none is usable, or 'unavailable' when Cache Storage refuses to be read
 * (a private window, for example), so the Worker makes none it cannot keep.
 * An entry of another key is deleted unread; a damaged one is deleted.
 * @param {string} key
 * @returns {Promise<PyodideSnapshotParts | null | 'unavailable'>}
 */
const readKeptSnapshot = async (key) => {
  /** @type {Response | undefined} */
  let response;
  try {
    response = await globalThis.caches?.match(KEPT_PYODIDE_SNAPSHOT.request, { cacheName: KEPT_PYODIDE_SNAPSHOT.cache });
  } catch {
    return 'unavailable';
  }
  if (!response) return null;
  try {
    if (response.headers.get(KEPT_PYODIDE_SNAPSHOT.keyHeader) !== key) throw snapshotFailure('another key');
    const parts = splitKeptSnapshot(new Uint8Array(await response.arrayBuffer()));
    checkSnapshotState(parts.state, key);
    return parts;
  } catch {
    await forgetKeptPyodideSnapshot();
    return null;
  }
};

/**
 * Deletes the kept entry, so the origin holds at most one, and answers
 * whether the storage estimate then leaves room for `size` bytes.
 * @param {number} size
 * @returns {Promise<boolean>}
 */
const clearRoomForKeptSnapshot = async (size) => {
  await globalThis.caches.delete(KEPT_PYODIDE_SNAPSHOT.cache);
  const estimate = await globalThis.navigator?.storage?.estimate?.();
  return estimate?.quota === undefined || estimate.quota - (estimate.usage || 0) >= size;
};

/**
 * A body that hands out `chunks` one at a time as the reader asks for them,
 * so no whole copy of the entry is made: each chunk is the caller's own bytes,
 * and the stream drops its reference to a chunk once it has handed it out.
 * @param {Uint8Array<ArrayBuffer>[]} chunks
 * @returns {ReadableStream<Uint8Array<ArrayBuffer>>}
 */
const streamOfChunks = (chunks) => new ReadableStream({
  pull: (controller) => {
    const chunk = chunks.shift();
    if (chunk) controller.enqueue(chunk);
    else controller.close();
  }
}, { highWaterMark: 0 });

/**
 * Writes the body of a kept entry under `key`.
 * @param {ReadableStream<Uint8Array<ArrayBuffer>>} body
 * @param {string} key
 * @returns {Promise<void>}
 */
const writeKeptSnapshot = async (body, key) => {
  const cache = await globalThis.caches.open(KEPT_PYODIDE_SNAPSHOT.cache);
  await cache.put(KEPT_PYODIDE_SNAPSHOT.request, new Response(body, {
    headers: { [KEPT_PYODIDE_SNAPSHOT.keyHeader]: key, 'content-type': 'application/octet-stream' }
  }));
};

/**
 * Keeps `snapshot` (capturePyodideSnapshot) as this browser's one kept
 * snapshot: the old entry is deleted, the room is checked from the byte
 * lengths, and only then is the body made, as a stream of the header and the
 * parts themselves (streamOfChunks), so this thread makes no second whole
 * copy; the write holds only the stream and the key, and each part is garbage
 * once the stream has handed it out and the caller has dropped it. Once the
 * write has resolved, the key is announced to the origin's other pages
 * (announceKeptPyodideSnapshot), whose first Worker may then restore it. A
 * refused or failed write leaves no entry, announces nothing and shows
 * nothing; the returned promise never rejects.
 * @param {PyodideSnapshotParts} snapshot
 * @returns {Promise<void>}
 */
export const keepPyodideSnapshot = (snapshot) => {
  const { key } = snapshot.state;
  const stateBytes = textEncoder.encode(JSON.stringify(snapshot.state));
  const size = KEPT_HEADER_WORDS * 4 + snapshot.memory.byteLength + snapshot.files.byteLength + stateBytes.byteLength;
  /** @param {boolean} room */
  const buildAndWrite = (room) => {
    if (!room) return undefined;
    const { memory, files } = snapshot;
    const header = new Uint8Array(KEPT_HEADER_WORDS * 4);
    const words = new DataView(header.buffer);
    [PYODIDE_SNAPSHOT_FORMAT, memory.length, files.length, stateBytes.length]
      .forEach((value, word) => words.setUint32(word * 4, value, true));
    // Both are views of plain ArrayBuffers (makeMemorySnapshot, packFiles).
    return writeKeptSnapshot(streamOfChunks([header, .../** @type {Uint8Array<ArrayBuffer>[]} */ ([memory, files]), stateBytes]), key)
      .then(() => announceKeptPyodideSnapshot(key));
  };
  return clearRoomForKeptSnapshot(size).then(buildAndWrite).catch(forgetKeptPyodideSnapshot);
};

/**
 * A checked snapshot, ready for Pyodide's loader.
 * @typedef {object} PendingPyodideSnapshot
 * @property {Uint8Array} memory the `_loadSnapshot` option of Pyodide's loader.
 * @property {(descriptor: HolderDescriptor) => unknown} deserialize the `_snapshotDeserializer` option of Pyodide's loader.
 * @property {(pyodide: PyodideRuntime) => Promise<void>} complete Restores the
 *   side modules and the files into the runtime the loader returned, then
 *   drops every snapshot buffer.
 * @property {() => Promise<void>} discard After a failed restore: deletes the
 *   snapshot when this browser keeps it, so the next boot makes a new one.
 */

/**
 * The one restore path of both sources: the loader options and the steps
 * after the loader for a snapshot that passed checkSnapshotState.
 * @param {PyodideSnapshotParts} parts
 * @param {() => Promise<void>} discard
 * @returns {PendingPyodideSnapshot}
 */
const pendingSnapshot = (parts, discard) => {
  // Released by complete(): about 170 MB.
  /** @type {PyodideSnapshotParts | null} */
  let snapshot = parts;

  // The deserializer runs inside the loader, before it returns the API whose
  // objects some descriptors name: those resolve through a late proxy.
  /** @type {PyodideRuntime | null} */
  let runtime = null;
  /** @param {HolderDescriptor} descriptor */
  const resolveNow = (descriptor) => {
    const holder = new Map(namedHolders(/** @type {PyodideRuntime} */ (runtime))).get(/** @type {Exclude<HolderDescriptor['holder'], null>} */ (descriptor.holder));
    return descriptor.name ? /** @type {Record<string, unknown>} */ (holder)[descriptor.name] : holder;
  };
  /** @param {HolderDescriptor} descriptor */
  const deserialize = (descriptor) => {
    if (!descriptor?.holder) return null;
    if (runtime) return resolveNow(descriptor);
    if (descriptor.holder === 'global') {
      return descriptor.name ? /** @type {Record<string, unknown>} */ (globalThis)[descriptor.name] : globalThis;
    }
    const target = () => /** @type {object} */ (resolveNow(descriptor));
    return new Proxy(function lateBound() {}, {
      get: (_target, property) => Reflect.get(target(), property),
      has: (_target, property) => Reflect.has(target(), property),
      apply: (_target, thisArg, args) => Reflect.apply(/** @type {WasmFunction} */ (target()), thisArg, args)
    });
  };

  /** @param {PyodideRuntime} pyodide */
  const complete = async (pyodide) => {
    const { memory, files, state } = /** @type {PyodideSnapshotParts} */ (snapshot);
    snapshot = null;
    runtime = pyodide;
    const M = pyodide._module;
    const written = unpackFiles(M.FS, files);
    const heapOffset = new Uint32Array(memory.buffer, memory.byteOffset, 4)[1];
    for (const lib of state.libs) {
      await instantiateSideModule(M, written.get(lib.name) || M.FS.readFile(lib.name), lib);
    }
    // Put back the data regions the instantiations rewrote.
    state.libs.forEach((lib) => {
      if (!lib.memorySize) return;
      const start = heapOffset + lib.memoryBase;
      M.HEAP8.set(memory.subarray(start, start + lib.memorySize), lib.memoryBase);
    });
    if (M.wasmTable.length < state.tableLength) M.wasmTable.grow(state.tableLength - M.wasmTable.length);
    state.extraSlots.forEach(([index, library, symbol]) => {
      M.setWasmTableEntry(index, M.LDSO.loadedLibsByName[library].exports[symbol]);
    });
    Object.entries(state.got).forEach(([symbol, value]) => {
      M.GOT[symbol] ||= new WebAssembly.Global({ value: 'i32', mutable: true });
      M.GOT[symbol].value = value;
    });
    M.getFunctionAddress(() => {});
    M.updateTableMap(0, M.wasmTable.length);
    Object.assign(pyodide.loadedPackages, state.loadedPackages);
    // The loader keeps its options: drop its reference to the memory too.
    delete pyodide._api.config._loadSnapshot;
    delete pyodide._api.config._snapshotDeserializer;
  };

  return { memory: parts.memory, deserialize, complete, discard };
};

/**
 * What a Worker's boot does with its snapshot source: restore a checked
 * snapshot, or boot cold, and for `kept` with no usable entry make one under
 * `keepKey` (keepKey is null when the key or Cache Storage is unavailable).
 * The served snapshot must restore: one that cannot be read or checked throws
 * a snapshot failure, and the page starts a Worker that boots cold. The kept
 * one may be missing, of another version or damaged: this Worker boots cold.
 * The page has already looked where the kept one lives (`source.presence`),
 * so this Worker reads Cache Storage only when the entry there has its key:
 * with none, or one of another key, it makes one at once, which replaces that
 * entry when it is kept (keepPyodideSnapshot deletes the cache first), and it
 * makes none where the page found Cache Storage unavailable. Its own first
 * Cache Storage call took seconds in Firefox, before the boot could start.
 * @param {PyodideSnapshotSource} source
 * @param {string} runtimeInputsUrl The gbdraw wheel's sidecar (runtimeInputsDigestOf).
 * @param {string} helpers The helper source the Worker runs before a capture (pyodideSnapshotKey).
 * @returns {Promise<{ restore: PendingPyodideSnapshot | null, keepKey: string | null }>}
 */
export const openPyodideSnapshot = async (source, runtimeInputsUrl, helpers) => {
  if (source.kind === 'served') {
    const { folderUrl } = source;
    return pyodideSnapshotStep(async () => {
      const key = await expectedPyodideSnapshotKey(runtimeInputsUrl, helpers);
      return { restore: pendingSnapshot(await readServedSnapshot(folderUrl, key), async () => {}), keepKey: null };
    });
  }
  if (source.kind !== 'kept' || source.presence.found === 'unavailable') return { restore: null, keepKey: null };
  const key = await expectedPyodideSnapshotKey(runtimeInputsUrl, helpers).catch(() => null);
  if (key === null) return { restore: null, keepKey: null };
  if (source.presence.found === 'absent' || source.presence.key !== key) return { restore: null, keepKey: key };
  const kept = await readKeptSnapshot(key);
  if (kept === 'unavailable') return { restore: null, keepKey: null };
  return kept
    ? { restore: pendingSnapshot(kept, forgetKeptPyodideSnapshot), keepKey: null }
    : { restore: null, keepKey: key };
};
