// The Pyodide snapshot a diagram Worker restores
// (gbdraw/web/js/workers/pyodide-snapshot.js): its key covers every input it
// depends on, the snapshot a browser keeps is one Cache Storage entry, and any
// snapshot that is missing, of another key, damaged or not writable leaves the
// Worker on a cold boot without an error. The test server's served snapshot
// still fails loudly, so a stale one is caught.
import assert from 'node:assert/strict';
import { mkdtempSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { test } from 'node:test';

const {
  PYODIDE_SNAPSHOT_KEY_MISMATCH, expectedPyodideSnapshotKey, finishSnapshotBoot, installRuntimePackages,
  keepPyodideSnapshot, openPyodideSnapshot, pyodideSnapshotKey, runtimeWheelDownloads, snapshotEngine
} = await import('../../gbdraw/web/js/workers/pyodide-snapshot.js');
const { PYTHON_HELPERS } = await import('../../gbdraw/web/js/app/python-helpers.js');
const { findKeptPyodideSnapshot } = await import('../../gbdraw/web/js/services/pyodide-assets.js');
const { RUNTIME_INPUTS_SIDECAR_SUFFIX } = await import('../../gbdraw/web/js/config.js');

const bytes = (text) => new TextEncoder().encode(text);
const FOLDER = 'http://test.invalid/snapshot/';
const GBDRAW_WHEEL = 'http://test.invalid/gbdraw-0.0.0-py3-none-any.whl';
const SIDECAR = `${GBDRAW_WHEEL}${RUNTIME_INPUTS_SIDECAR_SUFFIX}?v=1`;
const LOCAL_WHEELS = ['http://test.invalid/a-1.0-py3-none-any.whl', 'http://test.invalid/b-1.0-py3-none-any.whl'];
const wheels = { [LOCAL_WHEELS[0]]: bytes('wheel a'), [LOCAL_WHEELS[1]]: bytes('wheel b'), [GBDRAW_WHEEL]: bytes('gbdraw') };
const RUNTIME_INPUTS = 'a'.repeat(64);
// The sidecar's whole text, as gbdraw/_build_support.py writes it.
const sidecar = (runtimeInputs = RUNTIME_INPUTS) => bytes(`${runtimeInputs}\n`);

const keyFor = (changes = {}) => pyodideSnapshotKey({
  runtimeInputs: RUNTIME_INPUTS, engine: snapshotEngine(), helpers: PYTHON_HELPERS, ...changes
});
const stateFor = async (changes = {}) => ({
  key: await keyFor(),
  libs: [], extraSlots: [], unknownSlots: [], got: {}, tableLength: 0, firstLibTable: 0,
  loadedPackages: {}, unknownHiwire: [],
  ...changes
});

// Serves `files` (URL to bytes) while `run` runs, records each request, and
// answers 404 for any other URL.
const withServedFiles = async (files, run, requests = []) => {
  const original = globalThis.fetch;
  globalThis.fetch = async (url, options = {}) => {
    requests.push([options.method || 'GET', String(url), options.cache || 'default']);
    return String(url) in files ? new Response(files[String(url)]) : new Response(null, { status: 404 });
  };
  try {
    return { value: await run(), requests };
  } finally {
    globalThis.fetch = original;
  }
};
const URLS = { localWheelUrls: LOCAL_WHEELS, gbdrawWheelUrl: GBDRAW_WHEEL };
const KEY_INPUTS = { [SIDECAR]: sidecar() };

// Opens the test server's snapshot; `served` replaces some of its files.
const openServed = async (state, served = {}, requests = []) => {
  const files = {
    [`${FOLDER}state.json`]: bytes(JSON.stringify(state)),
    [`${FOLDER}snapshot.bin`]: new Uint8Array(16),
    [`${FOLDER}fs.bin`]: new Uint8Array(4),
    ...KEY_INPUTS,
    ...served
  };
  return withServedFiles(files, () => openPyodideSnapshot({ kind: 'served', folderUrl: FOLDER }, SIDECAR, PYTHON_HELPERS), requests);
};

const refusedWith = (pattern) => (error) => {
  assert.equal(error.code, 'WORKER_INIT');
  assert.equal(error.context.reason, 'pyodide-snapshot');
  assert.match(error.context.detail, pattern);
  return true;
};

test('the key changes with the engine, the runtime inputs digest and the helper source', async () => {
  const base = await keyFor();
  assert.equal(await keyFor(), base);
  const others = [
    await keyFor({ engine: snapshotEngine() === 'jspi' ? 'no-jspi' : 'jspi' }),
    await keyFor({ runtimeInputs: 'c'.repeat(64) }),
    await keyFor({ helpers: `${PYTHON_HELPERS} ` })
  ];
  for (const other of others) assert.notEqual(other, base);
  assert.equal(new Set(others).size, others.length);
});

// tools/build_pyodide_snapshot.mjs keys the test server's snapshot from the
// sidecar file on disk, which the Worker fetches, and the PYTHON_HELPERS both
// run. Either side reading another input, or keying it another way, fails here.
test('the snapshot builder keys a snapshot as the Worker does, from the same sidecar', async () => {
  const { buildPyodideSnapshotKey } = await import('../../tools/build_pyodide_snapshot.mjs');
  const dir = mkdtempSync(join(tmpdir(), 'gbdraw-snapshot-key-'));
  try {
    const sidecarPath = join(dir, `gbdraw-0.0.0-py3-none-any.whl${RUNTIME_INPUTS_SIDECAR_SUFFIX}`);
    for (const runtimeInputs of [RUNTIME_INPUTS, 'c'.repeat(64)]) {
      writeFileSync(sidecarPath, sidecar(runtimeInputs));
      const { value: workerKey } = await withServedFiles(
        { [SIDECAR]: sidecar(runtimeInputs) }, () => expectedPyodideSnapshotKey(SIDECAR, PYTHON_HELPERS)
      );
      assert.equal(await buildPyodideSnapshotKey(sidecarPath), workerKey);
      assert.equal(workerKey, await keyFor({ runtimeInputs }));
    }
  } finally {
    rmSync(dir, { recursive: true, force: true });
  }
});

// A runtime loaded with `_makeSnapshot` that capturePyodideSnapshot can read
// (no side modules, an empty site-packages); `events` records its Python runs
// and the capture. `requirementsMissing` is what the builder's requirement
// check finds.
const capturableRuntime = (events, { capturable = true, requirementsMissing = [], FS = { analyzePath: () => ({ exists: true }), readdir: () => [] } } = {}) => {
  return {
    FS,
    _api: { sitePackages: '/site-packages', config: {} },
    loadedPackages: {},
    _module: capturable
      ? {
        LDSO: { loadedLibsByName: {}, loadedLibsByHandle: {} }, HEAP8: new Int8Array(8), HEAPU32: new Uint32Array(2),
        wasmTable: { length: 0, get: () => null }, GOT: {}, FS
      }
      : {},
    makeMemorySnapshot: () => { events.push('capture'); return new Uint8Array(16); },
    runPythonAsync: async (source) => { events.push(['async', source]); },
    runPython: (source) => {
      events.push(source.includes('importlib.metadata') ? 'requirement check' : ['sync', source]);
      return JSON.stringify(requirementsMissing);
    },
    toPy: (value) => value
  };
};

// The one recipe after installRuntimePackages, for the Worker and the
// snapshot builder: the helper source and a garbage collection in ONE call of
// the caller's runner (the collection frees what the helpers left before the
// memory is copied), then the capture. A caller that runs the collection on
// its own, or captures before the helpers, fails here.
test('a boot that makes a snapshot runs the helpers and a collection in one call of its runner, then captures', async () => {
  const events = [];
  const runtime = capturableRuntime(events);
  const { snapshot, error } = await finishSnapshotBoot(runtime, 'the key', PYTHON_HELPERS, async (source) => { events.push(['run', source]); });
  assert.equal(events.length, 2);
  assert.equal(events[0][0], 'run');
  assert.ok(events[0][1].startsWith(PYTHON_HELPERS));
  assert.match(events[0][1].slice(PYTHON_HELPERS.length), /^\nimport gc\ngc\.collect\(\)\n$/);
  assert.equal(events[1], 'capture');
  assert.equal(snapshot.state.key, 'the key');
  assert.equal(error, null);
});

// A MEMFS of `files` (path to bytes) under /site-packages; `readFiles`
// records each whole-file copy (FS.readFile).
const memfsOf = (files, readFiles) => {
  const DIR = 0o40000;
  const dirs = new Set(['/site-packages']);
  files.forEach((_data, path) => { for (let at = path.lastIndexOf('/'); at > 0; at = path.lastIndexOf('/', at - 1)) dirs.add(path.slice(0, at)); });
  const children = (dir) => [...new Set([...files.keys(), ...dirs]
    .filter((path) => path.startsWith(`${dir}/`) && !path.slice(dir.length + 1).includes('/'))
    .map((path) => path.slice(dir.length + 1)))];
  return {
    analyzePath: () => ({ exists: true }),
    readdir: (dir) => ['.', '..', ...children(dir)],
    stat: (path) => (dirs.has(path) ? { mode: DIR, size: 4096 } : { mode: 0o100644, size: files.get(path).length }),
    isDir: (mode) => mode === DIR,
    readFile: (path) => { readFiles.push(path); return Uint8Array.from(files.get(path)); },
    open: (path) => ({ path }),
    read: (stream, buffer, offset, length, position) => {
      const data = files.get(stream.path).subarray(position, position + length);
      buffer.set(data, offset);
      return data.length;
    },
    close: () => {}
  };
};

// The capture packs site-packages (fs.bin: a u32 header length, a JSON header
// of [path, size] pairs, then the file bytes in header order) by reading each
// file straight into the bundle, sized from FS.stat: no whole-file copy per
// file (M2), and the bytes the copying form packed.
test('the capture packs the site-packages files straight into the bundle, with the bytes of the copying form', async () => {
  const files = new Map([
    ['/site-packages/a.py', bytes('print(1)\n')],
    ['/site-packages/pkg/__init__.py', new Uint8Array(0)],
    ['/site-packages/pkg/data.bin', Uint8Array.from({ length: 256 }, (_, index) => index)]
  ]);
  const readFiles = [];
  const { snapshot } = await finishSnapshotBoot(capturableRuntime([], { FS: memfsOf(files, readFiles) }), 'k', 'h', async () => {});
  const header = bytes(JSON.stringify([...files].map(([path, data]) => [path, data.length])));
  const copyingForm = new Uint8Array(4 + header.length + [...files.values()].reduce((sum, data) => sum + data.length, 0));
  new DataView(copyingForm.buffer).setUint32(0, header.length, true);
  copyingForm.set(header, 4);
  [...files.values()].reduce((offset, data) => { copyingForm.set(data, offset); return offset + data.length; }, 4 + header.length);
  assert.deepEqual(snapshot.files, copyingForm);
  assert.deepEqual(readFiles, []);
  // A file that reads shorter than its stat size fails the capture instead of packing zeros.
  const short = memfsOf(files, readFiles);
  const read = short.read;
  short.read = (stream, buffer, offset, length, position) => Math.max(0, read(stream, buffer, offset, length, position) - 1);
  const failed = await finishSnapshotBoot(capturableRuntime([], { FS: short }), 'k', 'h', async () => {});
  assert.equal(failed.snapshot, null);
  assert.equal(failed.error.context.detail, 'Short read of /site-packages/a.py');
});

// The Worker boots on without a snapshot when the capture fails (the capture
// only copies memory), and the builder fails with the capture's error; an
// error of the helpers is the boot's own and is thrown.
test('a failed capture returns no snapshot and its error, and a failed helper run is thrown', async () => {
  const events = [];
  const failed = await finishSnapshotBoot(capturableRuntime(events, { capturable: false }), 'k', 'h', async () => {});
  assert.equal(failed.snapshot, null);
  assert.ok(failed.error instanceof Error);
  await assert.rejects(
    finishSnapshotBoot(capturableRuntime(events), 'k', 'h', async () => { throw new Error('helper failed'); }),
    /helper failed/
  );
  assert.deepEqual(events, []);
});

// The builder captures through the same recipe (one runner call, the helpers
// and the collection), then checks the installed requirements: the check
// reads installed metadata only and runs after the capture, so the check
// cannot change what is captured. A capture that fails, or a missing
// requirement, fails the build.
test('the snapshot builder captures the Worker recipe, then checks the requirements, and fails on a failed capture', async () => {
  const { captureBuilderSnapshot } = await import('../../tools/build_pyodide_snapshot.mjs');
  const events = [];
  const snapshot = await captureBuilderSnapshot(capturableRuntime(events), 'the key', PYTHON_HELPERS);
  assert.equal(snapshot.state.key, 'the key');
  assert.deepEqual(events.map((event) => (Array.isArray(event) ? event[0] : event)), ['async', 'capture', 'requirement check']);
  assert.match(events[0][1], /gc\.collect\(\)\n$/);

  const failed = [];
  await assert.rejects(
    captureBuilderSnapshot(capturableRuntime(failed, { capturable: false }), 'k', PYTHON_HELPERS),
    /The Pyodide snapshot capture failed: /
  );
  assert.deepEqual(failed.map((event) => (Array.isArray(event) ? event[0] : event)), ['async']);
  await assert.rejects(
    captureBuilderSnapshot(capturableRuntime([], { requirementsMissing: ['a requires b'] }), 'k', PYTHON_HELPERS),
    /misses dependencies: a requires b/
  );
});

// The sidecar is requested with the HTTP caching of the gbdraw wheel's
// download (runtimeWheelDownloads), so a page that prefetched the boot files
// serves it from its HTTP cache, and the key follows the wheel the Worker gets.
// The helper source is the string the Worker imported, not a second download.
test('the served snapshot restores with the key from the sidecar, and no wheel or helper downloads', async () => {
  const { value, requests } = await openServed(await stateFor());
  assert.equal(value.restore.memory.length, 16);
  assert.equal(value.keepKey, null);
  assert.deepEqual(requests.filter(([, url]) => !url.startsWith(FOLDER)), [['GET', SIDECAR, 'default']]);
});

test('a served snapshot of other runtime inputs is refused before its large files download', async () => {
  const requests = [];
  await assert.rejects(openServed(await stateFor(), { [SIDECAR]: sidecar('c'.repeat(64)) }, requests),
    refusedWith(new RegExp(`^${RegExp.escape(PYODIDE_SNAPSHOT_KEY_MISMATCH)}$`)));
  assert.deepEqual(requests.map(([, url]) => url).filter((url) => url.startsWith(FOLDER)), [`${FOLDER}state.json`]);
});

test('a served snapshot with a table slot or a JS reference it cannot restore is refused', async () => {
  await assert.rejects(openServed(await stateFor({ unknownSlots: [7] })), refusedWith(/cannot restore/));
  await assert.rejects(openServed(await stateFor({ unknownHiwire: ['object [object Foo]'] })), refusedWith(/cannot restore/));
});

// A Cache Storage of named caches of URL entries; it records each lookup and each body read.
const fakeCacheStorage = ({ put } = {}) => {
  const caches = new Map();
  const reads = [];
  const matches = [];
  const responseOf = (url, { body, headers }) => {
    const response = new Response(body, { headers });
    const read = response.arrayBuffer.bind(response);
    response.arrayBuffer = async () => { reads.push(url); return read(); };
    return response;
  };
  const storage = {
    reads,
    matches,
    entries: () => [...caches].flatMap(([name, entries]) => [...entries.keys()].map((url) => [name, url])),
    open: async (name) => {
      if (!caches.has(name)) caches.set(name, new Map());
      const entries = caches.get(name);
      return {
        put: async (url, response) => {
          if (put) await put();
          entries.set(String(url), { body: new Uint8Array(await response.arrayBuffer()), headers: [...response.headers] });
        }
      };
    },
    match: async (url, { cacheName }) => {
      matches.push(String(url));
      const entry = caches.get(cacheName)?.get(String(url));
      return entry && responseOf(String(url), entry);
    },
    delete: async (name) => caches.delete(name),
    // Writes an entry as it is, for a damaged or older one.
    write: async (name, url, body, key) => {
      if (!caches.has(name)) caches.set(name, new Map());
      caches.get(name).set(url, { body, headers: [['x-gbdraw-snapshot-key', key]] });
    },
    raw: (name, url) => caches.get(name)?.get(url),
    usage: () => [...caches.values()].flatMap((entries) => [...entries.values()]).reduce((sum, { body }) => sum + body.length, 0)
  };
  return storage;
};

// Runs `run` with `storage` as globalThis.caches and `estimate()` as the storage estimate.
const withCacheStorage = async (storage, run, estimate = () => ({ quota: 2 ** 40, usage: 0 })) => {
  const originalCaches = Object.getOwnPropertyDescriptor(globalThis, 'caches');
  Object.defineProperty(globalThis, 'caches', { value: storage, configurable: true, writable: true });
  Object.defineProperty(globalThis.navigator, 'storage', { value: { estimate: async () => estimate() }, configurable: true });
  try {
    return await run();
  } finally {
    if (originalCaches) Object.defineProperty(globalThis, 'caches', originalCaches);
    else delete globalThis.caches;
    delete globalThis.navigator.storage;
  }
};

const partsFor = async (changes = {}) => ({
  memory: Uint8Array.from({ length: 32 }, (_, index) => index), files: bytes('fs.b'), state: await stateFor(changes)
});
// A boot of the kept source as a page makes it: the page looks first (findKeptPyodideSnapshot), then the Worker opens.
const openKept = async (files = KEY_INPUTS) => {
  const presence = await findKeptPyodideSnapshot();
  return withServedFiles(files, () => openPyodideSnapshot({ kind: 'kept', presence }, SIDECAR, PYTHON_HELPERS));
};

test('a kept snapshot restores on the next boot, through the same checks', async () => {
  const storage = fakeCacheStorage();
  await withCacheStorage(storage, async () => {
    const first = (await openKept()).value;
    assert.equal(first.restore, null);
    assert.equal(first.keepKey, await keyFor());
    await keepPyodideSnapshot(await partsFor());
    assert.equal(storage.entries().length, 1);
    const second = (await openKept()).value;
    assert.equal(second.keepKey, null);
    assert.deepEqual([...second.restore.memory], [...(await partsFor()).memory]);
    // Pyodide reads the memory as u32 words.
    assert.equal(second.restore.memory.byteOffset % 4, 0);
    // A failed restore deletes it, so the next page load makes a new one.
    await second.restore.discard();
    assert.deepEqual(storage.entries(), []);
  });
});

// The old entry is deleted before the room check, so an origin with room for
// one snapshot replaces it.
test('keeping the snapshot of a new version leaves one entry', async () => {
  const storage = fakeCacheStorage();
  const parts = await partsFor();
  const oneEntry = 16 + parts.memory.length + parts.files.length + JSON.stringify(parts.state).length;
  await withCacheStorage(storage, async () => {
    await keepPyodideSnapshot(await partsFor({ key: 'old' }));
    await keepPyodideSnapshot(parts);
    const kept = storage.entries();
    assert.equal(kept.length, 1);
    const [[name, url]] = kept;
    assert.deepEqual(storage.raw(name, url).headers.find(([header]) => header === 'x-gbdraw-snapshot-key'),
      ['x-gbdraw-snapshot-key', await keyFor()]);
  }, () => ({ quota: oneEntry + 8, usage: storage.usage() }));
});

test('a kept snapshot of another key is left unread, the boot makes a new one, and keeping it replaces the old', async () => {
  const storage = fakeCacheStorage();
  await withCacheStorage(storage, async () => {
    await keepPyodideSnapshot(await partsFor({ key: 'older version' }));
    assert.equal(storage.entries().length, 1);
    const opened = (await openKept()).value;
    assert.deepEqual([opened.restore, opened.keepKey], [null, await keyFor()]);
    assert.deepEqual(storage.reads, []);
    await keepPyodideSnapshot(await partsFor());
    const [[name, url], ...others] = storage.entries();
    assert.deepEqual(others, []);
    assert.deepEqual(storage.raw(name, url).headers.find(([header]) => header === 'x-gbdraw-snapshot-key'),
      ['x-gbdraw-snapshot-key', await keyFor()]);
  });
});

// The page has looked where the kept snapshot lives before it starts the
// Worker (services/pyodide-assets.js findKeptPyodideSnapshot), in idle time
// after load: the Worker reads the entry only when that key is its own, so a
// boot that makes a snapshot makes no Cache Storage call of its own, whose
// first one took seconds in Firefox. A boot waits for the page's look only
// when it starts before the look has ended, and a later Worker's boot waits
// for a new one. One the page found unavailable makes none.
test('the Worker reads Cache Storage only when the page found an entry with its key', async () => {
  const key = await keyFor();
  const storage = fakeCacheStorage();
  const open = async (presence) => (await withServedFiles(KEY_INPUTS, () => openPyodideSnapshot({ kind: 'kept', presence }, SIDECAR, PYTHON_HELPERS))).value;
  await withCacheStorage(storage, async () => {
    await keepPyodideSnapshot(await partsFor({ key: 'older version' }));
    const absent = await open({ found: 'absent' });
    assert.deepEqual([absent.restore, absent.keepKey, storage.matches.length], [null, key, 0]);
    for (const otherKey of ['older version', null]) {
      const other = await open({ found: 'present', key: otherKey });
      assert.deepEqual([other.restore, other.keepKey, storage.matches.length], [null, key, 0]);
    }
    assert.deepEqual([await open({ found: 'unavailable' }), storage.matches.length], [{ restore: null, keepKey: null }, 0]);
    assert.equal(storage.entries().length, 1);
    await keepPyodideSnapshot(await partsFor());
    const present = await open({ found: 'present', key });
    assert.deepEqual([present.keepKey, storage.matches.length], [null, 1]);
    assert.deepEqual([...present.restore.memory], [...(await partsFor()).memory]);
  });
});

// Two tabs of one origin: tab B looked in idle time and found nothing, or a
// key other than its own, and then tab A's Worker kept a snapshot. A's Worker
// announces the key it wrote once its write resolved, and B's first Worker
// takes that answer in place of its own look's, also when that look is still
// running: it restores the snapshot A kept, or, for another version's key,
// makes one again as before.
let tab = 0;
test('a page gives its first Worker the key another page kept after its idle-time look', async () => {
  const key = await keyFor();
  const base = 'https://example.test/gbdraw/web/';
  const delivered = async () => { for (let i = 0; i < 200; i += 1) await new Promise((resolve) => setImmediate(resolve)); };
  // Tab B's page: looks in idle time; `heldLook` holds the answer its look found until the test releases it.
  const tabLooks = async (storage, heldLook = false) => {
    const page = await import(`../../gbdraw/web/js/services/pyodide-assets.js?tab=${tab += 1}`);
    const match = storage.match;
    let answer = () => {};
    if (heldLook) {
      storage.match = (...args) => {
        const found = match(...args);
        return new Promise((resolve) => { answer = () => resolve(found); });
      };
    }
    page.checkKeptPyodideSnapshotWhenIdle();
    await new Promise((resolve) => setTimeout(resolve, 5));
    return { page, answer: () => { storage.match = match; answer(); } };
  };
  const firstInit = async (page) => (await page.buildPyodideAssetManifest(true, base)).pyodideSnapshotSource;
  const open = async (source) => (await withServedFiles(KEY_INPUTS, () => openPyodideSnapshot(source, SIDECAR, PYTHON_HELPERS))).value;
  globalThis.document = { readyState: 'complete' };
  try {
    const storage = fakeCacheStorage();
    await withCacheStorage(storage, async () => {
      const { page } = await tabLooks(storage);
      assert.deepEqual(storage.matches.length, 1);
      await keepPyodideSnapshot(await partsFor());
      await delivered();
      const source = await firstInit(page);
      assert.deepEqual(source, { kind: 'kept', presence: { found: 'present', key } });
      const opened = await open(source);
      assert.deepEqual([opened.keepKey, storage.matches.length], [null, 2]);
      assert.deepEqual([...opened.restore.memory], [...(await partsFor()).memory]);
    });

    const older = fakeCacheStorage();
    await withCacheStorage(older, async () => {
      const { page, answer } = await tabLooks(older, true);
      await keepPyodideSnapshot(await partsFor({ key: 'older version' }));
      await delivered();
      answer();
      await delivered();
      const source = await firstInit(page);
      assert.deepEqual(source, { kind: 'kept', presence: { found: 'present', key: 'older version' } });
      const opened = await open(source);
      assert.deepEqual([opened.restore, opened.keepKey, older.reads], [null, key, []]);
    });
  } finally {
    delete globalThis.document;
  }
});

test('a truncated, corrupt or other-format kept snapshot is deleted and the boot makes a new one', async () => {
  const key = await keyFor();
  const storage = fakeCacheStorage();
  await withCacheStorage(storage, async () => {
    await keepPyodideSnapshot(await partsFor());
    const [[name, url]] = storage.entries();
    const good = storage.raw(name, url).body;
    const corruptState = Uint8Array.from(good);
    corruptState[corruptState.length - 2] = 0x7b;
    const otherFormat = Uint8Array.from(good);
    otherFormat[0] += 1;
    const wrongKeyInState = await (async () => {
      const other = fakeCacheStorage();
      await withCacheStorage(other, async () => keepPyodideSnapshot(await partsFor({ key: 'another key' })));
      const [[otherName, otherUrl]] = other.entries();
      return other.raw(otherName, otherUrl).body;
    })();
    for (const body of [good.subarray(0, good.length - 1), good.subarray(0, 8), corruptState, otherFormat, wrongKeyInState]) {
      await storage.write(name, url, body, key);
      const opened = (await openKept()).value;
      assert.deepEqual([opened.restore, opened.keepKey], [null, key]);
      assert.deepEqual(storage.entries(), []);
    }
  });
});

// Keeps `parts` with each Cache Storage call, storage estimate, Blob and
// stream the write makes recorded in order.
const keepRecorded = async (parts, estimate) => {
  const events = [];
  const storage = fakeCacheStorage({ put: async () => { events.push('put'); } });
  const recorded = {
    ...storage,
    delete: async (name) => { events.push('delete'); return storage.delete(name); },
    open: async (name) => { events.push('open'); return storage.open(name); }
  };
  const { Blob: OriginalBlob, ReadableStream: OriginalReadableStream } = globalThis;
  globalThis.Blob = class extends OriginalBlob {
    constructor(...args) { events.push('Blob'); super(...args); }
  };
  globalThis.ReadableStream = class extends OriginalReadableStream {
    constructor(...args) { events.push('stream'); super(...args); }
  };
  try {
    await withCacheStorage(recorded, () => keepPyodideSnapshot(parts), () => { events.push('estimate'); return estimate(); });
  } finally {
    globalThis.Blob = OriginalBlob;
    globalThis.ReadableStream = OriginalReadableStream;
  }
  return { events, entries: storage.entries() };
};

// The room check reads the byte lengths, so a device without room makes no
// body; the body is a stream of the parts themselves, made before the write
// opens the cache, and no Blob copy of them is built (M1: the Blob was a
// whole copy in the Worker and two in the browser).
test('the kept write streams its body only after the room check and before it opens the cache', async () => {
  const parts = await partsFor();
  const roomy = await keepRecorded(parts, () => ({ quota: 2 ** 40, usage: 0 }));
  assert.deepEqual(roomy.events, ['delete', 'estimate', 'stream', 'open', 'put']);
  assert.equal(roomy.entries.length, 1);
  const oneEntry = 16 + parts.memory.length + parts.files.length + JSON.stringify(parts.state).length;
  const exact = await keepRecorded(parts, () => ({ quota: oneEntry, usage: 0 }));
  assert.equal(exact.entries.length, 1);
  const cramped = await keepRecorded(parts, () => ({ quota: oneEntry - 1, usage: 0 }));
  assert.deepEqual(cramped.events, ['delete', 'estimate']);
  assert.deepEqual(cramped.entries, []);
});

// The streamed body is byte for byte the body the Blob form wrote
// (format 4, the lengths of memory, files and state.json, then those parts),
// so entries already kept still restore and no format bump is needed.
test('the streamed kept entry holds the same bytes as the Blob form', async () => {
  const parts = await partsFor();
  const stateBytes = bytes(JSON.stringify(parts.state));
  const header = new DataView(new ArrayBuffer(16));
  [4, parts.memory.length, parts.files.length, stateBytes.length].forEach((value, word) => header.setUint32(word * 4, value, true));
  const blobForm = new Uint8Array(await new Blob([header, parts.memory, parts.files, stateBytes]).arrayBuffer());
  const storage = fakeCacheStorage();
  await withCacheStorage(storage, () => keepPyodideSnapshot(parts));
  const [[name, url]] = storage.entries();
  assert.deepEqual(storage.raw(name, url).body, blobForm);
});

test('a refused or failed write leaves no entry', async () => {
  const storage = fakeCacheStorage();
  await withCacheStorage(storage, async () => keepPyodideSnapshot(await partsFor()), () => ({ quota: 100, usage: 90 }));
  assert.deepEqual(storage.entries(), []);
  const full = fakeCacheStorage({ put: async () => { throw new DOMException('quota', 'QuotaExceededError'); } });
  await withCacheStorage(full, async () => keepPyodideSnapshot(await partsFor()));
  assert.deepEqual(full.entries(), []);
});

test('without readable Cache Storage or a runtime inputs digest the boot is cold and makes nothing', async () => {
  assert.deepEqual((await openKept()).value, { restore: null, keepKey: null });
  // Without Cache Storage the write settles and keeps nothing.
  await keepPyodideSnapshot(await partsFor());
  const refusing = { ...fakeCacheStorage(), match: async () => { throw new DOMException('denied', 'SecurityError'); } };
  await withCacheStorage(refusing, async () => {
    assert.deepEqual((await openKept()).value, { restore: null, keepKey: null });
    assert.deepEqual((await openKept({})).value, { restore: null, keepKey: null });
  });
  assert.deepEqual((await withServedFiles(KEY_INPUTS, () => openPyodideSnapshot({ kind: 'none' }, SIDECAR, PYTHON_HELPERS))).value,
    { restore: null, keepKey: null });
});

// A sidecar whose text is not the digest alone (an older JSON form, a renamed
// field, a cut or upper-case digest, no file) makes no key: the boot is cold
// and keeps nothing, and the entry kept under another key stays until a
// sidecar with a digest gives a key that replaces it. A served snapshot with
// such a sidecar fails loudly.
test('a sidecar of another form makes no key, and the kept entry stays until a valid key replaces it', async () => {
  const storage = fakeCacheStorage();
  const json = (fields) => bytes(`${JSON.stringify(fields)}\n`);
  const others = [
    json({ wheelSha256: 'b'.repeat(64), runtimeInputs: RUNTIME_INPUTS }), json({ runtimeInputsDigest: RUNTIME_INPUTS }),
    json(RUNTIME_INPUTS), bytes(RUNTIME_INPUTS), bytes(`${RUNTIME_INPUTS.slice(1)}\n`),
    bytes(`${RUNTIME_INPUTS.toUpperCase()}\n`), bytes('')
  ];
  await withCacheStorage(storage, async () => {
    await keepPyodideSnapshot(await partsFor({ key: 'older version' }));
    for (const files of [{}, ...others.map((other) => ({ [SIDECAR]: other }))]) {
      assert.deepEqual((await openKept(files)).value, { restore: null, keepKey: null });
      assert.equal(storage.entries().length, 1);
    }
    assert.deepEqual(storage.reads, []);
    const opened = (await openKept()).value;
    assert.deepEqual([opened.restore, opened.keepKey], [null, await keyFor()]);
    await keepPyodideSnapshot(await partsFor());
    const [[name, url]] = storage.entries();
    assert.deepEqual(storage.raw(name, url).headers.find(([header]) => header === 'x-gbdraw-snapshot-key'),
      ['x-gbdraw-snapshot-key', await keyFor()]);
  });
  await assert.rejects(openServed(await stateFor(), { [SIDECAR]: others[0] }), refusedWith(/^No runtime inputs digest at /));
});

// The cold boot downloads each wheel once (a GET, no HEAD check) and
// installs them all in one micropip call from the Emscripten file system,
// after loading micropip and tzdata from the Pyodide distribution.
// A Pyodide runtime with an in-memory file system that, like MEMFS, cannot
// unlink a file it does not hold. `writeFile` replaces its file write.
const fakeInstaller = (calls, files, { writeFile = (path, data) => files.set(path, data) } = {}) => ({
  loadPackage: async (names) => { calls.push(['loadPackage', names]); },
  pyimport: () => ({
    install: async (requirements) => {
      calls.push(['install', requirements, requirements.map((path) => new TextDecoder().decode(files.get(path.replace(/^emfs:/, ''))))]);
    }
  }),
  FS: {
    mkdirTree: () => {},
    writeFile,
    unlink: (path) => { if (!files.delete(path)) throw new Error(`ENOENT: ${path}`); },
    rmdir: () => {}
  }
});

test('the recipe installs the downloaded wheels in one micropip call', async () => {
  const calls = [];
  const files = new Map();
  const pyodide = fakeInstaller(calls, files);
  const { requests } = await withServedFiles(wheels, () => installRuntimePackages(pyodide, {
    wheels: runtimeWheelDownloads(URLS), beforeInstall: async () => { calls.push(['beforeInstall']); }
  }));
  assert.deepEqual(requests, [...LOCAL_WHEELS, GBDRAW_WHEEL].map((url) => ['GET', url, 'default']));
  const folder = '/tmp/gbdraw-runtime-wheels';
  assert.deepEqual(calls, [
    ['loadPackage', ['micropip', 'tzdata']],
    ['beforeInstall'],
    ['install', [`emfs:${folder}/a-1.0-py3-none-any.whl`, `emfs:${folder}/b-1.0-py3-none-any.whl`,
      `emfs:${folder}/gbdraw-0.0.0-py3-none-any.whl`], ['wheel a', 'wheel b', 'gbdraw']]
  ]);
  assert.equal(files.size, 0);
});

// A wheel file the install could not write is not unlinked, and the cleanup
// does not replace the install's error.
test('a failed install removes only the wheel files it wrote and keeps its error', async () => {
  const files = new Map();
  let writes = 0;
  const pyodide = fakeInstaller([], files, {
    writeFile: (path, data) => {
      writes += 1;
      if (writes === 2) throw new Error('out of memory');
      files.set(path, data);
    }
  });
  await assert.rejects(
    withServedFiles(wheels, () => installRuntimePackages(pyodide, { wheels: runtimeWheelDownloads(URLS) })),
    { message: 'out of memory' }
  );
  assert.equal(files.size, 0);
});

test('a wheel that is not served fails the download with its name', async () => {
  const { value: downloads } = await withServedFiles({ [LOCAL_WHEELS[0]]: wheels[LOCAL_WHEELS[0]] }, () => runtimeWheelDownloads(URLS));
  await assert.rejects(downloads.localWheels[1].bytes, { message: `Missing packaged asset: Pyodide dependency wheel #2 (404) at ${LOCAL_WHEELS[1]}` });
  await assert.rejects(downloads.gbdrawWheel.bytes, { message: `Missing packaged asset: gbdraw browser wheel (404) at ${GBDRAW_WHEEL}` });
});

test('a wheel download that fails on the network names the wheel', async () => {
  const original = globalThis.fetch;
  globalThis.fetch = async () => { throw new TypeError('Failed to fetch'); };
  try {
    const downloads = runtimeWheelDownloads(URLS);
    await assert.rejects(downloads.gbdrawWheel.bytes, {
      message: `Missing packaged asset: gbdraw browser wheel (TypeError: Failed to fetch) at ${GBDRAW_WHEEL}`
    });
  } finally {
    globalThis.fetch = original;
  }
});
