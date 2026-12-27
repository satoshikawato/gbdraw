// The snapshot source the page gives each diagram Worker (OV-3739): the first
// Worker restores the snapshot this browser keeps, with what the page found
// where it lives (a check made in idle time after load); after a Worker of this page
// reports a snapshot error, the Worker that replaces it, and every later one,
// boots cold with no snapshot (`{ kind: 'none' }`), and the boot metric names
// the error.
import assert from 'node:assert/strict';
import test from 'node:test';

globalThis.location = { href: 'https://example.test/gbdraw/web/' };
const { EXPECTED_WEB_RUNTIME_CAPABILITIES } = await import(
  '../../gbdraw/web/js/services/runtime-capabilities.js'
);
class ControlledWorker {
  static instances = [];
  constructor() {
    this.listeners = new Map();
    this.messages = [];
    ControlledWorker.instances.push(this);
  }
  addEventListener(type, listener) {
    if (!this.listeners.has(type)) this.listeners.set(type, new Set());
    this.listeners.get(type).add(listener);
  }
  removeEventListener(type, listener) { this.listeners.get(type)?.delete(listener); }
  postMessage(message) { this.messages.push(message); }
  emit(data) {
    for (const listener of [...(this.listeners.get('message') || [])]) listener({ data });
  }
  init() { return this.messages.find(({ type }) => type === 'init'); }
  terminate() { this.terminated = true; }
}
globalThis.Worker = ControlledWorker;
const metrics = [];
globalThis.__GBDRAW_TEST_HOOKS__ = { onStructuralMetric: (metric) => metrics.push(metric) };
const { DIAGRAM_HELPER_OPERATIONS, runDiagramHelperOperation, disposeDiagramGenerationWorker } = await import(
  '../../gbdraw/web/js/services/diagram-generation.js'
);
const { KEPT_PYODIDE_SNAPSHOT, checkKeptPyodideSnapshotWhenIdle } = await import('../../gbdraw/web/js/services/pyodide-assets.js');

const tick = () => new Promise((resolve) => setImmediate(resolve));
const workerCount = async (count) => {
  for (let i = 0; i < 1000 && ControlledWorker.instances.length < count; i += 1) await tick();
  assert.equal(ControlledWorker.instances.length, count);
  return ControlledWorker.instances[count - 1];
};
// The init a Worker receives once the page's check of the kept snapshot settled.
const initPosted = async (worker) => {
  for (let i = 0; i < 1000 && !worker.init(); i += 1) await tick();
  return worker.init();
};

// Starts a helper request, which boots a Worker; settles with its result or error.
const listRecords = (fasta) => runDiagramHelperOperation(DIAGRAM_HELPER_OPERATIONS.LIST_SEQUENCE_RECORDS, {
  format: 'fasta', files: [{ role: 'source', blob: new Blob([fasta]) }]
}).catch((error) => error);

// F1: Firefox's first Cache Storage call took seconds; the Worker's boot cannot
// start before it knows what is kept. The page looks in idle time after load,
// and the first Worker's init carries that answer: it waits only while that
// one look runs, and the Worker reads no Cache Storage to decide. A later
// Worker looks again, as an earlier one may have kept a snapshot since; an
// initialization canceled during the look posts no init.
test('the first Worker takes the idle-time check of the kept snapshot, and an init waits only for its check', async () => {
  const lookups = [];
  let answer = () => {};
  globalThis.caches = { match: (url, { cacheName }) => new Promise((resolve) => {
    lookups.push([url, cacheName]);
    answer = resolve;
  }) };
  globalThis.document = { readyState: 'complete' };
  const ticks = async () => { for (let i = 0; i < 20; i += 1) await tick(); };
  try {
    checkKeptPyodideSnapshotWhenIdle();
    await new Promise((resolve) => setTimeout(resolve, 5));
    assert.deepEqual(lookups, [[KEPT_PYODIDE_SNAPSHOT.request, KEPT_PYODIDE_SNAPSHOT.cache]]);
    const pending = listRecords('>a\nACGT\n');
    const first = await workerCount(1);
    await ticks();
    assert.equal(first.init(), undefined);
    answer(undefined);
    await ticks();
    assert.deepEqual(first.init().pyodideSnapshotSource, { kind: 'kept', presence: { found: 'absent' } });
    assert.equal(lookups.length, 1);
    disposeDiagramGenerationWorker();
    await pending;

    const later = listRecords('>b\nACGT\n');
    const second = await workerCount(2);
    await ticks();
    assert.deepEqual([lookups.length, second.init()], [2, undefined]);
    answer(new Response('', { headers: { [KEPT_PYODIDE_SNAPSHOT.keyHeader]: 'a key' } }));
    await ticks();
    assert.deepEqual(second.init().pyodideSnapshotSource, { kind: 'kept', presence: { found: 'present', key: 'a key' } });
    disposeDiagramGenerationWorker();
    await later;

    const canceled = listRecords('>c\nACGT\n');
    const third = await workerCount(3);
    await ticks();
    disposeDiagramGenerationWorker();
    await canceled;
    answer(undefined);
    await ticks();
    assert.deepEqual([third.terminated, third.init()], [true, undefined]);
  } finally {
    delete globalThis.caches;
    delete globalThis.document;
    // The next test counts its own Workers.
    ControlledWorker.instances.length = 0;
  }
});

test('a snapshot error gives the replacement Worker no snapshot source', async () => {
  const pending = listRecords('>a\nACGT\n');
  const first = await workerCount(1);
  const { id, runtimeInputsUrl, pyodideSnapshotSource } = await initPosted(first);
  assert.deepEqual(pyodideSnapshotSource, { kind: 'kept', presence: { found: 'unavailable' } });
  assert.equal(typeof runtimeInputsUrl, 'string');
  first.emit({ type: 'init', id, ok: false, snapshotError: 'restore failed' });
  assert.equal(first.terminated, true);

  const second = await workerCount(2);
  const init = await initPosted(second);
  assert.deepEqual(init.pyodideSnapshotSource, { kind: 'none' });
  assert.equal(init.runtimeInputsUrl, runtimeInputsUrl);
  assert.equal('pyodideSnapshotUrl' in init, false);
  second.emit({ type: 'init', id: init.id, ok: true, boot: 'cold', capabilities: EXPECTED_WEB_RUNTIME_CAPABILITIES });
  for (let i = 0; i < 20; i += 1) await tick();
  assert.deepEqual(
    metrics.filter(({ name }) => name === 'workerBoot').map(({ boot }) => boot),
    ['cold after snapshot error: restore failed']
  );

  // A later Worker of this page boots cold too.
  disposeDiagramGenerationWorker();
  await pending;
  const later = listRecords('>b\nACGT\n');
  assert.deepEqual((await initPosted(await workerCount(3))).pyodideSnapshotSource, { kind: 'none' });
  disposeDiagramGenerationWorker();
  await later;
});
