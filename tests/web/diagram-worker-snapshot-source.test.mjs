// The snapshot source the page gives each diagram Worker (OV-3739): the first
// Worker restores the snapshot this browser keeps; after a Worker of this page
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

const tick = () => new Promise((resolve) => setImmediate(resolve));
const workerCount = async (count) => {
  for (let i = 0; i < 1000 && ControlledWorker.instances.length < count; i += 1) await tick();
  assert.equal(ControlledWorker.instances.length, count);
  return ControlledWorker.instances[count - 1];
};

// Starts a helper request, which boots a Worker; settles with its result or error.
const listRecords = (fasta) => runDiagramHelperOperation(DIAGRAM_HELPER_OPERATIONS.LIST_SEQUENCE_RECORDS, {
  format: 'fasta', files: [{ role: 'source', blob: new Blob([fasta]) }]
}).catch((error) => error);

test('a snapshot error gives the replacement Worker no snapshot source', async () => {
  const pending = listRecords('>a\nACGT\n');
  const first = await workerCount(1);
  const { id, runtimeInputsUrl, pyodideSnapshotSource } = first.init();
  assert.deepEqual(pyodideSnapshotSource, { kind: 'kept' });
  assert.equal(typeof runtimeInputsUrl, 'string');
  first.emit({ type: 'init', id, ok: false, snapshotError: 'restore failed' });
  assert.equal(first.terminated, true);

  const second = await workerCount(2);
  const init = second.init();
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
  assert.deepEqual((await workerCount(3)).init().pyodideSnapshotSource, { kind: 'none' });
  disposeDiagramGenerationWorker();
  await later;
});
