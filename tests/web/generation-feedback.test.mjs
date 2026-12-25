import assert from 'node:assert/strict';
import test from 'node:test';
import { dispatchWorkerEvent } from './helpers/worker-events.mjs';

// Hold real client boundaries; no clock drives progress.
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
    dispatchWorkerEvent(this.listeners.get('message'), { data });
  }
  initialize() {
    const { id } = this.messages.find(({ type }) => type === 'init');
    this.emit({ type: 'init', id, ok: true, capabilities: EXPECTED_WEB_RUNTIME_CAPABILITIES });
  }
  terminate() { this.terminated = true; }
}
globalThis.Worker = ControlledWorker;
const {
  runDiagramGeneration, runDiagramHelperOperation, cancelDiagramGeneration, disposeDiagramGenerationWorker, openRunWorkerWork
} = await import(
  '../../gbdraw/web/js/services/diagram-generation.js'
);
const flush = async () => { for (let i = 0; i < 12; i += 1) await Promise.resolve(); };
const payload = () => ({ request: {}, resources: {} });
const latestRequest = (worker) => worker.messages.filter(({ type }) => type === 'run').at(-1).requestId;
const assertClean = (worker) => {
  for (const listeners of worker.listeners.values()) assert.equal(listeners.size, 0);
};

test('Generate feedback follows cold/warm work, rejects duplicates, and ignores stale and settled progress', async () => {
  const events = [];
  const first = runDiagramGeneration(payload(), { onProgress: event => events.push(event) });
  const worker = ControlledWorker.instances.at(-1);
  assert.deepEqual(events.map(e => e.stage), ['preparing-runtime']);
  await flush();
  assert.equal(events.length, 1, 'pending initialization must not advance by itself');
  await assert.rejects(runDiagramGeneration(payload()), /already running/);
  worker.initialize();
  await flush();
  const requestId = latestRequest(worker);
  assert.deepEqual(events.map(e => e.stage), ['preparing-runtime', 'preparing-resources']);
  worker.emit({ type: 'progress', requestId: requestId + 1, stage: 'rendering' });
  assert.equal(events.length, 2);
  worker.emit({ type: 'progress', requestId, stage: 'rendering' });
  // CAPACITY-WARN: the Worker sends the JSON text of Python's capacity notice with its stage and the page passes on the
  // normalized notice; a sentence that is not that JSON, and a notice that is not text, are dropped.
  const notice = { recordId: 'NC_1', labelKind: 'circular_outer', labelCount: 195, fontSize: 14, capacityRatio: 1.4 };
  worker.emit({ type: 'progress', requestId, stage: 'rendering', notice: JSON.stringify(notice) });
  worker.emit({ type: 'progress', requestId, stage: 'rendering', notice: 'NC_1: labels may not fit.' });
  worker.emit({ type: 'progress', requestId, stage: 'rendering', notice: 7 });
  worker.emit({ type: 'progress', requestId, stage: 'finalizing' });
  assert.deepEqual(events.map(e => e.stage), ['preparing-runtime', 'preparing-resources', 'rendering', 'rendering', 'rendering', 'rendering', 'finalizing']);
  assert.deepEqual(events.map(e => e.notice), [undefined, undefined, undefined, notice, undefined, undefined, undefined]);
  // A request has no ID before it is posted (D-96): its preparation reports null, the Worker's progress its posted ID.
  assert.deepEqual(events.map(e => e.requestId), [null, null, requestId, requestId, requestId, requestId, requestId]);
  worker.emit({ type: 'run', requestId, ok: true, results: [{ name: 'out.svg', content: '<svg/>' }] });
  assert.equal((await first).results[0].name, 'out.svg');
  assertClean(worker);
  worker.emit({ type: 'progress', requestId, stage: 'rendering' });
  assert.equal(events.length, 7);

  const warmEvents = [];
  const second = runDiagramGeneration(payload(), { onProgress: event => warmEvents.push(event) });
  await flush();
  assert.deepEqual(warmEvents.map(e => e.stage), ['preparing-resources']);
  const secondId = latestRequest(worker);
  worker.emit({ type: 'progress', requestId, stage: 'finalizing' });
  assert.equal(warmEvents.length, 1);
  worker.emit({ type: 'progress', requestId: secondId, stage: 'rendering' });
  worker.emit({ type: 'run', requestId: secondId, ok: true, results: [] });
  await second;
  assert.equal(ControlledWorker.instances.length, 1);
  assertClean(worker);
  disposeDiagramGenerationWorker();
});

test('Cancel and failure clean progress listeners and permit a fresh run', async () => {
  for (const terminal of ['cancel-init', 'cancel-render', 'error']) {
    const events = [];
    const pending = runDiagramGeneration(payload(), { onProgress: event => events.push(event) });
    const rejection = assert.rejects(pending, terminal === 'error' ? error => error.code === 'UNKNOWN' && error.stage === 'render' : /cancel/i);
    const worker = ControlledWorker.instances.at(-1);
    if (terminal !== 'cancel-init') {
      worker.initialize();
      await flush();
      const requestId = latestRequest(worker);
      worker.emit({ type: 'progress', requestId, stage: 'rendering' });
      if (terminal === 'error') {
        worker.emit({ type: 'run', requestId, ok: false, error: { code: 'UNKNOWN', operation: 'generate', stage: 'render' } });
      }
    }
    if (terminal !== 'error') await cancelDiagramGeneration();
    await rejection;
    const count = events.length;
    worker.emit({ type: 'progress', requestId: 1, stage: 'finalizing' });
    assert.equal(events.length, count);
    assertClean(worker);
    assert.equal(worker.terminated, true);
  }
  const retry = runDiagramGeneration(payload());
  const worker = ControlledWorker.instances.at(-1);
  worker.initialize();
  await flush();
  worker.emit({ type: 'run', requestId: latestRequest(worker), ok: true, results: [] });
  await retry;
  assertClean(worker);
  disposeDiagramGenerationWorker();
});


test('Generate helper preparation reports real cold initialization and shares the warm render Worker', async () => {
  const events = [];
  const helper = runDiagramHelperOperation('checkExportLimit', {}, {
    onProgress: event => events.push(event)
  });
  const worker = ControlledWorker.instances.at(-1);
  const constructions = ControlledWorker.instances.length;
  assert.deepEqual(events.map(event => event.stage), ['preparing-runtime']);
  await flush();
  assert.equal(events.length, 1);
  worker.initialize();
  await flush();
  const requestId = worker.messages.find(message => message.type === 'helper').requestId;
  // Reported before the post, the preparation carries no ID (D-96).
  assert.equal(events[0].requestId, null);
  worker.emit({ type: 'helper', requestId, ok: true, result: { rules: [] } });
  await helper;
  assertClean(worker);
  const renderEvents = [];
  const render = runDiagramGeneration(payload(), { onProgress: event => renderEvents.push(event) });
  await flush();
  assert.deepEqual(renderEvents.map(event => event.stage), ['preparing-resources']);
  worker.emit({ type: 'run', requestId: latestRequest(worker), ok: true, results: [] });
  await render;
  assert.equal(ControlledWorker.instances.length, constructions);
  assertClean(worker);
  disposeDiagramGenerationWorker();

  // The helper of a Generate run, which the run's Cancel rejects (D-86); another owner's would wait for the next
  // engine (D-88).
  const closeRun = openRunWorkerWork();
  const canceledEvents = [];
  const canceled = runDiagramHelperOperation('checkExportLimit', {}, {
    onProgress: event => canceledEvents.push(event)
  });
  const rejection = assert.rejects(canceled, /cancel/i);
  const canceledWorker = ControlledWorker.instances.at(-1);
  assert.deepEqual(canceledEvents.map(event => event.stage), ['preparing-runtime']);
  cancelDiagramGeneration();
  await rejection;
  assert.equal(canceledWorker.terminated, true);
  assertClean(canceledWorker);
  assert.equal(canceledEvents.length, 1);
  closeRun();
});

// GE-09 (Web GUI audit 2026-09-30): a Cancel while no Worker-side request is
// active (for example, during JS-side preparation) keeps the warm Worker, so the
// next run is not a cold start.
test('Cancel without Worker-side work keeps the warm Worker for the next run', async () => {
  const helper = runDiagramHelperOperation('checkExportLimit', {});
  const worker = ControlledWorker.instances.at(-1);
  worker.initialize();
  await flush();
  const requestId = worker.messages.find(message => message.type === 'helper').requestId;
  worker.emit({ type: 'helper', requestId, ok: true, result: { rules: [] } });
  await helper;
  assertClean(worker);
  const constructions = ControlledWorker.instances.length;
  assert.equal(cancelDiagramGeneration(), false);
  assert.equal(Boolean(worker.terminated), false);
  const next = runDiagramGeneration(payload());
  await flush();
  assert.equal(ControlledWorker.instances.length, constructions);
  worker.emit({ type: 'run', requestId: latestRequest(worker), ok: true, results: [] });
  await next;
  assertClean(worker);
  disposeDiagramGenerationWorker();
});
