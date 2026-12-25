import assert from 'node:assert/strict';
import test from 'node:test';
import { dispatchWorkerEvent } from './helpers/worker-events.mjs';

// D7: on a cross-origin-isolated page, a Cancel stops Python through the
// Worker's interrupt buffer and keeps the Worker; without an answer in time it
// terminates the Worker, as a Cancel did before.
globalThis.location = { href: 'https://example.test/gbdraw/web/' };
globalThis.crossOriginIsolated = true;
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
  dispatch(type, event) { dispatchWorkerEvent(this.listeners.get(type), event); }
  emit(data) { this.dispatch('message', { data }); }
  initialize() {
    const { id } = this.messages.find(({ type }) => type === 'init');
    this.emit({ type: 'init', id, ok: true, capabilities: EXPECTED_WEB_RUNTIME_CAPABILITIES });
  }
  sent(type) { return this.messages.filter((message) => message.type === type); }
  drain() {
    const { id } = this.sent('cancel').at(-1);
    this.emit({ type: 'cancel', id, ok: true });
  }
  terminate() {
    this.terminated = true;
    this.terminations = (this.terminations ?? 0) + 1;
  }
}
globalThis.Worker = ControlledWorker;
const {
  DIAGRAM_WORKER_CANCEL_TIMEOUT_MS, runDiagramGeneration, runDiagramHelperOperation, cancelDiagramGeneration,
  disposeDiagramGenerationWorker, replaceUnansweredEngine, openRunWorkerWork
} = await import('../../gbdraw/web/js/services/diagram-generation.js');
// The Worker work of a Generate run after its entry (D-86): a Cancel or a failure rejects its own requests alone.
let closeRun = () => {};
const openRun = () => { closeRun = openRunWorkerWork(); };

const tick = () => new Promise((resolve) => setImmediate(resolve));
const flush = async () => { for (let i = 0; i < 20; i += 1) await tick(); };
// Waits for the page's asynchronous resource preparation (sha256) to post the next run.
const runsSent = async (worker, count) => {
  for (let i = 0; i < 10_000 && worker.sent('run').length < count; i += 1) await tick();
  assert.equal(worker.sent('run').length, count);
};
const payload = (text) => ({
  request: { records: [{ source: { kind: 'genbank', resourceId: 'source' } }] },
  resources: { source: { name: 'source.gb', kind: 'genbank', size: text.length, encoding: 'base64', data: Buffer.from(text).toString('base64') } }
});
const latestRun = (worker) => worker.sent('run').at(-1);
// How a promise stands once the page has done what it can: its value, its error, or still pending (a case that
// fails by an assertion, not by waiting for ever).
const settled = (promise) => Promise.race([promise.then((value) => ({ value }), (error) => ({ error })),
  flush().then(() => ({ pending: true }))]);
const transferred = (worker) => latestRun(worker).payload.stagedResources.map(({ resourceId }) => resourceId);
const listenerCount = (worker) => [...worker.listeners.values()].reduce((total, listeners) => total + listeners.size, 0);
const metrics = [];
globalThis.__GBDRAW_TEST_HOOKS__ = { onStructuralMetric: (metric) => metrics.push(metric) };
const drainOutcomes = () => metrics.filter(({ name }) => name === 'workerCancelDrain').map(({ outcome }) => outcome);

/** A booted Worker that has rendered once and holds the resource. */
const warmWorker = async () => {
  const first = runDiagramGeneration(payload('AAAA'));
  const worker = ControlledWorker.instances.at(-1);
  worker.initialize();
  await runsSent(worker, 1);
  assert.deepEqual(transferred(worker), ['source']);
  worker.emit({ type: 'run', requestId: latestRun(worker).requestId, ok: true, results: [] });
  await first;
  return worker;
};

test.afterEach(() => {
  closeRun();
  closeRun = () => {};
  disposeDiagramGenerationWorker();
  metrics.length = 0;
});

test('the init message carries an interrupt buffer in memory shared with the Worker', async () => {
  const worker = await warmWorker();
  const [{ interruptBuffer }] = worker.sent('init');
  assert.ok(interruptBuffer instanceof Uint8Array);
  assert.ok(interruptBuffer.buffer instanceof SharedArrayBuffer);
  assert.equal(interruptBuffer.length, 1);
  assert.equal(interruptBuffer[0], 0);
});

test('a Cancel during a render interrupts Python, keeps the Worker, and the next render waits for its answer', async () => {
  const worker = await warmWorker();
  const [{ interruptBuffer, requestSlot }] = worker.sent('init');
  const canceled = runDiagramGeneration(payload('AAAA'));
  await runsSent(worker, 2);
  const { requestId } = latestRun(worker);
  const rejected = assert.rejects(canceled, /canceled/);
  assert.equal(cancelDiagramGeneration(), true);
  await rejected;
  assert.equal(worker.terminated, undefined);
  assert.equal(interruptBuffer[0], 2);
  const [cancel] = worker.sent('cancel');
  // The slot alone carries the Cancel's `through` (the Worker reads it there); the message names the drain.
  assert.equal(requestSlot[1], requestId);
  assert.deepEqual(Object.keys(cancel).sort(), ['id', 'type']);
  assert.equal(typeof cancel.id, 'string');

  const next = runDiagramGeneration(payload('AAAA'));
  await flush();
  assert.equal(worker.sent('run').length, 2, 'nothing is sent before the Worker answers');
  worker.emit({ type: 'cancel', id: 'another-cancel', ok: true });
  await flush();
  assert.equal(worker.sent('run').length, 2, 'only the answer to this Cancel counts');
  worker.drain();
  await runsSent(worker, 3);
  assert.equal(ControlledWorker.instances.at(-1), worker);
  assert.equal(worker.sent('init').length, 1);
  assert.deepEqual(transferred(worker), ['source'], 'the Worker pruned for the canceled request: the bytes go again');
  worker.emit({ type: 'run', requestId: latestRun(worker).requestId, ok: true, results: [] });
  await next;
  assert.deepEqual(drainOutcomes(), ['drained']);
  assert.equal(listenerCount(worker), 0);
});

test('without an answer in time the Worker is terminated and the waiting render boots a new one', async (t) => {
  t.mock.timers.enable({ apis: ['setTimeout'] });
  const worker = await warmWorker();
  const canceled = runDiagramGeneration(payload('AAAA'));
  await runsSent(worker, 2);
  const rejected = assert.rejects(canceled, /canceled/);
  cancelDiagramGeneration();
  await rejected;
  const next = runDiagramGeneration(payload('AAAA'));
  t.mock.timers.tick(DIAGRAM_WORKER_CANCEL_TIMEOUT_MS - 1);
  await flush();
  assert.equal(worker.terminated, undefined);
  t.mock.timers.tick(1);
  await flush();
  assert.equal(worker.terminated, true);
  assert.deepEqual(drainOutcomes(), ['terminated']);
  const replacement = ControlledWorker.instances.at(-1);
  assert.notEqual(replacement, worker);
  replacement.initialize();
  await runsSent(replacement, 1);
  assert.deepEqual(transferred(replacement), ['source']);
  replacement.emit({ type: 'run', requestId: latestRun(replacement).requestId, ok: true, results: [] });
  await next;
  assert.equal(listenerCount(replacement), 0);
});

test('a Worker error during the drain terminates it', async () => {
  const worker = await warmWorker();
  const canceled = runDiagramGeneration(payload('AAAA'));
  await runsSent(worker, 2);
  const rejected = assert.rejects(canceled, /canceled/);
  cancelDiagramGeneration();
  await rejected;
  worker.dispatch('error', {});
  assert.equal(worker.terminated, true);
  assert.deepEqual(drainOutcomes(), ['terminated']);
});

test('a Cancel during boot terminates the Worker as before', async () => {
  const pending = runDiagramGeneration(payload('AAAA'));
  const worker = ControlledWorker.instances.at(-1);
  const rejected = assert.rejects(pending, /canceled/);
  assert.equal(cancelDiagramGeneration(), true);
  await rejected;
  assert.equal(worker.terminated, true);
  assert.equal(worker.sent('cancel').length, 0);
});

test("a Cancel rejects the run's auxiliary requests too, and a second Cancel during the drain writes and drains nothing new", async () => {
  const worker = await warmWorker();
  const [{ interruptBuffer, requestSlot }] = worker.sent('init');
  openRun();
  const helper = runDiagramHelperOperation('checkExportLimit', {});
  const render = runDiagramGeneration(payload('AAAA'));
  await runsSent(worker, 2);
  const rejected = Promise.all([assert.rejects(helper, /canceled/), assert.rejects(render, /canceled/)]);
  cancelDiagramGeneration();
  await rejected;
  assert.equal(requestSlot[1], latestRun(worker).requestId);
  interruptBuffer[0] = 0;
  const during = runDiagramGeneration(payload('AAAA'));
  const duringRejected = assert.rejects(during, /canceled/);
  assert.equal(cancelDiagramGeneration(), true);
  await duringRejected;
  assert.equal(interruptBuffer[0], 0);
  assert.equal(worker.sent('cancel').length, 1);
  worker.drain();
  await flush();
  assert.equal(worker.sent('run').length, 2, 'the request canceled during the drain never reached the Worker');
  assert.equal(worker.terminated, undefined);
  assert.equal(listenerCount(worker), 0);
});

test('a Generate that waits for the drain and is disposed boots no Worker', async () => {
  const worker = await warmWorker();
  const canceled = runDiagramGeneration(payload('AAAA'));
  await runsSent(worker, 2);
  const rejected = assert.rejects(canceled, /canceled/);
  cancelDiagramGeneration();
  await rejected;
  const waiting = runDiagramGeneration(payload('AAAA'));
  const waitingRejected = assert.rejects(waiting, /disposed/);
  await flush();
  const helper = runDiagramHelperOperation('checkExportLimit', {});
  const helperRejected = assert.rejects(helper, /disposed/);
  await flush();
  const constructed = ControlledWorker.instances.length;
  disposeDiagramGenerationWorker();
  await Promise.all([waitingRejected, helperRejected]);
  await flush();
  assert.equal(worker.terminated, true);
  assert.equal(ControlledWorker.instances.length, constructed, 'no Worker boots for a request that no longer exists');
});

test('a second Cancel during the drain, then the timeout, boots no Worker for the canceled requests', async (t) => {
  t.mock.timers.enable({ apis: ['setTimeout'] });
  const worker = await warmWorker();
  const canceled = runDiagramGeneration(payload('AAAA'));
  await runsSent(worker, 2);
  const rejected = assert.rejects(canceled, /canceled/);
  cancelDiagramGeneration();
  await rejected;
  openRun();
  const waiting = runDiagramGeneration(payload('AAAA'));
  const helper = runDiagramHelperOperation('checkExportLimit', {});
  const waitingRejected = Promise.all([assert.rejects(waiting, /canceled/), assert.rejects(helper, /canceled/)]);
  await flush();
  assert.equal(cancelDiagramGeneration(), true);
  await waitingRejected;
  const constructed = ControlledWorker.instances.length;
  t.mock.timers.tick(DIAGRAM_WORKER_CANCEL_TIMEOUT_MS);
  await flush();
  assert.equal(worker.terminated, true);
  assert.deepEqual(drainOutcomes(), ['terminated']);
  assert.equal(ControlledWorker.instances.length, constructed, 'no Worker boots for a request that no longer exists');
});

// PD-OI-125 (OV-3027): an engine that ran out of memory is replaced even when a Cancel settled the Generate first, whether its
// reply was already on its way (the drain receives it) or the Worker dropped it (the drain answer carries the error).
// The Generate that waits for the drain is not failed: the termination ends the drain and it boots a new Worker.
for (const [name, outOfMemory] of [
  ['a reply already on its way', (worker, requestId) => worker.emit({ type: 'run', requestId, ok: true,
    results: { error: { code: 'OUT_OF_MEMORY', operation: 'generate', stage: 'render', context: {} } } })],
  ['a reply the Worker dropped', (worker) => worker.emit({ type: 'cancel', id: worker.sent('cancel').at(-1).id, ok: true,
    error: { code: 'OUT_OF_MEMORY', operation: 'generate', stage: 'render', context: {} } })]
]) {
  test(`a Cancel's drain replaces an engine that ran out of memory: ${name} (OV-3027)`, async () => {
    const worker = await warmWorker();
    const canceled = runDiagramGeneration(payload('AAAA'));
    await runsSent(worker, 2);
    const { requestId } = latestRun(worker);
    const rejected = assert.rejects(canceled, /canceled/);
    cancelDiagramGeneration();
    await rejected;
    const next = runDiagramGeneration(payload('AAAA'));
    await flush();
    outOfMemory(worker, requestId);
    await flush();
    assert.equal(worker.terminated, true);
    assert.deepEqual(drainOutcomes(), ['terminated']);
    assert.equal(listenerCount(worker), 0);
    const replacement = ControlledWorker.instances.at(-1);
    assert.notEqual(replacement, worker);
    replacement.initialize();
    await runsSent(replacement, 1);
    assert.deepEqual(transferred(replacement), ['source']);
    replacement.emit({ type: 'run', requestId: latestRun(replacement).requestId, ok: true, results: [] });
    assert.deepEqual((await next).results, []);
  });
}

test('a drain answer without an error keeps the engine after an earlier reply of another error', async () => {
  const worker = await warmWorker();
  const canceled = runDiagramGeneration(payload('AAAA'));
  await runsSent(worker, 2);
  const { requestId } = latestRun(worker);
  const rejected = assert.rejects(canceled, /canceled/);
  cancelDiagramGeneration();
  await rejected;
  worker.emit({ type: 'run', requestId, ok: true, results: { error: { code: 'RENDER_FAILED', operation: 'generate', stage: 'render', context: {} } } });
  worker.drain();
  await flush();
  assert.equal(worker.terminated, undefined);
  assert.deepEqual(drainOutcomes(), ['drained']);
});

// D-81: a stop of one Generate request (its `signal`) ends it at once and interrupts it alone. The page writes the
// interrupt only through a compare-and-swap of the request slot on that request's ID, so it reaches the request only
// while the Worker runs it (the slot names it); a stop that comes after the Worker ended it, or while another request
// runs, interrupts nothing. Either way the Worker is kept, no full Cancel's drain starts, a helper request is not
// rejected, and the next render waits only for the Worker's answer to the stop.
for (const running of ['the stopped render', 'nothing (its render ended)', 'a helper request']) {
  test(`a stop of one render while the Worker runs ${running} interrupts that render alone (D-81)`, async () => {
    const worker = await warmWorker();
    const [{ interruptBuffer, requestSlot }] = worker.sent('init');
    assert.ok(requestSlot instanceof Int32Array && requestSlot.buffer instanceof SharedArrayBuffer);
    const helper = runDiagramHelperOperation('checkExportLimit', {});
    const stop = new AbortController();
    const render = runDiagramGeneration(payload('AAAA'), { signal: stop.signal });
    await runsSent(worker, 2);
    const { requestId } = latestRun(worker);
    const helperId = worker.sent('helper').at(-1).requestId;
    const slotValue = { 'the stopped render': requestId, 'nothing (its render ended)': 0, 'a helper request': helperId }[running];
    requestSlot[0] = slotValue;
    const rejected = assert.rejects(render, /canceled/);
    stop.abort();
    await rejected;
    const interrupted = running === 'the stopped render';
    assert.equal(interruptBuffer[0], interrupted ? 2 : 0, 'only a running render is interrupted');
    assert.equal(requestSlot[0], interrupted ? 0 : slotValue, 'the slot is the Worker\'s again');
    assert.deepEqual(worker.sent('stop').map((message) => message.requestId), [requestId]);
    assert.equal(worker.sent('cancel').length, 0, 'no Cancel of all requests');
    worker.emit({ type: 'helper', requestId: helperId, ok: true, result: { ok: true } });
    assert.deepEqual((await helper).result, { ok: true }, 'the helper request is neither rejected nor stopped');
    // The next render waits for the Worker's answer to the stop (its drain), which says the stopped render ended.
    const next = runDiagramGeneration(payload('AAAA'));
    await flush();
    assert.equal(worker.sent('run').length, 2, 'nothing is sent before the Worker answers the stop');
    const [stopMessage] = worker.sent('stop');
    worker.emit({ type: 'stop', id: stopMessage.id, ok: true });
    await runsSent(worker, 3);
    assert.deepEqual(transferred(worker), ['source'], 'the Worker may have pruned for the stopped render: the bytes go again');
    worker.emit({ type: 'run', requestId: latestRun(worker).requestId, ok: true, results: [] });
    await next;
    assert.equal(worker.terminated, undefined);
    assert.equal(ControlledWorker.instances.at(-1), worker);
    interruptBuffer[0] = 0;
  });
}

test('a render stopped before it reaches the Worker sends nothing (D-81)', async () => {
  const worker = await warmWorker();
  const stop = new AbortController();
  stop.abort();
  await assert.rejects(runDiagramGeneration(payload('AAAA'), { signal: stop.signal }), /canceled/);
  await flush();
  assert.equal(worker.sent('run').length, 1);
  assert.equal(worker.sent('stop').length, 0);
});

// PD-OI-125 after a stop (D-81, RV3 NEW-B): the out-of-memory error of a stopped render replaces the engine at once,
// whether its reply was already on its way or the Worker dropped it (its answer to the stop carries the error). A
// Generate started after the stop does not fail: like one started after a full Cancel, it waits for the Worker's
// answer (the drain) and, once the engine is replaced, draws on a new one, which receives every input.
for (const [name, outOfMemory] of [
  ['a reply already on its way', (worker, requestId) => worker.emit({ type: 'run', requestId, ok: true,
    results: { error: { code: 'OUT_OF_MEMORY', operation: 'generate', stage: 'render', context: {} } } })],
  ['a reply the Worker dropped', (worker) => worker.emit({ type: 'stop', id: worker.sent('stop').at(-1).id, ok: true,
    error: { code: 'OUT_OF_MEMORY', operation: 'generate', stage: 'render', context: {} } })]
]) {
  test(`a stopped render that ran out of memory replaces the engine, and the next Generate draws on a new one: ${name} (PD-OI-125)`, async () => {
    const worker = await warmWorker();
    const [{ requestSlot }] = worker.sent('init');
    const stop = new AbortController();
    const render = runDiagramGeneration(payload('AAAA'), { signal: stop.signal });
    await runsSent(worker, 2);
    const { requestId } = latestRun(worker);
    requestSlot[0] = requestId;
    const rejected = assert.rejects(render, /canceled/);
    stop.abort();
    await rejected;
    const next = runDiagramGeneration(payload('AAAA'));
    await flush();
    outOfMemory(worker, requestId);
    await flush();
    assert.equal(worker.terminated, true, 'the engine that ran out of memory is terminated at once');
    assert.equal(worker.sent('run').length, 2, 'the Generate started after the stop never reaches that engine');
    assert.equal(listenerCount(worker), 0);
    const replacement = ControlledWorker.instances.at(-1);
    assert.notEqual(replacement, worker);
    replacement.initialize();
    await runsSent(replacement, 1);
    assert.deepEqual(transferred(replacement), ['source'], 'the new engine receives every input');
    replacement.emit({ type: 'run', requestId: latestRun(replacement).requestId, ok: true, results: [] });
    assert.deepEqual((await next).results, [], 'the Generate started after the stop does not fail');
  });
}

// A full Cancel while the Worker has not answered a stop: it still interrupts every request up to the last one sent
// and posts its own drain, and the requests after it wait for that drain's answer, not the stop's.
test('a full Cancel before the answer to a stop drains every request and waits for its own answer', async () => {
  const worker = await warmWorker();
  const [{ interruptBuffer, requestSlot }] = worker.sent('init');
  const stop = new AbortController();
  const render = runDiagramGeneration(payload('AAAA'), { signal: stop.signal });
  await runsSent(worker, 2);
  const { requestId } = latestRun(worker);
  const rejected = assert.rejects(render, /canceled/);
  stop.abort();
  await rejected;
  const waiting = runDiagramGeneration(payload('AAAA'));
  const waitingRejected = assert.rejects(waiting, /canceled/);
  await flush();
  assert.equal(cancelDiagramGeneration(), true);
  await waitingRejected;
  assert.equal(interruptBuffer[0], 2);
  assert.ok(requestSlot[1] >= requestId);
  assert.equal(worker.sent('cancel').length, 1);
  const next = runDiagramGeneration(payload('AAAA'));
  worker.emit({ type: 'stop', id: worker.sent('stop').at(-1).id, ok: true });
  await flush();
  assert.equal(worker.sent('run').length, 2, 'the answer to the stop does not end the full Cancel\'s drain');
  worker.drain();
  await runsSent(worker, 3);
  worker.emit({ type: 'run', requestId: latestRun(worker).requestId, ok: true, results: [] });
  await next;
  assert.equal(worker.terminated, undefined);
  assert.deepEqual(drainOutcomes(), ['drained']);
  assert.equal(listenerCount(worker), 0);
  interruptBuffer[0] = 0;
});

// D-96: a request takes its ID when it is posted, after its wait for a stop's drain. A run's full Cancel during that
// wait marks canceled every ID posted so far; the Worker never answers such an ID, so a request of another owner that
// goes on (D-86) must be posted above it, and the run's own request is rejected as canceled without being posted.
for (const owner of ['another owner', 'the run']) {
  test(`a full Cancel while ${owner === 'the run' ? "the run's own" : "another owner's"} helper waits for a stop's drain ${owner === 'the run' ? 'rejects it unposted' : 'posts it above the Cancel'} (D-96)`, async () => {
    const worker = await warmWorker();
    const [{ interruptBuffer, requestSlot }] = worker.sent('init');
    const stop = new AbortController();
    const stopped = runDiagramGeneration(payload('AAAA'), { signal: stop.signal });
    await runsSent(worker, 2);
    const stoppedRejected = assert.rejects(stopped, /canceled/);
    stop.abort();
    await stoppedRejected;
    if (owner === 'the run') openRun();
    const helper = runDiagramHelperOperation('checkExportLimit', {});
    // Its outcome, taken at once: the run's own helper is rejected by the Cancel before the case reads it.
    const outcome = helper.then((value) => ({ value }), (error) => ({ error }));
    const helperOutcome = () => Promise.race([outcome, flush().then(() => ({ pending: true }))]);
    await flush();
    assert.equal(worker.sent('helper').length, 0, 'the helper waits for the drain');
    if (owner !== 'the run') openRun();
    const own = runDiagramGeneration(payload('AAAA'));
    const ownRejected = assert.rejects(own, /canceled/);
    assert.equal(cancelDiagramGeneration(), true);
    await ownRejected;
    const through = requestSlot[1];
    worker.emit({ type: 'stop', id: worker.sent('stop').at(-1).id, ok: true });
    worker.drain();
    await flush();
    assert.equal(worker.sent('run').length, 2, 'the canceled render is never posted');
    const posted = worker.sent('helper');
    if (owner === 'the run') {
      const failure = (await helperOutcome()).error;
      assert.match(String(failure?.message), /canceled/, "the run's own helper is rejected as canceled");
      assert.equal(posted.length, 0, "the run's own helper is not posted");
    } else {
      assert.equal(posted.length, 1);
      assert.ok(posted[0].requestId > through,
        `posted under ID ${posted[0].requestId}, above the Cancel's ${through}: the Worker answers it`);
      worker.emit({ type: 'helper', requestId: posted[0].requestId, ok: true, result: { ok: true } });
      assert.deepEqual((await helperOutcome()).value?.result, { ok: true });
    }
    assert.equal(worker.terminated, undefined);
    assert.equal(listenerCount(worker), 0);
    interruptBuffer[0] = 0;
  });
}

// A stop's drain never ends the engine by itself: the stopped render may run to its end (a page without an interrupt buffer, or a long
// call the interrupt cannot reach), and the requests queued behind it in the Worker (an edit's evaluation) still land.
// The user is never stuck behind it: a Cancel of the Generate that waits is a full Cancel, whose timeout replaces an
// engine that never answers, and the next Generate draws on a new one.
test('a Cancel of a Generate that waits for a stopped render that never ends replaces the engine after the timeout', async (t) => {
  t.mock.timers.enable({ apis: ['setTimeout'] });
  const worker = await warmWorker();
  const stop = new AbortController();
  const render = runDiagramGeneration(payload('AAAA'), { signal: stop.signal });
  await runsSent(worker, 2);
  const rejected = assert.rejects(render, /canceled/);
  stop.abort();
  await rejected;
  const waiting = runDiagramGeneration(payload('AAAA'));
  t.mock.timers.tick(10 * DIAGRAM_WORKER_CANCEL_TIMEOUT_MS);
  await flush();
  assert.equal(worker.terminated, undefined, 'a stop alone never terminates the engine');
  assert.equal(worker.sent('run').length, 2, 'the Generate waits for the answer to the stop');
  const waitingRejected = assert.rejects(waiting, /canceled/);
  assert.equal(cancelDiagramGeneration(), true);
  await waitingRejected;
  t.mock.timers.tick(DIAGRAM_WORKER_CANCEL_TIMEOUT_MS);
  await flush();
  assert.equal(worker.terminated, true, 'the full Cancel\'s timeout ends an engine that never answers');
  assert.deepEqual(drainOutcomes(), ['terminated']);
  const next = runDiagramGeneration(payload('AAAA'));
  const replacement = ControlledWorker.instances.at(-1);
  assert.notEqual(replacement, worker);
  replacement.initialize();
  await runsSent(replacement, 1);
  replacement.emit({ type: 'run', requestId: latestRun(replacement).requestId, ok: true, results: [] });
  assert.deepEqual((await next).results, []);
});

// D-85: a helper request (an edit's rule evaluation) the page posted to an engine that is then replaced, not by its own
// failure, a Cancel or a dispose, is sent again, once, to the new engine: by an out-of-memory error of a stopped
// render, or by a Cancel in Generate's entry once the Worker has left a stop unanswered for a full Cancel's timeout
// (`replaceUnansweredEngine`). A second replacement rejects it, as before.
for (const [name, replace] of [
  ['a stopped render ran out of memory', (worker) => worker.emit({ type: 'stop', id: worker.sent('stop').at(-1).id,
    ok: true, error: { code: 'OUT_OF_MEMORY', operation: 'generate', stage: 'render', context: {} } })],
  ['the Worker left a stop unanswered for the timeout', (worker, t) => {
    assert.equal(replaceUnansweredEngine(), false, 'not before the timeout');
    t.mock.timers.tick(DIAGRAM_WORKER_CANCEL_TIMEOUT_MS - 1);
    assert.equal(replaceUnansweredEngine(), false, 'not before the timeout');
    assert.equal(worker.terminated, undefined);
    t.mock.timers.tick(1);
    assert.equal(replaceUnansweredEngine(), true);
  }]
]) {
  test(`a helper request posted to an engine replaced because ${name} is sent again to the new engine (D-85)`, async (t) => {
    t.mock.timers.enable({ apis: ['setTimeout'] });
    const worker = await warmWorker();
    const stop = new AbortController();
    const render = runDiagramGeneration(payload('AAAA'), { signal: stop.signal });
    await runsSent(worker, 2);
    const helper = runDiagramHelperOperation('checkExportLimit', {});
    await flush();
    assert.equal(worker.sent('helper').length, 1, 'the helper request reached the Worker before the stop');
    const rejected = assert.rejects(render, /canceled/);
    stop.abort();
    await rejected;
    replace(worker, t);
    await flush();
    assert.equal(worker.terminated, true);
    const replacement = ControlledWorker.instances.at(-1);
    assert.notEqual(replacement, worker);
    replacement.initialize();
    await flush();
    const [resent] = replacement.sent('helper');
    assert.equal(resent?.operation, 'checkExportLimit', 'the helper request goes to the new engine');
    replacement.emit({ type: 'helper', requestId: resent.requestId, ok: true, result: { ok: true } });
    assert.deepEqual((await helper).result, { ok: true });
    assert.equal(listenerCount(worker), 0);
  });
}

test('a helper request sent again is rejected when the new engine is replaced too (D-85)', async () => {
  const worker = await warmWorker();
  const helper = runDiagramHelperOperation('checkExportLimit', {});
  const outOfMemory = { code: 'OUT_OF_MEMORY', operation: 'generate', stage: 'render', context: {} };
  const oneRun = async (current) => {
    const sent = current.sent('run').length;
    const render = runDiagramGeneration(payload('AAAA'));
    await runsSent(current, sent + 1);
    current.emit({ type: 'run', requestId: latestRun(current).requestId, ok: true, results: { error: outOfMemory } });
    await render.catch(() => {});
  };
  await flush();
  await oneRun(worker);
  const replacement = ControlledWorker.instances.at(-1);
  replacement.initialize();
  await flush();
  assert.equal(replacement.sent('helper').length, 1, 'sent again once');
  const rejected = assert.rejects(helper, /terminated/);
  await oneRun(replacement);
  await rejected;
  await flush();
  assert.equal(ControlledWorker.instances.at(-1), replacement, 'no engine boots to send it a third time');
  assert.equal(replacement.terminated, true);
});

// D-86: one rule at every engine end. The requests of the run whose Cancel or failure ended the engine's work are
// rejected; every other posted request (an edit's rule evaluation, a helper or feature request) is sent again, once:
// after a full Cancel's drain to the kept Worker, with an ID the Cancel does not cover, or to the new engine.
test('a full Cancel sends a helper request of no run again once the Worker answers the drain (D-86)', async () => {
  const worker = await warmWorker();
  const [{ requestSlot }] = worker.sent('init');
  const helper = runDiagramHelperOperation('checkExportLimit', {});
  const render = runDiagramGeneration(payload('AAAA'));
  await runsSent(worker, 2);
  assert.equal(worker.sent('helper').length, 1);
  const rejected = assert.rejects(render, /canceled/);
  cancelDiagramGeneration();
  await rejected;
  await flush();
  assert.equal(worker.sent('helper').length, 1, 'nothing is sent again before the Worker answers the drain');
  worker.drain();
  await flush();
  const [first, again] = worker.sent('helper');
  assert.equal(again?.operation, 'checkExportLimit', 'sent again to the kept Worker');
  assert.ok(again.requestId > requestSlot[1], 'with an ID the Cancel does not cover');
  worker.emit({ type: 'helper', requestId: first.requestId, ok: false, error: { code: 'CANCELED' } });
  worker.emit({ type: 'helper', requestId: again.requestId, ok: true, result: { ok: true } });
  assert.deepEqual((await helper).result, { ok: true });
  assert.equal(worker.terminated, undefined);
  assert.equal(listenerCount(worker), 0);
});

test("a full Cancel rejects the run's own helper request and sends another owner's again (D-86)", async () => {
  const worker = await warmWorker();
  const other = runDiagramHelperOperation('checkExportLimit', { kind: 'other' });
  openRun();
  const own = runDiagramHelperOperation('checkExportLimit', { kind: 'own' });
  const render = runDiagramGeneration(payload('AAAA'));
  await runsSent(worker, 2);
  const rejected = Promise.all([assert.rejects(own, /canceled/), assert.rejects(render, /canceled/)]);
  cancelDiagramGeneration();
  await rejected;
  worker.drain();
  await flush();
  const again = worker.sent('helper').slice(2);
  assert.deepEqual(again.map(({ payload: { kind } }) => kind), ['other'], "only the other owner's request is sent again");
  worker.emit({ type: 'helper', requestId: again[0].requestId, ok: true, result: { ok: true } });
  assert.deepEqual((await other).result, { ok: true });
});

test("a Generate's failure replaces the engine and sends another owner's helper request to the new one (D-86)", async () => {
  const worker = await warmWorker();
  const other = runDiagramHelperOperation('checkExportLimit', { kind: 'other' });
  openRun();
  const own = runDiagramHelperOperation('checkExportLimit', { kind: 'own' });
  const render = runDiagramGeneration(payload('AAAA'));
  await runsSent(worker, 2);
  const failed = Promise.all([assert.rejects(render, (error) => error?.code === 'UNKNOWN'),
    assert.rejects(own, (error) => error?.code === 'UNKNOWN')]);
  worker.emit({ type: 'run', requestId: latestRun(worker).requestId, ok: false, error: { code: 'UNKNOWN', operation: 'generate', stage: 'render' } });
  await failed;
  assert.equal(worker.terminated, true);
  const replacement = ControlledWorker.instances.at(-1);
  assert.notEqual(replacement, worker);
  replacement.initialize();
  await flush();
  const again = replacement.sent('helper');
  assert.deepEqual(again.map(({ payload: { kind } }) => kind), ['other']);
  replacement.emit({ type: 'helper', requestId: again[0].requestId, ok: true, result: { ok: true } });
  assert.deepEqual((await other).result, { ok: true });
  assert.equal(listenerCount(worker), 0);
});

// D-88 (3): a full Cancel during the engine's first boot ends the run's own requests; another owner's request that
// waits for that boot waits for the next engine, while a real init failure ends every waiter with its own error.
test("a full Cancel during the first boot rejects the run's own requests and sends another owner's to the next engine (D-88)", async () => {
  const other = runDiagramHelperOperation('checkExportLimit', { kind: 'other' });
  openRun();
  const own = runDiagramHelperOperation('checkExportLimit', { kind: 'own' });
  const render = runDiagramGeneration(payload('AAAA'));
  const worker = ControlledWorker.instances.at(-1);
  await flush();
  assert.equal(worker.sent('init').length, 1, 'one boot for every request');
  cancelDiagramGeneration();
  assert.match(String((await settled(own)).error?.message), /canceled/);
  assert.match(String((await settled(render)).error?.message), /canceled/);
  assert.equal(worker.terminated, true);
  const waiting = await settled(other);
  assert.equal(waiting.pending, true, `the other owner's request waits for the next engine: ${waiting.error?.message}`);
  const replacement = ControlledWorker.instances.at(-1);
  assert.notEqual(replacement, worker, 'it boots the next engine');
  replacement.initialize();
  await flush();
  const sent = replacement.sent('helper');
  assert.deepEqual(sent.map(({ payload: { kind } }) => kind), ['other'], "only the other owner's request reaches it");
  replacement.emit({ type: 'helper', requestId: sent[0].requestId, ok: true, result: { ok: true } });
  assert.deepEqual((await settled(other)).value?.result, { ok: true });
  assert.equal(listenerCount(worker), 0);
});

test('a full Cancel during the first boot of the run alone boots no other engine (D-88)', async () => {
  openRun();
  const own = runDiagramHelperOperation('checkExportLimit', {});
  const render = runDiagramGeneration(payload('AAAA'));
  const worker = ControlledWorker.instances.at(-1);
  await flush();
  cancelDiagramGeneration();
  assert.match(String((await settled(own)).error?.message), /canceled/);
  assert.match(String((await settled(render)).error?.message), /canceled/);
  assert.equal(ControlledWorker.instances.at(-1), worker, 'no engine boots for the canceled requests');
});

test('an init failure ends every request waiting for the boot with its own error and boots no other engine (D-88)', async () => {
  const helper = runDiagramHelperOperation('checkExportLimit', {});
  openRun();
  const render = runDiagramGeneration(payload('AAAA'));
  const worker = ControlledWorker.instances.at(-1);
  await flush();
  const [{ id }] = worker.sent('init');
  worker.emit({ type: 'init', id, ok: false, error: { code: 'WORKER_INIT', stage: 'initialization', message: 'no engine' } });
  for (const request of [helper, render]) assert.equal((await settled(request)).error?.code, 'WORKER_INIT');
  assert.equal(worker.terminated, true);
  assert.equal(ControlledWorker.instances.at(-1), worker, 'no engine boots again');
});

// D-88 (4): a helper reply the page cannot admit is that helper's failure: it ends the engine, the helper fails with
// its error, and the pending render, not the helper's, is sent again once to the next engine and draws.
test("a helper reply the page cannot admit fails that helper alone, and the pending render draws on the next engine (D-88)", async () => {
  const worker = await warmWorker();
  const helper = runDiagramHelperOperation('checkExportLimit', {});
  openRun();
  const render = runDiagramGeneration(payload('AAAA'));
  await runsSent(worker, 2);
  const [posted] = worker.sent('helper');
  worker.emit({ type: 'helper', requestId: posted.requestId, status: 'part', kind: 'not-a-part' });
  const failure = (await settled(helper)).error;
  assert.equal(failure?.code, 'RESULT_INVALID');
  assert.equal(failure?.operation, 'checkExportLimit');
  assert.equal(worker.terminated, true);
  const waiting = await settled(render);
  assert.equal(waiting.pending, true, `the render is not failed with the helper's error: ${waiting.error?.message}`);
  const replacement = ControlledWorker.instances.at(-1);
  assert.notEqual(replacement, worker);
  replacement.initialize();
  await runsSent(replacement, 1);
  assert.deepEqual(transferred(replacement), ['source'], 'the new engine receives every input again');
  replacement.emit({ type: 'run', requestId: latestRun(replacement).requestId, ok: true, results: [] });
  assert.ok((await settled(render)).value, 'the render draws');
  assert.equal(replacement.sent('helper').length, 0, 'the failed helper is not sent again');
  assert.equal(listenerCount(worker), 0);
});

test('a render sent again is rejected when the next engine ends too, and no third engine boots (D-88)', async () => {
  const worker = await warmWorker();
  const refuse = async (current) => {
    const helper = runDiagramHelperOperation('checkExportLimit', {});
    await flush();
    const posted = current.sent('helper').at(-1);
    current.emit({ type: 'helper', requestId: posted.requestId, status: 'part', kind: 'not-a-part' });
    assert.equal((await settled(helper)).error?.code, 'RESULT_INVALID');
  };
  const render = runDiagramGeneration(payload('AAAA'));
  await runsSent(worker, 2);
  await refuse(worker);
  const replacement = ControlledWorker.instances.at(-1);
  replacement.initialize();
  await runsSent(replacement, 1);
  await refuse(replacement);
  assert.match(String((await settled(render)).error?.message), /terminated/);
  assert.equal(ControlledWorker.instances.at(-1), replacement, 'no engine boots to send it a third time');
});

// A render waiting for the next engine was never posted to it, so a stop of it posts nothing there: a stop posted to
// the next engine would open a stop drain there and hold a later helper request behind it (RV5c-N1).
test('a stop of a render waiting to be sent again posts nothing to the next engine while it boots', async () => {
  const worker = await warmWorker();
  const stop = new AbortController();
  const helper = runDiagramHelperOperation('checkExportLimit', {});
  const render = runDiagramGeneration(payload('AAAA'), { signal: stop.signal });
  await runsSent(worker, 2);
  const [posted] = worker.sent('helper');
  worker.emit({ type: 'helper', requestId: posted.requestId, status: 'part', kind: 'not-a-part' });
  await settled(helper);
  const replacement = ControlledWorker.instances.at(-1);
  assert.notEqual(replacement, worker);
  const outcome = settled(render);
  stop.abort();
  replacement.initialize();
  await flush();
  const later = runDiagramHelperOperation('checkExportLimit', {});
  await flush();
  assert.match(String((await outcome).error?.message), /canceled/);
  assert.deepEqual(replacement.sent('stop'), [], 'no stop reaches the next engine');
  assert.equal(replacement.sent('run').length, 0, 'the stopped render is not sent again');
  const [sent] = replacement.sent('helper');
  assert.ok(sent, 'a later helper request is not held behind a stop drain');
  replacement.emit({ type: 'helper', requestId: sent.requestId, ok: true, result: { ok: true } });
  assert.deepEqual((await settled(later)).value?.result, { ok: true });
});

// D-90: a Worker crash event (`error`, `messageerror`) does not say whose request failed. Each posted request fails with
// its own error, whichever listener the event reaches first; nothing is sent again (D-88); the engine ends once, and
// the next request boots one new engine.
for (const kind of ['error', 'messageerror']) {
  for (const renderFirst of [false, true]) {
    test(`a Worker ${kind} event fails each posted request with its own error and sends nothing again (${renderFirst ? 'render' : 'helper'} listener first, D-90)`, async () => {
      const worker = await warmWorker();
      const helpers = renderFirst ? [] : [runDiagramHelperOperation('checkExportLimit', { kind: 'before' })];
      openRun();
      const render = runDiagramGeneration(payload('AAAA'));
      await runsSent(worker, 2);
      closeRun();
      helpers.push(runDiagramHelperOperation('checkExportLimit', { kind: 'after' }));
      await flush();
      assert.equal(worker.sent('helper').length, helpers.length);
      worker.dispatch(kind, {});
      const code = kind === 'error' ? 'UNKNOWN' : 'RESULT_INVALID';
      const renderFailure = (await settled(render)).error;
      assert.deepEqual([renderFailure?.code, renderFailure?.operation], [code, 'generate'],
        `the render fails with its own error: ${renderFailure?.message}`);
      for (const helper of helpers) {
        const failure = (await settled(helper)).error;
        assert.deepEqual([failure?.code, failure?.operation], [code, 'checkExportLimit'],
          `each helper fails with its own error: ${failure?.message}`);
      }
      assert.equal(worker.terminations, 1, 'the engine ends once');
      assert.equal(ControlledWorker.instances.at(-1), worker, 'nothing is sent again, so no engine boots');
      assert.equal(listenerCount(worker), 0);
      const next = runDiagramHelperOperation('checkExportLimit', {});
      await flush();
      const replacement = ControlledWorker.instances.at(-1);
      assert.notEqual(replacement, worker, 'the next request boots a new engine');
      replacement.initialize();
      await flush();
      const sent = replacement.sent('helper');
      assert.equal(sent.length, 1, 'only the next request reaches it');
      replacement.emit({ type: 'helper', requestId: sent[0].requestId, ok: true, result: { ok: true } });
      assert.deepEqual((await settled(next)).value?.result, { ok: true });
      assert.equal(replacement.sent('init').length, 1);
    });
  }
}
