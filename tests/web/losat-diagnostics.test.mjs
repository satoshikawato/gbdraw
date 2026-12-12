import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import test from 'node:test';
import { normalizeUserFacingError } from '../../gbdraw/web/js/utils/error-normalization.js';

const ownerUrl = new URL('../../gbdraw/web/js/services/losat.js', import.meta.url);
const ownerSource = (await readFile(ownerUrl, 'utf8'))
  .replace(/from '([^']+)'/g, (_match, path) => `from '${new URL(path, ownerUrl)}'`)
  .replaceAll('import.meta.url', JSON.stringify(ownerUrl.href));
const { fetchShippedLosatWasm } = await import('./helpers/shipped-losat-wasm.mjs');
const privateText = '/private/specimen.fasta >patient_sequence\nACGT PRIVATE_LOSAT_STDERR';
const job = { pairIndex: 0, program: 'blastp', querySequenceKey: 'q', subjectSequenceKey: 's' };
const options = {
  totalThreadBudget: 2, concurrency: 1, threadsPerJob: 2,
  sequences: { q: '>q\n' + 'A'.repeat(300000), s: '>s\n' + 'A'.repeat(300000) }
};
let instance = 0;

const setup = async (t, { supportError, threadedLoadError, onThreadedLoad, threadedError, holdThreaded = false } = {}) => {
  const original = Object.fromEntries(['window', 'crossOriginIsolated', 'fetch', 'Worker'].map(key => [key, Object.getOwnPropertyDescriptor(globalThis, key)]));
  const logs = [];
  for (const level of ['info', 'warn']) {
    const previous = console[level];
    console[level] = (...args) => logs.push(args);
    t.after(() => { console[level] = previous; });
  }
  t.after(() => {
    for (const [key, descriptor] of Object.entries(original)) {
      if (descriptor) Object.defineProperty(globalThis, key, descriptor);
      else delete globalThis[key];
    }
  });
  const workers = [];
  globalThis.window = { location: { href: 'https://example.test/gbdraw/web/' } };
  globalThis.crossOriginIsolated = true;
  globalThis.fetch = async (url) => {
    if (supportError) throw supportError;
    if (String(url).includes('losat-threaded')) onThreadedLoad?.();
    if (threadedLoadError && String(url).includes('losat-threaded')) throw threadedLoadError;
    return fetchShippedLosatWasm(url);
  };
  // Keep the real module compilation and orchestration; replace only Worker transport.
  globalThis.Worker = class {
    listeners = new Map();
    messages = [];
    constructor(url) { this.threaded = String(url).includes('losat-threaded-worker.js'); workers.push(this); }
    addEventListener(type, listener) {
      if (!this.listeners.has(type)) this.listeners.set(type, new Set());
      this.listeners.get(type).add(listener);
    }
    removeEventListener(type, listener) { this.listeners.get(type)?.delete(listener); }
    terminate() { this.terminated = true; }
    postMessage(message) {
      this.messages.push(message);
      if (holdThreaded && this.threaded && message.type === 'run') return;
      queueMicrotask(() => {
        const data = { id: message.id, type: message.type, ok: true, text: 'q\ts\t100\n' };
        if (this.threaded) Object.assign(data, threadedError
          ? { ok: false, error: threadedError }
          : { stderr: privateText });
        for (const listener of this.listeners.get('message') || []) listener({ data });
      });
    }
  };
  const owner = await import(`data:text/javascript;base64,${Buffer.from(`${ownerSource}\n// instance ${++instance}`).toString('base64')}`);
  return { owner, workers, logs };
};

test('threaded support failure preserves a known code without exposing the raw asset diagnostic', async t => {
  const error = Object.assign(new Error(privateText), { code: 'WORKER_INIT', stage: 'initialization' });
  const { owner, workers, logs } = await setup(t, { supportError: error });
  const status = await owner.getLosatThreadingSupport();
  assert.equal(status.state, 'unavailable');
  assert.equal(status.message, normalizeUserFacingError(error, { operation: 'generate', stage: 'initialization' }).summary);
  assert.doesNotMatch(JSON.stringify({ status, logs }), /private|patient_sequence|PRIVATE_LOSAT_STDERR/);
  assert.equal(workers.length, 0);
  // Auto then falls back to serial, and its fallback status tells the Settings panel that the next Auto run is serial
  // too. (The serial run fails here as well: this setup fails every fetch.)
  const statuses = [];
  await assert.rejects(owner.runLosatPairsParallel([job], { ...options, onRuntimeStatus: (value) => statuses.push(value) }));
  assert.deepEqual(statuses.map((value) => [value.state, value.support]), [['unavailable', 'unavailable'], ['fallback', 'unavailable']]);
  assert.equal(owner.losatAutoRunsThreaded(owner.losatThreadingPrecondition(), statuses.at(-1)), false);
});

test('automatic threaded failure retains serial results and emits only bounded status and logs', async t => {
  const { owner, workers, logs } = await setup(t, { threadedError: privateText });
  const statuses = [];
  const result = await owner.runLosatPairsParallel([job], { ...options, onRuntimeStatus: status => statuses.push(status) });
  assert.deepEqual(result, [{ ...job, text: 'q\ts\t100\n' }]);
  assert.deepEqual(statuses.map(status => status.state), ['available', 'running', 'fallback']);
  assert.equal(statuses[2].mode, 'serial');
  assert.equal(statuses[2].fallbackReason, normalizeUserFacingError(new Error(privateText), { operation: 'generate', stage: 'helper' }).summary);
  assert.doesNotMatch(JSON.stringify({ statuses, logs }), /private|patient_sequence|PRIVATE_LOSAT_STDERR/);
  assert.deepEqual(workers.map(worker => worker.threaded), [true, false]);
  assert.ok(workers.every(worker => worker.terminated));
  // The next Auto run tries threaded again (support stays available), and the Settings panel, reading this fallback
  // status with the run's own decision, says so (OV-4209).
  assert.equal(statuses[2].support, 'available');
  assert.equal(owner.losatAutoRunsThreaded(owner.losatThreadingPrecondition(), statuses[2]), true);
});

test('after a Serial run, the Settings panel still reads Auto as serial where threaded LOSAT failed to load', async t => {
  // An isolated page where losat-threaded.wasm failed to load once (a network error): the support is cached for the
  // page, so every later Auto run is serial, and the status a Serial run leaves must say so (OV-4209).
  const error = Object.assign(new Error('network'), { code: 'WORKER_INIT', stage: 'initialization' });
  const { owner, workers } = await setup(t, { threadedLoadError: error });
  const precondition = owner.losatThreadingPrecondition();
  const run = async (executionMode) => {
    const statuses = [];
    const before = workers.length;
    await owner.runLosatPairsParallel([job], { ...options, executionMode, onRuntimeStatus: (value) => statuses.push(value) });
    return { statuses, threadedWorkers: workers.slice(before).filter((worker) => worker.threaded).length };
  };
  const auto = await run('auto');
  assert.deepEqual(auto.statuses.map((value) => [value.state, value.support]), [['unavailable', 'unavailable'], ['fallback', 'unavailable']]);
  assert.equal(owner.losatAutoRunsThreaded(precondition, auto.statuses.at(-1)), false);
  const serial = await run('serial');
  assert.deepEqual(serial.statuses.map((value) => [value.state, value.support]), [['disabled', 'unavailable']]);
  assert.equal(owner.losatAutoRunsThreaded(precondition, serial.statuses[0]), false);
  const next = await run('auto');
  assert.deepEqual(next.statuses.map((value) => [value.state, value.support]), [['unavailable', 'unavailable'], ['fallback', 'unavailable']]);
  assert.equal(next.threadedWorkers, 0);
});

test('a Serial run before any threaded load leaves the support unknown, so Auto reads the preconditions', async t => {
  const { owner } = await setup(t);
  const statuses = [];
  await owner.runLosatPairsParallel([job], { ...options, executionMode: 'serial', onRuntimeStatus: (value) => statuses.push(value) });
  assert.deepEqual(statuses.map((value) => [value.state, value.support]), [['disabled', undefined]]);
  assert.equal(owner.losatAutoRunsThreaded(owner.losatThreadingPrecondition(), statuses[0]), true);
});

// A run with no warm-up before it (Sequence search, Find in other files) leaves the support it settled in the status
// on every exit, so the Settings panel names the mode the next Auto run uses (OV-4209).
test('a Threaded run refused where threaded LOSAT failed to load leaves the Settings panel reading Auto as serial', async t => {
  const error = Object.assign(new Error('network'), { code: 'WORKER_INIT', stage: 'initialization' });
  const { owner, workers } = await setup(t, { threadedLoadError: error });
  const statuses = [];
  await assert.rejects(
    owner.runLosatPairsParallel([job], { ...options, executionMode: 'threaded', onRuntimeStatus: (value) => statuses.push(value) }),
    (refusal) => refusal.code === 'LOSAT_THREADING_UNAVAILABLE'
  );
  assert.deepEqual(statuses.map((value) => [value.state, value.support]), [['unavailable', 'unavailable']]);
  assert.equal('wasmModule' in statuses[0], false);
  assert.equal(owner.losatAutoRunsThreaded(owner.losatThreadingPrecondition(), statuses.at(-1)), false);
  assert.equal(workers.length, 0);
});

test('an Auto run canceled while threaded LOSAT fails to load leaves the Settings panel reading Auto as serial', async t => {
  const controller = new AbortController();
  const error = Object.assign(new Error('network'), { code: 'WORKER_INIT', stage: 'initialization' });
  const { owner, workers } = await setup(t, { threadedLoadError: error, onThreadedLoad: () => controller.abort() });
  const statuses = [];
  await assert.rejects(
    owner.runLosatPairsParallel([job], { ...options, signal: controller.signal, onRuntimeStatus: (value) => statuses.push(value) }),
    (cancel) => cancel.name === 'AbortError'
  );
  assert.deepEqual(statuses.map((value) => [value.state, value.support]), [['unavailable', 'unavailable']]);
  assert.equal(owner.losatAutoRunsThreaded(owner.losatThreadingPrecondition(), statuses.at(-1)), false);
  assert.equal(workers.length, 0);
});

test('successful threaded results and progress do not automatically publish Worker stderr', async t => {
  const { owner, workers, logs } = await setup(t);
  const statuses = [];
  const progress = [];
  const result = await owner.runLosatPairsParallel([job], {
    ...options, executionMode: 'threaded', onRuntimeStatus: status => statuses.push(status),
    onProgress: value => progress.push(value)
  });
  assert.deepEqual(result, [{ ...job, text: 'q\ts\t100\n' }]);
  assert.deepEqual(statuses.map(status => status.state), ['available', 'running', 'available']);
  assert.deepEqual(progress, [{ completed: 1, total: 1, job, index: 0, threaded: true, spawnCount: 0 }]);
  assert.doesNotMatch(JSON.stringify({ statuses, logs }), /private|patient_sequence|PRIVATE_LOSAT_STDERR/);
  assert.equal(workers.length, 1);
  assert.ok(workers[0].terminated);
});

test('explicit threaded failure is still rejected without serial fallback', async t => {
  const { owner, workers, logs } = await setup(t, { threadedError: privateText });
  await assert.rejects(owner.runLosatPairsParallel([job], { ...options, executionMode: 'threaded' }), error => error.message.includes(privateText));
  assert.deepEqual(workers.map(worker => worker.threaded), [true]);
  assert.ok(workers[0].terminated);
  assert.doesNotMatch(JSON.stringify(logs), /private|patient_sequence|PRIVATE_LOSAT_STDERR/);
});

test('cancellation still rejects the initiating reason and never starts serial fallback', async t => {
  const { owner, workers, logs } = await setup(t, { holdThreaded: true });
  const controller = new AbortController();
  const result = owner.runLosatPairsParallel([job], { ...options, signal: controller.signal });
  while (!workers.some(worker => worker.messages.some(message => message.type === 'run'))) {
    await new Promise(resolve => setImmediate(resolve));
  }
  const reason = new Error('initiating cancellation');
  controller.abort(reason);
  await assert.rejects(result, error => error === reason);
  assert.deepEqual(workers.map(worker => worker.threaded), [true]);
  assert.ok(workers[0].terminated);
  assert.doesNotMatch(JSON.stringify(logs), /private|patient_sequence|PRIVATE_LOSAT_STDERR/);
});
