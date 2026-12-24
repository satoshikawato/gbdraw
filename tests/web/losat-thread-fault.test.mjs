import assert from 'node:assert/strict';
import test from 'node:test';

// A WASI thread that traps leaves its job worker blocked in wasm, so the trap
// must reach the page that owns the job. These tests use synthetic modules:
// Chromium traps memory.copy/memory.fill in a thread whose memory size is stale
// after another thread grew shared memory, and LOSAT threads hit that trap.
const webRoot = new URL('../../gbdraw/web/', import.meta.url);
const threadWorkerUrl = new URL('js/workers/losat-wasi-thread-worker.js', webRoot);
const losatUrl = new URL('js/services/losat.js', webRoot);
const wasiShimUrl = new URL('vendor/browser_wasi_shim/dist/index.js', webRoot).href;
// Each message to a LOSAT worker names the page's LOSAT build (OV-2440).
const { LOSAT_WASM_BUILD } = await import(new URL('js/services/losat-build.generated.js', webRoot).href);
const losatBuild = LOSAT_WASM_BUILD.version;
const { fetchShippedLosatWasm } = await import('./helpers/shipped-losat-wasm.mjs');

const leb = (value) => {
  const bytes = [];
  do {
    let byte = value & 0x7f;
    value >>>= 7;
    if (value) byte |= 0x80;
    bytes.push(byte);
  } while (value);
  return bytes;
};
const name = (text) => [...leb(text.length), ...Buffer.from(text)];
const section = (id, entries) => {
  const body = [...leb(entries.length), ...entries.flat()];
  return [id, ...leb(body.length), ...body];
};
const moduleBytes = (...sections) =>
  new Uint8Array([0x00, 0x61, 0x73, 0x6d, 0x01, 0x00, 0x00, 0x00, ...sections.flat()]);
const I32 = 0x7f;
const sharedMemory = (min, max) => [0x02, 0x03, ...leb(min), ...leb(max)];
const trappingThreadStart = [...leb(3), 0x00, 0x00, 0x0b]; // no locals; unreachable; end

// Thread side only: wasi_thread_start traps at once.
const threadTrapModule = moduleBytes(
  section(1, [[0x60, 2, I32, I32, 0]]),
  section(2, [[...name('env'), ...name('memory'), ...sharedMemory(1, 1)]]),
  section(3, [[0]]),
  section(7, [[...name('wasi_thread_start'), 0x00, 0]]),
  section(10, [trappingThreadStart])
);

const settleWithin = (promise, ms, label) => Promise.race([
  promise,
  new Promise((_, reject) => setTimeout(() => reject(new Error(`${label} did not settle within ${ms} ms`)), ms).unref())
]);

const restoreGlobalsAfter = (t, keys) => {
  const original = Object.fromEntries(keys.map((key) => [key, Object.getOwnPropertyDescriptor(globalThis, key)]));
  t.after(() => {
    for (const [key, descriptor] of Object.entries(original)) {
      if (descriptor) Object.defineProperty(globalThis, key, descriptor);
      else delete globalThis[key];
    }
  });
};

test('a WASI thread that traps reports the trap on its job fault channel', async (t) => {
  assert.ok(WebAssembly.validate(threadTrapModule));
  restoreGlobalsAfter(t, ['self']);
  const posted = [];
  globalThis.self = { postMessage: (message) => posted.push(message), close() {} };
  await import(`${threadWorkerUrl.href}?instance=${Date.now()}`);
  const onmessage = globalThis.self.onmessage;

  const faultChannel = `gbdraw-test-thread-fault:${process.pid}:${Date.now()}`;
  const receiver = new BroadcastChannel(faultChannel);
  t.after(() => receiver.close());
  const fault = new Promise((resolve) => { receiver.onmessage = (event) => resolve(event.data); });

  await onmessage({
    data: {
      type: 'prepare', id: 'prepare-1', losatBuild, readyControl: new SharedArrayBuffer(4),
      module: await WebAssembly.compile(threadTrapModule),
      memory: new WebAssembly.Memory({ initial: 1, maximum: 1, shared: true }),
      args: [], env: [], wasiShimUrl, faultChannel
    }
  });
  assert.deepEqual(posted, [{ id: 'prepare-1', type: 'prepare', ok: true }]);

  const control = new SharedArrayBuffer(4);
  await onmessage({ data: { type: 'start', id: 'start-3', tid: 3, startArg: 0, control } });
  const report = await settleWithin(fault, 5000, 'thread fault report');
  assert.equal(report.type, 'thread-fault');
  assert.equal(report.tid, 3);
  assert.match(report.error, /unreachable/);
  assert.equal(report.trap, true);
  assert.equal(Atomics.load(new Int32Array(control), 0), -1);
});

// A standby worker's instance may be older than the growth that made room for this thread's stack and TLS. LOSAT's
// own host runs memory.grow(0) before wasi_thread_start to update the worker's view; the race is not reproduced here.
// wasi_thread_start stores 1 at address 0, so each grow sees whether the thread has started.
const threadStartStoreModule = moduleBytes(
  section(1, [[0x60, 2, I32, I32, 0]]),
  section(2, [[...name('env'), ...name('memory'), ...sharedMemory(1, 1)]]),
  section(3, [[0]]),
  section(7, [[...name('wasi_thread_start'), 0x00, 0]]),
  section(10, [[...leb(9), 0x00, 0x41, 0x00, 0x41, 0x01, 0x36, 0x02, 0x00, 0x0b]])
);

test('a WASI thread refreshes its view of the shared memory right before wasi_thread_start', async (t) => {
  assert.ok(WebAssembly.validate(threadStartStoreModule));
  restoreGlobalsAfter(t, ['self']);
  const posted = [];
  let threadDone = () => {};
  globalThis.self = {
    postMessage: (message) => { posted.push(message); if (message.type === 'done') threadDone(); },
    close() {}
  };
  await import(`${threadWorkerUrl.href}?instance=grow-${Date.now()}`);
  const onmessage = globalThis.self.onmessage;
  const module = await WebAssembly.compile(threadStartStoreModule);
  const memoryWithGrowLog = () => {
    const memory = new WebAssembly.Memory({ initial: 1, maximum: 1, shared: true });
    const grows = [];
    memory.grow = (delta) => {
      grows.push({ delta, started: new Int32Array(memory.buffer)[0] });
      return WebAssembly.Memory.prototype.grow.call(memory, delta);
    };
    return { memory, grows };
  };

  // The standby path: the instance exists before the thread is asked to start.
  const standby = memoryWithGrowLog();
  await onmessage({
    data: { type: 'prepare', id: 'prepare-1', losatBuild, readyControl: new SharedArrayBuffer(4), module, memory: standby.memory, args: [], env: [], wasiShimUrl }
  });
  const done = new Promise((resolve) => { threadDone = resolve; });
  await onmessage({ data: { type: 'start', id: 'start-1', tid: 1, startArg: 0, control: new SharedArrayBuffer(4) } });
  await settleWithin(done, 5000, 'prepared thread');
  assert.deepEqual(standby.grows, [{ delta: 0, started: 0 }]);
  assert.equal(new Int32Array(standby.memory.buffer)[0], 1);

  // The cold path: the worker instantiates when it is asked to run.
  const cold = memoryWithGrowLog();
  await onmessage({
    data: { type: 'run', losatBuild, module, memory: cold.memory, startArg: 0, tid: 2, control: new SharedArrayBuffer(4), args: [], env: [], wasiShimUrl }
  });
  assert.deepEqual(cold.grows, [{ delta: 0, started: 0 }]);
  assert.equal(new Int32Array(cold.memory.buffer)[0], 1);
});

// OV-3289: the threaded job worker tells a host failure from LOSAT's own error exit by where the failure came from,
// not by its text. `_start` spawns one thread and exits with 3 when the spawn fails; the other `_start` exits with 3.
const exitingJobModule = (spawnFirst) => moduleBytes(
  section(1, [[0x60, 1, I32, 1, I32], [0x60, 0, 0], [0x60, 2, I32, I32, 0], [0x60, 1, I32, 0]]),
  section(2, [
    [...name('wasi'), ...name('thread-spawn'), 0x00, 0],
    [...name('wasi_snapshot_preview1'), ...name('proc_exit'), 0x00, 3],
    [...name('env'), ...name('memory'), ...sharedMemory(1, 16384)]
  ]),
  section(3, [[1], [2]]),
  section(7, [[...name('_start'), 0x00, 2], [...name('wasi_thread_start'), 0x00, 3]]),
  section(10, [
    spawnFirst
      // i32.const 0; call spawn; i32.const 0; i32.lt_s; if; i32.const 3; call proc_exit; end; i32.const 0; call proc_exit
      ? [...leb(20), 0x00, 0x41, 0x00, 0x10, 0x00, 0x41, 0x00, 0x48, 0x04, 0x40, 0x41, 0x03, 0x10, 0x01, 0x0b, 0x41, 0x00, 0x10, 0x01, 0x0b]
      // i32.const 3; call proc_exit
      : [...leb(6), 0x00, 0x41, 0x03, 0x10, 0x01, 0x0b],
    [...leb(2), 0x00, 0x0b]
  ])
);

// _start spawns one thread and then traps; the other `_start` traps at once (a LOSAT panic: unreachable).
const trappingJobModule = (spawnFirst) => moduleBytes(
  section(1, [[0x60, 1, I32, 1, I32], [0x60, 0, 0], [0x60, 2, I32, I32, 0]]),
  section(2, [
    [...name('wasi'), ...name('thread-spawn'), 0x00, 0],
    [...name('env'), ...name('memory'), ...sharedMemory(1, 16384)]
  ]),
  section(3, [[1], [2]]),
  section(7, [[...name('_start'), 0x00, 1], [...name('wasi_thread_start'), 0x00, 2]]),
  section(10, [
    // i32.const 0; call spawn; drop; unreachable
    spawnFirst ? [...leb(8), 0x00, 0x41, 0x00, 0x10, 0x00, 0x1a, 0x00, 0x0b] : trappingThreadStart,
    [...leb(2), 0x00, 0x0b]
  ])
);

const OWN_EXIT = { losatReported: '', hostFailure: false, trap: false };
const HOST = { losatReported: null, hostFailure: true, trap: false };
const TRAP = { losatReported: null, hostFailure: false, trap: true };
// OV-3316: a host failure is posted as one (`hostFailure`), so the page raises the threaded host failure; a thread
// worker that cannot be prepared (two threads per job) is one too. Only LOSAT's own error exit and a trap of LOSAT's
// code are LOSAT's failures, and only while this host did not fail; every other failure of the job worker (shared
// memory that cannot be allocated, a WASI shim that cannot be imported, a trap after a thread could not start) is the
// threaded host failure.
for (const [label, module, posted, setup = {}] of [
  ['a thread that cannot start is a host failure', exitingJobModule(true), HOST, { error: /did not start/ }],
  ['a thread worker that cannot be prepared is a host failure', exitingJobModule(true), HOST, { threadsPerJob: 2 }],
  ['an error exit of LOSAT itself is a LOSAT failure', exitingJobModule(false), OWN_EXIT],
  ['a trap of LOSAT is a LOSAT trap', trappingJobModule(false), TRAP],
  ['a trap after a thread could not start is a host failure', trappingJobModule(true), HOST, { error: /did not start/ }],
  ['shared memory that cannot be allocated is a host failure', exitingJobModule(false), HOST, { memoryFails: true }],
  ['a WASI shim that cannot be imported is a host failure', exitingJobModule(false), HOST,
    { wasiShimUrl: new URL('vendor/browser_wasi_shim/missing.js', webRoot).href }]
]) {
  test(`the threaded job worker: ${label}`, async (t) => {
    assert.ok(WebAssembly.validate(module));
    restoreGlobalsAfter(t, ['self', 'Worker']);
    if (setup.memoryFails) {
      const { Memory } = WebAssembly;
      WebAssembly.Memory = class { constructor() { throw new RangeError('WebAssembly.Memory(): could not allocate memory'); } };
      t.after(() => { WebAssembly.Memory = Memory; });
    }
    const sent = [];
    globalThis.self = { postMessage: (message) => sent.push(message) };
    globalThis.Worker = class { constructor() { throw new Error('simulated: the LOSAT WASI thread worker did not start'); } };
    await import(`${new URL('js/workers/losat-threaded-worker.js', webRoot).href}?instance=${label.length}-${Date.now()}`);
    await globalThis.self.onmessage({
      data: {
        type: 'run', id: 'job-1', losatBuild, module: await WebAssembly.compile(module), wasiShimUrl: setup.wasiShimUrl ?? wasiShimUrl,
        threadsPerJob: setup.threadsPerJob ?? 1, faultChannel: '',
        job: { program: 'blastn', extraArgs: [] }, queryFasta: '>q\nACGT\n', subjectFasta: '>s\nACGT\n'
      }
    });
    assert.equal(sent.length, 1);
    assert.equal(sent[0].ok, false);
    assert.deepEqual({ losatReported: sent[0].losatReported, hostFailure: sent[0].hostFailure, trap: sent[0].trap }, posted);
    if (setup.error) assert.match(sent[0].error, setup.error);
  });
}

// OV-2440: a thread started cold (no prepared thread worker) by a job worker of another LOSAT build refuses to start
// (control -2, `losat-wasi-thread-worker.js`); the job then fails with the build change, not as a threaded host
// failure, so the page asks for a reload instead of falling back to the serial engine.
test('the threaded job worker: a cold thread of another LOSAT build ends the job with the build change', async (t) => {
  restoreGlobalsAfter(t, ['self', 'Worker']);
  const sent = [];
  let terminated = 0;
  globalThis.self = { postMessage: (message) => sent.push(message) };
  globalThis.Worker = class {
    addEventListener() {}
    postMessage({ control }) {
      const view = new Int32Array(control);
      Atomics.store(view, 0, -2);
      Atomics.notify(view, 0, 1);
    }
    terminate() { terminated += 1; }
  };
  await import(`${new URL('js/workers/losat-threaded-worker.js', webRoot).href}?instance=cold-build-${Date.now()}`);
  await globalThis.self.onmessage({
    data: {
      type: 'run', id: 'job-1', losatBuild, module: await WebAssembly.compile(exitingJobModule(true)), wasiShimUrl,
      threadsPerJob: 1, faultChannel: '', job: { program: 'blastn', extraArgs: [] }, queryFasta: '>q\nACGT\n', subjectFasta: '>s\nACGT\n'
    }
  });
  assert.deepEqual(sent.map(({ ok, buildChanged, hostFailure, trap }) => ({ ok, buildChanged, hostFailure, trap })),
    [{ ok: false, buildChanged: true, hostFailure: false, trap: false }]);
  assert.match(sent[0].error, /LOSAT WASI thread 1 runs another LOSAT build/);
  assert.ok(terminated >= 1);
});

const setupPage = async (t, {
  trappedAttempts = Infinity, trap = true, losatReported, threadedHostFailure = false, threadedWorkerThrows = false,
  trapReply = false, threadedWorkerEvent = '', buildChangedReply = false
} = {}) => {
  restoreGlobalsAfter(t, ['window', 'crossOriginIsolated', 'fetch', 'Worker']);
  for (const level of ['info', 'warn']) {
    const previous = console[level];
    console[level] = () => {};
    t.after(() => { console[level] = previous; });
  }
  const workers = [];
  globalThis.window = { location: { href: 'https://example.test/gbdraw/web/' } };
  globalThis.crossOriginIsolated = true;
  // The page compiles the shipped files; the Worker transport below imitates what they do.
  globalThis.fetch = fetchShippedLosatWasm;
  // Real orchestration; the Worker transport imitates threaded jobs. The first
  // trappedAttempts jobs have a thread that trapped: the job worker never
  // answers, and the thread reports on the fault channel named in the run
  // message. Later threaded jobs answer normally.
  let threadedAttempts = 0;
  globalThis.Worker = class {
    listeners = new Map();
    messages = [];
    constructor(url) {
      this.threaded = String(url).includes('losat-threaded-worker.js');
      if (this.threaded && threadedWorkerThrows) throw new Error('simulated: the threaded LOSAT job worker could not be made');
      workers.push(this);
    }
    addEventListener(type, listener) {
      if (!this.listeners.has(type)) this.listeners.set(type, new Set());
      this.listeners.get(type).add(listener);
    }
    removeEventListener(type, listener) { this.listeners.get(type)?.delete(listener); }
    terminate() { this.terminated = true; }
    postMessage(message) {
      this.messages.push(message);
      if (this.threaded && (threadedAttempts += 1) <= trappedAttempts) {
        const channel = new BroadcastChannel(message.faultChannel);
        channel.postMessage({ type: 'thread-fault', tid: 2, error: 'memory access out of bounds', trap, stderr: '' });
        channel.close();
        return;
      }
      queueMicrotask(() => {
        // `threadedWorkerEvent`: the threaded job worker fails as a worker (its script, its message), not in a reply.
        if (threadedWorkerEvent && this.threaded && message.type === 'run') {
          for (const listener of this.listeners.get(threadedWorkerEvent) || []) listener({ message: 'simulated' });
          return;
        }
        // `buildChangedReply`: every worker is of another LOSAT build than the page and refuses its first message
        // (OV-2440).
        if (buildChangedReply) {
          const data = { id: message.id, type: message.type, ok: false, error: 'other build', losatReported: null, trap: false, buildChanged: true };
          for (const listener of this.listeners.get('message') || []) listener({ data });
          return;
        }
        // `trapReply`: every run's LOSAT traps, on either engine (OV-3327).
        if (trapReply && message.type === 'run') {
          const data = { id: message.id, type: 'run', ok: false, error: 'unreachable', losatReported: null, hostFailure: false, trap: true };
          for (const listener of this.listeners.get('message') || []) listener({ data });
          return;
        }
        // `losatReported`: every run's LOSAT exits with an error and reports this (OV-3304). `threadedHostFailure`:
        // a threaded run fails in its host (a thread that did not start), not in LOSAT (OV-3289).
        const data = losatReported !== undefined && message.type === 'run'
          ? { id: message.id, type: 'run', ok: false, error: 'LOSAT_RUNTIME/FAILED', losatReported, trap: false }
          : threadedHostFailure && this.threaded && message.type === 'run'
            ? { id: message.id, type: 'run', ok: false, error: 'timed out waiting for LOSAT WASI thread 1 to start after 30s', losatReported: null, hostFailure: true, trap: false }
            : { id: message.id, type: message.type, ok: true, text: 'q\ts\t100\n' };
        for (const listener of this.listeners.get('message') || []) listener({ data });
      });
    }
  };
  const owner = await import(`${losatUrl.href}?instance=${Date.now()}-${Math.random()}`);
  return { owner, workers };
};

const job = { pairIndex: 0, program: 'blastp', querySequenceKey: 'q', subjectSequenceKey: 's' };
const options = {
  totalThreadBudget: 2, concurrency: 1, threadsPerJob: 2,
  // The FASTA text of the two sequence keys.
  sequences: { q: '>q\n' + 'M'.repeat(300000), s: '>s\n' + 'M'.repeat(300000) }
};

test('explicit threaded LOSAT runs a trapped job again and keeps its result', async (t) => {
  const { owner, workers } = await setupPage(t, { trappedAttempts: 1 });
  const result = await settleWithin(
    owner.runLosatPairsParallel([job], { ...options, executionMode: 'threaded' }),
    5000,
    'threaded LOSAT run'
  );
  assert.deepEqual(result, [{ ...job, text: 'q\ts\t100\n' }]);
  assert.deepEqual(workers.map((worker) => worker.threaded), [true, true]);
  assert.ok(workers.every((worker) => worker.terminated));
});

test('explicit threaded LOSAT fails the job after its bounded trap retries', async (t) => {
  const { owner, workers } = await setupPage(t);
  const run = owner.runLosatPairsParallel([job], { ...options, executionMode: 'threaded' });
  // OV-3327: the trap that remains is the threaded trap, not an unknown failure, and not the serial engine's trap.
  await assert.rejects(
    settleWithin(run, 5000, 'threaded LOSAT run'),
    (error) => error.code === 'LOSAT_RUNTIME' && error.context.reason === 'THREADED_TRAP'
      && error.message === 'LOSAT pair #1: LOSAT thread 2 failed: memory access out of bounds'
  );
  // One attempt and two retries.
  assert.deepEqual(workers.map((worker) => worker.threaded), [true, true, true]);
  assert.ok(workers.every((worker) => worker.terminated));
  assert.match(workers[0].messages[0].faultChannel, /^gbdraw-losat-thread-fault:/);
});

test('explicit threaded LOSAT does not retry a thread failure that is not a trap', async (t) => {
  const { owner, workers } = await setupPage(t, { trap: false });
  const run = owner.runLosatPairsParallel([job], { ...options, executionMode: 'threaded' });
  // A thread that failed without a trap failed in this host: the threaded host failure (OV-3316).
  await assert.rejects(
    settleWithin(run, 5000, 'threaded LOSAT run'),
    (error) => error.code === 'LOSAT_THREADING_UNAVAILABLE' && error.context.reason === 'THREADS_FAILED'
      && error.message === 'LOSAT pair #1: LOSAT thread 2 failed: memory access out of bounds'
  );
  assert.deepEqual(workers.map((worker) => worker.threaded), [true]);
});

test('automatic threaded LOSAT falls back to serial execution after its trap retries', async (t) => {
  const { owner, workers } = await setupPage(t);
  const statuses = [];
  const result = await settleWithin(
    owner.runLosatPairsParallel([job], { ...options, onRuntimeStatus: (status) => statuses.push(status) }),
    5000,
    'automatic LOSAT run'
  );
  assert.deepEqual(result, [{ ...job, text: 'q\ts\t100\n' }]);
  assert.deepEqual(statuses.map((status) => status.state), ['available', 'running', 'fallback']);
  assert.deepEqual(workers.map((worker) => worker.threaded), [true, true, true, false]);
  assert.ok(workers.every((worker) => worker.terminated));
  // Each message to a LOSAT worker names the page's LOSAT build, which the worker requires (OV-2440).
  const sent = workers.flatMap((worker) => worker.messages);
  assert.deepEqual([...new Set(sent.map((message) => message.type))], ['run', 'init']);
  assert.ok(sent.every((message) => message.losatBuild === losatBuild));
});

// A browser that cannot expand the stored LOSAT files ends the run with its browser message on every engine, before
// any LOSAT worker starts: without the serial fallback of Auto, the sequential run, or Threaded's threading refusal.
for (const executionMode of ['auto', 'threaded', 'serial']) {
  test(`${executionMode} LOSAT stops with the browser message where DecompressionStream is missing`, async (t) => {
    restoreGlobalsAfter(t, ['DecompressionStream']);
    const { owner, workers } = await setupPage(t);
    delete globalThis.DecompressionStream;
    await assert.rejects(
      settleWithin(owner.runLosatPairsParallel([job], { ...options, executionMode }), 5000, 'LOSAT run'),
      (error) => error.code === 'LOSAT_BROWSER_UNSUPPORTED' && error.stage === 'losat'
    );
    assert.equal(workers.length, 0);
  });
}

// OV-2440: a worker of another LOSAT build ends the run with the reload message on every engine, without the serial
// fallback of Auto or the page's own sequential run.
for (const executionMode of ['auto', 'threaded', 'serial']) {
  test(`${executionMode} LOSAT stops on a worker of another LOSAT build`, async (t) => {
    const { owner, workers } = await setupPage(t, { buildChangedReply: true, trappedAttempts: 0 });
    await assert.rejects(
      settleWithin(owner.runLosatPairsParallel([job], { ...options, executionMode }), 5000, 'LOSAT run'),
      (error) => error.code === 'LOSAT_BUILD_CHANGED' && error.stage === 'losat'
    );
    assert.equal(workers.length, 1);
    assert.equal(workers[0].threaded, executionMode !== 'serial');
  });
}

// OV-3304: a LOSAT run that exits with an error reaches the page as the LOSAT failure with what LOSAT reported, from
// either pool, once: the serial pool does not run the jobs again in the page, and the threaded pool retries only traps.
for (const [label, executionMode, threaded] of [['serial', 'serial', false], ['threaded', 'threaded', true]]) {
  test(`a ${label} LOSAT failure reaches the page with what LOSAT reported, run once`, async (t) => {
    const { owner, workers } = await setupPage(t, { trappedAttempts: 0, losatReported: "invalid value '9' for '-searchsp <INT_VALUE>'" });
    await assert.rejects(
      settleWithin(owner.runLosatPairsParallel([job], { ...options, executionMode }), 5000, label),
      (error) => error.code === 'LOSAT_RUNTIME' && error.stage === 'losat' && error.context.reason === 'FAILED'
        && error.context.losatMessage === "invalid value '9' for '-searchsp <INT_VALUE>'"
    );
    assert.deepEqual(workers.map((worker) => worker.threaded), [threaded]);
  });
}

// OV-3289: Auto falls back to the serial engine only when the threaded engine's host failed. A LOSAT error exit is
// reported at once with LOSAT's line, also for task dc-megablast, which the serial engine would refuse instead.
test('automatic LOSAT reports a threaded LOSAT failure at once, without the serial dc-megablast refusal', async (t) => {
  const { owner, workers } = await setupPage(t, { trappedAttempts: 0, losatReported: "invalid value '9' for '-searchsp <INT_VALUE>'" });
  const dcJob = { pairIndex: 0, program: 'blastn', querySequenceKey: 'q', subjectSequenceKey: 's', extraArgs: ['--task', 'dc-megablast'] };
  const statuses = [];
  await assert.rejects(
    settleWithin(owner.runLosatPairsParallel([dcJob], { ...options, onRuntimeStatus: (status) => statuses.push(status) }), 5000, 'auto'),
    (error) => error.code === 'LOSAT_RUNTIME' && error.context.reason === 'FAILED'
      && error.context.losatMessage === "invalid value '9' for '-searchsp <INT_VALUE>'"
  );
  assert.deepEqual(workers.map((worker) => worker.threaded), [true]);
  assert.deepEqual(statuses.map((status) => status.state), ['available', 'running']);
});

test('automatic LOSAT falls back to serial execution after a threaded host failure and succeeds', async (t) => {
  const { owner, workers } = await setupPage(t, { trappedAttempts: 0, threadedHostFailure: true });
  const statuses = [];
  const result = await settleWithin(
    owner.runLosatPairsParallel([job], { ...options, onRuntimeStatus: (status) => statuses.push(status) }), 5000, 'auto');
  assert.deepEqual(result, [{ ...job, text: 'q\ts\t100\n' }]);
  assert.deepEqual(statuses.map((status) => status.state), ['available', 'running', 'fallback']);
  assert.deepEqual(workers.map((worker) => worker.threaded), [true, false]);
});

// OV-3316: explicit Threaded does not fall back; a failure of the threaded host (a thread that did not start in time,
// a job worker that could not be made, a job worker that failed or whose message could not be read) is the threaded
// host failure, which names Serial and Auto, not UNKNOWN.
for (const [label, setup, threadedWorkers] of [['a thread that did not start', { threadedHostFailure: true }, 1],
  ['a job worker that could not be made', { threadedWorkerThrows: true }, 0],
  ['a job worker error event', { threadedWorkerEvent: 'error' }, 1],
  ['a job worker messageerror event', { threadedWorkerEvent: 'messageerror' }, 1]]) {
  test(`explicit threaded LOSAT reports a threaded host failure: ${label}`, async (t) => {
    const { owner, workers } = await setupPage(t, { trappedAttempts: 0, ...setup });
    await assert.rejects(
      settleWithin(owner.runLosatPairsParallel([job], { ...options, executionMode: 'threaded' }), 5000, label),
      (error) => error.code === 'LOSAT_THREADING_UNAVAILABLE' && error.stage === 'losat'
        && error.context.reason === 'THREADS_FAILED'
    );
    assert.equal(workers.length, threadedWorkers, 'no serial job runs');
  });
}

// OV-3327: a LOSAT trap reaches the page as a named trap from either pool. The serial pool's is the LOSAT trap and is
// not run again in the page, where LOSAT would trap the same way; the threaded pool retries its trap first and ends with
// the threaded trap, which the serial engine may not have.
for (const [label, executionMode, threadedWorkers, reason] of [['serial', 'serial', [false], 'TRAP'],
  ['threaded', 'threaded', [true, true, true], 'THREADED_TRAP']]) {
  test(`a ${label} LOSAT trap reaches the page as a named trap`, async (t) => {
    const { owner, workers } = await setupPage(t, { trappedAttempts: 0, trapReply: true });
    await assert.rejects(
      settleWithin(owner.runLosatPairsParallel([job], { ...options, executionMode }), 5000, label),
      (error) => error.code === 'LOSAT_RUNTIME' && error.stage === 'losat' && error.context.reason === reason
    );
    assert.deepEqual(workers.map((worker) => worker.threaded), threadedWorkers);
  });
}

// CO-01 (PD-OI-018): threaded stays strict without cross-origin isolation and
// fails with a recognized LOSAT diagnostic instead of UNKNOWN.
test('explicit threaded LOSAT without cross-origin isolation reports a recognized diagnostic', async (t) => {
  const { owner, workers } = await setupPage(t);
  globalThis.crossOriginIsolated = false;
  assert.deepEqual(
    { state: owner.losatThreadingPrecondition().state, reason: owner.losatThreadingPrecondition().reason },
    { state: 'unavailable', reason: 'CROSS_ORIGIN_ISOLATION' }
  );
  await assert.rejects(
    owner.runLosatPairsParallel([job], { ...options, executionMode: 'threaded' }),
    (error) => error.code === 'LOSAT_THREADING_UNAVAILABLE' && error.stage === 'losat'
      && error.context.reason === 'CROSS_ORIGIN_ISOLATION'
  );
  assert.equal(workers.length, 0, 'no LOSAT job is dispatched');
  assert.deepEqual(await owner.runLosatPairsParallel([], { ...options, executionMode: 'threaded' }), [],
    'a fully cached rerun dispatches nothing and succeeds');
});

// D-51 (OV-2376): Auto runs every LOSAT program on the threaded engine wherever threading is available, LOSATN
// and TLOSATX too (they keep one thread per job); the serial engine runs only when threading is unavailable or
// after the trap retries.
test('automatic LOSAT runs a small LOSATN workload on the threaded engine when the page is isolated', async (t) => {
  const { owner, workers } = await setupPage(t, { trappedAttempts: 0 });
  const nucleotideJob = { pairIndex: 0, program: 'blastn', querySequenceKey: 'q', subjectSequenceKey: 's', extraArgs: ['--task', 'megablast'] };
  const result = await settleWithin(
    owner.runLosatPairsParallel([nucleotideJob], { ...options, sequences: { q: '>q\nACGT', s: '>s\nACGT' } }),
    5000,
    'automatic LOSATN run'
  );
  assert.deepEqual(result, [{ ...nucleotideJob, text: 'q\ts\t100\n' }]);
  assert.deepEqual(workers.map((worker) => worker.threaded), [true]);
  assert.equal(workers[0].messages.find((message) => message.type === 'run').threadsPerJob, 1);
});

// D-51 (OV-2376): the serial engine (LOSAT web ABI v1) has no task dc-megablast. Every way to the serial engine
// stops before its first search with a named diagnostic; none dispatches a serial job.
for (const [label, executionMode, isolated, trappedAttempts, threadedWorkers] of [
  ['Serial execution', 'serial', true, 0, 0],
  ['Auto without cross-origin isolation', 'auto', false, 0, 0],
  ['Auto after the threaded trap retries', 'auto', true, Infinity, 3]
]) {
  test(`task dc-megablast stops before any serial search: ${label}`, async (t) => {
    const { owner, workers } = await setupPage(t, { trappedAttempts });
    globalThis.crossOriginIsolated = isolated;
    const dcJob = { pairIndex: 0, program: 'blastn', querySequenceKey: 'q', subjectSequenceKey: 's', extraArgs: ['--task', 'dc-megablast'] };
    await assert.rejects(
      settleWithin(owner.runLosatPairsParallel([dcJob], { ...options, executionMode }), 5000, label),
      (error) => error.code === 'COMPARISON_INPUT' && error.stage === 'losat'
        && error.context.reason === 'LOSAT_TASK_THREADED'
    );
    assert.deepEqual(workers.map((worker) => worker.threaded), Array.from({ length: threadedWorkers }, () => true));
  });
}

test('the dc-megablast refusal names the task and threaded execution', async () => {
  const { diagnosticError, normalizeUserFacingError } = await import(new URL('js/utils/error-normalization.js', webRoot).href);
  const model = normalizeUserFacingError(
    diagnosticError('COMPARISON_INPUT', { reason: 'LOSAT_TASK_THREADED' }, { stage: 'losat' }),
    { operation: 'generate' }
  );
  assert.equal(model.code, 'COMPARISON_INPUT');
  assert.match(model.summary, /dc-megablast/);
  assert.match(model.summary, /Threaded/);
});
