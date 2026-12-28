import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import test from 'node:test';

globalThis.location = { href: 'https://example.test/gbdraw/web/' };
globalThis.self = {};
const { EXPECTED_WEB_RUNTIME_CAPABILITIES } = await import(
  '../../gbdraw/web/js/services/runtime-capabilities.js'
);
// Exercise the private Worker staging owner without adding a production export.
const workerUrl = new URL('../../gbdraw/web/js/workers/diagram-generation-worker.js', import.meta.url);
const workerSource = (await readFile(workerUrl, 'utf8')).replace(
  /from '([^']+)'/g, (_match, path) => `from '${new URL(path, workerUrl)}'`
);
let workerNumber = 0;
const loadStagingOwner = () => import(`data:text/javascript;base64,${Buffer.from(
  `${workerSource}\nexport { prepareCanonicalResources, HELPER_OPERATION_SPECS };\n// instance ${++workerNumber}`
).toString('base64')}`);

// The Worker places a staged Blob as a WORKERFS file node, which reads the Blob at each read (FileReaderSync,
// which Node lacks): the fake reads each staged Blob's bytes before the owner places it (`readAhead`), and a
// node reads them, or fails as the browser does once the Blob no longer reads.
/** @type {WeakMap<Blob, Uint8Array | Error>} */
const blobBytes = new WeakMap();
const readAhead = async (payload) => {
  const blobs = [...(payload?.stagedResources ?? []), ...(payload?.files ?? [])].map(({ blob }) => blob);
  for (const blob of blobs) {
    if (blob instanceof Blob) blobBytes.set(blob, await blob.arrayBuffer().then((bytes) => new Uint8Array(bytes), (error) => error));
  }
};
class InputNode {
  constructor(contents) { this.contents = contents; this.size = contents.size; this.stream_ops = null; }
  bytes() {
    const bytes = blobBytes.get(this.contents);
    if (bytes instanceof Error) throw bytes;
    assert.ok(bytes, 'the fake read this Blob ahead');
    return bytes;
  }
}
class MemoryFS {
  entries = new Map();
  ErrnoError = class ErrnoError extends Error {};
  filesystems = { WORKERFS: {
    FILE_MODE: 0o100555, reader: {}, stream_ops: {},
    createNode: (parent, name, _mode, _dev, contents) => {
      const node = new InputNode(contents);
      this.entries.set(`${parent}/${name}`, node);
      return node;
    }
  } };
  lookupPath(path) { return { node: path }; }
  analyzePath(path) { return { exists: this.entries.has(path) }; }
  mkdir(path) { this.entries.set(path, null); }
  writeFile(path, bytes) { this.entries.set(path, bytes); }
  unlink(path) { assert.ok(this.entries.delete(path), path); }
  symlink(target, path) { this.entries.set(path, target); }
  read(path) {
    const value = this.entries.get(path);
    if (typeof value === 'string') return this.read(value);
    return value instanceof InputNode ? value.bytes() : value;
  }
  cleanWorkspace(workspace) {
    for (const path of this.entries.keys()) if (path.startsWith(`${workspace}/`) || path === workspace) this.entries.delete(path);
  }
  cacheFiles() {
    return [...this.entries].filter(([path, node]) => path.endsWith('.bin') && node instanceof InputNode)
      .map(([path, node]) => [path, node.bytes(), node]);
  }
}

class StagingWorker {
  static instances = [];
  listeners = new Map();
  messages = [];
  fs = new MemoryFS();
  owner = loadStagingOwner();
  mode = 'success';
  constructor() { StagingWorker.instances.push(this); }
  addEventListener(type, listener) {
    if (!this.listeners.has(type)) this.listeners.set(type, new Set());
    this.listeners.get(type).add(listener);
  }
  removeEventListener(type, listener) { this.listeners.get(type)?.delete(listener); }
  emit(data) { for (const listener of [...(this.listeners.get('message') || [])]) listener({ data }); }
  terminate() { this.terminated = true; this.fs.entries.clear(); }
  postMessage(message) {
    const copy = structuredClone(message);
    this.messages.push(copy);
    if (message.type === 'cancel') {
      // The Worker drains once the operation in flight has ended (D7).
      Promise.resolve(this.operation).then(() => this.emit({ type: 'cancel', id: message.id, ok: true }));
    } else if (message.type === 'init') {
      queueMicrotask(() => this.emit({ type: 'init', id: message.id, ok: true, capabilities: EXPECTED_WEB_RUNTIME_CAPABILITIES }));
    } else if (message.type === 'helper' && message.payload?.resourceManifest) {
      this.operation = this.stageForHelper(structuredClone(message));
    } else if (['helper', 'feature-extraction'].includes(message.type)) {
      queueMicrotask(() => this.emit({ type: message.type, requestId: message.requestId, ok: false, error: { code: 'HELPER_PROTOCOL', stage: 'request-validation', operation: message.operation || 'feature-extraction' } }));
    } else {
      this.operation = this.run(structuredClone(message));
    }
  }
  // A helper stages as the Worker's helpers do: it reads the cache and prunes nothing. The blastp
  // extraction runs the Worker's own operation, whose Python call answers with the text of each file it names.
  async stageForHelper({ requestId, operation, payload }) {
    const workspace = `/helper-${requestId}`;
    const { prepareCanonicalResources, HELPER_OPERATION_SPECS } = await this.owner;
    await readAhead(payload);
    if (operation === 'extractCdsProteinFasta') {
      const text = (path) => (path ? Buffer.from(this.fs.read(path)).toString() : null);
      const callWebJsonHelper = (_name, source, format, fasta) => JSON.stringify({ source: text(source), format, fasta: text(fasta) });
      const pyodide = { FS: this.fs, globals: { get: () => callWebJsonHelper } };
      const result = await HELPER_OPERATION_SPECS[operation].run(pyodide, payload, new Map(), operation, workspace);
      this.fs.cleanWorkspace(workspace);
      this.emit({ type: 'helper', requestId, ok: true, result });
      return;
    }
    const paths = await prepareCanonicalResources({ FS: this.fs }, workspace, payload);
    this.fs.cleanWorkspace(workspace);
    this.emit({ type: 'helper', requestId, ok: true, result: { staged: Object.keys(paths) } });
  }
  async run({ requestId, payload }) {
    const workspace = `/request-${requestId}`;
    try {
      const { prepareCanonicalResources } = await this.owner;
      await readAhead(payload);
      const paths = await prepareCanonicalResources({ FS: this.fs }, workspace, payload, { requestId, prune: true });
      const content = Object.fromEntries(Object.entries(paths).map(([id, path]) => [id, Buffer.from(this.fs.read(path)).toString()]));
      this.fs.cleanWorkspace(workspace);
      this.staged?.();
      if (this.mode === 'hold') return;
      if (this.mode === 'protocol-error') throw new Error('Worker protocol failure after staging');
      this.emit({ type: 'run', requestId, ok: true, results: this.mode === 'python-error'
        ? { error: { code: 'INPUT_INVALID', operation: 'generate', stage: 'render' } }
        : [{ name: 'out.svg', content: JSON.stringify(content) }] });
    } catch (error) {
      this.fs.cleanWorkspace(workspace);
      this.emit({ type: 'run', requestId, ok: false, error: { code: 'UNKNOWN', operation: 'generate', stage: this.mode === 'protocol-error' ? 'unknown' : 'resource-staging' } });
    }
  }
  latestRun() { return this.messages.filter(m => m.type === 'run').at(-1); }
}
globalThis.Worker = StagingWorker;
const { runDiagramGeneration, runDiagramHelperOperation, runFeatureExtraction, cancelDiagramGeneration, disposeDiagramGenerationWorker,
  setDiagramResourceRetainSource } = await import(
  '../../gbdraw/web/js/services/diagram-generation.js'
);
const payload = values => ({
  request: { records: Object.keys(values).map(resourceId => ({ source: { kind: 'genbank', resourceId } })) },
  resources: Object.fromEntries(Object.entries(values).map(([id, value]) => [id, {
    name: `${id}.gb`, kind: 'genbank', size: Buffer.byteLength(value), encoding: 'base64', data: Buffer.from(value).toString('base64')
  }]))
});
const run = values => runDiagramGeneration(payload(values));
const transferred = worker => worker.latestRun().payload.stagedResources.map(r => r.resourceId);
const content = response => JSON.parse(response.results[0].content);
const current = () => StagingWorker.instances.at(-1);
test.afterEach(() => { disposeDiagramGenerationWorker(); setDiagramResourceRetainSource(null); delete globalThis.__GBDRAW_TEST_HOOKS__; });

test('W2/W4/W5: structured Python rejection acknowledges changed bytes, and A recovers once', async () => {
  const a = await run({ source: 'AAAA' });
  const worker = current();
  assert.deepEqual(transferred(worker), ['source']);
  assert.deepEqual(content(await run({ source: 'AAAA' })), content(a));
  assert.deepEqual(transferred(worker), []);
  const aToken = worker.latestRun().payload.resourceManifest[0].cacheToken;
  worker.mode = 'python-error';
  assert.ok((await run({ source: 'BBBB' })).results.error);
  assert.deepEqual(transferred(worker), ['source']);
  assert.notEqual(worker.latestRun().payload.resourceManifest[0].cacheToken, aToken);
  assert.equal(worker.terminated, undefined);
  await run({ source: 'BBBB' });
  assert.deepEqual(transferred(worker), [], 'rejected render still acknowledged raw resource ownership');
  worker.mode = 'success';
  assert.deepEqual(content(await run({ source: 'AAAA' })), content(a));
  assert.deepEqual(transferred(worker), ['source']);
  assert.equal(current(), worker);
  assert.equal(worker.fs.cacheFiles().length, 1);
});

test('W3: accepted A-B-A uses exact bytes with replacement under the same ID', async () => {
  for (const text of ['AAAA', 'BBBB', 'AAAA']) {
    assert.deepEqual(content(await run({ source: text })), { source: text });
    assert.deepEqual(transferred(current()), ['source']);
  }
});

test('W6: rejected A+C prunes B; restored A+B transfers B and reuses only A', async () => {
  const a = await run({ shared: 'A', original: 'B' });
  const worker = current();
  worker.mode = 'python-error';
  await run({ shared: 'A', candidate: 'C' });
  assert.deepEqual(transferred(worker), ['candidate']);
  assert.deepEqual(worker.fs.cacheFiles().map(([, bytes]) => Buffer.from(bytes).toString()).sort(), ['A', 'C']);
  worker.mode = 'success';
  assert.deepEqual(content(await run({ shared: 'A', original: 'B' })), content(a));
  assert.deepEqual(transferred(worker), ['original']);
  assert.deepEqual(worker.fs.cacheFiles().map(([, bytes]) => Buffer.from(bytes).toString()).sort(), ['A', 'B']);
});

test('W7: protocol failure after staging terminates the Worker and resets main knowledge', async () => {
  await run({ source: 'A' });
  const worker = current();
  worker.mode = 'protocol-error';
  await assert.rejects(run({ source: 'B' }), error => error.code === 'UNKNOWN' && error.operation === 'generate');
  assert.equal(worker.terminated, true);
  assert.equal(worker.fs.entries.size, 0);
  assert.deepEqual(content(await run({ source: 'A' })), { source: 'A' });
  assert.notEqual(current(), worker);
  assert.deepEqual(transferred(current()), ['source']);
});

test('partial staging failure releases replaced files and cannot advertise the old cache', async () => {
  await run({ first: 'A', second: 'B' });
  const worker = current();
  const workerfs = worker.fs.filesystems.WORKERFS;
  const create = workerfs.createNode;
  let writes = 0;
  workerfs.createNode = (...args) => {
    if (++writes === 2) throw new Error('Injected cache file creation failure');
    return create(...args);
  };
  await assert.rejects(run({ first: 'C', second: 'D' }), error => error.code === 'UNKNOWN' && error.stage === 'resource-staging');
  assert.equal(writes, 2);
  assert.equal(worker.terminated, true);
  assert.equal(worker.fs.entries.size, 0);
  assert.deepEqual(content(await run({ first: 'A', second: 'B' })), { first: 'A', second: 'B' });
  assert.deepEqual(transferred(current()), ['first', 'second']);
});

test('pre-dispatch validation and auxiliary input errors leave the render resource cache unchanged', async () => {
  await run({ source: 'A' });
  const worker = current();
  const invalid = payload({ source: 'B' });
  invalid.resources.source.size = -1;
  await assert.rejects(runDiagramGeneration(invalid), error => error.code === 'RESOURCE_INVALID' && error.stage === 'resource-staging');
  assert.equal(worker.messages.filter(m => m.type === 'run').length, 1);
  await assert.rejects(runDiagramHelperOperation('listSequenceRecords', {}), error => error.code === 'HELPER_PROTOCOL' && error.stage === 'request-validation');
  await assert.rejects(runFeatureExtraction({}), error => error.code === 'HELPER_PROTOCOL' && error.stage === 'request-validation');
  assert.deepEqual(content(await run({ source: 'A' })), { source: 'A' });
  assert.deepEqual(transferred(worker), []);
  assert.equal(current(), worker);
  assert.equal(worker.terminated, undefined);
});

test('W8: cancel after staging releases Worker ownership and transfers A to a new Worker', async () => {
  await run({ source: 'A' });
  const worker = current();
  worker.mode = 'hold';
  const staged = new Promise(resolve => { worker.staged = resolve; });
  const pending = run({ source: 'B' });
  const rejected = assert.rejects(pending, /canceled/);
  await staged;
  cancelDiagramGeneration();
  await rejected;
  assert.equal(worker.terminated, true);
  assert.deepEqual(content(await run({ source: 'A' })), { source: 'A' });
  assert.deepEqual(transferred(current()), ['source']);
});

test('W8 with an interrupt buffer: the kept Worker drains and A is transferred to it again', async () => {
  globalThis.crossOriginIsolated = true;
  try {
    await run({ source: 'A' });
    const worker = current();
    worker.mode = 'hold';
    const staged = new Promise(resolve => { worker.staged = resolve; });
    const pending = run({ source: 'B' });
    const rejected = assert.rejects(pending, /canceled/);
    await staged;
    cancelDiagramGeneration();
    await rejected;
    worker.mode = 'success';
    // Staging B pruned A from the kept Worker's cache: the page sends it again.
    assert.deepEqual(content(await run({ source: 'A' })), { source: 'A' });
    assert.equal(worker.terminated, undefined);
    assert.equal(current(), worker);
    assert.deepEqual(transferred(worker), ['source']);
  } finally {
    delete globalThis.crossOriginIsolated;
  }
});

test('W9: unadmitted B has no delayed promotion; A recovers with its bytes', async () => {
  await run({ source: 'A' });
  const worker = current();
  const candidate = await run({ source: 'B' });
  assert.equal('finalizeResourcePromotion' in candidate, false);
  // Caller rejects the Result: no artifact publication or cache callback.
  assert.deepEqual(content(await run({ source: 'A' })), { source: 'A' });
  assert.deepEqual(transferred(worker), ['source']);
  assert.equal(current(), worker);
});

test('cancel during response handling cannot republish disposed Worker cache knowledge', async () => {
  await run({ source: 'A' });
  let release;
  let entered;
  const held = new Promise(resolve => { release = resolve; });
  const response = new Promise(resolve => { entered = resolve; });
  globalThis.__GBDRAW_TEST_HOOKS__ = { beforeDiagramGenerationResponse: () => { entered(); return held; } };
  const pending = run({ source: 'B' });
  const rejected = assert.rejects(pending, /canceled/);
  await response;
  cancelDiagramGeneration();
  await rejected;
  delete globalThis.__GBDRAW_TEST_HOOKS__;
  await run({ source: 'A' });
  assert.deepEqual(transferred(current()), ['source']);
  release();
  await Promise.resolve();
  await run({ source: 'A' });
  assert.deepEqual(transferred(current()), []);
});

// A4 (IN-A): the Worker keeps every committed drawing's resources by content token.
const cachedTexts = worker => worker.fs.cacheFiles().map(([, bytes]) => Buffer.from(bytes).toString()).sort();
test('alternating drawings transfer nothing again, and a resource no drawing names is released', async () => {
  const committed = [];
  setDiagramResourceRetainSource({ readCommittedResourceSets: () => committed, readDraftHeldFiles: () => [] });
  const circular = payload({ 'circular-source': 'CIRCULAR' });
  const linear = payload({ 'linear-first': 'LINEAR 1', 'linear-second': 'LINEAR 2' });
  assert.deepEqual(content(await runDiagramGeneration(circular)), { 'circular-source': 'CIRCULAR' });
  const worker = current();
  committed.push(circular);
  await runDiagramGeneration(linear);
  assert.deepEqual(transferred(worker), ['linear-first', 'linear-second']);
  committed.push(linear);
  assert.deepEqual(content(await runDiagramGeneration(circular)), { 'circular-source': 'CIRCULAR' });
  assert.deepEqual(transferred(worker), [], 'Circular again reuses its resource');
  assert.deepEqual(content(await runDiagramGeneration(linear)), { 'linear-first': 'LINEAR 1', 'linear-second': 'LINEAR 2' });
  assert.deepEqual(transferred(worker), [], 'Linear again reuses its resources');
  assert.deepEqual(cachedTexts(worker), ['CIRCULAR', 'LINEAR 1', 'LINEAR 2']);
  committed.splice(0, 1);
  await runDiagramGeneration(linear);
  assert.deepEqual(cachedTexts(worker), ['LINEAR 1', 'LINEAR 2'], 'no drawing names the Circular resource');
  await runDiagramGeneration(circular);
  assert.deepEqual(transferred(worker), ['circular-source']);
});

// Show Depth off (gbdraw/web/CLAUDE.md, Runtime data flow): the Worker keeps a file while a drawing's
// draft holds it now, names it as held only to that drawing's renders, and drops it once no draft holds it.
test('a hidden Depth file stays while its draft holds it and goes at the other drawing\'s next Generate once dropped', async () => {
  const committed = [];
  const drafts = { circular: [], linear: [] };
  setDiagramResourceRetainSource({
    readCommittedResourceSets: () => committed,
    readDraftHeldFiles: () => Object.entries(drafts).map(([drawingId, files]) => ({ drawingId, files }))
  });
  const shown = payload({ 'circular-source': 'CIRCULAR', 'circular-depth': 'DEPTH' });
  const hidden = payload({ 'circular-source': 'CIRCULAR' });
  const linear = payload({ 'linear-source': 'LINEAR' });
  const heldTokens = worker => worker.latestRun().payload.heldResourceTokens;
  await runDiagramGeneration(shown, { drawingId: 'circular' });
  const worker = current();
  const depthToken = worker.latestRun().payload.resourceManifest[1].cacheToken;
  drafts.circular = [shown.resources['circular-depth']];
  await runDiagramGeneration(hidden, { drawingId: 'circular' });
  assert.deepEqual(heldTokens(worker), [depthToken]);
  committed[0] = hidden;
  for (let render = 0; render < 2; render += 1) {
    await runDiagramGeneration(linear, { drawingId: 'linear' });
    assert.deepEqual(heldTokens(worker), [], 'Linear holds no Circular file');
    committed[1] = linear;
    assert.deepEqual(cachedTexts(worker), ['CIRCULAR', 'DEPTH', 'LINEAR'], 'the Circular draft still holds DEPTH');
  }
  drafts.circular = [];
  await runDiagramGeneration(linear, { drawingId: 'linear' });
  assert.deepEqual(cachedTexts(worker), ['CIRCULAR', 'LINEAR'], 'no draft holds DEPTH');
  await runDiagramGeneration(shown, { drawingId: 'circular' });
  assert.deepEqual(transferred(worker), ['circular-depth']);
});

test('equal bytes under two resource IDs travel once and share one cache file', async () => {
  const response = await run({ first: 'SAME', second: 'SAME' });
  assert.deepEqual(content(response), { first: 'SAME', second: 'SAME' });
  const manifest = current().latestRun().payload.resourceManifest;
  assert.equal(manifest[0].cacheToken, manifest[1].cacheToken);
  assert.match(manifest[0].cacheToken, /^[0-9a-f]{64}$/);
  assert.deepEqual(transferred(current()), ['first']);
  assert.deepEqual(cachedTexts(current()), ['SAME']);
});

const helperLeavesCaches = async (operation, helperPayload) => {
  await run({ first: 'A', second: 'B' });
  const worker = current();
  const { resources } = payload({ first: 'A' });
  const reply = await runDiagramHelperOperation(operation, { ...helperPayload, resources });
  assert.deepEqual(reply.result, { staged: ['first'] });
  assert.deepEqual(worker.messages.filter(m => m.type === 'helper').map(m => m.payload.stagedResources), [[]]);
  assert.deepEqual(content(await run({ first: 'A', second: 'B' })), { first: 'A', second: 'B' });
  assert.deepEqual(transferred(worker), []);
  assert.equal(worker.fs.cacheFiles().length, 2);
};

test('a helper that stages part of the drawing leaves both staging caches to the next Generate (OV-1590)', () => (
  helperLeavesCaches('readFeatureOverrideTable', { canonicalRequest: payload({ first: 'A' }).request })
));

// A helper stages a resource without a File (a Loaded drawing's committed request) under the name Load gave its file,
// as a render does (`resourceNames`, `committedResourceReadNameMap`): Python reads a depth file's format and names an
// input in its errors by it (OV-4149, D-62). The names stay on the page; the Worker receives the manifest.
test('a helper stages a resource without a File under the name resourceNames gives it, not its stored name', async () => {
  const { request, resources } = payload({ first: 'A' });
  const reply = await runDiagramHelperOperation('readFeatureOverrideTable', {
    canonicalRequest: request, resources, resourceNames: { first: 'x.bed~' }
  });
  assert.deepEqual(reply.result, { staged: ['first'] });
  const sent = current().messages.filter(m => m.type === 'helper').at(-1).payload;
  assert.deepEqual(sent.resourceManifest.map(({ resourceId, name }) => [resourceId, name]), [['first', 'x.bed~']]);
  assert.equal(Object.hasOwn(sent, 'resourceNames'), false);
});

test('the blastp extraction stages one record source by its resource id (OV-1555)', async () => {
  await run({ first: 'A', second: 'B' });
  const worker = current();
  const { resources } = payload({ first: 'A' });
  const reply = await runDiagramHelperOperation('extractCdsProteinFasta', {
    recordSource: { kind: 'genbank', resourceId: 'first' }, format: 'genbank', isCircular: null, resources
  });
  assert.deepEqual(reply.result, { source: 'A', format: 'genbank', fasta: null });
  assert.deepEqual(worker.messages.filter(m => m.type === 'helper').map(m => m.payload.stagedResources), [[]]);
  assert.deepEqual(content(await run({ first: 'A', second: 'B' })), { first: 'A', second: 'B' });
  assert.deepEqual(transferred(worker), []);
});

// A GFF3 record source names two resources: the Worker passes the GFF3 file as the
// record source and the FASTA file as its sequences, whichever order they were staged in.
test('the blastp extraction reads a staged GFF3 and FASTA pair in their roles (OV-1555)', async () => {
  const resource = (kind, name, text) => ({
    name, kind, size: Buffer.byteLength(text), encoding: 'base64', data: Buffer.from(text).toString('base64')
  });
  const resources = { 'pair-fasta': resource('fasta', 'pair.fasta', '>G1\nATG\n'), 'pair-gff3': resource('gff3', 'pair.gff', '##gff-version 3\n') };
  const recordSource = { kind: 'gffFasta', gffResourceId: 'pair-gff3', fastaResourceId: 'pair-fasta' };
  await runDiagramGeneration({ request: { records: [{ source: recordSource }] }, resources });
  const worker = current();
  const reply = await runDiagramHelperOperation('extractCdsProteinFasta', { recordSource, format: 'gff', isCircular: null, resources });
  assert.deepEqual(reply.result, { source: '##gff-version 3\n', format: 'gff', fasta: '>G1\nATG\n' });
  assert.deepEqual(worker.messages.filter(m => m.type === 'helper').map(m => m.payload.stagedResources), [[]]);
});

// A token names its bytes. Staging a token the Worker already caches at the same size keeps that
// file: records Python read from it before stay readable, since Python refuses a file whose inode
// or modification time changed under them.
test('a resource sent again after a cancel keeps the cache file its earlier records read', async () => {
  globalThis.crossOriginIsolated = true;
  try {
    const committed = [];
    setDiagramResourceRetainSource({ readCommittedResourceSets: () => committed, readDraftHeldFiles: () => [] });
    const a = payload({ source: 'A' });
    await runDiagramGeneration(a);
    committed.push(a);
    const worker = current();
    const [[path, , node]] = worker.fs.cacheFiles();
    worker.mode = 'hold';
    const staged = new Promise(resolve => { worker.staged = resolve; });
    const rejected = assert.rejects(run({ source: 'B' }), /canceled/);
    await staged;
    cancelDiagramGeneration();
    await rejected;
    worker.mode = 'success';
    assert.deepEqual(content(await runDiagramGeneration(a)), { source: 'A' });
    assert.equal(current(), worker);
    assert.deepEqual(transferred(worker), ['source'], 'the page sends A again after the cancel');
    assert.equal(worker.fs.entries.get(path), node, 'the cached file of A stays, and reads the Blob sent again');
  } finally {
    delete globalThis.crossOriginIsolated;
  }
});

// OV-2749: the page sends each input as a Blob (its copy's File, PD-OI-121), and the Worker reads it where
// it lies, through a WORKERFS file node, never whole: only a one-byte read checks at staging that the browser reads
// it. A token's node reads the Blob the page sent last, so once the page deleted that copy (and forgot the token,
// services/diagram-resource-staging.js) it sends the new copy's Blob, which the same node then reads. A staged
// Blob that no longer reads fails with INPUT_UNREADABLE; no read of a whole input can run out of memory here.
test('the Worker reads a staged Blob in place, reads the new copy the page sends for its token, and names a Blob that does not read (OV-2749)', async () => {
  const { prepareCanonicalResources } = await loadStagingOwner();
  const fs = new MemoryFS();
  const reads = [];
  class CopyFile extends Blob {
    deleted = false;
    async arrayBuffer() {
      reads.push(this.size);
      if (this.deleted) throw new DOMException('The copy was deleted.', 'NotFoundError');
      return super.arrayBuffer();
    }
    slice(...args) {
      const piece = Object.assign(new CopyFile([super.slice(...args)]), { deleted: this.deleted });
      return piece;
    }
  }
  const token = 'a'.repeat(64);
  const entry = (blob) => ({ resourceId: 'source', cacheToken: token, size: blob.size, name: 'a.gb', kind: 'genbank' });
  const stage = async (workspace, blob, staged) => {
    const stagedResources = staged ? [{ resourceId: 'source', cacheToken: token, blob }] : [];
    // The fake node reads what the browser would read of the Blob now.
    if (staged) blobBytes.set(blob, blob.deleted ? new DOMException('gone', 'NotFoundError') : new Uint8Array(await Blob.prototype.arrayBuffer.call(blob)));
    return prepareCanonicalResources({ FS: fs }, workspace, {
      resourceManifest: [entry(blob)], stagedResources, retainedResourceTokens: [] }, { prune: true });
  };
  const copy = new CopyFile(['LOCUS A\n//\n']);
  const first = await stage('/w1', copy, true);
  assert.equal(Buffer.from(fs.read(first.source)).toString(), 'LOCUS A\n//\n');
  assert.deepEqual(reads, [1], 'the Worker read one byte of the input, not the whole Blob');
  const [[path, , node]] = fs.cacheFiles();
  assert.equal(node.contents, copy, 'the cache node reads the Blob the page sent');
  fs.cleanWorkspace('/w1');
  const held = await stage('/w2', copy, false);
  assert.equal(Buffer.from(fs.read(held.source)).toString(), 'LOCUS A\n//\n', 'a held token reads its node');
  fs.cleanWorkspace('/w2');
  // The page deleted the copy: the node's Blob no longer reads, and the page sends the new copy's Blob.
  copy.deleted = true;
  blobBytes.set(copy, new DOMException('gone', 'NotFoundError'));
  const newCopy = new CopyFile(['LOCUS A\n//\n']);
  const resent = await stage('/w3', newCopy, true);
  assert.equal(fs.entries.get(path), node, 'the cache keeps its file: records read from it keep reading it');
  assert.equal(node.contents, newCopy, 'which reads the new copy');
  assert.equal(Buffer.from(fs.read(resent.source)).toString(), 'LOCUS A\n//\n');
  fs.cleanWorkspace('/w3');
  await assert.rejects(stage('/w4', copy, true), (error) => (
    error.code === 'INPUT_UNREADABLE' && error.stage === 'resource-staging'));
  assert.ok(reads.every((size) => size <= 1), 'no staging read a whole input');
});
