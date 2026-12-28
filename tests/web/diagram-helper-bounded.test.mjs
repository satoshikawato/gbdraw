import assert from 'node:assert/strict';
import test from 'node:test';
import { sendBoundedJson } from '../../gbdraw/web/js/services/bounded-json-transport.js';
import { EXPECTED_WEB_RUNTIME_CAPABILITIES } from '../../gbdraw/web/js/services/runtime-capabilities.js';

globalThis.location = { href: 'https://example.test/gbdraw/web/' };
class ReplyWorker {
  static instances = [];
  static malformed = false;
  static gate = null;
  constructor() { this.listeners = new Map(); this.acks = 0; this.parts = 0; ReplyWorker.instances.push(this); }
  addEventListener(type, listener) {
    if (!this.listeners.has(type)) this.listeners.set(type, new Set());
    this.listeners.get(type).add(listener);
  }
  removeEventListener(type, listener) { this.listeners.get(type)?.delete(listener); }
  emit(data) { this.listeners.get('message')?.forEach((listener) => listener({ data })); }
  terminate() { this.terminated = true; }
  postMessage(message) {
    if (message.type === 'init') {
      queueMicrotask(() => this.emit({ type: 'init', id: message.id, ok: true,
        capabilities: EXPECTED_WEB_RUNTIME_CAPABILITIES }));
    } else if (message.type === 'auxiliary-ack') {
      this.acks++;
      this.ack?.();
    } else if (message.type === 'helper') {
      const envelope = { type: 'helper', requestId: message.requestId };
      queueMicrotask(async () => {
        if (ReplyWorker.malformed) {
          this.emit({ ...envelope, status: 'part', kind: 'batch', path: [], index: 7, value: [] });
          return;
        }
        await ReplyWorker.gate;
        this.emit({ ...envelope, requestId: message.requestId + 1, status: 'part', kind: 'value', path: [], value: 'stale' });
        await sendBoundedJson(message.payload.expected, (part, transfer = []) => new Promise((resolve) => {
          this.ack = resolve;
          this.parts++;
          this.emit(structuredClone({ ...envelope, status: 'part', ...part }, { transfer }));
        }));
        this.emit({ ...envelope, ok: true });
        this.emit({ ...envelope, ok: true });
      });
    }
  }
}
globalThis.Worker = ReplyWorker;
const { runDiagramHelperOperation, disposeDiagramGenerationWorker, DIAGRAM_HELPER_OPERATIONS } = await import('../../gbdraw/web/js/services/diagram-generation.js');
const cache = await import('../../gbdraw/web/js/services/file-content-cache.js');

// The Worker reads a helper's file where it lies, the File's copy (PD-OI-121): a running helper is a use of that
// copy, so removing the file while the helper runs leaves the copy until the request settles.
test('a running helper holds the copy its file reads and lets it go as the request settles', async () => {
  const copies = [];
  cache.useInputCopyStore({
    openWriter: async () => {
      const pieces = [];
      return {
        write: async (buffer) => { pieces.push(new Uint8Array(buffer.slice(0))); return buffer; },
        finish: async () => {
          const copy = { file: new File(pieces, 'copy.bin'), deleted: false };
          copies.push(copy);
          return { read: async () => new Uint8Array(await copy.file.arrayBuffer()), blob: async () => copy.file,
            release: () => { copy.deleted = true; } };
        },
        abort: () => {}
      };
    }
  });
  const file = new File(['>chosen\nACGT\n'], 'chosen.fa');
  let open;
  ReplyWorker.gate = new Promise((resolve) => { open = resolve; });
  try {
    cache.keepFileCopy(file);
    const input = await cache.helperInputFile('source', file);
    assert.equal(input.blob, copies[0].file, 'the helper is sent the copy, which the Worker reads in place');
    const running = runDiagramHelperOperation(DIAGRAM_HELPER_OPERATIONS.EXTRACT_FIRST_FASTA,
      { expected: { done: true }, files: [input] });
    cache.releaseFileCopy(file);
    await new Promise((resolve) => setTimeout(resolve, 0));
    assert.equal(copies[0].deleted, false, 'the running helper still reads the copy');
    open();
    assert.deepEqual((await running).result, { done: true });
    await new Promise((resolve) => setTimeout(resolve, 0));
    assert.equal(copies[0].deleted, true, 'the settled request gives the copy back');
  } finally {
    ReplyWorker.gate = null;
    cache.useInputCopyStore(null);
    disposeDiagramGenerationWorker();
  }
});

test('the real helper client assembles large replies privately and releases listeners once', async () => {
  const expected = { text: 'α😀\ud800'.repeat(80000), rows: Array.from({ length: 2000 }, (_, index) => ({ index })) };
  try {
    const response = await runDiagramHelperOperation(DIAGRAM_HELPER_OPERATIONS.EXTRACT_FIRST_FASTA, { expected });
    assert.deepEqual(response.result, expected);
    const worker = ReplyWorker.instances.at(-1);
    assert.ok(worker.acks > 3);
    for (const listeners of worker.listeners.values()) assert.equal(listeners.size, 0);
  } finally { disposeDiagramGenerationWorker(); }
});

test('a malformed helper part rejects without admitting a partial result or acknowledging it', async () => {
  ReplyWorker.malformed = true;
  try {
    await assert.rejects(runDiagramHelperOperation(DIAGRAM_HELPER_OPERATIONS.EXTRACT_FIRST_FASTA), { code: 'RESULT_INVALID', stage: 'result-admission' });
    const worker = ReplyWorker.instances.at(-1);
    assert.equal(worker.acks, 0);
    assert.equal(worker.terminated, true, 'release the sender waiting for a part acknowledgement');
    for (const listeners of worker.listeners.values()) assert.equal(listeners.size, 0);
  } finally { ReplyWorker.malformed = false; disposeDiagramGenerationWorker(); }
});

// A Generate helper reply keyed per feature (protein maps, identity manifests): its part messages
// and acknowledgements follow the reply size, not the number of keys.
test('helper replies send bounded messages by size, not one message and ACK per feature', async () => {
  const ids = Array.from({ length: 4000 }, (_, index) => `f_${String(index).padStart(64, '0')}`);
  const expected = {
    protein_map: Object.fromEntries(ids.map((id, index) => [id, `p_${index}`])),
    identity_manifest: { features: ids.map((id, index) => ({ id, start: index, end: index + 9 })) }
  };
  try {
    const response = await runDiagramHelperOperation(DIAGRAM_HELPER_OPERATIONS.EXTRACT_FIRST_FASTA, { expected });
    assert.deepEqual(response.result, expected);
    const worker = ReplyWorker.instances.at(-1);
    assert.deepEqual({ parts: worker.parts, acks: worker.acks }, { parts: 38, acks: 38 });
  } finally { disposeDiagramGenerationWorker(); }
});
