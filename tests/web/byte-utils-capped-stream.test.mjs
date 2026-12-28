// The one capped reader of an expanded stream and the one driver of the
// browser's gzip decoder (services/byte-utils.js): a gzip input file
// (`expandGzipBytes`) and a Session (`readSessionText`) stop reading once the
// bytes pass their cap, and a refusal of the decoder is told by where it comes.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { gzipSync } from 'node:zlib';
import { test } from 'node:test';

const { expandGzipBytes, inflateGzip, readCappedStream } = await import('../../gbdraw/web/js/services/byte-utils.js');

/** @param {number[]} sizes */
const chunkStream = (sizes) => {
  const state = { cancelled: false, pulled: 0 };
  const stream = new ReadableStream({
    pull(controller) {
      if (state.pulled === sizes.length) return controller.close();
      controller.enqueue(new Uint8Array(sizes[state.pulled++]));
    },
    cancel() { state.cancelled = true; }
  });
  return { stream, state };
};

test('the capped reader passes every chunk up to the cap', async () => {
  const { stream } = chunkStream([3, 4, 3]);
  const seen = [];
  await readCappedStream(stream, 10, (chunk) => seen.push(chunk.byteLength), () => new Error('over'));
  assert.deepEqual(seen, [3, 4, 3]);
});

test('the capped reader stops past the cap with its error and cancels the stream', async () => {
  const { stream, state } = chunkStream([6, 6, 6]);
  const seen = [];
  await assert.rejects(
    readCappedStream(stream, 10, (chunk) => seen.push(chunk.byteLength), () => new Error('over the cap')),
    /over the cap/
  );
  assert.deepEqual(seen, [6], 'the chunk that passes the cap is not handed on');
  assert.equal(state.cancelled, true);
});

const refusals = {
  overCap: () => new Error('gzip over the cap'),
  cut: () => new Error('gzip cut off'),
  afterEnd: () => new Error('gzip bytes after a member')
};

// PD-OI-116: a gzip input expands up to the cap and is refused past it.
test('expandGzipBytes expands up to the cap and refuses past it', async () => {
  const content = new Uint8Array(4096).fill(0x61);
  const gzip = Uint8Array.from(gzipSync(content));
  assert.deepEqual(await expandGzipBytes(gzip, 4096, refusals), content);
  await assert.rejects(expandGzipBytes(gzip, 4095, refusals), /gzip over the cap/);
  // Bytes that are not gzip are returned as they are, whatever their size.
  const plain = new Uint8Array(8192);
  assert.equal(await expandGzipBytes(plain, 4095, refusals), plain);
});

// OV-4890: gzip data cut off before its end is refused with `cut()`, not the decoder's own error.
test('expandGzipBytes refuses gzip data cut off before its end as cut off', async () => {
  const gzip = Uint8Array.from(gzipSync(new Uint8Array(4096).fill(0x61)));
  await assert.rejects(expandGzipBytes(gzip.slice(0, gzip.byteLength - 4), 4096, refusals), /gzip cut off/);
});

// OV-4936: a BGZF file (bgzip) is read member by member, under one count of the cap, and its last member cut off is
// refused as cut off.
test('expandGzipBytes reads a BGZF file member by member under one cap', async () => {
  const content = readFileSync(new URL('../fixtures/regex_rules.gb', import.meta.url));
  const bgzf = Uint8Array.from(readFileSync(new URL('../fixtures/gzip_members/regex_rules.bgzf.gb.gz', import.meta.url)));
  assert.deepEqual(Buffer.from(await expandGzipBytes(bgzf, content.byteLength, refusals)), content);
  await assert.rejects(expandGzipBytes(bgzf, content.byteLength - 1, refusals), /gzip over the cap/);
  await assert.rejects(expandGzipBytes(bgzf.slice(0, bgzf.byteLength - 40), content.byteLength, refusals), /gzip cut off/);
});

// A decoder that refuses where Chromium does: a write of bytes after its member (marked 0x21 here), the close of
// data that ends inside it (a last piece marked 0x3f). Node's own decoder refuses both at the close.
class SplitRefusalDecoder {
  constructor() {
    let last = 0;
    const stream = new TransformStream({
      transform(chunk, controller) {
        if (chunk[0] === 0x21) throw new TypeError('Junk found after end of compressed data.');
        last = chunk[0];
        controller.enqueue(chunk);
      },
      flush() {
        if (last === 0x3f) throw new TypeError('Unexpected end of file.');
      }
    });
    this.readable = stream.readable;
    this.writable = stream.writable;
  }
}

test('inflateGzip tells bytes after a member from data cut off by the refused write or close', async () => {
  const real = globalThis.DecompressionStream;
  globalThis.DecompressionStream = SplitRefusalDecoder;
  /** @param {number[][]} pieces */
  const source = (pieces) => new ReadableStream({
    pull(controller) {
      if (pieces.length === 0) return controller.close();
      controller.enqueue(Uint8Array.from(pieces.shift()));
    }
  });
  try {
    const seen = [];
    await inflateGzip(source([[1, 2], [3]]), 10, (chunk) => seen.push(...chunk), refusals);
    assert.deepEqual(seen, [1, 2, 3]);
    await assert.rejects(inflateGzip(source([[1, 2], [0x21]]), 10, () => {}, refusals), /gzip bytes after a member/);
    await assert.rejects(inflateGzip(source([[1, 2], [0x3f]]), 10, () => {}, refusals), /gzip cut off/);
    // The cap stays the cap's, whatever the feed then meets.
    await assert.rejects(inflateGzip(source([[1, 2, 3, 4], [0x21]]), 3, () => {}, refusals), /gzip over the cap/);
    // A failed read of the source passes as it is: it says nothing of the gzip data.
    const failure = new TypeError('network error');
    const failing = new ReadableStream({ pull() { throw failure; } });
    await assert.rejects(inflateGzip(failing, 10, () => {}, refusals), (error) => error === failure);
  } finally {
    globalThis.DecompressionStream = real;
  }
});
