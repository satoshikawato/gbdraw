// The Worker's reads of input bytes at an offset (OV-4935) and its Cancel during a parse (OV-4894), in the
// vendored Pyodide with this checkout's gbdraw and the Worker's own Python helpers (PYTHON_HELPERS, which start
// the Worker's state as each boot does). In Pyodide, Python's own seek and os.pread refuse an offset past 2^31
// (OverflowError); the Worker's range reader positions the file through Emscripten's file system with a
// JavaScript number, so a record sequence reads every byte of an input past 2 GiB and past 4 GiB, also when the
// heap that receives the bytes lies above 2 GiB. A Cancel the page writes into the interrupt buffer during a
// parse stops it at its next block, so the Worker answers the drain and is kept instead of terminated.
import assert from 'node:assert/strict';
import { closeSync, ftruncateSync, openSync, writeFileSync, writeSync } from 'node:fs';
import path from 'node:path';
import { gzipSync } from 'node:zlib';
import { after, test } from 'node:test';
import { allocateAboveTwoGiB, loadVendoredGbdraw } from './helpers/pyodide-high-heap.mjs';
import { PYTHON_HELPERS } from '../../gbdraw/web/js/app/python-helpers.js';
import { makeTempDirSync, removeTempDir } from './helpers/temp-dir.cjs';

const GIB = 2 ** 30;
const SIZE = 5 * GIB;
// Offsets around 2^31 and 2^32, where a 32-bit offset would wrap, and near the end of the file.
const OFFSETS = Object.freeze([2 ** 31 - 4096, 2 ** 31 + 8, 3 * GIB, 2 ** 32 + 8, SIZE - 4096]);
const marker = (offset) => Buffer.from(`marker at ${offset};`.padEnd(32, '.'));

const folder = makeTempDirSync('gbdraw-range-reader-');
after(() => removeTempDir(folder));
// A sparse file: ftruncate allocates no blocks, only the markers are written.
const sparse = openSync(path.join(folder, 'sparse.bin'), 'w');
try {
  ftruncateSync(sparse, SIZE);
  for (const offset of OFFSETS) writeSync(sparse, marker(offset), 0, 32, offset);
} finally {
  closeSync(sparse);
}

const pyodide = await loadVendoredGbdraw();
pyodide.FS.mkdirTree('/inputs');
pyodide.FS.mount(pyodide.FS.filesystems.NODEFS, { root: folder }, '/inputs');
const interruptBuffer = new Uint8Array(new SharedArrayBuffer(1));
pyodide.setInterruptBuffer(interruptBuffer);
await pyodide.runPythonAsync(PYTHON_HELPERS);
pyodide.runPython(`
import json, os
from gbdraw.io import record_sequences

def read_markers(path, offsets):
    source = record_sequences._SequenceFile(path)
    source.stamp = record_sequences._stamp_of(os.stat(source.path))
    return [source.read_at(offset, 32).decode("ascii") for offset in offsets]
`);

const readMarkers = () => {
  const read = pyodide.globals.get('read_markers');
  try {
    return read('/inputs/sparse.bin', pyodide.toPy(OFFSETS)).toJs();
  } finally {
    read.destroy();
  }
};

test('a record sequence reads the bytes at offsets past 2 GiB and past 4 GiB of its input', () => {
  assert.deepEqual(readMarkers(), OFFSETS.map((offset) => marker(offset).toString('ascii')));
});

test('a gzip input is read at its offsets through the same reader', () => {
  const sequence = 'ACGTTGCA'.repeat(400_000);
  writeFileSync(path.join(folder, 'long.fa.gz'), gzipSync(`>long\n${sequence.match(/.{1,60}/g).join('\n')}\n`));
  const read = pyodide.runPython(`
from gbdraw.io.genome import _read_fasta_records
_records = _read_fasta_records("/inputs/long.fa.gz")
str(_records[0].seq[1_000_003:1_000_011]) + str(_records[0].seq)[-8:] + str(len(_records[0].seq))
  `);
  assert.equal(read, `${sequence.slice(1_000_003, 1_000_011)}${sequence.slice(-8)}${sequence.length}`);
});

test('the reads are right when the bytes they return lie above 2 GiB of the heap', () => {
  const free = allocateAboveTwoGiB(pyodide);
  try {
    assert.deepEqual(readMarkers(), OFFSETS.map((offset) => marker(offset).toString('ascii')));
  } finally {
    free();
  }
});

test('a Cancel during a parse stops it at its next block and keeps no parsed source', () => {
  // The input lies in MEMFS, as the Worker stages it; its reads are counted, and the Cancel arrives in the second.
  const blocks = 12;
  const line = `${'ACGT'.repeat(15)}\n`;
  pyodide.FS.writeFile('/long.fa', `>long\n${line.repeat(Math.ceil((blocks * 2 ** 20) / line.length))}`);
  const node = pyodide.FS.lookupPath('/long.fa').node;
  const reads = { count: 0 };
  const memfsRead = node.stream_ops.read;
  node.stream_ops = {
    ...node.stream_ops,
    read(...args) {
      reads.count += 1;
      if (reads.count === 2) Atomics.store(interruptBuffer, 0, 2); // SIGINT, as the page's Cancel writes it
      return memfsRead.apply(this, args);
    }
  };
  const outcome = JSON.parse(pyodide.runPython(`
from gbdraw.api.prepared import PreparedResourceIdentity, get_or_build_parsed_source
_identity = PreparedResourceIdentity("record-1", "render-resource-1", os.stat("/long.fa").st_size)
try:
    with _WEB_PREPARED_INPUT_CACHE.transaction(resource_paths={"/long.fa": _identity}, diagnostics=None):
        get_or_build_parsed_source(
            ("source", _identity), frozenset({_identity}), lambda: _read_fasta_records("/long.fa")
        )
    _outcome = {"stopped": None}
except KeyboardInterrupt as _error:
    _outcome = {"stopped": str(_error)}
finally:
    clear_web_cancel()
_outcome["parsed"] = len(_WEB_PREPARED_INPUT_CACHE._layers["parsed"])
json.dumps(_outcome)
  `));
  assert.equal(outcome.stopped, 'Canceled at a checkpoint');
  assert.equal(outcome.parsed, 0);
  assert.ok(reads.count <= 4, `the parse read ${reads.count} blocks after a Cancel in the second`);
});
