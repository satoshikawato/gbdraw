// A Linear card whose file holds several records and no chosen record becomes one record card per record, in its
// row (OV-4710, D-281 (a)). A loaded card's reverse goes to every record and its crop and windows to its first
// record; a split that follows an upload keeps File-level values only (IN-04). The shared vector
// tests/fixtures/linear-record-split-vectors.json pins the records a Session 27-30's cards draw; the Python replay
// runs its load cases (tests/test_linear_record_split_vectors.py). Each case runs Load's collapse of empty cards
// (`collapseEmptyLinearSeqList`) and then `splitLinearCardRecords` on each card, as Load and Generate do, and compares
// every field of the vector but "row": the Web's rows are written by the app's record discovery and compacted by the
// drawing, which this test does not run, so the Web side does not pin rows here. The Playwright case "Clear on a
// loaded whole multi-record card splits it on Generate and crops its first record" asserts the drawn rows.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import test from 'node:test';

globalThis.window = {
  Vue: {
    ref: (value) => ({ value }), reactive: (value) => value, shallowRef: (value) => ({ value }),
    computed: (getter) => ({ get value() { return getter(); } })
  }
};
const { collapseEmptyLinearSeqList } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
const { splitLinearCardRecords } = await import('../../gbdraw/web/js/services/drawing/linear-record-split.js');
const { buildDisambiguatedRecordEntries } = await import('../../gbdraw/web/js/services/record-options.js');

const vectors = JSON.parse(readFileSync(new URL('../fixtures/linear-record-split-vectors.json', import.meta.url), 'utf8'));

/** @param {string[]} ids */
const fileRecords = (ids) => ids.map((recordId, index) => ({
  selector: `#${index + 1}`, recordId, recordLength: 4000, detectedTopology: 'linear'
}));

/** @param {{ start: number | null, end: number | null, reverseComplement: boolean }[]} windows */
const storedWindows = (windows) => windows.map(({ start, end, reverseComplement }) => ({ start, end, reverseComplement }));

const runCase = (vector) => {
  const cards = collapseEmptyLinearSeqList(vector.cards);
  return cards.flatMap((card) => {
    const primary = vector.inputType === 'gff' ? card.gff : card.gb;
    const records = fileRecords(vector.fileRecords[primary]);
    const entries = buildDisambiguatedRecordEntries(records);
    const split = splitLinearCardRecords(card, entries, {
      origin: vector.origin, namesOfThisFile: true, inferDefinitions: false
    });
    const values = entries.map((record) => record.value);
    return (split ?? [card]).map((seq) => ({
      card: vector.cards.findIndex((stored) => stored.uid === card.uid),
      record: seq.region_record_id ? values.indexOf(seq.region_record_id) + 1 : 1,
      reverse: seq.region_reverse,
      regionStart: seq.region_start,
      regionEnd: seq.region_end,
      windows: storedWindows(seq.windows),
      losatGencode: seq.losat_gencode,
      fileDefinition: seq.file_definition,
      fileSubtitle: seq.file_subtitle
    }));
  });
};

test('the shared vector holds every case the brief of the split names', () => {
  assert.deepEqual(new Set(vectors.cases.map((vector) => vector.origin)), new Set(['load', 'upload']));
  assert.equal(new Set(vectors.cases.map((vector) => vector.id)).size, vectors.cases.length);
});

for (const vector of vectors.cases) {
  test(`a Linear card's records, every field but the row: ${vector.id}`, () => {
    assert.deepEqual(runCase(vector), vector.expect.map(({ row: _row, ...expected }) => expected));
  });
}

test('the first record card keeps the card uid, so its row and record settings stay with it', () => {
  const [card] = collapseEmptyLinearSeqList([vectors.cases[0].cards[0]]);
  const split = splitLinearCardRecords(card, buildDisambiguatedRecordEntries(fileRecords(['TESTA', 'TESTB'])), {
    origin: 'load', namesOfThisFile: false, inferDefinitions: false
  });
  assert.equal(split?.[0].uid, card.uid);
  assert.notEqual(split?.[1].uid, card.uid);
  // A file that replaced another does not own the card's typed names (OV-486).
  assert.deepEqual(split?.map((seq) => seq.file_definition), ['', '']);
});
