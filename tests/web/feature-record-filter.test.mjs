import assert from 'node:assert/strict';
import test from 'node:test';

// OV-4400: the Features list's record picker and Search features name a Linear record in the UI language, and the
// picker keeps the rows of the record it names by the record's drawn index, never by the shown name.
globalThis.window ??= { Vue: {
  ref: (value) => ({ value }), reactive: (value) => value,
  computed: (getter) => ({ get value() { return getter(); } }), nextTick: async () => {}
} };
const { state } = await import('../../gbdraw/web/js/state.js');
const { SOURCE_LOCALE, setUiLocale } = await import('../../gbdraw/web/js/utils/i18n.js');
const { default: ja } = await import('../../gbdraw/web/js/utils/i18n-catalogs/ja.js');
const { extractFeatureMetadataForPreview } = await import('../../gbdraw/web/js/services/feature-metadata-extraction.js');
const { runFeatureSearch } = await import('../../gbdraw/web/js/app/feature-search/search-core.js');
await (await import('./helpers/drawing-state.mjs')).addStartLinearDrawing();

// One Linear input whose two records carry the same ID, as Python's extraction reads it: each feature names its
// record within the input (`record_idx`), and the input lists its records in order.
const feature = (recordIndex, id) => ({
  id, svg_id: `svg-${id}`, record_id: 'NC_000001', record_idx: recordIndex, type: 'CDS', start: 0, end: 30, strand: '+'
});
const extractLinear = () => extractFeatureMetadataForPreview({
  mode: 'linear',
  lInputType: 'gb',
  linearSeqs: [{ gb: { name: 'two-records.gb' } }],
  regionSpecs: [null],
  recordSelectors: [''],
  reverseFlags: [false],
  readFeatureExtractionDataImpl: async () => ({
    features: [feature(0, 'a'), feature(1, 'b'), feature(1, 'c')],
    record_ids: ['NC_000001', 'NC_000001']
  })
});

/** @param {() => Promise<void> | void} body */
const withLinearList = async (body) => {
  const shownBefore = state.activeDrawingId.value;
  state.activeDrawingId.value = state.drawingOf('linear').id;
  const payload = await extractLinear();
  state.featureCatalog.value = null;
  state.results.value = [];
  state.extractedFeatures.value = payload.extractedFeatures;
  state.featureRecordIds.value = payload.featureRecordIds;
  try {
    await body();
  } finally {
    state.selectedFeatureRecordIdx.value = 0;
    state.extractedFeatures.value = [];
    state.featureRecordIds.value = [];
    state.activeDrawingId.value = shownBefore;
    await setUiLocale(SOURCE_LOCALE);
  }
};

const listedIds = () => state.filteredFeatures.value.map((row) => row.id);

test('the Linear record picker keeps the rows of the record it names when two records show one ID', async () => {
  await withLinearList(() => {
    assert.equal(state.featureRecordPickerVisible.value, true);
    state.selectedFeatureRecordIdx.value = 1;
    assert.deepEqual(listedIds(), ['file0_b', 'file0_c']);
    state.selectedFeatureRecordIdx.value = 0;
    assert.deepEqual(listedIds(), ['file0_a']);
  });
});

// A Linear catalog of two cards: c1 draws its File of two records whole (`c1:1`, `c1:2`), c2 draws one record.
const anchorProfile = { precision: 'exact', operator: 'single', partOrder: 'biological', strand: '+' };
const catalogRow = (recordKey, recordId, id, start) => ({
  recordKey, biologicalFeatureId: id, record_id: recordId, type: 'CDS', start, end: start + 30, strand: 1,
  anchorProfile, qualifiers: { locus_tag: [id] }
});
const renderedRow = (recordKey, id) => ({
  svgId: `svg-${id}`, recordKey, biologicalFeatureId: id, fillColor: '#000000',
  drawnSelector: { hash: `svg-${id}`, location: null, recordLocation: null }
});
const records = [['c1:1', 'NC_000001', 'a'], ['c1:2', 'NC_000002', 'b'], ['c2', 'NC_000003', 'c']];
const linearCatalog = () => ({ schema: 5, items: [{
  resultIndex: 0,
  resultName: 'result-0.svg',
  recordKeys: records.map(([recordKey]) => recordKey),
  biologicalFeatures: records.map(([recordKey, recordId, id], index) => catalogRow(recordKey, recordId, id, index * 100)),
  features: records.map(([recordKey, , id]) => renderedRow(recordKey, id)),
  orthogroups: [],
  annotations: [],
  comparisonMatches: []
}] });
const cards = [
  { uid: 'c1', gb: { name: 'vibrio.gb' }, definition: '<i>Vibrio parahaemolyticus</i>' },
  { uid: 'c2', gb: { name: 'phage.gb' }, definition: '' }
];

test('the Linear record picker and Search features name records as every panel does, in any UI language', async () => {
  const shownBefore = state.activeDrawingId.value;
  const generatedBefore = state.generatedDrawingId.value;
  const drawing = state.drawingOf('linear');
  const cardsBefore = [...drawing.linearSeqs];
  state.activeDrawingId.value = drawing.id;
  state.generatedDrawingId.value = drawing.id;
  drawing.linearSeqs.splice(0, drawing.linearSeqs.length, ...cards);
  const catalog = linearCatalog();
  const { featureRecordIds } = (await import('../../gbdraw/web/js/services/feature-catalog.js'))
    .admitFeatureCatalog(catalog, [{ name: 'result-0.svg' }], { mode: 'linear' }).featureState;
  state.featureCatalog.value = catalog;
  state.featureRecordIds.value = featureRecordIds;
  state.selectedResultIndex.value = 0;
  state.results.value = [{ name: 'result-0.svg', content: '<svg />' }];
  const search = (query) => runFeatureSearch({
    features: state.featureList.value.rows, renderedFeatureIds: new Set(['svg-a', 'svg-b', 'svg-c']), query,
    field: 'record-id', recordLabels: state.featureRecordLabels.value
  }).matches;
  try {
    // The records of one File drawn whole keep its name and add their own IDs, not a "File N" count of drawn records
    // (OV-4430); the record IDs stay the picker's values.
    const expected = ['Vibrio parahaemolyticus · NC_000001', 'Vibrio parahaemolyticus · NC_000002', 'phage.gb'];
    assert.deepEqual(featureRecordIds, ['NC_000001', 'NC_000002', 'NC_000003']);
    assert.deepEqual(state.featureRecordLabels.value, expected);
    // The closed picker shows the parts as <record-name> does: the shared name shrinks, the accession stays whole.
    assert.deepEqual(state.featureRecordNames.value, [
      { name: 'Vibrio parahaemolyticus', detail: 'NC_000001' },
      { name: 'Vibrio parahaemolyticus', detail: 'NC_000002' },
      { name: 'phage.gb', detail: '' }
    ]);
    assert.equal(state.featureList.value.rows.some((row) => 'displayRecordId' in row), false);
    assert.equal(state.featureRecordPickerVisible.value, true);
    state.selectedFeatureRecordIdx.value = 1;
    assert.deepEqual(listedIds(), [state.featureList.value.rows[1].id]);
    assert.deepEqual(search('Vibrio parahaemolyticus · NC_000002'), ['svg-b']);
    // The names carry no English words, so a language change keeps them, and the picker keeps its record.
    await setUiLocale('ja', async () => ({ default: ja }));
    assert.deepEqual(state.featureRecordLabels.value, expected);
    assert.deepEqual(listedIds(), [state.featureList.value.rows[1].id]);
    assert.deepEqual(search('NC_000003'), ['svg-c']);
    assert.deepEqual(search('phage.gb'), ['svg-c']);
  } finally {
    state.selectedFeatureRecordIdx.value = 0;
    state.results.value = [];
    state.featureCatalog.value = null;
    state.featureRecordIds.value = [];
    drawing.linearSeqs.splice(0, drawing.linearSeqs.length, ...cardsBefore);
    state.generatedDrawingId.value = generatedBefore;
    state.activeDrawingId.value = shownBefore;
    await setUiLocale(SOURCE_LOCALE);
  }
});

test('a Linear record list without a catalog names each record by its ID in every UI language', async () => {
  await withLinearList(async () => {
    await setUiLocale('ja', async () => ({ default: ja }));
    assert.deepEqual(state.featureRecordLabels.value, ['NC_000001', 'NC_000001']);
    state.selectedFeatureRecordIdx.value = 1;
    assert.deepEqual(listedIds(), ['file0_b', 'file0_c']);
  });
});

// OV-4434: a Linear Session 27-39 saved each row with its File (`fileIdx`) and its record within that File
// (`record_idx`), and its record list (`featureRecordIds`) by drawn record. Load places each saved row under its drawn
// record from what the Session holds, its record list and its rows (`withSavedDrawnRecordIndexes`).
const { withSavedDrawnRecordIndexes } = await import('../../gbdraw/web/js/services/session-feature-recovery.js');
const savedRow = (fileIdx, recordIdx, id) => ({
  id: `file${fileIdx}_${id}`, svg_id: `svg-${fileIdx}-${id}`, fileIdx, record_idx: recordIdx,
  displayRecordId: `File ${fileIdx + 1}: R${recordIdx}`, type: 'CDS', start: 0, end: 30, strand: '+'
});
/** @param {Record<string, any>} featureState */
const listedBySavedRecord = (featureState) => {
  const placed = withSavedDrawnRecordIndexes(featureState, 'linear');
  const shownBefore = state.activeDrawingId.value;
  state.activeDrawingId.value = state.drawingOf('linear').id;
  state.featureCatalog.value = null;
  state.results.value = [];
  state.extractedFeatures.value = placed.extractedFeatures;
  state.featureRecordIds.value = placed.featureRecordIds;
  try {
    if (!state.featureRecordPickerVisible.value) return [state.filteredFeatures.value.map((row) => row.id)];
    return placed.featureRecordIds.map((_, index) => {
      state.selectedFeatureRecordIdx.value = index;
      return state.filteredFeatures.value.map((row) => row.id);
    });
  } finally {
    state.selectedFeatureRecordIdx.value = 0;
    state.extractedFeatures.value = [];
    state.featureRecordIds.value = [];
    state.activeDrawingId.value = shownBefore;
  }
};

test('a saved Linear row is listed under its drawn record when its File draws two records and the next File one', () => {
  // File 1 draws R0 and R1, File 2 draws R0: drawn records 0, 1, 2.
  const extractedFeatures = [savedRow(0, 0, 'a'), savedRow(0, 1, 'b'), savedRow(1, 0, 'c'), savedRow(0, 1, 'd')];
  const featureState = { extractedFeatures, featureRecordIds: ['File 1: R0', 'File 1: R1', 'File 2: R0'] };
  assert.deepEqual(listedBySavedRecord(featureState), [['file0_a'], ['file0_b', 'file0_d'], ['file1_c']]);
  // A row whose File and record already read as its drawn record is placed at that record: it is kept as saved.
  const placed = withSavedDrawnRecordIndexes(featureState, 'linear');
  assert.equal(placed.extractedFeatures[0], extractedFeatures[0]);
  // A Circular drawing's rows name drawn records already.
  assert.equal(withSavedDrawnRecordIndexes(featureState, 'circular'), featureState);
});

test('saved Linear rows are placed by the record list when every row reads its File as its record', () => {
  // File 1 drew R0, File 2 drew R0 (no rows: an unannotated contig) and R1. The rows of File 2's R1 were saved as File 1
  // (fileIdx 1) and record 1 within it (record_idx 1): their indexes agree, and only the record list places them.
  const featureState = { extractedFeatures: [savedRow(0, 0, 'a'), savedRow(1, 1, 'b')],
    featureRecordIds: ['File 1: R0', 'File 2: R0', 'File 2: R1'] };
  assert.deepEqual(listedBySavedRecord(featureState), [['file0_a'], [], ['file1_b']]);
  // Rows of one record only: the picker stays hidden, and the rows name their drawn record (2) for every other reader.
  const onlyLast = withSavedDrawnRecordIndexes({ ...featureState, extractedFeatures: [savedRow(1, 1, 'b')] }, 'linear');
  assert.deepEqual(onlyLast.extractedFeatures.map((row) => [row.fileIdx, row.record_idx]), [[2, 2]]);
  // Rows that already name their drawn records come back as saved.
  const drawn = { extractedFeatures: [savedRow(0, 0, 'a'), savedRow(0, 0, 'c')], featureRecordIds: featureState.featureRecordIds };
  assert.equal(withSavedDrawnRecordIndexes(drawn, 'linear'), drawn);
});

test('a damaged saved feature list is read as absent', () => {
  // OV-4512: a hand-edited Session whose biological rows are not a list.
  const featureState = { extractedFeatures: [savedRow(0, 0, 'a'), savedRow(1, 0, 'b')], biologicalFeatures: {},
    featureRecordIds: ['File 1: R0', 'File 2: R0'] };
  const placed = withSavedDrawnRecordIndexes(featureState, 'linear');
  assert.deepEqual(placed.extractedFeatures.map((row) => row.record_idx), [0, 1]);
  assert.deepEqual(placed.biologicalFeatures, []);
});

test('saved Linear rows are placed by the record list when a File drew a record that no row names', () => {
  // File 1 drew R0 and R1, File 2 drew R0; no row names File 1's R1. The record list holds which File drew each record.
  const featureState = { extractedFeatures: [savedRow(0, 0, 'a'), savedRow(1, 0, 'b')], featureRecordIds: ['File 1: R0', 'File 1: R1', 'File 2: R0'] };
  assert.deepEqual(listedBySavedRecord(featureState), [['file0_a'], [], ['file1_b']]);
});

test('saved Linear rows that name their drawn record keep a record list naming more Files than Load keeps', () => {
  // The record list is the Result's: it names each File the figure drew, also when Load keeps fewer File cards.
  // Rows saved with their drawn record only (no File) need no placing, and the list keeps their picker.
  const drawnOnly = (recordIdx, id) => ({ id, svg_id: `svg-${id}`, record_idx: recordIdx, type: 'CDS', start: 0, end: 30, strand: '+' });
  assert.deepEqual(listedBySavedRecord({ extractedFeatures: [drawnOnly(0, 'a'), drawnOnly(1, 'b')],
    featureRecordIds: ['File 1: R0', 'File 2: R0'] }), [['a'], ['b']]);
  // Such rows keep a list that is not in the form the placement reads, as they did before it.
  assert.deepEqual(listedBySavedRecord({ extractedFeatures: [drawnOnly(0, 'a'), drawnOnly(1, 'b')],
    featureRecordIds: ['R0', 'R1'] }), [['a'], ['b']]);
});

test('saved Linear rows are placed by each File\'s record count in the record list, not by the Files Load keeps', () => {
  // Rows saved with their File and record within it are placed by the list's own record count of each File.
  assert.deepEqual(listedBySavedRecord({ extractedFeatures: [savedRow(0, 0, 'a'), savedRow(1, 1, 'b')],
    featureRecordIds: ['File 1: R0', 'File 2: X0', 'File 2: X1'] }), [['file0_a'], [], ['file1_b']]);
});

test('saved Linear rows are placed by the record list whose record ids hold a colon or a File number', () => {
  // Only the leading `File <n>: ` of an entry is read; the record id after it is not.
  const featureState = { extractedFeatures: [savedRow(0, 0, 'a'), savedRow(1, 1, 'b')],
    featureRecordIds: ['File 1: File 2: R0', 'File 2: chr:1', 'File 2: File 1: R0'] };
  assert.deepEqual(listedBySavedRecord(featureState), [['file0_a'], [], ['file1_b']]);
  const placed = withSavedDrawnRecordIndexes(featureState, 'linear');
  assert.deepEqual(placed.extractedFeatures.map((row) => [row.fileIdx, row.record_idx]), [[0, 0], [2, 2]]);
});

test('saved Linear rows of an inconsistent Session are all listed under no record picker', () => {
  const rows = [savedRow(0, 0, 'a'), savedRow(1, 0, 'b')];
  // A row names a record its File did not draw (File 2 drew one record, none in File 1's list for R1 of File 2).
  assert.deepEqual(listedBySavedRecord({ extractedFeatures: [...rows, savedRow(1, 1, 'c')], featureRecordIds: ['File 1: R0', 'File 2: R0'] }),
    [['file0_a', 'file1_b', 'file1_c']]);
  // A row names a File the record list does not hold, or an entry is not in the form its writer wrote.
  assert.deepEqual(listedBySavedRecord({ extractedFeatures: rows, featureRecordIds: ['File 1: R0', 'File 3: R0'] }), [['file0_a', 'file1_b']]);
  assert.deepEqual(listedBySavedRecord({ extractedFeatures: rows, featureRecordIds: ['R0', 'R1'] }), [['file0_a', 'file1_b']]);
});

// A record drawn in two windows draws two units, each its own drawn record: the picker names each by its window, as
// the record panels number a record's windows, and lists that window's rows.
test('the Linear record picker names each window of a record drawn in two windows apart', async () => {
  const shownBefore = state.activeDrawingId.value;
  const generatedBefore = state.generatedDrawingId.value;
  const drawing = state.drawingOf('linear');
  const cardsBefore = [...drawing.linearSeqs];
  state.activeDrawingId.value = drawing.id;
  state.generatedDrawingId.value = drawing.id;
  drawing.linearSeqs.splice(0, drawing.linearSeqs.length, ...cards);
  const windowed = (recordKey, id, unit) => ({ ...renderedRow(recordKey, id), recordIndex: unit });
  const catalog = { schema: 5, items: [{
    resultIndex: 0, resultName: 'result-0.svg',
    recordKeys: ['c1~w1', 'c1~w2', 'c2'], windowOf: { 'c1~w1': 'c1', 'c1~w2': 'c1' },
    biologicalFeatures: [catalogRow('c1', 'NC_000001', 'a', 0), catalogRow('c1', 'NC_000001', 'b', 5000), catalogRow('c2', 'NC_000003', 'c', 0)],
    features: [windowed('c1', 'a', 0), windowed('c1', 'b', 1), renderedRow('c2', 'c')],
    orthogroups: [], annotations: [], comparisonMatches: []
  }] };
  const { featureRecordIds } = (await import('../../gbdraw/web/js/services/feature-catalog.js'))
    .admitFeatureCatalog(catalog, [{ name: 'result-0.svg' }], { mode: 'linear' }).featureState;
  state.featureCatalog.value = catalog;
  state.featureRecordIds.value = featureRecordIds;
  state.selectedResultIndex.value = 0;
  state.results.value = [{ name: 'result-0.svg', content: '<svg />' }];
  try {
    assert.deepEqual(state.featureRecordLabels.value, [
      'Vibrio parahaemolyticus · Window 1', 'Vibrio parahaemolyticus · Window 2', 'phage.gb'
    ]);
    const listed = featureRecordIds.map((_, index) => {
      state.selectedFeatureRecordIdx.value = index;
      return state.filteredFeatures.value.map((row) => row.svg_id);
    });
    assert.deepEqual(listed, [['svg-a'], ['svg-b'], ['svg-c']]);
  } finally {
    state.selectedFeatureRecordIdx.value = 0;
    state.results.value = [];
    state.featureCatalog.value = null;
    state.featureRecordIds.value = [];
    drawing.linearSeqs.splice(0, drawing.linearSeqs.length, ...cardsBefore);
    state.generatedDrawingId.value = generatedBefore;
    state.activeDrawingId.value = shownBefore;
  }
});

// The Worker reads a feature extraction's inputs from the Blobs the page sends, where they lie: a File's Blob is its
// copy file (PD-OI-121), so the request holds the copies of its GFF3 and FASTA until it ends, also when the input
// store lets the Files go meanwhile.
test('a feature extraction holds the copies of its inputs until the Worker answers', async () => {
  const cache = await import('../../gbdraw/web/js/services/file-content-cache.js');
  const { readFeatureExtractionData } = await import('../../gbdraw/web/js/services/feature-metadata-extraction.js');
  /** @type {{ name: string, deleted: boolean }[]} */
  const copies = [];
  cache.useInputCopyStore({
    openWriter: async () => {
      /** @type {Uint8Array[]} */
      const pieces = [];
      return {
        write: async (buffer) => { pieces.push(new Uint8Array(buffer.slice(0))); return buffer; },
        finish: async () => {
          const copy = { name: `copy-${copies.length + 1}`, file: new File(pieces, 'copy.bin'), deleted: false };
          copies.push(copy);
          return {
            read: async () => new Uint8Array(await copy.file.arrayBuffer()),
            blob: async () => copy.file,
            release: () => { copy.deleted = true; }
          };
        },
        abort: () => {}
      };
    }
  });
  try {
    const gff = new File(['##gff-version 3\n'], 'held.gff3');
    const fasta = new File(['>held\nACGT\n'], 'held.fasta');
    for (const file of [gff, fasta]) {
      cache.keepFileCopy(file);
      await cache.readFileContentFacts(file);
      assert.equal(await cache.keepsInputCopy(file), true, 'the first read wrote the copy');
    }
    assert.equal(copies.length, 2);
    /** @type {boolean[]} */
    let deletedWhileRunning = [];
    await readFeatureExtractionData({
      path: '/inputs/held.gff3', file: gff, format: 'gff', fastaPath: '/inputs/held.fasta', fastaFile: fasta,
      runFeatureExtractionImpl: async ({ files }) => {
        assert.deepEqual(files.map(({ blob }) => blob), copies.map(({ file }) => file), 'the copy files are sent');
        // The user removes both files while the Worker reads them.
        cache.releaseFileCopy(gff);
        cache.releaseFileCopy(fasta);
        await new Promise((resolve) => setTimeout(resolve, 0));
        deletedWhileRunning = copies.map(({ deleted }) => deleted);
        return { features: [], record_ids: [] };
      }
    });
    assert.deepEqual(deletedWhileRunning, [false, false], 'no copy the Worker reads is deleted while it reads');
    await new Promise((resolve) => setTimeout(resolve, 0));
    assert.deepEqual(copies.map(({ deleted }) => deleted), [true, true], 'the copies go once the request ends');
  } finally {
    cache.useInputCopyStore(null);
  }
});
