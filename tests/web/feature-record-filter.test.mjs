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
