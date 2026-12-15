import assert from 'node:assert/strict';
import test from 'node:test';
import { loadPageVue } from './helpers/vue-runtime.mjs';

// OV-4490: the Similarity group drawer names a member's record as the Features list names it, without a window (a
// member lies in its record, not in one window). A member's record index is its record's drawn record index (the
// catalog admission's index space), not a position in the request's records: a record drawn in two windows, the
// records of one File split into cards, and a card turned OFF all draw more or fewer records than the request lists.
globalThis.window ??= { Vue: loadPageVue(), setTimeout, clearTimeout };
const { state } = await import('../../gbdraw/web/js/state.js');
const { admitFeatureCatalog } = await import('../../gbdraw/web/js/services/feature-catalog.js');
const { createOrthogroupEditor } = await import('../../gbdraw/web/js/app/orthogroups.js');
await (await import('./helpers/drawing-state.mjs')).addStartLinearDrawing();

const anchorProfile = { precision: 'exact', operator: 'single', partOrder: 'biological', strand: '+' };
/** One drawn record: its record key, its ID, its units (one, or one per window), and its one feature. */
const catalogOf = (records) => {
  const units = records.flatMap(({ recordKey, windows = 0 }) => (windows
    ? Array.from({ length: windows }, (_, window) => [`${recordKey}#${window + 1}`, recordKey]) : [[recordKey, null]]));
  return { schema: 5, items: [{
    resultIndex: 0,
    resultName: 'result-0.svg',
    recordKeys: units.map(([unit]) => unit),
    windowOf: Object.fromEntries(units.filter(([, of]) => of !== null)),
    biologicalFeatures: records.map(({ recordKey, recordId, feature }, index) => ({
      recordKey, biologicalFeatureId: feature, record_id: recordId, type: 'CDS', start: index * 100, end: index * 100 + 30,
      strand: 1, anchorProfile, qualifiers: { locus_tag: [feature] }
    })),
    features: records.map(({ recordKey, feature, windows = 0 }) => ({
      svgId: `svg-${feature}`, recordKey, biologicalFeatureId: feature, fillColor: '#000000',
      drawnSelector: { hash: `svg-${feature}`, location: null, recordLocation: null },
      ...(windows ? { recordIndex: units.findIndex(([, of]) => of === recordKey) } : {})
    })),
    orthogroups: [{ id: 'og_1', members: records.map(({ recordKey, feature }) => ({ recordKey, biologicalFeatureId: feature })) }],
    annotations: [],
    comparisonMatches: []
  }] };
};

/**
 * Admits `catalog` as the Result of the shown Linear drawing of `cards`, whose request lists `requestRecords`, and
 * returns the record name of each record the drawer lists, with the names the Features list gives.
 */
const drawerNames = (cards, catalog, requestRecords) => {
  const shownBefore = state.activeDrawingId.value;
  const generatedBefore = state.generatedDrawingId.value;
  const drawing = state.drawingOf('linear');
  const cardsBefore = [...drawing.linearSeqs];
  state.activeDrawingId.value = drawing.id;
  state.generatedDrawingId.value = drawing.id;
  drawing.linearSeqs.splice(0, drawing.linearSeqs.length, ...cards);
  const { featureState } = admitFeatureCatalog(catalog, [{ name: 'result-0.svg' }], { mode: 'linear' });
  state.featureCatalog.value = catalog;
  state.featureRecordIds.value = featureState.featureRecordIds;
  state.selectedResultIndex.value = 0;
  state.results.value = [{ name: 'result-0.svg', content: '<svg />' }];
  state.orthogroups.value = featureState.orthogroups;
  try {
    const editor = createOrthogroupEditor({ state, getCommittedRequest: () => ({ records: requestRecords }) });
    const drawer = editor.groupOrthogroupMembersByRecord(editor.getEnrichedOrthogroupMembers('og_1'));
    return { drawer: drawer.map(({ recordLabel }) => recordLabel), list: [...state.featureRecordLabels.value] };
  } finally {
    state.orthogroups.value = [];
    state.results.value = [];
    state.featureCatalog.value = null;
    state.featureRecordIds.value = [];
    drawing.linearSeqs.splice(0, drawing.linearSeqs.length, ...cardsBefore);
    state.generatedDrawingId.value = generatedBefore;
    state.activeDrawingId.value = shownBefore;
  }
};

const vibrio = { uid: 'c1', gb: { name: 'vibrio.gb' }, definition: '<i>Vibrio parahaemolyticus</i>', region_record_id: 'NC_000001' };
const phage = { uid: 'c2', gb: { name: 'phage.gb' }, definition: '', region_record_id: 'NC_000003' };

test('a record drawn in two windows and the record after it keep their names in the Similarity group drawer', () => {
  const { drawer, list } = drawerNames([vibrio, phage], catalogOf([
    { recordKey: 'c1', recordId: 'NC_000001', feature: 'a', windows: 2 },
    { recordKey: 'c2', recordId: 'NC_000003', feature: 'c' }
  ]), [{ recordKey: 'c1' }, { recordKey: 'c2' }]);
  // The drawer lists the record once, under its name; the record after it is named, not "Record 3".
  assert.deepEqual(drawer, ['Vibrio parahaemolyticus', 'NC_000003']);
  // The Features list names each window of the record apart, with the same record name.
  assert.deepEqual(list, ['Vibrio parahaemolyticus · Window 1', 'Vibrio parahaemolyticus · Window 2', 'NC_000003']);
});

test('the records of one File split into cards keep their names in the Similarity group drawer', () => {
  const { drawer, list } = drawerNames([{ ...vibrio, region_record_id: '' }, phage], catalogOf([
    { recordKey: 'c1:1', recordId: 'NC_000001', feature: 'a' },
    { recordKey: 'c1:2', recordId: 'NC_000002', feature: 'b' },
    { recordKey: 'c2', recordId: 'NC_000003', feature: 'c' }
  ]), [{ recordKey: 'c1:1' }, { recordKey: 'c1:2' }, { recordKey: 'c2' }]);
  assert.deepEqual(drawer, ['Vibrio parahaemolyticus · NC_000001', 'Vibrio parahaemolyticus · NC_000002', 'NC_000003']);
  assert.deepEqual(drawer, list);
});

test('a card turned OFF before a record drawn in windows shifts no name in the Similarity group drawer', () => {
  const off = { uid: 'c0', gb: { name: 'off.gb' }, definition: 'Turned off', region_record_id: 'NC_000009' };
  const { drawer, list } = drawerNames([off, vibrio, phage], catalogOf([
    { recordKey: 'c1', recordId: 'NC_000001', feature: 'a', windows: 2 },
    { recordKey: 'c2', recordId: 'NC_000003', feature: 'c' }
  ]), [{ recordKey: 'c1' }, { recordKey: 'c2' }]);
  assert.deepEqual(drawer, ['Vibrio parahaemolyticus', 'NC_000003']);
  assert.deepEqual(list, ['Vibrio parahaemolyticus · Window 1', 'Vibrio parahaemolyticus · Window 2', 'NC_000003']);
});
