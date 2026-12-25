import assert from 'node:assert/strict';
import { modeDrawing } from './helpers/drawing-state.mjs';

globalThis.window = { Vue: {
  ref: value => ({ value }), reactive: value => value,
  computed: getter => ({ get value() { return getter(); } }), nextTick: async () => {}
} };
const { state } = await import('../../gbdraw/web/js/state.js');
await (await import('./helpers/drawing-state.mjs')).addStartLinearDrawing();
const { buildConfigData, applyCapturedConfigData, installShownDrawing } = await import('../../gbdraw/web/js/services/config.js');
const { createHistoryManager, createHistoryRouter } = await import('../../gbdraw/web/js/services/history.js');
// One History per drawing, as the app has (PD-OI-090): the router walks the shown drawing's.
const routerOver = (snapshotService, options = {}) => createHistoryRouter({
  drawingIds: ['circular', 'linear'],
  activeDrawingId: () => state.activeDrawingId.value,
  managerOptions: (drawingId) => ({ ...snapshotService.drawingHistory(drawingId), ...options }),
  sessionHistory: snapshotService.sessionHistory()
});
const { createInputFileStore } = await import('../../gbdraw/web/js/services/history-files.js');
const { createHistorySnapshotService } = await import('../../gbdraw/web/js/services/history-snapshot.js');
const snapshots = createHistorySnapshotService({
  state, registerFile: createInputFileStore().registerFile, currentResults: () => state.results.value, buildConfigData, applyConfigData: applyCapturedConfigData
});
const history = routerOver(snapshots, {
  buildCheckpoint: () => assert.fail('Form edits must use intent History'),
  applyCheckpoint: () => assert.fail('Form edits must use intent History')
});

for (const [domain, key, first, second] of [
  ['form', 'circular_region_start', 1000, 2000],
  ['form', 'circular_region_end', 500, 1500],
  ['adv', 'window_size', 100, 200],
  ['adv', 'block_stroke_color', '#123456', '#abcdef']
]) {
  state.activeDrawing()[domain][key] = null;
  await history.initializeIntentBaseline();
  await history.runUndoable('Set explicit value', () => { state.activeDrawing()[domain][key] = first; });
  await history.runUndoable('Change explicit value', () => { state.activeDrawing()[domain][key] = second; });
  await history.undo();
  assert.equal(state.activeDrawing()[domain][key], first, `${domain}.${key}: explicit to explicit`);
  await history.undo();
  assert.equal(state.activeDrawing()[domain][key], null, `${domain}.${key}: explicit to Auto`);
  await history.redo();
  assert.equal(state.activeDrawing()[domain][key], first, `${domain}.${key}: Redo explicit value`);
}

// The LOSATP Pairwise match extent is written only for hsp (issue #2166): a cds drawing's settings leave it out,
// and an Undo to cds reads the omission as cds, never as the drawing's hsp.
{
  const blastp = () => state.activeDrawing().losat.blastp;
  assert.equal(blastp().matchExtent, 'cds');
  assert.equal(Object.hasOwn(buildConfigData(state.activeDrawing()).losat.blastp, 'matchExtent'), false);
  await history.initializeIntentBaseline();
  await history.runUndoable('Set match extent', () => { blastp().matchExtent = 'hsp'; });
  assert.equal(buildConfigData(state.activeDrawing()).losat.blastp.matchExtent, 'hsp');
  await history.undo();
  assert.equal(blastp().matchExtent, 'cds', 'Undo returns the omitted default');
  await history.redo();
  assert.equal(blastp().matchExtent, 'hsp', 'Redo returns hsp');
  await history.undo();
}

// OV-3351: an emptied number field holds null (`v-blank-null`). Undo of the
// emptying restores the number, and Redo empties the field again, whether the
// field's default is Auto (null) or a number, in every settings container.
for (const [domain, key, value] of [
  ['adv', 'legend_font_size', 21],
  ['adv', 'legend_box_size', 14],
  ['adv', 'plot_title_font_size', 30],
  ['adv', 'gc_content_tick_interval', 50],
  ['form', 'circular_region_start', 1000],
  ['circularConservation', 'ring_width', 12]
]) {
  const container = () => state.activeDrawing()[domain];
  const original = container()[key];
  await history.initializeIntentBaseline();
  await history.runUndoable('Set value', () => { container()[key] = value; });
  await history.runUndoable('Empty the field', () => { container()[key] = null; });
  await history.undo();
  assert.equal(container()[key], value, `${domain}.${key}: Undo of the emptying`);
  await history.redo();
  assert.equal(container()[key], null, `${domain}.${key}: Redo of the emptying`);
  await history.undo();
  await history.undo();
  assert.equal(container()[key], original, `${domain}.${key}: Undo of the value`);
}

// OV-3462: a cleared Depth series tick is null (Auto), and History gives it
// back as null, not as the drawing's tick; a tick the series never set stays
// absent (it takes the drawing's tick).
{
  const adv = () => state.activeDrawing().adv;
  const original = { tick: adv().depth_large_tick_interval, tracks: structuredClone(adv().depth_tracks) };
  adv().depth_large_tick_interval = 5000;
  adv().depth_tracks = [{ label: '', color: '#4A90E2', height: null, large_tick_interval: null }];
  await history.initializeIntentBaseline();
  await history.runUndoable('Set the series tick', () => { adv().depth_tracks[0].large_tick_interval = 200; });
  await history.undo();
  assert.equal(adv().depth_tracks[0].large_tick_interval, null, 'Undo gives back the cleared tick');
  assert.equal(Object.hasOwn(adv().depth_tracks[0], 'small_tick_interval'), false, 'a tick never set stays absent');
  await history.redo();
  assert.equal(adv().depth_tracks[0].large_tick_interval, 200);
  adv().depth_large_tick_interval = original.tick;
  adv().depth_tracks = original.tracks;
}

// R11, TK-12: a Width the row shows as invalid is a draft the app wrote, so
// Undo and Redo install it as captured; only Load reads a file's stack.
{
  const drawing = modeDrawing(state, 'circular');
  const slot = () => drawing.adv.circular_track_slots.find(({ id }) => id === 'gc_content');
  const original = structuredClone(slot().width ?? null);
  await history.initializeIntentBaseline();
  await history.runUndoable('Width draft', () => { slot().width = { value: 'bad', unit: 'px' }; });
  await history.runUndoable('Width unit', () => { slot().width = { value: 'bad', unit: 'factor' }; });
  await history.undo();
  assert.deepEqual(slot().width, { value: 'bad', unit: 'px' }, 'Undo keeps the invalid draft and its unit');
  await history.redo();
  assert.deepEqual(slot().width, { value: 'bad', unit: 'factor' }, 'Redo keeps the invalid draft');
  await history.undo();
  await history.undo();
  assert.deepEqual(slot().width ?? null, original);
}

// Record selection: a toggle is one intent step, and Undo and Redo restore
// the OFF records of the drawing it was made in.
{
  const drawing = state.activeDrawing();
  drawing.recordsOff.splice(0);
  await history.initializeIntentBaseline();
  await history.runUndoable('Turn a record OFF', () => { drawing.recordsOff.push('#2'); });
  await history.runUndoable('Turn another record OFF', () => { drawing.recordsOff.push('#3'); });
  await history.undo();
  assert.deepEqual([...drawing.recordsOff], ['#2']);
  await history.undo();
  assert.deepEqual([...drawing.recordsOff], []);
  await history.redo();
  assert.deepEqual([...drawing.recordsOff], ['#2']);
  drawing.recordsOff.splice(0);
}

// Delete settings (record selection D-08) is one step: Undo restores the
// card settings and every edit of the record it deleted.
{
  const config = await import('../../gbdraw/web/js/services/config.js');
  const { RECORD_SETTINGS_DEFAULTS, removeRecordEdits } = await import('../../gbdraw/web/js/services/record-draw-selection.js');
  const { removeAnnotations } = await import('../../gbdraw/web/js/services/drawing/annotation-sets.js');
  const editorSnapshots = createHistorySnapshotService({
    state, registerFile: createInputFileStore().registerFile, currentResults: () => state.results.value, buildConfigData, applyConfigData: applyCapturedConfigData,
    buildFeatureStateData: config.buildFeatureStateData, applyFeatureStateData: config.applyFeatureStateData,
    buildEditorStateData: config.buildEditorStateData, applyEditorStateData: config.applyEditorStateData
  });
  const editorHistory = routerOver(editorSnapshots, {
    buildCheckpoint: () => assert.fail('Delete settings must use intent History'),
    applyCheckpoint: () => assert.fail('Delete settings must use intent History')
  });
  // The record settings are the Linear drawing's: its History records them.
  installShownDrawing('linear');
  const drawing = modeDrawing(state, 'linear');
  const card = modeDrawing(state, 'linear').linearSeqs[0];
  const uid = card.uid;
  card.definition = 'Kept organism';
  card.losat_gencode = 11;
  drawing.recordsOff.splice(0, Infinity, uid);
  const key = JSON.stringify([uid, 'cds-1']);
  drawing.featureOverrides[key] = {
    recordKey: uid, biologicalFeatureId: 'cds-1', featureVisibility: 'off', labelVisibility: null, labelText: null, labelSourceText: null
  };
  drawing.annotationSets.splice(0, Infinity, { id: 'set', label: 'Set', annotations: [
    { id: 'feature_1', target: { kind: 'featureIdentity', recordKey: uid, biologicalFeatureId: 'cds-1' },
      label: '', mark: 'highlight', lane: null, style: null, legendLabel: null, metadata: {} }
  ] });
  await editorHistory.initializeIntentBaseline();
  await editorHistory.runUndoable('Delete record settings', () => {
    removeRecordEdits([{ key: uid, requestKeys: [uid], ownsExpansions: true, bindingKeys: [], displaySource: uid, displaySelector: null }],
      { featureEdits: drawing.slices.featureEdits, annotationSets: drawing.annotationSets, annotationBindingField: 'binding',
        removeAnnotation: (annotation) => removeAnnotations(drawing.slices.annotationSets, [annotation]) });
    Object.assign(card, RECORD_SETTINGS_DEFAULTS);
  });
  assert.equal(card.definition, '');
  assert.equal(drawing.featureOverrides[key], undefined);
  assert.equal(drawing.annotationSets[0].annotations.length, 0);
  await editorHistory.undo();
  const restored = modeDrawing(state, 'linear').linearSeqs.find((sequence) => sequence.uid === uid);
  assert.equal(restored.definition, 'Kept organism');
  assert.equal(restored.losat_gencode, 11);
  assert.equal(drawing.featureOverrides[key]?.featureVisibility, 'off');
  assert.deepEqual(drawing.annotationSets[0].annotations.map((item) => item.id), ['feature_1']);
  assert.deepEqual([...drawing.recordsOff], [uid]);
  drawing.recordsOff.splice(0);
  drawing.annotationSets.splice(0);
  delete drawing.featureOverrides[key];
  installShownDrawing('circular');
}

applyCapturedConfigData(state.activeDrawing(), { form: JSON.parse('{"unknown":1,"__proto__":{"polluted":true}}') });
assert.equal(Object.hasOwn(state.activeDrawing().form, 'unknown'), false);
assert.equal({}.polluted, undefined);

state.similarityAlignmentPlan.value = {
  schema: 1,
  mode: 'position',
  groupId: 'og-history',
  reference: {
    recordKey: 'record-a', biologicalFeatureId: 'feature-a',
    sourceFeatureIndex: 0, stableFeatureSvgId: 'feature-a'
  },
  records: []
};
// The alignment is the Linear drawing's: its History records it.
installShownDrawing('linear');
state.linearRecordTranslations.value = [{ recordKey: 'record-a', x: 12, y: -3 }];
await history.initializeIntentBaseline();
await history.runUndoable('Clear alignment', () => {
  state.similarityAlignmentPlan.value = null;
  state.linearRecordTranslations.value = [{ recordKey: 'record-a', x: 21, y: 4 }];
});
await history.undo();
assert.equal(state.similarityAlignmentPlan.value.groupId, 'og-history');
assert.deepEqual(state.linearRecordTranslations.value, [
  { recordKey: 'record-a', x: 12, y: -3 }
]);
await history.redo();
assert.equal(state.similarityAlignmentPlan.value, null);
assert.deepEqual(state.linearRecordTranslations.value, [
  { recordKey: 'record-a', x: 21, y: 4 }
]);
// OV-383: Undo and Redo of a Linear setting keep the active alignment. The
// config a History step restores carries no alignment, so restoring it must
// not clear the plan or the record translations.
installShownDrawing('linear');
const keptPlan = { schema: 1, mode: 'position', groupId: 'og-ov383',
  reference: { recordKey: 'record-a', biologicalFeatureId: 'feature-a', sourceFeatureIndex: 0, stableFeatureSvgId: 'feature-a' },
  records: [] };
const keptTranslations = [{ recordKey: 'record-a', x: 12, y: -3 }];
state.similarityAlignmentPlan.value = keptPlan;
state.linearRecordTranslations.value = keptTranslations;
const shaftBefore = modeDrawing(state, 'linear').adv.arrow_shaft_width_ratio;
await history.initializeIntentBaseline();
await history.runUndoable('Arrow shaft', () => { modeDrawing(state, 'linear').adv.arrow_shaft_width_ratio = 0.6; });
await history.undo();
assert.equal(modeDrawing(state, 'linear').adv.arrow_shaft_width_ratio, shaftBefore);
assert.equal(state.similarityAlignmentPlan.value?.groupId, 'og-ov383', 'Undo keeps the alignment plan');
assert.deepEqual(state.linearRecordTranslations.value, keptTranslations, 'Undo keeps the record translations');
await history.redo();
assert.equal(modeDrawing(state, 'linear').adv.arrow_shaft_width_ratio, 0.6);
assert.equal(state.similarityAlignmentPlan.value?.groupId, 'og-ov383', 'Redo keeps the alignment plan');
assert.deepEqual(state.linearRecordTranslations.value, keptTranslations, 'Redo keeps the record translations');
console.log('History restores nullable config values and preserves key guards.');

// SE-01, N-19, N-20: History checkpoints and the Session rollback hold the
// admitted feature catalog by reference; state admits no other catalog.
// OV-3285: a checkpoint restore installs the catalog's own features, as
// Generate and Load do, so the rule matches recorded on them reach the
// features each Result draws.
{
  const { FEATURE_CATALOG_SCHEMA, admitFeatureCatalog, featureStateFromCatalog } = await import('../../gbdraw/web/js/services/feature-catalog.js');
  const {
    buildEditorStateData, applyEditorStateData, buildFeatureStateData, applyFeatureStateData,
    buildOrthogroupStateData, applyOrthogroupStateData
  } = await import('../../gbdraw/web/js/services/config.js');
  const marker = 'se01-catalog-payload';
  const catalog = admitFeatureCatalog({
    schema: FEATURE_CATALOG_SCHEMA,
    items: [{
      resultIndex: 0, resultName: 'diagram.svg', recordKeys: ['record-a'],
      features: [{
        svgId: 'f0001', recordKey: 'record-a', biologicalFeatureId: 'feature-a', fillColor: '#abcdef',
        drawnSelector: { hash: 'stable-a', location: '1..6', recordLocation: 'record-a:1..6:+' }
      }],
      biologicalFeatures: [{
        recordKey: 'record-a', biologicalFeatureId: 'feature-a', stableFeatureId: 'stable-a', record_idx: 0,
        sourceFeatureIndex: 0, record_id: 'record-a', type: 'CDS', start: 1, end: 6, strand: 1,
        anchorProfile: { precision: 'exact', operator: 'single', partOrder: 'biological', strand: '+' },
        qualifiers: { note: [marker] }
      }],
      orthogroups: [], annotations: [], comparisonMatches: []
    }]
  }, [{ name: 'diagram.svg', content: '<svg />' }], { adopt: true, mode: 'circular' }).catalog;
  installShownDrawing('circular');
  state.results.value = [{ name: 'diagram.svg', content: '<svg />' }];
  state.featureCatalog.value = catalog;
  const generated = featureStateFromCatalog(catalog, { mode: 'circular' });
  state.extractedFeatures.value = generated.extractedFeatures;
  state.biologicalFeatures.value = generated.biologicalFeatures;
  state.featureRecordIds.value = generated.featureRecordIds;
  const liveCatalog = () => window.Vue.toRaw?.(state.featureCatalog.value) ?? state.featureCatalog.value;
  assert.strictEqual(liveCatalog(), catalog);

  const artifactSnapshots = createHistorySnapshotService({
    state, registerFile: createInputFileStore().registerFile, currentResults: () => state.results.value, buildConfigData, applyConfigData: applyCapturedConfigData,
    buildEditorStateData, applyEditorStateData, buildFeatureStateData, applyFeatureStateData,
    buildOrthogroupStateData, applyOrthogroupStateData
  });
  const artifactHistory = createHistoryManager({
    ...artifactSnapshots.drawingHistory(state.activeDrawing().id),
    signatureFor: artifactSnapshots.snapshotSignature
  });
  await artifactHistory.captureBaseline();
  assert.equal(JSON.stringify(artifactHistory.getCurrentCheckpoint()).includes(marker), false);
  await artifactHistory.runUndoableCheckpoint('Change legend', () => {
    state.activeDrawing().legendEntries.value = [{ caption: 'SE-01', color: '#123456' }];
  });
  for (const direction of ['undo', 'redo', 'undo']) {
    await artifactHistory[direction]();
    assert.strictEqual(liveCatalog(), catalog, `${direction} keeps the admitted catalog object`);
    assert.equal(featureStateFromCatalog(liveCatalog(), { mode: 'circular' }).extractedFeatures.length, 1);
    for (const field of ['extractedFeatures', 'biologicalFeatures']) {
      assert.equal(state[field].value.length, generated[field].length);
      state[field].value.forEach((feature, index) => assert.strictEqual(
        feature, generated[field][index], `${direction} installs the catalog's own ${field}, not copies`
      ));
    }
  }

  applyEditorStateData(state.activeDrawing(), buildEditorStateData(state.activeDrawing()));
  assert.strictEqual(liveCatalog(), catalog, 'Session rollback restores the admitted catalog');
  applyEditorStateData(state.activeDrawing(), { ...buildEditorStateData(state.activeDrawing()), featureCatalog: structuredClone(catalog) });
  assert.equal(state.featureCatalog.value, null, 'an unadmitted catalog never enters state');
  state.featureCatalog.value = null;
  state.extractedFeatures.value = [];
  state.biologicalFeatures.value = [];
  state.featureRecordIds.value = [];
  state.results.value = [];
  state.activeDrawing().legendEntries.value = [];
  console.log('History and Session rollback keep the admitted feature catalog by reference.');
}

// OV-3282: a restore installs the generated Legend inventory by the rule of a
// Result set: a step taken while no Result was shown restores no inventory,
// whatever it captured, and its colors as captured.
{
  const { buildEditorStateData, applyEditorStateData } = await import('../../gbdraw/web/js/services/config.js');
  installShownDrawing('circular');
  state.results.value = [];
  state.originalLegendOrder.value = ['CDS', 'repeat_region'];
  state.originalLegendColors.value = { CDS: '#112233' };
  const inventorySnapshots = createHistorySnapshotService({
    state, registerFile: createInputFileStore().registerFile, currentResults: () => state.results.value, buildConfigData, applyConfigData: applyCapturedConfigData,
    buildEditorStateData, applyEditorStateData
  });
  const inventoryHistory = createHistoryManager({
    ...inventorySnapshots.drawingHistory(state.activeDrawing().id),
    signatureFor: inventorySnapshots.snapshotSignature
  });
  await inventoryHistory.captureBaseline();
  await inventoryHistory.runUndoableCheckpoint('Change legend', () => {
    state.activeDrawing().legendEntries.value = [{ caption: 'OV-3282', color: '#123456' }];
  });
  await inventoryHistory.undo();
  assert.deepEqual(state.originalLegendOrder.value, [], 'a step without a Result restores no inventory');
  assert.deepEqual(state.originalLegendColors.value, { CDS: '#112233' }, 'the restore installs the captured colors');

  state.results.value = [{ name: 'diagram.svg', content: '<svg />' }];
  const captured = buildEditorStateData(state.activeDrawing());
  applyEditorStateData(state.activeDrawing(), { ...captured, legend: { ...captured.legend, originalOrder: ['CDS'], originalColors: {} } });
  assert.deepEqual(state.originalLegendOrder.value, ['CDS'], 'a restore with a Result installs its inventory');
  state.results.value = [];
  state.originalLegendOrder.value = [];
  state.originalLegendColors.value = {};
  state.activeDrawing().legendEntries.value = [];
  console.log('A restore installs no Legend inventory for a step without a Result.');
}

// F-1 (G-H, R11): an Undo or Redo installs the captured state exactly. Unset
// slot sides, the Features lane direction, both axis indexes, and the Circular
// multi-record layout stay unset, and the Result's named stroke color stays
// named, so the next Generate and Session Save see the same state as before.
{
  const {
    buildEditorStateData, applyEditorStateData, buildUiStateData, applyUiStateData
  } = await import('../../gbdraw/web/js/services/config.js');
  installShownDrawing('circular');
  state.activeDrawing().adv.circular_track_slots.forEach((slot) => {
    slot.side = null;
    delete slot.params.lane_direction;
  });
  state.activeDrawing().adv.circular_track_slots_axis_index = null;
  state.activeDrawing().adv.linear_track_slots_axis_index = null;
  Object.assign(state.activeDrawing().layoutPreferences.circular.multi, { legend: null, plotTitlePosition: null });
  state.originalSvgStroke.value = { color: 'gray', width: 1 };
  const unsetValues = () => ({
    sides: state.activeDrawing().adv.circular_track_slots.map((slot) => slot.side),
    laneDirection: state.activeDrawing().adv.circular_track_slots.map((slot) => slot.params.lane_direction ?? '<unset>'),
    circularAxis: state.activeDrawing().adv.circular_track_slots_axis_index,
    linearAxis: state.activeDrawing().adv.linear_track_slots_axis_index,
    multiLayout: { ...state.activeDrawing().layoutPreferences.circular.multi },
    originalSvgStroke: { ...state.originalSvgStroke.value }
  });
  const unset = unsetValues();
  assert.deepEqual(unset, {
    sides: [null, null, null, null],
    laneDirection: ['<unset>', '<unset>', '<unset>', '<unset>'],
    circularAxis: null,
    linearAxis: null,
    multiLayout: { legend: null, plotTitlePosition: null },
    originalSvgStroke: { color: 'gray', width: 1 }
  });
  const settings = () => JSON.stringify({
    config: buildConfigData(state.activeDrawing()), layoutPreferences: buildUiStateData(state.activeDrawing()).layoutPreferences
  });
  const restoreSnapshots = createHistorySnapshotService({
    state, registerFile: createInputFileStore().registerFile, currentResults: () => state.results.value, buildConfigData, applyConfigData: applyCapturedConfigData,
    buildUiStateData, applyUiStateData, buildEditorStateData, applyEditorStateData
  });
  const restoreHistory = createHistoryManager({
    ...restoreSnapshots.drawingHistory(state.activeDrawing().id),
    signatureFor: restoreSnapshots.snapshotSignature
  });
  await restoreHistory.captureBaseline();
  await restoreHistory.initializeIntentBaseline();
  // A `ui` step (the canvas padding) and a config step: Undo and Redo of the
  // first go through the UI restore (`applyUiStateData`).
  const padding = state.activeDrawing().canvasPadding.right;
  await restoreHistory.runUndoable('Canvas padding', () => { state.activeDrawing().canvasPadding.right = padding + 50; });
  await restoreHistory.runUndoable('Label Mode', () => { state.activeDrawing().form.labels_mode = 'both'; });
  const edited = settings();
  let position = 2;
  for (const direction of ['undo', 'redo', 'undo', 'undo', 'redo', 'redo']) {
    await restoreHistory[direction]();
    position += direction === 'undo' ? -1 : 1;
    assert.equal(state.activeDrawing().canvasPadding.right, position > 0 ? padding + 50 : padding, `intent ${direction} restores the padding`);
    assert.deepEqual(unsetValues(), unset, `intent ${direction} keeps unset values unset`);
  }
  assert.equal(settings(), edited, 'Undo and Redo return to the edited settings');

  await restoreHistory.runUndoableCheckpoint('Change legend', () => {
    state.activeDrawing().legendEntries.value = [{ caption: 'F-1', color: '#123456' }];
  });
  const checkpointed = settings();
  for (const direction of ['undo', 'redo']) {
    await restoreHistory[direction]();
    assert.deepEqual(unsetValues(), unset, `checkpoint ${direction} keeps unset values unset`);
  }
  assert.equal(settings(), checkpointed, 'checkpoint Undo and Redo return to the same settings');

  // A restored stack belongs to state: an edit after the checkpoint Redo is
  // its own step and never writes into the checkpoint it was restored from.
  const steps = restoreHistory.getUndoCount();
  await restoreHistory.runUndoable('Move features outside', () => {
    state.activeDrawing().adv.circular_track_slots[0].side = 'outside';
  });
  assert.equal(restoreHistory.getUndoCount(), steps + 1, 'an edit after a restore adds one step');
  for (const direction of ['undo', 'undo', 'redo']) {
    await restoreHistory[direction]();
    assert.deepEqual(unsetValues(), unset, `${direction} after a later edit keeps the checkpoint unset`);
  }
  state.activeDrawing().legendEntries.value = [];
  state.originalSvgStroke.value = { color: null, width: null };
  console.log('History Undo and Redo keep unset settings unset.');
}

// OIC-030, DESIGN §1: a drawing's History step holds its own input type, from
// its inputs slice, not the field of its mode: with two Linear drawings of
// different input types, the step of one and its Undo keep the other's.
{
  const { buildUiStateData, applyUiStateData, buildEditorStateData, applyEditorStateData } = await import('../../gbdraw/web/js/services/config.js');
  const { createDrawingState } = await import('../../gbdraw/web/js/state.js');
  installShownDrawing('linear');
  const linear = state.drawingOf('linear');
  const second = createDrawingState('linear-2', 'linear');
  state.addDrawing(second, 'Linear 2', state.drawingTabs.value.length);
  linear.inputType.value = 'gff';
  second.inputType.value = 'gb';
  const typeSnapshots = createHistorySnapshotService({
    state, registerFile: createInputFileStore().registerFile, currentResults: () => state.results.value, buildConfigData,
    applyConfigData: applyCapturedConfigData, buildUiStateData, applyUiStateData, buildEditorStateData, applyEditorStateData
  });
  const typeHistory = createHistoryManager({ ...typeSnapshots.drawingHistory('linear'), signatureFor: typeSnapshots.snapshotSignature });
  await typeHistory.captureBaseline();
  await typeHistory.initializeIntentBaseline();
  const intent = typeSnapshots.drawingHistory('linear').buildIntent();
  assert.equal(intent.files.inputType, 'gff', 'the step holds the drawing\'s own input type');
  assert.equal(Object.hasOwn(intent.ui, 'lInputType') || Object.hasOwn(intent.ui, 'cInputType'), false, 'no mode field');
  await typeHistory.runUndoable('Input type', () => { linear.inputType.value = 'gb'; });
  await typeHistory.undo();
  assert.equal(linear.inputType.value, 'gff', 'Undo restores the drawing\'s own input type');
  assert.equal(second.inputType.value, 'gb', 'the other Linear drawing keeps its input type');
  await typeHistory.redo();
  assert.equal(linear.inputType.value, 'gb');
  linear.inputType.value = 'gb';
  state.removeDrawing('linear-2', { takeSlot: () => null });
  console.log('A History step holds its drawing\'s own input type.');
}

// D-03 (Q-R1): the Rich Feature Popup is a UI preference outside History. A
// toggle records no step, Undo and Redo of other steps leave it as set, and
// the checkbox opens no History transaction.
{
  const { readFile } = await import('node:fs/promises');
  const { buildUiStateData, applyUiStateData } = await import('../../gbdraw/web/js/services/config.js');
  const preferenceSnapshots = createHistorySnapshotService({
    state, registerFile: createInputFileStore().registerFile, currentResults: () => state.results.value, buildConfigData, applyConfigData: applyCapturedConfigData, buildUiStateData, applyUiStateData
  });
  const preferenceHistory = createHistoryManager({
    ...preferenceSnapshots.drawingHistory(state.activeDrawing().id),
    buildCheckpoint: () => assert.fail('a setting edit uses intent History'),
    applyCheckpoint: () => assert.fail('a setting edit uses intent History')
  });
  const drawing = state.activeDrawing();
  state.richFeaturePopup.value = true;
  drawing.form.labels_mode = 'out';
  await preferenceHistory.initializeIntentBaseline();
  assert.equal(Object.hasOwn(preferenceSnapshots.drawingHistory(state.activeDrawing().id).buildIntent().ui, 'richFeaturePopup'), false,
    'the History intent does not hold the preference');
  await preferenceHistory.runUndoable('Label Mode', () => { drawing.form.labels_mode = 'both'; });
  const steps = preferenceHistory.getUndoCount();
  await preferenceHistory.runUndoable('Rich Feature Popup', () => { state.richFeaturePopup.value = false; });
  assert.equal(preferenceHistory.getUndoCount(), steps, 'the toggle records no step');
  await preferenceHistory.undo();
  assert.deepEqual([drawing.form.labels_mode, state.richFeaturePopup.value], ['out', false], 'Undo leaves the preference');
  state.richFeaturePopup.value = true;
  await preferenceHistory.redo();
  assert.deepEqual([drawing.form.labels_mode, state.richFeaturePopup.value], ['both', true], 'Redo leaves the preference');
  await preferenceHistory.undo();
  assert.equal(state.richFeaturePopup.value, true);
  const html = await readFile(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  const checkbox = html.match(/<input type="checkbox" v-model="richFeaturePopup"[^>]*>/)?.[0] || '';
  assert.match(checkbox, /\sdata-history-ignore[\s>]/, 'the checkbox opens no History transaction');
  drawing.form.labels_mode = 'out';
  console.log('The Rich Feature Popup preference stays outside History.');
}

// The record of a user Legend order goes with the rows in History: a Move is
// an intent step whose Undo clears the record and whose Redo sets it again, and
// a checkpoint step (a group edit) captures and restores it too.
{
  const config = await import('../../gbdraw/web/js/services/config.js');
  const { createLegendSortActions } = await import('../../gbdraw/web/js/app/legend/sort-actions.js');
  installShownDrawing('circular');
  const drawing = state.activeDrawing();
  const rows = ['CDS', 'tRNA', 'rRNA'].map((caption) => ({ caption, originalCaption: caption, color: '#112233' }));
  state.results.value = [];
  state.originalLegendOrder.value = ['CDS', 'tRNA', 'rRNA'];
  drawing.legendEntries.value = rows;
  const orderSnapshots = createHistorySnapshotService({
    state, registerFile: createInputFileStore().registerFile, currentResults: () => state.results.value, buildConfigData,
    applyConfigData: applyCapturedConfigData,
    buildEditorStateData: config.buildEditorStateData, applyEditorStateData: config.applyEditorStateData
  });
  const orderHistory = routerOver(orderSnapshots);
  // Move and Sort by default read no shown name; the rows show their captions.
  const sort = createLegendSortActions({ state, showLegendStructure: () => {}, shownLegendEntryName: (entry) => entry.caption });
  const shown = () => [drawing.legendEntries.value.map((entry) => entry.caption), drawing.legendOrderEdited?.value];
  await orderHistory.initializeIntentBaseline();
  await orderHistory.runUndoable('Move legend entry', () => sort.moveLegendEntry(0, 2));
  assert.deepEqual(shown(), [['tRNA', 'rRNA', 'CDS'], true], 'Move records the user order');
  await orderHistory.undo();
  assert.deepEqual(shown(), [['CDS', 'tRNA', 'rRNA'], false], 'Undo of the Move clears the record');
  await orderHistory.redo();
  assert.deepEqual(shown(), [['tRNA', 'rRNA', 'CDS'], true], 'Redo of the Move records it again');
  await orderHistory.runUndoableCheckpoint('Group edit', () => sort.sortLegendEntriesByDefault());
  assert.deepEqual(shown(), [['CDS', 'tRNA', 'rRNA'], false]);
  await orderHistory.undo();
  assert.deepEqual(shown(), [['tRNA', 'rRNA', 'CDS'], true], 'a checkpoint step restores the record with the rows');
  await orderHistory.redo();
  assert.deepEqual(shown(), [['CDS', 'tRNA', 'rRNA'], false]);
  drawing.legendEntries.value = [];
  state.originalLegendOrder.value = [];
  console.log('History keeps the record of a user Legend order with the rows.');
}
