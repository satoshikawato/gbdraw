import assert from 'node:assert/strict';
import test from 'node:test';
import { readFile, cp, writeFile } from 'node:fs/promises';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { withDrawings } from './helpers/drawing-state.mjs';
import { shownWording } from './helpers/worded-notice.mjs';
import { makeTempDir } from './helpers/temp-dir.cjs';

const tempRoot = await makeTempDir('gbdraw-annotations-');
await cp(join(process.cwd(), 'gbdraw', 'web', 'js'), join(tempRoot, 'js'), { recursive: true });
await writeFile(join(tempRoot, 'package.json'), '{"type":"module"}', 'utf8');
const load = (path) => import(pathToFileURL(join(tempRoot, 'js', path)));

const {
  annotationOptionsPayload, createAnnotationSet, createDefaultAnnotationStyle, draftAnnotationSetsOfRequest,
  normalizeAnnotationSets
} = await load('services/annotation-state.js');
const { DRAFT_ANNOTATION_STYLE } = await load('contracts/schema.generated.js');
const {
  annotationRecordSelector,
  annotationRecordSelectorFromValue,
  annotationRecordSelectorValue,
  coordinateTarget,
  featureTarget,
  featureTargetsFromSelection,
  parseAnnotationRecordSelectorValue
} = await load('app/annotations/target-actions.js');
const { buildAnnotationRecordCatalog } = await load('app/annotations/record-catalog.js');
const { resolveCircularRequestRecordSet } = await load('services/record-options.js');
const {
  annotationRecordOptions,
  reconcileAnnotationRecordBindings,
  setAnnotationRecordValue
} = await load('app/annotations/record-selector.js');
const { validateAnnotationRecordTargets } = await load('app/annotations/validation.js');
const { ANNOTATION_SETS_SLICE } = await load('services/drawing/annotation-sets.js');
// A drawing over `sets` (the slice keeps the list and its row objects).
const drawingOf = (sets) => {
  const { handle, view } = ANNOTATION_SETS_SLICE.create({ annotationSets: sets });
  return { ...view, slices: { annotationSets: handle } };
};
const {
  encodeAnnotationTable, encodeAnnotationTableWithNotice, parseAnnotationTable, parseAnnotationTableWithNotice
} = await load('app/annotations/table-codec.js');
const { createAnnotationEditor } = await load('app/annotations.js');
const { buildLinearTrackSlotSpec } = await load('app/linear-track-slots.js');
const { normalizeLinearTrackSlots } = await load('services/linear-track-slot-model.js');
const { buildCircularTrackSlotSpec } = await load('app/circular-track-slots.js');
const { normalizeCircularTrackSlots } = await load('services/circular-track-slot-model.js');
const {
  createLinearComparisonEdge,
  hasLinearComparisonIntent,
  resolveLinearComparisonPlan
} = await load('services/linear-comparisons.js');

const set = createAnnotationSet({
  id: 'review',
  annotations: [
    { id: 'coords', target: coordinateTarget({ start: 10, end: 20 }), label: 'Window', mark: 'band' },
    { id: 'gene', target: featureTarget({ selector: 'locus_tag=ABC_1' }), label: 'Gene', mark: 'bracket' }
  ]
});
const normalized = normalizeAnnotationSets([set]);
assert.equal(normalized[0].annotations[0].target.coordinateSpace, 'source');
assert.deepEqual(normalized[0].annotations[1].target.selectors[0], { key: 'locus_tag', value: 'ABC_1' });

const table = encodeAnnotationTable(normalized);
const restored = parseAnnotationTable(table);
assert.equal(restored[0].id, 'review');
assert.equal(restored[0].annotations[0].target.start, 10);
assert.equal(restored[0].annotations[1].target.selectors[0].value, 'ABC_1');

test('malformed imported feature selectors are rejected before replacing the draft', () => {
  for (const selector of [';', 'locus_tag=']) {
    assert.throws(() => parseAnnotationTable(`set_id\tid\tmark\tfeature_selector\ns\ta\thighlight\t${selector}\n`), /feature_selector requires/);
  }
});

test('invalid annotation coordinates cannot be silently clamped or truncated', () => {
  for (const start of ['abc', '0', '-10', '1.5', '', 'Infinity']) {
    assert.throws(() => parseAnnotationTable(`set_id\tid\tmark\tstart\tend\ns\ta\thighlight\t${start}\t30\n`), /positive integers/);
    const invalid = [{ id: 's', annotations: [{ id: 'a', target: coordinateTarget({ start, end: 30 }) }] }];
    assert.deepEqual(validateAnnotationRecordTargets(invalid, { records: [] }), { code: 'ANNOTATION_TARGET', context: { reason: 'POSITIVE_INTEGER' } });
  }
  assert.equal(parseAnnotationTable('set_id\tid\tmark\tstart\tend\ns\ta\thighlight\t10\t30\n')[0].annotations[0].target.start, 10);
});

test('TSV cannot silently replace invalid known annotation choices', () => {
  for (const [column, value] of [['coordinate_space', 'typo'], ['lane', '-1'], ['lane', '1.5']]) {
    assert.throws(() => parseAnnotationTable(`set_id\tid\tmark\tstart\tend\t${column}\ns\ta\tband\t1\t8\t${value}\n`));
  }
  // The refusal names the choices as one list value, which the shown text lists as the UI language lists items.
  assert.throws(() => parseAnnotationTable('set_id\tid\tmark\tstart\tend\ns\ta\tarrow\t1\t8\n'), (error) => {
    assert.equal(error.message, "Annotation table row 2, column 'mark': expected line, bracket, band, highlight.");
    assert.deepEqual(error.parts[0].params.reason.params.choices, { items: ['line', 'bracket', 'band', 'highlight'] });
    return true;
  });
  const local = parseAnnotationTable('set_id\tid\tmark\tstart\tend\tcoordinate_space\ns\ta\tBAND\t1\t8\tLOCAL\n')[0].annotations[0];
  assert.equal(local.mark, 'band');
  assert.equal(local.target.coordinateSpace, 'local');
});

test('on one circle every add of the Region Annotations panel and Add to annotation set refuse with Python\'s reason (OV-4086)', async () => {
  const layout = (recordLayout) => ({
    mode: 'circular', form: { multi_record_canvas: true }, adv: { circular_record_layout: recordLayout },
    annotationSets: [], selectedFeatures: { value: [{ scope: 'circular', record_key: 'k', biological_feature_id: 'f1' }] }
  });
  const reason = 'Region tracks are not drawn when several records share one circle. Turn off One circle to add annotation sets or annotations.';
  const oneCircle = withDrawings(layout('one_circle'));
  const editor = createAnnotationEditor({ state: oneCircle });
  assert.equal(editor.addRefusal(), reason);
  assert.equal(editor.addAnnotationSet(), reason);
  assert.equal(editor.addRegionAnnotation({ record: null, start: 1, end: 10 }), reason);
  assert.equal(await editor.importAnnotationTable('set_id\tid\tmark\tstart\tend\ns\ta\thighlight\t1\t5\n'), reason);
  assert.deepEqual(oneCircle.annotationSets, []);
  const grid = withDrawings(layout('grid'));
  const gridEditor = createAnnotationEditor({ state: grid });
  assert.equal(gridEditor.addRefusal(), '');
  const set = gridEditor.addAnnotationSet();
  assert.equal(gridEditor.addRegionAnnotation({ record: { key: 'k', backendSelector: { recordId: 'K' } }, start: 1, end: 10 }).label, 'Region 1');
  // A set the draft held before one circle was chosen takes no new row either; it can still be removed.
  grid.adv.circular_record_layout = 'one_circle';
  for (const add of [gridEditor.addCoordinateAnnotation, gridEditor.addSelectedFeatures, gridEditor.duplicateAnnotationSet]) {
    assert.equal(add(set), reason);
  }
  assert.equal(set.annotations.length, 1);
  gridEditor.removeAnnotationSet(set);
  assert.deepEqual(grid.annotationSets, []);
});

test('row style edits do not recolor sibling annotations or their inherited default', () => {
  const state = { annotationSets: [], adv: {} };
  const editor = createAnnotationEditor({ state: withDrawings(state) });
  const set = editor.addAnnotationSet();
  const first = editor.addCoordinateAnnotation(set);
  const second = editor.addCoordinateAnnotation(set);
  const inherited = set.defaultStyle.fill;
  editor.setAnnotationStyle(set, first, 'fill', '#ff0000');
  assert.equal(first.style.fill, '#ff0000');
  assert.equal(second.style, null);
  assert.equal(set.defaultStyle.fill, inherited);
});

test('explicit no-fill survives TSV while omitted fill keeps the Web default', () => {
  const draft = [createAnnotationSet({
    id: 'no-fill', defaultStyle: { fill: null },
    annotations: [
      { id: 'inherited', target: coordinateTarget({ start: 5, end: 8 }), mark: 'band' },
      { id: 'override', target: featureTarget({ selector: 'locus_tag=ABC_1' }),
        mark: 'bracket', style: { fill: null } }
    ]
  })];
  const reimported = parseAnnotationTable(encodeAnnotationTable(draft));
  assert.deepEqual(reimported[0].annotations.map((item) => item.style.fill), [null, null]);
  const omittedFill = parseAnnotationTable('set_id\tid\tmark\tstart\tend\tstroke\ns\ta\tband\t1\t5\t#123456\n');
  assert.equal(omittedFill[0].annotations[0].style.fill, '#94a3b8');
});

test('download reads the current rows without mutating state or resolving a catalog', async () => {
  const draftState = {
    annotationSets: [],
    results: { value: [{ content: '<svg/>', annotations: 'committed, older data' }] },
    selectedResultIndex: 0, selectedAnnotation: { setId: 'review', id: 'coords' },
    selectedFeatures: { value: [{ id: 'feature' }] }, zoom: 2, canvasPan: { x: 5, y: 8 },
    history: ['before', 'after']
  };
  const draftEditor = createAnnotationEditor({
    state: withDrawings(draftState), getRecordCatalog: () => { throw new Error('Download must not resolve records'); }
  });
  const calls = [];
  let blob;
  const original = { document: globalThis.document, create: URL.createObjectURL, revoke: URL.revokeObjectURL };
  globalThis.document = {
    body: {
      appendChild(link) { link.parentNode = this; calls.push('append'); },
      removeChild() { calls.push('remove'); }
    },
    createElement(tag) {
      assert.equal(tag, 'a');
      return { click() { calls.push(['click', this.download, this.href]); } };
    }
  };
  URL.createObjectURL = (value) => { blob = value; calls.push('blob'); return 'blob:annotation'; };
  URL.revokeObjectURL = (url) => calls.push(['revoke', url]);
  try {
    assert.equal(draftEditor.canDownloadAnnotationTable(), false);
    draftEditor.downloadAnnotationTable();
    draftState.annotationSets.push(createAnnotationSet());
    assert.equal(draftEditor.canDownloadAnnotationTable(), false);
    draftEditor.downloadAnnotationTable();
    assert.deepEqual(calls, []);
    draftState.annotationSets.push(createAnnotationSet({ id: 'current', annotations: [
      { id: 'id-bound', target: coordinateTarget({ recordId: 'unique', start: 7, end: 20 }), label: 'Current draft', mark: 'band' },
      { id: 'index-bound', target: featureTarget({ recordIndex: 1, selector: 'locus_tag=ABC_1' }), mark: 'bracket', style: { fill: null } }
    ] }));
    assert.equal(draftEditor.canDownloadAnnotationTable(), true);
    const before = structuredClone(draftState);
    draftEditor.downloadAnnotationTable();
    assert.deepEqual(draftState, before);
    assert.deepEqual(calls, ['blob', 'append', ['click', 'annotations.tsv', 'blob:annotation'], 'remove', ['revoke', 'blob:annotation']]);
    assert.equal(blob.type, 'text/tab-separated-values;charset=utf-8');
    const text = await blob.text();
    assert.equal(text, encodeAnnotationTable(draftState.annotationSets));
    const rows = parseAnnotationTable(text)[0].annotations;
    assert.equal(rows[0].label, 'Current draft');
    assert.deepEqual(rows.map((item) => item.target.record), [
      { kind: 'recordId', value: 'unique' }, { kind: 'recordIndex', index: 1 }
    ]);
  } finally {
    if (original.document === undefined) delete globalThis.document;
    else globalThis.document = original.document;
    URL.createObjectURL = original.create;
    URL.revokeObjectURL = original.revoke;
  }
});

assert.equal(annotationRecordSelectorValue(annotationRecordSelectorFromValue('')), '');
assert.equal(annotationRecordSelectorValue(annotationRecordSelectorFromValue('RecA')), 'RecA');
assert.equal(annotationRecordSelectorValue(annotationRecordSelectorFromValue('#2')), '#2');
assert.equal(annotationRecordSelectorValue(annotationRecordSelectorFromValue('# 2')), '#2');
assert.equal(annotationRecordSelectorFromValue('NULL'), null);
assert.throws(() => annotationRecordSelectorFromValue('#0'), /must be >= 1/);
assert.throws(() => annotationRecordSelectorFromValue('#record'), /Invalid record selector/);
assert.deepEqual(parseAnnotationRecordSelectorValue('RecA').selector, { kind: 'recordId', value: 'RecA' });
assert.deepEqual(annotationRecordSelector(null, 0), { kind: 'recordIndex', index: 0 });
assert.equal(annotationRecordSelector(null, -1), null);
assert.equal(annotationRecordSelector(null, 'not-a-number'), null);

const state = {
  annotationSets: [],
  selectedFeatures: { value: [] },
  adv: { circular_track_slots: [], linear_track_slots: [] }
};
const editor = createAnnotationEditor({ state: withDrawings(state) });
test('delete and re-add keeps coordinate and selected-feature annotation IDs unique', () => {
  const state = { annotationSets: [], selectedFeatures: { value: [{
    scope: 'circular', record_key: 'k', biological_feature_id: 'f123'
  }] } };
  const actions = createAnnotationEditor({ state: withDrawings(state) });
  const set = actions.addAnnotationSet();
  for (let i = 0; i < 3; i += 1) actions.addCoordinateAnnotation(set);
  actions.removeAnnotation(set, set.annotations[0]);
  actions.addCoordinateAnnotation(set);
  for (let i = 0; i < 3; i += 1) actions.addSelectedFeatures(set);
  actions.removeAnnotation(set, set.annotations[3]);
  actions.addSelectedFeatures(set);
  const ids = set.annotations.map((item) => item.id);
  assert.equal(new Set(ids).size, ids.length);
  assert.deepEqual(normalizeAnnotationSets([set])[0].annotations.map((item) => item.id), ids);
});

// Design Q4 PR-Q4-5 (OV-03): a selected feature is named by its source
// identity, never by a selector value that a crop or a copy changes.
test('selected annotations name each feature by its source identity', () => {
  const targets = featureTargetsFromSelection([
    { type: 'D-loop', scope: 'circular', record_key: 'mt', biological_feature_id: 'fcf4827e2', selector: { hash: 'fcf4827e2' } },
    { gene: 'duplicated', scope: 'linear', record_key: 'linear-seq-2', biological_feature_id: 'f1234~1',
      selector: { hash: 'f1234' } }
  ]);
  // A target is of the drawing it is added to, the mode of the Result it was
  // selected on (R2, OV-21; PR-1), so it names no mode.
  assert.deepEqual(targets, [
    { kind: 'featureIdentity', recordKey: 'mt', biologicalFeatureId: 'fcf4827e2',
      envelope: 'outer_bounds', circularPath: 'shortest' },
    { kind: 'featureIdentity', recordKey: 'linear-seq-2', biologicalFeatureId: 'f1234~1',
      envelope: 'outer_bounds', circularPath: 'shortest' }
  ]);
  // A Result without a feature catalog (a Session before 40) has no identities.
  assert.equal(featureTargetsFromSelection([{ selector: { hash: 'f1234' }, locus_tag: 'A_1' }]), null);
  // The panel notice says why, not a native alert; the notices are collected as shown.
  const notices = [];
  const legacy = createAnnotationEditor({
    state: withDrawings({ annotationSets: [], selectedFeatures: { value: [{ locus_tag: 'A_1' }] } }),
    onImportNotice: (notice) => notices.push(shownWording(notice))
  });
  const set = legacy.addAnnotationSet();
  assert.deepEqual(legacy.addSelectedFeatures(set), []);
  assert.deepEqual(set.annotations, []);
  assert.deepEqual(notices, ['Generate the diagram again to annotate the selected features.']);
});

// Design Q4 6.4: the table writes a selected feature in its current placement.
test('the TSV writes selected features by drawn record position and drawn hash, and counts the rest', () => {
  const identity = (recordKey, biologicalFeatureId) => ({
    kind: 'featureIdentity', scope: 'linear', recordKey, biologicalFeatureId, envelope: 'segments', circularPath: 'reverse'
  });
  const sets = [createAnnotationSet({ id: 'marks', annotations: [
    { id: 'drawn', target: identity('linear-seq-2', 'fb5977f81'), mark: 'band' },
    { id: 'cropped', target: identity('linear-seq-2', 'f0000000a'), mark: 'band' }
  ] })];
  const drawnPlacement = (target) => (target.biologicalFeatureId === 'fb5977f81' ? { recordIndex: 1, hash: 'f3b928d8c' } : null);
  const encoded = encodeAnnotationTableWithNotice(sets, { drawnPlacement });
  assert.equal(encoded.placedFeatureIdentityCount, 1);
  assert.equal(encoded.skippedFeatureIdentityCount, 1);
  const [header, row, ...rest] = encoded.text.trim().split('\n').map((line) => line.split('\t'));
  assert.deepEqual(rest, []);
  const cell = (name) => row[header.indexOf(name)];
  assert.deepEqual(['id', 'record', 'feature_selector', 'envelope', 'circular_path'].map(cell),
    ['drawn', '#2', 'hash=f3b928d8c', 'segments', 'reverse']);
  assert.deepEqual(parseAnnotationTable(encoded.text)[0].annotations[0].target, {
    kind: 'featureSpan', record: { kind: 'recordIndex', index: 1 },
    selectors: [{ key: 'hash', value: 'f3b928d8c' }], envelope: 'segments', circularPath: 'reverse'
  });
  // Without a placement (Run Info has none) no selected-feature row is written.
  assert.equal(encodeAnnotationTableWithNotice(sets).skippedFeatureIdentityCount, 2);
});

// A request carries the selected-feature targets of its records only; the
// drawing keeps the others (design Q4 3.2, R2).
test('the request carries only the selected-feature targets of its records', () => {
  const identity = (recordKey, biologicalFeatureId) => ({
    kind: 'featureIdentity', recordKey, biologicalFeatureId
  });
  const sets = [createAnnotationSet({ id: 'marks', annotations: [
    { id: 'here', target: identity('linear-seq-1', 'fa'), mark: 'band' },
    { id: 'expanded', target: identity('linear-seq-2:3', 'fb'), mark: 'band' },
    { id: 'circular', target: identity('circular-A-#1', 'fc'), mark: 'band' },
    { id: 'coordinates', target: coordinateTarget({ start: 1, end: 5 }), mark: 'band' }
  ] })];
  const records = [
    { recordKey: 'linear-seq-1', cardinality: 'exactly_one' },
    { recordKey: 'linear-seq-2', cardinality: 'all' }
  ];
  const payload = annotationOptionsPayload(sets, records);
  assert.deepEqual(payload.sets[0].annotations.map((item) => item.id), ['here', 'expanded', 'coordinates']);
  assert.equal(sets[0].annotations.length, 4);
});

// R2, OV-21: both modes can use the same record key for the same feature
// (`record-1` in a Gallery or Python Session). PR-1: each mode's drawing holds
// its own annotation sets, so a target needs no mode; each drawing's request
// carries its own targets as request schema 9 has them, and a request's sets
// project back onto the same request.
test('each drawing\'s selected-feature target reaches its own request', () => {
  const MODES = ['circular', 'linear'];
  const records = [{ recordKey: 'record-1', cardinality: 'exactly_one' }];
  const target = { kind: 'featureIdentity', recordKey: 'record-1', biologicalFeatureId: 'f1',
    envelope: 'outer_bounds', circularPath: 'shortest' };
  const drawings = Object.fromEntries(MODES.map((mode) => [mode, [createAnnotationSet({ id: 'marks', annotations: [{
    id: mode, target, mark: 'highlight'
  }] })]]));
  const before = JSON.stringify(drawings);
  MODES.forEach((mode) => {
    const payload = annotationOptionsPayload(drawings[mode], records);
    assert.deepEqual(payload.sets[0].annotations.map((item) => [item.id, item.target]), [[mode, target]]);
    // A Session written from a request (CLI, Python) gives the drawing of the
    // request's mode the request's sets.
    const draft = draftAnnotationSetsOfRequest(payload.sets);
    assert.deepEqual(draft[0].annotations.map((item) => item.target), [target]);
    assert.deepEqual(annotationOptionsPayload(draft, records), payload);
  });
  assert.equal(JSON.stringify(drawings), before);
});

// The draft owner rejects a selected-feature target without a feature
// identity; a target that a Session 40-44 migration scoped keeps its mode
// until the Session 46 split moves it into that mode's drawing.
test('a selected-feature target needs a feature identity', () => {
  const set = (target) => [{ id: 'marks', annotations: [{ id: 'one', target }] }];
  const identity = { kind: 'featureIdentity', recordKey: 'record-1', biologicalFeatureId: 'f1' };
  assert.throws(() => normalizeAnnotationSets(set({ ...identity, recordKey: '' })), /schema|INPUT_INVALID|invalid/i);
  assert.throws(() => normalizeAnnotationSets(set({ ...identity, biologicalFeatureId: '' })), /schema|INPUT_INVALID|invalid/i);
  assert.equal(Object.hasOwn(normalizeAnnotationSets(set(identity))[0].annotations[0].target, 'scope'), false);
  assert.equal(normalizeAnnotationSets(set({ ...identity, scope: 'linear' }))[0].annotations[0].target.scope, 'linear');
  assert.equal(Object.hasOwn(normalizeAnnotationSets(set({ ...identity, scope: 'batch' }))[0].annotations[0].target, 'scope'), false);
});

// The editor names a target's feature from the shown Result, which is of the
// shown drawing's mode (E1).
test('the editor names a selected-feature target from the shown Result', () => {
  const feature = { scope: 'circular', record_key: 'record-1', biological_feature_id: 'f1', type: 'CDS',
    locus_tag: 'LT_1', start: 0, end: 30, strand: 1, record_idx: 0, drawnSelector: { hash: 'f1' } };
  const actions = createAnnotationEditor({ state: withDrawings({
    annotationSets: [], selectedFeatures: { value: [] },
    extractedFeatures: { value: [feature] }, biologicalFeatures: { value: [feature] }
  }) });
  const item = (biologicalFeatureId) => ({ target: {
    kind: 'featureIdentity', recordKey: 'record-1', biologicalFeatureId
  } });
  assert.doesNotMatch(actions.featureTargetCaption(item('f1')), /not in the current diagram/);
  assert.equal(actions.featureTargetCaption(item('f2')), 'f2 (not in the current diagram)');
});
const created = editor.addAnnotationSet('review');
const addedCoordinate = editor.addCoordinateAnnotation(created, { start: 5, end: 8 });
assert.equal(addedCoordinate.mark, 'highlight');
assert.equal(created.defaultStyle.fill, '#94a3b8');
created.annotations[0].target.record = { kind: 'recordIndex', index: 1 };
editor.setAnnotationTargetKind(created.annotations[0], 'featureSpan');
assert.deepEqual(created.annotations[0].target.record, { kind: 'recordIndex', index: 1 });
editor.setAnnotationTargetKind(created.annotations[0], 'coordinateSpan');
assert.deepEqual(created.annotations[0].target.record, { kind: 'recordIndex', index: 1 });
const copied = editor.duplicateAnnotationSet(created);
assert.equal(state.annotationSets.length, 2);
// OV-1139 (Owner decision 2026-10-18): a copy is named from the source set's
// own ID with the first unused number from 2, as a duplicated track slot is.
assert.equal(copied.id, 'review_2');
assert.deepEqual(copied.annotations.map((item) => item.id), created.annotations.map((item) => item.id));
const copyOfCopy = editor.duplicateAnnotationSet(copied);
assert.equal(copyOfCopy.id, 'review_3');
assert.equal(editor.duplicateAnnotationSet(created).id, 'review_4');
// Add set keeps the default set ID rule.
assert.equal(editor.addAnnotationSet().id, 'annotations');
state.annotationSets.splice(2);
editor.removeAnnotationSet(copied);
assert.equal(state.annotationSets.length, 1);

const linearCatalog = buildAnnotationRecordCatalog({
  mode: 'linear',
  linearSources: [
    {
      sourceKey: 'source-a',
      hasInput: true,
      status: 'ready',
      selector: '',
      records: [{ selector: '#1', recordId: 'RecA', recordLength: 100 }]
    },
    {
      sourceKey: 'source-b',
      hasInput: true,
      status: 'ready',
      selector: '',
      records: [{ selector: '#1', recordId: 'RecB', recordLength: 200 }]
    }
  ]
});
assert.deepEqual(linearCatalog.records.map((record) => record.value), ['RecA', 'RecB']);
assert.match(linearCatalog.records[0].label, /#1 · RecA · 100 bp/);

const duplicateCatalog = buildAnnotationRecordCatalog({
  mode: 'linear',
  linearSources: [
    { sourceKey: 'dup-a', hasInput: true, status: 'ready', selector: '', records: [{ recordId: 'dup', recordLength: 10 }] },
    { sourceKey: 'dup-b', hasInput: true, status: 'ready', selector: '', records: [{ recordId: 'dup', recordLength: 20 }] }
  ]
});
assert.deepEqual(duplicateCatalog.records.map((record) => record.value), ['#1', '#2']);

const targetSet = createAnnotationSet({
  id: 'targets',
  annotations: [{ id: 'window', target: coordinateTarget({ start: 1, end: 5 }), label: '', mark: 'band' }]
});
assert.deepEqual(validateAnnotationRecordTargets([targetSet], linearCatalog), { code: 'ANNOTATION_TARGET', context: { reason: 'TARGET_RECORD' } });
const featureTargetSet = createAnnotationSet({
  id: 'features',
  annotations: [{ id: 'gene', target: featureTarget({ selector: 'locus_tag=ABC_1' }), label: '', mark: 'bracket' }]
});
assert.deepEqual(validateAnnotationRecordTargets([featureTargetSet], linearCatalog), { code: 'ANNOTATION_TARGET', context: { reason: 'TARGET_RECORD' } });
assert.deepEqual(
  annotationRecordOptions(linearCatalog, targetSet.annotations[0]).map((option) => option.value),
  ['', linearCatalog.records[0].key, linearCatalog.records[1].key]
);
const targetDrawing = drawingOf([targetSet]);
setAnnotationRecordValue(linearCatalog, targetDrawing.slices.annotationSets, targetSet.annotations[0], linearCatalog.records[1].key);
assert.deepEqual(targetSet.annotations[0].target.record, { kind: 'recordId', value: 'RecB' });
assert.equal(validateAnnotationRecordTargets([targetSet], linearCatalog), null);
assert.equal(encodeAnnotationTable([targetSet]).trim().split('\n')[1].split('\t')[3], 'RecB');
delete targetSet.annotations[0].metadata._gbdraw_web_target_record_key;
targetSet.annotations[0].target.record = { kind: 'recordIndex', index: 2 };
assert.deepEqual(validateAnnotationRecordTargets([targetSet], linearCatalog), { code: 'ANNOTATION_TARGET', context: { reason: 'OUT_OF_RANGE' } });
targetSet.annotations[0].target.record = { kind: 'recordId', value: 'missing' };
assert.deepEqual(validateAnnotationRecordTargets([targetSet], linearCatalog), { code: 'ANNOTATION_TARGET', context: { reason: 'NO_MATCH' } });
setAnnotationRecordValue(duplicateCatalog, targetDrawing.slices.annotationSets, targetSet.annotations[0], duplicateCatalog.records[0].key);
assert.equal(validateAnnotationRecordTargets([targetSet], duplicateCatalog), null);
targetSet.annotations[0].target.record = { kind: 'recordIndex', index: -1 };
delete targetSet.annotations[0].metadata._gbdraw_web_target_record_key;
assert.deepEqual(validateAnnotationRecordTargets([targetSet], linearCatalog), { code: 'ANNOTATION_TARGET', context: { reason: 'TARGET_RECORD' } });

const automaticSourceCatalog = buildAnnotationRecordCatalog({
  mode: 'linear',
  linearSources: [{
    sourceKey: 'automatic',
    hasInput: true,
    status: 'ready',
    selector: '',
    records: [{ recordId: 'RecA' }, { recordId: 'RecB' }]
  }]
});
assert.deepEqual(automaticSourceCatalog.records.map((record) => record.recordId), ['RecA', 'RecB']);
assert.deepEqual(automaticSourceCatalog.records.map((record) => record.sourceIndex), [0, 0]);
assert.deepEqual(automaticSourceCatalog.issues, []);

const selectedSourceCatalog = buildAnnotationRecordCatalog({
  mode: 'linear',
  linearSources: [{
    sourceKey: 'selected',
    hasInput: true,
    status: 'ready',
    selector: '#2',
    records: [{ recordId: 'RecA' }, { recordId: 'RecB' }]
  }]
});
assert.deepEqual(selectedSourceCatalog.records.map((record) => record.recordId), ['RecB']);
const emptySourceCatalog = buildAnnotationRecordCatalog({
  mode: 'linear',
  linearSources: [{ sourceKey: 'empty', hasInput: true, status: 'ready', selector: '', records: [] }]
});
assert.equal(emptySourceCatalog.status, 'error');
assert.deepEqual(emptySourceCatalog.issues[0], { code: 'NO_RECORDS', context: { inputOrdinal: 1 } });

// D-37: a discovery failure reads in the catalog as the normalizer reads it. A failure that is not a read (an Error
// with no code) is the unknown failure, as the Linear card shows it; a refused read is INPUT_UNREADABLE because
// readFileBytes says so (OV-2563). A missing error is a falsy thrown value: unknown too, as Circular discovery records it.
{
  const { normalizeUserFacingError } = await load('utils/error-normalization.js');
  const { readFileBytes } = await load('services/file-content-cache.js');
  const refused = await readFileBytes({ async arrayBuffer() { throw new DOMException('gone', 'NotReadableError'); } })
    .then(() => null, (cause) => cause);
  const failedSource = (error) => ({ sourceKey: 'failed', hasInput: true, status: 'error', selector: '', error });
  const issueOf = (error) => buildAnnotationRecordCatalog({ mode: 'linear', linearSources: [failedSource(error)] }).issues[0];
  const circularIssueOf = (error) => buildAnnotationRecordCatalog({
    mode: 'circular', circularSource: { hasInput: true, status: 'error', error }
  }).issues[0];
  const stored = (cause) => normalizeUserFacingError(cause, { operation: 'input-records', stage: 'helper' });
  assert.deepEqual(issueOf(stored(new Error('internal'))), { code: 'UNKNOWN', context: { inputOrdinal: 1 } });
  assert.deepEqual(circularIssueOf(stored(new Error('internal'))), { code: 'UNKNOWN', context: {} });
  assert.deepEqual(issueOf(stored(refused)), { code: 'INPUT_UNREADABLE', context: { inputOrdinal: 1 } });
  assert.deepEqual(issueOf(null), { code: 'UNKNOWN', context: { inputOrdinal: 1 } });
  assert.match(normalizeUserFacingError(issueOf(stored(new Error('internal')))).summary, /without recognized diagnostic information/);
}

const gbComparisonCatalog = buildAnnotationRecordCatalog({
  mode: 'linear',
  linearSources: [
    { sourceKey: 'gb-a', hasInput: true, status: 'ready', selector: '', records: [{ recordId: 'A1' }, { recordId: 'A2' }] },
    { sourceKey: 'gb-b', hasInput: true, status: 'ready', selector: '', records: [{ recordId: 'B1' }, { recordId: 'B2' }] }
  ]
});
assert.deepEqual(gbComparisonCatalog.records.map((record) => record.recordId), ['A1', 'A2', 'B1', 'B2']);
assert.deepEqual(gbComparisonCatalog.records.map((record) => record.sourceIndex), [0, 0, 1, 1]);
const singleGbComparisonCatalog = buildAnnotationRecordCatalog({
  mode: 'linear',
  linearSources: [{ sourceKey: 'gb-only', hasInput: true, status: 'ready', selector: '', records: [{ recordId: 'A1' }, { recordId: 'A2' }] }]
});
assert.deepEqual(singleGbComparisonCatalog.records.map((record) => record.recordId), ['A1', 'A2']);
const gffComparisonCatalog = buildAnnotationRecordCatalog({
  mode: 'linear',
  linearSources: [{ sourceKey: 'gff-only', hasInput: true, status: 'ready', selector: '', records: [{ recordId: 'G1' }, { recordId: 'G2' }] }]
});
assert.deepEqual(gffComparisonCatalog.records.map((record) => record.recordId), ['G1', 'G2']);
const comparisonSequences = [{ uid: 'a' }, { uid: 'b' }];
assert.equal(hasLinearComparisonIntent(resolveLinearComparisonPlan({
  plan: { mode: 'adjacent', defaultSource: 'losat', edges: [] },
  sequences: comparisonSequences
})), true);
assert.equal(hasLinearComparisonIntent(resolveLinearComparisonPlan({
  plan: { mode: 'none', defaultSource: 'losat', edges: [] },
  sequences: comparisonSequences
})), false);
assert.equal(hasLinearComparisonIntent(resolveLinearComparisonPlan({
  plan: { mode: 'selected', defaultSource: 'losat', edges: [] },
  sequences: comparisonSequences
})), false);
assert.equal(hasLinearComparisonIntent(resolveLinearComparisonPlan({
  plan: { mode: 'adjacent', defaultSource: 'upload', edges: [] },
  sequences: comparisonSequences
})), false);
assert.equal(hasLinearComparisonIntent(resolveLinearComparisonPlan({
  plan: {
    mode: 'selected',
    defaultSource: 'upload',
    edges: [createLinearComparisonEdge({
      queryUid: 'a', subjectUid: 'b', source: 'upload',
      file: { name: 'a-b.tsv' }, fileActive: true
    })]
  },
  sequences: comparisonSequences
})), true);

const duplicateTargetSet = createAnnotationSet({
  id: 'duplicates',
  annotations: [{ id: 'same', target: coordinateTarget({ start: 1, end: 2 }), mark: 'band' }]
});
const duplicateDrawing = drawingOf([duplicateTargetSet]);
setAnnotationRecordValue(duplicateCatalog, duplicateDrawing.slices.annotationSets, duplicateTargetSet.annotations[0], duplicateCatalog.records[1].key);
assert.deepEqual(duplicateTargetSet.annotations[0].target.record, { kind: 'recordIndex', index: 1 });
const reorderedDuplicateCatalog = buildAnnotationRecordCatalog({
  mode: 'linear',
  linearSources: [
    { sourceKey: 'dup-b', hasInput: true, status: 'ready', selector: '', records: [{ recordId: 'dup', recordLength: 20 }] },
    { sourceKey: 'dup-a', hasInput: true, status: 'ready', selector: '', records: [{ recordId: 'dup', recordLength: 10 }] }
  ]
});
reconcileAnnotationRecordBindings(duplicateDrawing, reorderedDuplicateCatalog);
assert.deepEqual(duplicateTargetSet.annotations[0].target.record, { kind: 'recordIndex', index: 0 });
assert.equal(validateAnnotationRecordTargets([duplicateTargetSet], reorderedDuplicateCatalog), null);
const replacedSourceCatalog = buildAnnotationRecordCatalog({
  mode: 'linear',
  linearSources: [{ sourceKey: 'replacement', hasInput: true, status: 'ready', selector: '', records: [{ recordId: 'dup' }] }]
});
assert.deepEqual(validateAnnotationRecordTargets([duplicateTargetSet], replacedSourceCatalog), { code: 'ANNOTATION_TARGET', context: { reason: 'TARGET_RECORD' } });

// FE-05 (PD-OI-041): a Circular request that draws several records, in one
// figure or one output per record, needs an explicit target record, which
// Python binds to that record alone. A target without a record is ambiguous.
targetSet.annotations[0].target.record = { kind: 'recordId', value: 'RecA' };
targetSet.annotations[0].metadata = {};
const circularMultiOutputCatalog = buildAnnotationRecordCatalog({
  mode: 'circular',
  circularSource: {
    sourceKey: 'circular', hasInput: true, status: 'ready',
    records: [{ record_id: 'RecA' }, { record_id: 'RecB' }]
  }
});
assert.equal(circularMultiOutputCatalog.requiresSelection, true);
assert.equal(validateAnnotationRecordTargets([targetSet], circularMultiOutputCatalog), null);
assert.deepEqual(
  annotationRecordOptions(circularMultiOutputCatalog, targetSet.annotations[0]).map((option) => option.label),
  ['Select target record', '#1 · RecA', '#2 · RecB']
);
targetSet.annotations[0].target.record = null;
assert.deepEqual(validateAnnotationRecordTargets([targetSet], circularMultiOutputCatalog), { code: 'ANNOTATION_TARGET', context: { reason: 'TARGET_RECORD' } });
targetSet.annotations[0].target.record = { kind: 'recordId', value: 'RecA' };
// The catalog offers the records the Circular request draws: the selected
// record of a single presentation, every record of a grid or batch.
const circularRecords = [{ selector: '#1', record_id: 'RecA' }, { selector: '#2', record_id: 'RecB' }];
const drawnIds = (options) => resolveCircularRequestRecordSet({ records: circularRecords, ...options })
  .records.map((record) => record.recordId);
assert.deepEqual(drawnIds({ selector: 'RecB' }), ['RecB']);
assert.deepEqual(drawnIds({ selector: '' }), ['RecA', 'RecB']);
assert.deepEqual(drawnIds({ selector: 'RecB', multiRecordCanvas: true }), ['RecA', 'RecB']);
assert.deepEqual(drawnIds({ selector: 'RecB', groupingIntent: 'batch' }), ['RecA', 'RecB']);
assert.equal(resolveCircularRequestRecordSet({ records: circularRecords, selector: 'missing' }).selectionFailure, 'NO_MATCH');
const circularSelectedCatalog = buildAnnotationRecordCatalog({
  mode: 'circular',
  circularSource: {
    sourceKey: 'circular', hasInput: true, status: 'ready',
    records: resolveCircularRequestRecordSet({ records: circularRecords, selector: 'RecB' }).records
  }
});
assert.deepEqual(circularSelectedCatalog.records.map((record) => record.recordId), ['RecB']);
assert.equal(circularSelectedCatalog.requiresSelection, false);
targetSet.annotations[0].target.record = { kind: 'recordId', value: 'RecB' };
assert.equal(validateAnnotationRecordTargets([targetSet], circularSelectedCatalog), null);
targetSet.annotations[0].target.record = { kind: 'recordId', value: 'RecA' };

const circularSingleCatalog = buildAnnotationRecordCatalog({
  mode: 'circular',
  circularSource: { sourceKey: 'single', hasInput: true, status: 'ready', records: [{ record_id: 'RecA' }] }
});
targetSet.annotations[0].target.record = null;
assert.equal(validateAnnotationRecordTargets([targetSet], circularSingleCatalog), null);

const tableLines = table.trimEnd().split('\n');
const tableHeader = tableLines[0].split('\t');
const recordColumn = tableHeader.indexOf('record');
const spacedIndexRow = tableLines[1].split('\t');
spacedIndexRow[recordColumn] = '# 2';
const spacedIndexSets = parseAnnotationTable(`${tableLines[0]}\n${spacedIndexRow.join('\t')}\n`);
assert.deepEqual(spacedIndexSets[0].annotations[0].target.record, { kind: 'recordIndex', index: 1 });
const nullRecordRow = tableLines[1].split('\t');
nullRecordRow[recordColumn] = 'NULL';
const nullRecordSets = parseAnnotationTable(`${tableLines[0]}\n${nullRecordRow.join('\t')}\n`);
assert.equal(nullRecordSets[0].annotations[0].target.record, null);
assert.deepEqual(validateAnnotationRecordTargets(nullRecordSets, linearCatalog), { code: 'ANNOTATION_TARGET', context: { reason: 'TARGET_RECORD' } });
const invalidIndexRow = tableLines[1].split('\t');
invalidIndexRow[recordColumn] = '#0';
assert.throws(
  () => parseAnnotationTable(`${tableLines[0]}\n${invalidIndexRow.join('\t')}\n`),
  /row 2, column 'record'/
);
// A refusal names the row by its line in the file, counting comment and blank lines, as the Python reader does.
assert.throws(
  () => parseAnnotationTable('set_id\tid\tmark\tstart\tend\n# note\n\ns\ta\tband\t1\t2\ns\tb\tband\t1\n'),
  /Annotation table row 5: expected 5 columns, got 4\./
);
assert.throws(
  () => parseAnnotationTable('# made by hand\nset_id\tid\tmark\tstart\tend\n\ns\t\tband\t1\t2\n'),
  /Annotation table row 4: /
);

const linearSlot = normalizeLinearTrackSlots([{
  id: 'notes', renderer: 'annotations', side: 'overlay',
  params: { set_id: 'review', anchor_slot: 'features', layer: 'underlay', show_labels: false }
}])[0];
assert.equal(linearSlot.side, 'overlay');
assert.match(buildLinearTrackSlotSpec(linearSlot), /set_id=review/);
assert.match(buildLinearTrackSlotSpec(linearSlot), /anchor_slot=features/);

const circularSlot = normalizeCircularTrackSlots([{
  id: 'notes', renderer: 'annotations', side: 'outside',
  params: { set_id: 'review', overflow: 'compress' }
}])[0];
assert.equal(circularSlot.side, 'outside');
assert.match(buildCircularTrackSlotSpec(circularSlot), /set_id=review/);
assert.match(buildCircularTrackSlotSpec(circularSlot), /overflow=compress/);

const importCases = JSON.parse(await readFile(join(process.cwd(), 'tests/fixtures/annotations/tsv-import-cases.json'), 'utf8'));
for (const entry of importCases) {
  test(`Annotation TSV parity: ${entry.name}`, () => {
    if (!entry.valid) {
      assert.throws(() => parseAnnotationTable(entry.table));
      assert.throws(() => parseAnnotationTableWithNotice(entry.table));
      return;
    }
    const parsed = parseAnnotationTableWithNotice(entry.table);
    const notice = shownWording(parsed.notice);
    assert.deepEqual(parsed.sets, parseAnnotationTable(entry.control));
    assert.deepEqual(parseAnnotationTable(entry.table), parsed.sets);
    assert.equal(Array.isArray(parsed.sets), true);
    if (entry.ignored.length) {
      for (const name of entry.ignored) assert.ok(notice.includes(name));
      assert.match(notice, /not saved in Sessions or TSV re-export/);
    } else assert.equal(parsed.notice, null);
    assert.ok(!JSON.stringify(parsed).includes('PRIVATE-CELL'));
    // The notice is a wording, which JSON drops: its words never repeat an ignored cell either.
    assert.ok(!notice.includes('PRIVATE-CELL'));
    const encoded = encodeAnnotationTable(parsed.sets);
    for (const name of entry.ignored) assert.ok(!encoded.split('\n')[0].split('\t').includes(name));
  });
}

test('quotes in a label are part of the value through Web write and Web read', () => {
  // The same vector tests/test_annotations.py reads through read_annotation_table (OV-24).
  const vector = importCases.find((entry) => entry.name === 'quotes are part of a label');
  const expected = ['"lead', '"quoted"', 'a"b', 'plain'];
  const sets = parseAnnotationTable(vector.table);
  assert.deepEqual(sets[0].annotations.map((annotation) => annotation.label), expected);
  const encoded = encodeAnnotationTable(sets);
  const [header, ...rows] = encoded.trimEnd().split('\n').map((line) => line.split('\t'));
  assert.deepEqual(rows.map((row) => row[header.indexOf('label')]), expected);
  assert.deepEqual(parseAnnotationTable(encoded), sets);
});

test('file import commits once, separates notices, and preserves draft/Result on failure or stale completion', async () => {
  const state = { annotationSets: [createAnnotationSet({ id: 'before', annotations: [
    { id: 'old', target: coordinateTarget({ start: 1, end: 3 }), mark: 'band' }
  ] })], results: { value: [{ content: '<svg/>', warnings: ['resolved warning'] }] } };
  const notices = [];
  const editor = createAnnotationEditor({ state: withDrawings(state), onImportNotice: (notice) => notices.push(shownWording(notice)) });
  const alerts = [];
  const oldAlert = globalThis.alert;
  globalThis.alert = (message) => alerts.push(message);
  let commits = 0;
  const splice = state.annotationSets.splice.bind(state.annotationSets);
  Object.defineProperty(state.annotationSets, 'splice', { value: (...args) => { commits++; return splice(...args); } });
  const good = importCases[0];
  const input = { files: [{ text: async () => good.table }], value: 'annotations.tsv' };
  try {
    const result = structuredClone(state.results);
    await editor.importAnnotationTableFile({ target: input });
    assert.equal(commits, 1);
    assert.deepEqual(state.annotationSets, parseAnnotationTable(good.control));
    assert.equal(notices.filter(Boolean).length, 1);
    assert.deepEqual(state.results, result);
    for (const entry of importCases.filter((entry) => !entry.valid)) {
      const before = JSON.stringify(state);
      input.files = [{ text: async () => entry.table }];
      await editor.importAnnotationTableFile({ target: input });
      assert.equal(JSON.stringify(state), before);
      assert.equal(commits, 1);
      // FL-14: the panel notice reports the error; no native alert.
      assert.match(notices.at(-1), /^Could not import annotations: /);
    }
    const before = JSON.stringify(state);
    // A read the browser refuses is told in the read refusal's words (OV-2948).
    input.files = [{ name: 'annotations.tsv', arrayBuffer: async () => { throw new DOMException('read failure', 'NotReadableError'); } }];
    await editor.importAnnotationTableFile({ target: input });
    assert.equal(JSON.stringify(state), before);
    assert.match(notices.at(-1), /^Could not import annotations: An input could not be read\. Replace or reselect it\./);
    assert.deepEqual(alerts, []);
    let finish;
    input.files = [{ text: () => new Promise((resolve) => { finish = resolve; }) }];
    const pending = editor.importAnnotationTableFile({ target: input });
    state.annotationSets[0].annotations[0].label = 'newer draft edit';
    const edited = JSON.stringify(state);
    finish(good.table);
    await pending;
    assert.equal(JSON.stringify(state), edited);
    assert.equal(commits, 1);
    assert.equal(notices.at(-1), '');
    let finishResultRead;
    input.files = [{ text: () => new Promise((resolve) => { finishResultRead = resolve; }) }];
    const staleResult = editor.importAnnotationTableFile({ target: input });
    state.results.value.splice(0, 1, { content: '<svg>new result</svg>', warnings: [] });
    const replacedResult = JSON.stringify(state);
    finishResultRead(good.table);
    await staleResult;
    assert.equal(JSON.stringify(state), replacedResult);
    assert.equal(commits, 1);
    state.results.value.splice(0, 1, ...result.value);
    let finishOld;
    input.files = [{ text: () => new Promise((resolve) => { finishOld = resolve; }) }];
    const obsolete = editor.importAnnotationTableFile({ target: input });
    input.files = [{ text: async () => good.control }];
    await editor.importAnnotationTableFile({ target: input });
    const current = JSON.stringify(state);
    finishOld(good.table);
    await obsolete;
    assert.equal(JSON.stringify(state), current);
    assert.equal(commits, 2);
    assert.equal(notices.at(-1), '');
    assert.deepEqual(state.results, result);
  } finally {
    if (oldAlert === undefined) delete globalThis.alert;
    else globalThis.alert = oldAlert;
  }
});

// PD-OI-116, OV-2948: an annotation TSV whose gzip expands past the cap is refused right after it is chosen, and the
// panel notice names the file and the cap in the read refusal's words, not its diagnostic code.
test('a gzip annotation TSV past the expanded cap is refused with its name and the cap', async () => {
  const { gzipSync } = await import('node:zlib');
  const state = { annotationSets: [createAnnotationSet({ id: 'before' })], results: { value: [] } };
  const notices = [];
  const editor = createAnnotationEditor({ state: withDrawings(state), onImportNotice: (notice) => notices.push(shownWording(notice)) });
  const before = JSON.stringify(state);
  const cap = 1024 * 1024;
  globalThis.__GBDRAW_TEST_HOOKS__ = { maxExpandedInputBytes: cap };
  try {
    const file = new File([Uint8Array.from(gzipSync(Buffer.alloc(cap + 1, 0x41)))], 'big annotations.tsv.gz');
    const input = { files: [file], value: 'big annotations.tsv.gz' };
    await editor.importAnnotationTableFile({ target: input });
    assert.equal(JSON.stringify(state), before);
    assert.equal(notices.at(-1), 'Could not import annotations: An input could not be read. Replace or reselect it. '
      + 'File: big annotations.tsv.gz. gbdraw reads gzip files that expand to at most 1 MiB. '
      + 'Decompress the gzip file and choose the plain file.');
    assert.equal(input.value, '');
  } finally {
    delete globalThis.__GBDRAW_TEST_HOOKS__;
  }
});

test('record reconciliation failure cannot partially replace an imported draft', async () => {
  const state = { annotationSets: [createAnnotationSet({ id: 'original' })] };
  const before = JSON.stringify(state);
  const editor = createAnnotationEditor({ state: withDrawings(state), getRecordCatalog: () => { throw new Error('catalog unavailable'); } });
  await assert.rejects(() => editor.importAnnotationTable(importCases[0].table), /catalog unavailable/);
  assert.equal(JSON.stringify(state), before);
});

// FL-14: the editor keeps the ids valid and says which id it stored.
test('an id edit that the editor changes names the stored id in the panel notice', () => {
  const state = { annotationSets: [
    createAnnotationSet({ id: 'annotations', annotations: [
      { id: 'region_1', target: coordinateTarget({ start: 1, end: 3 }), mark: 'band' },
      { id: 'region_2', target: coordinateTarget({ start: 5, end: 9 }), mark: 'band' }
    ] }),
    createAnnotationSet({ id: 'second' })
  ], adv: { circular_track_slots: [], linear_track_slots: [] } };
  const notices = [];
  const editor = createAnnotationEditor({ state: withDrawings(state), onImportNotice: (notice) => notices.push(shownWording(notice)) });
  const [first, second] = state.annotationSets;
  editor.renameAnnotation(first, first.annotations[1], 'region_1');
  assert.equal(first.annotations[1].id, 'region_1_2');
  assert.equal(notices.at(-1), 'Annotation id "region_1" is used by another annotation of this set, so it was saved as "region_1_2".');
  editor.renameAnnotation(first, first.annotations[1], '  ');
  assert.equal(first.annotations[1].id, 'region');
  assert.equal(notices.at(-1), 'Annotation id cannot be empty, so it was saved as "region".');
  editor.renameAnnotation(first, first.annotations[1], 'kept');
  assert.equal(notices.at(-1), '');
  editor.renameAnnotationSet(second, 'annotations');
  assert.equal(second.id, 'annotations_2');
  assert.equal(notices.at(-1), 'Set id "annotations" is used by another set, so it was saved as "annotations_2".');
  editor.renameAnnotationSet(second, '');
  assert.equal(second.id, 'annotations_2');
  assert.equal(notices.at(-1), 'Set id cannot be empty, so it was saved as "annotations_2".');
});

// OV-3674: the panel notice is worded where the panel shows it, so a UI language change rewords it, the words of a
// read refusal and the ignored columns included.
test('the panel notice rewords after a UI language change', async () => {
  const { SOURCE_LOCALE, setUiLocale } = await load('utils/i18n.js');
  const state = { annotationSets: [createAnnotationSet({ id: 'x' }), createAnnotationSet({ id: 'y' })], results: { value: [] },
    adv: { circular_track_slots: [], linear_track_slots: [] } };
  const notices = [];
  const editor = createAnnotationEditor({ state: withDrawings(state), onImportNotice: (notice) => notices.push(notice) });
  editor.renameAnnotationSet(state.annotationSets[1], 'x');
  const renamed = notices.at(-1);
  const refusedFile = { name: 'a.tsv', arrayBuffer: async () => { throw new DOMException('read failure', 'NotReadableError'); } };
  await editor.importAnnotationTableFile({ target: { files: [refusedFile], value: 'a.tsv' } });
  const refused = notices.at(-1);
  const ignoring = importCases.find((entry) => entry.valid && entry.ignored.length);
  await editor.importAnnotationTable(ignoring.table);
  const ignored = notices.at(-1);
  assert.equal(renamed(), 'Set id "x" is used by another set, so it was saved as "x_2".');
  assert.match(refused(), /^Could not import annotations: An input could not be read\. Replace or reselect it\./);
  assert.match(ignored(), /^Ignored annotation table columns: /);
  const { default: ja } = await load('utils/i18n-catalogs/ja.js');
  await setUiLocale('ja', async () => ({ default: ja }));
  try {
    assert.equal(renamed(), ja['Set id "{text}" is used by another set, so it was saved as "{stored}".']
      .replace('{text}', 'x').replace('{stored}', 'x_2'));
    assert.ok(refused().startsWith(ja['Could not import annotations: {reason}'].replace('{reason}', '')
      + ja['An input could not be read. Replace or reselect it.']), refused());
    assert.ok(ignored().startsWith(ja['Ignored annotation table columns: {columns}. These columns are not saved in Sessions or TSV re-export.']
      .split('{columns}')[0]), ignored());
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

// OV-3683: a table the import refuses is told in the refusal's own words, kept as error text parts, so the panel
// notice words them in the shown language; the row, the column and the cell's value stay values.
test('a refused table rewords inside the panel notice after a UI language change', async () => {
  const { SOURCE_LOCALE, setUiLocale } = await load('utils/i18n.js');
  const state = { annotationSets: [createAnnotationSet({ id: 'x' })], results: { value: [] },
    adv: { circular_track_slots: [], linear_track_slots: [] } };
  const notices = [];
  const editor = createAnnotationEditor({ state: withDrawings(state), onImportNotice: (notice) => notices.push(notice) });
  /** @param {string} table */
  const refusalOf = async (table) => {
    await editor.importAnnotationTableFile({ target: { files: [{ name: 'a.tsv', text: async () => table }], value: 'a.tsv' } });
    return notices.at(-1);
  };
  const span = await refusalOf('set_id\tid\tmark\tstart\tend\ns\ta\tband\t0\t30\n');
  const cell = await refusalOf('set_id\tid\tmark\tstart\tend\tfill\ns\ta\tband\t1\t30\tnot-a-color\n');
  const selector = await refusalOf('set_id\tid\tmark\trecord\tstart\tend\ns\ta\tband\t#x\t1\t30\n');
  assert.equal(span(), 'Could not import annotations: Annotation table row 2: start and end must be positive integers (1-based coordinates).');
  assert.equal(cell(), "Could not import annotations: Annotation table row 2, column 'fill': expected an SVG color name, #RGB or #RRGGBB.");
  assert.equal(selector(), 'Could not import annotations: Annotation table row 2, column \'record\': Invalid record selector "#x". Use #<number> or record_id.');
  // A failure the diagnostic model does not know shows its normalized sentence, never the exception's text (OV-3683).
  await editor.importAnnotationTableFile({ target: { files: [{ name: 'a.tsv', text: async () => { throw new Error('internal read detail'); } }], value: 'a.tsv' } });
  assert.match(notices.at(-1)(), /^Could not import annotations: The operation failed without recognized diagnostic information\./);
  assert.doesNotMatch(notices.at(-1)(), /internal read detail/);
  await setUiLocale('ja', async () => ({ default: {
    'Could not import annotations: {reason}': '注釈を読み込めませんでした：{reason}',
    'Annotation table row {row}: {reason}': '注釈表の{row}行目：{reason}',
    "Annotation table row {row}, column '{column}': {reason}": '注釈表の{row}行目、列「{column}」：{reason}',
    'start and end must be positive integers (1-based coordinates).': 'startとendは1以上の整数にしてください。',
    'expected an SVG color name, #RGB or #RRGGBB.': 'SVGの色名、#RGB、#RRGGBBのいずれかにしてください。',
    'Invalid record selector {selector}. Use #<number> or record_id.': 'レコードの指定{selector}は使えません。'
  } }));
  try {
    assert.equal(span(), '注釈を読み込めませんでした：注釈表の2行目：startとendは1以上の整数にしてください。');
    assert.equal(cell(), '注釈を読み込めませんでした：注釈表の2行目、列「fill」：SVGの色名、#RGB、#RRGGBBのいずれかにしてください。');
    assert.equal(selector(), '注釈を読み込めませんでした：注釈表の2行目、列「record」：レコードの指定"#x"は使えません。');
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

// FL-14: a table without rows would remove every set, so the import asks.
test('an import that would remove every set asks first, and Cancel keeps the sets', async () => {
  const state = { annotationSets: [createAnnotationSet({ id: 'kept', annotations: [
    { id: 'old', target: coordinateTarget({ start: 1, end: 3 }), mark: 'band' }
  ] })] };
  // The app's choice dialog asks; the stub answers in turn.
  const questions = [];
  const answers = ['cancel', 'remove'];
  const askChoice = async (request) => { questions.push(request); return answers.shift(); };
  const editor = createAnnotationEditor({ state: withDrawings(state), onImportNotice: () => {}, askChoice });
  const before = JSON.stringify(state);
  await editor.importAnnotationTable('');
  assert.equal(questions.length, 1);
  assert.equal(questions[0].title, 'Remove all annotation sets?');
  assert.deepEqual(questions[0].actions.map((action) => action.id), ['remove']);
  assert.match(questions[0].description, /removes the annotation set\./);
  assert.equal(JSON.stringify(state), before);
  await editor.importAnnotationTable('');
  assert.deepEqual(state.annotationSets, []);
  await editor.importAnnotationTable('');
  assert.equal(questions.length, 2, 'no set to remove: no question');
});

// The question is asked inside the import's History step (app-setup.js runs
// the import as `undoableAction('Import annotations', ...)`), through the app's
// one choice prompt and the real History manager. The step is recorded once,
// at the answer; while it is open Undo is refused; Cancel, and a later question
// (which cancels the open one), record none and leave no step open.
test('an import that asks is one History step recorded at the answer; Cancel and a later question record none', async () => {
  const { createChoicePrompt } = await load('app/app-messages.js');
  const { createHistoryManager } = await load('services/history.js');
  const kept = () => [createAnnotationSet({ id: 'kept', annotations: [
    { id: 'old', target: coordinateTarget({ start: 1, end: 3 }), mark: 'band' }
  ] })];
  const state = { annotationSets: kept(), other: 0 };
  const { prompt, ask, resolve } = createChoicePrompt({ reactive: (value) => value });
  const editor = createAnnotationEditor({ state: withDrawings(state), onImportNotice: () => {}, askChoice: ask });
  const history = createHistoryManager({
    buildIntent: () => structuredClone({ sets: state.annotationSets, other: state.other }),
    applyIntent: (intent) => { state.annotationSets.splice(0, Infinity, ...structuredClone(intent.sets)); state.other = intent.other; },
    buildCheckpoint: () => ({}), applyCheckpoint: () => {}
  });
  await history.initializeIntentBaseline();
  const tick = () => new Promise((settle) => setImmediate(settle));
  const importEmpty = async () => {
    const done = history.runUndoable('Import annotations', () => editor.importAnnotationTable(''));
    await tick();
    assert.equal(prompt.title, 'Remove all annotation sets?');
    assert.equal(prompt.show, true);
    assert.equal(history.mutationPending(), true, 'the step of the import is open while the question is asked');
    assert.equal(history.getUndoCount(), 0, 'no step before the answer');
    return [done];
  };
  const sets = () => state.annotationSets.map((set) => set.id);

  let [done] = await importEmpty();
  assert.ok(await history.undo(), 'Undo is refused while the import owns the open step');
  resolve('cancel');
  await done;
  assert.deepEqual([sets(), history.getUndoCount(), history.mutationPending()], [['kept'], 0, false]);

  [done] = await importEmpty();
  const later = ask({ title: 'Reset all settings?', actions: [{ id: 'reset', label: 'Reset all settings' }] });
  await done;
  assert.deepEqual([sets(), history.getUndoCount(), history.mutationPending()], [['kept'], 0, false]);
  resolve('cancel');
  assert.equal(await later, 'cancel');

  // An edit made while the question is asked applies at once and is its own
  // step; the removal the answer chose is then a step under the import's name.
  [done] = await importEmpty();
  await history.runUndoable('Change setting', () => { state.other = 1; });
  assert.deepEqual([history.getUndoCount(), history.stackEntries('undo').at(-1)?.label], [1, 'Change setting']);
  resolve('remove');
  await done;
  assert.deepEqual([sets(), history.getUndoCount(), history.stackEntries('undo').at(-1)?.label], [[], 2, 'Import annotations']);
  await history.undo();
  assert.deepEqual([sets(), state.other, history.stackEntries('undo').at(-1)?.label], [['kept'], 1, 'Change setting']);
  await history.undo();
  assert.deepEqual([sets(), state.other], [['kept'], 0]);
  await history.redo();
  await history.redo();
  assert.deepEqual([sets(), state.other, history.getUndoCount()], [[], 1, 2]);
});

test('an annotation bound to an OFF record stays in the draft and leaves the request (record selection)', () => {
  const source = (sourceKey, recordId, extra = {}) => ({
    sourceKey, hasInput: true, status: 'ready', selector: '', records: [{ selector: '#1', recordId, recordLength: 100 }], ...extra
  });
  const allOn = buildAnnotationRecordCatalog({
    mode: 'linear', linearSources: [source('a', 'RecA'), source('b', 'RecB'), source('c', 'RecC')]
  });
  const offB = buildAnnotationRecordCatalog({
    mode: 'linear',
    linearSources: [source('a', 'RecA'), source('b', 'RecB', { drawn: false }), source('c', 'RecC')]
  });
  // The drawn records only, with sources counted among the drawn cards.
  assert.deepEqual(offB.records.map((record) => [record.recordId, record.sourceIndex]), [['RecA', 0], ['RecC', 1]]);
  assert.deepEqual(offB.omittedRecordKeys, [allOn.records[1].key]);
  assert.deepEqual(allOn.omittedRecordKeys, []);
  // An OFF card that cannot be read is no issue of the drawing; a drawn one keeps its card number.
  const pending = buildAnnotationRecordCatalog({
    mode: 'linear',
    linearSources: [source('a', 'RecA'), { sourceKey: 'b', hasInput: true, status: 'loading', drawn: false }, { sourceKey: 'c', hasInput: false }]
  });
  assert.deepEqual(pending.issues, [{ code: 'INPUT_REQUIRED', context: { inputOrdinal: 3 } }]);

  const sets = [createAnnotationSet({
    id: 'off', annotations: [{ id: 'on-b', target: coordinateTarget({ start: 1, end: 5 }), label: '', mark: 'band' }]
  })];
  const offDrawing = drawingOf(sets);
  setAnnotationRecordValue(allOn, offDrawing.slices.annotationSets, sets[0].annotations[0], allOn.records[1].key);
  const before = structuredClone(sets);
  assert.equal(validateAnnotationRecordTargets(sets, offB), null);
  reconcileAnnotationRecordBindings(offDrawing, offB);
  assert.deepEqual(sets, before, 'the binding to the OFF record is kept');
  assert.deepEqual(annotationOptionsPayload(sets, [], offB.omittedRecordKeys).sets[0].annotations, []);
  assert.equal(annotationOptionsPayload(sets, [], allOn.omittedRecordKeys).sets[0].annotations.length, 1);

  // Circular: the OFF records of the file.
  const circular = buildAnnotationRecordCatalog({
    mode: 'circular',
    circularSource: {
      sourceKey: 'circ', hasInput: true, status: 'ready',
      records: [{ selector: '#1', recordId: 'C1', recordLength: 10 }],
      omittedRecords: [{ selector: '#2', recordId: 'C2', recordLength: 20 }]
    }
  });
  assert.deepEqual(circular.records.map((record) => record.recordId), ['C1']);
  assert.equal(circular.omittedRecordKeys.length, 1);
  assert.match(circular.omittedRecordKeys[0], /^circ::\[1,"C2",20\]$/);
});

// Select region's Add to annotation set (PD-OI-115): the row binds its record by the record's catalog key, the key
// the record select writes, found from the Result's record key; never by the record ID and a position from another
// numbering. Two records with the same ID are told apart.
test('Add to annotation set binds the Region row to the record of the Result, also when two records share an ID', async () => {
  const { bindingKeyOfRequestRecord } = await load('services/record-draw-selection.js');
  const { ANNOTATION_RECORD_BINDING_KEY } = await load('services/annotation-state.js');
  const [first, second] = duplicateCatalog.records;
  // The records of the drawing as Delete settings finds them: each Linear card's request key and its catalog key.
  const owners = [
    { key: 'card-a', requestKeys: ['dup-a'], ownsExpansions: true, bindingKeys: [first.key], displaySource: 'dup-a', displaySelector: null },
    { key: 'card-b', requestKeys: ['dup-b'], ownsExpansions: true, bindingKeys: [second.key], displaySource: 'dup-b', displaySelector: null }
  ];
  assert.equal(bindingKeyOfRequestRecord(owners, 'dup-b'), second.key);
  assert.equal(bindingKeyOfRequestRecord(owners, 'dup-a'), first.key);
  assert.equal(bindingKeyOfRequestRecord(owners, 'elsewhere'), '');
  // A card that draws every record of its file owns `<uid>:<k>`, the k-th record of the file.
  const whole = [{ key: 'file', requestKeys: ['file'], ownsExpansions: true, bindingKeys: ['k1', 'k2', 'k3'], displaySource: 'file', displaySelector: null }];
  assert.deepEqual(['file:1', 'file:3', 'file:4', 'file'].map((key) => bindingKeyOfRequestRecord(whole, key)), ['k1', 'k3', '', '']);
  // A Circular record: drawn alone or on the Multi-Record Canvas, by either of its request keys.
  const circular = [
    { key: '#1', requestKeys: ['record-1', 'circular-dup-1'], bindingKeys: ['c1'], displaySource: 'circular', displaySelector: '#1' },
    { key: '#2', requestKeys: ['record-2', 'circular-dup-2'], bindingKeys: ['c2'], displaySource: 'circular', displaySelector: '#2' }
  ];
  assert.deepEqual(['record-2', 'circular-dup-2', 'circular-dup-1'].map((key) => bindingKeyOfRequestRecord(circular, key)), ['c2', 'c2', 'c1']);

  const regionState = { annotationSets: [], selectedFeatures: { value: [] } };
  const actions = createAnnotationEditor({ state: withDrawings(regionState), getRecordCatalog: () => duplicateCatalog });
  const added = actions.addRegionAnnotation({ record: { key: bindingKeyOfRequestRecord(owners, 'dup-b'), backendSelector: second.backendSelector }, start: 3, end: 8 });
  const [setRow] = withDrawings(regionState).activeDrawing().annotationSets;
  assert.equal(setRow.id, 'annotations', 'a drawing without a set gets one');
  assert.equal(added.label, 'Region 1');
  assert.deepEqual(added.target.record, second.backendSelector);
  assert.equal(added.metadata[ANNOTATION_RECORD_BINDING_KEY], second.key);
  assert.deepEqual({ start: added.target.start, end: added.target.end, wrapsOrigin: added.target.wrapsOrigin }, { start: 3, end: 8, wrapsOrigin: false });
  // The next row takes the next free number; a span across the origin of a circular record wraps it.
  const next = actions.addRegionAnnotation({ record: first, start: 9, end: 2 });
  assert.equal(next.label, 'Region 2');
  assert.equal(next.target.wrapsOrigin, true);
  assert.equal(next.metadata[ANNOTATION_RECORD_BINDING_KEY], first.key);
});

// OV-2632, D-58: Add to annotation set on a record the shown Result draws but no record settings owner of the draft
// holds (its card was deleted after Generate) binds as a search hit does (D-57): by a key no record has and the
// record's selector in the Result. With one record left the row is not "Automatic (single record)": its target is
// unavailable, and Generate refuses it instead of drawing it on the record left.
test('Add to annotation set on a record whose card was deleted after Generate is held as target record unavailable', async () => {
  const { resultRecordBindings } = await load('app/annotations/record-selector.js');
  const { resultRecordBinding } = await load('services/sequence-search.js');
  const { ANNOTATION_RECORD_BINDING_KEY } = await load('services/annotation-state.js');
  const left = buildAnnotationRecordCatalog({
    mode: 'linear',
    linearSources: [{ sourceKey: 'dup-a', hasInput: true, status: 'ready', selector: '', records: [{ recordId: 'dup', recordLength: 10 }] }]
  });
  const [kept] = left.records;
  const owners = [{ key: 'card-a', requestKeys: ['dup-a'], ownsExpansions: true, bindingKeys: [kept.key], displaySource: 'dup-a', displaySelector: null }];
  const bindings = resultRecordBindings([
    { recordIndex: 0, recordKey: 'dup-a', recordId: 'dup' }, { recordIndex: 1, recordKey: 'dup-b', recordId: 'dup' }
  ], owners);
  const regionState = { annotationSets: [], selectedFeatures: { value: [] } };
  const actions = createAnnotationEditor({ state: withDrawings(regionState), getRecordCatalog: () => left });
  const added = actions.addRegionAnnotation({ record: resultRecordBinding(bindings, 'dup-b'), start: 3, end: 8 });
  const key = added.metadata[ANNOTATION_RECORD_BINDING_KEY];
  assert.equal(key, bindings.bindingKeyOf('dup-b'));
  assert.notEqual(key, kept.key, 'a binding key no record has');
  assert.deepEqual(added.target.record, { kind: 'recordIndex', index: 1 }, 'the record named as the Result names it');
  assert.deepEqual(annotationRecordOptions(left, added).filter(({ synthetic }) => synthetic).map(({ value, label }) => [value, label]),
    [[key, '#2 (target record unavailable)']]);
  // Generate: the draft's rows are reconciled with its catalog, then their targets are checked.
  const drawing = withDrawings(regionState).activeDrawing();
  reconcileAnnotationRecordBindings(drawing, left);
  assert.equal(drawing.annotationSets[0].annotations[0].metadata[ANNOTATION_RECORD_BINDING_KEY], key, 'not bound to the record left');
  assert.deepEqual(validateAnnotationRecordTargets(drawing.annotationSets, left), { code: 'ANNOTATION_TARGET', context: { reason: 'TARGET_RECORD' } });
});

// Receipt web.sequence-search: an annotation TSV export writes a gradient row as a plain row in its end colour,
// in the PD-OI-040 columns; a sequence search's set keeps its marker in the Web draft.
test('a gradient row exports as a plain row in its end color, and a search set keeps its marker', () => {
  const gradient = { startColor: '#f6c9d8', endColor: '#123456', direction: 'forward' };
  const searched = createAnnotationSet({
    id: 'Search 1', keepHighlightOverlay: true,
    annotations: [{ id: 'q#1', target: coordinateTarget({ start: 5, end: 9 }), mark: 'highlight',
      style: { fill: '#5b1a4a', gradient } }]
  });
  assert.equal(searched.keepHighlightOverlay, true);
  assert.equal(Object.hasOwn(createAnnotationSet({ id: 'plain' }), 'keepHighlightOverlay'), false);
  const text = encodeAnnotationTable([searched]);
  const [header, row] = text.trim().split('\n').map((line) => line.split('\t'));
  assert.equal(header.includes('gradient'), false);
  assert.equal(row[header.indexOf('fill')], '#123456');
  const [restored] = parseAnnotationTable(text);
  assert.equal(restored.annotations[0].style.fill, '#123456');
  assert.equal(restored.annotations[0].style.gradient, undefined);
});

test('a new annotation style is the style Python generates, with no Web copy of its defaults', () => {
  // tools/generate_web_contracts.py writes DRAFT_ANNOTATION_STYLE from RegionAnnotationStyle (OV-2813).
  assert.ok(DRAFT_ANNOTATION_STYLE, 'contracts/schema.generated.js exports DRAFT_ANNOTATION_STYLE');
  assert.deepEqual(createDefaultAnnotationStyle(), { ...DRAFT_ANNOTATION_STYLE });
  assert.deepEqual(createAnnotationSet({}).defaultStyle, { ...DRAFT_ANNOTATION_STYLE });
  assert.deepEqual(createDefaultAnnotationStyle({ fill: null }), { ...DRAFT_ANNOTATION_STYLE, fill: null });
});
