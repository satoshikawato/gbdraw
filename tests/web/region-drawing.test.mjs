// New drawing from a region (PD-OI-090 〔作成〕(4)): the shown drawing's draft
// request goes to the real Python derivation; the derived drawing is read and
// installed as Load installs a stored drawing, and its request round-trips.
import assert from 'node:assert/strict';
import { File } from 'node:buffer';
import test from 'node:test';
import { installSvgDom } from '../../tools/svg-dom.mjs';
import { createHash } from 'node:crypto';
import { DRAWING_SLICES, modeDrawing } from './helpers/drawing-state.mjs';
import { evaluatePython } from './helpers/python-evaluator.mjs';

globalThis.window = {
  Vue: {
    ref: (value) => ({ value }), shallowRef: (value) => ({ value }), reactive: (value) => value,
    isRef: (value) => Boolean(value && typeof value === 'object' && 'value' in value),
    computed: (getter) => ({ get value() { return getter(); } }), nextTick: async () => {},
    watch: () => () => {}, onMounted: () => {}, onUnmounted: () => {}, provide: () => {}
  },
  DOMPurify: { sanitize: (value) => value }
};
globalThis.document = {
  createElement: () => ({ click: () => {} }), querySelector: () => null, documentElement: { setAttribute: () => {} }
};
installSvgDom();
globalThis.File = File;

const { state, createDrawingState } = await import('../../gbdraw/web/js/state.js');
const { createAppSetup } = await import('../../gbdraw/web/js/app/app-setup.js');
const { createRegionDrawing } = await import('../../gbdraw/web/js/app/region-drawing.js');
const { createPasteTargets } = await import('../../gbdraw/web/js/app/region-drawing/paste-into.js');
const { DIAGRAM_HELPER_OPERATIONS, pasteTargetPaths, stagedHelperReferences } = await import(
  '../../gbdraw/web/js/services/diagram-worker-protocol.js');
const { createDrawingList } = await import('../../gbdraw/web/js/app/drawing-list.js');
const { allocateDrawingId, defaultDrawingName } = await import('../../gbdraw/web/js/services/drawing-view.js');
const { withNewDrawingDefaults } = await import('../../gbdraw/web/js/services/reset.js');
const { createAnnotationSet } = await import('../../gbdraw/web/js/services/annotation-state.js');
const { coordinateTarget } = await import('../../gbdraw/web/js/app/annotations/target-actions.js');
const { bindCircularSourceFile, createCircularSource, createLinearSeq, replaceCircularSources } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
const {
  installShownDrawing, installPastedRecords, installPreparedDrawing, makeRegionDrawing, preparePastedRecords,
  prepareRegionDrawing, prepareStoredDrawing, projectDraftRequest
} = await import('../../gbdraw/web/js/services/config.js');
const { compareCanonicalRenderRequests, writtenTextResource } = await import('../../gbdraw/web/js/services/session-request.js');
const { committedResourceReadNameMap } = await import('../../gbdraw/web/js/services/loaded-resource-names.js');
const { annotationSourceKey, buildAnnotationRecordCatalog } = await import(
  '../../gbdraw/web/js/app/annotations/record-catalog.js'
);
const { discoverSequenceRecords, readCircularSourceRecords } = await import('../../gbdraw/web/js/services/record-discovery.js');
const { recordKeyExpansion } = await import('../../gbdraw/web/js/services/record-draw-selection.js');
const { circularSourceInputs } = await import('../../gbdraw/web/js/services/input-types.js');
const { createArtifactSlotStore } = await import('../../gbdraw/web/js/services/artifact-slot.js');
const { createDiagramResourceTransport } = await import('../../gbdraw/web/js/services/diagram-resource-staging.js');

/** A GenBank record of `length` bp with one CDS per `[start, end, tag]`. */
const genbankRecord = (name, length, cds, topology = 'circular') => {
  const features = cds.map(([start, end, tag]) => [
    `     CDS             ${start}..${end}`,
    `                     /locus_tag="${tag}"`,
    `                     /product="${tag} protein"`
  ].join('\n')).join('\n');
  const sequence = 'atgcgtacgt'.repeat(Math.ceil(length / 10)).slice(0, length);
  const lines = [];
  for (let offset = 0; offset < length; offset += 60) {
    const blocks = sequence.slice(offset, offset + 60).match(/.{1,10}/g).join(' ');
    lines.push(`${String(offset + 1).padStart(9)} ${blocks}`);
  }
  return [
    `LOCUS       ${name.padEnd(16)}${String(length).padStart(11)} bp    DNA     ${topology} BCT 01-JAN-2000`,
    `DEFINITION  ${name} test record.`, `ACCESSION   ${name}`, `VERSION     ${name}.1`,
    'FEATURES             Location/Qualifiers', `     source          1..${length}`, features,
    'ORIGIN', ...lines, '//'
  ].join('\n');
};
const genbankFile = (name, records) => new File([`${records.join('\n')}\n`], name, { type: 'text/plain', lastModified: 1 });

// The bytes the page stages to the Worker for a request (the staging owner,
// `createDiagramResourceTransport`), by resource ID; Python writes each to a file.
/**
 * @param {unknown} request @param {Record<string, unknown>} resources
 * @param {Readonly<Record<string, string>> | null} [resourceNames] The names the helper payload sends.
 */
const stagedFiles = async (request, resources, resourceNames = null) => {
  const { resourceManifest, stagedResources } = await createDiagramResourceTransport().prepare({ request, resources, resourceNames });
  const bytesByToken = new Map(await Promise.all(stagedResources.map(async ({ cacheToken, blob }) => [
    cacheToken, Buffer.from(await blob.arrayBuffer()).toString('base64')])));
  return Object.fromEntries(resourceManifest.map(({ resourceId, cacheToken, name }) => [resourceId, { name, base64: bytesByToken.get(cacheToken) }]));
};
const STAGE = `
import base64, json, os, tempfile
directory = tempfile.mkdtemp()
paths = {}
for index, (resource_id, staged) in enumerate(payload['staged'].items()):
    path = os.path.join(directory, f'r{index}_{staged["name"]}')
    with open(path, 'wb') as handle:
        handle.write(base64.b64decode(staged['base64']))
    paths[resource_id] = path
`;

/** The biological feature IDs of a request's records by start (0-based), as Python reads them. */
const featureIdsInPython = async ({ renderRequest, resources }) => JSON.parse(await evaluatePython(`${STAGE}
from gbdraw.api.request_render import resolve_request_records
from gbdraw.session_request_codec import decode_canonical_request
request = decode_canonical_request(payload['canonicalRequest'], resource_paths=paths, output_directory=directory)
result = json.dumps({
    str(feature.location_parts[0][0]): feature.biological_feature_id
    for item in resolve_request_records(request).provenance for feature in item.source_feature_catalog
})
`, { canonicalRequest: renderRequest, staged: await stagedFiles(renderRequest, resources) }));

/** The copy the dialog sends by default: a new drawing, keeping the settings, of Python's default mode. */
const NEW_DRAWING = Object.freeze({ into: 'new', settings: 'keep', mode: null });
/** The existing drawings for a case that copies into a new drawing only. */
const NO_PASTE = Object.freeze({
  tabs: () => state.drawingTabs.value, drawingOf: (id) => state.drawingOf(id),
  projectDrawing: async () => { throw new Error('no paste'); }, pasteInto: async () => { throw new Error('no paste'); }
});

/** The Worker helper `deriveRegionDrawing`, run by the real Python owner over staged resources. */
const deriveInPython = async (payload) => ({ result: JSON.parse(await evaluatePython(`${STAGE}
from gbdraw.web_support.region_drawing import derive_web_region_drawing_json
result = derive_web_region_drawing_json(
    json.dumps(payload['canonicalRequest']), json.dumps(paths), directory,
    json.dumps(payload['regions']), json.dumps(payload['adaptSizes']), json.dumps(payload['copy']))
`, { ...payload, resources: undefined, resourceNames: undefined,
  staged: await stagedFiles(payload.canonicalRequest, payload.resources, payload.resourceNames) })) });

const noWorker = () => { throw new Error('the records are read by the fast path'); };
/**
 * The facts the app's projection of a drawing reads. A Linear drawing's record
 * catalog is built as `prepareLinearRecordCatalog({ privateCandidate: true })`
 * builds it: the records each card's file holds (read here by the fast path,
 * without the Worker), selected by the card's record selector.
 */
const factsOf = async (drawing) => {
  // A page without a kept artifact: the request reads the state of the drawing it projects (`requestStateOfDrawing`).
  const { readOfDrawing } = createArtifactSlotStore();
  if (drawing.mode !== 'linear') return { linearRecordCatalog: null, recordDisplayRows: [], omittedAnnotationRecordKeys: [], readOfDrawing };
  const inputType = drawing.inputType.value;
  const recordsOff = new Set(drawing.recordsOff);
  const linearSources = await Promise.all(drawing.linearSeqs.map(async (seq) => ({
    sourceKey: annotationSourceKey({ scope: 'linear', uid: seq.uid, inputType, primaryFile: seq.gb, pairedFile: null }),
    selector: seq.region_record_id, drawn: !recordsOff.has(seq.uid), hasInput: Boolean(seq.gb), status: 'ready',
    records: await discoverSequenceRecords({
      file: state.inputFiles.fileOf(seq.gb), format: 'genbank', runHelperOperation: noWorker
    })
  })));
  const catalog = buildAnnotationRecordCatalog({ mode: 'linear', linearSources });
  assert.equal(catalog.status, 'ready', JSON.stringify(catalog.issues));
  return {
    linearRecordCatalog: catalog, recordDisplayRows: [], omittedAnnotationRecordKeys: catalog.omittedRecordKeys || [], readOfDrawing
  };
};
/** The draft request of `drawing`, shown or not (the request's mode is the drawing's own). */
const projectOf = async (drawing) => projectDraftRequest(state, drawing, await factsOf(drawing));

const circularSource = (records, form = {}) => {
  const drawing = installShownDrawing('circular');
  drawing.inputType.value = 'gb';
  replaceCircularSources(drawing.slices.inputs, [createCircularSource({ uid: 'record-1' })]);
  bindCircularSourceFile(state.inputFiles, drawing.slices.inputs, 'record-1', 'gb', genbankFile('c.gb', records));
  drawing.circularRecordList.value = [];
  Object.assign(drawing.form, { labels_mode: 'none', circular_record_selector: '', multi_record_canvas: false, ...form });
  return drawing;
};

/** The source's request, derived for `regions`, read and installed under `drawingId`. */
const deriveAndInstall = async (source, regions, adaptSizes = true, drawingId = 'region-test') => {
  const sent = await projectOf(source);
  const { renderRequest, resources } = sent.envelope;
  const { result: derived } = await deriveInPython({ canonicalRequest: renderRequest, resources, regions, adaptSizes, copy: NEW_DRAWING });
  assert.equal(derived.status, 'derived', JSON.stringify(derived));
  const prepared = await prepareRegionDrawing({ derived, sent });
  const made = createDrawingState(drawingId, prepared.mode);
  installPreparedDrawing(made, prepared);
  return { sent, derived, prepared, made };
};

/** The derived drawing's resources: each one the bytes of the sent resource it reads. */
const derivedResources = ({ derived, sent }) => Object.fromEntries(Object.entries(derived.resourceSources)
  .map(([resourceId, sourceId]) => [resourceId, sent.envelope.resources[sourceId]]));

// A config override's key is a dotted path of its own.
const CONFIG_OVERRIDES = '$.diagramOptions.configOverrides.';
const keysOf = (path) => (path.startsWith(CONFIG_OVERRIDES)
  ? ['diagramOptions', 'configOverrides', path.slice(CONFIG_OVERRIDES.length)] : path.slice(2).split('.'));
/** The value at `path` (`$.a.b`) of `request`, and whether it is there. */
const at = (request, path) => keysOf(path).reduce(
  ({ value }, key) => (value && typeof value === 'object' && Object.hasOwn(value, key)
    ? { value: value[key], found: true } : { value: undefined, found: false }),
  { value: request, found: true });
/** `request` with `value` put at `path`, a copy. */
const putAt = (request, path, value) => {
  const copy = structuredClone(request);
  const keys = keysOf(path);
  keys.slice(0, -1).reduce((parent, key) => (parent[key] ??= {}), copy)[keys.at(-1)] = value;
  return copy;
};

/**
 * The installed drawing's draft request, as Save projects it, writes every
 * value the derived request states. A cross-mode derivation leaves the new
 * mode's settings out (Python carries no Linear setting of a Circular
 * source); the drawing installs them as Load installs a request that leaves
 * them out, and writes them. `leftToLoad` lists the paths the derived request
 * leaves out and the drawing writes with an effect on the request; any other
 * difference fails.
 */
const assertRoundTrip = async (installed, { leftToLoad = [] } = {}) => {
  const { envelope } = await projectOf(installed.made);
  const compare = (expectedRequest) => compareCanonicalRenderRequests({
    expectedRequest, expectedResources: derivedResources(installed),
    actualRequest: envelope.renderRequest, actualResources: envelope.resources
  });
  let expected = installed.derived.renderRequest;
  const taken = [];
  let comparison = await compare(expected);
  while (comparison.differences.length && taken.length <= leftToLoad.length) {
    const { path } = comparison.differences[0];
    assert.equal(at(installed.derived.renderRequest, path).found, false, `the derived request states ${path}`);
    taken.push(path);
    expected = putAt(expected, path, at(envelope.renderRequest, path).value);
    comparison = await compare(expected);
  }
  assert.deepEqual(taken.sort(), [...leftToLoad].sort(), 'the paths the derived request leaves to Load');
  assert.deepEqual(comparison.differences, [], 'the installed drawing writes the derived request');
  assert.equal(comparison.equivalent, true);
};

const app = createAppSetup();
const history = window.__GBDRAW_HISTORY__;
const listView = () => ({
  tabs: state.drawingTabs.value.map(({ id, name }) => ({ id, name })),
  shown: state.activeDrawingId.value,
  timeline: JSON.stringify(history.timeline())
});
const recordA = genbankRecord('recA', 1200, [[101, 400, 'A1'], [601, 900, 'A2']]);

test('(b) a whole Circular record keeps Circular and binds the source drawing\'s file', async () => {
  const source = circularSource([recordA]);
  const installed = await deriveAndInstall(source, [{ recordKey: 'record-1', start: 1, end: 1200 }]);
  assert.equal(installed.derived.mode, 'circular');
  assert.equal(installed.made.mode, 'circular');
  assert.deepEqual(installed.prepared.repairs, []);
  assert.deepEqual(installed.derived.returnedToAuto, []);
  assert.equal(installed.made.circularSources[0].gb.fileId, source.circularSources[0].gb.fileId, 'the source drawing\'s Web file');
  await assertRoundTrip(installed);
});

// The Load readers read what Python derived: a request they would repair
// means Python and the Web readers disagree, so the region is not made.
test('(b) a derived request the Load readers would repair is refused, not installed with a loss', async () => {
  const source = circularSource([recordA]);
  const sent = await projectOf(source);
  const { renderRequest, resources } = sent.envelope;
  const { result: derived } = await deriveInPython({
    canonicalRequest: renderRequest, resources, regions: [{ recordKey: 'record-1', start: 1, end: 1200 }], adaptSizes: true, copy: NEW_DRAWING
  });
  assert.equal(derived.status, 'derived', JSON.stringify(derived));
  // A GC content minimum above its maximum: the Web's config reader replaces the maximum.
  const disagreeing = putAt(derived.renderRequest, '$.diagramOptions.configOverrides.objects.gc_content.min_percent', 300);
  // A Load of the same request lists the loss.
  const loaded = await prepareStoredDrawing({ mode: derived.mode, renderRequest: disagreeing, resources, sourceFiles: new Map() });
  assert.notDeepEqual(loaded.repairs, []);
  await assert.rejects(prepareRegionDrawing({ derived: { ...derived, renderRequest: disagreeing }, sent }),
    (error) => error.code === 'RESULT_INVALID' && error.operation === 'deriveRegionDrawing');
});

test('(c) a region across the origin of a circular record is one window across it, kept as such by the card', async () => {
  // D-34: Python draws the span as one window from base 900 through the origin to base 100; the card that holds it
  // writes the same window back (its Start/End fields would read 900-100 as a reversed span, so it is not theirs).
  const source = withNewDrawingDefaults(state, createDrawingState('across-origin', 'linear'));
  source.inputType.value = 'gb';
  source.linearSeqs.splice(0, Infinity, createLinearSeq({ uid: 'mito', gb: state.inputFiles.registerFile(genbankFile('a.gb', [recordA])) }));
  Object.assign(source.form, { labels_mode: 'none' });
  const [{ recordKey }] = (await projectOf(source)).envelope.renderRequest.records;
  const installed = await deriveAndInstall(source, [{ recordKey, start: 900, end: 100 }]);
  assert.equal(installed.derived.mode, 'linear');
  const [record] = installed.derived.renderRequest.records;
  assert.deepEqual(record.windows.map(({ start, end, reverseComplement }) => ({ start, end, reverseComplement })),
    [{ start: 900, end: 100, reverseComplement: false }]);
  const [card] = installed.made.linearSeqs;
  assert.deepEqual([card.region_start, card.region_end, card.region_reverse], [null, null, false]);
  assert.deepEqual(card.windows.map(({ start, end, reverseComplement }) => ({ start, end, reverseComplement })),
    [{ start: 900, end: 100, reverseComplement: false }]);
  await assertRoundTrip(installed);
});

test('(c) a start after the end of a linear record is refused: no drawing, the tabs and History unchanged', async () => {
  circularSource([genbankRecord('recL', 1200, [[101, 400, 'L1']], 'linear')]);
  const before = listView();
  const created = [];
  const regions = createRegionDrawing({
    shownDrawingId: () => state.activeDrawingId.value,
    projectShownRequest: () => projectOf(state.activeDrawing()),
    deriveRegion: deriveInPython,
    newDrawingFromRegion: async (...args) => { created.push(args); return { status: 'ok', drawingId: 'never' }; },
    pasteTargets: NO_PASTE
  });
  const offer = await regions.deriveFromShown([{ recordKey: 'record-1', start: 900, end: 100 }], true, NEW_DRAWING);
  assert.deepEqual(offer, { status: 'refused', reason: 'START_AFTER_END', recordKey: 'record-1', start: 900, end: 100 });
  assert.equal('create' in offer, false, 'a refusal offers no Create');
  assert.deepEqual(created, []);
  assert.deepEqual(listView(), before);
});

// Every slice of a drawing and its input type (as history-per-drawing hashes them).
const hashOf = (drawingId) => {
  const drawing = state.drawingOf(drawingId);
  const slices = Object.fromEntries(Object.entries(DRAWING_SLICES)
    .map(([name, slice]) => [name, slice.capture(drawing.slices[name])]));
  return createHash('sha256').update(JSON.stringify({ slices, inputType: drawing.inputType.value })).digest('hex');
};

// The drawing list (`drawing-list.js`) over the store and the app's History,
// with the region port the app passes (`makeRegionDrawing`, which reads with
// `prepareRegionDrawing` and makes with `installPreparedDrawing`). The other
// ports are stubs, not the app's wiring: the Playwright case covers that; a
// switch only changes the shown drawing.
const drawingList = createDrawingList({
  drawingTabs: () => state.drawingTabs.value,
  shownDrawingId: () => state.activeDrawingId.value,
  switchBusy: () => null,
  drawingOf: state.drawingOf,
  drawingHasResult: () => false,
  drawingHasEdits: () => false,
  boundFileIdsOf: () => [],
  createDrawing: (drawingId, mode) => withNewDrawingDefaults(state, createDrawingState(drawingId, mode)),
  styleDrawing: () => { throw new Error('not used'); },
  copyDrawing: () => { throw new Error('not used'); },
  regionDrawing: makeRegionDrawing,
  addDrawing: state.addDrawing,
  removeDrawing: (drawingId) => ({ slot: state.removeDrawing(drawingId, { takeSlot: () => null }) }),
  putHeld: () => {},
  renameDrawing: state.renameDrawing,
  moveDrawing: state.moveDrawing,
  addDrawingHistory: history.addMember,
  removeDrawingHistory: history.removeMember,
  runListStep: history.runListStep,
  showDrawingNow: installShownDrawing
});
const regionDrawingsOf = () => createRegionDrawing({
  shownDrawingId: () => state.activeDrawingId.value,
  projectShownRequest: () => projectOf(state.activeDrawing()),
  deriveRegion: deriveInPython,
  newDrawingFromRegion: drawingList.newDrawingFromRegion,
  pasteTargets: NO_PASTE
});

test('(d) the drawing list with makeRegionDrawing: Create adds the region drawing as New does; Undo removes it, Redo brings it back', async () => {
  const source = circularSource([recordA]);
  const sourceHash = hashOf(source.id);
  const before = listView();
  const offer = await regionDrawingsOf().deriveFromShown([{ recordKey: 'record-1', start: 301, end: 700 }], true, NEW_DRAWING);
  assert.equal(offer.status, 'derived');
  assert.equal(offer.mode, 'linear', 'a part of a record is drawn Linear');
  const drawingId = allocateDrawingId('linear', before.tabs.map(({ id }) => id));
  assert.deepEqual(listView(), before, 'deriving adds nothing');

  const outcome = await offer.create();
  assert.deepEqual(outcome, { status: 'ok', drawingId });
  assert.deepEqual(state.drawingTabs.value.map(({ id, name }) => ({ id, name })),
    [...before.tabs, { id: drawingId, name: defaultDrawingName('linear', drawingId) }], 'the ID and name New gives');
  assert.equal(state.activeDrawingId.value, drawingId, 'the new drawing is shown');
  assert.equal(state.drawingOf(drawingId).mode, 'linear');
  assert.equal(history.timeline().undo[0]?.label, 'Copy to another drawing');
  assert.equal(history.managerOf(drawingId).getUndoCount(), 0, 'its History starts empty');
  assert.equal(hashOf(source.id), sourceHash, 'the source drawing is unchanged');

  await history.undo();
  assert.deepEqual(state.drawingTabs.value.map(({ id, name }) => ({ id, name })), before.tabs);
  assert.equal(state.activeDrawingId.value, before.shown, 'the drawing shown before');
  assert.equal(hashOf(source.id), sourceHash);

  await history.redo();
  assert.equal(state.activeDrawingId.value, drawingId);
  assert.equal(state.drawingOf(drawingId).mode, 'linear');
  assert.equal(hashOf(source.id), sourceHash);
  // Leave the store as the next cases expect it.
  await history.undo();
});

// The names of the files registered while `run` runs.
const countingRegistrations = async (run) => {
  const { registerFile } = state.inputFiles;
  const registered = [];
  state.inputFiles.registerFile = (file) => { if (file) registered.push(file.name); return registerFile(file); };
  try {
    return { value: await run(), registered };
  } finally {
    state.inputFiles.registerFile = registerFile;
  }
};

// A Circular record with a per-feature edit and an annotation inside 301..800
// and one of each outside, and a color rule whose caption renames its Legend row.
const recordWithLook = genbankRecord('recA', 1200, [[101, 200, 'A1'], [401, 600, 'A2'], [901, 1100, 'A3']]);
const LOOK_REGION = [{ recordKey: 'record-1', start: 301, end: 800 }];
const RULE = { feat: 'CDS', qual: 'locus_tag', val: 'A2', color: '#ff0000', cap: 'Kinase' };
const circularSourceWithLook = async () => {
  const source = circularSource([recordWithLook]);
  for (const key of Object.keys(source.featureOverrides)) delete source.featureOverrides[key];
  source.annotationSets.splice(0);
  source.manualSpecificRules.splice(0);
  const ids = await featureIdsInPython((await projectOf(source)).envelope);
  for (const [start, labelText] of [['400', 'kept'], ['900', 'dropped']]) {
    source.featureOverrides[JSON.stringify(['record-1', ids[start]])] = {
      recordKey: 'record-1', biologicalFeatureId: ids[start], featureVisibility: null, labelVisibility: null,
      labelText, labelSourceText: null
    };
  }
  source.annotationSets.push(createAnnotationSet({ id: 'marks', annotations: [
    { id: 'in-span', target: coordinateTarget({ start: 450, end: 500 }), label: 'Inside', mark: 'band' },
    { id: 'out-span', target: coordinateTarget({ start: 1000, end: 1050 }), label: 'Outside', mark: 'band' }
  ] }));
  source.manualSpecificRules.push({ ...RULE });
  return source;
};
/** The parts of the look a region drawing carries: inside ones arrive, outside ones do not. */
const assertLookCarried = (drawing) => {
  assert.deepEqual(Object.values(drawing.featureOverrides).map((row) => row.labelText), ['kept']);
  assert.deepEqual(drawing.annotationSets.flatMap((set) => set.annotations.map((item) => item.label)), ['Inside']);
  assert.deepEqual(drawing.manualSpecificRules.map(({ feat, qual, val, color, cap }) => ({ feat, qual, val, color, cap })),
    [RULE], 'the color rule and its Legend name');
};

// Create pressed twice before the first one adds the drawing (a double click):
// one drawing, one History step.
test('(d) the drawing list with makeRegionDrawing: a second Create while one runs adds one drawing and one History step', async () => {
  circularSource([recordA]);
  const before = listView();
  const undoBefore = history.timeline().undo.length;
  const owner = regionDrawingsOf();
  owner.dialog.rows = [{ recordKey: 'record-1', caption: 'A', length: 1000, checked: true, kind: 'coordinates',
    start: '301', end: '700', featureId: '', features: null, featureReason: '' }];
  await owner.refresh();
  assert.equal(owner.dialog.status, 'derived');
  const outcomes = await Promise.all([owner.confirm(), owner.confirm()]);
  assert.equal(outcomes[1], null, 'the second Create adds nothing');
  assert.equal(state.drawingTabs.value.length, before.tabs.length + 1, 'one drawing');
  assert.equal(history.timeline().undo.length, undoBefore + 1, 'one History step');
  await history.undo();
  assert.deepEqual(state.drawingTabs.value.map(({ id }) => id), before.tabs.map(({ id }) => id));
  assert.equal(state.activeDrawingId.value, before.shown);
});

test('(a) a region of one Circular record is a Linear drawing that carries the look inside the region', async () => {
  const source = await circularSourceWithLook();
  const { value: installed, registered } = await countingRegistrations(() => deriveAndInstall(source, LOOK_REGION));
  assert.equal(installed.made.mode, 'linear');
  assert.deepEqual(installed.prepared.repairs, []);
  // The color table is a table the request writes, which Load holds as its card's file.
  assert.deepEqual(registered, ['specific-colors.tsv'], 'no new GenBank file');
  assert.deepEqual(installed.made.circularSources, []);
  assert.deepEqual(installed.made.linearSeqs.map((row) => row.gb?.fileId), [source.circularSources[0].gb.fileId],
    'the source drawing\'s Web file');
  assertLookCarried(installed.made);
});

test('(f) the same region of a drawing loaded from a Session, without a Result', async () => {
  const sent = await projectOf(await circularSourceWithLook());
  const prepared = await prepareStoredDrawing({
    mode: 'circular', renderRequest: sent.envelope.renderRequest, resources: sent.envelope.resources, sourceFiles: new Map()
  });
  assert.deepEqual(prepared.repairs, []);
  const loaded = createDrawingState('loaded', 'circular');
  installPreparedDrawing(loaded, prepared);
  const loadedFile = loaded.circularSources[0].gb;
  assert.notEqual(loadedFile.fileId, modeDrawing(state, 'circular').circularSources[0].gb.fileId, 'Load made its own Web file');
  const { value: installed, registered } = await countingRegistrations(() => deriveAndInstall(loaded, LOOK_REGION));
  assert.equal(installed.made.mode, 'linear');
  assert.deepEqual(installed.prepared.repairs, []);
  // The color table is a table the request writes, which Load holds as its card's file.
  assert.deepEqual(registered, ['specific-colors.tsv'], 'no new GenBank file');
  assert.deepEqual(installed.made.linearSeqs.map((row) => row.gb?.fileId), [loadedFile.fileId],
    'the loaded drawing\'s Web file (a Session resource view)');
  assertLookCarried(installed.made);
});

// The Linear settings a Circular source does not have, which the Web writes
// as Load installs a Linear request that leaves them out (the config defaults
// and the Linear legend and title positions of New Linear drawing).
const LINEAR_SETTINGS_LEFT_TO_LOAD = [
  ...['labels.linear.scope', 'objects.definition.linear.show_replicon', 'objects.definition.linear.show_accession',
    'objects.definition.linear.show_length', 'labels.linear.placement', 'canvas.linear.align_center',
    'canvas.linear.keep_definition_left_aligned', 'canvas.linear.track_layout', 'canvas.linear.ruler_on_axis',
    'objects.scale.style', 'canvas.linear.normalize_length'].map((key) => `$.diagramOptions.configOverrides.${key}`),
  '$.diagramOptions.output', '$.diagramOptions.tracks'
];
// The installed Linear drawing writes the derived request, shown or not.
test('(a) round trip of the Linear region drawing of a Circular source', async () => {
  const installed = await deriveAndInstall(await circularSourceWithLook(), LOOK_REGION);
  await assertRoundTrip(installed, { leftToLoad: LINEAR_SETTINGS_LEFT_TO_LOAD });
  // Owner Q3 (R17-39, A): the derived request states no `output` (Python's
  // region derivation writes none, so Python draws the legend at the right),
  // yet the Web's new Linear drawing starts with legend and title at the
  // bottom and saves them so.
  assert.equal(at(installed.derived.renderRequest, '$.diagramOptions.output').found, false);
  assert.deepEqual({ ...installed.made.layoutPreferences.linear }, { legend: 'bottom', plotTitlePosition: 'bottom' });
  const { envelope } = await projectOf(installed.made);
  assert.deepEqual(at(envelope.renderRequest, '$.diagramOptions.output').value,
    { ...at(envelope.renderRequest, '$.diagramOptions.output').value, legend: 'bottom', plotTitlePosition: 'bottom' });
});

// OV-3583 in Linear: a Linear copy of a Linear drawing keeps its plot title, position and size; a copy into the other
// mode carries the title's text and size (settings of both modes) and starts at that mode's positions (Owner Q3 above).
test('OV-3583: a Linear copy keeps the plot title and its position; a copy into the other mode keeps its text and size', async () => {
  const source = await circularSourceWithLook();
  Object.assign(source.form, { plot_title: 'Look' });
  source.adv.plot_title_font_size = 28;
  const { made: linear } = await deriveAndInstall(source, LOOK_REGION, true, 'linear-85');
  const titleOf = async (drawing) => {
    const { plotTitle, plotTitleFontSize, output } = (await projectOf(drawing)).envelope.renderRequest.diagramOptions;
    return [plotTitle, plotTitleFontSize, output?.plotTitlePosition];
  };
  assert.deepEqual(await titleOf(linear), ['Look', 28, 'bottom'], 'into the other mode: its text and size, Linear\'s position');
  linear.layoutPreferences.linear.plotTitlePosition = 'top';
  state.addDrawing(linear, 'OV-3583 linear'); history.addMember(linear.id);
  const { made: again } = await deriveAndInstall(linear, [{ recordKey: linear.linearSeqs[0].uid, start: 1, end: 300 }], true, 'linear-86');
  assert.deepEqual(await titleOf(again), ['Look', 28, 'top']);
  app.selectDrawing(source.id);
});

test('the draft request of a card drawn in two windows writes the unit pairs Generate writes', async () => {
  // OV-2738 on Save without a Result and on New drawing from a region: Python reads a request's comparison indexes
  // as drawn units, so the draft request plans the units as Generate does (`planLinearUnitSearch`).
  const { createLinearComparisonEdge } = await import('../../gbdraw/web/js/services/linear-comparisons.js');
  const source = withNewDrawingDefaults(state, createDrawingState('windows-pairs', 'linear'));
  source.inputType.value = 'gb';
  const window = (start, end, reverseComplement = false) => ({ start, end, reverseComplement, column: null });
  source.linearSeqs.splice(0, Infinity,
    createLinearSeq({ uid: 'a', gb: state.inputFiles.registerFile(genbankFile('a.gb', [recordA])),
      windows: [window(101, 400), window(601, 900, true)] }),
    createLinearSeq({ uid: 'b', gb: state.inputFiles.registerFile(genbankFile('b.gb', [recordA])) }));
  Object.assign(source.form, { labels_mode: 'none' });
  source.losatProgram.value = 'blastp';
  source.losat.blastp.mode = 'pairwise';
  Object.assign(source.linearComparisonPlan, { mode: 'selected', defaultSource: 'losat',
    edges: [createLinearComparisonEdge({ queryUid: 'a', subjectUid: 'b', source: 'losat' })] });
  const planned = [];
  const planLinearUnits = async (payload) => {
    planned.push(payload);
    return { result: JSON.parse(await evaluatePython(`
import json
from gbdraw.web_support.linear_units import plan_linear_units
result = json.dumps(plan_linear_units(payload['records'], payload['pairs']))
`, payload)) };
  };
  const { envelope } = await projectDraftRequest(state, source, { ...(await factsOf(source)), planLinearUnits });
  assert.equal(planned.length, 1);
  const generated = envelope.renderRequest.comparisons.find((comparison) => comparison.kind === 'generatedProteinComparison');
  assert.deepEqual(generated.pairs, [
    { queryRecordIndex: 0, subjectRecordIndex: 2 }, { queryRecordIndex: 1, subjectRecordIndex: 2 }
  ]);
});
// OV-3532: the draft request of a drawing that is not shown (the target of a paste, a source of Find in other files)
// reads that drawing's own Similarity alignment plan and record translations, the ones its artifact slot keeps, never
// those of the drawing shown.
test('a hidden drawing\'s draft request carries its own alignment, and a hidden drawing without one carries none', async () => {
  const linearOf = (id) => {
    const drawing = withNewDrawingDefaults(state, createDrawingState(id, 'linear'));
    drawing.inputType.value = 'gb';
    drawing.linearSeqs.splice(0, Infinity,
      createLinearSeq({ uid: id, gb: state.inputFiles.registerFile(genbankFile(`${id}.gb`, [recordA])) }));
    Object.assign(drawing.form, { labels_mode: 'none' });
    return drawing;
  };
  /** A plan whose one record is its reference. */
  const planOf = (recordKey, groupId) => {
    const anchor = { recordKey, biologicalFeatureId: `${groupId}-f1`, sourceFeatureIndex: 0, stableFeatureSvgId: null };
    return { schema: 2, groupId, reference: anchor, records: [{ recordKey, status: 'reference', rationale: 'reference', anchor }] };
  };
  const aligned = linearOf('hidden-aligned');
  const unaligned = linearOf('hidden-unaligned');
  assert.notEqual(state.activeDrawingId.value, aligned.id);
  const alignedKey = (await projectOf(aligned)).envelope.renderRequest.records[0].recordKey;
  const slots = createArtifactSlotStore();
  slots.writeValues(aligned, {
    similarityAlignmentPlan: planOf(alignedKey, 'og-hidden'), linearRecordTranslations: [{ recordKey: alignedKey, x: 25, y: 0 }]
  });
  /** @param {ReturnType<typeof linearOf>} drawing */
  const layoutOf = async (drawing) => (await projectDraftRequest(state, drawing,
    { ...(await factsOf(drawing)), readOfDrawing: slots.readOfDrawing })).envelope.renderRequest.layout;
  // The shown drawing is aligned on a record neither hidden drawing draws.
  state.similarityAlignmentPlan.value = planOf('shown-record', 'og-shown');
  state.linearRecordTranslations.value = [{ recordKey: 'shown-record', x: 99, y: 0 }];
  try {
    const own = await layoutOf(aligned);
    assert.equal(own.similarityAlignment?.groupId, 'og-hidden', 'the hidden drawing\'s own plan');
    assert.deepEqual(own.recordTranslations, [{ recordKey: alignedKey, x: 25, y: 0 }]);
    const none = await layoutOf(unaligned);
    assert.equal(none.similarityAlignment ?? null, null, 'no plan of the shown drawing');
    assert.deepEqual(none.recordTranslations ?? [], []);
  } finally {
    state.similarityAlignmentPlan.value = null;
    state.linearRecordTranslations.value = [];
  }
});

test('OV-3001: the drawing Find in other files creates runs its LOSAT window pairs at Generate, without a Result', async () => {
  // PD-OI-123: "The figure is drawn by Generate." The created drawing's LOSAT pairs join drawn units (one per window),
  // which the Comparison controls cannot hold, so its comparison is preserved; Create chose to run it (Inherit), and
  // Inherit reads the comparison of the drawing's own request: the drawing has no Result and no committed Session.
  const { createLinearComparisonEdge } = await import('../../gbdraw/web/js/services/linear-comparisons.js');
  const intents = await import('../../gbdraw/web/js/services/imported-comparison-intent.js');
  const { getCommittedCanonicalSession } = await import('../../gbdraw/web/js/services/config.js');
  const source = withNewDrawingDefaults(state, createDrawingState('find-source', 'linear'));
  state.addDrawing(source, 'Find source', state.drawingTabs.value.length);
  installShownDrawing(source.id);
  source.inputType.value = 'gb';
  const window = (start, end) => ({ start, end, reverseComplement: false, column: null });
  source.linearSeqs.splice(0, Infinity,
    createLinearSeq({ uid: 'a', gb: state.inputFiles.registerFile(genbankFile('a.gb', [recordA])),
      windows: [window(101, 400), window(601, 900)] }),
    createLinearSeq({ uid: 'b', gb: state.inputFiles.registerFile(genbankFile('b.gb', [recordA])) }));
  Object.assign(source.form, { labels_mode: 'none' });
  source.losatProgram.value = 'blastp';
  source.losat.blastp.mode = 'pairwise';
  Object.assign(source.linearComparisonPlan, { mode: 'selected', defaultSource: 'losat',
    edges: [createLinearComparisonEdge({ queryUid: 'a', subjectUid: 'b', source: 'losat' })] });
  const planLinearUnits = async (payload) => ({ result: JSON.parse(await evaluatePython(`
import json
from gbdraw.web_support.linear_units import plan_linear_units
result = json.dumps(plan_linear_units(payload['records'], payload['pairs']))
`, payload)) });
  const sent = await projectDraftRequest(state, source, { ...(await factsOf(source)), planLinearUnits });
  const derived = { mode: 'linear', renderRequest: sent.envelope.renderRequest, returnedToAuto: [], notCarried: [],
    resourceSources: Object.fromEntries(Object.keys(sent.envelope.resources).map((id) => [id, id])) };
  const outcome = await drawingList.newDrawingFromRegion(source.id, { derived, sent }, 'search');
  assert.equal(outcome.status, 'ok');
  const made = state.drawingOf(outcome.drawingId);
  assert.equal(getCommittedCanonicalSession(), null, 'the created drawing has no Result');
  assert.equal(made.importedComparisonIntent.disposition, intents.IMPORTED_COMPARISON_DISPOSITIONS.PRESERVED_READ_ONLY);
  assert.equal(made.importedComparisonIntent.action, intents.IMPORTED_COMPARISON_ACTIONS.INHERIT, 'Create chose Inherit');
  assert.deepEqual(intents.importedComparisonExecution({ intent: made.importedComparisonIntent, draftResolution: null }),
    { ok: true, mode: 'inherit' });
  // Generate's request after Inherit: the draft request without a comparison of its own, then the inherited one.
  const candidate = structuredClone((await projectOf(made)).envelope);
  candidate.renderRequest.comparisons = [];
  const { source: saved } = made.importedComparisonIntent;
  intents.inheritSavedComparison({ candidate, source: saved,
    units: await intents.inheritUnitPlans({ candidate, source: saved, runHelper: planLinearUnits }) });
  const inherited = candidate.renderRequest.comparisons.find((comparison) => comparison.kind === 'generatedProteinComparison');
  assert.deepEqual(inherited.pairs, [
    { queryRecordIndex: 0, subjectRecordIndex: 2 }, { queryRecordIndex: 1, subjectRecordIndex: 2 }
  ]);
});
test('OV-3382: a drawing Find in other files creates with one window per record has an editable comparison', async () => {
  // Python derives the drawing (`locate_web_json`, LOSAT faked as `gbdraw locate`'s tests fake it); every record
  // draws one window, so the Comparison controls hold its LOSAT pairs and Generate runs them as the controls say.
  const intents = await import('../../gbdraw/web/js/services/imported-comparison-intent.js');
  const genomes = JSON.parse(await evaluatePython(`
import json, tempfile
from pathlib import Path
from tests.test_locate_command import _genomes
paths = _genomes(Path(tempfile.mkdtemp()))
result = json.dumps({name: paths[name].read_text() for name in ('ref', 'a', 'b')})
`, {}));
  const source = withNewDrawingDefaults(state, createDrawingState('find-editable', 'linear'));
  state.addDrawing(source, 'Find editable', state.drawingTabs.value.length);
  installShownDrawing(source.id);
  source.inputType.value = 'gb';
  source.linearSeqs.splice(0, Infinity, ...Object.entries(genomes).map(([name, text]) => createLinearSeq({
    uid: name, gb: state.inputFiles.registerFile(new File([text], `${name}.gb`, { type: 'text/plain', lastModified: 1 }))
  })));
  Object.assign(source.form, { labels_mode: 'none' });
  const sent = await projectOf(source);
  const reply = JSON.parse(await evaluatePython(`${STAGE}
from pathlib import Path
from gbdraw.comparisons.losat_fasta import fasta_text
from gbdraw.comparisons.losat_runtime import run_losat_search
from gbdraw.web_support.locate import locate_web_json
from tests.test_locate_command import _fake_losat
losat = _fake_losat(Path(directory))
def call(step, value):
    return json.loads(locate_web_json(
        json.dumps(payload['canonicalRequest']), json.dumps(paths), directory, json.dumps({'step': step, step: value})))
search = {'reference': {'recordKey': 'ref', 'windows': [{'start': 1501, 'end': 8100, 'reverseComplement': False}]},
          'targets': ['a', 'b'], 'program': 'tlosatn'}
outcomes = [{'fileKey': job['fileKey'], 'error': None,
             'text': run_losat_search('tlosatn', fasta_text(job['queryFasta']), fasta_text(job['subjectFasta']),
                                             losat_bin=losat)}
            for job in call('search', search)['jobs']]
plan = call('plan', {'search': search, 'outcomes': outcomes,
                     'options': {'evalue': 1e-2, 'bitscore': 50.0, 'identity': 0.0, 'alignmentLength': 0}})['plan']
kept = [{'fileKey': file['file_key'], 'column': item['window']['column'], 'start': item['window']['start'],
         'end': item['window']['end'], 'reverseComplement': item['window']['reverse_complement']}
        for file in plan['files'] for item in file['windows']]
result = json.dumps(call('drawing', {'plan': plan, 'choices': kept, 'labels': {}, 'adaptSizes': True}))
`, { canonicalRequest: sent.envelope.renderRequest, staged: await stagedFiles(sent.envelope.renderRequest, sent.envelope.resources) }));
  assert.equal(reply.status, 'derived', JSON.stringify(reply));
  const derived = reply.drawing;
  assert.ok(derived.renderRequest.records.every((record) => (record.windows ?? []).length <= 1), 'one window per record');
  const saved = derived.renderRequest.comparisons.find((comparison) => comparison.kind === 'generatedProteinComparison');
  assert.equal(saved.pairs.length, reply.pairs.length);
  assert.ok(saved.pairs.length > 0);

  const outcome = await drawingList.newDrawingFromRegion(source.id, { derived, sent }, 'search');
  assert.equal(outcome.status, 'ok');
  const made = state.drawingOf(outcome.drawingId);
  assert.equal(made.importedComparisonIntent.disposition, intents.IMPORTED_COMPARISON_DISPOSITIONS.EDITABLE);
  assert.deepEqual(intents.importedComparisonExecution({ intent: made.importedComparisonIntent, draftResolution: null }),
    { ok: true, mode: 'draft' }, 'Generate follows the Comparison controls');
  // The controls hold the saved window pairs as the Selected pairs, so the draft request runs those pairs.
  assert.equal(made.linearComparisonPlan.mode, 'selected');
  const uidOf = (index) => made.linearSeqs[index].uid;
  assert.deepEqual(
    made.linearComparisonPlan.edges.map((edge) => [edge.queryUid, edge.subjectUid, edge.source, edge.included]),
    saved.pairs.map((pair) => [uidOf(pair.queryRecordIndex), uidOf(pair.subjectRecordIndex), 'losat', true])
  );
  const generated = (await projectOf(made)).envelope.renderRequest.comparisons
    .find((comparison) => comparison.kind === 'generatedProteinComparison');
  assert.deepEqual(generated.pairs, saved.pairs);
});
// A Linear drawing with one card whose file holds two records: the card draws both.
const recordB = genbankRecord('recB', 900, [[51, 300, 'B1'], [501, 800, 'B2']], 'linear');
test('(a) regions of two records of one file are one Linear drawing bound to that one file', async () => {
  const source = withNewDrawingDefaults(state, createDrawingState('two-records', 'linear'));
  source.inputType.value = 'gb';
  const fileRef = state.inputFiles.registerFile(genbankFile('two.gb', [recordA, recordB]));
  source.linearSeqs.splice(0, Infinity, createLinearSeq({ uid: 'two', gb: fileRef }));
  Object.assign(source.form, { labels_mode: 'none' });
  const sent = await projectOf(source);
  // The card's records, as the request names them (`<card uid>:<record number>`).
  const regions = [{ recordKey: 'two:1', start: 101, end: 900 }, { recordKey: 'two:2', start: 1, end: 600 }];
  const { value: installed, registered } = await countingRegistrations(() => deriveAndInstall(source, regions));
  assert.equal(installed.made.mode, 'linear');
  assert.deepEqual(installed.prepared.repairs, []);
  assert.deepEqual(registered, [], 'no new entry in the file store');
  assert.deepEqual(installed.made.linearSeqs.map((row) => row.gb?.fileId), [fileRef.fileId, fileRef.fileId],
    'both records bound to the source drawing\'s one Web file');
  assert.equal(new Set(Object.values(installed.derived.resourceSources)).size, 1, 'both read the one sent resource');
  // The source's card drew its two records on one row; the region drawing draws
  // each record on a row of its own.
  assert.deepEqual(installed.derived.renderRequest.records.map((record) => record.presentation.gridRow), [null, null]);
  await assertRoundTrip(installed);
});

// OV-3532: the install of a derived drawing (New drawing from a region, Copy to a new drawing) writes none of its
// draft's alignment into the page: the plan and translations shown are the shown drawing's, which keeps them.
test('installing a Linear region drawing leaves the shown drawing\'s alignment plan and translations', async () => {
  const source = withNewDrawingDefaults(state, createDrawingState('aligned-source', 'linear'));
  source.inputType.value = 'gb';
  source.linearSeqs.splice(0, Infinity,
    createLinearSeq({ uid: 'one', gb: state.inputFiles.registerFile(genbankFile('one.gb', [recordB])) }));
  Object.assign(source.form, { labels_mode: 'none' });
  const sent = await projectOf(source);
  const { renderRequest, resources } = sent.envelope;
  const regions = [{ recordKey: renderRequest.records[0].recordKey, start: 51, end: 600 }];
  const { result: derived } = await deriveInPython({ canonicalRequest: renderRequest, resources, regions, adaptSizes: true, copy: NEW_DRAWING });
  const prepared = await prepareRegionDrawing({ derived, sent });
  const anchor = { recordKey: 'shown-record', biologicalFeatureId: 'f1', sourceFeatureIndex: 0, stableFeatureSvgId: null };
  const plan = { schema: 2, groupId: 'og-shown', reference: anchor,
    records: [{ recordKey: 'shown-record', status: 'reference', rationale: 'reference', anchor }] };
  state.similarityAlignmentPlan.value = plan;
  state.linearRecordTranslations.value = [{ recordKey: 'shown-record', x: 12, y: 0 }];
  try {
    installPreparedDrawing(createDrawingState('region-of-aligned', 'linear'), prepared);
    assert.strictEqual(state.similarityAlignmentPlan.value, plan);
    assert.deepEqual(state.linearRecordTranslations.value, [{ recordKey: 'shown-record', x: 12, y: 0 }]);
  } finally {
    state.similarityAlignmentPlan.value = null;
    state.linearRecordTranslations.value = [];
  }
});

// (e) A Linear record of 3 kb with a hand-set tick interval: Auto is 1 kb at
// 3 kb and 100 bp at 1.5 kb (`gbdraw/auto_sizes.py` `linear_tick_interval`),
// so the region drawing draws the interval at Auto and lists it as returned to
// Auto; with "Adapt sizes" off it keeps the hand-set interval.
const sizedRecord = genbankRecord('recS', 3000, [[101, 400, 'S1'], [1601, 2400, 'S2']], 'linear');
const sizedSource = (fileRef) => {
  const source = withNewDrawingDefaults(state, createDrawingState('sized', 'linear'));
  source.inputType.value = 'gb';
  source.linearSeqs.splice(0, Infinity, createLinearSeq({ uid: 'sized', gb: fileRef }));
  Object.assign(source.form, { labels_mode: 'none' });
  source.adv.scale_interval = 500;
  return source;
};
test('(e) a hand-set size whose Auto differs at the region\'s length returns to Auto; Adapt sizes off keeps it', async () => {
  const fileRef = state.inputFiles.registerFile(genbankFile('sized.gb', [sizedRecord]));
  const region = [{ recordKey: 'sized', start: 1, end: 1500 }];
  const adapted = await deriveAndInstall(sizedSource(fileRef), region, true, 'sized-adapted');
  assert.deepEqual(adapted.derived.returnedToAuto, [{ setting: 'objects.scale.interval', explicit: 500, auto: 100 }]);
  assert.equal(adapted.made.adv.scale_interval, null, 'the new drawing draws the interval at Auto');
  assert.equal(at(adapted.derived.renderRequest, '$.diagramOptions.configOverrides.objects.scale.interval').found, false);
  const kept = await deriveAndInstall(sizedSource(fileRef), region, false, 'sized-kept');
  assert.deepEqual(kept.derived.returnedToAuto, []);
  assert.equal(kept.made.adv.scale_interval, 500, 'Adapt sizes off keeps the hand-set interval');
});

/**
 * The records a Circular drawing draws once it is shown and its records are read (as Generate reads them): the record
 * ID each request record selects, in drawing order.
 * @param {object} drawing A drawing added to the project.
 */
const drawnCircularRecordIds = async (drawing) => {
  app.selectDrawing(drawing.id);
  await app.readShownRecords('circular');
  const { envelope } = await projectOf(drawing);
  return envelope.renderRequest.records.map((record) => record.selector?.value ?? record.selector?.index ?? null);
};
const threeRecords = ['recA', 'recB', 'recD'].map((name, index) => genbankRecord(name, 900 + index * 100, [[101, 400, `${name}1`]]));

// OV-3530: Python names the records of a Circular canvas by their place in the file; the drawing draws those, not every
// record of the file once per record.
test('OV-3530: a new Circular drawing of two whole records of a file of three draws those two', async () => {
  const source = circularSource(threeRecords, { multi_record_canvas: true });
  const { made, derived } = await deriveAndInstall(source, [
    { recordKey: 'record-1:1', start: 1, end: 900 }, { recordKey: 'record-1:3', start: 1, end: 1100 }
  ], true, 'circular-30');
  assert.equal(derived.mode, 'circular');
  state.addDrawing(made, 'OV-3530'); history.addMember(made.id);
  assert.deepEqual(await drawnCircularRecordIds(made), ['recA.1', 'recD.1']);
  app.selectDrawing(source.id);
});

/** The row of each drawn record of a Circular canvas drawing, in drawing order, as its draft request places them. */
const drawnCircularRows = async (drawing) => {
  const { envelope } = await projectOf(drawing);
  const positions = at(envelope.renderRequest, '$.layout.multiRecordPositions').value ?? [];
  return envelope.renderRequest.records.map((_record, index) => {
    const token = positions.find((position) => position.startsWith(`#${index + 1}@`));
    return token === undefined ? null : Number(token.split('@')[1]);
  });
};

// OV-3533: the whole records of one file copied to a Circular drawing read that one file as one File card, as the
// source drew them, so each record keeps the row the source drew it on (records #1 and #2 share the first row of a
// three-record canvas, #3 is on the second).
for (const [picked, sourceRows] of [[[1, 2], [1, 1]], [[1, 3], [1, 2]]]) {
  test(`OV-3533: a Circular copy of records #${picked.join(' and #')} of one file draws one card, each record on its source row`, async () => {
    const source = circularSource(threeRecords, { multi_record_canvas: true });
    await app.readShownRecords('circular');
    const all = await drawnCircularRows(source);
    assert.deepEqual(picked.map((number) => all[number - 1]), sourceRows, 'the source\'s rows');
    const { made } = await deriveAndInstall(source, picked.map((number) => (
      { recordKey: `record-1:${number}`, start: 1, end: 800 + number * 100 })), true, `circular-3${picked.join('')}`);
    state.addDrawing(made, `OV-3533 ${picked}`); history.addMember(made.id);
    await drawnCircularRecordIds(made);
    assert.equal(made.circularSources.length, 1, 'one File card');
    assert.deepEqual(await drawnCircularRows(made), sourceRows);
    app.selectDrawing(source.id);
  });
}

// OV-3583: a copy that keeps the source's settings carries its plot title as every other setting: its text and size
// (the request's options) and its position (the layout the request sets, which a drawing whose draft holds none takes,
// as at Load).
test('OV-3583: a Circular copy that keeps the settings draws the source\'s plot title, position and size', async () => {
  const source = circularSource(threeRecords, { multi_record_canvas: true, plot_title: '<i>Big</i> title' });
  source.adv.plot_title_font_size = 32;
  source.layoutPreferences.circular.multi.plotTitlePosition = 'bottom';
  const { made } = await deriveAndInstall(source, [
    { recordKey: 'record-1:1', start: 1, end: 900 }, { recordKey: 'record-1:2', start: 1, end: 1000 }
  ], true, 'circular-83');
  state.addDrawing(made, 'OV-3583'); history.addMember(made.id);
  assert.equal(made.form.plot_title, '<i>Big</i> title');
  assert.equal(made.layoutPreferences.circular.multi.plotTitlePosition, 'bottom');
  const { plotTitle, plotTitleFontSize, output } = (await projectOf(made)).envelope.renderRequest.diagramOptions;
  assert.deepEqual([plotTitle, plotTitleFontSize, output?.plotTitlePosition], ['<i>Big</i> title', 32, 'bottom']);
  app.selectDrawing(source.id);
});

// OV-3531: a CLI Session whose Circular canvas draws some records of one file (`--records_table`) names them by record
// ID over one shared resource; Load draws those records.
test('OV-3531: a stored Circular canvas of two records of a file of three draws those two at Load', async () => {
  const source = circularSource(threeRecords, { multi_record_canvas: true });
  const { envelope } = await projectOf(source);
  const resourceId = Object.keys(envelope.resources).find((id) => envelope.resources[id].kind === 'genbank');
  const renderRequest = structuredClone(envelope.renderRequest);
  renderRequest.records = ['recA.1', 'recD.1'].map((recordId, index) => ({
    ...envelope.renderRequest.records[0], recordKey: `record-${index + 1}`, cardinality: 'exactly_one',
    selector: { kind: 'recordId', value: recordId }, source: { kind: 'genbank', resourceId }
  }));
  const prepared = await prepareStoredDrawing({ mode: 'circular', renderRequest, resources: envelope.resources, sourceFiles: new Map() });
  assert.deepEqual(prepared.repairs, []);
  const made = createDrawingState('circular-31', prepared.mode);
  installPreparedDrawing(made, prepared);
  state.addDrawing(made, 'OV-3531'); history.addMember(made.id);
  assert.deepEqual(await drawnCircularRecordIds(made), ['recA.1', 'recD.1']);
  app.selectDrawing(source.id);
});

// OV-3534: the places of such a canvas (`--multi_record_position '#1@2' --multi_record_position '#2@1'`) name its
// records by the identity Load gives them (`<card uid>:<k>`, as the records it leaves off), so Load draws each record
// on the row the CLI drew it on.
test('OV-3534: a stored Circular canvas of two records of a file of three keeps their places at Load', async () => {
  const source = circularSource(threeRecords, { multi_record_canvas: true });
  const { envelope } = await projectOf(source);
  const resourceId = Object.keys(envelope.resources).find((id) => envelope.resources[id].kind === 'genbank');
  const renderRequest = structuredClone(envelope.renderRequest);
  renderRequest.records = ['recA.1', 'recD.1'].map((recordId, index) => ({
    ...envelope.renderRequest.records[0], recordKey: `record-${index + 1}`, cardinality: 'exactly_one',
    selector: { kind: 'recordId', value: recordId }, source: { kind: 'genbank', resourceId }
  }));
  renderRequest.layout = { ...renderRequest.layout, multiRecordPositions: ['#1@2', '#2@1'] };
  const prepared = await prepareStoredDrawing({ mode: 'circular', renderRequest, resources: envelope.resources, sourceFiles: new Map() });
  assert.deepEqual(prepared.repairs, []);
  const made = createDrawingState('circular-32', prepared.mode);
  installPreparedDrawing(made, prepared);
  state.addDrawing(made, 'OV-3534'); history.addMember(made.id);
  const [{ uid }] = made.circularSources;
  assert.deepEqual(await drawnCircularRecordIds(made), ['recA.1', 'recD.1']);
  // The card's read names the places of its drawn records by identity; Record Order lists its rows by row.
  assert.deepEqual(made.recordsOff, [`${uid}:2`]);
  assert.deepEqual(made.adv.multi_record_positions.filter(({ selector }) => !made.recordsOff.includes(selector)),
    [{ selector: `${uid}:3`, row: 1 }, { selector: `${uid}:1`, row: 2 }]);
  assert.deepEqual(await drawnCircularRows(made), [2, 1]);
  app.selectDrawing(source.id);
});

/**
 * The OV-3531 canvas (recA and recD of the file of recA, recB and recD, named by record ID, on rows 2 and 1) as a Load
 * installs it, added to the project and not read; the source drawing is shown again.
 */
const loadNamedCanvas = async (id) => {
  const source = circularSource(threeRecords, { multi_record_canvas: true });
  const { envelope } = await projectOf(source);
  const resourceId = Object.keys(envelope.resources).find((key) => envelope.resources[key].kind === 'genbank');
  const renderRequest = structuredClone(envelope.renderRequest);
  renderRequest.records = ['recA.1', 'recD.1'].map((recordId, index) => ({
    ...envelope.renderRequest.records[0], recordKey: `record-${index + 1}`, cardinality: 'exactly_one',
    selector: { kind: 'recordId', value: recordId }, source: { kind: 'genbank', resourceId }
  }));
  renderRequest.layout = { ...renderRequest.layout, multiRecordPositions: ['#1@2', '#2@1'] };
  const prepared = await prepareStoredDrawing({ mode: 'circular', renderRequest, resources: envelope.resources, sourceFiles: new Map() });
  assert.deepEqual(prepared.repairs, []);
  const made = createDrawingState(id, prepared.mode);
  installPreparedDrawing(made, prepared);
  state.addDrawing(made, id); history.addMember(made.id);
  app.selectDrawing(source.id);
  return made;
};
/** The record ID each request record of a drawing's draft request selects, in drawing order, as it is now. */
const projectedRecordIds = async (drawing) => (await projectOf(drawing)).envelope.renderRequest.records
  .map((record) => record.selector?.value ?? record.selector?.index ?? record.cardinality);
/** Reads the drawing's records as a read without its Record Order does (the region dialog's, D-15-205). */
const readWithoutRecordOrder = async (drawing) => {
  const inputs = circularSourceInputs(drawing.inputType.value, drawing.circularSources);
  const reads = await readCircularSourceRecords(inputs, (ref) => state.inputFiles.fileOf(ref));
  drawing.circularRecordList.value = reads.flatMap((read) => read.records);
  Object.assign(drawing.circularRecordDiscovery, { status: 'ready', error: '', inputType: drawing.inputType.value,
    sources: inputs.map(({ uid, primaryFile, pairedFile }) => ({ uid, primaryFile, pairedFile, error: '' })) });
};

// B1: every projection of the canvas draws what it draws, before any read and after a read that wrote no Record Order.
test('a Loaded canvas of named records projects only those records, on their rows, before and without its placement', async () => {
  const made = await loadNamedCanvas('circular-b1');
  assert.deepEqual(await projectedRecordIds(made), ['recA.1', 'recD.1'], 'before any read');
  assert.deepEqual(await drawnCircularRows(made), [2, 1]);
  await readWithoutRecordOrder(made);
  assert.deepEqual(await projectedRecordIds(made), ['recA.1', 'recD.1'], 'after a read that placed nothing');
  assert.deepEqual(await drawnCircularRows(made), [2, 1]);
});

test('the region dialog of a Loaded canvas offers only its named records', async () => {
  const made = await loadNamedCanvas('circular-b1-dialog');
  app.selectDrawing(made.id);
  await app.regionDrawings.open();
  assert.deepEqual(app.regionDrawings.dialog.rows.map((row) => row.caption), ['recA.1', 'recD.1']);
  app.regionDrawings.close();
});

// A Save of a drawing without a Result writes its draft request: its Load draws what the drawing drew.
test('the draft request of a Loaded canvas, Loaded again, draws its named records', async () => {
  const made = await loadNamedCanvas('circular-b1-save');
  const { envelope } = await projectOf(made);
  const prepared = await prepareStoredDrawing({ mode: 'circular', renderRequest: envelope.renderRequest, resources: envelope.resources, sourceFiles: new Map() });
  const again = createDrawingState('circular-b1-again', prepared.mode);
  installPreparedDrawing(again, prepared);
  state.addDrawing(again, 'again'); history.addMember(again.id);
  assert.deepEqual(await drawnCircularRecordIds(again), ['recA.1', 'recD.1']);
});

// B2: an Undo to a step before the first read brings back the named records with the records off they stand for.
// The discovery the restore runs writes no setting outside the step (R11): the named records stay, drawn alone.
test('an Undo of a step made before the read keeps the named records drawn alone, and its discovery places nothing', async () => {
  const made = await loadNamedCanvas('circular-b2');
  app.selectDrawing(made.id);
  const title = made.form.plot_title;
  await history.runUndoable('Change setting', () => { made.form.plot_title = 'Named'; return true; });
  await app.readShownRecords('circular');
  const [{ uid }] = made.circularSources;
  assert.deepEqual([...made.recordsOff], [`${uid}:2`], 'the read placed them');
  await history.undo();
  assert.equal(made.form.plot_title, title);
  assert.deepEqual(await projectedRecordIds(made), ['recA.1', 'recD.1'], 'the draft the step began with');
  assert.deepEqual(await drawnCircularRows(made), [2, 1]);
  // The read is still the drawing's: a Record Order that keeps the read (the discovery a restore runs) writes nothing.
  await app.refreshCircularRecordOrder({ automatic: true });
  assert.deepEqual([[...made.recordsOff], made.recordsNamed.map(({ uid: card }) => card)], [[], [uid]], 'nothing placed');
  assert.deepEqual(await drawnCircularRecordIds(made), ['recA.1', 'recD.1']);
  assert.deepEqual(await drawnCircularRows(made), [2, 1]);
});

// The screen shows what the figure draws: after an Undo across the first read, the Records list, the Record Order
// rows and the drawn count read the records the cards name, as the request does (`circularRecordsOff`).
test('after an Undo across the first read the Records list shows the records a card leaves out as OFF', async () => {
  const made = await loadNamedCanvas('circular-undo-list');
  app.selectDrawing(made.id);
  await history.runUndoable('Change setting', () => { made.form.plot_title = 'Listed'; return true; });
  await app.readShownRecords('circular');
  await history.undo();
  const [{ uid }] = made.circularSources;
  assert.deepEqual([...made.recordsOff], [], 'the Undo gave back the draft before the placement');
  assert.deepEqual([1, 2, 3].map((k) => app.recordSelection.isDrawn('circular', `${uid}:${k}`)), [true, false, true]);
  assert.equal(app.circularDrawnRecordCount.value, 2);
  // Turning recB ON there draws all three: the choice names every OFF record, the named records placed first.
  await app.recordSelection.setRecordsDrawn('circular', 'circular', [`${uid}:2`], true);
  assert.deepEqual([[...made.recordsOff], made.recordsNamed], [[], []]);
  assert.deepEqual(await projectedRecordIds(made), ['recA.1', 'recB.1', 'recD.1']);
});

// S1: Reset this drawing keeps which records are drawn (OV-1249), placed or not.
for (const readFirst of [false, true]) {
  test(`Reset this drawing keeps the named records of a Loaded canvas off (${readFirst ? 'after' : 'before'} its read)`, async () => {
    const made = await loadNamedCanvas(`circular-s1-${readFirst}`);
    app.selectDrawing(made.id);
    if (readFirst) await app.readShownRecords('circular');
    await app.resetShownDrawing();
    assert.deepEqual(await projectedRecordIds(made), ['recA.1', 'recD.1']);
    assert.deepEqual(await drawnCircularRecordIds(made), ['recA.1', 'recD.1']);
  });
}

// A Load of such a canvas reads no file: the records a card names are drawn alone from the card's own read, so a FASTA
// source, which only the Python loader lists (R4), leaves the Worker unconstructed (Runtime data flow).
test('a stored Circular canvas of some records of a FASTA file installs without the Worker', async () => {
  const drawing = installShownDrawing('circular');
  drawing.inputType.value = 'fasta';
  replaceCircularSources(drawing.slices.inputs, [createCircularSource({ uid: 'record-1' })]);
  bindCircularSourceFile(state.inputFiles, drawing.slices.inputs, 'record-1', 'fasta',
    new File(['>fa1\nACGTACGTAC\n>fa2\nACGTACGTAC\n>fa3\nACGTACGTAC\n'], 'three.fasta', { type: 'text/plain', lastModified: 1 }));
  const { envelope } = await projectOf(drawing);
  const renderRequest = structuredClone(envelope.renderRequest);
  assert.equal(renderRequest.records[0].source.kind, 'fasta');
  renderRequest.records = ['fa1', 'fa3'].map((recordId, index) => ({
    ...envelope.renderRequest.records[0], recordKey: `record-${index + 1}`, cardinality: 'exactly_one',
    selector: { kind: 'recordId', value: recordId }
  }));
  renderRequest.grouping = 'grid';
  const hooks = globalThis.__GBDRAW_TEST_HOOKS__;
  const helpers = [];
  globalThis.__GBDRAW_TEST_HOOKS__ = { ...hooks, onStructuralMetric: (metric) => {
    if (metric.name === 'diagramHelperRequest') helpers.push(metric.operation);
  } };
  try {
    const prepared = await prepareStoredDrawing({ mode: 'circular', renderRequest, resources: envelope.resources, sourceFiles: new Map() });
    const made = createDrawingState('circular-fasta', prepared.mode);
    installPreparedDrawing(made, prepared);
    assert.deepEqual(helpers, [], 'no Worker helper');
    assert.deepEqual(prepared.repairs, []);
    const [{ uid }] = made.circularSources;
    assert.deepEqual(made.recordsNamed.map((card) => [card.uid, card.named.map(({ selector }) => selector.value)]),
      [[uid, ['fa1', 'fa3']]], 'the card names the records it draws');
    const { envelope: draft } = await projectOf(made);
    assert.deepEqual(draft.renderRequest.records.map(({ cardinality, selector }) => [cardinality, selector?.value]),
      [['exactly_one', 'fa1'], ['exactly_one', 'fa3']], 'before any read, the draft draws those records alone');
    assert.deepEqual(helpers, [], 'no Worker helper');
  } finally {
    globalThis.__GBDRAW_TEST_HOOKS__ = hooks;
  }
});

const { ARTIFACT_SLOT_EMPTY, ARTIFACT_SLOT_KEYS, createArtifactSlot } = await import(
  '../../gbdraw/web/js/services/artifact-slot.js');
// D-24 (R15): Copy to another drawing projects the drawing it pastes into while another drawing is shown. The
// projection reads that drawing's Result-bound values and its own Similarity alignment from the slot that keeps them,
// so it is the projection the drawing has while shown, whatever the shown drawing holds (its own plan included).
/** A Linear plan and record translations for the drawing's one record, `seq-1`, named by its group. */
const alignmentOf = (groupId, x) => {
  const anchor = { recordKey: 'seq-1', biologicalFeatureId: `${groupId}-f1`, sourceFeatureIndex: 0, stableFeatureSvgId: null };
  return {
    similarityAlignmentPlan: { schema: 2, groupId, reference: anchor,
      records: [{ recordKey: 'seq-1', status: 'reference', rationale: 'reference', anchor }] },
    linearRecordTranslations: [{ recordKey: 'seq-1', x, y: 0 }]
  };
};
// A reader under which the projected drawing is the shown one.
const readAsShown = (_drawingId, _shownDrawingId, readShown) => readShown();
for (const mode of ['linear', 'circular']) {
  test(`a ${mode} drawing's draft request while not shown is its draft request while shown`, async () => {
    const drawing = mode === 'circular' ? circularSource([recordA]) : (() => {
      const linear = withNewDrawingDefaults(state, createDrawingState('kept-linear', 'linear'));
      linear.inputType.value = 'gb';
      linear.linearSeqs.splice(0, Infinity, createLinearSeq({ uid: 'seq-1', gb: state.inputFiles.registerFile(genbankFile('l.gb', [recordA])) }));
      return linear;
    })();
    drawing.deletedLegendEntries.value = [{ caption: 'tRNA', originalCaption: 'tRNA' }];
    state.results.value = [{ name: 'shown', content: '<svg xmlns="http://www.w3.org/2000/svg"/>' }];
    state.selectedResultIndex.value = 0;
    state.originalLegendOrder.value = ['CDS', 'tRNA'];
    if (mode === 'linear') Object.entries(alignmentOf('own', 5)).forEach(([key, value]) => { state[key].value = value; });
    const facts = await factsOf(drawing);
    const shown = (await projectDraftRequest(state, drawing, { ...facts, readOfDrawing: readAsShown })).envelope;
    // Another drawing is shown: every slot value of the state is that drawing's, as a switch installs them (an empty
    // one's, and for a Linear drawing a plan of another group); the drawing's own are kept in its slot.
    const kept = createArtifactSlot({
      drawing: { id: drawing.id, mode },
      values: Object.fromEntries(ARTIFACT_SLOT_KEYS.map((key) => [key, state[key].value])),
      legend: { originalOrder: [...state.originalLegendOrder.value], originalColors: {} }
    });
    ARTIFACT_SLOT_KEYS.forEach((key) => { state[key].value = ARTIFACT_SLOT_EMPTY[key](mode, state[key].value); });
    state.originalLegendOrder.value = [];
    if (mode === 'linear') Object.entries(alignmentOf('other', 40)).forEach(([key, value]) => { state[key].value = value; });
    const slots = createArtifactSlotStore();
    slots.putSlot(kept);
    const shownDrawingId = state.activeDrawingId.value;
    state.activeDrawingId.value = 'another-drawing';
    const notShown = (await projectDraftRequest(state, drawing, { ...facts, readOfDrawing: slots.readOfDrawing })).envelope;
    state.activeDrawingId.value = shownDrawingId;
    const withOtherValues = (await projectDraftRequest(state, drawing, { ...facts, readOfDrawing: readAsShown })).envelope;
    assert.notDeepEqual(withOtherValues.renderRequest, shown.renderRequest, 'the request reads the Result-bound values');
    if (mode === 'linear') {
      assert.equal(shown.renderRequest.layout.similarityAlignment.groupId, 'own');
      assert.equal(withOtherValues.renderRequest.layout.similarityAlignment.groupId, 'other', 'and the alignment');
    }
    assert.deepEqual(notShown.renderRequest, shown.renderRequest);
    assert.deepEqual(notShown.resources, shown.resources);
    ARTIFACT_SLOT_KEYS.forEach((key) => { state[key].value = ARTIFACT_SLOT_EMPTY[key](mode, state[key].value); });
  });
}

// A paste into an existing drawing (PD-OI-090 〔作成〕(4)): Python pastes the source's regions into the target's draft
// request; the Web installs only what the paste adds, and the target's draft request is then the one Python returned.
const STAGE_PASTE = `
import base64, json, os, tempfile
def stage(staged):
    directory = tempfile.mkdtemp()
    out = {}
    for index, (resource_id, item) in enumerate(staged.items()):
        path = os.path.join(directory, f'r{index}_{item["name"]}')
        with open(path, 'wb') as handle:
            handle.write(base64.b64decode(item['base64']))
        out[resource_id] = path
    return out
paths = stage(payload['staged'])
target_paths = stage(payload['targetStaged'])
directory = tempfile.mkdtemp()
`;
/** The Worker helper `deriveRegionDrawing` pasting into `targetSent`'s drawing, run by the real Python owner. */
const pasteInPython = async ({ sent, targetSent, regions, edits = 'edits', duplicates = 'skip' }) => JSON.parse(await evaluatePython(`${STAGE_PASTE}
from gbdraw.web_support.region_drawing import derive_web_region_drawing_json
copy = dict(payload['copy'], target={'renderRequest': payload['targetRequest'], 'resourcePaths': target_paths})
result = derive_web_region_drawing_json(
    json.dumps(payload['canonicalRequest']), json.dumps(paths), directory,
    json.dumps(payload['regions']), json.dumps(True), json.dumps(copy))
`, {
  canonicalRequest: sent.envelope.renderRequest, targetRequest: targetSent.envelope.renderRequest, regions,
  copy: { into: 'existing', edits, duplicates },
  staged: await stagedFiles(sent.envelope.renderRequest, sent.envelope.resources),
  targetStaged: await stagedFiles(targetSent.envelope.renderRequest, targetSent.envelope.resources)
}));
/** The resources of a paste's request: each one the bytes of the sent resource it reads, or the table Python wrote. */
const pastedResources = ({ pasted, sent, targetSent }) => ({
  ...Object.fromEntries(Object.entries(pasted.targetResourceSources).map(([id, from]) => [id, targetSent.envelope.resources[from]])),
  ...Object.fromEntries(Object.entries(pasted.resourceSources).map(([id, from]) => [id, sent.envelope.resources[from]])),
  ...Object.fromEntries(pasted.addedResources.map(({ resourceId, name, text }) => [resourceId, writtenTextResource(resourceId, name, text)]))
});
/** Pastes `regions` of `source` into `target`, installs the paste, and returns the reply and the requests. */
const pasteAndInstall = async (source, target, regions, choices = {}) => {
  const sent = await projectOf(source);
  const targetSent = await projectOf(target);
  const pasted = await pasteInPython({ sent, targetSent, regions, ...choices });
  assert.equal(pasted.status, 'pasted', JSON.stringify(pasted));
  installPastedRecords(target, await preparePastedRecords({ pasted, sent, targetSent }));
  return { pasted, sent, targetSent };
};
/**
 * `request` with each record named as `named` names the record at its place (its key, everywhere the request names
 * it, and its selector): a pasted Circular card takes a new uid in the target, so the target names the pasted records
 * by their identities there and by record ID, Python by keys of its own and by place in the file. The caller checks
 * that the records drawn are the same ones (`drawnCircularRecordIds`).
 */
const namedAs = (request, named) => {
  const keys = new Map(request.records.map(({ recordKey }, index) => [recordKey, named.records[index]?.recordKey ?? recordKey]));
  const renamed = JSON.parse(JSON.stringify(request), (_key, value) => (typeof value === 'string' && keys.has(value) ? keys.get(value) : value));
  renamed.records.forEach((record, index) => { record.selector = named.records[index]?.selector ?? record.selector; });
  return renamed;
};
/**
 * The target's draft request after the paste is the request Python returned, but at the paths of `open`; with
 * `sameRecords`, as the pasted records are named aside (`namedAs`).
 */
const assertPastedRequest = async (target, paste, open = [], { sameRecords = false } = {}) => {
  const { envelope } = await projectOf(target);
  const comparison = await compareCanonicalRenderRequests({
    expectedRequest: paste.pasted.renderRequest, expectedResources: pastedResources(paste),
    actualRequest: sameRecords ? namedAs(envelope.renderRequest, paste.pasted.renderRequest) : envelope.renderRequest,
    actualResources: envelope.resources
  });
  assert.deepEqual(comparison.differences.map(({ path }) => path), open, 'the target writes the pasted request');
};

// B1: a paste into a Loaded canvas sends Python its draft, which draws its named records alone.
test('a paste into a Loaded canvas that was never read keeps the records it leaves out', async () => {
  const target = await loadNamedCanvas('circular-b1-paste');
  const source = circularSource([genbankRecord('recC', 1500, [[101, 400, 'C1']])]);
  await pasteAndInstall(source, target, [{ recordKey: 'record-1', start: 1, end: 1500 }]);
  const before = await projectedRecordIds(target);
  assert.ok(before.includes('recA.1') && before.includes('recD.1') && !before.includes('recB.1'), JSON.stringify(before));
  const drawn = await drawnCircularRecordIds(target);
  assert.ok(!drawn.includes('recB.1') && drawn.includes('recA.1') && drawn.includes('recD.1'), JSON.stringify(drawn));
  app.selectDrawing(source.id);
});

// A pasted File card whose read failed keeps the records it names, under keys of the target (`<card uid>:<request
// key>`, which spell no identity): its records and their places collide with none of the target's, whose own named
// records also have the request keys `record-1` and `record-2`.
test('a paste whose card was not read names its records and their places apart from the target\'s', async () => {
  const target = await loadNamedCanvas('circular-c-paste');
  const pastedFile = circularSource(['recX', 'recY', 'recZ'].map((name, index) => genbankRecord(name, 800 + index * 100, [[101, 400, `${name}1`]])),
    { multi_record_canvas: true });
  const { envelope } = await projectOf(pastedFile);
  const resourceId = Object.keys(envelope.resources).find((key) => envelope.resources[key].kind === 'genbank');
  const renderRequest = structuredClone(envelope.renderRequest);
  renderRequest.records = [0, 2].map((index) => ({
    ...envelope.renderRequest.records[0], recordKey: `record-${index === 0 ? 1 : 2}`, cardinality: 'exactly_one',
    selector: { kind: 'recordIndex', index }, source: { kind: 'genbank', resourceId }
  }));
  renderRequest.layout = { ...renderRequest.layout, multiRecordPositions: ['#1@3', '#2@4'] };
  const prepared = await prepareStoredDrawing({ mode: 'circular', renderRequest, resources: envelope.resources, sourceFiles: new Map() });
  assert.deepEqual(prepared.repairs, []);
  installPastedRecords(target, { prepared, pastedRecordKeys: new Set(['record-1', 'record-2']), pastedCards: 1 });
  const { uid } = target.circularSources[1];
  assert.deepEqual(target.recordsNamed.map(({ uid: card, named }) => [card, named.map(({ recordKey }) => recordKey)]),
    [[target.circularSources[0].uid, ['record-1', 'record-2']], [uid, [`${uid}:record-1`, `${uid}:record-2`]]]);
  assert.deepEqual(target.adv.multi_record_positions.filter(({ selector }) => selector.startsWith(uid)),
    [{ selector: `${uid}:record-1`, row: 3 }, { selector: `${uid}:record-2`, row: 4 }]);
  // No key spells an identity of the card (`<uid>:<k>`) before its read names its records by identity.
  assert.deepEqual(target.recordsNamed[1].named.map(({ recordKey }) => recordKeyExpansion(recordKey, uid)), [null, null]);
  const keys = (await projectOf(target)).envelope.renderRequest.records.map(({ recordKey }) => recordKey);
  assert.equal(new Set(keys).size, keys.length, JSON.stringify(keys));
  assert.deepEqual(await projectedRecordIds(target), ['recA.1', 'recD.1', 0, 2]);
  app.selectDrawing(pastedFile.id);
});

test('a paste into a Linear drawing appends the pasted region with its edits; the target keeps its own', async () => {
  const source = await circularSourceWithLook();
  const { made: target } = await deriveAndInstall(source, [{ recordKey: 'record-1', start: 1, end: 300 }], true, 'linear-40');
  target.manualSpecificRules.splice(0, Infinity, { feat: 'CDS', qual: 'locus_tag', val: 'A1', color: '#00ff00', cap: 'Mine' });
  for (const key of Object.keys(target.featureOverrides)) delete target.featureOverrides[key];
  const ownRow = { ...target.linearSeqs[0] };
  const paste = await pasteAndInstall(source, target, [{ recordKey: 'record-1', start: 301, end: 800 }]);
  assert.deepEqual(paste.pasted.pastedRecordKeys, [target.linearSeqs[1].uid]);
  assert.deepEqual({ ...target.linearSeqs[0] }, ownRow, 'the target\'s own row');
  assert.deepEqual(Object.values(target.featureOverrides).map((row) => [row.recordKey, row.labelText]), [[target.linearSeqs[1].uid, 'kept']]);
  assert.deepEqual(target.manualSpecificRules.map(({ val, cap }) => [val, cap]), [['A1', 'Mine']], 'the target\'s color rules');
  await assertPastedRequest(target, paste);
});

test('a paste of records only brings no edit of the source', async () => {
  const source = await circularSourceWithLook();
  const { made: target } = await deriveAndInstall(source, [{ recordKey: 'record-1', start: 1, end: 300 }], true, 'linear-41');
  for (const key of Object.keys(target.featureOverrides)) delete target.featureOverrides[key];
  const paste = await pasteAndInstall(source, target, [{ recordKey: 'record-1', start: 301, end: 800 }], { edits: 'records' });
  assert.deepEqual(target.featureOverrides, {});
  await assertPastedRequest(target, paste);
});

test('a paste of whole records into a Circular drawing draws them after its own on a Multi-Record Canvas', async () => {
  const { made: target } = await deriveAndInstall(circularSource([genbankRecord('recC', 1500, [[101, 400, 'C1']])]),
    [{ recordKey: 'record-1', start: 1, end: 1500 }], true, 'circular-42');
  state.addDrawing(target, 'paste target'); history.addMember(target.id);
  await drawnCircularRecordIds(target);
  const source = circularSource(threeRecords, { multi_record_canvas: true });
  app.selectDrawing(source.id);
  const ownCard = { ...target.circularSources[0] };
  const paste = await pasteAndInstall(source, target, [
    { recordKey: 'record-1:1', start: 1, end: 900 }, { recordKey: 'record-1:3', start: 1, end: 1100 }
  ]);
  assert.deepEqual({ ...target.circularSources[0] }, ownCard, 'the target\'s own card');
  // The pasted records of one file are one File card (OV-3533), under a uid of its own.
  assert.equal(new Set(target.circularSources.map(({ uid }) => uid)).size, 2, 'the target\'s card and the pasted card');
  assert.equal(target.form.multi_record_canvas, true);
  // The target's own card reads a file of one record, which its request names without a selector.
  assert.deepEqual(await drawnCircularRecordIds(target), [null, 'recA.1', 'recD.1']);
  // Python places the pasted records on one new row after the target's own (#1@1, #2@2, #3@2); the request reader
  // names each place by the identity it gives the record, so the install keeps them (OV-3534).
  assert.deepEqual(await drawnCircularRows(target), [1, 2, 2]);
  await assertPastedRequest(target, paste, [], { sameRecords: true });
  app.selectDrawing(source.id);
});

// Review finding 1 of #2047: a paste keeps the target's own records of one file on the one resource its request names,
// so its File card, the records it leaves off and their places stay as they are; the pasted records of that file are
// a card of their own after it.
test('a paste into a Circular copy of records of a file keeps the target\'s card, its records off and its places', async () => {
  const sixRecords = [1, 2, 3, 4, 5, 6].map((number) => genbankRecord(`six${number}`, 800 + number * 100, [[101, 400, `S${number}`]]));
  const source = circularSource(sixRecords, { multi_record_canvas: true });
  const { made: target } = await deriveAndInstall(source, [1, 2].map((number) => (
    { recordKey: `record-1:${number}`, start: 1, end: 800 + number * 100 })), true, 'circular-46');
  state.addDrawing(target, 'paste six'); history.addMember(target.id);
  assert.deepEqual(await drawnCircularRecordIds(target), ['six1.1', 'six2.1']);
  const own = {
    cards: target.circularSources.map((card) => ({ ...card })), off: [...target.recordsOff],
    places: target.adv.multi_record_positions.map((place) => ({ ...place }))
  };
  assert.equal(own.cards.length, 1);
  app.selectDrawing(source.id);
  const paste = await pasteAndInstall(source, target, [{ recordKey: 'record-1:3', start: 1, end: 1100 }]);
  assert.deepEqual(target.circularSources.slice(0, 1).map((card) => ({ ...card })), own.cards, 'the target\'s own card');
  assert.equal(target.circularSources.length, 2, 'the pasted record\'s card after it');
  assert.deepEqual(target.recordsOff.filter((key) => key.startsWith(`${own.cards[0].uid}:`)), own.off, 'its records off');
  const ownSelectors = new Set(own.places.map(({ selector }) => selector));
  assert.deepEqual(target.adv.multi_record_positions.filter(({ selector }) => ownSelectors.has(selector)), own.places, 'its places');
  assert.deepEqual(await drawnCircularRecordIds(target), ['six1.1', 'six2.1', 'six3.1']);
  assert.deepEqual(await drawnCircularRows(target), [1, 1, 2]);
  await assertPastedRequest(target, paste, [], { sameRecords: true });
  app.selectDrawing(source.id);
});

test('a paste with the records\' edits brings the colors of the pasted features into the target\'s color rules', async () => {
  const source = await circularSourceWithLook();
  const ids = await featureIdsInPython((await projectOf(source)).envelope);
  const only = JSON.parse(await evaluatePython(`
import json
from gbdraw.features.ids import exact_value_pattern, feature_instance
result = json.dumps(exact_value_pattern(feature_instance(payload['id'], 'record-1')))
`, { id: ids['400'] }));
  source.manualSpecificRules.splice(0, Infinity, { feat: 'CDS', qual: 'hash', val: only, color: '#ff0000', cap: 'Only this' });
  const { made: target } = await deriveAndInstall(source, [{ recordKey: 'record-1', start: 1, end: 300 }], true, 'linear-43');
  const own = { feat: 'CDS', qual: 'locus_tag', val: 'A1', color: '#00ff00', cap: 'Mine' };
  target.manualSpecificRules.splice(0, Infinity, own);
  const paste = await pasteAndInstall(source, target, [{ recordKey: 'record-1', start: 301, end: 800 }]);
  assert.equal(paste.pasted.addedResources.length, 1, 'Python wrote the merged color table');
  assert.deepEqual(target.manualSpecificRules.map(({ color, cap }) => [color, cap]), [['#00ff00', 'Mine'], ['#ff0000', 'Only this']]);
  assert.deepEqual({ ...target.manualSpecificRules[0] }, own, 'the target\'s rule as it was (not read from the table)');
  await assertPastedRequest(target, paste);
  const recordsOnly = await deriveAndInstall(source, [{ recordKey: 'record-1', start: 1, end: 300 }], true, 'linear-44');
  recordsOnly.made.manualSpecificRules.splice(0, Infinity, own);
  await pasteAndInstall(source, recordsOnly.made, [{ recordKey: 'record-1', start: 301, end: 800 }], { edits: 'records' });
  assert.deepEqual(recordsOnly.made.manualSpecificRules.map(({ cap }) => cap), ['Mine']);
});

// The Worker's `deriveRegionDrawing`: it stages the payload's one resource table and gives Python the copy with the
// target's staged paths (`pasteTargetPaths`); here the real Python owner runs it.
/** History's writer of a drawing's artifact values (`writeArtifactValues`) for the drawing a paste shows: the page's. */
const writeShownArtifact = (drawingId, values) => {
  assert.equal(drawingId, state.activeDrawingId.value, 'the target is shown when the paste writes');
  Object.entries(values).forEach(([key, value]) => { state[key].value = value; });
};
const deriveAsWorker = async (payload) => {
  const references = stagedHelperReferences(DIAGRAM_HELPER_OPERATIONS.DERIVE_REGION_DRAWING, payload);
  const staged = JSON.parse(await evaluatePython(`${STAGE}
result = json.dumps(paths)
`, { staged: await stagedFiles(references, payload.resources, payload.resourceNames) }));
  const { copy, sourcePaths } = pasteTargetPaths(payload.copy, staged, {});
  return { result: JSON.parse(await evaluatePython(`
import json, tempfile
from gbdraw.web_support.region_drawing import derive_web_region_drawing_json
result = derive_web_region_drawing_json(
    json.dumps(payload['canonicalRequest']), json.dumps(payload['paths']), tempfile.mkdtemp(),
    json.dumps(payload['regions']), json.dumps(payload['adaptSizes']), json.dumps(payload['copy']))
`, { canonicalRequest: payload.canonicalRequest, paths: sourcePaths, regions: payload.regions, adaptSizes: payload.adaptSizes, copy })) };
};

test('Copy into an existing drawing: one History step of that drawing, shown; its Undo restores it; the source is unchanged', async () => {
  const source = await circularSourceWithLook();
  const { made: target } = await deriveAndInstall(source, [{ recordKey: 'record-1', start: 1, end: 300 }], true, 'linear-45');
  state.addDrawing(target, 'paste here'); history.addMember(target.id);
  app.selectDrawing(source.id);
  const sourceHash = hashOf(source.id);
  const targetHash = hashOf(target.id);
  const rowsBefore = target.linearSeqs.length;
  const derivations = [];
  const owner = createRegionDrawing({
    shownDrawingId: () => state.activeDrawingId.value,
    projectShownRequest: () => projectOf(state.activeDrawing()),
    deriveRegion: (payload) => { derivations.push(payload); return deriveAsWorker(payload); },
    newDrawingFromRegion: drawingList.newDrawingFromRegion,
    readRecordSources: async () => ({ mode: 'circular', cards: new Map([['record-1', [
      { sourceIndex: 0, selector: '#1', recordId: 'recA', recordLength: 1200 }]]]) }),
    resultFeatures: () => null,
    committedRecordKeyOf: () => null,
    pasteTargets: createPasteTargets({ tabs: () => state.drawingTabs.value, drawingOf: state.drawingOf,
      readRecords: async () => undefined, project: projectOf, show: app.selectDrawing, runUndoable: history.runUndoable,
      prepare: preparePastedRecords, install: installPastedRecords, writeArtifactValues: writeShownArtifact,
      endAlignmentWorkOf: () => {} })
  });
  await owner.open({ keys: ['record-1'], edit: { checked: true, kind: 'coordinates', start: '301', end: '800' } });
  await owner.setChoice({ target: target.id });
  assert.equal(owner.dialog.status, 'derived', owner.dialog.message);
  assert.deepEqual(owner.dialog.notCarried, ['Annotations of these records (1)']);
  // The target's resources are staged under `paste-target-<n>` IDs, each read by the name the target's own envelope
  // gives it (`committedResourceReadNameMap`), re-keyed to its staging ID.
  const pastePayload = derivations.at(-1);
  const targetNames = committedResourceReadNameMap((await projectOf(target)).envelope);
  const rekeyed = Object.entries(pastePayload.copy.target.resourceIds);
  assert.ok(rekeyed.length > 0 && rekeyed.every(([, stagingId]) => stagingId.startsWith('paste-target-')));
  assert.deepEqual(Object.fromEntries(rekeyed.map(([, stagingId]) => [stagingId, pastePayload.resourceNames[stagingId]])),
    Object.fromEntries(rekeyed.map(([resourceId, stagingId]) => [stagingId, targetNames[resourceId]])));
  assert.ok(rekeyed.every(([, stagingId]) => pastePayload.resourceNames[stagingId]), 'every target resource has its name');
  await owner.confirm();
  assert.equal(state.activeDrawingId.value, target.id, 'the target drawing is shown');
  assert.equal(target.linearSeqs.length, rowsBefore + 1, 'the region is appended');
  assert.equal(history.managerOf(target.id).getUndoCount(), 1, 'one step of the target drawing');
  assert.equal(history.timeline().undo[0]?.label, 'Copy to another drawing');
  assert.equal(hashOf(source.id), sourceHash, 'the source drawing is unchanged');
  await history.undo();
  assert.equal(hashOf(target.id), targetHash, 'Undo restores the drawing as it was');
  app.selectDrawing(source.id);
});

// Review finding 2 of #2047: a paste into a Linear drawing with a Similarity alignment installs the plan and record
// translations Python returns for the drawing (they name the pasted records too), through the per-drawing writer, in
// the drawing's History step; the shown drawing's own refs are never the target's before the switch (OV-3532).
test('a paste into an aligned Linear drawing installs the alignment Python extends to the pasted records', async () => {
  const { createArtifactSlot } = await import('../../gbdraw/web/js/services/artifact-slot.js');
  const source = await circularSourceWithLook();
  const { made: target } = await deriveAndInstall(source, [{ recordKey: 'record-1', start: 1, end: 300 }], true, 'linear-47');
  state.addDrawing(target, 'aligned target'); history.addMember(target.id);
  app.selectDrawing(target.id);
  const [{ uid: ownKey }] = target.linearSeqs;
  const anchor = { recordKey: ownKey, biologicalFeatureId: 'og-own-f1', sourceFeatureIndex: 0, stableFeatureSvgId: null };
  const own = {
    similarityAlignmentPlan: { schema: 2, groupId: 'og-own', reference: anchor,
      records: [{ recordKey: ownKey, status: 'reference', rationale: 'reference', anchor }] },
    linearRecordTranslations: [{ recordKey: ownKey, x: 30, y: 0 }]
  };
  await history.runUndoableArtifactReplacement('Align', () => {
    state.similarityAlignmentPlan.value = structuredClone(own.similarityAlignmentPlan);
    state.linearRecordTranslations.value = structuredClone(own.linearRecordTranslations);
    return true;
  });
  app.selectDrawing(source.id);
  assert.equal(state.similarityAlignmentPlan.value, null, 'the source shows no alignment');
  // The app keeps the target's alignment in its slot; the projection reads it there.
  const keptTarget = createArtifactSlot({ drawing: target, values: structuredClone(own) });
  const project = async (drawing) => projectDraftRequest(state, drawing, { ...(await factsOf(drawing)),
    readOfDrawing: (drawingId, shownId, readShown, readKept) => (drawingId === shownId ? readShown()
      : drawingId === target.id ? readKept(keptTarget) : undefined) });
  /** @type {[string, Record<string, unknown>][]} */
  const written = [];
  /** @type {string[]} */
  const ended = [];
  const owner = createRegionDrawing({
    shownDrawingId: () => state.activeDrawingId.value,
    projectShownRequest: () => projectOf(state.activeDrawing()),
    deriveRegion: deriveAsWorker,
    newDrawingFromRegion: drawingList.newDrawingFromRegion,
    readRecordSources: async () => ({ mode: 'circular', cards: new Map([['record-1', [
      { sourceIndex: 0, selector: '#1', recordId: 'recA', recordLength: 1200 }]]]) }),
    resultFeatures: () => null,
    committedRecordKeyOf: () => null,
    pasteTargets: createPasteTargets({ tabs: () => state.drawingTabs.value, drawingOf: state.drawingOf,
      readRecords: async () => undefined, project, show: app.selectDrawing, runUndoable: history.runUndoable,
      prepare: preparePastedRecords, install: installPastedRecords,
      writeArtifactValues: (drawingId, values) => {
        written.push([drawingId, values]);
        writeShownArtifact(drawingId, values);
      },
      endAlignmentWorkOf: (drawingId) => ended.push(drawingId) })
  });
  await owner.open({ keys: ['record-1'], edit: { checked: true, kind: 'coordinates', start: '301', end: '800' } });
  await owner.setChoice({ target: target.id });
  assert.equal(owner.dialog.status, 'derived', owner.dialog.message);
  await owner.confirm();
  assert.equal(state.activeDrawingId.value, target.id);
  const pastedKey = target.linearSeqs[1].uid;
  assert.deepEqual(written.map(([drawingId]) => drawingId), [target.id], 'one write, of the target');
  assert.deepEqual(ended, [target.id], 'the target\'s alignment work ends; its plan stays (delta review B1)');
  assert.equal(state.similarityAlignmentPlan.value?.groupId, 'og-own', 'the target keeps its group');
  assert.deepEqual(state.similarityAlignmentPlan.value.records.map(({ recordKey, status }) => [recordKey, status]),
    [[ownKey, 'reference'], [pastedKey, 'skipped']], 'the plan names the pasted record, drawn where it is');
  assert.deepEqual(state.linearRecordTranslations.value, [{ recordKey: ownKey, x: 30, y: 0 }, { recordKey: pastedKey, x: 0, y: 0 }]);
  // Generate and Save project the target: the plan covers every record it draws.
  const { layout } = (await projectOf(target)).envelope.renderRequest;
  assert.deepEqual(layout.similarityAlignment.records.map(({ recordKey }) => recordKey), [ownKey, pastedKey]);
  await history.undo();
  assert.deepEqual(state.similarityAlignmentPlan.value, own.similarityAlignmentPlan, 'Undo gives the target its plan back');
  assert.deepEqual(state.linearRecordTranslations.value, own.linearRecordTranslations);
  app.selectDrawing(source.id);
});
