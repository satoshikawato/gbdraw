// E1: each diagram mode keeps its own generated artifact. The History snapshot
// service captures and installs one mode's artifact slot by reference, key by
// key (`ARTIFACT_SLOT_KEYS`). The drawing's settings and editor intent stay in
// the drawing: the specific color rules, the file Legend captions, the Linear
// record orientations, the pending palette. A Linear drawing's alignment plan
// and record translations (OV-3532), its LOSAT evidence (D-221), and the count of
// feature edits its Generate removed (OV-3891) are its own artifact values.
import assert from 'node:assert/strict';
import { test } from 'node:test';
import { createHash } from 'node:crypto';
import { savedDrawingView } from './helpers/saved-drawing-view.mjs';
import { modeDrawing, shownLegendRowColorsReader } from './helpers/drawing-state.mjs';
import { readSavedSession } from './helpers/session-documents.mjs';

globalThis.window = { Vue: {
  ref: value => ({ value }), reactive: value => value, toRaw: value => value,
  computed: getter => ({ get value() { return getter(); } }), nextTick: async () => {}
} };
const { state } = await import('../../gbdraw/web/js/state.js');
await (await import('./helpers/drawing-state.mjs')).addStartLinearDrawing();
const { adoptCanonicalRenderArtifacts, canonicalRenderArtifactOwner, installShownDrawing } = await import('../../gbdraw/web/js/services/config.js');
const { createHistorySnapshotService } = await import('../../gbdraw/web/js/services/history-snapshot.js');
const {
  ARTIFACT_SLOT_ALIGNMENT_KEYS, ARTIFACT_SLOT_KEYS, ARTIFACT_SLOT_PALETTE_KEYS, artifactSlotAs, artifactSlotShowing, createArtifactSlot, createArtifactSlotStore, keptRequestArtifact, keptSetLegend
} = await import('../../gbdraw/web/js/services/artifact-slot.js');
const { createInputFileStore } = await import('../../gbdraw/web/js/services/history-files.js');
const { createDrawingSwitch } = await import('../../gbdraw/web/js/app/drawing-switch.js');
const { readdir, readFile } = await import('node:fs/promises');

const snapshots = createHistorySnapshotService({ state, registerFile: createInputFileStore().registerFile, currentResults: () => state.results.value });
snapshots.setGeneratedArtifactRuntimeOwner({
  capture: () => ({ canonical: canonicalRenderArtifactOwner.capture(), cli: 'circular helper files' }),
  restore: (runtime) => { canonicalRenderArtifactOwner.restore(runtime?.canonical ?? null); }
});

const SWAPPED = [
  'results', 'selectedResultIndex', 'featureCatalog', 'extractedFeatures', 'featureEditorStatus', 'biologicalFeatures',
  'featureRecordIds', 'orthogroups', 'featureOrthogroupIndex', 'collinearGroups', 'trackSlotResolvedGeometry',
  'annotationWarnings', 'featureIdentityNotices', 'featureEditRemovalCount', 'comparisonWarnings', 'labelFitReports', 'inputSummaries', 'lastRunInfo',
  'pairwiseMatchFactors',
  'editableLabels', 'generatedLegendPosition', 'generatedMultiRecordCanvas',
  'generatedCircularPlotTitlePosition', 'appliedPaletteName', 'appliedPaletteColors',
  // OV-3532: a Linear drawing's alignment plan, its Reset receipt and its record translations.
  'similarityAlignmentPlan', 'similarityAlignmentResetReceipt', 'linearRecordTranslations', 'originalSvgStroke',
  // D-221: the drawing's LOSAT evidence (D-197: with the manifest its LOSAT protein rows resolve in).
  'proteinIdentityManifest', 'losatCache', 'losatDerivedCache', 'losatCacheInfo', 'legacyProteinRawCandidates',
  'legacyProteinDerivedEvidence', 'losatNamedKeys'
];
// Draft and project state that sits in today's owner set or beside it.
const KEPT = [
  'pendingPaletteName', 'pendingPaletteColors', 'legendEntries', 'deletedLegendEntries',
  // The slot carries the generated Legend inventory and colors beside its values (`legend`).
  'originalLegendOrder', 'originalLegendColors'
];

// The kept members of the app state and of the shown mode's drawing.
const memberOf = (key) => (Object.hasOwn(state, key) ? state : state.activeDrawing())[key];

const fillCircularArtifact = async () => {
  const saved = await readSavedSession(new Blob([await readFile('gbdraw/web/gallery/sessions/HmmtDNA_basic_circular.gbdraw')]));
  const canonical = savedDrawingView(saved, saved.ui.activeDrawingId);
  adoptCanonicalRenderArtifacts(canonical, { adoptOwnedRequest: true, conservationPairs: new Set(['["s","q"]']) });
  const values = {
    results: [{ name: 'a.svg', content: '<svg id="a"/>' }, { name: 'b.svg', content: '<svg id="b"/>' }],
    selectedResultIndex: 1, featureCatalog: { schema: 5, items: [] }, extractedFeatures: [{ id: 'f1' }],
    featureEditorStatus: { status: 'failed', error: [{ text: 'recovery failed' }] },
    biologicalFeatures: [{ id: 'b1' }], featureRecordIds: ['r1'], orthogroups: [{ id: 'og1' }],
    featureOrthogroupIndex: new Map([['f1', 'og1']]), collinearGroups: [{ id: 'c1' }],
    trackSlotResolvedGeometry: { slots: [] }, annotationWarnings: [{ code: 'w' }],
    featureIdentityNotices: [{ status: 'dormant' }], featureEditRemovalCount: 2, comparisonWarnings: [{ code: 'c' }],
    labelFitReports: [{ resultIndex: 0, resultName: 'a.svg', report: { drawn: true }, rowToken: null }],
    inputSummaries: [{ resultIndex: 0, resultName: 'a.svg', lines: ['Record r1 (a.gb), record 1 of 1, 8 bp: drew 0 features.'], warnings: [] }],
    lastRunInfo: { invocation: { mode: 'circular' } }, pairwiseMatchFactors: { p1: 1.5 },
    editableLabels: [{ key: 'l1' }], generatedLegendPosition: 'right',
    generatedMultiRecordCanvas: true, generatedCircularPlotTitlePosition: 'top',
    appliedPaletteName: 'tableau', appliedPaletteColors: { CDS: '#111111' },
    similarityAlignmentPlan: { groupId: 'g' }, similarityAlignmentResetReceipt: null,
    linearRecordTranslations: [{ recordKey: 'r', x: 1, y: 2 }],
    originalSvgStroke: { color: '#000000', width: 1 },
    proteinIdentityManifest: { schema: 2, proteinSets: {}, recordAnalyses: {}, recordInstances: {} },
    losatCache: new Map([['k', {}]]), losatDerivedCache: new Map([['d', {}]]), losatCacheInfo: [{ key: 'k', edgeKey: 'e' }],
    legacyProteinRawCandidates: { schema: 1, entries: [] }, legacyProteinDerivedEvidence: { schema: 1, entries: [] },
    losatNamedKeys: new Set(['k', 'd'])
  };
  Object.entries(values).forEach(([key, value]) => { state[key].value = value; });
  state.generatedDrawingId.value = modeDrawing(state, 'circular').id; // the displayed artifact is Circular's
  const kept = {
    pendingPaletteName: 'pending', pendingPaletteColors: { CDS: '#222222' }, legendEntries: [{ caption: 'CDS' }],
    deletedLegendEntries: [{ caption: 'gene' }]
  };
  const legend = { originalOrder: ['CDS', 'tRNA'], originalColors: { CDS: '#111111' } };
  state.originalLegendOrder.value = legend.originalOrder;
  state.originalLegendColors.value = legend.originalColors;
  Object.entries(kept).forEach(([key, value]) => { memberOf(key).value = value; });
  state.activeDrawing().manualSpecificRules.splice(0, state.activeDrawing().manualSpecificRules.length, { qual: 'product', val: 'x', color: '#333333', cap: 'X' });
  modeDrawing(state, 'linear').linearSeqs.splice(0, modeDrawing(state, 'linear').linearSeqs.length, { uid: 'seq-1', region_reverse: true, windows: [] });
  return { values, kept, legend };
};

test('the artifact slot names exactly the displayed-Result part of the generated artifact', () => {
  assert.deepEqual([...ARTIFACT_SLOT_KEYS].sort(), [...SWAPPED].sort());
  KEPT.forEach((key) => assert.ok(!ARTIFACT_SLOT_KEYS.includes(key), `${key} is draft or project state`));
});

test('an empty slot clears only the artifact, and the captured slot comes back by reference', async () => {
  const { values, kept, legend } = await fillCircularArtifact();
  const committed = canonicalRenderArtifactOwner.capture();
  const rules = [...state.activeDrawing().manualSpecificRules];

  const circular = snapshots.captureArtifactSlot();
  assert.ok(Object.isFrozen(circular));
  // The page holds no record sequences: Python reads them on demand (D5), so a slot keeps none.
  assert.deepEqual(Object.keys(circular).sort(), ['drawingId', 'legend', 'retainedBytes', 'runtimeState', 'transportIdentity', 'values']);
  assert.deepEqual(circular.legend.originalOrder, ['CDS', 'tRNA']);
  assert.strictEqual(circular.legend.originalColors, legend.originalColors);
  snapshots.installArtifactSlot(createArtifactSlot({ drawing: modeDrawing(state, 'linear'), values: {} }), { drawing: modeDrawing(state, 'linear') });

  // The arriving empty Linear slot: no Result, its own mode, no committed Session.
  assert.deepEqual(state.results.value, []);
  assert.equal(state.selectedResultIndex.value, 0);
  assert.equal(state.featureCatalog.value, null);
  assert.equal(state.featureEditRemovalCount.value, 0, 'the arriving drawing reports no removal of another drawing\'s Generate (OV-3891)');
  assert.equal(state.generatedDrawingId.value, 'linear');
  assert.equal(canonicalRenderArtifactOwner.capture().committedCanonicalSession, null);
  assert.equal(canonicalRenderArtifactOwner.capture().conservationPairs.size, 0);
  // An empty slot keeps the applied palette: it has no Result to project.
  assert.equal(state.appliedPaletteName.value, 'tableau');
  assert.strictEqual(state.appliedPaletteColors.value, values.appliedPaletteColors);
  assert.deepEqual(state.originalLegendOrder.value, []);
  assert.deepEqual(state.originalLegendColors.value, {});
  // The empty slot's LOSAT evidence is fresh and empty (D-221).
  assert.deepEqual([state.losatCacheInfo.value, [...state.losatCache.value], [...state.losatDerivedCache.value], [...state.losatNamedKeys.value]],
    [[], [], [], []]);
  // Draft and project state stays.
  Object.entries(kept).forEach(([key, value]) => assert.strictEqual(memberOf(key).value, value, key));
  assert.deepEqual(state.activeDrawing().manualSpecificRules, rules);
  assert.equal(modeDrawing(state, 'linear').linearSeqs[0].region_reverse, true);

  // The displayed artifact is the Linear drawing's now (its mode is linear; the test installs it without a switch).
  const linear = snapshots.captureArtifactSlot();
  snapshots.installArtifactSlot(circular, { drawing: modeDrawing(state, 'circular') });
  SWAPPED.forEach((key) => assert.strictEqual(state[key].value, values[key], key));
  assert.deepEqual(state.originalLegendOrder.value, legend.originalOrder);
  assert.strictEqual(state.originalLegendColors.value, legend.originalColors);
  assert.strictEqual(canonicalRenderArtifactOwner.capture().committedCanonicalSession, committed.committedCanonicalSession);
  assert.strictEqual(canonicalRenderArtifactOwner.capture().activeSessionResourceTable, committed.activeSessionResourceTable);
  // D-15-124: the request's conservation hash pairs wait in its slot with it.
  assert.strictEqual(canonicalRenderArtifactOwner.capture().conservationPairs, committed.conservationPairs);
  assert.deepEqual([...committed.conservationPairs], ['["s","q"]']);
  Object.entries(kept).forEach(([key, value]) => assert.strictEqual(memberOf(key).value, value, key));

  // The Linear slot captured while empty installs as empty again.
  snapshots.installArtifactSlot(linear, { drawing: modeDrawing(state, 'linear') });
  assert.deepEqual(state.results.value, []);
  assert.equal(state.generatedDrawingId.value, 'linear');
});

test('installing a slot of another drawing is refused', async () => {
  await fillCircularArtifact();
  const circular = snapshots.captureArtifactSlot();
  assert.equal(circular.drawingId, state.activeDrawing().id, 'the slot is of the drawing it was captured for');
  assert.throws(() => snapshots.installArtifactSlot(circular, { drawing: modeDrawing(state, 'linear') }),
    (error) => error.code === 'RESULT_INVALID' && error.context.reason === 'DRAWING_MISMATCH'
      && error.context.artifactDrawingId === 'circular' && error.context.drawingId === 'linear');
});

// OV-104 (PD-OI-052): decoration continuity throws on a mode change
// (`tests/web/composition-layout.test.mjs`). The app reads the displayed mode's
// Results for it (`legend-layout.js`), so after a switch to a mode without a
// Result a Generate finds no other mode's Result to carry moves from.
test('a Generate after a switch reads no decoration of the other mode\'s Result', async () => {
  const { captureDecorationContinuity } = await import('../../gbdraw/web/js/app/legend-layout/decoration-continuity.js');
  const { values } = await fillCircularArtifact();
  const circular = snapshots.captureArtifactSlot();
  snapshots.installArtifactSlot(createArtifactSlot({ drawing: modeDrawing(state, 'linear'), values: {} }), { drawing: modeDrawing(state, 'linear') });
  const capture = () => captureDecorationContinuity({
    canonical: { renderRequest: { mode: 'linear', records: [] }, resources: {} },
    results: state.results.value,
    catalog: state.featureCatalog.value,
    mountedSvg: null,
    selectedResultIndex: state.selectedResultIndex.value,
    projectRecordIdentity: () => assert.fail('no Result of the other mode reaches continuity')
  });
  assert.equal(capture(), null);
  snapshots.installArtifactSlot(circular, { drawing: modeDrawing(state, 'circular') });
  assert.strictEqual(state.results.value, values.results);
});

// REVIEW-1 P3: a History step reads its alignment Reset receipt against the
// committed Session of its drawing's artifact before anything is applied, so a
// receipt that does not bind it leaves the drawing and its artifact as they
// were. A step is always of the shown drawing (PD-OI-090), and a step of a
// drawing that is not shown is refused.
test('a step whose alignment receipt does not bind fails before anything is applied', async () => {
  const { values } = await fillCircularArtifact();
  installShownDrawing('circular');
  const prefix = state.activeDrawing().form.prefix;
  await assert.rejects(snapshots.drawingHistory('circular').applyIntent(
    {
      config: { form: { ...state.activeDrawing().form, prefix: 'not applied' } },
      alignmentState: { receipt: { binding: 'stale', directions: [], referenceDeltaX: null }, plan: null }
    },
    { changes: [{ path: ['config', 'form', 'prefix'] }, { path: ['alignmentState', 'receipt'] }] }
  ), /ALIGNMENT_RESET_EVIDENCE|receipt/i);
  assert.equal(state.activeDrawing().form.prefix, prefix);
  assert.strictEqual(state.results.value, values.results);
});

// Review alignment compares its mode's own Result whichever mode is shown (OV-622, D-45).
test('a value of a drawing\'s artifact is read from the shown one, or from the slot that keeps it', async () => {
  const linearResult = { name: 'linear.svg' };
  const otherLinearResult = { name: 'other.svg' };
  const circularResult = { name: 'circular.svg' };
  const kept = createArtifactSlot({ drawing: modeDrawing(state, 'linear'), values: { results: [otherLinearResult, linearResult], selectedResultIndex: 1 } });
  assert.equal(kept.drawingId, 'linear');
  assert.equal(Object.hasOwn(kept.values, 'generatedMode'), false, 'the slot names its drawing by ID only');
  const slots = createArtifactSlotStore();
  slots.replaceLoaded([kept]);
  /** @param {'circular' | 'linear'} id @param {'circular' | 'linear'} shownId @param {unknown} shown */
  const selected = (id, shownId, shown) => slots.readOfDrawing(id, shownId, () => shown,
    (slot) => slot.values.results[slot.values.selectedResultIndex]);
  assert.equal(selected('linear', 'linear', linearResult), linearResult);
  assert.equal(selected('linear', 'circular', circularResult), linearResult);
  assert.equal(selected('circular', 'linear', linearResult), undefined);
});

// REVIEW-1 L1: a drawing with no slot captures a null applied palette (the
// empty slot's "keep the displayed palette"). Restored while that drawing is
// shown, the null keeps the displayed palette, as it does while it is hidden;
// it does not fall back to the drawing's draft palette.
test('a null applied palette restored in the shown drawing keeps the displayed palette', async () => {
  const { applyUiStateData } = await import('../../gbdraw/web/js/services/config.js');
  const service = createHistorySnapshotService({ state, registerFile: createInputFileStore().registerFile, currentResults: () => state.results.value, applyUiStateData });
  installShownDrawing('circular');
  const drawing = modeDrawing(state, 'circular');
  const draftPalette = drawing.selectedPalette.value;
  drawing.selectedPalette.value = 'draft-palette';
  state.appliedPaletteName.value = 'displayed-palette';
  try {
    await service.drawingHistory('circular').applyIntent(
      { ui: { appliedPaletteName: null, appliedPaletteColors: null } },
      { changes: [{ path: ['ui', 'appliedPaletteName'] }] }
    );
    assert.equal(state.appliedPaletteName.value, 'displayed-palette');
    await service.drawingHistory('circular').applyIntent(
      { ui: { appliedPaletteName: 'kept-palette', appliedPaletteColors: null } },
      { changes: [{ path: ['ui', 'appliedPaletteName'] }] }
    );
    assert.equal(state.appliedPaletteName.value, 'kept-palette', 'a captured palette is restored');
  } finally {
    drawing.selectedPalette.value = draftPalette;
  }
});

// REVIEW-1 M1: one store keeps the hidden drawings' artifacts, and only its
// named operations change it; an entry's key is its slot's drawing.
// OV-3732: Duplicate's slot shares its source's artifact but its Results,
// which are copies with records of their own. A held figure shows
// at the displayed Result index, clamped to its Results.
test('a copied slot holds copies of its Results; a held figure keeps the displayed index', () => {
  const results = [{ name: 'a.svg', content: '<svg/>' }, { name: 'b.svg', content: '<svg/>' }];
  const source = createArtifactSlot({ drawing: { id: 'd1', mode: 'linear' }, values: { results, selectedResultIndex: 1 } });
  /** @type {unknown[][]} */
  const copied = [];
  const copy = artifactSlotAs(source, { id: 'd2', mode: 'linear' }, {
    copyResults: (sources) => sources.map((result) => ({ ...result, copy: true })),
    copyRecords: (sources, copies) => { copied.push([sources, copies]); }
  });
  assert.equal(copy.drawingId, 'd2');
  assert.deepEqual(copy.values.results, results.map((result) => ({ ...result, copy: true })));
  assert.deepEqual(copied, [[results, copy.values.results]], 'the records follow the copies');
  assert.equal(copy.values.selectedResultIndex, 1);
  const shownAt = (selectedResultIndex) => createArtifactSlot({ drawing: { id: 'd1', mode: 'linear' }, values: { selectedResultIndex } });
  assert.equal(artifactSlotShowing(source, { id: 'd1', mode: 'linear' }, shownAt(5)).values.selectedResultIndex, 1, 'clamped');
  assert.equal(artifactSlotShowing(source, { id: 'd1', mode: 'linear' }, shownAt(0)).values.selectedResultIndex, 0);
  assert.equal(artifactSlotShowing(source, { id: 'd1', mode: 'linear' }, shownAt(0)).values.results, results, 'by reference');
});

// A held figure is its slot's, but the values the restored intent owns are
// the shown drawing's: a live edit in a later open step may have written its
// own into the slot (a Default colors pick, a record drag's drop).
test('a held figure shows with the palette and alignment state the restored intent left', () => {
  const drawing = { id: 'd1', mode: 'linear' };
  const results = [{ name: 'a.svg', content: '<svg/>' }];
  const intentKeys = [...ARTIFACT_SLOT_PALETTE_KEYS, ...ARTIFACT_SLOT_ALIGNMENT_KEYS];
  assert.deepEqual(intentKeys.filter((key) => !ARTIFACT_SLOT_KEYS.includes(key)), [], 'every key is a slot key');
  const held = createArtifactSlot({ drawing, values: {
    results, lastRunInfo: { held: true },
    ...Object.fromEntries(intentKeys.map((key) => [key, { held: key }]))
  } });
  const restored = Object.fromEntries(intentKeys.map((key) => [key, { restored: key }]));
  const shown = createArtifactSlot({ drawing, values: { results: [], lastRunInfo: { shown: true }, ...restored } });
  const showing = artifactSlotShowing(held, drawing, shown);
  intentKeys.forEach((key) => assert.equal(showing.values[key], restored[key], `${key} as the intent restore left it`));
  assert.equal(showing.values.results, results, 'the figure is the slot\'s');
  assert.deepEqual(showing.values.lastRunInfo, { held: true }, 'and so is what it was drawn with');
});

test('the slot store keeps a hidden drawing\'s artifact through its named operations', async () => {
  const circular = modeDrawing(state, 'circular');
  const linear = modeDrawing(state, 'linear');
  const store = createArtifactSlotStore();
  const circularSlot = createArtifactSlot({ drawing: circular, values: { results: [{ name: 'c.svg' }] }, legend: { originalOrder: ['CDS'], originalColors: {} } });
  assert.deepEqual(circularSlot.legend.originalOrder, ['CDS']);
  assert.equal(store.swap(circularSlot, 'linear'), null, 'a drawing with no artifact yet has no slot');
  assert.deepEqual(store.kept(), [circularSlot]);
  const linearSlot = createArtifactSlot({ drawing: linear, values: { results: [{ name: 'l.svg' }] } });
  assert.strictEqual(store.swap(linearSlot, 'circular'), circularSlot, 'the arriving slot, by reference');
  assert.deepEqual(store.kept(), [linearSlot], 'the shown drawing has no slot');
  const before = store.snapshot();
  store.writeValues(linear, { appliedPaletteName: 'Pastel' });
  const written = store.kept()[0];
  assert.equal(written.drawingId, 'linear');
  assert.equal(written.values.appliedPaletteName, 'Pastel');
  assert.strictEqual(written.values.results, linearSlot.values.results, 'the other values stay by reference');
  store.writeValues(circular, { appliedPaletteName: 'Vivid' });
  assert.deepEqual(store.kept().map((slot) => slot.drawingId), ['linear', 'circular'], 'an empty slot takes the values');
  store.replaceLoaded([]);
  assert.deepEqual(store.kept(), []);
  store.restore(before);
  assert.deepEqual(store.kept(), [linearSlot]);
  assert.ok(Object.isFrozen(store.kept()));
});

// OV-111: a label rerender installs through the artifact owner of the drawing
// whose Result it draws again, which may differ from the drawing shown (a Load
// can show Circular with the Linear artifact displayed); the artifact of
// another drawing is refused and keeps its values.
test('a rerender lands in the artifact of its Result\'s drawing', async () => {
  await fillCircularArtifact();
  const before = { results: state.results.value, featureCatalog: state.featureCatalog.value };
  const redrawn = {
    featureCatalog: { schema: 5, items: [{ id: 'redrawn' }] }, extractedFeatures: [{ id: 'f2' }],
    biologicalFeatures: [{ id: 'b2' }], results: [{ name: 'a.svg', content: '<svg id="a2"/>' }],
    labelFitReports: [],
    // The input summary the rerender drew replaces the Generate's (it draws the live Feature visibility).
    inputSummaries: [{ resultIndex: 0, resultName: 'a.svg', lines: ['redrawn'], warnings: [] }]
  };
  /** @type {unknown[][]} */
  const installed = [];
  const installResults = (/** @type {unknown[]} */ results) => { installed.push(results); state.results.value = results; };
  assert.throws(() => snapshots.installRedrawnArtifact('linear', redrawn, { installResults }),
    (error) => error.code === 'RESULT_INVALID' && error.context.reason === 'DRAWING_MISMATCH'
      && error.context.drawingId === 'linear' && error.context.artifactDrawingId === 'circular');
  assert.deepEqual(installed, []);
  assert.strictEqual(state.results.value, before.results);
  assert.strictEqual(state.featureCatalog.value, before.featureCatalog);

  snapshots.installRedrawnArtifact('circular', redrawn, { installResults });
  assert.deepEqual(installed, [redrawn.results], 'the Results commit through the caller');
  for (const key of ['featureCatalog', 'extractedFeatures', 'biologicalFeatures', 'labelFitReports', 'inputSummaries']) {
    assert.strictEqual(state[key].value, redrawn[key], key);
  }
});

// U7 (R1): each capture of the Results (an artifact slot, a generated
// artifact's owner set, a History checkpoint) reads them through the preview
// owner's `currentResults`, which writes the displayed Result's edits first.
test('the slot, owner-set and checkpoint captures read the Results through currentResults', async () => {
  const written = [{ name: 'shown.svg', content: '<svg id="written"></svg>' }];
  let reads = 0;
  const service = createHistorySnapshotService({
    state, registerFile: createInputFileStore().registerFile, currentResults: () => { reads += 1; return written; }
  });
  assert.equal(service.captureArtifactSlot().values.results, written);
  assert.equal(service.captureGeneratedArtifactOwnerSet(state.activeDrawing()).results, written);
  const checkpoint = await service.drawingHistory(state.activeDrawingId.value).buildCheckpoint();
  assert.deepEqual(checkpoint.results, [{ name: 'shown.svg', content: '<svg id="written"></svg>' }]);
  assert.equal(reads, 3);
});

// OV-2210: a drawing's LOSAT cache-info rows sit in its owner set (D-221), and
// the transport identity names them by reference. A pass over them that
// changes no row (a Linear file change filters its pairs out of an empty list)
// keeps the array, so the shown drawing's Result keeps its fingerprint and an
// unchanged Generate there records no step.
test('a pass over the LOSAT rows that changes none keeps the shown artifact\'s transport identity', async () => {
  await fillCircularArtifact();
  const drawingId = state.activeDrawing().id;
  state.losatCacheInfo.value = [{ key: 'k', filename: 'pair.tsv', display: true }];
  snapshots.setGeneratedArtifactIdentity({ schema: 1, algorithm: 'SHA-256', fingerprint: 'b'.repeat(64), retainedBytes: 10 },
    { results: state.results.value });
  const fingerprint = () => snapshots.captureGeneratedArtifactHandle(state.activeDrawing()).identity.fingerprint;
  assert.equal(fingerprint(), 'b'.repeat(64));
  const rows = state.losatCacheInfo.value;
  snapshots.editLosatRows(drawingId, (current) => current.filter((entry) => !entry?.edgeKey));
  assert.strictEqual(state.losatCacheInfo.value, rows, 'no row changed: the array stays');
  assert.equal(fingerprint(), 'b'.repeat(64), 'the Result keeps its identity');
  snapshots.editLosatRows(drawingId, () => []);
  assert.deepEqual(state.losatCacheInfo.value, [], 'a pass that drops a row writes');
  // OV-2212: the rows are not the drawing's drawn Result.
  assert.equal(fingerprint(), 'b'.repeat(64), 'changed rows leave the Result its identity');
});

// OV-3470 (D-221): a row edit (a ring edit, a Linear comparison edit) rewrites the rows of the drawing it names, in
// its kept slot when it is not shown, and leaves the shown drawing's values.
test('editLosatRows rewrites only the drawing it names, shown or kept', async () => {
  await fillCircularArtifact();
  const shown = { rows: state.losatCacheInfo.value, cache: state.losatCache.value };
  const linear = modeDrawing(state, 'linear');
  snapshots.artifactSlots.writeValues(linear, { losatCacheInfo: [{ key: 'l', edgeKey: 'e' }, { key: 'm' }] });
  snapshots.editLosatRows(linear.id, (rows) => rows.filter((row) => !row.edgeKey));
  assert.deepEqual(snapshots.losatEvidenceOf(linear.id).losatCacheInfo, [{ key: 'm' }]);
  assert.equal(state.losatCacheInfo.value, shown.rows, 'the shown drawing\'s rows stay');
  assert.equal(state.losatCache.value, shown.cache);
  assert.ok(snapshots.projectLosatEvidence().some((values) => values.losatCacheInfo?.[0]?.key === 'm'),
    'the project\'s evidence holds the kept drawing\'s');
  snapshots.artifactSlots.takeSlot(linear.id);
});

// OV-2212: a drawing's transport identity matches only what its Result is: its
// artifact slot values. Each Generate installs its own LOSAT and protein
// values (new objects), so a Generate in another drawing replaces them; the
// Result's fingerprint covers what of them it drew, and the compact signature
// covers the alignment plan and record translations by value. So an unchanged
// Generate after a Generate in another drawing is the same artifact (no step),
// and a Generate whose Result differs is still a step.
test('an unchanged Generate in a drawing records no step after a Generate in another drawing', async () => {
  const { createHistoryManager } = await import('../../gbdraw/web/js/services/history.js');
  await fillCircularArtifact();
  installShownDrawing('circular');
  const histories = Object.fromEntries(['circular', 'linear'].map((id) => [id, createHistoryManager({
    ...snapshots.drawingHistory(id),
    captureGeneratedArtifactHandle: () => snapshots.captureGeneratedArtifactHandle(modeDrawing(state, id)),
    restoreGeneratedArtifactHandle: snapshots.restoreGeneratedArtifactHandle,
  })]));
  const slots = new Map();
  const baselines = new Set();
  /** @param {'circular' | 'linear'} id */
  const show = async (id) => {
    slots.set(state.generatedDrawingId.value, snapshots.captureArtifactSlot());
    installShownDrawing(id);
    snapshots.installArtifactSlot(slots.get(id) ?? createArtifactSlot({ drawing: modeDrawing(state, id), values: {} }), { drawing: modeDrawing(state, id) });
    if (!baselines.has(id)) await histories[id].initializeIntentBaseline();
    baselines.add(id);
  };
  /** @param {'circular' | 'linear'} id @param {string} content */
  const generate = (id, content) => histories[id].runUndoableArtifactReplacement('Generate diagram', () => {
    const drawing = modeDrawing(state, id);
    const results = [{ name: `${id}.svg`, content }];
    snapshots.installGeneratedArtifactOwnerSet({
      ...snapshots.captureGeneratedArtifactOwnerSet(drawing),
      results,
      losatCache: new Map(state.losatCache.value),
      losatDerivedCache: new Map(state.losatDerivedCache.value),
      losatCacheInfo: [...state.losatCacheInfo.value],
      proteinIdentityManifest: { ...state.proteinIdentityManifest.value }
    }, { drawing, installResults: (next) => { state.results.value = next; } });
    snapshots.setGeneratedArtifactIdentity({
      schema: 1, algorithm: 'SHA-256', fingerprint: createHash('sha256').update(content).digest('hex'), retainedBytes: 10
    }, { results });
  });

  await show('circular');
  await generate('circular', '<svg id="c1"/>');
  assert.equal(histories.circular.getUndoCount(), 1);
  await show('linear');
  await generate('linear', '<svg id="l1"/>');
  assert.equal(histories.linear.getUndoCount(), 1);
  await show('circular');
  await generate('circular', '<svg id="c1"/>');
  assert.equal(histories.circular.getUndoCount(), 1, 'the unchanged Generate is the same artifact');
  await generate('circular', '<svg id="c2"/>');
  assert.equal(histories.circular.getUndoCount(), 2, 'a changed Result is a step');
  assert.equal(histories.linear.getUndoCount(), 1);
});

// OV-2883: the Linear record orientations a Result keeps are read and written where the File card holds them: on
// the windows it lists, else on its Reverse complement, the orientation Generate reads.
test('a Result keeps and gives back the orientation of a Linear card drawn in windows on its windows', async () => {
  await fillCircularArtifact();
  const linear = modeDrawing(state, 'linear');
  const window = (start, reverseComplement) => ({ start, end: start + 9, reverseComplement, column: null });
  linear.linearSeqs.splice(0, linear.linearSeqs.length,
    { uid: 'seq-1', region_reverse: false, windows: [window(1, true), window(21, true)] });
  const ownerSet = snapshots.captureGeneratedArtifactOwnerSet(linear);
  assert.deepEqual(ownerSet.linearRecordOrientations,
    [{ recordKey: 'seq-1', card: { region_reverse: false, windows: [window(1, true), window(21, true)] } }]);
  linear.linearSeqs[0].windows = [window(1, false), window(21, false)];
  snapshots.installGeneratedArtifactOwnerSet(ownerSet, { drawing: linear });
  const card = linear.linearSeqs[0];
  assert.deepEqual([card.region_reverse, ...card.windows.map((entry) => entry.reverseComplement)], [false, true, true]);
});

// A Result gives back a card drawn in windows of different orientations as it was: an Align that turns the record
// round writes every window, and the Undo after it puts back each window's own orientation, not one direction for the
// whole card.
test('a Result gives back each window orientation of a Linear card whose windows differ', async () => {
  await fillCircularArtifact();
  const linear = modeDrawing(state, 'linear');
  const window = (start, reverseComplement) => ({ start, end: start + 9, reverseComplement, column: null });
  linear.linearSeqs.splice(0, linear.linearSeqs.length,
    { uid: 'seq-1', region_reverse: false, windows: [window(1, true), window(21, false)] });
  const ownerSet = snapshots.captureGeneratedArtifactOwnerSet(linear);
  // Align draws the record reversed: both windows reversed.
  linear.linearSeqs[0].windows = [window(1, true), window(21, true)];
  snapshots.installGeneratedArtifactOwnerSet(ownerSet, { drawing: linear });
  const card = linear.linearSeqs[0];
  assert.deepEqual([card.region_reverse, ...card.windows.map((entry) => entry.reverseComplement)], [false, true, false]);
  // The kept value is the History's own copy: a later edit of the card does not change it.
  card.windows[0].reverseComplement = false;
  snapshots.installGeneratedArtifactOwnerSet(ownerSet, { drawing: linear });
  assert.deepEqual(linear.linearSeqs[0].windows.map((entry) => entry.reverseComplement), [true, false]);
});

// A slot holds its set's generated Legend inventory and colors beside its
// values (`legend`), and its install is their install (`installShownSetLegend`,
// the one install of the shown set's Legend): the inventory by the rule of a
// set without a Result, the colors by reference. An empty slot has neither.
test('a slot install installs the slot\'s Legend inventory and colors', async () => {
  const circular = modeDrawing(state, 'circular');
  const linear = modeDrawing(state, 'linear');
  assert.ok(!ARTIFACT_SLOT_KEYS.includes('originalLegendColors'), 'the colors sit beside the inventory, not among the values');
  const colors = { CDS: '#123456' };
  const slot = createArtifactSlot({ drawing: circular, values: { results: [{ name: 'c.svg' }] }, legend: { originalOrder: ['CDS'], originalColors: colors } });
  assert.deepEqual(slot.legend.originalOrder, ['CDS']);
  assert.strictEqual(slot.legend.originalColors, colors);
  state.originalLegendOrder.value = ['stale'];
  state.originalLegendColors.value = { stale: '#000000' };
  snapshots.installArtifactSlot(slot, { drawing: circular });
  assert.deepEqual(state.originalLegendOrder.value, ['CDS'], 'the slot\'s inventory is installed with its Result');
  assert.strictEqual(state.originalLegendColors.value, colors);
  const captured = snapshots.captureArtifactSlot();
  assert.deepEqual(captured.legend.originalOrder, ['CDS']);
  assert.strictEqual(captured.legend.originalColors, colors, 'a capture keeps the colors by reference');
  // A slot without a Result holds no inventory, whatever it was given; the empty slot has no colors either.
  const noResult = createArtifactSlot({ drawing: linear, values: { results: [] }, legend: { originalOrder: ['CDS'], originalColors: colors } });
  assert.deepEqual(noResult.legend.originalOrder, []);
  const empty = createArtifactSlot({ drawing: linear, values: {} });
  snapshots.installArtifactSlot(empty, { drawing: linear });
  assert.deepEqual(state.originalLegendOrder.value, []);
  assert.deepEqual(state.originalLegendColors.value, {});
  assert.notStrictEqual(createArtifactSlot({ drawing: linear, values: {} }).legend.originalColors, empty.legend.originalColors,
    'each empty slot has its own colors');
});

// The drawing switch with History's slot capture and install, the slot store,
// and the install of the shown drawing; its other ports do nothing. `installs`
// holds the displayed Legend inventory and colors right after each slot install.
const legendSwitch = ({ switchDrawingSearch = () => {} } = {}) => {
  const store = createArtifactSlotStore();
  const installs = [];
  const remembered = new Map();
  const drawingSwitch = createDrawingSwitch({
    state, results: state.results, selectedResultIndex: state.selectedResultIndex, errorLog: state.errorLog,
    failedGeneratePreservedResult: { value: false }, sessionOperationAvailability: () => null,
    historyAvailability: () => null, historyRestoring: () => false, traversalPending: () => false,
    settlePendingIntent: async () => {}, refreshCurrentIntent: async () => {}, adoptSessionReset: (reset) => reset(),
    ruleWritePending: () => false, suspendSpecificRulePatternDrafts: () => {}, clearFeatureSelection: () => {},
    rememberDepartingResultProjection: () => {}, auxiliaryImportFailureOnArrival: () => null,
    resetModeTransientUi: () => {}, alignment: { arriveAtDrawing: () => {}, refreshCanvas: () => {}, busy: () => null }, installShownDrawing, dismissNotice: () => {},
    switchDrawingSearch,
    rebindAnnotationRecords: () => {}, clearActiveRuntime: () => {}, getResultIdentity: (result) => result.name,
    presentSelectedResult: () => {}, showArrivingFigure: async () => {},
    rememberResultInventory: (identity, inventory) => remembered.set(identity, inventory),
    artifactSlotsSwap: store.swap, captureArtifactSlot: snapshots.captureArtifactSlot,
    installArtifactSlot: (slot, options) => {
      snapshots.installArtifactSlot(slot, options);
      installs.push({ order: [...state.originalLegendOrder.value], colors: state.originalLegendColors.value });
    }
  });
  return { ...drawingSwitch, store, installs, remembered };
};

// The switch installs the arriving set's Legend inventory and colors with its
// slot, so the two agree at every point: the departing drawing's inventory
// never stands next to the arriving drawing's colors until the binder adopts.
test('a drawing switch installs the arriving set\'s Legend inventory and colors with its slot', async () => {
  installShownDrawing('circular');
  const { legend: circularLegend } = await fillCircularArtifact();
  const linearColors = { rRNA: '#abcdef' };
  const { showDrawingNow, store, installs, remembered } = legendSwitch();
  const linearSlot = createArtifactSlot({
    drawing: modeDrawing(state, 'linear'), values: { results: [{ name: 'l.svg' }] },
    legend: { originalOrder: ['rRNA'], originalColors: linearColors }
  });
  assert.equal(store.swap(linearSlot, 'circular'), null);
  showDrawingNow('linear');
  assert.deepEqual(installs.at(-1), { order: ['rRNA'], colors: linearColors }, 'the arriving drawing\'s inventory and colors');
  assert.deepEqual(state.originalLegendOrder.value, ['rRNA']);
  assert.deepEqual(remembered.get('l.svg'), ['rRNA'], 'the Legend owner keeps the arriving Result\'s inventory');
  showDrawingNow('circular');
  assert.deepEqual(installs.at(-1).order, circularLegend.originalOrder);
  assert.strictEqual(installs.at(-1).colors, circularLegend.originalColors, 'the departing slot kept the colors by reference');
  // A drawing with no artifact yet arrives with the empty slot: no inventory, no colors.
  store.replaceLoaded([]);
  showDrawingNow('linear');
  assert.deepEqual(installs.at(-1), { order: [], colors: {} });
  installShownDrawing('circular');
});

// OV-3510: the Preview search is kept per drawing, and a new drawing can take a
// deleted drawing's ID, so the switch hands the search owner the drawings
// themselves, never their IDs.
test('a drawing switch hands the Preview search the departing and arriving drawings', () => {
  installShownDrawing('circular');
  const calls = [];
  const { showDrawingNow } = legendSwitch({ switchDrawingSearch: (departing, arriving) => calls.push([departing, arriving]) });
  showDrawingNow('linear');
  assert.equal(calls.length, 1);
  assert.strictEqual(calls[0][0], modeDrawing(state, 'circular'));
  assert.strictEqual(calls[0][1], modeDrawing(state, 'linear'));
  installShownDrawing('circular');
});

// OV-1725: a drawing that is not shown reads Python's swatches from the slot
// it keeps (`keptLegendRowColors` of `keptSetLegend`, as the composition root
// reads them). The Legend extraction of each Generate writes them, so
// after a palette switch and a second Generate the kept rows show the second
// Result's swatches, also a row no palette, rule or slot colors.
test('a drawing that is not shown shows the swatches of its newest Generate', async () => {
  const { createLegendEntryActions } = await import('../../gbdraw/web/js/app/legend/entry-actions.js');
  const { createShownLegendRowColors, keptLegendRowColors } = await import('../../gbdraw/web/js/app/candidate-render.js');
  const shownLegendRowColors = shownLegendRowColorsReader(createShownLegendRowColors);
  const { row, svgOf } = await import('./helpers/legend-result-svg.mjs');
  installShownDrawing('circular');
  const circular = modeDrawing(state, 'circular');
  snapshots.installArtifactSlot(createArtifactSlot({ drawing: circular, values: { results: [{ name: 'c.svg' }] } }), { drawing: circular });
  let svg = svgOf([row('CDS', '#84b9ec', 0), row('tRNA', '#ddce76', 20)]);
  state.svgContainer.value = { querySelector: (selector) => (selector === 'svg' ? svg : null) };
  const actions = createLegendEntryActions({ state, readLegendRowColors: (drawing) => shownLegendRowColors(state, drawing, []) });
  actions.extractLegendEntries({ replaceGeneratedInventory: true });
  svg = svgOf([row('CDS', '#2e7d32', 0), row('tRNA', '#ddce76', 20), row('My regions', '#abcdef', 40)]);
  actions.extractLegendEntries({ replaceGeneratedInventory: true });
  const { showDrawingNow, store } = legendSwitch();
  showDrawingNow('linear');
  const colors = keptLegendRowColors(circular, keptSetLegend(store, circular.id, state.activeDrawingId.value));
  assert.deepEqual(circular.legendEntries.value.map((entry) => [entry.originalCaption, colors.listed(entry)]),
    [['CDS', '#2e7d32'], ['tRNA', '#ddce76'], ['My regions', '#abcdef']]);
  state.svgContainer.value = null;
  installShownDrawing('circular');
});

// Session Load opens on a set that is not the committed one: the restore
// wrote the committed set's Results, inventory and colors, and the opening
// slot replaces all three in one install (`installLoadedArtifactSlots` calls
// the switch's `installArrivingSlot`).
test('a Load opening on another Result set installs that set\'s Legend inventory and colors', async () => {
  const circular = modeDrawing(state, 'circular');
  installShownDrawing('circular');
  snapshots.installArtifactSlot(createArtifactSlot({
    drawing: circular, values: { results: [{ name: 'committed.svg' }] },
    legend: { originalOrder: ['CDS', 'gene'], originalColors: { CDS: '#010101', gene: '#020202' } }
  }), { drawing: circular });
  const openingColors = { tRNA: '#030303' };
  const opening = createArtifactSlot({
    drawing: circular, values: { results: [{ name: 'opening.svg' }] },
    legend: { originalOrder: ['tRNA'], originalColors: openingColors }
  });
  const { installArrivingSlot, installs, remembered } = legendSwitch();
  installArrivingSlot(opening);
  assert.deepEqual(installs.at(-1), { order: ['tRNA'], colors: openingColors });
  assert.deepEqual(state.originalLegendOrder.value, ['tRNA']);
  assert.deepEqual(remembered.get('opening.svg'), ['tRNA']);
  const appSetup = await readFile('gbdraw/web/js/app/app-setup.js', 'utf8');
  const load = appSetup.match(/const installLoadedArtifactSlots = \(\{ opening, stashed \}\) => \{([\s\S]*?)\n {2}\};/);
  assert.ok(load, 'the composition root keeps its Load install of the artifact slots');
  assert.match(load[1], /installArrivingSlot\(opening\)/, 'Load installs its opening slot through the switch\'s install');
  assert.doesNotMatch(load[1], /installArtifactSlot/, 'and through no other install');
});

// The one writer of the displayed Legend colors outside the Legend owner's
// edit paths is `installShownSetLegend`; a slot install reaches it through the
// slot's `legend`, and no slot value writes the colors.
test('installShownSetLegend is the one writer of the displayed Legend colors outside the Legend owner', async () => {
  assert.ok(!ARTIFACT_SLOT_KEYS.includes('originalLegendColors'));
  const root = 'gbdraw/web/js';
  const writers = {};
  for (const entry of await readdir(root, { recursive: true })) {
    if (!entry.endsWith('.js')) continue;
    const source = await readFile(`${root}/${entry}`, 'utf8');
    const count = source.match(/originalLegendColors\.value(?:\[[^\]]*\])?\s*=(?!=)/g)?.length ?? 0;
    if (count > 0) writers[entry] = count;
  }
  assert.deepEqual(writers, { 'services/artifact-slot.js': 1, 'app/legend/entry-actions.js': 2 });
  const slotSource = await readFile(`${root}/services/artifact-slot.js`, 'utf8');
  const install = slotSource.match(/export const installShownSetLegend = [\s\S]*?\n\};/);
  assert.match(install?.[0] ?? '', /originalLegendColors\.value = /, 'the slot module\'s write is installShownSetLegend\'s');
  const historySource = await readFile(`${root}/services/history-snapshot.js`, 'utf8');
  assert.match(historySource, /installShownSetLegend\(state, slot\.legend\)/, 'a slot install writes the colors through it');
});

// R15: the request of a drawing that is not shown reads that drawing's artifact from its slot (Copy to another
// drawing projects the drawing it pastes into), never the shown drawing's Result, labels or Legend inventory.
test('the request of a drawing that is not shown reads its kept artifact, or none', () => {
  const results = [{ name: 'kept', content: '<svg/>' }];
  const catalog = { schema: 'kept-catalog' };
  const labels = [{ featureId: 'f1', sourceText: 'kept label' }];
  const plan = { schema: 'kept-plan' };
  const translations = [{ recordKey: 'record-1', offset: 5 }];
  const slot = createArtifactSlot({
    drawing: { id: 'linear-2', mode: 'linear' },
    values: { results, selectedResultIndex: 0, featureCatalog: catalog, editableLabels: labels,
      similarityAlignmentPlan: plan, linearRecordTranslations: translations },
    legend: { originalOrder: ['CDS'], originalColors: {} }
  });
  const kept = keptRequestArtifact(slot);
  assert.equal(kept.similarityAlignmentPlan.value, plan);
  assert.equal(kept.linearRecordTranslations.value, translations);
  assert.equal(kept.results.value, results);
  assert.equal(kept.featureCatalog.value, catalog);
  assert.equal(kept.editableLabels.value, labels);
  assert.equal(kept.selectedResultIndex.value, 0);
  assert.deepEqual(kept.originalLegendOrder.value, ['CDS']);
  assert.notEqual(kept.results.value, state.results.value, 'not the shown Results');
  assert.deepEqual(JSON.parse(JSON.stringify(keptRequestArtifact(undefined))), {
    similarityAlignmentPlan: { value: null }, linearRecordTranslations: { value: [] },
    results: { value: [] }, selectedResultIndex: { value: 0 }, featureCatalog: { value: null },
    editableLabels: { value: [] }, originalLegendOrder: { value: [] }
  }, 'a drawing without a Result has none');
});
