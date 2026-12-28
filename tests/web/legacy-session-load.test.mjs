// Load of a Session 27-44 (DESIGN 4.3): the stored figure shows at once,
// Python moves the file to a Session 49 in one Worker call, and Load reads
// Python's document as it reads a Session 49 file, with the stored Results
// a Session 49 cannot hold shown in memory. A Worker failure installs nothing.
import assert from 'node:assert/strict';
import { test } from 'node:test';
import { readFileSync } from 'node:fs';
import { gunzipSync } from 'node:zlib';
import { installSessionImportWorker } from './helpers/session-import-node.mjs';
import { callerSession } from './helpers/session-caller.mjs';
import { sessionRollbackPort } from './helpers/session-rollback-port.mjs';
import { evaluatePython, pythonLegacySessionUpgrader, validateWebConfigOverrides } from './helpers/python-evaluator.mjs';
import { sessionLoadEvent, readSavedSession } from './helpers/session-documents.mjs';

globalThis.window = {
  Vue: {
    ref: (value) => ({ value }), reactive: (value) => value,
    computed: (getter) => ({ get value() { return getter(); } }),
    nextTick: async () => {}
  },
  DOMPurify: { sanitize: (value) => value }
};
globalThis.document = { body: { appendChild: () => {} }, createElement: () => ({ addEventListener: () => {}, click: () => {}, parentNode: null }) };
globalThis.alert = () => {};
const { installSvgDom } = await import('../../tools/svg-dom.mjs');
installSvgDom();
installSessionImportWorker();

const sessionConfig = await import('../../gbdraw/web/js/services/config.js');
const { setLegacySessionUpgrader } = await import('../../gbdraw/web/js/services/legacy-session-upgrade.js');
sessionConfig.setUnmanagedConfigOverrideValidator(async (payload) => ({ result: await validateWebConfigOverrides(payload) }));
const { state } = await import('../../gbdraw/web/js/state.js');
const { exportSession, importSession } = callerSession(sessionConfig, state, await sessionRollbackPort(state));

const fixture = (name) => JSON.parse(gunzipSync(readFileSync(new URL(`../fixtures/sessions/${name}.gbdraw-session.json.gz`, import.meta.url))));
const pythonUpgrade = async (document) => JSON.parse(await evaluatePython(`
from gbdraw.web_support.legacy_session import legacy_session_to_drawings_json
result = legacy_session_to_drawings_json(payload)
`, JSON.stringify(document)));
const workerCalls = [];
setLegacySessionUpgrader(pythonLegacySessionUpgrader(workerCalls));
// OV-2703: the pan and zoom owner's port for the stored figure records what the Load asked of
// it, with the Results shown at that moment.
const previewEvents = [];
const storedFigurePreview = {
  hide: () => previewEvents.push(['hide', state.results.value]),
  show: ({ fit }) => previewEvents.push(['show', fit, state.results.value]),
  restore: (view) => previewEvents.push(['restore', view, state.results.value])
};
const load = async (session) => importSession(await sessionLoadEvent(session), {
  confirmLoadRepairs: async () => true,
  storedFigurePreview,
  // The composition root's port; these Results need no change.
  transformLegacyResultSvg: Object.assign(() => false, { appliesToContent: () => false, bindsComposition: () => {} })
});
const drawingsShown = () => state.drawingList().map(({ id, mode }) => ({ id, mode }));

test('a Session 44 Load makes one upgradeLegacySession call and installs the drawings of Python\'s Session 49', async () => {
  const session = fixture('HmmtDNA_basic_circular.v44-schema8');
  const expected = await pythonUpgrade(session);
  workerCalls.length = 0;
  previewEvents.length = 0;
  const shownBefore = state.results.value;
  const loaded = await load(session);
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.equal(workerCalls.length, 1);
  // The stored figure is hidden before it is drawn and then shown fitted; a Load that ends ok
  // keeps the view (the end of the Load fits its own Result).
  assert.deepEqual(previewEvents.map(([name, ...rest]) => [name, ...rest.slice(0, -1)]), [['hide'], ['show', true]]);
  assert.notEqual(previewEvents[1].at(-1), shownBefore);
  assert.deepEqual(drawingsShown(), expected.document.drawings.map(({ id, mode }) => ({ id, mode })));
  assert.equal(state.activeDrawingId.value, expected.document.ui.activeDrawingId);
  assert.equal(state.results.value.length, 1);
});

test('a Session 39 Load shows the stored Results Python returns beside its document, in the drawing that opens', async () => {
  const session = fixture('BGC0000708-BGC0000713.v39');
  const expected = await pythonUpgrade(session);
  workerCalls.length = 0;
  const loaded = await load(session);
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.equal(workerCalls.length, 1);
  assert.equal(state.activeDrawingId.value, expected.document.ui.activeDrawingId);
  assert.deepEqual(Object.keys(expected.storedResults), [expected.document.ui.activeDrawingId]);
  assert.equal(state.results.value.length, expected.storedResults[expected.document.ui.activeDrawingId].length);
});

// D5 review r1 (HIGH-2): a Session 27-39 stored its features' rows with their sequences and no catalog identity.
// Saved with its drawn rows (`extractedFeatures`, the form before the compact catalog), they match the stored figure,
// and Load reads them as the Load before D5 did: no diagram Worker reads the features again (PD-OI-044, PD-OI-105),
// and Load lists no repair and shows no warning.
const expandedSession39 = async () => JSON.parse(await evaluatePython(`
import json
from gbdraw.session_io import expand_session_feature_catalog
result = json.dumps(expand_session_feature_catalog(payload))
`, fixture('BGC0000708-BGC0000713.v39')));
const loadCountingFeatureReads = async (session) => {
  const ImportWorker = globalThis.Worker;
  const featureReads = [];
  const repairs = [];
  globalThis.Worker = class extends ImportWorker {
    constructor(url) {
      if (!String(url).endsWith('/session-import-worker.js')) featureReads.push(String(url));
      super(url);
    }
  };
  try {
    const loaded = await importSession(await sessionLoadEvent(session), {
      confirmLoadRepairs: async ({ items }) => { repairs.push(...items); return true; },
      storedFigurePreview,
      transformLegacyResultSvg: Object.assign(() => false, { appliesToContent: () => false, bindsComposition: () => {} })
    });
    return { loaded, featureReads, repairs };
  } finally {
    globalThis.Worker = ImportWorker;
  }
};

test('a Session 39 Load reads the stored feature rows of its figure and starts no diagram Worker', async () => {
  const session = await expandedSession39();
  assert.ok(session.features.extractedFeatures.length > 0 && !session.features.featureCatalog);
  const { loaded, featureReads, repairs } = await loadCountingFeatureReads(session);
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.deepEqual(featureReads, []);
  assert.deepEqual(repairs.filter((line) => line.startsWith('Features:')), []);
  assert.deepEqual(state.featureEditorStatus.value.error, null);
  assert.equal(state.featureExtractionPending.value, false);
});

test('a Session 30 Load without inputs reads the stored feature rows of its figure with no warning', async () => {
  // A Session 30 holds no request and no input file; this one shows the figure of the Session 39 above, with the
  // Session 39's stored rows.
  const session = fixture('BGC0000708-BGC0000713.v30');
  const { extractedFeatures, biologicalFeatures } = (await expandedSession39()).features;
  session.features = { ...session.features, extractedFeatures, biologicalFeatures };
  session.results = fixture('BGC0000708-BGC0000713.v39').results;
  const { loaded, featureReads, repairs } = await loadCountingFeatureReads(session);
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.deepEqual(featureReads, []);
  assert.deepEqual(repairs.filter((line) => line.startsWith('Features:')), []);
  assert.deepEqual(state.featureEditorStatus.value.error, null);
});

// OV-4434: a Linear Session 27-39 saved each feature row with its File (`fileIdx`) and its record within that File
// (`record_idx`). The Features list's record picker keeps a drawn record's rows by the drawn record index; a Load that
// does not read the sources again (the Worker fails, as in node, or the Session lost its inputs) places each saved row
// under its drawn record, so each pick lists that record's rows.
const pickedRecords = () => state.featureRecordIds.value.map((_, index) => {
  state.selectedFeatureRecordIdx.value = index;
  return [...new Set(state.filteredFeatures.value.map((row) => row.displayRecordId))].map((name) => [name, state.filteredFeatures.value.length]);
});
const SESSION29_RECORDS = [
  [['File 1: BGC0000708', 79]], [['File 2: BGC0000709', 68]], [['File 3: BGC0000711', 28]], [['File 4: BGC0000712', 111]],
  [['File 5: BGC0000713', 61]]
];
test('a Linear Session 29 Load whose features are not read again lists each record\'s own rows under the record picker', async () => {
  for (const withoutInputs of [false, true]) {
    const session = fixture('BGC0000708-BGC0000713.v29');
    if (withoutInputs) session.files.linearSeqs = session.files.linearSeqs.map(({ gb, ...card }) => ({ ...card, gb: { ...gb, data: null } }));
    const { loaded, featureReads, repairs } = await loadCountingFeatureReads(session);
    assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
    // The read fails (no diagram Worker in node) and says so; a Session without its inputs reads nothing.
    if (withoutInputs) assert.deepEqual(featureReads, []);
    else assert.ok(repairs.some((line) => line.startsWith('Features:')), repairs.join('\n'));
    assert.equal(state.featureRecordPickerVisible.value, true);
    assert.deepEqual(pickedRecords(), SESSION29_RECORDS, withoutInputs ? 'without its inputs' : 'the read fails');
    state.selectedFeatureRecordIdx.value = 0;
  }
});

// OV-2072: Python's conversion counts the hash= annotation targets it moved
// to their source feature (feature_1 of the Session main saved), and the
// notice after Load names them, as the Load before the Worker route did.
test('a Session 44 Load names the hash= annotation targets Python moved in its notice', async () => {
  const { ANNOTATION_TARGET_MIGRATION_NOTICE } = await import('../../gbdraw/web/js/services/feature-edit-migration.js');
  const loaded = await load(fixture('selected-feature-annotations.v44'));
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.deepEqual(loaded.notices.map((notice) => notice()), [ANNOTATION_TARGET_MIGRATION_NOTICE(1)()]);
});

// OV-2000: a Session 27-39's Results are read again (feature recovery); the
// drawing that opens keeps the per-feature edits Python's conversion gave it.
test('a Session 33 Load keeps the feature edits of the drawing that opens through its feature recovery', async () => {
  const session = fixture('feature-edits-circular.v33');
  const expected = await pythonUpgrade(session);
  const loaded = await load(session);
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  const opened = expected.document.drawings.find(({ id }) => id === state.activeDrawingId.value);
  const rows = (overrides) => Object.values(overrides).map(({ recordKey, biologicalFeatureId, featureVisibility, labelVisibility, labelText }) => (
    [recordKey, biologicalFeatureId, featureVisibility, labelVisibility, labelText]));
  assert.equal(state.featureExtractionPending.value, false);
  assert.ok(state.extractedFeatures.value.length > 0, 'the plan installed the file\'s feature metadata');
  assert.deepEqual(rows(state.activeDrawing().featureOverrides), rows(opened.features.featureOverrides));
  assert.equal(rows(state.activeDrawing().featureOverrides).length, 3);
});

// OV-2052: a CLI-written Session 33 with a schema-2 request keeps the record
// labels and subtitles of its `cliInvocation.args`, which Python's conversion
// gives its request, as Load before the Worker route (2d71b1611^) showed them.
test('a Session 33 schema-2 Load shows the CLI record labels and subtitles on the Linear records', async () => {
  const loaded = await load(fixture('BGC0000708-BGC0000713.schema-v2'));
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  const linear = state.drawingList().find(({ mode }) => mode === 'linear');
  assert.deepEqual(linear.linearSeqs.map(({ definition, record_subtitle }) => [definition, record_subtitle]), [
    ['<i>Streptomyces lividus</i> CBS 844.73', 'Lividomycin biosynthetic gene cluster'],
    ['<i>Streptomyces fradiae</i> ATCC 10745', 'Neomycin biosynthetic gene cluster'],
    ['<i>Streptomyces fradiae</i> MCIMB 8233', 'Neomycin biosynthetic gene cluster'],
    ['<i>Streptomyces rimosus</i> subsp. <i>paromomycinus</i> NRRL 2455', 'Paromomycin biosynthetic gene cluster'],
    ['<i>Streptomyces ribosidificus</i> ATCC 21294', 'Ribostamycin biosynthetic gene']
  ]);
});

// OV-2001: a Linear Session 30's fills and Legend stay on the Linear drawing
// that opens, as Load before the Worker route (2d71b1611^) left them: the four
// caption rules color the features, the 66 saved per-feature fills are not
// restored, and the Circular drawing has the rules but no Legend entries.
test('a Linear Session 30 Load keeps its fills and Legend entries on the drawing that opens', async () => {
  const loaded = await load(fixture('BGC0000708-BGC0000713.v30'));
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.equal(state.featureExtractionPending.value, false);
  const shown = Object.fromEntries(state.drawingList().map((drawing) => [drawing.mode, {
    active: drawing.id === state.activeDrawingId.value,
    fills: drawing.featureColorOverrides,
    rules: drawing.manualSpecificRules.map(({ cap, color, qual, val }) => [cap, color, qual, val]),
    legend: drawing.legendEntries.value.map(({ caption, color }) => [caption, color])
  }]));
  const rules = [
    ['Core biosynthetic genes', '#d03535', 'gene_kind', 'biosynthetic$'],
    ['Additional biosynthetic genes', '#f787a9', 'gene_kind', 'biosynthetic-additional'],
    ['Transport-related genes', '#577edb', 'gene_kind', 'transport'],
    ['Regulatory genes', '#57b767', 'gene_kind', 'regulatory']
  ];
  // Its rows hold no color: the swatches the Session recorded are Python's (OV-282), which the rows show.
  assert.deepEqual(shown, {
    linear: {
      active: true, fills: {}, rules,
      legend: [...rules.map(([caption]) => [caption, undefined]), ['other proteins', undefined]]
    },
    circular: { active: false, fills: {}, rules, legend: [] }
  });
  const { createShownLegendRowColors } = await import('../../gbdraw/web/js/app/candidate-render.js');
  const colors = createShownLegendRowColors({ state, readDrawnTracks: () => [] }).value;
  assert.deepEqual(state.activeDrawing().legendEntries.value.map((entry) => [entry.caption, colors.listed(entry)]),
    [...rules.map(([caption, color]) => [caption, color]), ['other proteins', '#dddddd']]);
});

test('a Linear Session 30 Load leaves its empty File card out and gives the other its row, as 0.14.5 did (OV-4775)', async () => {
  // Python's Session 51 of a Session 27-30 holds no request; the file is no settings-only Session, so Load resolves its
  // record inputs: the empty card is left out and the kept card has its row.
  const session = fixture('BGC0000708-BGC0000713.v30');
  const [card] = session.files.linearSeqs;
  const empty = { ...card, uid: 'linear-seq-empty', gb: null, gff: null, fasta: null, depth: null, blast: null };
  const loaded = await load({ ...session, results: [], files: { ...session.files, linearSeqs: [card, empty] } });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  const linear = state.drawingList().find((drawing) => drawing.mode === 'linear');
  assert.deepEqual(linear.linearSeqs.map((sequence) => sequence.uid), [card.uid]);
  assert.deepEqual(linear.linearRecordRows.map((row) => row.uid), [card.uid]);

  // Its Session 51 with the Linear drawing's request left out (a drawing without a Result may hold none) loads that
  // drawing settings only, so an empty card it stores stays.
  const saved = await exportSession('cards', { askChoice: async () => 'download' });
  assert.equal(saved.status, 'saved', JSON.stringify(saved.error));
  const written = await readSavedSession(saved.blob);
  const linearDrawing = written.drawings.find((drawing) => drawing.mode === 'linear');
  assert.deepEqual(linearDrawing.results, []);
  linearDrawing.renderRequest = null;
  const { linearSeqs } = linearDrawing.webFiles.bindings;
  linearSeqs.push({ ...linearSeqs[0], uid: 'linear-seq-empty', gb: null, gff: null, fasta: null, depth: null });
  assert.equal((await load(written)).status, 'ok');
  assert.deepEqual(state.drawingList().find((drawing) => drawing.mode === 'linear').linearSeqs.map((sequence) => sequence.uid),
    [card.uid, 'linear-seq-empty']);
});

test('a settings-only Session 42 still loads settings only: its empty File cards stay as stored (OV-4775)', async () => {
  const session = JSON.parse(gunzipSync(readFileSync(new URL('../fixtures/sessions/settings-only.v42.json.gz', import.meta.url))));
  const [empty] = session.webFiles.bindings.linearSeqs;
  const cards = [empty, { ...empty, uid: 'linear-seq-empty' }];
  const loaded = await load({ ...session, webFiles: { bindings: { ...session.webFiles.bindings, linearSeqs: cards } } });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.deepEqual(state.drawingList().find((drawing) => drawing.mode === 'linear').linearSeqs.map((sequence) => sequence.uid),
    cards.map((card) => card.uid));
});

test('a settings-only Session 42 installs its placed Circular track stack as stored: unset slot sides stay unset (OV-4775)', async () => {
  // A settings-only Load does not fit its Depth tracks (fitDepth), and the file's version decides it, not that of Python's
  // Session 51 of it: a placed stack (track slots on) with unset sides keeps them unset, where the Depth fit places it
  // about its features row.
  const session = JSON.parse(gunzipSync(readFileSync(new URL('../fixtures/sessions/settings-only.v42.json.gz', import.meta.url))));
  const adv = { ...session.config.adv, circular_track_slots_enabled: true };
  assert.deepEqual(adv.circular_track_slots.map((slot) => slot.side), [null, null, null, null]);
  const loaded = await load({ ...session, config: { ...session.config, adv } });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  const circular = state.drawingList().find((drawing) => drawing.mode === 'circular');
  assert.equal(circular.adv.circular_track_slots_enabled, true);
  assert.deepEqual(circular.adv.circular_track_slots, adv.circular_track_slots);
});

test('Load fits a Session 30\'s Depth rows, as 0.14.5 did, and leaves a settings-only Session 42\'s as stored (OV-4775)', async () => {
  // A manual Circular Depth row that names no Depth series (one series, no file): the Depth fit turns it off and lists it.
  const row = { id: 'depth_manual', renderer: 'depth', enabled: true, side: 'inside', z: 0, params: { track_index: 4 } };
  const settingsOnly = JSON.parse(gunzipSync(readFileSync(new URL('../fixtures/sessions/settings-only.v42.json.gz', import.meta.url))));
  for (const [session, enabled, listed] of [[{ ...fixture('BGC0000708-BGC0000713.v30'), results: [] }, false, ['depth_manual']], [settingsOnly, true, []]]) {
    const adv = { ...session.config.adv, circular_track_slots: [...session.config.adv.circular_track_slots, row] };
    const loaded = await load({ ...session, config: { ...session.config, adv } });
    assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
    const circular = state.drawingList().find((drawing) => drawing.mode === 'circular');
    assert.equal(circular.adv.circular_track_slots.find(({ id }) => id === row.id).enabled, enabled, `Session ${session.version}`);
    assert.deepEqual(loaded.repairs.filter(({ code }) => code === 'depth-row-disabled').map(({ label }) => label), listed, `Session ${session.version}`);
  }
});

test('each Session 51 drawing loads settings only by its own request, whichever drawing opens (OV-4854)', async () => {
  // A Linear drawing that holds a request, with a filled and an empty File card, beside a Circular drawing that holds
  // none: Load resolves the Linear drawing's record inputs (the empty card is left out) whichever drawing was shown.
  const session = fixture('BGC0000708-BGC0000713.v30');
  const [card] = session.files.linearSeqs;
  assert.equal((await load({ ...session, results: [], files: { ...session.files, linearSeqs: [card] } })).status, 'ok');
  const saved = await exportSession('cards', { askChoice: async () => 'download' });
  assert.equal(saved.status, 'saved', JSON.stringify(saved.error));
  const written = await readSavedSession(saved.blob);
  assert.deepEqual(written.drawings.map(({ mode, renderRequest }) => [mode, renderRequest !== null]), [['linear', true], ['circular', false]]);
  for (const active of ['linear', 'circular']) {
    const copy = structuredClone(written);
    copy.ui.activeDrawingId = copy.drawings.find(({ mode }) => mode === active).id;
    const { linearSeqs } = copy.drawings.find(({ mode }) => mode === 'linear').webFiles.bindings;
    linearSeqs.push({ ...linearSeqs[0], uid: 'linear-seq-empty', gb: null, gff: null, fasta: null, depth: null });
    assert.equal((await load(copy)).status, 'ok');
    const linear = state.drawingList().find(({ mode }) => mode === 'linear');
    assert.deepEqual(linear.linearSeqs.map(({ uid }) => uid), [card.uid], `${active} shown`);
    assert.deepEqual(linear.linearRecordRows.map(({ uid }) => uid), [card.uid], `${active} shown`);
  }
  // With the Linear drawing shown, the Circular drawing, which holds no request, still loads settings only: its Depth
  // rows are not fitted, so a manual Depth row that names no Depth series stays on and is not listed.
  const row = { id: 'depth_manual', renderer: 'depth', enabled: true, side: 'inside', z: 0, params: { track_index: 4 } };
  const copy = structuredClone(written);
  copy.ui.activeDrawingId = copy.drawings.find(({ mode }) => mode === 'linear').id;
  const { adv } = copy.drawings.find(({ mode }) => mode === 'circular').config;
  adv.circular_track_slots = [...adv.circular_track_slots, row];
  const loaded = await load(copy);
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  const circular = state.drawingList().find(({ mode }) => mode === 'circular');
  assert.equal(circular.adv.circular_track_slots.find(({ id }) => id === row.id).enabled, true);
  assert.deepEqual(loaded.repairs.filter(({ code }) => code === 'depth-row-disabled'), []);
});

test('a Session 51 drawing beside a shown drawing whose request cannot be read loads by its own request (OV-4854)', async () => {
  // The shown Circular drawing loads settings only; the Linear drawing beside it, which holds its own request, loads its
  // record row and its track stack as when the Circular request is read.
  const document = await readSavedSession(new Blob([readFileSync(new URL('../fixtures/sessions/drawings-circular-linear.v51.gbdraw', import.meta.url))]));
  document.ui.activeDrawingId = document.drawings.find(({ mode }) => mode === 'circular').id;
  const linearOf = async (copy) => {
    const loaded = await load(copy);
    assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
    const linear = state.drawingList().find(({ mode }) => mode === 'linear');
    return { rows: linear.linearRecordRows.map(({ uid, row }) => [uid, row]), slots: structuredClone(linear.adv.linear_track_slots) };
  };
  const read = await linearOf(structuredClone(document));
  assert.equal(read.rows.length, 1);
  const unreadable = structuredClone(document);
  unreadable.drawings.find(({ mode }) => mode === 'circular').renderRequest = { schema: 'x' };
  assert.deepEqual(await linearOf(unreadable), read);
});

test('a Session 30 whose Circular axis index lies outside its stack installs the index its Load lists, as 0.14.5 did', async () => {
  const session = { ...fixture('BGC0000708-BGC0000713.v30'), results: [] };
  const adv = { ...session.config.adv, circular_track_slots_axis_index: 99 };
  assert.equal(adv.circular_track_slots.length, 4);
  const loaded = await load({ ...session, config: { ...session.config, adv } });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  const listed = loaded.repairs.filter(({ path }) => path.endsWith('circular_track_slots_axis_index'));
  assert.equal(listed.length, 1, JSON.stringify(loaded.repairs));
  const circular = state.drawingList().find(({ mode }) => mode === 'circular');
  assert.equal(circular.adv.circular_track_slots_axis_index, 4, JSON.stringify(listed));
});

test('a Session 51 drawing beside a shown drawing whose request cannot be read installs and lists its axis index by its own request (OV-4854)', async () => {
  // The other direction: the shown Linear drawing loads settings only. The Circular drawing's stored axis index lies outside its stack.
  const document = await readSavedSession(new Blob([readFileSync(new URL('../fixtures/sessions/drawings-circular-linear.v51.gbdraw', import.meta.url))]));
  document.ui.activeDrawingId = document.drawings.find(({ mode }) => mode === 'linear').id;
  document.drawings.find(({ mode }) => mode === 'circular').config.adv.circular_track_slots_axis_index = 99;
  const circularOf = async (copy) => {
    const loaded = await load(copy);
    assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
    return { axis: state.drawingList().find(({ mode }) => mode === 'circular').adv.circular_track_slots_axis_index,
      listed: loaded.repairs.filter(({ path }) => path.endsWith('circular_track_slots_axis_index')).map(({ stored, used }) => [stored, used]) };
  };
  const read = await circularOf(structuredClone(document));
  assert.deepEqual(read, { axis: 0, listed: [['99', '0']] });
  const unreadable = structuredClone(document);
  unreadable.drawings.find(({ mode }) => mode === 'linear').renderRequest = { schema: 'x' };
  assert.deepEqual(await circularOf(unreadable), read);
});

test('a Session 44 that holds a request resolves its other drawing too, as 0.14.5 did: the file is not settings only', async () => {
  const session = fixture('selected-feature-annotations.v44');
  const other = session.renderRequest.mode === 'linear' ? 'circular' : 'linear';
  const field = `${other}_track_slots_axis_index`;
  const adv = { ...session.config.adv, [field]: 99 };
  const loaded = await load({ ...session, config: { ...session.config, adv } });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  const drawing = state.drawingList().find(({ mode }) => mode === other);
  assert.equal(drawing.adv[field], adv[`${other}_track_slots`].length);
  assert.deepEqual(loaded.repairs.filter(({ path }) => path.endsWith(field)).map(({ stored, used }) => [stored, used]), [['99', String(drawing.adv[field])]]);
});

test('a Session 44 lists the replaced axis index of its drawn mode once (OV-4851)', async () => {
  // Load's pre-read of the file lists it; the read of Python's document must not list it a second time.
  const session = fixture('selected-feature-annotations.v44');
  const field = `${session.renderRequest.mode}_track_slots_axis_index`;
  const adv = { ...session.config.adv, [field]: 99 };
  const loaded = await load({ ...session, config: { ...session.config, adv } });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  const listed = loaded.repairs.filter(({ path }) => path.endsWith(field));
  assert.equal(listed.length, 1, JSON.stringify(listed));
});

test('a Session 51 whose undrawn Linear drawing stores no File card lists the LOSAT results of its Circular drawing (OV-4854)', async () => {
  // Python's Session 51 of a Circular Session 40 with three LOSAT rings (a CLI re-save writes the same drawings): the
  // Linear drawing holds no request, so it loads as saved. No File card was left out, so the results stay listed.
  const { document } = await pythonUpgrade(fixture('synthetic_conservation'));
  const linear = document.drawings.find(({ mode }) => mode === 'linear');
  assert.equal(linear.renderRequest ?? null, null);
  assert.deepEqual(linear.webFiles.bindings.linearSeqs ?? [], []);
  const loaded = await load(document);
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.deepEqual(state.losatCacheInfo.value.map(({ filename }) => filename),
    ['b', 'c', 'd'].map((name) => `comparison-${name}.circular_conservation.losatn.tsv`));
});

test('a request-less Session 30 shows its alignment target and saves a file Python reads (OV-2006, OV-2047)', async () => {
  // The stored figure is left out: a figure without a catalog is not saved
  // before a Generate (D-25).
  const session = { ...fixture('BGC0000708-BGC0000713.v30'), results: [] };
  assert.equal(session.orthogroupState.selectedOrthogroupAlignmentFeature, 'og_1');
  assert.equal((await load(session)).status, 'ok');
  assert.equal(state.selectedOrthogroupAlignmentFeature.value, 'og_1');

  const saved = await exportSession('alignment target', { askChoice: async () => 'download' });
  assert.equal(saved.status, 'saved', JSON.stringify(saved.error));
  const written = await readSavedSession(saved.blob);
  // A Session 49 drawing's target is its typed request's (D-15-149): a drawing
  // that holds none writes none beside the request it is saved with.
  assert.deepEqual(written.drawings.map(({ id, renderRequest, orthogroupState }) => [
    id, renderRequest && (renderRequest.layout.similarityAlignment ?? null), orthogroupState ?? null
  ]), [['linear', null, { selectedOrthogroupId: '' }], ['circular', null, null]]);
  assert.deepEqual(JSON.parse(await evaluatePython(`
import base64, json, pathlib, tempfile
from gbdraw.session import load_session_document, materialize_session, session_to_request
with tempfile.TemporaryDirectory() as tmp:
    path = pathlib.Path(tmp) / 'saved.gbdraw'
    path.write_bytes(base64.b64decode(payload))
    document = load_session_document(path)
    with materialize_session(document, output_directory=tmp) as materialized:
        result = json.dumps([[spec.id, type(session_to_request(materialized, drawing=spec.id)).__name__]
                             for spec in document.drawings if spec.has_canonical_request])
`, Buffer.from(await saved.blob.arrayBuffer()).toString('base64'))), [['linear', 'LinearDiagramRequest']]);
  // The reloaded drawing has no target: the saved file holds none.
  assert.equal((await load(written)).status, 'ok');
  assert.equal(state.selectedOrthogroupAlignmentFeature.value, '');
});

// The reply's repairs are read against the codes Load words
// (`readSentLoadRepair`); Python's conversion owns their paths.
// OV-3660: a Session 31-33 stored no file names; Python's move to the current writer names each file once
// (its CLI file binding's slot, or its resource name without the "<resource ID>-" prefix), and Load shows those
// names, which the CLI replay reads too (tests/test_input_summary.py).
for (const [name, cardNames] of [
  ['lambda_basic_linear.v31-schema1', ['NC_001416.gb']],
  ['feature-edits-linear-crop-rc.v33', ['record-0.gb', 'record-1.gb']]
]) {
  test(`a Session ${name.split('.')[1]} Load names its record files by the names Python's move stores`, async () => {
    const session = fixture(name);
    const stored = (await pythonUpgrade(session)).document.webFiles.resourceOriginalNames;
    assert.equal(session.webFiles?.resourceOriginalNames, undefined);
    const loaded = await load(session);
    assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
    const drawing = state.drawingList().find(({ mode }) => mode === 'linear');
    const names = drawing.linearSeqs.map((sequence) => state.inputFiles.fileOf(sequence.gb).name);
    assert.deepEqual(names, cardNames);
    assert.deepEqual(names.map((shown) => Object.values(stored).includes(shown)), names.map(() => true));
  });
}

test('the conversion reply is refused when a repair names a code Load does not word', async () => {
  const { upgradeLegacySession } = await import('../../gbdraw/web/js/services/legacy-session-upgrade.js');
  const reply = (warnings) => async () => ({
    result: { document: {}, storedResults: {}, resultSetSources: {}, warnings, movedAnnotationTargets: 0 }
  });
  const sent = { code: 'hash-selector-unmapped', path: 'config.rules', effect: 'changed', count: 2 };
  assert.deepEqual((await upgradeLegacySession({}, { upgrade: reply([sent]) })).warnings, [sent]);
  await assert.rejects(upgradeLegacySession({}, { upgrade: reply([{ ...sent, code: 'hash-rule-unread' }]) }),
    { code: 'RESULT_INVALID' });
});

test('a Worker failure of a Session 27-44 Load installs nothing, withdraws the stored figure and reports one diagnostic', async () => {
  const before = await load(fixture('HmmtDNA_basic_circular.v44-schema8'));
  assert.equal(before.status, 'ok');
  const drawings = drawingsShown();
  const results = state.results.value;
  state.zoom.value = 1.3;
  Object.assign(state.canvasPan, { x: 5, y: -7 });
  previewEvents.length = 0;
  setLegacySessionUpgrader(async () => { throw { code: 'HELPER_PROTOCOL', stage: 'helper', operation: 'upgradeLegacySession' }; });
  try {
    const loaded = await load(fixture('BGC0000708-BGC0000713.v39'));
    // OV-2703: the withdrawn stored figure gives back the Results and the view from before it.
    assert.deepEqual(previewEvents.map(([name]) => name), ['hide', 'show', 'restore']);
    assert.deepEqual(previewEvents[2].slice(0, 2), ['restore', { zoom: 1.3, canvasPan: { x: 5, y: -7 } }]);
    assert.equal(previewEvents[2].at(-1), results);
    assert.equal(loaded.status, 'error');
    assert.equal(loaded.error.code, 'HELPER_PROTOCOL');
    assert.equal(loaded.error.operation, 'upgradeLegacySession');
    assert.equal(state.errorLog.value, loaded.error);
    assert.deepEqual(drawingsShown(), drawings);
    assert.equal(state.results.value, results);
  } finally {
    setLegacySessionUpgrader(pythonLegacySessionUpgrader(workerCalls));
  }
});
