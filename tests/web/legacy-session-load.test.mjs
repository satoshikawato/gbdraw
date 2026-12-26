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
import { displayedLegendRows, withTreeSerializer } from './helpers/displayed-legend-rows.mjs';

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
const { installSvgDom, serializeSvgTree } = await import('../../tools/svg-dom.mjs');
installSvgDom();
installSessionImportWorker();

const sessionConfig = await import('../../gbdraw/web/js/services/config.js');
const { setLegacySessionUpgrader } = await import('../../gbdraw/web/js/services/legacy-session-upgrade.js');
sessionConfig.setUnmanagedConfigOverrideValidator(async (payload) => ({ result: await validateWebConfigOverrides(payload) }));
const { state } = await import('../../gbdraw/web/js/state.js');
const { exportSession, importSession } = callerSession(sessionConfig, state, await sessionRollbackPort(state));

const fixture = (name) => JSON.parse(gunzipSync(readFileSync(new URL(`../fixtures/sessions/${name}.gbdraw-session.json.gz`, import.meta.url))));
// Python's conversion of a file: its document, with the row lists of its Legend that the mode split moves, as it holds
// them (or those given).
const pythonUpgrade = async (document, legendRowLists = null) => JSON.parse(await evaluatePython(`
import json
from gbdraw.session_io import _SLICE_LEGEND_ROW_LISTS
from gbdraw.web_support.legacy_session import legacy_session_to_drawings_json
sent = json.loads(payload)
legend = ((sent["document"].get("editorState") or {}).get("legend") or {})
rows = sent["rows"] if sent["rows"] is not None else {
    store: legend[store] for store in _SLICE_LEGEND_ROW_LISTS if store in legend
}
result = legacy_session_to_drawings_json(json.dumps(sent["document"]), "null", json.dumps(rows))
`, JSON.stringify({ document, rows: legendRowLists })));
const workerCalls = [];
const workerRequests = [];
setLegacySessionUpgrader(pythonLegacySessionUpgrader(workerCalls, [], workerRequests));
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

// OV-4380: a Session 27-44 saved its rule rows keyed by their caption, in its Legend edits and in the rows of its
// stored Results. Python's conversion moves the edits to the ids of the rules and names the re-keys in its reply;
// Load moves the stored Results' rows with them (`rekeySavedRuleRows`), so the shown row is the edited one. A Session
// 39's Results come beside the document (no catalog), a Session 40's in it; the 40 saved the caption's color
// (`originalColors`), so its caption row stays too (`kept`).
const RULE_ROW = 'rule:["CDS","gene_kind","biosynthetic$"]';
const legendKeysOf = (content) => [...String(content).matchAll(/<g\b[^>]*\bdata-legend-key="([^"]*)"/g)]
  .map(([, key]) => key.replaceAll('&quot;', '"').replaceAll('&amp;', '&'));
for (const [name, read, keys, options] of [
  ['BGC0000708-BGC0000709-rc.v39', () => fixture('BGC0000708-BGC0000709-rc.v39'), [RULE_ROW], {}],
  ['BGC0000708-BGC0000713.v40-schema5', () => JSON.parse(readFileSync(new URL('../fixtures/sessions/BGC0000708-BGC0000713.v40-schema5.json', import.meta.url))),
    ['Core biosynthetic genes', RULE_ROW], {}]
]) {
  test(`a ${name} Load moves the stored Result's rule row to the rule's id with the Legend edit Python moved`, options, async () => {
    const session = read();
    session.editorState = { ...session.editorState, legend: { ...session.editorState?.legend, colorOverrides: { 'Core biosynthetic genes': '#000000' } } };
    // The admitted Result is written from its changed tree, so its moved rows show in its text.
    const textSerializer = globalThis.XMLSerializer;
    globalThis.XMLSerializer = class { serializeToString(node) { return serializeSvgTree(node); } };
    const loaded = await load(session).finally(() => { globalThis.XMLSerializer = textSerializer; });
    assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
    const shown = state.activeDrawing();
    assert.equal(shown.mode, 'linear');
    assert.equal(shown.legendColorOverrides[RULE_ROW], '#000000');
    // The keys of the Result's Legend rows, each once (this figure lists its Legend rows twice).
    const rowKeys = new Set(legendKeysOf(state.results.value[0].content));
    assert.deepEqual([...rowKeys].filter((key) => key === RULE_ROW || key === 'Core biosynthetic genes'), keys);
  });
}

// OV-4762 (D-101): a Session 44 whose rule `duplicate protein` was recolored after its first Generate
// (#c83366 to #ff0000) holds the drawn fill in its row's entry and the first draw's in `originalColors`, and a
// Legend stroke on the row. Python's migration reads the Legend rows as the file holds them on both surfaces:
// what Web Load sends it re-keys the row as the CLI's read of the file does, to the rule's id, stroke and all.
// A second rule, added after the last Generate, takes the caption of the renderer row `tRNA` in another fill: the
// row's stored color tells the CLI that `tRNA` is another fill's row (its key is `tRNA [#00aa00]`), and Load must
// send that color too, or the re-key would hand the renderer row's key to the rule. A third rule's row, drawn after
// the first Generate (so not in `originalOrder`, an editor row to Load), carries a Legend color: the re-key reads the
// row's stored fill, not the Legend color Load's read shows for it, and the Legend color moves to the rule's id.
const RECOLORED_RULE_STROKE = { originalStrokeColor: 'none', originalStrokeWidth: 0, strokeColor: '#000000', strokeWidth: 2 };
const recoloredRuleSession = () => {
  const session = fixture('feature-edits-circular-copies.v44');
  const [rule] = session.config.rules;
  assert.deepEqual([rule.cap, rule.color], ['duplicate protein', '#c83366']);
  session.config.rules = [{ ...rule, color: '#ff0000' }, { feat: 'tRNA', qual: 'product', val: 'tRNA-Leu', color: '#00aa00', cap: 'tRNA' },
    { feat: 'CDS', qual: 'product', val: 'late', color: '#3366cc', cap: 'late protein' }];
  const { legend } = session.editorState;
  legend.entries.splice(1, 0, { ...legend.entries[0], caption: 'duplicate protein', originalCaption: 'duplicate protein', color: '#ff0000' },
    { ...legend.entries[0], caption: 'late protein', originalCaption: 'late protein', color: '#3366cc' });
  legend.colorOverrides = { ...legend.colorOverrides, 'late protein': '#000000' };
  legend.originalOrder.splice(1, 0, 'duplicate protein');
  legend.originalColors['duplicate protein'] = '#c83366';
  legend.strokeOverrides = { 'duplicate protein': RECOLORED_RULE_STROKE };
  return session;
};
// The rekeys of the CLI's read of a file (`_upgraded_session`, as `gbdraw/cli_utils/session.py` reads it).
const cliRuleRowRekeys = async (session) => JSON.parse(await evaluatePython(`
import json, os, tempfile
import gbdraw.session_io as session_io
from gbdraw.session import _upgraded_session, load_session_document
real = session_io.legend_rule_row_rekeys
calls = []
def logged(*args, **kwargs):
    out = real(*args, **kwargs)
    calls.extend(out)
    return out
session_io.legend_rule_row_rekeys = logged
try:
    with tempfile.TemporaryDirectory() as directory:
        path = os.path.join(directory, "recolored.gbdraw-session.json")
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(payload)
        _upgraded_session(load_session_document(path), None, checked=False)
finally:
    session_io.legend_rule_row_rekeys = real
result = json.dumps(calls)
`, JSON.stringify(session)));
test('a Session 44 Load re-keys a rule row recolored after its first Generate as the CLI\'s read of the file does', async () => {
  const session = recoloredRuleSession();
  const ruleRowRekeys = (rekeys) => rekeys.map(({ fromKey, toKeys, kept }) => ({ fromKey, toKeys, kept }));
  const cli = ruleRowRekeys(await cliRuleRowRekeys(session));
  // Three per mode slice of the split file, each to its rule's id: the recolored rule's row and the later rule's
  // row from their captions; the added rule's from `tRNA [#00aa00]` in the slice whose Legend lists the row `tRNA`,
  // from `tRNA` in the other mode's slice, whose Legend lists no row.
  assert.deepEqual(cli.map(({ fromKey }) => fromKey),
    ['duplicate protein', 'late protein', 'tRNA [#00aa00]', 'duplicate protein', 'late protein', 'tRNA']);
  assert.ok(cli.every(({ toKeys, kept }) => toKeys.length === 1 && !kept), JSON.stringify(cli));
  workerCalls.length = 0;
  const loaded = await load(session);
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.equal(workerCalls.length, 1);
  // What Load sent Python, read by Python as Load's Worker call reads it.
  const [sent] = workerRequests.slice(-1);
  assert.deepEqual(ruleRowRekeys((await pythonUpgrade(sent.document, sent.legendRowLists)).ruleRowRekeys), cli);
  const [ruleId] = cli[0].toKeys;
  assert.deepEqual(Object.keys(state.activeDrawing().legendStrokeOverrides), [ruleId]);
  assert.equal(state.activeDrawing().legendStrokeOverrides[ruleId].strokeWidth, RECOLORED_RULE_STROKE.strokeWidth);
  const [lateRuleId] = cli[1].toKeys;
  assert.equal(state.activeDrawing().legendColorOverrides[lateRuleId], '#000000');
  assert.equal(Object.hasOwn(state.activeDrawing().legendColorOverrides, 'late protein'), false);
});

// OV-4762 (D-103): Load hands the rule-row re-key the file's Legend row lists in their own field, and nothing else
// reads them. The Legend colors and strokes each drawing holds after Load, by row key, and those of the drawing that
// opens in a Session 51 document.
const legendEditsOf = ({ colorOverrides = {}, strokeOverrides = {} }) => ({
  colors: { ...colorOverrides }, strokes: Object.keys(strokeOverrides).sort()
});
const shownLegendEdits = () => legendEditsOf({
  colorOverrides: state.activeDrawing().legendColorOverrides, strokeOverrides: state.activeDrawing().legendStrokeOverrides
});
const documentLegendEdits = (document, id) => legendEditsOf(document.drawings.find((drawing) => drawing.id === id).editorState.legend);
// The CLI's read of a file (`_upgraded_session`): its Session 51 document.
const cliDocument = async (session) => JSON.parse(await evaluatePython(`
import json, os, tempfile
from gbdraw.session import _upgraded_session, load_session_document
with tempfile.TemporaryDirectory() as directory:
    path = os.path.join(directory, "session.gbdraw-session.json")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(payload)
    result = json.dumps(_upgraded_session(load_session_document(path), None, checked=False).document.to_dict())
`, JSON.stringify(session)));
// RV9d H1: a Session 44 written by fe6861f06 keeps a renamed renderer row's key, so `GC skew (+)` renamed `AT skew`
// frees the name `GC skew (+)`, which `GC content` then takes; the Legend color and stroke of the row that shows
// `AT skew` are keyed by that caption. Load keys them by row once, as the CLI does: they stay on `GC skew (+)`.
test('a Session 44 Load keeps the Legend edits of a row whose name another row took, as the CLI\'s read of the file does', async () => {
  const session = fixture('feature-edits-circular-copies.v44');
  const { legend } = session.editorState;
  const rowAt = (key) => legend.entries.findIndex((entry) => (entry.originalCaption || entry.caption) === key);
  const skew = rowAt('GC skew (+)');
  const gc = rowAt('GC content');
  legend.entries[skew] = { ...legend.entries[skew], caption: 'AT skew', originalCaption: 'GC skew (+)' };
  legend.entries[gc] = { ...legend.entries[gc], caption: 'GC skew (+)', originalCaption: 'GC content' };
  legend.colorOverrides = { 'AT skew': '#111111' };
  legend.strokeOverrides = { 'AT skew': RECOLORED_RULE_STROKE };
  const cli = await cliDocument(session);
  const expected = documentLegendEdits(cli, cli.ui.activeDrawingId);
  assert.deepEqual(expected, { colors: { 'GC skew (+)': '#111111' }, strokes: ['GC skew (+)'] });
  const loaded = await load(session);
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.equal(state.activeDrawingId.value, cli.ui.activeDrawingId);
  assert.deepEqual(shownLegendEdits(), expected);
});
// RV9d H2: a Session 30 (read by Load through `normalizeSessionData`, which keeps no color of a renderer row) with a
// rule added after the last Generate, captioned like the renderer row `other proteins` (#dddddd) in another fill.
// The row's stored color tells the re-key that `other proteins` is the renderer row's, so its Legend color and stroke
// stay on it, as in Python's conversion of the file (the CLI refuses a Session 27-30).
test('a Session 30 Load keeps a renderer row\'s Legend edits when a later rule takes its caption, as Python\'s conversion of the file does', async () => {
  const session = fixture('BGC0000708-BGC0000713.v30');
  session.config.rules = [...session.config.rules, { feat: 'CDS', qual: 'product', val: 'hypothetical', color: '#00aa00', cap: 'other proteins' }];
  session.editorState.legend.colorOverrides = { 'other proteins': '#000000' };
  session.editorState.legend.strokeOverrides = { 'other proteins': RECOLORED_RULE_STROKE };
  const converted = await pythonUpgrade(session);
  const expected = documentLegendEdits(converted.document, converted.document.ui.activeDrawingId);
  assert.deepEqual(expected, { colors: { 'other proteins': '#000000' }, strokes: ['other proteins'] });
  const loaded = await load(session);
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.equal(state.activeDrawingId.value, converted.document.ui.activeDrawingId);
  assert.deepEqual(shownLegendEdits(), expected);
});
// RV9e N1: a Session 30 that release 0.13.0 saved after a mode switch holds its Result's mode in
// `cliInvocation.mode` and the mode shown in `ui.mode`; the mode split moves the file's Legend rows and edits to the
// Result mode's slice. A rule added after the last Generate takes the caption of the renderer row `CDS` in another
// fill, and the row `CDS` carries a Legend color and a stroke. The re-key reads the file's rows in the slice the split
// moved them to, so in each drawing the rekeys and the Legend colors and strokes are those of Python's conversion of
// the file: the edits stay on the renderer row `CDS` of the Result mode's drawing.
for (const [name, resultMode] of [['mode-switch-circular-result-linear-shown.v30', 'circular'], ['mode-switch-linear-result-circular-shown.v30', 'linear']]) {
  test(`a Session 30 saved after a mode switch keeps a renderer row's Legend edits in its ${resultMode} Result's drawing at Load, as Python's conversion of the file does`, async () => {
    const session = fixture(name);
    assert.notEqual(session.cliInvocation.mode, session.ui.mode);
    assert.equal(session.cliInvocation.mode, resultMode);
    session.config.rules = [...(session.config.rules || []), { feat: 'CDS', qual: 'product', val: 'hypothetical', color: '#00aa00', cap: 'CDS' }];
    session.editorState.legend.colorOverrides = { CDS: '#000000' };
    session.editorState.legend.strokeOverrides = { CDS: RECOLORED_RULE_STROKE };
    const converted = await pythonUpgrade(session);
    const bySlice = (rekeys) => rekeys.map(({ fromKey, toKeys, kept, slice }) => ({ slice, fromKey, toKeys, kept }));
    const expectedRekeys = bySlice(converted.ruleRowRekeys);
    assert.deepEqual(expectedRekeys.filter(({ slice }) => slice === resultMode).map(({ fromKey }) => fromKey), ['CDS [#00aa00]']);
    const expected = Object.fromEntries(converted.document.drawings.map((drawing) => [drawing.mode, legendEditsOf(drawing.editorState.legend)]));
    assert.deepEqual(expected[resultMode], { colors: { CDS: '#000000' }, strokes: ['CDS'] });
    workerCalls.length = 0;
    const loaded = await load(session);
    assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
    assert.equal(workerCalls.length, 1);
    const [sent] = workerRequests.slice(-1);
    assert.deepEqual(bySlice((await pythonUpgrade(sent.document, sent.legendRowLists)).ruleRowRekeys), expectedRekeys);
    assert.deepEqual(Object.fromEntries(state.drawingList().map((drawing) => [drawing.mode, legendEditsOf({
      colorOverrides: drawing.legendColorOverrides, strokeOverrides: drawing.legendStrokeOverrides
    })])), expected);
  });
}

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
  const loaded = await withTreeSerializer(() => load(fixture('BGC0000708-BGC0000713.v30')));
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.equal(state.featureExtractionPending.value, false);
  const shown = Object.fromEntries(state.drawingList().map((drawing) => [drawing.mode, {
    active: drawing.id === state.activeDrawingId.value,
    fills: drawing.featureColorOverrides,
    rules: drawing.manualSpecificRules.map(({ cap, color, qual, val }) => [cap, color, qual, val]),
    legend: drawing.legendEntries.value.map(({ originalCaption, caption, color }) => [originalCaption, caption, color])
  }]));
  const rules = [
    ['Core biosynthetic genes', '#d03535', 'gene_kind', 'biosynthetic$'],
    ['Additional biosynthetic genes', '#f787a9', 'gene_kind', 'biosynthetic-additional'],
    ['Transport-related genes', '#577edb', 'gene_kind', 'transport'],
    ['Regulatory genes', '#57b767', 'gene_kind', 'regulatory']
  ];
  // Its rows hold no color: the swatches the Session recorded are Python's (OV-282), which the rows show.
  // Each rule row's caption had its fill, so the move cannot tell whether a
  // renderer row joined it: it keeps a record under the caption and adds one
  // under the rule id (D-53). The Legend tab lists only the rows the shown
  // Result draws, so neither record is listed twice (checked in a browser at
  // Load and after a Generate, D-56). The name a rule row had is its rule's
  // caption, its one carrier (D-106): the rules keep their captions and the
  // record under the rule id is named by its key.
  const ruleId = (qual, val) => `rule:${JSON.stringify(['CDS', qual, val])}`;
  assert.deepEqual(shown, {
    linear: {
      active: true, fills: {}, rules,
      legend: [
        ...rules.flatMap(([caption, , qual, val]) => [[caption, caption, undefined], [ruleId(qual, val), ruleId(qual, val), undefined]]),
        ['other proteins', 'other proteins', undefined]
      ]
    },
    circular: { active: false, fills: {}, rules, legend: [] }
  });
  // The figure shown after Load is the one the Session saved: the live preview of the drawing's edits over it changes
  // no row's name, fill or stroke.
  const drawn = await displayedLegendRows(state, state.activeDrawing());
  assert.ok(drawn.stored.length > 0, 'the shown Result draws a Legend');
  assert.deepEqual(drawn.shown, drawn.stored);
  const { displayedLegendRowColors } = await import('../../gbdraw/web/js/app/candidate-render.js');
  const colors = displayedLegendRowColors(state, state.activeDrawing(), []);
  assert.deepEqual(state.activeDrawing().legendEntries.value.map((entry) => [entry.originalCaption, colors.listed(entry)]),
    [...rules.flatMap(([caption, color, qual, val]) => [[caption, color], [ruleId(qual, val), color]]), ['other proteins', '#dddddd']]);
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
    result: { document: {}, storedResults: {}, resultSetSources: {}, warnings, movedAnnotationTargets: 0, ruleRowRekeys: [] }
  });
  const sent = { code: 'hash-selector-unmapped', path: 'config.rules', effect: 'changed', count: 2 };
  assert.deepEqual((await upgradeLegacySession({}, {}, { upgrade: reply([sent]) })).warnings, [sent]);
  await assert.rejects(upgradeLegacySession({}, {}, { upgrade: reply([{ ...sent, code: 'hash-rule-unread' }]) }),
    { code: 'RESULT_INVALID' });
});

// Python moves a v0.14.5 rule row only to the rules that draw it now (`legend_rule_row_rekeys`): a move to no rule
// is no reply Load reads.
test('the conversion reply is refused when a rule row moves to no rule', async () => {
  const { upgradeLegacySession } = await import('../../gbdraw/web/js/services/legacy-session-upgrade.js');
  const reply = (toKeys) => async () => ({
    result: {
      document: {}, storedResults: {}, resultSetSources: {}, warnings: [], movedAnnotationTargets: 0,
      ruleRowRekeys: [{ fromKey: 'tRNA', toKeys, name: 'tRNA', kept: false, slice: 'circular' }]
    }
  });
  const moved = ['rule:["tRNA","product","x"]'];
  assert.deepEqual((await upgradeLegacySession({}, {}, { upgrade: reply(moved) })).ruleRowRekeys.map(({ toKeys }) => toKeys), [moved]);
  await assert.rejects(upgradeLegacySession({}, {}, { upgrade: reply([]) }), { code: 'RESULT_INVALID' });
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
