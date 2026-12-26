// E1b (PR-E): a value Load changed without a row, kept invalid, or refused is
// read before the dialog with a row (D1b section 1, E1a residuals); the loaded
// state saves (a Session 27-39 is saved only after Generate, so it is loaded only).
import assert from 'node:assert/strict';
import { test } from 'node:test';
import { readFileSync } from 'node:fs';
import { gunzipSync } from 'node:zlib';
import { File } from 'node:buffer';
import { installSessionImportWorker } from './helpers/session-import-node.mjs';
import { evaluatePython, validateWebConfigOverrides, pythonLegacySessionUpgrader } from './helpers/python-evaluator.mjs';
import { installSvgDom } from '../../tools/svg-dom.mjs';
import { modeDrawing } from './helpers/drawing-state.mjs';
import { callerSession } from './helpers/session-caller.mjs';
import { sessionRollbackPort } from './helpers/session-rollback-port.mjs';
import { savedDrawingView } from './helpers/saved-drawing-view.mjs';
import { gallerySessionDocument, sessionLoadEvent, readSavedSession } from './helpers/session-documents.mjs';

globalThis.window = {
  Vue: {
    ref: (value) => ({ value }), reactive: (value) => value,
    computed: (getter) => ({ get value() { return getter(); } }),
    nextTick: async () => {}
  },
  DOMPurify: { sanitize: (value) => value }
};
globalThis.document = { createElement: () => ({ click: () => {} }) };
installSvgDom();
globalThis.File = File;
globalThis.alert = () => {};
installSessionImportWorker();
// A Session 27-44 moves to a Session 49 in Python, as the composition root's
// Worker port does it (DESIGN 4.3).
const { setLegacySessionUpgrader, upgradeLegacySession } = await import('../../gbdraw/web/js/services/legacy-session-upgrade.js');
setLegacySessionUpgrader(pythonLegacySessionUpgrader());

const sessionConfig = await import('../../gbdraw/web/js/services/config.js');
const { setUnmanagedConfigOverrideValidator, installShownDrawing } = sessionConfig;
setUnmanagedConfigOverrideValidator(async (payload) => ({ result: await validateWebConfigOverrides(payload) }));
const { transformLegacyResultSvg } = await import('../../gbdraw/web/js/app/app-setup.js');
const { describeLoadRepairs } = await import('../../gbdraw/web/js/utils/load-repairs.js');
const { state } = await import('../../gbdraw/web/js/state.js');
await (await import('./helpers/drawing-state.mjs')).addStartLinearDrawing();
// A one-mode Load makes no drawing of the other mode (D-15-120); a case that needs the pair adds it as the offer tab does.
const addPairDrawings = await (await import('./helpers/drawing-state.mjs')).modeDrawingsAdder();
const drawnModes = () => state.drawingList().map((drawing) => drawing.mode);
const { exportSession, importSession } = callerSession(sessionConfig, state, await sessionRollbackPort(state));
const { orderedConservationSources } = await import('../../gbdraw/web/js/services/conservation-series.js');

const fixture = (name) => {
  const bytes = readFileSync(new URL(`../fixtures/sessions/${name}`, import.meta.url));
  return JSON.parse(name.endsWith('.gz') ? gunzipSync(bytes) : bytes);
};
const GALLERY = Object.fromEntries(await Promise.all(['lambda_basic_linear', 'tobacco-chloroplast'].map(async (id) => [id, await gallerySessionDocument(id)])));
const gallery = (name) => structuredClone(GALLERY[name.replace('.gbdraw', '')]);
const VECTORS = JSON.parse(readFileSync(new URL('../fixtures/session_admission_vectors.json', import.meta.url), 'utf8'));
const input = (value) => sessionLoadEvent(value);
const BASES = {
  v30: () => fixture('BGC0000708-BGC0000713.v30.gbdraw-session.json.gz'),
  v44: () => fixture('HmmtDNA_basic_circular.v44-schema8.gbdraw-session.json.gz'),
  v44L: () => fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz'),
  // A Linear Web Session 50 of one mode: its Circular slice is left out.
  v50L: () => {
    const session = fixture('web-linear-wrap-preserved.v50.gbdraw-session.json.gz');
    delete session.modes.circular;
    return session;
  },
  so46: () => structuredClone(VECTORS.bases['settings-only-46'].document),
  // The bundled Gallery Session is a 49: a leaf is edited in its drawing (`drawings[0]`), and a row names it there.
  g47L: () => gallery('lambda_basic_linear.gbdraw'),
  // tests/utils/two_mode_session.py: a Circular Session 46 with a Linear `otherModeResult`.
  twoMode: () => evaluatePython('from tests.utils.two_mode_session import two_mode_session\nresult = two_mode_session()')
};
const set = (value, path, leaf) => {
  const parts = path.split('.');
  const container = parts.slice(0, -1).reduce((current, part) => current[part], value);
  container[parts.at(-1)] = leaf;
  return value;
};
const load = async (file) => {
  const loaded = await importSession(await input(file), { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
  assert.ok(['ok', 'legacy'].includes(loaded.status), JSON.stringify(loaded.error));
  return loaded.repairs.map(({ code, path }) => `${code} ${path}`);
};
const saved = async () => {
  const result = await exportSession('E1b', { askChoice: async () => 'download' });
  assert.equal(result?.status, 'saved', JSON.stringify(result?.error ?? result));
  return await readSavedSession(result.blob);
};
// A 49 Load names a place in `drawings` by its index: `drawings.0.x` is the row `drawings[0].x`.
const rowOf = (path) => path.replace(/\.(\d+)(?=\.|$)/g, '[$1]');
const LINEAR_SEQ = 'webFiles.bindings.linearSeqs.0';

// [base, the edited path, the stored value, the rows, a check of the loaded state]
const CASES = [
  // OV-568: a Linear card's crop and genetic code, read once by the Files reader.
  ['so46', `${LINEAR_SEQ}.region_start`, 'abc', ['setting-replaced webFiles.bindings.linearSeqs[0].region_start'],
    () => assert.deepEqual(drawnModes(), ['circular'], 'a Circular Load makes no Linear drawing to hold the card')],
  ['so46', `${LINEAR_SEQ}.region_end`, [1], ['setting-replaced webFiles.bindings.linearSeqs[0].region_end'],
    () => assert.deepEqual(drawnModes(), ['circular'], 'a Circular Load makes no Linear drawing to hold the card')],
  ['so46', `${LINEAR_SEQ}.losat_gencode`, 'x', ['setting-replaced webFiles.bindings.linearSeqs[0].losat_gencode'],
    () => assert.deepEqual(drawnModes(), ['circular'], 'a Circular Load makes no Linear drawing to hold the card')],
  // An orientation that is no boolean is not used (D1b: changed, U false), its text included.
  ['so46', `${LINEAR_SEQ}.region_reverse`, 'true', ['setting-replaced webFiles.bindings.linearSeqs[0].region_reverse'],
    () => assert.deepEqual(drawnModes(), ['circular'], 'a Circular Load makes no Linear drawing to hold the card')],
  ['so46', `${LINEAR_SEQ}.definition`, 5, ['setting-replaced webFiles.bindings.linearSeqs[0].definition'],
    () => assert.deepEqual(drawnModes(), ['circular'], 'a Circular Load makes no Linear drawing to hold the card')],
  ['v30', 'files.linearSeqs.0.losat_gencode', 0, ['setting-replaced files.linearSeqs[0].losat_gencode']],
  // OV-595: the PNG DPI is one of the choices the DPI menu lists.
  ['g47L', 'ui.downloadDpi', 'abc', ['setting-replaced ui.downloadDpi'], () => assert.equal(Number(state.downloadDpi.value), 300)],
  ['g47L', 'ui.downloadDpi', '600', [], () => assert.equal(Number(state.downloadDpi.value), 600)],
  // OV-594: an input type of no kind; the request's own type wins without a row.
  // A Session 51 project ui holds no input type (OV-4613): a Session 50 holds it in its one ui.
  ['v50L', 'ui.cInputType', 5, ['setting-replaced ui.cInputType'], () => assert.deepEqual(drawnModes(), ['linear'], 'a Linear Load makes no Circular drawing to hold the type')],
  ['v50L', 'ui.lInputType', 5, [], () => assert.equal(modeDrawing(state, 'linear').inputType.value, 'gb')],
  ['v44', 'ui.cInputType', 'zip', [], () => assert.equal(modeDrawing(state, 'circular').inputType.value, 'gb')],
  // K19: a settings-only Session's mode of no mode (the request's mode wins in a full one).
  ['so46', 'ui.mode', 'zigzag', ['setting-replaced ui.mode'], () => assert.equal(state.mode.value, 'circular')],
  ['v50L', 'ui.mode', 'zigzag', [], () => assert.equal(state.mode.value, 'linear')],
  // OV-4613: a Session 51 project ui holds no mode; Load drops it with a row, and the drawing's mode wins.
  ['g47L', 'ui.mode', 'zigzag', ['session-field-dropped ui.mode'], () => assert.equal(state.mode.value, 'linear')],
  // RL-D: a drawing's feature color edits and label rows read per entry.
  ['g47L', 'drawings.0.features.featureColorOverrides', { a: 5, b: 'notacolor', c: { color: '#ff0000', caption: 'x' } },
    ['setting-entries-dropped drawings[0].features.featureColorOverrides'],
    () => assert.deepEqual(modeDrawing(state, 'linear').featureColorOverrides, { c: { color: '#ff0000', caption: 'x' } })],
  // OV-866: an edit map of another kind (a list) is dropped as its row says, not read by index.
  ['g47L', 'drawings.0.features.featureColorOverrides', ['#ff0000'],
    ['setting-replaced drawings[0].features.featureColorOverrides'],
    () => assert.deepEqual(modeDrawing(state, 'linear').featureColorOverrides, {})],
  ['g47L', 'drawings.0.features.labelOverrideRows', [5, 'x', { recordId: '*', featureType: 'CDS', qualifier: 'product', valueRegex: 'x', labelText: 'y' }],
    ['setting-entries-dropped drawings[0].features.labelOverrideRows'],
    () => assert.equal(modeDrawing(state, 'linear').canonicalLabelOverrideRows.value.length, 1)],
  // OV-578: the alignment plan and record translations of a settings-only file.
  ['so46', 'modes.linear.config.linearRecordLayout.similarityAlignment', 'junk',
    ['setting-replaced modes.linear.config.linearRecordLayout.similarityAlignment'], () => assert.equal(state.similarityAlignmentPlan.value, null)],
  ['so46', 'modes.linear.config.linearRecordLayout.recordTranslations', 'nope',
    ['setting-replaced modes.linear.config.linearRecordLayout.recordTranslations'], () => assert.deepEqual(state.linearRecordTranslations.value, [])],
  // E1a residuals: LOSAT execution settings are no slice field of a Session 46 (E-OD03).
  ['g47L', 'drawings.0.config.losat.executionMode', 'serial', ['setting-replaced drawings[0].config.losat.executionMode'],
    () => assert.equal(state.losatExecution.executionMode, 'auto')],
  // An older Linear visibility that is no boolean is dropped with a row on every path.
  ['v30', 'config.adv.linear_show_accession', 'yes', ['setting-replaced config.adv.linear_show_accession'],
    () => assert.equal(modeDrawing(state, 'linear').adv.linear_accession_visibility, 'show')],
  ['v44', 'config.adv.linear_show_length', 'yes', ['setting-replaced config.adv.linear_show_length']],
  // Unknown fields of a qualifier priority row, an annotation set and a comparison edge (E-OD03, E-OD12).
  ['v44', 'config.qualifierPriorityRules', [{ feat: 'CDS', order: 'product', zzz: 1 }], ['setting-replaced config.qualifierPriorityRules[0].zzz']],
  ['v44', 'config.annotationSets', [{ id: 'a', annotations: [], zzz: 1 }], ['setting-replaced config.annotationSets[0].zzz']],
  // The two Linear font sizes are read as settings (a positive number or unset).
  ['g47L', 'drawings.0.config.adv.scale_font_size', 'big', ['setting-replaced drawings[0].config.adv.scale_font_size'],
    () => assert.equal(modeDrawing(state, 'linear').adv.scale_font_size, null)],
  ['g47L', 'drawings.0.config.adv.ruler_label_font_size', '14', [], () => assert.equal(Number(modeDrawing(state, 'linear').adv.ruler_label_font_size), 14)],
  // A7i at a Session 46: recordsOff of another kind, an entry of no key, an unbound uid.
  ['g47L', 'drawings.0.config.recordsOff', 'x', ['setting-replaced drawings[0].config.recordsOff']],
  ['so46', 'modes.linear.config.recordsOff', [5], ['setting-entries-dropped modes.linear.config.recordsOff']],
  ['so46', 'modes.linear.config.recordsOff', ['unbound'], [], () => assert.deepEqual([...modeDrawing(state, 'linear').recordsOff], [])],
  // OV-822: a null over a settings group merges nothing (E-OD06), and the group keeps its defaults.
  ['g47L', 'drawings.0.config.losat.blastp', null, [], () => assert.equal(typeof modeDrawing(state, 'linear').losat.blastp, 'object')],
  ['so46', 'modes.circular.config.losat.blastp', null, []]
];

for (const [base, path, value, rows, check] of CASES) {
  test(`E1b: ${base} ${path} = ${JSON.stringify(value)} loads with ${rows.length ? rows.join(', ') : 'no row'}`, async () => {
    assert.deepEqual(await load(set(BASES[base](), path, value)), rows);
    check?.();
    if (base !== 'v30') await saved();
  });
}

// K14 (D1c 4.3): record display drafts of no list are read before the dialog
// by the reader the apply uses, so Load applies what the dialog lists and
// nothing acts after the commit point. The dialog's wording is the owner's.
test('K14: record display drafts of no list are listed before the dialog and applied as listed', async () => {
  const configFile = () => {
    const config = structuredClone(BASES.g47L().drawings[0].config);
    installShownDrawing('linear');
    return config;
  };
  const cases = [
    ['g47L', () => BASES.g47L(), 'drawings.0.config.recordDisplayDrafts', 'linear'],
    ['v44', () => BASES.v44(), 'config.recordDisplayDrafts', 'circular'],
    ['configuration file', configFile, 'recordDisplayDrafts', 'linear']
  ];
  await load(BASES.g47L());
  for (const [name, base, path, mode] of cases) {
    for (const value of [{}, 'x', 5, true]) {
      addPairDrawings();
      const drawing = modeDrawing(state, mode);
      drawing.recordDisplayDrafts.splice(0, drawing.recordDisplayDrafts.length, {
        sourceUid: 'held', selector: '#1', recordId: 'held', topologyOverride: null, startCoordinate: null,
        reverseComplementOverride: null, anchorIntent: null
      });
      const dialogs = [];
      const details = [];
      const loaded = await importSession(await input(set(base(), path, value)), {
        transformLegacyResultSvg, confirmLoadRepairs: async (dialog) => { dialogs.push(dialog.items); details.push(dialog.details); return true; }
      });
      const label = `${name} ${JSON.stringify(value)}`;
      assert.ok(['ok', 'legacy'].includes(loaded.status), `${label}: ${JSON.stringify(loaded.error)}`);
      assert.deepEqual(loaded.repairs.map(({ code, path: at }) => `${code} ${at}`), [`setting-replaced ${rowOf(path)}`], label);
      const described = describeLoadRepairs(loaded.repairs, name === 'configuration file' ? 'configuration' : 'session');
      assert.deepEqual(dialogs, [described?.items], label);
      assert.deepEqual(details, [described?.details], label);
      assert.equal(dialogs[0].length, 1, label);
      assert.match(dialogs[0][0], /^[A-Za-z ]+: the saved value ".*" cannot be used; the default is used instead\.$/, label);
      assert.ok(details[0][0].startsWith(`${rowOf(path)} = "`), `${label}: ${details[0]}`);
      // A Session Load makes new drawing states; a configuration file keeps the drawing.
      assert.deepEqual([...modeDrawing(state, mode).recordDisplayDrafts], [], label);
    }
  }
  // OV-1814: a Save right after the bare-configuration Loads is refused (`c_gb` required) with the earlier
  // Session's Circular drawing still held; the Save checks the state of a Session Load.
  await load(BASES.g47L());
  await saved();
});

// OV-892 (E-OD26): a stored Label blacklist that is no text keeps today's
// text (`String(value)`, nothing for null), listed when it is an object, a list
// or a boolean; a number reads as its text with no row. One table row serves a
// Session slice, a Session 44 draft and a configuration file.
test('OV-892: a Label blacklist that is no text is listed and keeps its text', async () => {
  const configFile = () => {
    const config = structuredClone(BASES.g47L().drawings[0].config);
    installShownDrawing('linear');
    return config;
  };
  const cases = [
    ['g47L', () => BASES.g47L(), 'drawings.0.config.blacklistText', 'linear'],
    ['v44', () => BASES.v44(), 'config.blacklistText', 'circular'],
    ['configuration file', configFile, 'blacklistText', 'linear']
  ];
  await load(BASES.g47L());
  for (const [name, base, path, mode] of cases) {
    for (const [value, text, listed] of [
      [{ a: 1 }, '[object Object]', true], [['x', 'y'], 'x,y', true], [true, 'true', true], [false, '', true],
      [5, '5', false], [null, '', false]
    ]) {
      const dialogs = [];
      const details = [];
      const loaded = await importSession(await input(set(base(), path, value)), {
        transformLegacyResultSvg, confirmLoadRepairs: async (dialog) => { dialogs.push(dialog.items); details.push(dialog.details); return true; }
      });
      const label = `${name} ${JSON.stringify(value)}`;
      assert.ok(['ok', 'legacy'].includes(loaded.status), `${label}: ${JSON.stringify(loaded.error)}`);
      assert.deepEqual(loaded.repairs.map(({ code, path: at }) => `${code} ${at}`), listed ? [`setting-replaced ${rowOf(path)}`] : [], label);
      const described = describeLoadRepairs(loaded.repairs, name === 'configuration file' ? 'configuration' : 'session');
      assert.deepEqual(dialogs, listed ? [described?.items] : [], label);
      assert.deepEqual(details, listed ? [described?.details] : [], label);
      if (listed) assert.ok(details[0][0].startsWith(`${rowOf(path)}`), `${label}: ${details[0]}`);
      assert.equal(modeDrawing(state, mode).manualBlacklist.value, text, label);
    }
  }
});

test('E1b: an unknown field of a stored comparison edge is dropped with a row (E-OD12)', async () => {
  const session = BASES.g47L();
  session.drawings[0].config.linearComparisonPlan.edges = [{
    id: 'e1', queryUid: 'a', subjectUid: 'b', included: false, fileActive: false, losatFilenameActive: false,
    source: 'losat', losatFilename: '', zzz: 1
  }];
  assert.deepEqual(await load(session), ['setting-replaced drawings[0].config.linearComparisonPlan.edges[0].zzz']);
  assert.equal(Object.hasOwn(modeDrawing(state, 'linear').linearComparisonPlan.edges[0], 'zzz'), false);
  await saved();
});

// OV-2742: the raw LOSAT names typed on the window pairs of a record pair live in that pair's plan edge, keyed by the
// window pair's unit edge key; Load reads them without a row, drops a blank name with one, and Save writes them again.
test('a window pair name loads into its record pair plan edge and saves again (OV-2742)', async () => {
  const edge = (windowLosatFilenames) => ({
    id: 'e1', queryUid: 'a', subjectUid: 'b', included: true, fileActive: false, losatFilenameActive: false,
    source: 'losat', losatFilename: '', windowLosatFilenames
  });
  const names = { 'a~w2->b': 'second-window.tsv' };
  const session = BASES.g47L();
  session.drawings[0].config.linearComparisonPlan.edges = [edge(names)];
  assert.deepEqual(await load(session), []);
  assert.deepEqual(modeDrawing(state, 'linear').linearComparisonPlan.edges[0].windowLosatFilenames, names);
  const [savedEdge] = (await saved()).drawings[0].config.linearComparisonPlan.edges;
  assert.deepEqual(savedEdge.windowLosatFilenames, names);
  // A blank name or a blank key is no entry: Load drops it with a row, as Save's check would refuse it.
  for (const bad of [{ 'a~w1->b': ' ' }, { ' ': 'x.tsv' }]) {
    session.drawings[0].config.linearComparisonPlan.edges = [edge({ ...names, ...bad })];
    assert.deepEqual(await load(session), ['setting-replaced drawings[0].config.linearComparisonPlan.edges[0].windowLosatFilenames']);
    assert.deepEqual(modeDrawing(state, 'linear').linearComparisonPlan.edges[0].windowLosatFilenames, names);
    assert.deepEqual((await saved()).drawings[0].config.linearComparisonPlan.edges[0].windowLosatFilenames, names);
  }
  // An edge without names holds no field: an empty map loads as that edge, without a row.
  session.drawings[0].config.linearComparisonPlan.edges = [edge({})];
  assert.deepEqual(await load(session), []);
  assert.equal(Object.hasOwn(modeDrawing(state, 'linear').linearComparisonPlan.edges[0], 'windowLosatFilenames'), false);
});

// OV-2742: the names are Session 51's; a Session 50 file that holds them (no writer of 50 wrote them) loads without
// them, listed, as Python refuses such a file.
test('a Session 50 plan edge loads without window pair names, listed (OV-2742)', async () => {
  const session = fixture('web-linear-wrap-preserved.v50.gbdraw-session.json.gz');
  session.modes.linear.config.linearComparisonPlan.edges = [{
    id: 'e1', queryUid: 'a', subjectUid: 'b', included: true, fileActive: false, losatFilenameActive: false,
    source: 'losat', losatFilename: 'pair.tsv', windowLosatFilenames: { 'a~w2->b': 'x.tsv' }
  }];
  assert.deepEqual(await load(session), ['setting-replaced modes.linear.config.linearComparisonPlan.edges[0].windowLosatFilenames']);
  const [loaded] = modeDrawing(state, 'linear').linearComparisonPlan.edges;
  assert.equal(Object.hasOwn(loaded, 'windowLosatFilenames'), false);
  assert.equal(loaded.losatFilename, 'pair.tsv');
});

test('OV-655, TB23: a single file slot keeps the first file it reads and lists the rest and a malformed entry', async () => {
  let session = BASES.v30();
  const first = session.files.linearSeqs[0].gb;
  session.files.linearSeqs[0].gb = [first, { ...first, name: 'second.gbk' }];
  assert.deepEqual(await load(session), ['file-entry-dropped files.linearSeqs[0].gb']);
  assert.equal(modeDrawing(state, 'linear').linearSeqs[0].gb?.name, first.name);
  session = BASES.v30();
  session.files.linearSeqs[1].gb = { bogus: 1 };
  assert.deepEqual(await load(session), ['file-entry-dropped files.linearSeqs[1].gb']);
});

test('OV-633: the other Result set\'s ui and editor edits are read with rows', async () => {
  const session = await BASES.twoMode();
  session.otherModeResult.ui.appliedPaletteColors = { CDS: 5, gene: '#00ff00' };
  session.otherModeResult.ui.generatedMultiRecordCanvas = 'yes';
  assert.deepEqual(await load(session), [
    'setting-replaced otherModeResult.ui.generatedMultiRecordCanvas',
    'setting-entries-dropped otherModeResult.ui.appliedPaletteColors'
  ]);
  await saved();
});

test('A20: a Result set whose Results Load cannot compose is dropped with its row before the dialog (E-OD16)', async () => {
  const malformed = '<svg xmlns="http://www.w3.org/2000/svg"><g></svg>';
  // The shown set: its Results and the members that name them; the settings load.
  let session = BASES.v44();
  session.results[0].content = malformed;
  assert.deepEqual(await load(session), ['session-part-dropped results']);
  assert.equal(state.results.value.length, 0);
  await saved();
});

test('OV-789: a Session 27-39 Result Load cannot admit drops the Results with their row before the dialog; the settings load (E-OD17)', async () => {
  const malformed = '<svg xmlns="http://www.w3.org/2000/svg"><g></svg>';
  for (const name of ['scale-interval-negative-linear-cli.v30.gbdraw-session.json.gz', 'BGC0000708-BGC0000713.v39.gbdraw-session.json.gz']) {
    // A Result that is no SVG, and one the composition transform cannot compose.
    for (const content of ['x', malformed]) {
      const session = fixture(name);
      session.results[0].content = content;
      session.ui.selectedResultIndex = 0;
      assert.deepEqual(await load(session), ['session-part-dropped results'], `${name} ${content}`);
      assert.equal(state.results.value.length, 0);
      assert.equal(state.biologicalFeatures.value.length, 0);
      assert.equal(state.mode.value, session.ui.mode);
    }
  }
});

test('OV-822: a configuration file\'s null LOSAT group loads with no row, and saves', async () => {
  assert.deepEqual(await load(BASES.g47L()), []);
  const config = structuredClone(BASES.g47L().drawings[0].config);
  config.losat = { blastp: null };
  installShownDrawing('linear');
  assert.deepEqual(await load(config), []);
  assert.equal(typeof modeDrawing(state, 'linear').losat.blastp, 'object');
  await saved();
});

test('A configuration file: a Legend position outside its mode is listed (receipt residual)', async () => {
  const session = BASES.g47L();
  await load(session);
  const config = structuredClone(session.drawings[0].config);
  config.form.legend = 'upper_right';
  assert.deepEqual(await load(config), ['legend-position-defaulted form.legend']);
  await saved();
});

// E4d (review round 1, E-OD29). R1-B1: Circular comparison series read the
// sequence lists by place (`sourceIndex`), so a dropped binding keeps its place
// empty, as a Depth list does (E-OD28), and no later file changes series.
test('R1-B1: a dropped comparison sequence binding keeps its place, so no later file changes series', async () => {
  const session = fixture('synthetic_conservation.gbdraw-session.json.gz');
  session.webFiles.bindings.c_conservation_fastas[1].resourceId = 'zz';
  session.webFiles.bindings.c_conservation_sequence_sources[1].resourceId = 'zz';
  assert.deepEqual(await load(session), [
    'file-entry-dropped webFiles.bindings.c_conservation_fastas[1]',
    'file-entry-dropped webFiles.bindings.c_conservation_sequence_sources[1]'
  ]);
  // Each ring place is its genome's file list; the dropped one is empty.
  const ringNames = (rings) => rings.map((files) => files.map((file) => file.name));
  assert.deepEqual(ringNames(modeDrawing(state, 'circular').files.c_conservation_fastas), [['comparison-b.fasta'], [], ['comparison-d.fasta']]);
  assert.deepEqual(ringNames(modeDrawing(state, 'circular').files.c_conservation_sequence_sources), [['comparison-b.fasta'], [], ['comparison-d.fasta']]);
});

// OV-893 (E-OD30): a comparison series reads its BLAST table by place too, and
// its readers take no empty place: a dropped table binding drops its series
// with its files, as Remove does, and the series after it keep their own.
test('OV-893: a dropped comparison table binding drops its series with its files; later series keep theirs', async () => {
  const session = fixture('synthetic_conservation.gbdraw-session.json.gz');
  session.webFiles.bindings.c_conservation_blasts[1].resourceId = 'zz';
  const dialogs = [];
  const result = await importSession(await input(session), {
    transformLegacyResultSvg, confirmLoadRepairs: async (dialog) => { dialogs.push(...dialog.items); return true; }
  });
  assert.deepEqual(result.repairs.map(({ code, path }) => `${code} ${path}`), [
    'file-entry-dropped webFiles.bindings.c_conservation_blasts[1]',
    'comparison-series-dropped config.circularConservation.series[1]'
  ]);
  assert.ok(dialogs.some((line) => line.includes('"comparison-c"')), JSON.stringify(dialogs));
  const names = (files) => files.map((file) => file?.name ?? null);
  assert.deepEqual(names(modeDrawing(state, 'circular').files.c_conservation_blasts),
    ['comparison-b.circular_conservation.losatn.tsv', 'comparison-d.circular_conservation.losatn.tsv']);
  const ringNames = (rings) => rings.map((files) => files.map((file) => file.name));
  assert.deepEqual(ringNames(modeDrawing(state, 'circular').files.c_conservation_fastas), [['comparison-b.fasta'], ['comparison-d.fasta']]);
  assert.deepEqual(ringNames(modeDrawing(state, 'circular').files.c_conservation_sequence_sources), [['comparison-b.fasta'], ['comparison-d.fasta']]);
  const conservation = modeDrawing(state, 'circular').circularConservation;
  assert.deepEqual(conservation.series.map(({ label, sourceIndex }) => [label, sourceIndex]), [['comparison-b', 0], ['comparison-d', 1]]);
  assert.deepEqual(orderedConservationSources(modeDrawing(state, 'circular').files.c_conservation_blasts, conservation)
    .map(({ label, file, sourceIndex }) => [label, file.name, modeDrawing(state, 'circular').files.c_conservation_sequence_sources[sourceIndex][0].name]), [
    ['comparison-b', 'comparison-b.circular_conservation.losatn.tsv', 'comparison-b.fasta'],
    ['comparison-d', 'comparison-d.circular_conservation.losatn.tsv', 'comparison-d.fasta']
  ]);
});

// #1777 review 3, finding 2: Load's repair of a lost table matches the series to the tables as Generate does
// (`conservationSourcesOfSeries`), so two tables of one name (two rings whose FASTA files are both NCBI's
// `sequence.fasta`) are told apart by their stored places: the ring whose table was lost is the one listed, in a
// Session 40 and in a Session 51, and each other ring keeps its own table and genome.
test('a lost table of two of one name drops its own series; the other rings keep their tables and genomes', async () => {
  const shared = 'sequence.circular_conservation.losatn.tsv';
  /** @param {{ c_conservation_blasts: { name: string, resourceId: string }[] }} bindings @param {{ fileName: string }[]} series */
  const loseFirstOfTwoOfOneName = (bindings, series) => {
    [0, 1].forEach((index) => { bindings.c_conservation_blasts[index].name = shared; series[index].fileName = shared; });
    bindings.c_conservation_blasts[0].resourceId = 'zz';
  };
  const drawn = () => {
    const drawing = modeDrawing(state, 'circular');
    return orderedConservationSources(drawing.files.c_conservation_blasts, drawing.circularConservation)
      .map(({ label, color, file, placeIndex }) => [label, color, file.name, drawing.files.c_conservation_fastas[placeIndex].map(({ name }) => name)]);
  };
  const kept = [
    ['comparison-c', '#e15759', shared, ['comparison-c.fasta']],
    ['comparison-d', '#59a14f', 'comparison-d.circular_conservation.losatn.tsv', ['comparison-d.fasta']]
  ];
  const droppedSeries = (result) => result.repairs.filter(({ code }) => code === 'comparison-series-dropped').map(({ path, label }) => [path, label]);
  const legacy = fixture('synthetic_conservation.gbdraw-session.json.gz');
  loseFirstOfTwoOfOneName(legacy.webFiles.bindings, legacy.config.circularConservation.series);
  assert.deepEqual(droppedSeries(await importSession(await input(legacy), { transformLegacyResultSvg, confirmLoadRepairs: async () => true })),
    [['config.circularConservation.series[0]', 'comparison-b']], 'Session 40');
  assert.deepEqual(drawn(), kept, 'Session 40');

  await load(fixture('synthetic_conservation.gbdraw-session.json.gz'));
  const current = await saved();
  const at = current.drawings.findIndex((drawing) => drawing.mode === 'circular');
  loseFirstOfTwoOfOneName(current.drawings[at].webFiles.bindings, current.drawings[at].config.circularConservation.series);
  assert.deepEqual(droppedSeries(await importSession(await input(current), { transformLegacyResultSvg, confirmLoadRepairs: async () => true })),
    [[`drawings[${at}].config.circularConservation.series[0]`, 'comparison-b']], 'Session 51');
  assert.deepEqual(drawn(), kept, 'Session 51');
});

// OV-4537: only a Session 51 drawing binds the comparisons its draft adopted (`linearCanonicalComparisons`). A Session
// 40-50 that holds the list, even an empty one, loads without it, listed, as a Session 41-50 inventory of schema 2 does;
// Load never ends in an error with no recognized cause.
test('OV-4537: a Session 40-44 with schema 1 bindings that binds adopted comparisons loads without them, listed', async () => {
  // A Session 40, and a CLI Session 41 whose bindings are schema 1.
  for (const name of ['synthetic_conservation.gbdraw-session.json.gz', 'cli-linear-tables.v41.gbdraw-session.json.gz']) {
    for (const entries of [[], [{ kind: 'x' }], [{ kind: 'orthogroupResult', file: null }]]) {
      const session = fixture(name);
      assert.equal(session.webFiles.bindings.schema ?? 1, 1, name);
      session.webFiles.bindings.linearCanonicalComparisons = entries;
      assert.deepEqual(await load(session), ['session-field-dropped webFiles.bindings.linearCanonicalComparisons'],
        `${name} ${JSON.stringify(entries)}`);
    }
  }
});

// OV-4611: no released writer gave a Session 40-51 the retired comparison fields or a comparison file binding that
// Save refuses (`comparisonAuthorityFaults`). Load drops each one it finds with a row, as it drops the adopted
// comparisons above, and never ends in an error with no recognized cause.
test('OV-4611: a Session 40-51 that holds a retired comparison field or an unusable comparison binding loads without it, listed', async () => {
  const field = ['Session file: 1 field could not be read and was left out.'];
  const entry = ['Input files: 1 saved entry could not be read and was dropped.'];
  for (const [name, configAt] of [
    ['cli-linear-tables.v40.gbdraw-session.json.gz', 'config'],
    ['cli-linear-tables.v41.gbdraw-session.json.gz', 'config'],
    ['web-losat-ring-copies.v50.gbdraw-session.json.gz', 'modes.linear.config']
  ]) {
    const config = (session) => configAt.split('.').reduce((holder, key) => (holder[key] ??= {}), session);
    for (const [edit, row, lines] of [
      [(session) => { config(session).blastSource = 'x'; }, `session-field-dropped ${configAt}.blastSource`, field],
      [(session) => { config(session).adv = { ...config(session).adv, blastSource: 'x' }; }, `session-field-dropped ${configAt}.adv.blastSource`, field],
      [(session) => { session.ui.blastSource = 'x'; }, 'session-field-dropped ui.blastSource', field],
      [(session) => { session.webFiles.bindings.linearSeqs[0].blast = null; }, 'session-field-dropped webFiles.bindings.linearSeqs[0].blast', field],
      [(session) => { session.webFiles.bindings.linearSeqs[0].losat_filename = 'a.tsv'; }, 'session-field-dropped webFiles.bindings.linearSeqs[0].losat_filename', field],
      [(session) => { session.webFiles.linearRecordMetadata = [{ losatFilename: 'a' }]; }, 'session-field-dropped webFiles.linearRecordMetadata[0].losatFilename', field],
      [(session) => { session.webFiles.bindings.linearComparisons = {}; }, 'session-field-dropped webFiles.bindings.linearComparisons', field],
      [(session) => { session.webFiles.bindings.linearComparisons = [{ id: 'e1', file: null }]; }, 'file-entry-dropped webFiles.bindings.linearComparisons[0]', entry]
    ]) {
      const session = fixture(name);
      edit(session);
      /** @type {string[]} */
      const dialogs = [];
      const result = await importSession(await input(session), {
        transformLegacyResultSvg, confirmLoadRepairs: async (dialog) => { dialogs.push(...dialog.items); return true; }
      });
      assert.ok(['ok', 'legacy'].includes(result.status), `${name} ${row}: ${JSON.stringify(result.error)}`);
      assert.deepEqual(result.repairs.map(({ code, path }) => `${code} ${path}`), [row], name);
      assert.deepEqual(dialogs, lines, `${name} ${row}`);
    }
  }
  // A Session 42's comparison file binding of its plan edge is read as written; an active edge whose binding the file
  // lacks loads with no file and none active, as a binding Load cannot read leaves it (OV-899).
  const q42 = () => fixture('q-frame-main-web-upload.v42.gbdraw-session.json.gz');
  const edges = () => modeDrawing(state, 'linear').linearComparisonPlan.edges.map(({ file, fileActive }) => ({ file: Boolean(file), fileActive }));
  assert.deepEqual(await load(q42()), []);
  assert.deepEqual(edges(), [{ file: true, fileActive: true }]);
  const unbound = q42();
  unbound.webFiles.bindings.linearComparisons = [];
  assert.deepEqual(await load(unbound), []);
  assert.deepEqual(edges(), [{ file: false, fileActive: false }]);
  // A dropped place holds a file binding Load cannot read: it is listed once, at the place that is dropped.
  const missing = { resourceId: 'missing-1', name: 'gone.tsv', type: 'text/tab-separated-values', lastModified: 1 };
  for (const [edit, row, lines] of [
    [(bindings) => { bindings.linearComparisons[0] = { id: 'zz', file: missing }; },
      'file-entry-dropped webFiles.bindings.linearComparisons[0]', entry],
    [(bindings) => { bindings.linearSeqs[0].blast = missing; }, 'session-field-dropped webFiles.bindings.linearSeqs[0].blast', field]
  ]) {
    const session = q42();
    edit(session.webFiles.bindings);
    /** @type {string[]} */
    const dialogs = [];
    const result = await importSession(await input(session), {
      transformLegacyResultSvg, confirmLoadRepairs: async (dialog) => { dialogs.push(...dialog.items); return true; }
    });
    assert.ok(['ok', 'legacy'].includes(result.status), `${row}: ${JSON.stringify(result.error)}`);
    assert.deepEqual(result.repairs.map(({ code, path }) => `${code} ${path}`), [row]);
    assert.deepEqual(dialogs, lines, row);
  }
  // A Session 51 drawing holds its draft and bindings at its own top level: the same values are dropped there.
  await load(fixture('cli-linear-tables.v41.gbdraw-session.json.gz'));
  const saved51 = await saved();
  for (const [edit, row, lines] of [
    [(drawing) => { drawing.config.blastSource = 'x'; }, 'session-field-dropped drawings[0].config.blastSource', field],
    [(drawing) => { drawing.ui.blastSource = 'x'; }, 'session-field-dropped drawings[0].ui.blastSource', field],
    [(drawing) => { drawing.config.linearRecordLayout = { ...drawing.config.linearRecordLayout, comparisons: [] }; },
      'session-field-dropped drawings[0].config.linearRecordLayout.comparisons', field],
    [(drawing) => { drawing.webFiles.bindings.linearSeqs[0].losat_filename = 'a.tsv'; },
      'session-field-dropped drawings[0].webFiles.bindings.linearSeqs[0].losat_filename', field],
    [(drawing) => { drawing.webFiles.linearRecordMetadata = [{ losat_filename: 'a' }]; },
      'session-field-dropped drawings[0].webFiles.linearRecordMetadata[0].losat_filename', field],
    [(drawing) => { drawing.webFiles.bindings.linearComparisons = {}; }, 'session-field-dropped drawings[0].webFiles.bindings.linearComparisons', field],
    [(drawing) => { drawing.webFiles.bindings.linearComparisons = [{ id: 'e1', file: null }]; },
      'file-entry-dropped drawings[0].webFiles.bindings.linearComparisons[0]', entry]
  ]) {
    const session = structuredClone(saved51);
    edit(session.drawings[0]);
    /** @type {string[]} */
    const dialogs = [];
    const result = await importSession(await input(session), {
      transformLegacyResultSvg, confirmLoadRepairs: async (dialog) => { dialogs.push(...dialog.items); return true; }
    });
    assert.ok(['ok', 'legacy'].includes(result.status), `${row}: ${JSON.stringify(result.error)}`);
    assert.deepEqual(result.repairs.map(({ code, path }) => `${code} ${path}`), [row]);
    assert.deepEqual(dialogs, lines, row);
  }
});

// OV-4640: an adopted comparison of a Session 51 drawing that Load drops whole is listed once, at the entry, also
// when its file names a resource the Session does not hold.
test('OV-4640: a dropped adopted comparison whose file Load cannot read is one row and one saved entry', async () => {
  await load(fixture('cli-linear-tables.v41.gbdraw-session.json.gz'));
  const session = await saved();
  const missing = { resourceId: 'missing-1', name: 'gone.tsv', type: 'text/tab-separated-values', lastModified: 1 };
  session.drawings[0].webFiles.bindings.linearCanonicalComparisons = [{ kind: 'blast', file: missing }];
  /** @type {string[]} */
  const dialogs = [];
  const result = await importSession(await input(session), {
    transformLegacyResultSvg, confirmLoadRepairs: async (dialog) => { dialogs.push(...dialog.items); return true; }
  });
  assert.ok(['ok', 'legacy'].includes(result.status), JSON.stringify(result.error));
  assert.deepEqual(result.repairs.map(({ code, path }) => `${code} ${path}`),
    ['file-entry-dropped drawings[0].webFiles.bindings.linearCanonicalComparisons[0]']);
  assert.deepEqual(dialogs, ['Input files: 1 saved entry could not be read and was dropped.']);
});

// OV-4641: no writer gave a Session 27-40 (or 43, 45) schema 2 bindings; the first wrote them in a Session 42 and
// Python refuses them below 41 (`_validate_web_file_bindings`). Load drops such an inventory whole with a row, as it
// drops one of any other schema no writer wrote, and never ends in an error with no recognized cause.
test('OV-4641: a Session 39 with schema 2 bindings loads without them, listed', async () => {
  /** @param {Record<string, unknown> | null} bindings */
  const loaded = async (bindings) => {
    const session = fixture('BGC0000708-BGC0000713.v39.gbdraw-session.json.gz');
    assert.equal(session.version, 39);
    if (bindings) session.webFiles.bindings = bindings;
    /** @type {string[]} */
    const dialogs = [];
    const result = await importSession(await input(session), {
      transformLegacyResultSvg, confirmLoadRepairs: async (dialog) => { dialogs.push(...dialog.items); return true; }
    });
    assert.ok(['ok', 'legacy'].includes(result.status), `${JSON.stringify(bindings)}: ${JSON.stringify(result.error)}`);
    return { rows: result.repairs.map(({ code, path }) => `${code} ${path}`), dialogs };
  };
  // The rows the file gives without bindings: the edit adds only its own.
  const unedited = await loaded(null);
  for (const bindings of [{ schema: 2, c_gb: null }, { schema: 2, c_gb: null, linearCanonicalComparisons: [] }]) {
    const { rows, dialogs } = await loaded(bindings);
    const label = JSON.stringify(bindings);
    assert.deepEqual(rows, ['session-field-dropped webFiles.bindings', ...unedited.rows], label);
    assert.deepEqual(dialogs, ['Session file: 1 field could not be read and was left out.', ...unedited.dialogs], label);
  }
});

// OV-4613: a Session 51 project's ui and webFiles hold only the project fields (SessionProjectUi,
// SessionProjectWebFiles); no writer writes another. Load drops another key with one row before any drawing's view
// reads it, on a Linear and on a Circular-only file, and the next Save writes it nowhere.
test('OV-4613: a Session 51 project ui or webFiles key outside the project fields is dropped with a row', async () => {
  const v51 = (name) => readSavedSession(new Blob([readFileSync(new URL(`../fixtures/sessions/${name}`, import.meta.url))]));
  const field = ['Session file: 1 field could not be read and was left out.'];
  for (const name of ['drawings-circular-linear.v51.gbdraw', 'drawings-circular-only.v51.gbdraw']) {
    const base = await v51(name);
    assert.deepEqual(await load(structuredClone(base)), [], `${name} unedited`);
    const clean = await saved();
    for (const [home, key, value] of [
      ['ui', 'blastSource', 'x'],
      ['webFiles', 'linearRecordMetadata', [{ losatFilename: 'a' }]],
      ['ui', 'unknownField', 1],
      ['webFiles', 'unknownField', 1],
      ['ui', 'cInputType', 'gb'],
      ['ui', 'mode', 'linear'],
      // A drawing's input inventory, with the comparisons its draft adopted, at the project level.
      ['webFiles', 'bindings', { schema: 2, c_gb: null, linearCanonicalComparisons: [] }]
    ]) {
      const session = structuredClone(base);
      session[home] = { ...session[home], [key]: value };
      const label = `${name} ${home}.${key}`;
      /** @type {string[]} */
      const dialogs = [];
      const result = await importSession(await input(session), {
        transformLegacyResultSvg, confirmLoadRepairs: async (dialog) => { dialogs.push(...dialog.items); return true; }
      });
      assert.ok(['ok', 'legacy'].includes(result.status), `${label}: ${JSON.stringify(result.error)}`);
      assert.deepEqual(result.repairs.map(({ code, path }) => `${code} ${path}`), [`session-field-dropped ${home}.${key}`], label);
      assert.deepEqual(dialogs, field, label);
      const written = await saved();
      assert.equal(Object.hasOwn(written[home] ?? {}, key), false, `${label}: Save writes it at the project level`);
      written.drawings.forEach((drawing, index) => assert.deepEqual(
        drawing[home]?.[key], clean.drawings[index][home]?.[key], `${label}: Save writes it into drawing ${index}`
      ));
    }
  }
});

// OV-4614: a Session 51 drawing's ui holds no project field, no mode and no input type of the one-drawing view
// (`_checked_drawing`, gbdraw/session_drawings.py), and its webFiles hold only its bindings and its own mode's request
// metadata. Load drops another key with one row and keeps the drawing with its other values; any other ui key loads
// with no row, as Python accepts it. The Linear drawing with a Circular key is read as a Linear drawing, by its mode.
test('OV-4614: a Session 51 drawing ui or webFiles key Python refuses there is dropped with a row', async () => {
  const v51 = (name) => readSavedSession(new Blob([readFileSync(new URL(`../fixtures/sessions/${name}`, import.meta.url))]));
  /** @param {Record<string, unknown>} drawing */
  const kept = (drawing) => ({ id: drawing.id, mode: drawing.mode, ui: drawing.ui, webFiles: drawing.webFiles });
  for (const name of ['drawings-circular-linear.v51.gbdraw', 'drawings-circular-only.v51.gbdraw']) {
    const base = await v51(name);
    assert.deepEqual(await load(structuredClone(base)), [], `${name} unedited`);
    const clean = (await saved()).drawings.map(kept);
    const linear = base.drawings.findIndex((drawing) => drawing.mode === 'linear');
    for (const [index, home, key, value, rows] of [
      [0, 'ui', 'mode', 'linear', 1],
      [0, 'ui', 'cInputType', 'gb', 1],
      [0, 'ui', 'downloadDpi', 300, 1],
      [0, 'ui', 'activeDrawingId', 'circular', 1],
      [0, 'webFiles', 'unknownField', 1, 1],
      [0, 'webFiles', 'resourceOriginalNames', {}, 1],
      // The other mode's request metadata (drawing 0 is the Circular drawing).
      [0, 'webFiles', 'linearRecordMetadata', [{}], 1],
      ...(linear < 0 ? [] : [[linear, 'webFiles', 'circularInputOriginalName', 'a.gb', 1]]),
      // A drawing's ui may hold another view key: Python keeps it.
      [0, 'ui', 'unknownField', 1, 0],
      // A refused ui key that holds nothing is left out with no row.
      [0, 'ui', 'mode', null, 0]
    ]) {
      const session = structuredClone(base);
      session.drawings[index][home] = { ...session.drawings[index][home], [key]: value };
      const label = `${name} drawings[${index}].${home}.${key}`;
      /** @type {string[]} */
      const dialogs = [];
      const result = await importSession(await input(session), {
        transformLegacyResultSvg, confirmLoadRepairs: async (dialog) => { dialogs.push(...dialog.items); return true; }
      });
      assert.ok(['ok', 'legacy'].includes(result.status), `${label}: ${JSON.stringify(result.error)}`);
      assert.deepEqual(result.repairs.map(({ code, path }) => `${code} ${path}`),
        rows ? [`session-field-dropped drawings[${index}].${home}.${key}`] : [], label);
      assert.deepEqual(dialogs, rows ? ['Session file: 1 field could not be read and was left out.'] : [], label);
      if (rows) assert.deepEqual((await saved()).drawings.map(kept), clean, `${label}: the drawings and their other values`);
    }
  }
});

// OV-4538: a Session 31-44 without a draft holds no series; Python projects them from its request. A ring whose
// table Load could not read is named at the file's own place of that table, not at a series place the file lacks,
// and the dialog keeps its comparison-series line with the ring's own label (its file name; OV-4610).
test('OV-4538: a draftless Session 44 ring whose table cannot be read is named at the file\'s own table place', async () => {
  const session = fixture('precomputed-ring-unlabelled-cli.v44.gbdraw-session.json.gz');
  const [{ resourceId, name }] = session.webFiles.bindings.c_conservation_blasts;
  session.resources[resourceId] = { nonsense: 1 };
  const dialogs = [];
  const result = await importSession(await input(session), {
    transformLegacyResultSvg, confirmLoadRepairs: async (dialog) => { dialogs.push(...dialog.items); return true; }
  });
  assert.deepEqual(result.repairs.map(({ code, path }) => `${code} ${path}`), [
    `file-entry-dropped resources.${resourceId}`,
    'file-entry-dropped webFiles.bindings.c_conservation_blasts[0]',
    'request-reference-dropped renderRequest.diagramOptions.conservationBlastFiles[0]',
    'comparison-series-dropped webFiles.bindings.c_conservation_blasts[0]'
  ]);
  assert.equal(result.repairs.at(-1).label, name);
  assert.ok(dialogs.some((line) => line.startsWith('Comparison series:') && line.includes(`"${name}"`)), JSON.stringify(dialogs));
});

// OV-4610: a draftless Session 44 with two rings, one of whose tables cannot be read. Load drops the ring from the
// request's ring columns and from the bindings' table places together, so the projection still pairs place i with
// ring i, as the writer stored them: the kept ring keeps its own label in the figure, and the dropped series is named
// by the lost ring's own label in the file (its stored label, else its file name).
test('OV-4610: a lost ring of two is named by its own label and the kept ring keeps its label', async () => {
  const twoRings = (labels) => {
    const session = fixture('precomputed-ring-unlabelled-cli.v44.gbdraw-session.json.gz');
    const [binding] = session.webFiles.bindings.c_conservation_blasts;
    const second = 'conservation-blast-files-2';
    session.resources[second] = { ...structuredClone(session.resources[binding.resourceId]), kind: second, name: 'second.tsv' };
    session.webFiles.bindings.c_conservation_blasts.push({ ...binding, resourceId: second, name: 'second.tsv' });
    session.renderRequest.diagramOptions.conservationBlastFiles.push({ resourceId: second, representation: 'file' });
    if (labels) session.renderRequest.diagramOptions.conservationLabels = labels;
    return { session, ids: [binding.resourceId, second], names: [binding.name, 'second.tsv'] };
  };
  for (const labels of [null, ['Ring A', 'Ring B']]) {
    for (const lost of [0, 1]) {
      const { session, ids, names } = twoRings(labels);
      const own = labels ?? names;
      session.resources[ids[lost]] = { nonsense: 1 };
      const dialogs = [];
      const result = await importSession(await input(session), {
        transformLegacyResultSvg, confirmLoadRepairs: async (dialog) => { dialogs.push(...dialog.items); return true; }
      });
      const at = `labels ${JSON.stringify(labels)}, lost ${lost}`;
      const dropped = result.repairs.filter(({ code }) => code === 'comparison-series-dropped');
      assert.deepEqual(dropped.map(({ path, label }) => `${path} ${label}`),
        [`webFiles.bindings.c_conservation_blasts[${lost}] ${own[lost]}`], at);
      assert.ok(dialogs.some((line) => line.startsWith('Comparison series:') && line.includes(`"${own[lost]}"`)), `${at}: ${JSON.stringify(dialogs)}`);
      const drawing = modeDrawing(state, 'circular');
      assert.deepEqual(drawing.files.c_conservation_blasts.map((file) => file?.name ?? null), [names[1 - lost]], at);
      assert.deepEqual(drawing.circularConservation.series.map(({ label }) => label), [own[1 - lost]], at);
    }
  }
});

// OV-4610 review: writers pair a ring's table binding with its request ring by position, not by resource: the CLI
// gives each ring its own resource and dedupes the bindings by content, so one table used for two rings is stored as
// refs [files-1, files-2] with bindings [files-1, files-1] (Session 51) or [files-2, files-2] (a Session 44 of the
// CLI before 0.15). Each ring keeps its own label, colour and scheme place, as `gbdraw circular --session` draws them;
// a ring Load drops, for a lost table or a faulty binding, leaves the other rings theirs.
const draftlessRings = (names, { labels = null, colors = null, refs, binds }) => {
  const session = fixture('precomputed-ring-unlabelled-cli.v44.gbdraw-session.json.gz');
  const [binding] = session.webFiles.bindings.c_conservation_blasts;
  const table = session.resources[binding.resourceId];
  const ids = names.map((_, index) => (index === 0 ? binding.resourceId : `conservation-blast-files-${index + 1}`));
  names.forEach((name, index) => { if (index > 0) session.resources[ids[index]] = { ...structuredClone(table), kind: ids[index], name }; });
  session.webFiles.bindings.c_conservation_blasts = binds.map((index) => ({ ...binding, resourceId: ids[index], name: names[index] }));
  session.renderRequest.diagramOptions.conservationBlastFiles = refs.map((index) => ({ resourceId: ids[index], representation: 'file' }));
  if (labels) session.renderRequest.diagramOptions.conservationLabels = labels;
  if (colors) session.renderRequest.diagramOptions.conservationColors = colors;
  return { session, ids };
};
const loadedRings = async (session) => {
  const dialogs = [];
  const result = await importSession(await input(session), {
    transformLegacyResultSvg, confirmLoadRepairs: async (dialog) => { dialogs.push(...dialog.items); return true; }
  });
  assert.ok(['ok', 'legacy'].includes(result.status), JSON.stringify(result.error));
  const drawing = modeDrawing(state, 'circular');
  return {
    dropped: result.repairs.filter(({ code }) => code === 'comparison-series-dropped').map(({ path, label }) => `${path} ${label}`),
    dialogs: dialogs.filter((line) => line.startsWith('Comparison series:')),
    files: drawing.files.c_conservation_blasts.map((file) => file?.name ?? null),
    series: drawing.circularConservation.series.map(({ label, color, schemeIndex }) => [label, color, schemeIndex])
  };
};
test('OV-4610: one table used for two rings keeps each ring\'s label and colour (Session 44 and 51 forms)', async () => {
  const name = 'one.tsv';
  const labels = ['L0', 'L1'];
  const colors = ['#111111', '#222222'];
  // The CLI before 0.15 bound both places to the second resource; the current CLI binds both to the first.
  for (const binds of [[1, 1], [0, 0]]) {
    const { session } = draftlessRings([name, name], { labels, colors, refs: [0, 1], binds });
    assert.deepEqual(await loadedRings(session), {
      dropped: [], dialogs: [], files: [name, name], series: [['L0', '#111111', 0], ['L1', '#222222', 1]]
    }, `Session 44, bindings ${binds}`);
    // The Session 51 Python's conversion writes of it holds the same lists, as a current CLI Session 51 does. The
    // request goes through Load's own sender, which adds the file's Legend row lists (OV-4762).
    const { document: current } = await upgradeLegacySession(session, session, {
      storedRequestSchema: session.renderRequest.schema, upgrade: pythonLegacySessionUpgrader()
    });
    assert.equal(current.version, 51);
    assert.deepEqual(await loadedRings(current), {
      dropped: [], dialogs: [], files: [name, name], series: [['L0', '#111111', 0], ['L1', '#222222', 1]]
    }, `Session 51, bindings ${binds}`);
  }
});

test('OV-4610: a ring Load drops from rings [A, B, A] leaves the other rings their own labels and colours', async () => {
  const names = ['first.tsv', 'b.tsv'];
  const labels = ['L0', 'L1', 'L2'];
  const colors = ['#111111', '#222222', '#333333'];
  // Table B cannot be read: ring 1 is dropped, rings 0 and 2 keep L0 and L2.
  const lostB = draftlessRings(names, { labels, colors, refs: [0, 1, 0], binds: [0, 1, 0] });
  lostB.session.resources[lostB.ids[1]] = { nonsense: 1 };
  const afterLostB = await loadedRings(lostB.session);
  assert.deepEqual(afterLostB.dropped, ['webFiles.bindings.c_conservation_blasts[1] L1']);
  assert.ok(afterLostB.dialogs.length === 1 && afterLostB.dialogs[0].includes('"L1"'), JSON.stringify(afterLostB.dialogs));
  assert.deepEqual([afterLostB.files, afterLostB.series],
    [['first.tsv', 'first.tsv'], [['L0', '#111111', 0], ['L2', '#333333', 1]]]);
  // Binding 0 is faulty while its table is readable: ring 0 is dropped, the kept place 2 does not take its label.
  const faulty = draftlessRings(names, { labels, colors, refs: [0, 1, 0], binds: [0, 1, 0] });
  faulty.session.webFiles.bindings.c_conservation_blasts[0].kind = 'x';
  const afterFaulty = await loadedRings(faulty.session);
  assert.deepEqual(afterFaulty.dropped, ['webFiles.bindings.c_conservation_blasts[0] L0']);
  assert.ok(afterFaulty.dialogs.length === 1 && afterFaulty.dialogs[0].includes('"L0"'), JSON.stringify(afterFaulty.dialogs));
  assert.deepEqual([afterFaulty.files, afterFaulty.series.map(([label, color]) => [label, color])],
    [['b.tsv', 'first.tsv'], [['L1', '#222222'], ['L2', '#333333']]]);
});

// OV-4612: a Session 31-39's draft is read over its committed request's projection, which pairs the request's rings
// with the bindings' table places by position too. A ring the request's reader drops for a lost table leaves both
// lists at its place, so the next ring keeps its own label and colour, and the lost ring is named by its own label.
test('OV-4612: a Session 39 whose draft is read over its request keeps the rings after a lost table theirs', async () => {
  const session = fixture('synthetic_conservation.gbdraw-session.json.gz');
  session.version = 39;
  session.resources[session.webFiles.bindings.c_conservation_blasts[1].resourceId] = { nonsense: 1 };
  const after = await loadedRings(session);
  assert.deepEqual(after.dropped, ['webFiles.bindings.c_conservation_blasts[1] comparison-c']);
  assert.ok(after.dialogs.length === 1 && after.dialogs[0].includes('"comparison-c"'), JSON.stringify(after.dialogs));
  assert.deepEqual([after.files, after.series], [
    ['comparison-b.circular_conservation.losatn.tsv', 'comparison-d.circular_conservation.losatn.tsv'],
    [['comparison-b', '#4e79a7', 0], ['comparison-d', '#59a14f', 1]]
  ]);
});

// An older Session (27-30) keeps its comparison files in `files` lists: an
// entry that holds a file Load cannot read is listed, as a binding is; an
// empty place is no row.
test('a comparison file entry of an older Session that cannot be read is listed', async () => {
  const session = fixture('precomputed-ring-unlabelled-cli.v30.gbdraw-session.json.gz');
  session.files.c_conservation_fastas = [5, null];
  session.files.c_conservation_sequence_sources = [{ name: 'x' }];
  assert.deepEqual((await load(session)).filter((row) => row.startsWith('file-entry-dropped')), [
    'file-entry-dropped files.c_conservation_fastas[0]',
    'file-entry-dropped files.c_conservation_sequence_sources[0]'
  ]);
  assert.deepEqual(modeDrawing(state, 'circular').files.c_conservation_fastas, [[], []]);
});

// OV-898 (E-OD35): a 27-30 draft without series names its rings by `labels`,
// by place; the labels stand in for the series, so a dropped place leaves out
// its label too, with a row when it had a label or an entry Load cannot read,
// and the rings after it keep their own labels.
test('OV-898: a dropped table of a draft without series leaves out its label; later rings keep theirs', async () => {
  const rings = (entry) => {
    const session = fixture('precomputed-ring-unlabelled-cli.v30.gbdraw-session.json.gz');
    const [table] = session.files.c_conservation_blasts;
    session.files.c_conservation_blasts = [entry, { ...table, name: 'second.tsv' }];
    session.config.circularConservation.labels = 'a,b';
    return session;
  };
  const drawn = () => orderedConservationSources(modeDrawing(state, 'circular').files.c_conservation_blasts, modeDrawing(state, 'circular').circularConservation)
    .map(({ label, file }) => [label, file.name]);
  for (const entry of [5, null, {}]) {
    const result = await importSession(await input(rings(entry)), { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
    assert.deepEqual(result.repairs.filter(({ code }) => code === 'comparison-series-dropped').map(({ path, label }) => [path, label]),
      [['files.c_conservation_blasts[0]', 'a']], JSON.stringify(entry));
    assert.deepEqual(drawn(), [['b', 'second.tsv']], JSON.stringify(entry));
    assert.equal(modeDrawing(state, 'circular').circularConservation.labels, 'b');
  }
  // An empty place with no label is no row; the labels are kept by place.
  const unlabelled = rings(null);
  unlabelled.files.c_conservation_blasts.push(null);
  assert.deepEqual((await load(unlabelled)).filter((row) => row.startsWith('comparison-series-dropped')),
    ['comparison-series-dropped files.c_conservation_blasts[0]']);
  assert.deepEqual(drawn(), [['b', 'second.tsv']]);
  // A place past the series of a draft with series keeps its label by place too.
  const past = rings(null);
  const [first] = fixture('precomputed-ring-unlabelled-cli.v30.gbdraw-session.json.gz').files.c_conservation_blasts;
  past.files.c_conservation_blasts = [first, null, past.files.c_conservation_blasts[1]];
  past.config.circularConservation.series = [{ label: 'A', fileName: first.name }];
  past.config.circularConservation.labels = 'A,b,c';
  const pastRows = (await importSession(await input(past), { transformLegacyResultSvg, confirmLoadRepairs: async () => true })).repairs;
  assert.deepEqual(pastRows.filter(({ code }) => code === 'comparison-series-dropped').map(({ path, label }) => [path, label]),
    [['files.c_conservation_blasts[1]', 'b']]);
  assert.deepEqual(drawn(), [['A', first.name], ['c', 'second.tsv']]);
  // A series label with a comma does not shift the labels past the series (#1777 round 10, OV-3197).
  past.config.circularConservation.series = [{ label: 'A, x', fileName: first.name }];
  await importSession(await input(past), { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
  assert.deepEqual(drawn(), [['A, x', first.name], ['c', 'second.tsv']]);
});

// OV-896: with no series left, the comparison is off, as Remove leaves it.
test('OV-896: a Load that leaves out every comparison series turns the comparison off', async () => {
  const session = fixture('synthetic_conservation.gbdraw-session.json.gz');
  session.webFiles.bindings.c_conservation_blasts.forEach((binding) => { binding.resourceId = 'zz'; });
  const result = await importSession(await input(session), { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
  assert.deepEqual(result.repairs.filter(({ code }) => code === 'comparison-series-dropped').map(({ path }) => path),
    [2, 1, 0].map((index) => `config.circularConservation.series[${index}]`));
  const conservation = modeDrawing(state, 'circular').circularConservation;
  assert.deepEqual([conservation.series.length, modeDrawing(state, 'circular').files.c_conservation_blasts.length], [0, 0]);
  assert.equal(conservation.enabled, false);
});

// OV-899 (E-OD34): a dropped Linear comparison file binding leaves the
// comparison as the pair card's Remove leaves it (no file, none active), and
// the committed request names no resource the file lacks, so Save writes the
// loaded state and the saved file loads with no dialog.
test('OV-899: a dropped comparison file binding loads as a removed file; Save and reload succeed', async () => {
  const q42 = () => fixture('q-frame-main-web-upload.v42.gbdraw-session.json.gz');
  const unknownId = q42();
  unknownId.webFiles.bindings.linearComparisons[0].file.resourceId = 'zz';
  const removed = q42();
  delete removed.resources['comparison-nucleotide-1'];
  for (const [name, session, rows, comparisons] of [
    // Python's conversion writes the request's table in the search frame under its stored ID (OV-2080).
    ['unknown resource id', unknownId, ['file-entry-dropped webFiles.bindings.linearComparisons[0].file'],
      ['comparison-nucleotide-1']],
    ['resource removed', removed, [
      'file-entry-dropped webFiles.bindings.linearComparisons[0].file',
      'request-reference-dropped renderRequest.comparisons[0]'
    ], []]
  ]) {
    assert.deepEqual(await load(session), rows, name);
    assert.deepEqual(modeDrawing(state, 'linear').linearComparisonPlan.edges.map(({ file, fileActive, included, source }) => (
      { file, fileActive, included, source })), [{ file: null, fileActive: false, included: true, source: 'upload' }], name);
    const saved49 = await saved();
    const document = savedDrawingView(saved49, 'linear');
    assert.deepEqual(document.webFiles.bindings.linearComparisons ?? [], [], name);
    assert.deepEqual(document.renderRequest.comparisons.map(({ resourceId }) => resourceId), comparisons, name);
    comparisons.forEach((id) => assert.ok(document.resources[id], `${name}: ${id}`));
    assert.deepEqual(await load(saved49), [], name);
  }
});

// R2-B1: a null request of a full Session reads as an absent one (E-OD29):
// the settings-only row names everything that is left out.
test('R2-B1: a full Session 44 or 47 whose request is null loads as settings only with the request row', async () => {
  // The 46-48 top level of a Session 44, and the request of the one drawing of a bundled 49.
  for (const [base, request] of [['v44', 'renderRequest'], ['g47L', 'drawings.0.renderRequest']]) {
    const absent = BASES[base]();
    const owner = request.split('.').slice(0, -1).reduce((current, part) => current[part], absent);
    delete owner.renderRequest;
    const expected = await load(absent);
    assert.deepEqual(expected, [`request-dropped ${rowOf(request)}`], base);
    assert.deepEqual(await load(set(BASES[base](), request, null)), expected, base);
    assert.equal(state.results.value.length, 0);
  }
  // A settings-only file that holds Results is read the same way.
  const results = BASES.g47L().drawings[0].results;
  assert.deepEqual(await load({ ...BASES.so46(), results }), ['request-dropped renderRequest']);
  assert.deepEqual(await load(BASES.so46()), []);
});

// R2-M5: an editor Legend of another kind loses the Result's original Legend
// order and colors; Load keeps today's outcome (E-OD08) and lists it.
test('R2-M5: a top-level editorState.legend that is no object is listed', async () => {
  const session = set(fixture('legend-renamed-rows.v46.gbdraw-session.json.gz'), 'editorState.legend', 'x');
  assert.deepEqual(await load(session), ['setting-replaced editorState.legend']);
  assert.equal((state.originalLegendOrder?.value ?? []).length, 0);
});

// E4f m2 (E-OD36): an empty value of an optional editor map ([] as {} or
// null) holds no edit, so it loses nothing and is no row; a value of another
// kind still is.
test('E4f m2: an empty editor map is no row; a map of another kind is listed', async () => {
  const session = (path, value) => set(fixture('legend-renamed-rows.v46.gbdraw-session.json.gz'), path, value);
  for (const empty of [[], {}, null]) {
    assert.deepEqual(await load(session('editorState.legend', empty)), [], JSON.stringify(empty));
  }
  const withLegend = (key, value) => {
    const file = fixture('legend-renamed-rows.v46.gbdraw-session.json.gz');
    file.editorState.legend = { ...(file.editorState.legend ?? {}), [key]: value };
    return file;
  };
  assert.deepEqual(await load(withLegend('originalColors', [])), []);
  assert.deepEqual(await load(withLegend('originalColors', 'x')), ['setting-replaced editorState.legend.originalColors']);
  for (const other of ['x', 5]) {
    assert.deepEqual(await load(session('editorState.legend', other)), ['setting-replaced editorState.legend'], String(other));
  }
});

// OV-3282: a Load that opens on its committed set installs the saved Legend
// inventory and colors after the set's Results, by the rule of a set that
// has a Result.
test('OV-3282: a Load that opens on its committed set shows its saved Legend inventory', async () => {
  const session = fixture('legend-renamed-rows.v46.gbdraw-session.json.gz');
  const { originalOrder, originalColors } = session.editorState.legend;
  assert.ok(originalOrder.length > 0);
  assert.deepEqual(await load(session), []);
  assert.ok(state.results.value.length > 0);
  assert.deepEqual(state.originalLegendOrder.value, originalOrder);
  assert.deepEqual(state.originalLegendColors.value, originalColors ?? {});
});

// R2-m2: the verb agrees with each part's name (G1: the wording owner only).
test('R2-m2: a dropped Session part is named with the verb its name takes', () => {
  const dialog = describeLoadRepairs(['resources', 'editorState', 'modes', 'otherModeResult']
    .map((path) => ({ code: 'session-part-dropped', path, effect: 'dropped' })));
  const text = JSON.stringify(dialog);
  for (const plural of ['the stored input files', 'the saved diagram', 'both drawings']) {
    assert.ok(text.includes(`${plural} could not be read and are left out`), plural);
  }
  assert.match(text, /other mode could not be read and is left out/);
  // The place of each part is a Details line, not part of the list line (OV-4501).
  assert.deepEqual(dialog?.details, ['resources', 'editorState', 'modes', 'otherModeResult']);
});

// U8 (R1): Save reads the shown Results through the preview owner's
// `currentResults`, which writes the displayed Result's edits into its text.
test('U8: Save writes the Results that currentResults returns', async () => {
  await load(BASES.g47L());
  let reads = 0;
  const edited = (content) => (content.includes('data-u8-edit') ? content : content.replace('<svg ', '<svg data-u8-edit="1" '));
  sessionConfig.setPreviewRuntime({
    clearActiveRuntime: () => {},
    currentResults: () => {
      reads += 1;
      state.results.value = state.results.value.map((result, index) => (index === 0 ? { ...result, content: edited(result.content) } : result));
      return state.results.value;
    }
  });
  try {
    const document = await saved();
    assert.ok(reads > 0);
    assert.match(savedDrawingView(document, state.activeDrawingId.value).results[0].content, /data-u8-edit="1"/);
  } finally {
    sessionConfig.setPreviewRuntime({ clearActiveRuntime: () => {}, currentResults: () => state.results.value });
  }
});

// Review 4 L5 (D-214 B): Load records, beside the shown Circular request with
// slots, the Use custom stack switch of the loaded draft, so the switch turned
// off after the Load waits whole: the live track apply judges its hides with
// the stack on, as loaded (`committedTrackHideDrawing`).
test('Load records the Use custom stack switch of the loaded Circular draft beside its request (tobacco)', async () => {
  await load(gallery('tobacco-chloroplast.gbdraw'));
  const drawing = modeDrawing(state, 'circular');
  assert.equal(drawing.adv.circular_track_slots_enabled, true);
  drawing.adv.circular_track_slots_enabled = false;
  try {
    assert.equal(sessionConfig.committedTrackHideDrawing(drawing)?.adv.circular_track_slots_enabled, true,
      'Use custom stack off after the Load waits whole');
  } finally {
    drawing.adv.circular_track_slots_enabled = true;
  }
});

// OV-4564: Load admits a drawing's saved Results with the checks its display runs on them, so a set the
// drawing cannot show is dropped and listed in the Load dialog (A20) instead of failing later: a Result without
// composition metadata in a drawing Load gives no composition (the display's composition binding refuses it), and a
// Result that holds a Legend row of one key twice (the display's Legend binding refuses it, so no saved Legend edit
// can be shown on it). Chromium's sanitizer writes a malformed Result as a well-formed one, as here. The display
// also fits the canvas of a Result in a drawing with Canvas padding or a moved Legend (review): a Result without a
// viewBox, or with an invalid one, cannot be fitted, while one without a viewBox that needs no fit loads.
test('OV-4564: a saved Result its drawing cannot show drops its set with a row in the Load dialog', async () => {
  const base = await readSavedSession(new Blob([readFileSync(new URL('../fixtures/sessions/drawings-circular-linear.v51.gbdraw', import.meta.url))]));
  const circular = base.drawings.findIndex((drawing) => drawing.id === 'circular');
  /**
   * @param {string} shown @param {(content: string) => string} edit @param {boolean} [renamed]
   * @param {Record<string, number> | null} [canvasPadding] The drawing's saved Canvas padding.
   */
  const variant = (shown, edit, renamed = false, canvasPadding = null) => {
    const session = structuredClone(base);
    session.ui.activeDrawingId = shown;
    if (canvasPadding) session.drawings[circular].ui = { ...session.drawings[circular].ui, canvasPadding };
    const [result] = session.drawings[circular].results;
    result.content = edit(result.content);
    if (renamed) {
      // The Legend editor's rows of the Result, CDS renamed to Genes.
      const order = ['tRNA', 'rRNA', 'CDS', 'GC content', 'GC skew (+)', 'GC skew (-)'];
      session.drawings[circular].editorState = { ...session.drawings[circular].editorState, legend: {
        originalOrder: order,
        originalColors: { tRNA: '#e8b441', rRNA: '#71ee7d', CDS: '#54bcf8', 'GC content': '#a1a1a1', 'GC skew (+)': '#6dded3', 'GC skew (-)': '#ad72e3' },
        entries: order.map((caption) => ({ caption: caption === 'CDS' ? 'Genes' : caption, originalCaption: caption, featureIds: [] })),
        orderEdited: false, deletedEntries: [], colorOverrides: {}, strokeOverrides: {}, addedCaptions: []
      } };
    }
    return session;
  };
  const twice = (content) => {
    const [row] = /<g data-legend-key="CDS">.*?<\/g>/s.exec(content);
    return content.replace(row, row + row);
  };
  const uncomposed = () => '<svg xmlns="http://www.w3.org/2000/svg"><g/></svg>';
  // The composition metadata kept, the leading translates of its primary groups gone: the display reads the
  // binding and those translates together, so the Result is not one it can show.
  const noLeadingTranslate = (content) => content.replace(/(<g data-gbdraw-composition-role="primary"[^>]*?) transform="[^"]*"/g, '$1');
  const padding = { top: 20, right: 20, bottom: 20, left: 20 };
  const noViewBox = (content) => content.replace(/\sviewBox="[^"]*"/, '');
  const invalidViewBox = (content) => content.replace(/\sviewBox="[^"]*"/, ' viewBox="0 0 x y"');
  // The Legend moved 300 px right of where Python drew it.
  const movedLegend = (content) => content.replace(/(<g data-gbdraw-composition-role="legend" id="legend" transform="translate\()([-\d.]+)/,
    (_, head, x) => `${head}${Number(x) + 300}`);
  /** @param {Record<string, unknown>} session */
  const loaded = async (session) => {
    /** @type {string[]} */
    const dialogs = [];
    const result = await importSession(await input(session), {
      transformLegacyResultSvg, confirmLoadRepairs: async (dialog) => { dialogs.push(...dialog.items); return true; }
    });
    assert.equal(result.status, 'ok', JSON.stringify(result.error));
    return { rows: result.repairs.map(({ code, path }) => `${code} ${path}`), dialogs };
  };
  // The same row whether the drawing is opened or not (OV-4629).
  const results = `session-part-dropped drawings[${circular}].results`;
  const cases = [
    ['a Result without composition metadata in a drawing not opened', variant('linear', uncomposed), [results]],
    ['a Legend row twice with a saved rename, drawing not opened', variant('linear', twice, true), [results]],
    ['a Legend row twice with a saved rename, drawing opened', variant('circular', twice, true), [results]],
    ['a Legend row twice without an edit, drawing not opened', variant('linear', twice), [results]],
    ['composition metadata without its leading translates, drawing not opened', variant('linear', noLeadingTranslate), [results]],
    ['composition metadata without its leading translates, drawing opened', variant('circular', noLeadingTranslate), [results]],
    ['no viewBox in a drawing with Canvas padding, drawing not opened', variant('linear', noViewBox, false, padding), [results]],
    ['no viewBox in a drawing with Canvas padding, drawing opened', variant('circular', noViewBox, false, padding), [results]],
    ['an invalid viewBox in a drawing with Canvas padding, drawing not opened', variant('linear', invalidViewBox, false, padding), [results]],
    ['a moved Legend in a Result without a viewBox, drawing not opened', variant('linear', (content) => noViewBox(movedLegend(content))), [results]],
    ['a moved Legend in a Result without a viewBox, drawing opened', variant('circular', (content) => noViewBox(movedLegend(content))), [results]]
  ];
  const seen = [];
  for (const [label, session] of cases) {
    const { rows: listed, dialogs } = await loaded(session);
    seen.push({ label, listed, dialogs });
  }
  // The row names the drawing (review M2).
  assert.equal(base.drawings[circular].name, 'Circular');
  const row = 'Saved diagram of the drawing "Circular": its saved Results could not be read or shown and are left out; the drawing keeps its settings.';
  assert.deepEqual(seen, cases.map(([label, , listed]) => ({ label, listed, dialogs: [row] })));
  // A Result without a viewBox whose canvas the display leaves as it is still loads.
  assert.deepEqual(await loaded(variant('linear', noViewBox)), { rows: [], dialogs: [] });
});

// OV-4564 (review M2): the row of each drawing whose saved Results Load leaves out names that drawing, the opened
// one and the other alike, so two such drawings give two rows. The name is the row's text only: two drawings of one
// name still give a row each, which Details tells apart by the drawing's place in the file.
test('OV-4564: each drawing whose saved Results Load leaves out has a row of its own that names it', async () => {
  const base = await readSavedSession(new Blob([readFileSync(new URL('../fixtures/sessions/drawings-circular-linear.v51.gbdraw', import.meta.url))]));
  const uncomposed = '<svg xmlns="http://www.w3.org/2000/svg"><g/></svg>';
  /** @param {Record<string, string>} [names] Drawing names by drawing ID. */
  const bothUncomposed = (names = {}) => {
    const session = structuredClone(base);
    for (const drawing of session.drawings) {
      drawing.results[0].content = uncomposed;
      if (Object.hasOwn(names, drawing.id)) drawing.name = names[drawing.id];
    }
    return session;
  };
  /** @param {Record<string, unknown>} session */
  const dialogOf = async (session) => {
    /** @type {{ items: string[], details: string[] } | null} */
    let shown = null;
    const result = await importSession(await input(session), {
      transformLegacyResultSvg, confirmLoadRepairs: async ({ items, details }) => { shown = { items, details }; return true; }
    });
    assert.equal(result.status, 'ok', JSON.stringify(result.error));
    assert.ok(shown, 'the Load dialog is shown');
    return { items: [...shown.items].sort(), details: [...shown.details].sort() };
  };
  /** @param {string} name */
  const row = (name) => `Saved diagram of the drawing "${name}": its saved Results could not be read or shown and are left out; the drawing keeps its settings.`;
  /** @param {string} id @param {string} name */
  const detail = (id, name) => `drawings[${base.drawings.findIndex((drawing) => drawing.id === id)}].results ("${name}")`;
  assert.equal(base.ui.activeDrawingId, 'linear', 'Linear is opened, Circular is not');
  assert.deepEqual(await dialogOf(bothUncomposed()), {
    items: [row('Circular'), row('Linear')],
    details: [detail('circular', 'Circular'), detail('linear', 'Linear')].sort()
  });
  // Two drawings of one name: Load names the later one as the app names a copy, with a row of its own (OV-4758), and
  // each drawing's row names it by the name it loads with.
  const linearAt = base.drawings.findIndex((drawing) => drawing.id === 'linear');
  assert.ok(linearAt > base.drawings.findIndex((drawing) => drawing.id === 'circular'), 'Linear is the later drawing');
  assert.deepEqual(await dialogOf(bothUncomposed({ circular: 'Genome', linear: 'Genome' })), {
    items: [
      'Drawing "Genome": another drawing of this Session has the same name; it was loaded as "Genome copy".',
      row('Genome'), row('Genome copy')
    ].sort(),
    details: [detail('circular', 'Genome'), `drawings[${linearAt}].name ("Genome")`, detail('linear', 'Genome copy')].sort()
  });
});

// OV-4772: the rows of a Session 51 drawing whose saved request Load cannot read name the
// drawing by its name as loaded, one row per drawing, also for two drawings of one mode; a drawing's rename row is
// listed before every row that uses its new name. Three Linear drawings, the first opened.
test('OV-4772: each drawing whose saved request Load cannot read has a row of its own that names it', async () => {
  const base = await readSavedSession(new Blob([readFileSync(new URL('../fixtures/sessions/BGC0000708-BGC0000709-copy-crop.v51-web.gbdraw', import.meta.url))]));
  /** @param {(session: typeof base) => void} edit @param {string[]} [names] */
  const three = (edit, names) => {
    const session = structuredClone(base);
    session.drawings.push({ ...structuredClone(session.drawings[1]), id: 'linear-3', name: 'Linear 3' });
    session.ui.activeDrawingId = session.drawings[0].id;
    names?.forEach((name, index) => { session.drawings[index].name = name; });
    edit(session);
    return session;
  };
  /** @param {Record<string, unknown>} session */
  const dialogOf = async (session) => {
    /** @type {{ items: string[], details: string[] } | null} */
    let shown = null;
    const result = await importSession(await input(session), {
      transformLegacyResultSvg, confirmLoadRepairs: async ({ items, details }) => { shown = { items, details }; return true; }
    });
    assert.equal(result.status, 'ok', JSON.stringify(result.error));
    assert.ok(shown, 'the Load dialog is shown');
    return { items: [...shown.items], details: [...shown.details] };
  };
  /** @param {typeof base} session @param {number[]} places */
  const circularRequests = (session, places, inputs = true) => places.forEach((index) => {
    session.drawings[index].renderRequest.mode = 'circular';
    if (!inputs) delete session.drawings[index].webFiles;
  });
  assert.deepEqual(base.drawings.map(({ name, mode }) => [name, mode]), [['Linear', 'linear'], ['Linear copy', 'linear']]);
  /** @param {string} name */
  const other = (name) => `Saved diagram of the drawing "${name}": its settings could not be read; that diagram and its Results are left out.`;
  /** @param {string} name */
  const otherUnbound = (name) => `Saved diagram of the drawing "${name}": its settings could not be read; that diagram, its Results and the input files it names are left out. Choose its input files again to draw it.`;
  // (i) Two drawings of one mode: two rows, each naming its drawing; without input files of their own too.
  assert.deepEqual((await dialogOf(three((session) => circularRequests(session, [1, 2])))).items,
    [other('Linear copy'), other('Linear 3')]);
  assert.deepEqual((await dialogOf(three((session) => circularRequests(session, [1, 2], false)))).items,
    [otherUnbound('Linear copy'), otherUnbound('Linear 3')]);
  // Two names that differ past the bound read as one sentence, and still give a row each: a row is told apart by
  // the drawing's place, never by its name.
  const long = 'L'.repeat(70);
  const equal = await dialogOf(three((session) => circularRequests(session, [1, 2]), ['Linear', `${long}a`, `${long}b`]));
  assert.equal(equal.items.length, 2);
  assert.equal(equal.items[0], equal.items[1]);
  assert.deepEqual(equal.details.map((line) => line.split(' ')[0]), ['drawings[1].renderRequest.mode', 'drawings[2].renderRequest.mode']);
  // (ii) The opened drawing's row names it.
  const opened = 'Saved diagram of the drawing "Linear": the settings of the saved diagram could not be read. The saved diagram, its Results, the feature list and the run metadata are left out; the drawing keeps its settings and the input files they name.';
  assert.deepEqual((await dialogOf(three((session) => circularRequests(session, [0])))).items, [opened]);
  // (iii) A rename is listed before the row that uses the new name, in the list and under Details.
  const uncomposed = '<svg xmlns="http://www.w3.org/2000/svg"><g/></svg>';
  const renamed = await dialogOf(three((session) => { session.drawings[1].results[0].content = uncomposed; }, ['Plot', 'Plot', 'Other']));
  assert.deepEqual(renamed.items, [
    'Drawing "Plot": another drawing of this Session has the same name; it was loaded as "Plot copy".',
    'Saved diagram of the drawing "Plot copy": its saved Results could not be read or shown and are left out; the drawing keeps its settings.'
  ]);
  assert.deepEqual(renamed.details, ['drawings[1].name ("Plot")', 'drawings[1].results ("Plot copy")']);
  // (iv) A rename and a request row: the request row quotes the loaded name.
  assert.deepEqual((await dialogOf(three((session) => circularRequests(session, [1]), ['Plot', 'Plot', 'Other']))).items, [
    'Drawing "Plot": another drawing of this Session has the same name; it was loaded as "Plot copy".',
    other('Plot copy')
  ]);
  // (v) In a non-English UI a row quotes a drawing's name as the drawing bar shows it: a default name
  // ("Linear", "Linear 3") in the UI language, as the request rows and the Results row show.
  const { SOURCE_LOCALE, setUiLocale } = await import('../../gbdraw/web/js/utils/i18n.js');
  try {
    await setUiLocale('ja', async () => ({ default: { Linear: '直鎖状', Circular: '環状' } }));
    assert.deepEqual((await dialogOf(three((session) => circularRequests(session, [0, 2])))).items.sort(),
      [opened.replace('"Linear"', '"直鎖状"'), other('直鎖状 3')].sort());
    assert.deepEqual((await dialogOf(three((session) => { session.drawings[2].results[0].content = uncomposed; }))).items, [
      'Saved diagram of the drawing "直鎖状 3": its saved Results could not be read or shown and are left out; the drawing keeps its settings.'
    ]);
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

// OV-4564 (review): a shown drawing whose feature catalog cannot be read takes the legacy admission of its saved
// Results. That admission runs the display's checks too, so a Result with malformed composition metadata drops its
// set with a row instead of failing the Load. The set keeps no Result, so no Features row says its preview stays
// (OV-4770).
test('OV-4564: a Result with malformed composition metadata in a drawing whose feature catalog cannot be read drops its set', async () => {
  const session = await readSavedSession(new Blob([readFileSync(new URL('../fixtures/sessions/drawings-circular-linear.v51.gbdraw', import.meta.url))]));
  const circular = session.drawings.findIndex((drawing) => drawing.id === 'circular');
  session.ui.activeDrawingId = 'circular';
  const drawing = session.drawings[circular];
  drawing.editorState = { ...drawing.editorState, featureCatalog: { ...drawing.editorState.featureCatalog, schema: 1 } };
  const [result] = drawing.results;
  result.content = result.content.replace(/\sdata-gbdraw-composition="[^"]*"/, ' data-gbdraw-composition="{bad"');
  const loaded = await importSession(await input(session), { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  const rows = loaded.repairs.map(({ code, path }) => `${code} ${path}`);
  assert.deepEqual(rows, [`session-part-dropped drawings[${circular}].results`]);
});

// OV-4770: the Features row says the drawing's SVG preview stays, so Load lists it only beside Results it keeps. A
// shown drawing whose Results cannot be read and whose feature catalog cannot be read has the one row of its Results;
// the catalog alone gives the Features row, and the preview stays.
test('OV-4770: a feature catalog that cannot be read is listed only for a drawing that keeps its saved Results', async () => {
  const base = await readSavedSession(new Blob([readFileSync(new URL('../fixtures/sessions/drawings-circular-linear.v51.gbdraw', import.meta.url))]));
  const circular = base.drawings.findIndex((drawing) => drawing.id === 'circular');
  /** @param {boolean} unreadResults */
  const loaded = async (unreadResults) => {
    const session = structuredClone(base);
    session.ui.activeDrawingId = 'circular';
    const drawing = session.drawings[circular];
    drawing.editorState = { ...drawing.editorState, featureCatalog: { ...drawing.editorState.featureCatalog, schema: 1 } };
    if (unreadResults) drawing.results[0].content = 42;
    const result = await importSession(await input(session), { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
    assert.equal(result.status, 'ok', JSON.stringify(result.error));
    return { rows: result.repairs.map(({ code, path }) => `${code} ${path}`), shown: state.results.value.length };
  };
  assert.deepEqual(await loaded(true), { rows: [`session-part-dropped drawings[${circular}].results`], shown: 0 });
  assert.deepEqual(await loaded(false), {
    rows: [`feature-recovery-failed drawings[${circular}].editorState.featureCatalog`], shown: base.drawings[circular].results.length
  });
});
