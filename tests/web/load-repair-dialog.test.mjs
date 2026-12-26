// BA-D25 (Load repair dialog): Load reads a file as far as it can and, when
// something cannot be fully restored, asks once before anything changes.
// `utils/load-repairs.js` owns the wording (G1); the Load port answers.
import assert from 'node:assert/strict';
import { test } from 'node:test';
import { readFileSync, readdirSync } from 'node:fs';
import { spawnSync } from 'node:child_process';
import { join } from 'node:path';
import { gunzipSync } from 'node:zlib';
import { File } from 'node:buffer';
import { installSessionImportWorker } from './helpers/session-import-node.mjs';
import { validateWebConfigOverrides, pythonLegacySessionUpgrader } from './helpers/python-evaluator.mjs';
import { installSvgDom } from '../../tools/svg-dom.mjs';
import { modeDrawing } from './helpers/drawing-state.mjs';
import { drawingViewAt, savedDrawingView, savedModesView, withSavedDrawingView } from './helpers/saved-drawing-view.mjs';
import { callerSession } from './helpers/session-caller.mjs';
import { sessionRollbackPort } from './helpers/session-rollback-port.mjs';
import { sessionLoadEvent, readSavedSession } from './helpers/session-documents.mjs';
import { displayedLegendRows, withTreeSerializer } from './helpers/displayed-legend-rows.mjs';
import { templateBinding } from './helpers/template-binding.mjs';
import { makeTempDirSync } from './helpers/temp-dir.cjs';

globalThis.window = {
  Vue: {
    ref: (value) => ({ value }), reactive: (value) => value,
    computed: (getter) => ({ get value() { return getter(); } }),
    nextTick: async () => {}
  },
  DOMPurify: { sanitize: (value) => value }
};
// Save Session downloads through a link (G2 saves the loaded Session); setUiLocale sets the page's lang.
globalThis.document = { createElement: () => ({ click: () => {} }), documentElement: { setAttribute: () => {} } };
installSvgDom();
globalThis.File = File;
globalThis.alert = () => {};
installSessionImportWorker();
// A Session 27-44 moves to a Session 49 in Python, as the composition root's
// Worker port does it (DESIGN 4.3).
const { setLegacySessionUpgrader } = await import('../../gbdraw/web/js/services/legacy-session-upgrade.js');
setLegacySessionUpgrader(pythonLegacySessionUpgrader());

const sessionConfig = await import('../../gbdraw/web/js/services/config.js');
const { getCommittedCanonicalSession, setUnmanagedConfigOverrideValidator, installShownDrawing } = sessionConfig;
const { MODE_SCOPED_SETTINGS } = await import('../../gbdraw/web/js/mode-scoped-settings.generated.js');
const { readSessionDocument } = await import('../../gbdraw/web/js/services/session-authority.js');
// The Worker's typed override check, run by Python (as session-cli-compatibility does).
setUnmanagedConfigOverrideValidator(async (payload) => ({ result: await validateWebConfigOverrides(payload) }));
// A Session older than 40 has its Results transformed through the composition root's port.
const { transformLegacyResultSvg } = await import('../../gbdraw/web/js/app/app-setup.js');
// Node has no diagram Worker: Python's conversion of the protein results a
// Session up to 47 stored for a reversed record (OV-1145) is stubbed per test.
const { setStoredProteinResultFrameConverter } = await import('../../gbdraw/web/js/services/main-session-comparison-frame.js');
const { readSessionResourceText } = await import('../../gbdraw/web/js/services/session-resource-backing.js');
const { state } = await import('../../gbdraw/web/js/state.js');
await (await import('./helpers/drawing-state.mjs')).addStartLinearDrawing();
// The Circular and Linear pair a case works on (a one-mode Load makes no drawing of the other mode).
const addPairDrawings = await (await import('./helpers/drawing-state.mjs')).modeDrawingsAdder();
const { bindDrawingInputFileTree } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
const rollbackPort = await sessionRollbackPort(state);
const { exportSession, importSession } = callerSession(sessionConfig, state, rollbackPort);
// The real port, with a note when the Load captures or restores.
const spyOnPort = (onCapture, onRestore = () => {}) => ({
  capture: () => { onCapture(); return rollbackPort.capture(); },
  replaceHistoryMembers: rollbackPort.replaceHistoryMembers,
  followDrawingCopy: rollbackPort.followDrawingCopy,
  restoreHistoryMembers: rollbackPort.restoreHistoryMembers,
  restore: (snapshot) => { onRestore(); return rollbackPort.restore(snapshot); },
  endWorkOutside: rollbackPort.endWorkOutside,
  release: rollbackPort.release
});
const { describeLoadRepairs, loadRepair } = await import('../../gbdraw/web/js/utils/load-repairs.js');
const { SOURCE_LOCALE, setUiLocale } = await import('../../gbdraw/web/js/utils/i18n.js');
const { errorText } = await import('../../gbdraw/web/js/utils/error-text.js');
const { createDefaultCircularTrackSlots } = await import('../../gbdraw/web/js/services/circular-track-slot-model.js');
const { createDefaultLinearTrackSlots } = await import('../../gbdraw/web/js/services/linear-track-slot-model.js');

const fixture = (name) => JSON.parse(gunzipSync(readFileSync(new URL(`../fixtures/sessions/${name}`, import.meta.url))));
const input = (session) => sessionLoadEvent(session);
// What a Load replaces: the drawings and their settings and edits, the shown
// mode and Results, the title, the input files. `shownResults: false` leaves
// the shown Results out.
const loadedState = ({ shownResults = true } = {}) => JSON.stringify({
  mode: state.mode.value,
  title: state.sessionTitle.value,
  ...(shownResults ? { results: state.results.value.map((result) => result.content) } : {}),
  files: [...state.drawingList().flatMap((drawing) => Object.keys(drawing.files))],
  drawings: Object.fromEntries(state.drawingList().map((drawing) => [drawing.id, {
    form: drawing.form, adv: drawing.adv, featureOverrides: drawing.featureOverrides,
    legendEntries: drawing.legendEntries.value
  }]))
});

// A Linear Session 44 with one Feature visibility edit that names no feature
// of its saved catalog: the feature-edit migration drops it.
const unmatchedEditSession = () => {
  const session = fixture('feature-edits-crop-rc.v44.gbdraw-session.json.gz');
  session.features.featureVisibilityOverrides.f00000000_record_2 = 'off';
  return session;
};

test('a lossy Load asks once before it changes anything, and Cancel leaves everything as it was (PLAN 12.7 (1), (2))', async () => {
  const before = await importSession(await input(fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz')), {
    confirmLoadRepairs: async () => assert.fail('a file Load restores fully asks nothing')
  });
  assert.equal(before.status, 'ok', JSON.stringify(before.error));
  const snapshot = loadedState();
  const snapshotWithoutResults = loadedState({ shownResults: false });

  const dialogs = [];
  const reached = [];
  const event = await input(unmatchedEditSession());
  const canceled = await importSession(event, {
    confirmLoadRepairs: async (dialog) => {
      dialogs.push(dialog);
      // Nothing is applied while the question is open. A Session 27-44 shows
      // its stored figure while Python upgrades it (DESIGN 4.3, D-15-145): the
      // shown Results are left out here, and Cancel restores them (below).
      assert.equal(loadedState({ shownResults: false }), snapshotWithoutResults);
      return false;
    },
    rollbackState: spyOnPort(() => reached.push('snapshot'), () => reached.push('restore')),
    afterImport: async () => reached.push('afterImport'),
    beforePreviewMount: () => { reached.push('preview'); return null; },
    installLoadedArtifactSlots: () => reached.push('slots')
  });
  assert.equal(canceled.status, 'canceled');
  assert.deepEqual(dialogs, [{
    title: 'Load this file?',
    description: 'Some parts of this file cannot be fully restored:',
    items: ['1 feature edit from an older Session could not be matched to a feature of its saved diagram and was dropped.'],
    details: ['features'],
    breakPaths: ['features'],
    note: 'Save Session afterwards writes the current format. The file itself is not changed.'
  }]);
  assert.equal(loadedState(), snapshot);
  assert.deepEqual(reached, []);
  assert.equal(event.target.value, '');

  const loaded = await importSession(await input(unmatchedEditSession()), { confirmLoadRepairs: async () => true });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.deepEqual(loaded.repairs.map(({ code, count }) => ({ code, count })), [{ code: 'feature-edit-unmatched', count: 1 }]);
  assert.deepEqual(loaded.notices, []);
  assert.notEqual(loadedState(), snapshot);
});

// OV-652 (BA-D11, BA-D25): a stored legend position outside its mode reads
// as the mode's default or as unset and is listed with the value used
// (BA-OD89); case and outer spaces are no row.
test('a legend position outside its mode is listed at Load (OV-652)', async () => {
  const session = fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz');
  session.ui.generatedLegendPosition = 'upper_left';
  session.ui.layoutPreferences = {
    circular: { single: { legend: ' Upper_Left ' }, multi: { legend: null } }, linear: { legend: 'banana' }
  };
  const dialogs = [];
  const details = [];
  const loaded = await importSession(await input(session), { confirmLoadRepairs: async (dialog) => { dialogs.push(dialog.items); details.push(dialog.details); return true; } });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.deepEqual(dialogs, [[
    'Legend: the position "upper_left" is not one of its mode\'s positions; bottom is used.',
    'Legend: the position "banana" is not one of its mode\'s positions; bottom is used.'
  ]]);
  assert.deepEqual(details, [['ui.generatedLegendPosition = "upper_left"', 'ui.layoutPreferences.linear.legend = "banana"']]);
  assert.equal(state.generatedLegendPosition.value, 'bottom');
  assert.equal(modeDrawing(state, 'linear').form.legend, 'bottom');
  assert.equal(modeDrawing(state, 'circular').layoutPreferences.circular.single.legend, 'upper_left');
});

// OV-1967: a Session 27-43 keeps its layout in the legacy `ui` fields. Load
// reads them as the Load before the Worker route did
// (`restoredLayoutPreferences`): `ui.legend` gives the Linear legend when
// `ui.linearLegendPosition` holds no Linear position, which is listed.
test('a Session 27-44 layout kept in legacy ui fields reaches its drawings (OV-1967)', async () => {
  const session = fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz');
  delete session.ui.layoutPreferences;
  session.ui.legend = 'top';
  session.ui.linearLegendPosition = 'banana';
  const dialogs = [];
  const details = [];
  const loaded = await importSession(await input(session), { confirmLoadRepairs: async (dialog) => { dialogs.push(dialog.items); details.push(dialog.details); return true; } });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.deepEqual(dialogs, [[
    'Legend: the position "banana" is not one of its mode\'s positions; it is not used.'
  ]]);
  assert.deepEqual(details, [['ui.linearLegendPosition = "banana"']]);
  assert.equal(modeDrawing(state, 'linear').layoutPreferences.linear.legend, 'top');
});

// G2: what Load applies after the dialog is what the dialog listed. Each
// stored leaf of a Session 46 is set to a value of another kind (and, for
// text and numbers, to an unknown value of its kind; for an unset leaf, to a
// number and a boolean too); the file is loaded and saved again. A leaf saved
// differently must be named by a row, unless the apply ignores it for a
// reason listed below, and a file Load refuses is refused before anything
// changes, so before the dialog (BA-OD96). The Session is one the current Web writes, with an entry in
// each list and two Depth series.
const savedSession = async (title) => {
  const result = await exportSession(title, { askChoice: async () => 'download' });
  assert.equal(result?.status, 'saved', JSON.stringify(result));
  return await readSavedSession(result.blob);
};
// The saved Session 49 read as one 46-48-shaped file of every drawing: each
// drawing's `modes.<mode>`, and the input bindings of every drawing in the
// one `webFiles.bindings` a Session 48 holds (each drawing saves its own
// mode's input slots; the shown drawing's card files win). Without the Linear
// drawing's record rows the file's layout rows would name no record.
const savedView = async (title) => {
  const document = await savedSession(title);
  const view = savedModesView(document);
  const bindingsOf = (entry) => savedDrawingView(document, entry.id).webFiles.bindings;
  const others = document.drawings.filter((entry) => entry.id !== document.ui.activeDrawingId);
  const { circularSources = [], ...bindings } = Object.assign({}, ...others.map(bindingsOf), view.webFiles.bindings);
  // A Session 48 binds the Circular input in `c_gb`, `c_gff` and `c_fasta` (the first File card of a Session 51).
  const [card = {}] = circularSources;
  view.webFiles = { ...view.webFiles, bindings: { ...bindings, c_gb: card.gb ?? null, c_gff: card.gff ?? null, c_fasta: card.fasta ?? null } };
  return view;
};
const leafPaths = (value, parts = []) => [
  ...(parts.length ? [parts] : []),
  ...(value && typeof value === 'object' ? Object.entries(value).flatMap(([key, child]) => (
    leafPaths(child, [...parts, Array.isArray(value) ? Number(key) : key]))) : [])
];
const dotted = (parts) => parts.map((part) => (typeof part === 'number' ? `[${part}]` : `.${part}`)).join('').slice(1);
const valueAt = (value, parts) => parts.reduce((current, part) => (current == null ? undefined : current[part]), value);
/**
 * A value of another kind, an unknown value of the same kind, a number and a
 * boolean for an unset leaf, and a valid number other than the stored one (a
 * fraction stays a fraction, an integer an integer).
 */
const MUTATIONS = {
  otherKind: (value) => (value === null ? 'x-mut' : Array.isArray(value) || typeof value === 'object' ? 5
    : typeof value === 'string' ? 5 : 'x-mut'),
  sameKind: (value) => (typeof value === 'string' ? 'x-mut' : typeof value === 'number' ? -7.5 : undefined),
  unsetNumber: (value) => (value === null ? -7.5 : undefined),
  unsetBoolean: (value) => (value === null ? true : undefined),
  otherNumber: (value) => (typeof value !== 'number' ? undefined : value > 0 && value < 1 ? value / 2 : value * 2 + 1)
};
/** The stored values a Load sets aside without a row, with the reason. */
const UNLISTED_LEAVES = [
  // View state (BA-OD84 (3)).
  [/^ui\.(zoom|canvasPan|selectedResultIndex)$|^modes\.\w+\.ui\.selectedFeatureRecordIdx$/, 'view state'],
  // The committed request's mode is the shown mode, and its input type wins
  // over a stored one of no type (D1b OV-594; the fixture's request is Circular).
  [/^ui\.(mode|cInputType)$/, 'the request\'s mode and input type win'],
  // The pending palette's colors apply only with a pending palette.
  [/^modes\.\w+\.ui\.pendingPaletteColors$/, 'no pending palette'],
  // The committed mode's request sets a layout slot that is no object.
  [/^modes\.circular\.ui\.layoutPreferences$/, 'the request\'s layout wins'],
  // The Stroke options disclosure an earlier Session saved with a Legend entry (OV-157).
  [/^modes\.\w+\.editorState\.legend\.\w+\[\d+\]\.showStroke$/, 'view state'],
  // A record row that names no record of the Session names nothing the
  // figure draws; it is dropped without a row (as B47, BA-OD88). So is a
  // record turned OFF that names no record of its drawing.
  [/^modes\.\w+\.config\.linearRecordLayout\.rows\[\d+\]\.uid$/, 'a row naming no record'],
  [/^(modes\.\w+\.config\.)?recordsOff\[\d+\]$/, 'a record key naming no record']
];
const MODE_ROWS = MODE_SCOPED_SETTINGS.rows;
/** A value the drawing of its slice never draws (the registry gives it to the other mode). */
const otherModeValue = (path) => {
  const match = path.match(/^modes\.(circular|linear)\.(config|ui)\.(\w+)(?:\.(\w+))?/);
  if (!match) return false;
  const [, mode, part, head, next] = match;
  const row = MODE_ROWS.find((entry) => entry.domain === `${part}.${head}` && entry.path === next)
    ?? MODE_ROWS.find((entry) => entry.domain === part && entry.path === head);
  return Boolean(row) && row.modes !== 'both' && row.modes !== mode;
};
// A row names a key that holds a dot as `["key"]`.
const plainPath = (path) => path.replace(/\["([^"]*)"\]/g, '.$1');
const named = (path, repairs) => repairs.map((repair) => plainPath(repair.path)).some((at) => at === path || path.startsWith(`${at}.`)
  || path.startsWith(`${at}[`) || at.startsWith(`${path}.`) || at.startsWith(`${path}[`));
const G2_FIXTURE = 'legend-renamed-rows.v46.gbdraw-session.json.gz';
/** A Depth series' fields with nothing set. */
const DEFAULT_SERIES = { height: null, large_tick_interval: null, small_tick_interval: null, tick_font_size: null };
/**
 * The G2 fixture as the current Web saves it with an entry in each list and two Depth series. `overrides`: with an
 * unmanaged config override, whose check runs Python once per Load (about 2 s), so only its own leaves are mutated.
 */
const filledSession = async ({ overrides = false } = {}) => {
  const draft = fixture(G2_FIXTURE);
  for (const mode of ['circular', 'linear']) {
    const { config } = draft.modes[mode];
    config.rules = [{ feat: 'CDS', qual: 'product', val: 'hypothetical', color: '#778899', cap: 'Hypothetical' }];
    config.whitelist = [{ feat: 'CDS', qual: 'product', key: 'cytochrome c oxidase' }];
    config.qualifierPriorityRules = [{ feat: 'CDS', order: 'gene' }];
    config.annotationSets = [{
      id: 'a', annotations: [{ id: 'r', target: { kind: 'coordinateSpan', start: 1, end: 10 }, label: 'x', mark: 'bracket', lane: 0 }]
    }];
    config.circularConservation.series = [{ sourceIndex: 0, label: 'Danio' }];
    config.adv.depth_tracks = [config.adv.depth_tracks[0], { ...DEFAULT_SERIES, label: 'Coverage B', color: '#123456' }];
    const { features } = draft.modes[mode];
    features.featureColorOverrides = { 'feature-a': '#112233' };
    features.labelOverrideRows = [{ recordId: '*', featureType: 'CDS', qualifier: 'product', valueRegex: 'x', labelText: 'y' }];
  }
  // Each list the E1 readers read holds an entry, so G2 changes it. (A
  // comparison edge names two records; the fixture has one Linear record.)
  const circular = draft.modes.circular;
  const recordKey = 'circular:#1';
  circular.config.recordsOff = ['#1'];
  circular.config.featurePlacementOverrides = {
    [JSON.stringify([recordKey, 'f1234abcd'])]: { recordKey, biologicalFeatureId: 'f1234abcd', placement: { kind: 'main' } }
  };
  if (overrides) circular.config.unmanagedConfigOverrides = { 'objects.gc_content.percent_background_opacity': 0.42 };
  circular.config.recordDisplayDrafts = [{
    sourceUid: 'circular', selector: '#1', recordId: 'same', topologyOverride: null, startCoordinate: 25,
    reverseComplementOverride: null, anchorIntent: null
  }];
  draft.modes.linear.config.recordsOff = [draft.webFiles.bindings.linearSeqs[0].uid];
  draft.modes.linear.editorState.legend.strokeOverrides = { CDS: { strokeColor: '#123456', strokeWidth: 1 } };
  const loaded = await importSession(await input(draft), { confirmLoadRepairs: async ({ items }) => assert.fail(items.join('\n')) });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  for (const drawing of state.drawingList()) {
    drawing.linearRecordRows.splice(0, drawing.linearRecordRows.length, ...modeDrawing(state, 'linear').linearSeqs.map(({ uid }, index) => ({ uid, row: index + 1 })));
  }
  // The G2 file is the saved drawings as one 48-shaped file (every leaf has a place `modes.<mode>...`).
  return drawingViewAt(await savedView('g2-filled'), 48);
};
/**
 * Loads `base` with each mutation of each leaf under `roots` and saves it
 * again. Returns the files refused after the commit and the leaves saved
 * differently without a row. `savedParts` maps a leaf of the file to its place
 * in the saved Session; a row names the leaf by its place in the file.
 */
const mutationFindings = async (base, roots, savedParts = (parts) => parts) => {
  const loadedBase = await importSession(await input(base), { confirmLoadRepairs: async ({ items }) => assert.fail(items.join('\n')) });
  assert.ok(['ok', 'legacy'].includes(loadedBase.status), JSON.stringify(loadedBase.error));
  assert.ok(Object.isFrozen(loadedBase.repairs));
  const baseSaved = await savedView('g2-base');
  const leaves = roots.flatMap((root) => leafPaths(valueAt(base, root)).map((rest) => [...root, ...rest]))
    // A leaf the Save writes differently without a change is not this check's.
    .filter((parts) => JSON.stringify(valueAt(baseSaved, savedParts(parts))) === JSON.stringify(valueAt(base, parts)));
  const silent = [];
  const refusedAfterTheCommit = [];
  let checked = 0;
  for (const [kind, mutate] of Object.entries(MUTATIONS)) {
    for (const parts of leaves) {
      const path = dotted(parts);
      const savedPath = dotted(savedParts(parts));
      const mutated = mutate(valueAt(base, parts));
      if (mutated === undefined || UNLISTED_LEAVES.some(([pattern]) => pattern.test(savedPath)) || otherModeValue(savedPath)) continue;
      const file = structuredClone(base);
      valueAt(file, parts.slice(0, -1))[parts.at(-1)] = mutated;
      let committed = false;
      const loaded = await importSession(await input(file), {
        confirmLoadRepairs: async () => true,
        rollbackState: spyOnPort(() => { committed = true; })
      });
      if (!['ok', 'legacy'].includes(loaded.status)) {
        if (committed) refusedAfterTheCommit.push(`${kind} ${path}: ${JSON.stringify(mutated)}`);
        continue;
      }
      checked += 1;
      let savedFile;
      try {
        savedFile = await savedView(`g2-${checked}`);
      } catch (error) {
        silent.push(`${kind} ${path}: ${JSON.stringify(mutated)} -> Save fails: ${error.message}`);
        continue;
      }
      const saved = valueAt(savedFile, savedParts(parts));
      // A number may be saved as its text, and a track slot measure as pixels.
      const kept = JSON.stringify(saved) === JSON.stringify(mutated)
        || (typeof mutated === 'number' && (saved === String(mutated) || saved === `${mutated}px`));
      if (!kept && !named(path, loaded.repairs)) {
        silent.push(`${kind} ${path}: ${JSON.stringify(mutated)} -> ${JSON.stringify(saved)}`);
      }
    }
  }
  return { checked, refusedAfterTheCommit, silent };
};
test('no apply step after the dialog drops or changes a stored value the dialog did not list (G2)', async () => {
  const base = await filledSession();
  for (const mode of ['circular', 'linear']) {
    const { config } = base.modes[mode];
    for (const list of [config.rules, config.whitelist, config.annotationSets, config.qualifierPriorityRules,
      config.circularConservation.series, config.linearRecordLayout.rows]) assert.ok(list.length > 0, mode);
    assert.equal(config.adv.depth_tracks.length, 2, mode);
  }
  const circular = base.modes.circular;
  for (const list of [circular.features.featureColorOverrides, circular.features.labelOverrideRows, circular.config.recordsOff,
    circular.config.featurePlacementOverrides, circular.config.recordDisplayDrafts,
    circular.config.adv.circular_track_slots, base.modes.linear.config.recordsOff, base.modes.linear.config.adv.linear_track_slots,
    base.modes.linear.editorState.legend.strokeOverrides]) assert.ok(Object.keys(list).length > 0);
  const roots = [['ui'], ...['circular', 'linear'].flatMap((mode) => ['config', 'ui', 'features', 'editorState'].map((part) => ['modes', mode, part]))];
  const { checked, refusedAfterTheCommit, silent } = await mutationFindings(base, roots);
  assert.ok(checked > 100, String(checked));
  assert.deepEqual({ refusedAfterTheCommit, silent }, { refusedAfterTheCommit: [], silent: [] });
  const withOverrides = await filledSession({ overrides: true });
  const overrides = await mutationFindings(withOverrides, [['modes', 'circular', 'config', 'unmanagedConfigOverrides']]);
  assert.ok(overrides.checked > 0, String(overrides.checked));
  assert.deepEqual({ refusedAfterTheCommit: overrides.refusedAfterTheCommit, silent: overrides.silent },
    { refusedAfterTheCommit: [], silent: [] });
});

// G2 for a configuration file (BA-OD99 b): the stored settings of the shown
// drawing of the same Session, as a standalone file, applied over that drawing.
test('no apply step after the dialog drops or changes a stored value of a configuration file the dialog did not list (G2)', async () => {
  const session = await filledSession();
  const loadedSession = await importSession(await input(session), { confirmLoadRepairs: async () => assert.fail('the fixture loads as is') });
  assert.equal(loadedSession.status, 'ok', JSON.stringify(loadedSession.error));
  const mode = state.mode.value;
  const configFile = structuredClone(session.modes[mode].config);
  for (const list of [configFile.rules, configFile.whitelist]) assert.ok(list.length > 0, mode);
  const { checked, refusedAfterTheCommit, silent } = await mutationFindings(configFile, [[]], (parts) => ['modes', mode, 'config', ...parts]);
  assert.ok(checked > 100, String(checked));
  assert.deepEqual({ refusedAfterTheCommit, silent }, { refusedAfterTheCommit: [], silent: [] });
});

// Values Load changed without a row: a qualifier priority rule, a form text of another kind,
// and an annotation mark and lane are read after the dialog with the readers
// that list them before it (BA-OD87).
test('a priority rule, a form value of another kind and an annotation mark or lane are listed before the Load (G2, BA-OD87)', async () => {
  const session = fixture('legend-renamed-rows.v46.gbdraw-session.json.gz');
  session.modes.circular.config.qualifierPriorityRules = [
    { feat: 'CDS', order: '' }, { feat: 'CDS', order: 'product' }, { feat: 'CDS', order: 'gene' }
  ];
  session.modes.circular.config.form.plot_title = 5;
  session.modes.linear.config.annotationSets = [{
    id: 'a', annotations: [{ id: 'r', target: { kind: 'coordinateSpan', start: 1, end: 10 }, label: 'x', mark: 'circle', lane: 'top' }]
  }];
  const { items, details } = await loadAnswering(session);
  assert.deepEqual(items, [
    'Plot Title: 1 saved value cannot be used; the default is used instead.',
    'Settings: the saved value "circle" cannot be used; bracket is used instead.',
    'Settings: the saved value "top" cannot be used; 0 is used instead.',
    'Settings: 2 saved entries could not be read; they are left out.'
  ]);
  assert.deepEqual(details, [
    'modes.circular.config.form.plot_title',
    'modes.circular.config.qualifierPriorityRules (2)',
    'modes.linear.config.annotationSets[0].annotations[0].mark = "circle"',
    'modes.linear.config.annotationSets[0].annotations[0].lane = "top"'
  ]);
  assert.deepEqual([...modeDrawing(state, 'circular').manualPriorityRules], [{ feat: 'CDS', order: 'gene' }]);
  assert.deepEqual(modeDrawing(state, 'linear').annotationSets[0].annotations.map(({ mark, lane }) => [mark, lane]), [['bracket', 0]]);
});

// BA-D15 (OV-569, OV-710): a legacy configuration file is read before it is
// applied; malformed record display settings are dropped and listed, and
// Cancel leaves the drawing as it was.
test('a legacy configuration with malformed record display settings loads with the rows dropped and listed (PLAN 12.7 (3), E-OD04)', async () => {
  const legacy = { form: { legend: 'left' }, recordDisplayDrafts: [{ junk: 1 }, 5, 'x'] };
  const drawing = modeDrawing(state, state.mode.value === 'linear' ? 'linear' : 'circular');
  drawing.recordDisplayDrafts.splice(0, drawing.recordDisplayDrafts.length);
  const formBefore = JSON.stringify(drawing.form);
  const dialogs = [];
  const canceled = await importSession(await input(legacy), { confirmLoadRepairs: async (dialog) => { dialogs.push(dialog); return false; } });
  assert.equal(canceled.status, 'canceled');
  assert.equal(JSON.stringify(drawing.form), formBefore);
  assert.deepEqual(dialogs.map(({ items }) => items), [
    ['Settings: 3 saved entries could not be read; they are left out.']
  ]);
  assert.deepEqual(dialogs.map(({ details }) => details), [['recordDisplayDrafts (3)']]);
  const loaded = await importSession(await input(legacy), { confirmLoadRepairs: async () => true });
  assert.equal(loaded.status, 'legacy', JSON.stringify(loaded.error));
  assert.deepEqual(loaded.repairs.map(({ code, path }) => [code, path]), [['setting-entries-dropped', 'recordDisplayDrafts']]);
  assert.deepEqual([...drawing.recordDisplayDrafts], []);
  assert.equal(drawing.form.legend, 'left');
});

test('the dialog words each code once, in area order, at most 12 lines (12.3)', () => {
  assert.equal(describeLoadRepairs([]), null);
  const tables = [1, 2, 3, 4, 5, 6, 7].map((line) => loadRepair({ code: 'table-row-dropped', path: 'label-whitelist', effect: 'dropped', line }));
  const dialog = describeLoadRepairs([
    loadRepair({ code: 'table-row-joined', path: 'specific-colors', effect: 'changed', line: 3 }),
    ...tables,
    loadRepair({ code: 'feature-edit-unmatched', path: 'features', effect: 'dropped', count: 2 }),
    loadRepair({ code: 'legend-color-dropped', path: 'editorState.legend.entries', effect: 'dropped', label: 'X' }),
    loadRepair({ code: 'legend-color-dropped', path: 'editorState.legend.deletedEntries', effect: 'dropped', label: 'W' }),
    loadRepair({ code: 'legend-color-dropped', path: 'modes.linear.editorState.legend.entries', effect: 'dropped', label: 'X' })
  ]);
  assert.deepEqual(dialog.items, [
    'Legend: entries "X" and "W" (deleted) had a color the app does not accept and were dropped.',
    '2 feature edits from an older Session could not be matched to a feature of its saved diagram and were dropped.',
    'Specific colors: line 3 had extra cells, joined into the last column with one space.',
    'Label whitelist: lines 1, 2, 3, 4, 5, and 2 more lacked a required column and were dropped.'
  ]);
  // OV-3761: the dialog may break a line inside each listed path, once per path.
  assert.deepEqual(dialog.breakPaths, ['specific-colors', 'label-whitelist', 'features', 'editorState.legend.entries',
    'editorState.legend.deletedEntries', 'modes.linear.editorState.legend.entries']);
  // D-43 (OV-300): each Legend entry dropped for its color is named once, a
  // row outside the shown list is marked, and the names are capped; a caption
  // is free text quoted as other user text is.
  const legend = (path, label) => loadRepair({ code: 'legend-color-dropped', path: `editorState.legend.${path}`, effect: 'dropped', label });
  assert.deepEqual(describeLoadRepairs([
    ...['A', 'B', 'C', 'D'].map((caption) => legend('entries', caption)),
    legend('deletedEntries', 'A'), legend('dormantEntries', 'E'), legend('entries', 'F'), legend('entries', 'G')
  ]).items, ['Legend: entries "A", "B", "C", "D", "A" (deleted), and 3 more had a color the app does not accept and were dropped.']);
  assert.deepEqual(describeLoadRepairs([legend('dormantEntries', 'E')]).items,
    ['Legend: entry "E" (not drawn) had a color the app does not accept and was dropped.']);
  assert.deepEqual(describeLoadRepairs([legend('entries', "5' UTR")]).items,
    ['Legend: entry "5\' UTR" had a color the app does not accept and was dropped.']);
  const many = describeLoadRepairs(['default-colors', 'specific-colors', 'label-whitelist', 'qualifier-priority',
    'feature-visibility', 'label-overrides'].flatMap((path) => ['table-row-joined', 'table-row-dropped', 'table-row-invalid']
    .map((code) => loadRepair({ code, path, effect: 'dropped', line: 1 }))));
  assert.equal(many.items.length, 12);
  assert.equal(many.items[11], 'and 7 more');
  // OV-4501: the places are under a closed Details, one line per record, at most 12 lines with the same more-line.
  assert.deepEqual(many.details.slice(0, 4), ['default-colors:1', 'default-colors:1', 'default-colors:1', 'specific-colors:1']);
  assert.equal(many.details.length, 12);
  assert.equal(many.details[11], 'and 7 more');
  assert.deepEqual(dialog.details, ['specific-colors:3', ...[1, 2, 3, 4, 5, 6, 7].map((line) => `label-whitelist:${line}`), 'features (2)',
    'editorState.legend.entries ("X")', 'editorState.legend.deletedEntries ("W")', 'modes.linear.editorState.legend.entries ("X")']);
  const long = loadRepair({ code: 'legend-color-dropped', path: `p${'.x'.repeat(150)}`, effect: 'dropped', label: 'c'.repeat(80), stored: 's'.repeat(80) });
  assert.equal(long.path.length, 200);
  assert.equal(long.label.length, 60);
  assert.equal(long.stored.length, 60);
});

// OV-2783: a shown Legend entry is quoted by its own key, as its (deleted) and
// (not drawn) siblings are, so a locale writes its own quotes.
test('OV-2783: a Legend entry dropped for its color is quoted in the UI language', async () => {
  const legend = (path, label) => loadRepair({ code: 'legend-color-dropped', path: `editorState.legend.${path}`, effect: 'dropped', label });
  try {
    await setUiLocale('ja', async () => ({ default: { '"{label}"': '「{label}」', '"{label}" (deleted)': '「{label}」（削除済み）' } }));
    assert.deepEqual(describeLoadRepairs([legend('entries', 'A'), legend('deletedEntries', 'B')]).items,
      ['Legend: entries 「A」、「B」（削除済み） had a color the app does not accept and were dropped.']);
  } finally {
    await setUiLocale('en');
  }
});

// G1: the lossy Load texts have one owner. No other module words a repair.
test('no module outside utils/load-repairs.js words what Load could not restore (G1)', () => {
  const root = new URL('../../gbdraw/web/js/', import.meta.url);
  const modules = (dir) => readdirSync(new URL(dir, root), { withFileTypes: true }).flatMap((entry) => (entry.isDirectory()
    ? modules(`${dir}${entry.name}/`) : entry.name.endsWith('.js') ? [`${dir}${entry.name}`] : []));
  const texts = [
    'could not be matched to a feature of its saved diagram',
    'Feature visibility edits from an older Session',
    'could not be renamed to the hash of a feature',
    'had a color the app does not accept',
    'joined into the last column',
    'lacked a required column',
    'had a color the table does not accept',
    'cannot be fully restored'
  ];
  // The generated translation catalogs repeat the English as their keys; they word nothing.
  const owners = modules('').filter((path) => !path.startsWith('utils/i18n-catalogs/'))
    .filter((path) => texts.some((text) => readFileSync(new URL(path, root), 'utf8').includes(text)));
  assert.deepEqual(owners, ['utils/load-repairs.js']);
});

/** Load `session`, answering [Load]; returns the result and the dialogs' items and Details lines. */
const loadAnswering = async (session) => {
  const dialogs = [];
  const details = [];
  const loaded = await importSession(await input(session), {
    confirmLoadRepairs: async (dialog) => { dialogs.push(dialog.items); details.push(dialog.details); return true; }
  });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  return { loaded, items: dialogs.flat(), details: details.flat() };
};
const codes = (loaded) => loaded.repairs.map(({ code }) => code);

// PLAN 12.7 (4), inventory B13 (#1051): a Session 27-44 Legend edit that a
// later edit of the same row overwrites is listed; in a Session 46 the figure
// showed the later edit, so it is dropped without a row (Q1).
test('a Legend edit a later edit of its row overwrites is listed for a Session 27-44 and not for a Session 46', async () => {
  const older = fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz');
  older.editorState.legend = {
    entries: [{ caption: 'X', originalCaption: 'K', color: '#aaaaaa' }], colorOverrides: { X: '#111111', K: '#222222' }
  };
  const { loaded, items, details } = await loadAnswering(older);
  assert.deepEqual(items, ['Legend: the color edit stored under "X" sets the row "K",'
    + ' which a later edit also sets; the later edit is used and this one was dropped.']);
  assert.deepEqual(details, ['editorState.legend.colorOverrides ("X")']);
  assert.deepEqual(modeDrawing(state, 'linear').legendColorOverrides, { K: '#222222' });
  assert.deepEqual(codes(loaded), ['legend-edit-overwritten']);

  const session46 = fixture('legend-renamed-rows.v46.gbdraw-session.json.gz');
  // `GC skew (+)` is the caption of the row `GC content`: both edits set it.
  session46.modes.circular.editorState.legend.colorOverrides['GC content'] = '#222222';
  const quiet = await importSession(await input(session46), { confirmLoadRepairs: async () => assert.fail('no row (Q1)') });
  assert.equal(quiet.status, 'ok', JSON.stringify(quiet.error));
  assert.deepEqual(codes(quiet), ['legend-edit-overwritten-session46']);
});

// Inventory B39 (D-47): a Session 46-50 Legend edit the move of the rule rows
// to the rules' ids cannot place, since the id already holds an edit (here a
// second caption of one selector, one row now), is dropped and listed.
test('a Legend edit the rule row re-key cannot move is listed (B39)', async () => {
  const session = fixture('rule-captions-with-color-id.v46.gbdraw-session.json.gz');
  const slice = session.modes.circular;
  slice.config.rules.push({ feat: 'CDS', qual: 'gene', val: '^COX1$', color: '#123456', cap: 'Dup' });
  const kept = slice.editorState.legend.strokeOverrides['Complex IV [#ffe700]'];
  slice.editorState.legend.strokeOverrides.Dup = { strokeColor: '#123456', strokeWidth: 1 };
  const { loaded, items, details } = await loadAnswering(session);
  assert.deepEqual(items, ['Legend: the stroke edit stored under "Dup"'
    + ' moves to the row "Complex IV", which has an edit of its own;'
    + ' that edit is used and this one was dropped.']);
  assert.deepEqual(details, ['modes.circular.editorState.legend.strokeOverrides ("Dup")']);
  assert.deepEqual(codes(loaded), ['legend-edit-rekey-dropped']);
  // Load writes the drawn stroke color `gray` as its hex.
  assert.deepEqual(modeDrawing(state, 'circular').legendStrokeOverrides['rule:["CDS","gene","^COX1$"]'],
    { ...kept, originalStrokeColor: '#808080' });
});

// OV-4381: a Session 46 caption of two fills (`Complex IV [#ffe700]` and
// `Complex IV [#1f77b4]`) is two rows; the move to the rules' ids names both
// `Complex IV`, and the Session 46 entry check, which keeps one entry per
// caption, keeps an entry the move placed by its row id: both stay, no row.
// The name is the rules' caption, its one carrier (D-106): each entry is named
// by its row id, and the figure shown after Load draws both rows, each in its
// own rule's fill and stroke, as the Session saved it.
test('a Session 46 caption of two fills keeps both Legend entries after the rule row move, with no row (OV-4381)', async () => {
  const { loaded } = await withTreeSerializer(() => loadAnswering(fixture('rule-captions-with-color-id.v46.gbdraw-session.json.gz')));
  assert.deepEqual(codes(loaded).filter((code) => code === 'legend-entry-duplicate'), []);
  const drawing = modeDrawing(state, 'circular');
  const [cox1, cox2] = ['rule:["CDS","gene","^COX1$"]', 'rule:["CDS","gene","^COX2$"]'];
  assert.deepEqual(drawing.manualSpecificRules.filter(({ cap }) => cap === 'Complex IV').map(({ val, color }) => [val, color]),
    [['^COX1$', '#ffe700'], ['^COX2$', '#1f77b4']], 'both rules keep the caption');
  assert.deepEqual(drawing.legendEntries.value.filter(({ originalCaption }) => originalCaption === cox1 || originalCaption === cox2)
    .map(({ originalCaption, caption }) => [originalCaption, caption]), [[cox1, cox1], [cox2, cox2]], 'one entry per rule row');
  const drawn = await displayedLegendRows(state, drawing);
  assert.deepEqual(drawn.shown.filter(([key]) => key === cox1 || key === cox2),
    [[cox1, 'Complex IV (1)', '#ffe700', '#d62728', '2'], [cox2, 'Complex IV (2)', '#1f77b4', 'gray', '2.0']]);
  assert.deepEqual(drawn.shown, drawn.stored, 'the live preview keeps the figure the Session saved');
});

// D-106 addendum 4 (1): a Session 46 rename of a rule row loads as its rule's caption, the name's one carrier, and the
// figure shown after Load draws it, though the saved Result was written with the rule's old caption: the live compile
// names a rule row by its rule's caption where Python wrote another name, until a Generate draws the caption. The other
// rows keep the names Python drew, the two rows of "Complex IV" their numbering.
test('a Session 46 rename of a rule row is drawn after Load as its rule\'s caption (D-106)', async () => {
  const session = fixture('rule-captions-with-color-id.v46.gbdraw-session.json.gz');
  session.modes.circular.editorState.legend.entries.find(({ originalCaption }) => originalCaption === 'Complex I').caption = 'Respiratory chain I';
  const { loaded } = await withTreeSerializer(() => loadAnswering(session));
  assert.deepEqual(codes(loaded), []);
  const drawing = modeDrawing(state, 'circular');
  assert.deepEqual(drawing.manualSpecificRules.map(({ val, cap }) => [val, cap]),
    [['^COX1$', 'Complex IV'], ['^COX2$', 'Complex IV'], ['^ND1$', 'Respiratory chain I']], 'the rename is the rule\'s caption');
  const nd1 = 'rule:["CDS","gene","^ND1$"]';
  const drawn = await displayedLegendRows(state, drawing);
  assert.deepEqual(drawn.stored.find(([key]) => key === nd1)?.[1], 'Complex I', 'the saved Result was written with the old caption');
  assert.deepEqual(drawn.shown, drawn.stored.map((row) => (row[0] === nd1 ? [row[0], 'Respiratory chain I', ...row.slice(2)] : row)));
});

// OV-4560: a rule saved as "GC content [#a1a1a1]", named like a track row in that row's fill. Python drew the rule's
// row in the block stroke and the GC content row without a line (D-13). Load keys the rule rows over Python's rows of
// each saved Result, read from its SVG with the line each swatch has, so the read caption keys the same rule row and
// the rename saved under its key stays on it. Rows read from the stored inventory and colors alone have no line: the
// GC content row then looked like the rule's own row, and the rename moved to it.
test('a Load keeps a saved rule row named like a track row on the row Python drew for the rule (OV-4560)', async () => {
  const ruleRow = 'GC content [#a1a1a1]';
  // The fixture's rule "Complex I" (#2ca02c), renamed and recolored as such a rule, in the request and the Result.
  const session = JSON.parse(JSON.stringify(fixture('rule-captions-with-color-id.v46.gbdraw-session.json.gz'))
    .split('"Complex I"').join(JSON.stringify(ruleRow)).split('#2ca02c').join('#a1a1a1'));
  const [result] = session.results;
  const drawn = result.content.replace('data-legend-key="Complex I"', `data-legend-key="${ruleRow}"`)
    .replace('>Complex I</text>', `>${ruleRow}</text>`);
  assert.notEqual(drawn, result.content, 'the Result draws the rule row');
  result.content = drawn;
  assert.match(drawn, /data-legend-key="GC content"><path [^>]*stroke="none"/, 'the GC content row has no line');
  session.editorState.legend.originalColors[ruleRow] = '#a1a1a1';
  const entry = session.modes.circular.editorState.legend.entries.find(({ originalCaption }) => originalCaption === ruleRow);
  entry.caption = 'Respiratory chain I';
  const { loaded, items } = await withTreeSerializer(() => loadAnswering(session));
  assert.deepEqual([items, codes(loaded)], [[], []]);
  // Load moves the rule row to its rule's id (OV-4762) and the name saved under it is the rule's caption (D-106): the
  // rule's row keeps the rename, listed under its key; the GC content row keeps its own name.
  const drawing = modeDrawing(state, 'circular');
  const ruleId = 'rule:["CDS","gene","^ND1$"]';
  assert.deepEqual(drawing.manualSpecificRules.filter(({ color }) => color === '#a1a1a1').map(({ val, cap }) => [val, cap]),
    [['^ND1$', 'Respiratory chain I']]);
  assert.deepEqual(drawing.legendEntries.value
    .filter(({ originalCaption }) => originalCaption.startsWith('GC content') || originalCaption === ruleId)
    .map(({ originalCaption, caption }) => [originalCaption, caption]),
  [[ruleId, ruleId], ['GC content', 'GC content']]);
  // The figure after Load shows the rename on the rule's row, drawn in the block stroke, and the GC content row,
  // without a line, keeps its own name.
  const { shown } = await displayedLegendRows(state, drawing);
  assert.deepEqual(shown.filter(([key]) => key === ruleId || key === 'GC content').map(([key, name, , stroke]) => [key, name, stroke !== 'none']),
    [[ruleId, 'Respiratory chain I', true], ['GC content', 'GC content', false]]);
});

// OV-719 (inventory B48): a Session 46 keeps the first Legend entry of a
// caption, a Session 47 the first of a row key; the entry dropped is listed.
test('a Legend entry that repeats an earlier one is dropped and listed, by caption up to Session 46 and by row key since 47 (OV-719)', async () => {
  const session46 = fixture('legend-renamed-rows.v46.gbdraw-session.json.gz');
  session46.modes.circular.editorState.legend.entries.push(
    { caption: 'tRNA', originalCaption: 'tRNA 2', color: '#111111' },
    { caption: 'Q', originalCaption: 'CDS', color: '#222222' }
  );
  const read46 = await loadAnswering(session46);
  assert.deepEqual(read46.items, ['Legend: entry "tRNA" repeats an earlier entry of its list and was dropped.']);
  assert.deepEqual(modeDrawing(state, 'circular').legendEntries.value.map(({ caption }) => caption).filter((caption) => ['tRNA', 'Q'].includes(caption)),
    ['tRNA', 'Q']);

  const session47 = fixture('legend-renamed-rows.v46.gbdraw-session.json.gz');
  session47.version = 47;
  session47.modes.circular.editorState.legend.entries.push(
    { caption: 'tRNA', originalCaption: 'tRNA 2', color: '#111111' },
    { caption: 'Q', originalCaption: 'CDS', color: '#222222' }
  );
  const read47 = await loadAnswering(session47);
  assert.deepEqual(read47.items, ['Legend: entry "Q" repeats an earlier entry of its list and was dropped.']);
  assert.deepEqual(modeDrawing(state, 'circular').legendEntries.value.filter(({ caption }) => caption === 'tRNA').length, 2);
});

// OV-758 (A10, E-OD08): the track stacks' readers list what they replace
// before the dialog. A slot value Load refused is dropped and its default
// used; a stack with a slot that is no object, or one the slot check still
// refuses then, is read as the default stack, with its axis index (a place
// in the stack) unset. An axis index the stack clamps keeps today's value.
// A schema version Load does not know reads the slots as the current schema.
test('a track slot value Load cannot use is listed; a slot that cannot be read resets its stack (OV-758, A10)', async () => {
  const v46 = () => fixture('legend-renamed-rows.v46.gbdraw-session.json.gz');
  let session = v46();
  session.modes.circular.config.adv.circular_track_slots_axis_index = 9;
  let read = await loadAnswering(session);
  assert.deepEqual(read.items, ['Custom Track Slots: the saved value "9" cannot be used; 4 is used instead.']);
  assert.deepEqual(read.details, ['modes.circular.config.adv.circular_track_slots_axis_index = "9"']);
  assert.equal(modeDrawing(state, 'circular').adv.circular_track_slots_axis_index, 4);

  session = v46();
  const slots = session.modes.circular.config.adv.circular_track_slots;
  Object.assign(slots[1], { width: 'wide', z: 'top' });
  slots[2].side = 'zigzag';
  slots[3].params = 5;
  session.modes.linear.config.adv.linear_track_slots[0].height = -7.5;
  read = await loadAnswering(session);
  assert.deepEqual(read.items, ['Custom Track Slots: 5 saved values cannot be used; the defaults are used instead.']);
  assert.deepEqual(read.details, [
    'modes.circular.config.adv.circular_track_slots[1].width = "wide"',
    'modes.circular.config.adv.circular_track_slots[1].z = "top"',
    'modes.circular.config.adv.circular_track_slots[2].side = "zigzag"',
    'modes.circular.config.adv.circular_track_slots[3].params = "5"',
    'modes.linear.config.adv.linear_track_slots[0].height = "-7.5"'
  ]);
  const circularSlots = modeDrawing(state, 'circular').adv.circular_track_slots;
  assert.deepEqual([circularSlots[1].width, circularSlots[1].z, circularSlots[3].params], [null, 0, {}]);
  assert.ok([undefined, null, ''].includes(modeDrawing(state, 'linear').adv.linear_track_slots[0].height));

  session = v46();
  session.modes.circular.config.adv.circular_track_slots[1] = 5;
  session.modes.circular.config.adv.circular_track_slots_axis_index = 2;
  read = await loadAnswering(session);
  assert.deepEqual(read.items, ['Custom Track Slots: 2 saved values cannot be used; the defaults are used instead.']);
  assert.deepEqual(read.details, [
    'modes.circular.config.adv.circular_track_slots_axis_index = "2"',
    'modes.circular.config.adv.circular_track_slots'
  ]);
  const ids = (stack) => stack.map(({ id }) => id);
  assert.deepEqual(ids(modeDrawing(state, 'circular').adv.circular_track_slots), ids(createDefaultCircularTrackSlots()));

  for (const stack of ['x', [{ id: 'x', renderer: 'zzz' }]]) {
    session = fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz');
    session.config.adv.linear_track_slots = stack;
    read = await loadAnswering(session);
    assert.deepEqual(read.items, ['Custom Track Slots: 1 saved value cannot be used; the default is used instead.'], JSON.stringify(stack));
    assert.deepEqual(read.details, ['config.adv.linear_track_slots'], JSON.stringify(stack));
    assert.deepEqual(ids(modeDrawing(state, 'linear').adv.linear_track_slots), ids(createDefaultLinearTrackSlots()));
  }

  session = fixture('HmmtDNA_basic_circular.v44-schema8.gbdraw-session.json.gz');
  session.config.adv.circular_track_slots_schema_version = 1;
  const quiet = await importSession(await input(session), { confirmLoadRepairs: async ({ items }) => assert.fail(items.join('\n')) });
  assert.equal(quiet.status, 'ok', JSON.stringify(quiet.error));
});

// TB8, TB9 (E-OD08): the editor state's readers list the Legend entries,
// color and stroke edits, orders and original stroke they drop. An edit with
// no value edits nothing, and `showStroke` is view state: no row.
test('a Legend entry, color or stroke edit, order or original stroke Load cannot read is listed (TB8, TB9)', async () => {
  const session = fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz');
  session.editorState = {
    ...session.editorState,
    legend: {
      entries: [{ caption: '', color: '#123456' }, 5, { caption: 'A', color: '#111111', showStroke: true }],
      colorOverrides: { X: 'notacolor', Y: '' },
      strokeOverrides: { Y: { strokeColor: 'bad', strokeWidth: -1 }, Z: { strokeColor: '#00aa00', strokeWidth: 'w' }, E: {} },
      originalOrder: [5, '', 'A', false]
    },
    featureStrokes: { overrides: { f1: { strokeColor: 'bad' } } },
    originalSvgStroke: { color: 'bad', width: -2 }
  };
  const { items, details } = await loadAnswering(session);
  assert.deepEqual(items, [
    'Legend: the saved value "w" cannot be used; the default is used instead.',
    'Other saved values: 2 saved values cannot be used; the defaults are used instead.',
    'Legend: 4 saved entries could not be read; they are left out.',
    'Other saved values: 1 saved entry could not be read; it is left out.',
    'Legend: entry "X" had a color the app does not accept and was dropped.'
  ]);
  assert.deepEqual(details, [
    'editorState.legend.strokeOverrides.Z.strokeWidth = "w"',
    'editorState.legend.strokeOverrides',
    'editorState.legend.colorOverrides ("X")',
    'editorState.legend.entries (2)',
    'editorState.legend.originalOrder',
    'editorState.featureStrokes.overrides',
    'editorState.originalSvgStroke.color = "bad"',
    'editorState.originalSvgStroke.width = "-2"'
  ]);
  assert.deepEqual(modeDrawing(state, 'linear').legendStrokeOverrides, { Z: { strokeColor: '#00aa00' } });
});

// OV-4495: the stroke controls offer None, which v0.14.5 and later save as the
// stroke color `none` of a feature's or a Legend row's stroke edit (with the
// popup's width in v0.14.5). Load reads it as that choice: it lists nothing
// and the stroke stays off.
test('a stroke color None saved for features and a Legend row loads as None and lists nothing (OV-4495)', async () => {
  const session = fixture('HmmtDNA-wrap-5kb.v50-web0145.gbdraw-session.json.gz');
  const { editorState } = session.modes.linear;
  const saved = {
    'linear-seq-a\u0000f1': { strokeColor: 'none', strokeWidth: 0.5, originalStrokeColor: '#808080', originalStrokeWidth: 0.5 },
    'linear-seq-a\u0000f2': { strokeColor: 'None', originalStrokeColor: null, originalStrokeWidth: 0 }
  };
  editorState.featureStrokes.overrides = saved;
  editorState.legend.strokeOverrides = { CDS: { strokeColor: 'none', originalStrokeColor: '#808080', originalStrokeWidth: 0.5 } };
  const { items } = await loadAnswering(session);
  assert.deepEqual(items, []);
  const linear = modeDrawing(state, 'linear');
  assert.deepEqual(linear.featureStrokeOverrides, {
    ...saved, 'linear-seq-a\u0000f2': { ...saved['linear-seq-a\u0000f2'], strokeColor: 'none' }
  });
  assert.deepEqual(linear.legendStrokeOverrides, editorState.legend.strokeOverrides);
});

// Inventory B50: an older Session whose feature information cannot be
// restored (here: no embedded GenBank input) lists it; the Features card
// still says so after the Load.
test('an older Session whose feature information cannot be restored lists it (B50)', async () => {
  const session = fixture('hash-color-rule-linear-rc.v30.gbdraw-session.json.gz');
  session.features.extractedFeatures = [];
  Object.keys(session.files).forEach((key) => { session.files[key] = null; });
  const dialogs = [];
  const loaded = await importSession(await input(session), {
    transformLegacyResultSvg, confirmLoadRepairs: async ({ items }) => { dialogs.push(items); return true; }
  });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.deepEqual(dialogs, [['Features: the feature information of the saved diagram could not be restored from this file;'
    + ' the SVG preview stays, and the next Generate restores it.']]);
  assert.match(errorText(state.featureEditorStatus.value.error), /does not include embedded GenBank inputs/);
  // The Editor header's title words the status's parts where it shows (index.html), so a UI language change
  // rewords it; the status, which History and the artifact slot keep, holds data only (OV-3676).
  const title = editorHeaderTitle();
  assert.equal(title(), errorText(state.featureEditorStatus.value.error));
  const { default: ja } = await import('../../gbdraw/web/js/utils/i18n-catalogs/ja.js');
  await setUiLocale('ja', async () => ({ default: ja }));
  try {
    assert.equal(title(), ja['Feature metadata could not be recovered because the session does not include embedded GenBank inputs. Generate the diagram again or save a session with embedded inputs.']);
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }

  // OV-1764: the failure is the shown drawing's. The other drawing, with a Result, shows its own
  // count; switching back shows the failure again (the status switches with the artifact slot).
  assert.equal(state.featureEditorStatusText.value, 'Feature editor unavailable');
  const { createHistorySnapshotService } = await import('../../gbdraw/web/js/services/history-snapshot.js');
  const { createInputFileStore } = await import('../../gbdraw/web/js/services/history-files.js');
  const { createArtifactSlot } = await import('../../gbdraw/web/js/services/artifact-slot.js');
  const slots = createHistorySnapshotService({ state, registerFile: createInputFileStore().registerFile, currentResults: () => state.results.value });
  const failedSlot = slots.captureArtifactSlot();
  const circular = modeDrawing(state, 'circular');
  const rows = [{ svg_id: 'f1' }, { svg_id: 'f2' }, { svg_id: 'f3' }];
  slots.installArtifactSlot(createArtifactSlot({
    drawing: circular, values: { results: [{ name: 'c.svg', content: '<svg/>' }], extractedFeatures: rows }
  }), { drawing: circular });
  assert.equal(state.featureEditorStatusText.value, '3 features ready', 'the Circular drawing has its own Result');
  slots.installArtifactSlot(failedSlot, { drawing: modeDrawing(state, 'linear') });
  assert.equal(state.featureEditorStatusText.value, 'Feature editor unavailable');
  assert.match(errorText(state.featureEditorStatus.value.error), /does not include embedded GenBank inputs/);
});

// The Editor header's title as index.html binds it.
const editorHeaderTitle = () => {
  const title = templateBinding(/<span[^>]*:title="([^"]+)">\{\{ featureEditorStatusText \}\}<\/span>/);
  return () => title({ featureEditorStatus: state.featureEditorStatus.value,
    featureEditorStatusText: state.featureEditorStatusText.value, errorText });
};

// OV-1766: every Load writes the shown drawing's feature-editor status; a Load
// whose shown drawing has no features does not keep an earlier Load's failure.
test('a Load without features does not keep the previous Load\'s "Feature editor unavailable" (OV-1766)', async () => {
  const failed = fixture('hash-color-rule-linear-rc.v30.gbdraw-session.json.gz');
  failed.features.extractedFeatures = [];
  Object.keys(failed.files).forEach((key) => { failed.files[key] = null; });
  const confirmLoadRepairs = async () => true;
  assert.equal((await importSession(await input(failed), { transformLegacyResultSvg, confirmLoadRepairs })).status, 'ok');
  assert.equal(state.featureEditorStatusText.value, 'Feature editor unavailable');
  const next = await importSession(await input(fixture('file-card-imports-circular.v48.gbdraw-session.json.gz')), {
    transformLegacyResultSvg, confirmLoadRepairs
  });
  assert.equal(next.status, 'ok', JSON.stringify(next.error));
  assert.equal(state.extractedFeatures.value.length, 0);
  assert.deepEqual({ ...state.featureEditorStatus.value }, { status: 'idle', error: null });
  assert.equal(state.featureEditorStatusText.value, 'No features ready');
});

// OV-890: a Depth binding sits one list deeper (`c_depth[record][slot]`); one
// that names a resource the Session does not hold is dropped with the row the
// other bindings get, its slot left empty. With no resources at all the file
// still loads with that row: its settings and Results are restored (R2-m5).
test('a Depth binding that names no resource is dropped with its row (OV-890)', async () => {
  const depthId = 'depth-tracks-1-source-record-1';
  const session = fixture('two-mode-project.v44.gbdraw-session.json.gz');
  assert.deepEqual(session.webFiles.bindings.c_depth.map((row) => row.map((binding) => binding?.resourceId)), [[depthId]]);
  delete session.resources[depthId];
  const read = readSessionDocument(session);
  assert.ok(read.repairs.some(({ code, path }) => code === 'file-entry-dropped' && path === 'webFiles.bindings.c_depth[0][0]'),
    JSON.stringify(read.repairs));
  assert.deepEqual(read.value.webFiles.bindings.c_depth, [[null]]);
  const { loaded } = await loadAnswering(session);
  assert.ok(loaded.repairs.some(({ path }) => path === 'webFiles.bindings.c_depth[0][0]'), JSON.stringify(loaded.repairs));
  for (const resources of [null, [], undefined]) {
    const bare = fixture('two-mode-project.v44.gbdraw-session.json.gz');
    if (resources === undefined) delete bare.resources;
    else bare.resources = resources;
    const repairs = readSessionDocument(bare).repairs;
    assert.ok(repairs.some(({ path }) => path === 'webFiles.bindings.c_depth[0][0]'), JSON.stringify(repairs));
    const result = await importSession(await input(bare), { confirmLoadRepairs: async () => true });
    assert.equal(result.status, 'ok', JSON.stringify(result.error));
    assert.ok(result.repairs.some(({ path }) => path === 'webFiles.bindings.c_depth[0][0]'), JSON.stringify(result.repairs));
  }
});

// OV-891 (E-OD24): a null definition lock reads as an omission, the
// historical OFF: the drawing holds false, and no row is listed (E-OD06).
test('a null definition lock loads as OFF with no row (OV-891)', async () => {
  const session = fixture('legend-renamed-rows.v46.gbdraw-session.json.gz');
  assert.equal(session.modes.linear.config.form.keep_definition_left_aligned, true);
  session.modes.linear.config.form.keep_definition_left_aligned = null;
  const loaded = await importSession(await input(session), { confirmLoadRepairs: async () => assert.fail('no row (E-OD06)') });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.equal(modeDrawing(state, 'linear').form.keep_definition_left_aligned, false);
});

// Inventory B51 (Q2): a Session older than 27 stays refused, and the error
// says it is from an older gbdraw. A file that is no gbdraw Session is not
// called an old one.
test('a Session older than 27 is refused as an old version (B51)', async () => {
  for (const version of [8, 13, 26]) {
    const refused = await importSession(await input({ format: 'gbdraw-session', version }), {
      confirmLoadRepairs: async () => assert.fail('no dialog for a refusal')
    });
    assert.equal(refused.status, 'error');
    assert.deepEqual([refused.error.code, refused.error.context.reason], ['INPUT_INVALID', 'SESSION_TOO_OLD']);
    assert.match(refused.error.summary, /gbdraw 0\.11\.0 or older/);
  }
  const other = await importSession(await input({ format: 'other', version: 26 }), { confirmLoadRepairs: async () => true });
  assert.equal(other.status, 'error');
  assert.notEqual(other.error.context.reason, 'SESSION_TOO_OLD');
});

// Gallery publication never loads through the dialog and admits Sessions 46-51 only; a Session 39 with a row
// Load would repair is refused with the way to convert it.
test('Gallery publication refuses a Session 39 with a table row Load would repair', () => {
  const out = join(makeTempDirSync('gbdraw-publish-'), 'session.json');
  const run = spawnSync(process.execPath, [
    new URL('../../tools/publish_gallery_session.mjs', import.meta.url).pathname, 'prepare',
    new URL('../fixtures/sessions/whitelist-tab-keyword.v39.gbdraw-session.json.gz', import.meta.url).pathname, out
  ], { encoding: 'utf8' });
  assert.equal(run.status, 1);
  assert.match(run.stderr, /Gallery publication supports Sessions 46-51; Load a Session 27-44 in the app/);
});

// B37, B43: the settings' readers of `applyConfigData` lose an out-of-set
// value; Load lists it before it applies the draft. Case and outer spaces,
// aliases, and a sort are no row.
test('a stored setting its reader cannot restore is listed before the Load (B37, B43)', async () => {
  const session = fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz');
  Object.assign(session.config.adv, {
    label_rendering: 'sideways', circular_label_placement: ' Radial ', multi_record_min_radius_ratio: 5,
    multi_record_positions: [{ selector: '#2', row: 2 }, { selector: '#1', row: 1 }, { selector: '#2', row: 3 }]
  });
  session.config.losat = { ...session.config.losat, totalThreadBudget: 'auto', executionMode: 'turbo' };
  const dialogs = [];
  const details = [];
  const loaded = await importSession(await input(session), { confirmLoadRepairs: async (dialog) => { dialogs.push(dialog.items); details.push(dialog.details); return true; } });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.deepEqual(dialogs, [[
    'Label Rendering: the saved value "sideways" cannot be used; auto is used instead.',
    'Min Radius Ratio: the saved value "5" cannot be used; 0.55 is used instead.',
    'LOSAT execution: the saved value "turbo" cannot be used; auto is used instead.',
    'Record Order: 1 saved entry could not be read; it is left out.'
  ]]);
  assert.deepEqual(details, [[
    'config.adv.label_rendering = "sideways"',
    'config.adv.multi_record_min_radius_ratio = "5"',
    'config.adv.multi_record_positions',
    'config.losat.executionMode = "turbo"'
  ]]);
  assert.equal(modeDrawing(state, 'linear').adv.label_rendering, 'auto');
  // The circular settings are the Circular drawing's (the split, plan 4.2).
  const { adv } = modeDrawing(state, 'circular');
  assert.equal(adv.circular_label_placement, 'radial');
  assert.equal(adv.multi_record_min_radius_ratio, 0.55);
  assert.deepEqual(adv.multi_record_positions, [{ selector: '#1', row: 1 }, { selector: '#2', row: 2 }]);
  assert.equal(state.losatExecution.executionMode, 'auto');
  assert.equal(state.losatExecution.totalThreadBudget, 'safe');
});

// OV-765: a Session 27-44 keeps one draft that both drawings read, so a value
// both read is one place in the file: one record and one row. A Session 46
// keeps a draft per drawing: the same value in each is two places, two rows.
test('a value both drawings of a Session 27-44 read is one row; a Session 46 lists each drawing\'s place (OV-765)', async () => {
  const rowsOf = ({ repairs }) => repairs.map(({ code, path, stored, used }) => `${code} ${path} ${stored} -> ${used}`);
  const load = async (session, name) => {
    const dialogs = [];
    const loaded = await importSession(await input(session), {
      transformLegacyResultSvg, confirmLoadRepairs: async (dialog) => { dialogs.push(dialog); return true; }
    });
    assert.equal(loaded.status, 'ok', `${name}: ${JSON.stringify(loaded.error)}`);
    return { loaded, items: dialogs.flatMap(({ items }) => items), details: dialogs.flatMap(({ details }) => details) };
  };
  const lossy = (config) => {
    config.adv = { ...config.adv, label_rendering: 'sideways', feature_shapes: { gene: 'bogus' } };
  };
  for (const name of ['BGC0000708-BGC0000713.v30.gbdraw-session.json.gz', 'lambda_basic_linear.v44-schema8.gbdraw-session.json.gz',
    'HmmtDNA_basic_circular.v44-schema8.gbdraw-session.json.gz']) {
    const session = fixture(name);
    lossy(session.config);
    const { loaded, items, details } = await load(session, name);
    // The text '0.5' reads as its number (no row).
    assert.deepEqual(rowsOf(loaded), [
      'setting-replaced config.adv.label_rendering sideways -> auto',
      'setting-replaced config.adv.feature_shapes.gene bogus -> undefined'
    ], name);
    assert.deepEqual(items, [
      'Label Rendering: the saved value "sideways" cannot be used; auto is used instead.',
      'Feature rendering: the saved value "bogus" cannot be used; the default is used instead.'
    ], name);
    assert.deepEqual(details, ['config.adv.label_rendering = "sideways"', 'config.adv.feature_shapes.gene = "bogus"'], name);
  }
  const session46 = fixture('legend-renamed-rows.v46.gbdraw-session.json.gz');
  const MODES = ['circular', 'linear'];
  MODES.forEach((mode) => lossy(session46.modes[mode].config));
  // A Linear-only setting makes the Linear part a drawing the move keeps; an
  // unused part would take nothing of the file (D-15-120).
  const linearConfig = session46.modes.linear.config;
  linearConfig.form = { ...linearConfig.form, linear_track_layout: 'above' };
  const { loaded, items, details } = await load(session46, 'Session 46');
  assert.deepEqual(rowsOf(loaded), MODES.flatMap((mode) => [
    `setting-replaced modes.${mode}.config.adv.label_rendering sideways -> auto`,
    `setting-replaced modes.${mode}.config.adv.feature_shapes.gene bogus -> undefined`
  ]));
  // The two drawings' values of one kind are one counted list line; Details keeps each drawing's place (OV-765).
  assert.deepEqual(items, [
    'Label Rendering: 2 saved values cannot be used; auto is used instead.',
    'Feature rendering: 2 saved values cannot be used; the defaults are used instead.'
  ]);
  assert.deepEqual(details, MODES.flatMap((mode) => [
    `modes.${mode}.config.adv.label_rendering = "sideways"`, `modes.${mode}.config.adv.feature_shapes.gene = "bogus"`
  ]));
});

// A Session 27-33 drew its repeat regions as rectangles whatever its shape
// map held, so a shape map that is no object reads as the repeat-region
// shape with no row, as the Python twin reads it. A configuration file loads
// over the drawing: there the map is not used, and its row says the drawing
// keeps its shapes.
test('a Session 27-33 shape map that is no object reads as the repeat-region shape; a configuration file lists it', async () => {
  const session = fixture('BGC0000708-BGC0000713.v30.gbdraw-session.json.gz');
  const features = Array.isArray(session.config.adv?.features) ? session.config.adv.features : [];
  session.config.adv = { ...session.config.adv, features: [...new Set([...features, 'repeat_region'])], feature_shapes: ['arrow'] };
  const loaded = await importSession(await input(session), { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.deepEqual(loaded.repairs.filter(({ path }) => path.includes('feature_shapes')), []);
  assert.equal(modeDrawing(state, state.mode.value).adv.feature_shapes.repeat_region, 'rectangle');
  const drawing = modeDrawing(state, state.mode.value);
  const shapes = JSON.stringify(drawing.adv.feature_shapes);
  const asked = [];
  const askedDetails = [];
  const fromFile = await importSession(await input({ adv: { feature_shapes: ['arrow'] } }), {
    confirmLoadRepairs: async (dialog) => { asked.push(...dialog.items); askedDetails.push(...dialog.details); return true; }
  });
  assert.equal(fromFile.status, 'legacy', JSON.stringify(fromFile.error));
  assert.deepEqual(asked, ['Feature rendering: the saved value "[\"arrow\"]" cannot be used; the current value stays.']);
  assert.deepEqual(askedDetails, ['adv.feature_shapes = "[\"arrow\"]"']);
  assert.equal(JSON.stringify(modeDrawing(state, state.mode.value).adv.feature_shapes), shapes);
});

// BA-OD89: a row of a list names the leaf with that leaf's values; free text
// (a label, an ID) is named by its place only; a row names the value used,
// and a valid value from another source is no row. BA-OD91 (rule 2): a
// value read as another kind is listed unless it reads as its own text.
test('a row names the leaf and the value used, never free text, and a value another source replaces is no row (BA-OD89, BA-OD91)', async () => {
  const session = fixture('legend-renamed-rows.v46.gbdraw-session.json.gz');
  session.modes.circular.config.adv.depth_tracks = [{ label: 'patient_0042_tumor.depth.tsv', height: -1 }];
  session.modes.circular.config.adv.multi_record_row_gap_ratio = true;
  session.modes.linear.config.annotationSets = [{ id: 'a', annotations: [
    { id: 'r', target: { kind: 'coordinateSpan', start: 1, end: 10 } }, { id: 'r', target: { kind: 'coordinateSpan', start: 2, end: 9 } }
  ] }];
  session.modes.linear.config.linearRecordLayout = { enabled: 'true', recordGap: 24, rows: [
    { uid: 'a', row: 1 }, { uid: 'b', row: 3, canonicalRow: 4, canonicalColumn: 1 }, { uid: 'c', row: 2, canonicalRow: '2', canonicalColumn: 1 }
  ] };
  session.ui = { ...session.ui, generatedCircularPlotTitlePosition: 5, circularPlotTitlePosition: 'top' };
  const { items, details } = await loadAnswering(session);
  assert.deepEqual(items, [
    'Row Gap Ratio: the saved value "true" cannot be used; 0.05 is used instead.',
    'Depth track settings: the saved value "-1" cannot be used; the default is used instead.',
    'Settings: 2 saved values cannot be used; the defaults are used instead.',
    'Settings: 1 saved value cannot be used; it is changed.'
  ]);
  assert.deepEqual(details, [
    'modes.circular.config.adv.multi_record_row_gap_ratio = "true"',
    'modes.circular.config.adv.depth_tracks[0].height = "-1"',
    'modes.linear.config.linearRecordLayout.rows[1].canonicalRow = "4"',
    'modes.linear.config.linearRecordLayout.rows[1].canonicalColumn = "1"',
    'modes.linear.config.annotationSets[0].annotations[1].id'
  ]);
  assert.equal(state.generatedCircularPlotTitlePosition.value, 'top');
  assert.equal(modeDrawing(state, 'linear').linearRecordLayoutEnabled.value, true);
  // A list given as another kind is one row of its own.
  const other = fixture('legend-renamed-rows.v46.gbdraw-session.json.gz');
  other.modes.linear.config.linearRecordLayout = { enabled: true, recordGap: 24, rows: { 0: { uid: 'a', row: 1 } } };
  const listed = await loadAnswering(other);
  assert.deepEqual(listed.items, ['Settings: the saved value "{"0":{"uid":"a","row":1}}" cannot be used; the default is used instead.']);
  assert.deepEqual(listed.details, ['modes.linear.config.linearRecordLayout.rows = "{"0":{"uid":"a","row":1}}"']);
});

// B36, B43: the app settings of `ui` are listed. B44: a pending palette that
// Instant Preview drops had no effect on the figure: no row (BA-OD88).
test('a Session 46 app setting Load cannot restore is listed; a pending palette Instant Preview drops is not (B36, B43, B44)', async () => {
  const session = fixture('legend-renamed-rows.v46.gbdraw-session.json.gz');
  session.ui = {
    ...session.ui, featurePanelTab: 'banana', paletteInstantPreviewEnabled: true,
    losatExecution: { ...session.ui?.losatExecution, threadsPerJob: '-2' }, richFeaturePopup: 'no'
  };
  session.modes.linear.ui = { ...session.modes.linear.ui, pendingPaletteName: 'Pastel', linearTypographyLinked: 'yes' };
  const dialogs = [];
  const details = [];
  const loaded = await importSession(await input(session), {
    confirmLoadRepairs: async (dialog) => { dialogs.push(dialog.items); details.push(dialog.details); return true; }
  });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  // A setting stored outside `config` is named as the page names it; the Feature panel's tab is no setting (D-22).
  assert.deepEqual(dialogs, [[
    'Link Scale and Ruler Label Font Sizes: the saved value "yes" cannot be used; false is used instead.',
    'Other saved values: the saved value "banana" cannot be used; colors is used instead.',
    'LOSAT threads per run: the saved value "-2" cannot be used; auto is used instead.',
    'Rich Feature Popup: the saved value "no" cannot be used; true is used instead.'
  ]]);
  assert.deepEqual(details, [['modes.linear.ui.linearTypographyLinked = "yes"', 'ui.featurePanelTab = "banana"',
    'ui.losatExecution.threadsPerJob = "-2"', 'ui.richFeaturePopup = "no"']]);
  assert.deepEqual(loaded.repairs.filter(({ code }) => code === 'pending-palette-dropped').map(({ path }) => path),
    ['modes.linear.ui.pendingPaletteName']);
  assert.equal(state.featurePanelTab.value, 'colors');
  assert.equal(state.losatExecution.threadsPerJob, 'auto');
  assert.equal(modeDrawing(state, 'linear').pendingPaletteName.value, '');
});

test('a legacy configuration lists a setting its reader cannot restore (B48)', async () => {
  const loaded = await importSession(await input({ form: { legend: 'left' }, adv: { gc_content_mode: 'ratio' } }), {
    confirmLoadRepairs: async () => true
  });
  assert.equal(loaded.status, 'legacy', JSON.stringify(loaded.error));
  assert.deepEqual(loaded.repairs.map(({ code, path, stored, used }) => [code, path, stored, used]), [
    ['setting-replaced', 'adv.gc_content_mode', 'ratio', 'deviation']
  ]);
});

// BA-OD96: the configuration fields Load refuses (a retired field
// name, a value no current option names) are refused before the dialog, for
// a Session slice and for a legacy configuration that is lossy otherwise, and
// nothing changes. One case is a Session 39's configuration as a legacy file
// (its track stacks are current, so its retired names are not renamed).
const READ_CONFIG_FIELDS = [
  { adv: { linear_show_accession: true } }, { adv: { depth_tick_interval: 5 } },
  { adv: { depth_tracks: [{ label: 'D', tick_interval: 5 }] } }, { losat: { blastp: { collinearMaxGeneGap: 2 } } },
  { form: { linear_track_layout: 'sideways' } }, { adv: { label_placement: 'inside' } }, { adv: { multi_record_size_mode: 'huge' } },
  // A default feature type's shape the merge installs (text or null) that names no shape.
  { adv: { feature_shapes: { CDS: 'bogus' } } }, { adv: { feature_shapes: { CDS: null } } },
  { adv: { arrow_head_length_ratio: -1 } }, { adv: { arrow_shaft_width_ratio: 2 } },
  // The stored Linear label visibilities the merge copies (text or null).
  { adv: { linear_accession_visibility: 'bogus' } }, { adv: { linear_accession_visibility: null } }
];
// A Session 46 with `fields` in its Circular drawing's settings.
const sessionWith = ({ form = {}, adv = {}, losat }) => {
  const session = fixture('legend-renamed-rows.v46.gbdraw-session.json.gz');
  const { config } = session.modes.circular;
  Object.assign(config.form, form);
  Object.assign(config.adv, adv);
  if (losat) config.losat = { ...config.losat, blastp: { ...config.losat?.blastp, ...losat.blastp } };
  return session;
};
// A configuration file with current track stacks, which no older
// reading renames or checks first (a Session 46 drawing's settings), made
// lossy by an unknown GC content mode.
const currentLegacyWith = ({ form = {}, adv = {}, losat }) => {
  const config = structuredClone(fixture('legend-renamed-rows.v46.gbdraw-session.json.gz').modes.circular.config);
  delete config.unmanagedConfigOverrides;
  Object.assign(config.form, form);
  Object.assign(config.adv, { gc_content_mode: 'ratio' }, adv);
  if (losat) config.losat = { ...config.losat, blastp: { ...config.losat?.blastp, ...losat.blastp } };
  return config;
};
// The same as a minimal configuration file, which older readings migrate first.
const legacyWith = (fields) => ({ ...fields, adv: { gc_content_mode: 'ratio', ...fields.adv } });
// E1a (OV-757, A17c-A17g): a configuration field Load refused (BA-OD96) is
// read in every file: a retired name as its current name, an older option
// value as its current name, and a value of no choice as the default with a
// row. A Session 46 lists only what its drawing draws (A17b'); the
// configuration files list their unknown GC content mode too.
test('a configuration field Load refused is read with its row before the dialog (E1a)', async () => {
  const legacyOfV39 = fixture('BGC0000708-BGC0000713.v39.gbdraw-session.json.gz').config;
  delete legacyOfV39.unmanagedConfigOverrides;
  // Lossy otherwise: an unknown GC content mode is a dialog row.
  legacyOfV39.adv.gc_content_mode = 'ratio';
  const files = [['r3 legacy v39', legacyOfV39],
    ...READ_CONFIG_FIELDS.flatMap((fields) => [
      [`legacy ${JSON.stringify(fields)}`, legacyWith(fields)],
      [`current legacy ${JSON.stringify(fields)}`, currentLegacyWith(fields)],
      [`session ${JSON.stringify(fields)}`, sessionWith(fields)]
    ])];
  const outcomes = [];
  for (const [name, file] of files) {
    const asked = [];
    const loaded = await importSession(await input(file), { confirmLoadRepairs: async ({ items }) => { asked.push(items); return true; } });
    outcomes.push([name, loaded.status, asked.flat().length]);
    if (loaded.status === 'ok' || loaded.status === 'legacy') await savedSession(name);
  }
  // The Circular drawing of a Session 46 draws these; a retired name reads as its current name.
  const circularRows = [{ adv: { multi_record_size_mode: 'huge' } }, { adv: { feature_shapes: { CDS: 'bogus' } } },
    { adv: { arrow_head_length_ratio: -1 } }, { adv: { arrow_shaft_width_ratio: 2 } }].map((fields) => `session ${JSON.stringify(fields)}`);
  assert.deepEqual(outcomes, files.map(([name]) => (name.startsWith('session ')
    ? [name, 'ok', circularRows.includes(name) ? 1 : 0]
    // The shown (Circular) drawing reads a configuration file; it draws no Linear setting.
    : [name, 'legacy', /multi_record_size_mode|"CDS":"bogus"|arrow/.test(name) ? 2 : 1])));
});

// BA-OD100: Load refuses no file the Web loaded before the dialog existed. These files
// loaded on origin/dev 28c8277f (fix4 probe: one process per file, the value
// in a minimal and a current configuration file and in a Session 46); the
// merge did not use the value or the feature type's shape was not read.
const LOADED_BEFORE = [
  ...[{ CDS: 5 }, { CDS: true }, { gene: 'bogus' }, { gene: 5 }, { gene: null }, { gene: { a: 1 } }, { '': 'arrow' }, { ' ': 'bogus' }]
    .flatMap((feature_shapes) => {
      const fields = { adv: { feature_shapes } };
      return [[`legacy ${JSON.stringify(fields)}`, legacyWith(fields)], [`current legacy ${JSON.stringify(fields)}`, currentLegacyWith(fields)],
        [`session ${JSON.stringify(fields)}`, sessionWith(fields)]];
    }),
  // A Linear label visibility of another kind in a configuration file with current track stacks.
  ...[{ linear_accession_visibility: 5 }, { linear_accession_visibility: true }, { linear_accession_visibility: {} },
    { linear_length_visibility: 0 }, { linear_length_visibility: false }]
    .map((adv) => [`current legacy ${JSON.stringify(adv)}`, currentLegacyWith({ adv })])
];
test('no file the Web loaded before the dialog existed is refused (BA-OD100)', async () => {
  const outcomes = [];
  for (const [name, file] of LOADED_BEFORE) {
    const loaded = await importSession(await input(file), { confirmLoadRepairs: async () => true });
    outcomes.push([name, loaded.status === 'ok' || loaded.status === 'legacy' ? 'loaded' : loaded.error?.message ?? loaded.status]);
    if (loaded.status === 'ok' || loaded.status === 'legacy') await savedSession(name);
  }
  assert.deepEqual(outcomes, LOADED_BEFORE.map(([name]) => [name, 'loaded']));
});

// BA-OD100: in a configuration file, a default feature type's shape that is
// no text and a Linear label visibility that is no text are not used (the
// drawing keeps its value, `kept`, named in the row), and the shape of a feature type
// the defaults lack that names no shape is dropped. The apply reads them with
// the readers the dialog lists them by.
test('a configuration file with a shape or Linear visibility that is no text, or an unknown shape of a new feature type, loads with its rows (BA-OD100)', async () => {
  // A Linear Session first: Save of a Session 49 needs the shown Linear drawing to hold a sequence.
  await loadAnswering(fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz'));
  const shownMode = state.mode.value;
  installShownDrawing('linear');
  try {
    const drawing = modeDrawing(state, 'linear');
    const before = { CDS: drawing.adv.feature_shapes.CDS, accession: drawing.adv.linear_accession_visibility,
      length: drawing.adv.linear_length_visibility };
    const file = currentLegacyWith({ adv: {} });
    Object.assign(file.adv, {
      feature_shapes: { ...file.adv.feature_shapes, CDS: 5, gene: 'bogus', misc_feature: ' Rectangle ' },
      linear_accession_visibility: true, linear_length_visibility: 0
    });
    const loaded = await importSession(await input(file), { confirmLoadRepairs: async () => true });
    assert.equal(loaded.status, 'legacy', JSON.stringify(loaded.error));
    assert.deepEqual(loaded.repairs.filter(({ path }) => /feature_shapes|visibility/.test(path))
      .map(({ code, path, effect, stored, used }) => [code, path, effect, stored, used]), [
      ['setting-replaced', 'adv.feature_shapes.CDS', 'kept', '5', before.CDS],
      ['setting-replaced', 'adv.linear_accession_visibility', 'kept', 'true', before.accession],
      ['setting-replaced', 'adv.linear_length_visibility', 'kept', '0', before.length],
      ['setting-replaced', 'adv.feature_shapes.gene', 'dropped', 'bogus', undefined]
    ]);
    // The Load commits a new drawing state (D-15-112): read the shown one.
    const loadedDrawing = modeDrawing(state, 'linear');
    assert.deepEqual([loadedDrawing.adv.feature_shapes.CDS, Object.hasOwn(loadedDrawing.adv.feature_shapes, 'gene'),
      loadedDrawing.adv.feature_shapes.misc_feature, loadedDrawing.adv.linear_accession_visibility,
      loadedDrawing.adv.linear_length_visibility], [before.CDS, false, 'rectangle', before.accession, before.length]);
    await savedSession('BA-OD100');
  } finally {
    installShownDrawing(shownMode);
  }
});

// OV-3134: a configuration file's Linear alignment plan and record
// translations are read with the request's own rules for them; one the
// request would refuse is dropped and listed, so no record reorder or Generate
// meets a value that is not a plan. A readable plan of other records loads as
// it is (Generate's Review repairs a plan that no longer fits the records).
test('a configuration file drops and lists a Linear alignment plan or record translations the request cannot read (OV-3134)', async () => {
  const { SIMILARITY_ALIGNMENT_PLAN_SCHEMA } = await import('../../gbdraw/web/js/contracts/schema.generated.js');
  const anchor = { recordKey: 'r1', biologicalFeatureId: 'bf1', sourceFeatureIndex: 0, stableFeatureSvgId: null };
  const plan = {
    schema: SIMILARITY_ALIGNMENT_PLAN_SCHEMA, groupId: 'OG1', reference: anchor,
    records: [
      { recordKey: 'r1', status: 'reference', rationale: 'reference', anchor },
      { recordKey: 'r2', status: 'skipped', rationale: 'skipped_by_user', anchor: null }
    ]
  };
  const translations = [{ recordKey: 'r1', x: 0, y: 0 }, { recordKey: 'r2', x: 12.5, y: 0 }];
  const shownMode = state.mode.value;
  installShownDrawing('linear');
  try {
    const loadLayout = async (linearRecordLayout) => importSession(await input({ form: { legend: 'left' }, linearRecordLayout }), {
      confirmLoadRepairs: async () => true
    });
    const readable = await loadLayout({ similarityAlignment: plan, recordTranslations: translations });
    assert.equal(readable.status, 'legacy', JSON.stringify(readable.error));
    assert.deepEqual(readable.repairs.filter(({ path }) => path.startsWith('linearRecordLayout')), []);
    assert.deepEqual(state.similarityAlignmentPlan.value, plan);
    assert.deepEqual(state.linearRecordTranslations.value, translations);

    const unreadable = await loadLayout({ similarityAlignment: { foo: 1 }, recordTranslations: [translations[0], 5] });
    assert.equal(unreadable.status, 'legacy', JSON.stringify(unreadable.error));
    assert.deepEqual(unreadable.repairs.map(({ code, path }) => [code, path]), [
      ['setting-replaced', 'linearRecordLayout.similarityAlignment'],
      ['setting-replaced', 'linearRecordLayout.recordTranslations']
    ]);
    assert.equal(state.similarityAlignmentPlan.value, null);
    assert.deepEqual(state.linearRecordTranslations.value, []);

    // A plan whose decisions break the request's rules (a reference with no anchor) is no plan either.
    const broken = await loadLayout({
      similarityAlignment: { ...plan, records: [{ ...plan.records[0], anchor: null }, plan.records[1]] },
      recordTranslations: [translations[0], translations[0]]
    });
    assert.deepEqual(broken.repairs.map(({ code, path }) => [code, path]), [
      ['setting-replaced', 'linearRecordLayout.similarityAlignment'],
      ['setting-replaced', 'linearRecordLayout.recordTranslations']
    ]);
    assert.equal(state.similarityAlignmentPlan.value, null);
    assert.deepEqual(state.linearRecordTranslations.value, []);
  } finally {
    installShownDrawing(shownMode);
  }
});

// BA-OD99 (b): in a configuration file, a color rule or a whitelist
// entry that is no object is dropped and listed before the dialog, and the
// apply reads the lists with the same readers, so nothing is refused after
// [Load]. A Session drops and lists it too.
test('a configuration file or a Session drops and lists a rule or whitelist entry that is no object', async () => {
  const rule = { feat: 'CDS', qual: 'product', val: 'kinase', color: 'red', cap: 'Kinase' };
  const file = { form: { plot_title: 'Rules' }, rules: [null, rule, 5], whitelist: [null, { feat: 'CDS', qual: 'gene', key: 'dnaA' }] };
  let committed = false;
  const asked = [];
  const askedDetails = [];
  const loaded = await importSession(await input(file), {
    confirmLoadRepairs: async (dialog) => { asked.push(dialog.items); askedDetails.push(dialog.details); return true; },
    rollbackState: spyOnPort(() => { committed = true; })
  });
  assert.equal(loaded.status, 'legacy', JSON.stringify(loaded.error));
  assert.ok(committed);
  assert.deepEqual(asked, [['Settings: 3 saved entries could not be read; they are left out.']]);
  assert.deepEqual(askedDetails, [['rules (2)', 'whitelist']]);
  const drawing = modeDrawing(state, state.mode.value);
  assert.deepEqual(JSON.parse(JSON.stringify(drawing.manualSpecificRules)), [{ ...rule, color: '#FF0000' }]);
  assert.deepEqual(JSON.parse(JSON.stringify(drawing.manualWhitelist)), [{ feat: 'CDS', qual: 'gene', key: 'dnaA' }]);
  for (const list of ['rules', 'whitelist']) {
    const session = fixture('legend-renamed-rows.v46.gbdraw-session.json.gz');
    session.modes.circular.config[list] = [null];
    const dialogs = [];
    const details = [];
    const read = await importSession(await input(session), {
      confirmLoadRepairs: async (dialog) => { dialogs.push(dialog.items); details.push(dialog.details); return true; }
    });
    assert.deepEqual([read.status, dialogs, details], ['ok', [['Settings: 1 saved entry could not be read; it is left out.']], [[`modes.circular.config.${list}`]]], list);
  }
});

// A configuration file is installed over the drawing: a settings group or a
// list it cannot use is not used, and the drawing keeps its current value, so
// its row says so, never "its default is used". A Session resets the drawing
// first, so there the default is used, and its row says that.
test('a configuration file group or list Load does not use keeps the drawing\'s value, and its row says so', async () => {
  const first = { form: { plot_title: 'Mine', legend: 'left' },
    adv: { label_font_size: 21, arrow_shaft_width_ratio: 0.5, arrow_head_length_ratio: 0.3 },
    losat: { blastp: { collinearInferOrthogroups: true, collinearMinAnchors: 4,
      hitLimitsByMode: { pairwise: { candidateLimit: 7, orthogroupMemberMaxHits: 3 } } } },
    circularConservation: { subject_gencode: 11, ring_width: 12 },
    rules: [{ feat: 'CDS', qual: 'product', val: 'x', color: '#ff0000', cap: 'Mine' }], whitelist: [{ feat: 'CDS', qual: 'gene', key: 'abc' }] };
  /** The values of the first file a kept group or list holds. */
  const held = (drawing) => JSON.stringify([
    drawing.form.plot_title, drawing.adv.label_font_size,
    drawing.losat.blastp.collinearInferOrthogroups, drawing.losat.blastp.collinearMinAnchors, drawing.losat.blastp.hitLimitsByMode.pairwise,
    drawing.circularConservation.subject_gencode, drawing.circularConservation.ring_width,
    drawing.manualSpecificRules.length, drawing.manualWhitelist.length
  ]);
  const firstHeld = JSON.stringify(['Mine', 21, true, 4, { candidateLimit: 7, orthogroupMemberMaxHits: 3 }, 11, 12, 1, 1]);
  // The arrow ratios: an `adv` that is not used keeps the drawing's; a file
  // whose `adv` does not hold them gives their defaults, the arrow an older file was drawn with.
  const ratios = (drawing) => [drawing.adv.arrow_shaft_width_ratio, drawing.adv.arrow_head_length_ratio];
  const ratiosAfter = (file) => (file.adv === undefined || (typeof file.adv === 'object' && !Array.isArray(file.adv)) ? [1, null] : [0.5, 0.3]);
  const kept = 'the current value stays.';
  const cases = [
    [{ form: 5 }, `Settings: the saved value "5" cannot be used; ${kept}`, 'form = "5"'],
    [{ adv: 'x' }, `Settings: the saved value "x" cannot be used; ${kept}`, 'adv = "x"'],
    [{ adv: 5 }, `Settings: the saved value "5" cannot be used; ${kept}`, 'adv = "5"'],
    [{ adv: [] }, `Settings: the saved value "[]" cannot be used; ${kept}`, 'adv = "[]"'],
    [{ losat: 5 }, `Settings: the saved value "5" cannot be used; ${kept}`, 'losat = "5"'],
    [{ losat: 'x' }, `Settings: the saved value "x" cannot be used; ${kept}`, 'losat = "x"'],
    [{ losat: { blastp: 5 } }, `Comparison Settings: the saved value "5" cannot be used; ${kept}`, 'losat.blastp = "5"', 'linear'],
    [{ losat: { blastp: [] } }, `Comparison Settings: the saved value "[]" cannot be used; ${kept}`, 'losat.blastp = "[]"', 'linear'],
    [{ losat: { blastp: { collinearInferOrthogroups: true, hitLimitsByMode: 5 } } }, `Comparison Settings: the saved value "5" cannot be used; ${kept}`,
      'losat.blastp.hitLimitsByMode = "5"', 'linear'],
    [{ circularConservation: 5 }, `Settings: the saved value "5" cannot be used; ${kept}`, 'circularConservation = "5"'],
    [{ rules: 'x' }, `Settings: the saved value "x" cannot be used; ${kept}`, 'rules = "x"'],
    [{ whitelist: 5 }, `Settings: the saved value "5" cannot be used; ${kept}`, 'whitelist = "5"'],
    [{ adv: { feature_shapes: 5 } }, `Feature rendering: the saved value "5" cannot be used; ${kept}`, 'adv.feature_shapes = "5"'],
    [{ form: { plot_title: {} } }, `Plot Title: 1 saved value cannot be used; ${kept}`, 'form.plot_title']
  ];
  const outcomes = [];
  // `losat.blastp` is a Linear setting and `circularConservation` a Circular one: each row is its mode's.
  const shownMode = state.mode.value;
  for (const [file, , , mode = 'circular'] of cases) {
    addPairDrawings();
    installShownDrawing(mode);
    assert.equal((await importSession(await input(first), { confirmLoadRepairs: async () => true })).status, 'legacy');
    const drawing = modeDrawing(state, state.mode.value);
    assert.deepEqual([held(drawing), ratios(drawing)], [firstHeld, [0.5, 0.3]]);
    const shapes = JSON.stringify(drawing.adv.feature_shapes);
    const asked = [];
    const askedDetails = [];
    const loaded = await importSession(await input(file), {
      confirmLoadRepairs: async (dialog) => { asked.push(...dialog.items); askedDetails.push(...dialog.details); return true; }
    });
    // The Load commits a new drawing state (D-15-112): read the shown one.
    const loadedDrawing = modeDrawing(state, state.mode.value);
    outcomes.push([JSON.stringify(file), loaded.status, asked, askedDetails, loaded.repairs.map(({ effect }) => effect),
      held(loadedDrawing), ratios(loadedDrawing), JSON.stringify(loadedDrawing.adv.feature_shapes) === shapes]);
  }
  installShownDrawing(shownMode);
  assert.deepEqual(outcomes, cases.map(([file, line, detail]) => [JSON.stringify(file), 'legacy', [line], [detail], ['kept'], firstHeld, ratiosAfter(file), true]));
  // A Session's drawing is reset first: the same values are its default.
  for (const [field, value] of [['feature_shapes', 5], ['plot_title', {}]]) {
    const session = fixture('legend-renamed-rows.v46.gbdraw-session.json.gz');
    session.modes.circular.config[field === 'plot_title' ? 'form' : 'adv'][field] = value;
    const loaded = await importSession(await input(session), { confirmLoadRepairs: async () => true });
    assert.deepEqual([loaded.status, loaded.repairs.filter(({ path }) => path.endsWith(field)).map(({ effect }) => effect)],
      ['ok', ['defaulted']], field);
  }
});

// An arrow ratio stored as its text reads as its number: no row, and no
// dialog, in a Session and in a configuration file. A ratio that is no number
// is refused before the dialog.
test('an arrow ratio stored as its text loads as its number with no row', async () => {
  const ratios = { arrow_shaft_width_ratio: '0.5', arrow_head_length_ratio: '0.3' };
  const noDialog = { confirmLoadRepairs: async () => assert.fail('a ratio read as its number asks nothing') };
  const session = fixture('legend-renamed-rows.v46.gbdraw-session.json.gz');
  Object.assign(session.modes.circular.config.adv, ratios);
  const fromSession = await importSession(await input(session), noDialog);
  assert.deepEqual([fromSession.status, fromSession.repairs?.length], ['ok', 0], JSON.stringify(fromSession.error));
  const { adv } = modeDrawing(state, 'circular');
  assert.deepEqual([adv.arrow_shaft_width_ratio, adv.arrow_head_length_ratio], [0.5, 0.3]);
  const fromFile = await importSession(await input({ form: { plot_title: 'Ratios' }, adv: { arrow_shaft_width_ratio: '0.25' } }), noDialog);
  assert.deepEqual([fromFile.status, fromFile.repairs?.length], ['legacy', 0], JSON.stringify(fromFile.error));
  assert.equal(modeDrawing(state, state.mode.value).adv.arrow_shaft_width_ratio, 0.25);
  const snapshot = loadedState();
  const refused = await importSession(await input({ adv: { arrow_shaft_width_ratio: 'x' } }), noDialog);
  assert.deepEqual([refused.status, loadedState() === snapshot], ['error', true]);
});

// OV-824: a value the app's own writer stores loads with no row (BA-D25). A
// number input bound with `.number` stores '' when it is cleared, which reads
// as the value the drawing would have (a blank is the default, R7); the
// comparison filters hold a number or its text (the e-value input is text, and
// `resolveComparisonThresholds` reads both) and load as stored. The cleared
// fields are read from the template's bindings.
const TEMPLATE = readFileSync(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
// Save refuses a cleared Feature overlap tolerance, so no file holds it (OV-826).
// The fixture below is a Session 46: a setting a later Session version added has no place in it.
const NEWER_THAN_46 = new Set(MODE_ROWS.filter((row) => row.since > 46)
  .map((row) => `${row.domain.replace(/^config\./, '')}.${row.path}`));
const CLEARED_NUMBER_FIELDS = [...new Set([...TEMPLATE.matchAll(/<input\b[^>]*>/g)].map(([tag]) => (
  /\btype="number"/.test(tag) ? tag.match(/\bv-model\.number="((?:form|adv|losat\.blastp|circularConservation)\.\w+)"/)?.[1] : undefined
)).filter((at) => at && at !== 'adv.feature_overlap_tolerance_bp' && !NEWER_THAN_46.has(at)))];
const WRITTEN_VALUES = [...new Map([
  ...CLEARED_NUMBER_FIELDS.map((at) => [at, '']),
  ['adv.evalue', 1], ['adv.min_bitscore', '50'], ['adv.identity', '70.5'], ['adv.alignment_length', '']
])];
test('a value the app writes into a setting of another kind loads with no row, in a Session and a configuration file (OV-824)', async () => {
  assert.ok(CLEARED_NUMBER_FIELDS.length >= 30, String(CLEARED_NUMBER_FIELDS.length));
  for (const at of ['adv.gc_content_tick_interval', 'losat.blastp.maxHits', 'circularConservation.subject_gencode']) {
    assert.ok(CLEARED_NUMBER_FIELDS.includes(at), at);
  }
  /** @param {Record<string, any>} config @param {string} at */
  const place = (config, at) => {
    const parts = at.split('.');
    return [parts.slice(0, -1).reduce((container, key) => container[key], config), parts.at(-1)];
  };
  /** Loads `file`; returns its status and the rows the dialog listed. */
  let lastDetails = [];
  const load = async (file) => {
    const items = [];
    lastDetails = [];
    const loaded = await importSession(await input(file), {
      confirmLoadRepairs: async (prompt) => { items.push(...prompt.items); lastDetails.push(...prompt.details); return true; }
    });
    return [loaded.status, items];
  };
  // A blank reads as '' or as unset (null).
  const valuesOf = (mode) => WRITTEN_VALUES.map(([at]) => {
    const [container, key] = place(modeDrawing(state, mode), at);
    return container[key] === null ? '' : container[key];
  });
  // Every value loads as stored, but a cleared number field reads as the
  // field's default (a blank is the default, R7; OV-827), so a written blank
  // that reads as the default counts as blank.
  const expected = () => WRITTEN_VALUES.map(([, value]) => value);
  const { defaultSettingsContainers } = await import('../../gbdraw/web/js/services/config-field-readers.js');
  /** @param {'circular' | 'linear'} mode */
  const defaultsOf = (mode) => WRITTEN_VALUES.map(([at]) => {
    const [container, key] = place(defaultSettingsContainers(mode), at);
    return container[key] === null ? '' : container[key];
  });
  /** @param {unknown[]} values @param {unknown[]} defaults */
  const blanked = (values, defaults) => values.map((value, index) => (
    WRITTEN_VALUES[index][1] === '' && value === defaults[index] ? '' : value));
  const base = fixture('legend-renamed-rows.v46.gbdraw-session.json.gz');
  assert.deepEqual(await load(base), ['ok', []]);
  const before = { circular: defaultsOf('circular'), linear: defaultsOf('linear') };
  const session = structuredClone(base);
  for (const mode of ['circular', 'linear']) {
    for (const [at, value] of WRITTEN_VALUES) {
      const [container, key] = place(session.modes[mode].config, at);
      container[key] = value;
    }
  }
  assert.deepEqual(await load(session), ['ok', []]);
  /** The places whose value differs from the written one. @param {unknown[]} values */
  const differing = (values) => WRITTEN_VALUES.flatMap(([at, value], index) => (values[index] === value ? [] : [`${at}=${JSON.stringify(values[index])}`]));
  for (const mode of ['circular', 'linear']) {
    const values = blanked(valuesOf(mode), before[mode]);
    assert.deepEqual(values, expected(), `${mode}: ${differing(values).join(', ')}`);
  }
  // A configuration file is applied over the shown drawing.
  assert.deepEqual(await load(base), ['ok', []]);
  const shown = state.mode.value;
  const configFile = { form: {}, adv: {}, losat: { blastp: {} }, circularConservation: {} };
  for (const [at, value] of WRITTEN_VALUES) {
    const [container, key] = place(configFile, at);
    container[key] = value;
  }
  assert.deepEqual(await load(configFile), ['legacy', []]);
  assert.deepEqual(blanked(valuesOf(shown), before[shown]), expected());
  // A blank is no value of a check box or a list: it is listed and not used.
  for (const file of [{ form: { suppress_gc: '' }, adv: { gc_content_show_axis: '', depth_tracks: '' } }]) {
    const [status, rows] = await load(file);
    assert.deepEqual([status, rows.length], ['legacy', 3], rows.join('\n'));
  }
  const blankSession = structuredClone(base);
  blankSession.modes.circular.config.form.suppress_gc = '';
  const [blankStatus, blankRows] = await load(blankSession);
  assert.deepEqual([blankStatus, blankRows.length], ['ok', 1], blankRows.join('\n'));
  // A text that is no number is not of a number filter's kind, so its row
  // says the drawing keeps its value; the e-value input holds text, so any text loads.
  const drawing = modeDrawing(state, shown);
  const kept = drawing.adv.min_bitscore;
  const [status, rows] = await load({ adv: { min_bitscore: 'abc', evalue: 'abc' } });
  assert.deepEqual([status, rows], ['legacy', [`Bitscore: the saved value "abc" cannot be used; ${kept} is used instead.`]]);
  assert.deepEqual(lastDetails, ['adv.min_bitscore = "abc"']);
  // Each Load commits a new drawing state (D-15-112): read the shown one.
  assert.deepEqual([modeDrawing(state, shown).adv.min_bitscore, modeDrawing(state, shown).adv.evalue], [kept, 'abc']);
  // A number filter reads text as `resolveComparisonThresholds` does
  // (`DECIMAL_NUMBER_PATTERN`): a hexadecimal text, which Number() reads as 16,
  // is no number of the filter, so it is listed and not used (BA-OD113 N1).
  const [hexStatus, hexRows] = await load({ adv: { min_bitscore: '0x10' } });
  assert.deepEqual([hexStatus, hexRows], ['legacy', [`Bitscore: the saved value "0x10" cannot be used; ${kept} is used instead.`]]);
  assert.deepEqual(lastDetails, ['adv.min_bitscore = "0x10"']);
  assert.equal(modeDrawing(state, shown).adv.min_bitscore, kept);
});

// OV-827 (BA-OD113): a blank over a number reads as the field's default
// (R7), with no row, in a configuration file installed over the shown drawing
// and in a Session; a blank is never 0 for a reader whose default is not 0.
test('a blank over a number reads as the field\'s default with no row, in a configuration file and a Session (OV-827)', async () => {
  await loadAnswering(fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz'));
  // Each Load commits a new drawing state (D-15-112): edit and read the shown one.
  const edited = () => {
    const drawing = modeDrawing(state, state.mode.value);
    Object.assign(drawing.adv, { gc_content_tick_interval: 50, multi_record_column_gap_ratio: 0.3, multi_record_row_gap_ratio: 0.2 });
    Object.assign(drawing.losat.blastp, { collinearMaxConflictsInMergeGap: 4, collinearMaxUnitGap: 3 });
    drawing.linearRecordGap.value = 40;
  };
  const read = (drawing = modeDrawing(state, state.mode.value)) => [drawing.adv.gc_content_tick_interval,
    drawing.adv.multi_record_column_gap_ratio, drawing.adv.multi_record_row_gap_ratio,
    drawing.losat.blastp.collinearMaxConflictsInMergeGap, drawing.losat.blastp.collinearMaxUnitGap, drawing.linearRecordGap.value];
  // '' (a cleared input) reads as the field's default; null is copied as
  // stored and read by the field's reader, whose unset value is its default
  // (the GC tick interval's is null, auto), and 0 only where the default is 0.
  // A blank Linear record gap is Auto, null (OV-828, BA-D30, OV-3572).
  const READS = { '': [20, 0.10, 0.05, 1, 0, null], null: [null, 0.10, 0.05, 1, 0, null] };
  for (const blank of ['', null]) {
    edited();
    const file = {
      adv: { gc_content_tick_interval: blank, multi_record_column_gap_ratio: blank, multi_record_row_gap_ratio: blank },
      losat: { blastp: { collinearMaxConflictsInMergeGap: blank, collinearMaxUnitGap: blank } },
      linearRecordLayout: { recordGap: blank }
    };
    const loaded = await importSession(await input(file), { confirmLoadRepairs: async ({ items }) => assert.fail(items.join('\n')) });
    assert.equal(loaded.status, 'legacy', JSON.stringify(loaded.error));
    assert.deepEqual(read(), READS[String(blank)], `blank ${JSON.stringify(blank)}`);
  }
  // A Session's drawing is reset first: the same owner reads the same defaults.
  const session = fixture('legend-renamed-rows.v46.gbdraw-session.json.gz');
  for (const mode of ['circular', 'linear']) {
    Object.assign(session.modes[mode].config.adv, { gc_content_tick_interval: '', multi_record_column_gap_ratio: '' });
    session.modes[mode].config.losat.blastp.collinearMaxConflictsInMergeGap = '';
  }
  session.modes.linear.config.linearRecordLayout = { ...session.modes.linear.config.linearRecordLayout, recordGap: '' };
  const { items } = await loadAnswering(session);
  assert.deepEqual(items, []);
  for (const mode of ['circular', 'linear']) {
    const { adv, losat } = modeDrawing(state, mode);
    assert.deepEqual([adv.gc_content_tick_interval, adv.multi_record_column_gap_ratio, losat.blastp.collinearMaxConflictsInMergeGap], [20, 0.10, 1], mode);
  }
  assert.equal(modeDrawing(state, 'linear').linearRecordGap.value, null);
});

// OV-3351: a configuration file installs over the shown drawing, so a number
// field the user emptied (null in the draft, `v-blank-null`) takes the file's
// value, with no row, whether its default is Auto (null) or a number.
test('a configuration file applies its numbers over emptied number fields, with no row (OV-3351)', async () => {
  await loadAnswering(fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz'));
  const drawing = () => modeDrawing(state, state.mode.value);
  Object.assign(drawing().adv, { legend_font_size: null, gc_content_tick_interval: null });
  const loaded = await importSession(await input({ adv: { legend_font_size: 21, gc_content_tick_interval: 50 } }),
    { confirmLoadRepairs: async ({ items }) => assert.fail(items.join('\n')) });
  assert.equal(loaded.status, 'legacy', JSON.stringify(loaded.error));
  assert.deepEqual([drawing().adv.legend_font_size, drawing().adv.gc_content_tick_interval], [21, 50]);
});

// OV-823 (BA-OD110): a Session 44 whose GUI-unmanaged font override is now
// the Font setting, with an `adv` that is no object, adopts the font and lists
// the `adv` value it drops, in the words a dropped `adv` has elsewhere; Load
// refuses no file it loaded before.
test('a Session 44 font override adopted into an adv that is no object lists the dropped adv (OV-823)', async () => {
  const session = fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz');
  session.config.adv = 5;
  session.config.unmanagedConfigOverrides = { 'objects.text.font_family': "'Pres Font'" };
  const dialogs = [];
  const details = [];
  const loaded = await importSession(await input(session), {
    confirmLoadRepairs: async (dialog) => { dialogs.push(dialog.items); details.push(dialog.details); return true; },
    confirmSessionFonts: async () => true
  });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.deepEqual(dialogs, [['Settings: the saved value "5" cannot be used; the default is used instead.']]);
  assert.deepEqual(details, [['config.adv = "5"']]);
  // Only the Linear drawing (the request mode's) carries the font: the
  // Contract's migration rule d keeps the other mode's drawing only when a
  // registry row differs from its default, and the font override is no
  // registry row, so the Circular drawing is the default (D-15-144, OV-1994).
  assert.equal(modeDrawing(state, 'linear').adv.font_family, "'Pres Font'");
  // An object `adv` takes the font with no row.
  const kept = fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz');
  kept.config.unmanagedConfigOverrides = { 'objects.text.font_family': "'Pres Font'" };
  const plain = await importSession(await input(kept), {
    confirmLoadRepairs: async ({ items }) => assert.fail(items.join('\n')), confirmSessionFonts: async () => true
  });
  assert.equal(plain.status, 'ok', JSON.stringify(plain.error));
});

// OV-826 (BA-OD112): a cleared Feature overlap tolerance (the number input
// stores '') is its default (R7): Save writes the default, the Session reads
// back with it and no dialog, and the request draws with it.
test('a cleared Feature overlap tolerance saves and reads as its default (OV-826)', async () => {
  for (const [mode, name] of [['linear', 'lambda_basic_linear.v44-schema8.gbdraw-session.json.gz'],
    ['circular', 'legend-renamed-rows.v46.gbdraw-session.json.gz']]) {
    await loadAnswering(fixture(name));
    assert.equal(state.mode.value, mode);
    modeDrawing(state, mode).adv.feature_overlap_tolerance_bp = '';
    const saved = await savedSession(`tolerance-${mode}`);
    assert.equal(savedDrawingView(saved, mode).modes[mode].config.adv.feature_overlap_tolerance_bp, 0, mode);
    const { items } = await loadAnswering(saved);
    assert.deepEqual(items, []);
    assert.equal(modeDrawing(state, mode).adv.feature_overlap_tolerance_bp, 0, mode);
  }
});

// OV-828 (BA-D30), OV-3572: a cleared (or null) Linear record gap is Auto:
// Save writes null and the Session reads back with it and no dialog.
test('a cleared Linear record gap saves and reads as Auto (OV-828, OV-3572)', async () => {
  for (const blank of ['', null]) {
    await loadAnswering(fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz'));
    // A released Session stored the gap it drew (24 by default) and keeps it as set.
    assert.equal(modeDrawing(state, 'linear').linearRecordGap.value, 24);
    modeDrawing(state, 'linear').linearRecordGap.value = blank;
    const saved = await savedSession(`record-gap-${JSON.stringify(blank)}`);
    assert.equal(savedDrawingView(saved, 'linear').modes.linear.config.linearRecordLayout.recordGap, null, JSON.stringify(blank));
    const { items } = await loadAnswering(saved);
    assert.deepEqual(items, []);
    assert.equal(modeDrawing(state, 'linear').linearRecordGap.value, null, JSON.stringify(blank));
  }
});

// The shape of a feature type the user added is a key the default
// shapes lack; Load kept only the default keys and dropped it without a row.
test('a feature shape of a feature type the user added survives Save and Load', async () => {
  const loaded = await importSession(await input(fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz')), {
    confirmLoadRepairs: async () => assert.fail('a file Load restores fully asks nothing')
  });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  const { adv } = modeDrawing(state, 'linear');
  adv.features.push('gene');
  adv.feature_shapes.gene = 'arrow';
  const saved = await savedSession('shapes');
  const again = await importSession(await input(saved), {
    confirmLoadRepairs: async () => assert.fail('a file Load restores fully asks nothing')
  });
  assert.equal(again.status, 'ok', JSON.stringify(again.error));
  assert.equal(modeDrawing(state, 'linear').adv.feature_shapes.gene, 'arrow');
});

// A stored feature label style outside its list (LP-D102) reads as the
// drawing's mode's packaged style, which the generated mode profile gives
// (Linear an underline on a box, Circular neither), and is listed.
test('a stored label style outside its list reads as its mode\'s default and is listed', async () => {
  const { configFieldRepairs, defaultSettingsContainers } = await import('../../gbdraw/web/js/services/config-field-readers.js');
  const { labelStyleForMode } = await import('../../gbdraw/web/js/mode-profiles.js');
  for (const mode of /** @type {const} */ (['circular', 'linear'])) {
    const targets = defaultSettingsContainers(mode);
    const repairs = configFieldRepairs(targets, { adv: { label_line: 'over', label_protection: 'bogus' } }, 'config', { mode });
    const { label_line: line, label_protection: protection } = labelStyleForMode(mode);
    assert.deepEqual([targets.adv.label_line, targets.adv.label_protection], [line, protection], mode);
    const dialog = describeLoadRepairs(repairs);
    assert.deepEqual(dialog?.items, [
      `Label Line: the saved value "over" cannot be used; ${line} is used instead.`,
      `Label Protection: the saved value "bogus" cannot be used; ${protection} is used instead.`
    ], mode);
    assert.deepEqual(dialog?.details, ['config.adv.label_line = "over"', 'config.adv.label_protection = "bogus"'], mode);
  }
});

// A retired protein-search field that holds the value every writer of it
// wrote (from #193 to #256 the Web app wrote the merge gaps 50 and 25 into each
// Session it saved, Sessions 18 to 27, and had no control for them; Session 28's Web writer never wrote
// them) loses no setting: it is not listed (OV-3925), as
// Python's replay of such a Session warns of nothing. Another value is listed,
// and so is any value of a retired field no writer wrote.
test('a retired field that holds the value its writers always wrote is not listed; another value is', async () => {
  const { configFieldRepairs, defaultSettingsContainers } = await import('../../gbdraw/web/js/services/config-field-readers.js');
  // The protein search is a Linear drawing's.
  const listed = (blastp) => configFieldRepairs(defaultSettingsContainers('linear'), { losat: { blastp } }, 'config', { mode: 'linear' })
    .map(({ code, path }) => `${code} ${path}`);
  assert.deepEqual(listed({ collinearBlockMergeGap: 50, collinearSingletonMergeGap: 25 }), []);
  assert.deepEqual(listed({ collinearBlockMergeGap: 40, collinearSingletonMergeGap: 25, orthogroupMaxHits: 3 }), [
    'setting-replaced config.losat.blastp.collinearBlockMergeGap', 'setting-replaced config.losat.blastp.orthogroupMaxHits'
  ]);
});

// A similarity-group name that is no text (an object, a boolean) is
// dropped and counted, not applied as its text; a number is its text. The
// older `priorityRules` is read only when `qualifierPriorityRules` is
// absent, as the apply reads it.
test('a group name that is no text is dropped and listed; priorityRules is read only without qualifierPriorityRules', async () => {
  const { configFieldRepairs, defaultSettingsContainers, readStringMap } = await import('../../gbdraw/web/js/services/config-field-readers.js');
  const dialogOf = (config) => describeLoadRepairs(configFieldRepairs(defaultSettingsContainers('linear'), config, 'config', { mode: 'linear' }));
  const itemsOf = (config) => dialogOf(config)?.items ?? [];
  const detailsOf = (config) => dialogOf(config)?.details ?? [];
  const names = { og1: { x: 1 }, og2: true, og3: 5, og4: 'Kept' };
  assert.deepEqual(readStringMap(names).value, { og3: '5', og4: 'Kept' });
  assert.deepEqual(itemsOf({ webEdits: { orthogroupNameOverrides: names } }),
    ['Settings: 2 saved entries could not be read; they are left out.']);
  assert.deepEqual(detailsOf({ webEdits: { orthogroupNameOverrides: names } }), ['config.webEdits.orthogroupNameOverrides (2)']);
  const unreadable = [{ feat: '', order: 'x' }];
  assert.deepEqual(itemsOf({ qualifierPriorityRules: [{ feat: 'CDS', order: 'gene' }], priorityRules: unreadable }), []);
  assert.deepEqual(itemsOf({ priorityRules: unreadable }),
    ['Settings: 1 saved entry could not be read; it is left out.']);
  assert.deepEqual(detailsOf({ priorityRules: unreadable }), ['config.priorityRules']);
});

// B47: a group name edit of a group the Session does not hold names nothing
// the figure draws; B46: a cache entry Load does not keep is computed again
// by the next comparison. Both are dropped without a row (Q1, BA-OD88).
test('a similarity-group edit of an unknown group and a dropped cache entry are dropped without a row (B46, B47)', async () => {
  const session = fixture('BGC0000708-BGC0000713.v39.gbdraw-session.json.gz');
  session.orthogroupState.orthogroupNameOverrides = { [session.orthogroupState.groups[0].id]: 'Kept', ghost: 'Gone' };
  // One derived entry more than the cache keeps (16): the oldest is dropped.
  const [derived] = session.losatDerivedCache.entries;
  session.losatDerivedCache.entries.push(...Array.from({ length: 16 }, (_, index) => ({ ...derived, key: `${derived.key}-${index}` })));
  const dialogs = [];
  const loaded = await importSession(await input(session), {
    transformLegacyResultSvg,
    confirmLoadRepairs: async (dialog) => {
      dialogs.push(dialog.items.filter((line) => !line.startsWith('Features: the feature information')));
      return true;
    }
  });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.deepEqual(dialogs.flat(), []);
  assert.deepEqual(loaded.repairs.filter(({ code }) => code === 'cache-entry-dropped' || code === 'orthogroup-edit-dropped')
    .map(({ path, count }) => [path, count]),
  [['orthogroupState.orthogroupNameOverrides', 1], ['losatDerivedCache.entries', 1]]);
  assert.deepEqual({ ...modeDrawing(state, 'linear').orthogroupNameOverrides }, { [session.orthogroupState.groups[0].id]: 'Kept' });
});

// B45, BA-OD94: a drawing's Depth series and rows fit the Depth files Load
// restores by the rule the app keeps when a Depth file goes: a series stays,
// a Depth row of a series with no file stays as the user set it, and a
// managed row goes with its file. Only a manual row that names no series of
// its drawing is turned off and listed (its own stack only).
const depthEdits = (session, mode) => {
  const { adv } = session.modes[mode].config;
  adv.depth_tracks = [adv.depth_tracks[0], { ...DEFAULT_SERIES, label: 'Coverage B', color: '#123456' }];
  const row = (id, enabled, params) => ({
    id, renderer: 'depth', enabled, width: '12', radius: null, inner_gap_px: null, outer_gap_px: null, side: null, z: 0, params
  });
  adv.circular_track_slots = [...adv.circular_track_slots, row('my_depth', true, { track_index: 1 }),
    row('lost_on', true, { track_index: 4 }), row('lost_named', false, { track_index: 5 }), row('off_unnamed', false, {})];
  return session;
};
test('a Depth row that names no series of its drawing is listed before the Load; one without a Depth file is not (B45, BA-OD94)', async () => {
  const { loaded, items, details } = await loadAnswering(depthEdits(fixture('legend-renamed-rows.v46.gbdraw-session.json.gz'), 'circular'));
  assert.deepEqual(items, [
    ...['lost_on', 'lost_named'].map((id) => `Track stack: the Depth row "${id}"`
      + ' names a Depth series its drawing does not have; the row is turned off and no longer names that series.')
  ]);
  assert.deepEqual(details, ['lost_on', 'lost_named'].map((id) => `modes.circular.config.adv.circular_track_slots ("${id}")`));
  assert.deepEqual(codes(loaded), ['depth-row-disabled', 'depth-row-disabled']);
  const { adv } = modeDrawing(state, 'circular');
  assert.deepEqual(adv.depth_tracks.map(({ label }) => label), ['Depth', 'Coverage B']);
  assert.deepEqual(adv.circular_track_slots.filter(({ renderer }) => renderer === 'depth')
    .map(({ id, enabled, params }) => [id, enabled, params.track_index ?? null]),
  [['my_depth', true, 1], ['lost_on', false, null], ['lost_named', false, null], ['off_unnamed', false, 0]]);
  // The Linear drawing's Circular stack is not drawn.
  const linear = await loadAnswering(depthEdits(fixture('legend-renamed-rows.v46.gbdraw-session.json.gz'), 'linear'));
  assert.deepEqual(linear.items, []);
  assert.deepEqual(modeDrawing(state, 'linear').adv.depth_tracks.map(({ label }) => label), ['Depth', 'Coverage B']);
});

// BA-OD94: in either mode, Add Depth track
// adds a series without a Depth file, and clearing a Depth file keeps a row
// with geometry on its series (`reconcileManagedDepthSlots`). The Session
// Save writes both, and its Load asks nothing and keeps them as saved.
const DEPTH_ROUND_TRIP = {
  circular: ['legend-renamed-rows.v46.gbdraw-session.json.gz', 'circular_track_slots',
    { id: 'my_depth', renderer: 'depth', enabled: true, width: '12', radius: null, inner_gap_px: null, outer_gap_px: null, side: 'inside', z: 0 }],
  linear: ['lambda_basic_linear.v44-schema8.gbdraw-session.json.gz', 'linear_track_slots',
    { id: 'my_depth', renderer: 'depth', enabled: true, side: 'below', height: '12px', spacing: '', z: 0 }]
};
for (const [mode, [name, stackKey, manualRow]] of Object.entries(DEPTH_ROUND_TRIP)) {
  test(`a ${mode} Session keeps a Depth series without a file and a row whose file was cleared through Save and Load (BA-OD94)`, async () => {
    const { normalizeDepthTrackConfig, padDepthFileSlots, reconcileManagedDepthSlots } = await import('../../gbdraw/web/js/services/depth-track-state.js');
    await loadAnswering(fixture(name));
    assert.equal(state.mode.value, mode);
    const { adv } = modeDrawing(state, mode);
    assert.equal(adv.depth_tracks.length, 1);
    // Add Depth track (Linear pads each record's Depth slots to the new series).
    adv.depth_tracks.push({ ...normalizeDepthTrackConfig(null, 1), label: 'Coverage B', small_tick_interval: 5 });
    if (mode === 'linear') modeDrawing(state, 'linear').linearSeqs.forEach((seq) => { seq.depth = padDepthFileSlots(seq.depth, 2); });
    // The row's series 1 had a file; clearing it keeps the row with geometry.
    const stack = adv[stackKey];
    const { slots } = reconcileManagedDepthSlots({
      slots: [...stack, { ...manualRow, params: { track_index: 1, legend_label: 'Coverage B' } }], previousSourced: [1], sourced: []
    });
    stack.splice(0, stack.length, ...slots);
    const saved = await savedSession(`depth-${mode}`);
    assert.equal(savedDrawingView(saved, mode).modes[mode].config.adv.depth_tracks.length, 2);
    const { loaded, items } = await loadAnswering(saved);
    assert.deepEqual(items, []);
    assert.deepEqual(codes(loaded), []);
    const again = await savedSession(`depth-${mode}-again`);
    assert.deepEqual(savedDrawingView(again, mode).modes[mode].config.adv, savedDrawingView(saved, mode).modes[mode].config.adv);
  });
}

// OV-761 (BA-OD114): a Save of a mode not generated yet builds its request
// from the draft. An enabled Depth row whose series has no source (its file
// was cleared; the validator's `depth_source_missing`) draws nothing, so the
// request leaves it out; the Session's settings keep the row and Load restores
// it. Generate still stops on the row issue (PD-OI-083; pinned by "a Linear
// File clear leaves a manual Depth row whose row issue stops Generate" in
// gui-audit-20260930-options.playwright.spec.js).
const UNSOURCED_DEPTH = {
  linear: ['lambda_basic_linear.v44-schema8.gbdraw-session.json.gz', 'linear_track_slots',
    { id: 'my_depth', renderer: 'depth', enabled: true, side: 'below', height: '12px', spacing: '', z: 0, params: { track_index: 0 } }],
  circular: ['legend-renamed-rows.v46.gbdraw-session.json.gz', 'circular_track_slots',
    { id: 'my_depth', renderer: 'depth', enabled: true, side: 'inside', width: '12', z: 0, params: { track_index: 0 } }]
};
for (const [mode, [name, stackKey, manualRow]] of Object.entries(UNSOURCED_DEPTH)) {
  for (const cleared of [null, [null]]) {
    test(`a ${mode} Save before Generate leaves an enabled Depth row without a source out of the request and keeps it in the settings (OV-761, depth ${JSON.stringify(cleared)})`, async () => {
      const { canonicalRenderArtifactOwner } = await import('../../gbdraw/web/js/services/config.js');
      await loadAnswering(fixture(name));
      assert.equal(state.mode.value, mode);
      const { adv } = modeDrawing(state, mode);
      adv[`${stackKey}_enabled`] = true;
      adv[stackKey].push(structuredClone(manualRow));
      if (mode === 'linear') modeDrawing(state, 'linear').linearSeqs.forEach((seq) => { seq.depth = structuredClone(cleared); });
      else bindDrawingInputFileTree(state.inputFiles, modeDrawing(state, 'circular').slices.inputs, 'c_depth', structuredClone(cleared));
      // No Generate since: no committed request and no Result.
      canonicalRenderArtifactOwner.restore(null);
      state.results.value = [];
      const saved = await savedSession(`unsourced-depth-${mode}`);
      const view = savedDrawingView(saved, mode);
      const tracks = view.renderRequest.diagramOptions.tracks;
      const requested = (mode === 'linear' ? tracks.linearTrackSlots : tracks.circularTrackSlots) ?? [];
      assert.deepEqual(requested.filter(({ renderer }) => renderer === 'depth'), []);
      assert.ok(requested.length > 0);
      const stored = view.modes[mode].config.adv;
      assert.equal(stored[`${stackKey}_enabled`], true);
      assert.deepEqual(stored[stackKey].filter(({ id }) => id === 'my_depth').map(({ enabled }) => enabled), [true]);
      const { items } = await loadAnswering(saved);
      assert.deepEqual(items, []);
      assert.deepEqual(modeDrawing(state, mode).adv[stackKey].filter(({ id }) => id === 'my_depth').map(({ enabled }) => enabled), [true]);
    });
  }
}

// A History restore applies captured settings with the same readers and
// lists nothing (only Load asks): what it installs is unchanged (R11), but a
// blank (null) reads as the reader's default (OV-827), the Linear record
// gap's too (OV-828, BA-D30).
test('a History restore reads a blank as the reader\'s default, other values as before, and asks nothing', async () => {
  const { applyCapturedConfigData } = await import('../../gbdraw/web/js/services/config.js');
  const drawing = modeDrawing(state, 'circular');
  applyCapturedConfigData(drawing, {
    adv: {
      label_rendering: 'sideways', multi_record_column_gap_ratio: null, multi_record_row_gap_ratio: 'x',
      depth_min: 5, depth_max: 2, gc_content_min_percent: 60, gc_content_max_percent: 40, track_axis_gap: 'auto',
      depth_tracks: [{ label: 'D', height: -1 }], depth_normalize: 'x', gc_content_show_axis: 'x', pairwise_match_style: 'Curve',
      multi_record_positions: [{ selector: '#2', row: 2 }, { selector: '#1', row: 1 }, { selector: '#2', row: 3 }]
    },
    losat: {
      executionMode: 'turbo', totalThreadBudget: 'auto',
      blastp: {
        mode: 'x', collinearMaxConflictsInMergeGap: null, orthogroupMaxHits: 3, orthogroupHitPolicy: 'old',
        collinearColorMode: 'identity', collinearAnchorMode: 'Top-N', collinearSearchScope: 'adjacent-pairs'
      }
    },
    circularConservation: { source: 'UPLOAD', series: [null, [1], { color: 'nonsense', losat_gencode: 0 }] },
    linearRecordLayout: {
      enabled: 'yes', recordGap: null,
      rows: [{ uid: '', row: 1 }, { uid: 'a', row: 2 }, { uid: 'b', row: 3, canonicalRow: '3', canonicalColumn: 1 }]
    },
    importedComparisonResolution: { action: 'bogus' },
    losatProgram: 'BLASTP'
  }, { resolveTrackPlacements: false });
  const { adv, losat, circularConservation } = drawing;
  assert.deepEqual([adv.label_rendering, adv.multi_record_column_gap_ratio, adv.multi_record_row_gap_ratio, adv.depth_max,
    adv.gc_content_max_percent, adv.track_axis_gap, adv.depth_normalize, adv.gc_content_show_axis, adv.pairwise_match_style],
  ['auto', 0.10, 0.05, null, 60, null, false, true, 'curve']);
  assert.deepEqual(adv.multi_record_positions, [{ selector: '#1', row: 1 }, { selector: '#2', row: 2 }]);
  assert.deepEqual(adv.depth_tracks.map(({ label, height }) => [label, height]), [['D', null]]);
  assert.deepEqual([losat.blastp.mode, losat.blastp.collinearMaxConflictsInMergeGap, losat.blastp.orthogroupMemberMaxHits,
    Object.hasOwn(losat.blastp, 'orthogroupMaxHits'), Object.hasOwn(losat.blastp, 'orthogroupHitPolicy')], ['orthogroup', 1, null, false, false]);
  assert.deepEqual([losat.blastp.collinearColorMode, losat.blastp.collinearAnchorMode, losat.blastp.collinearSearchScope],
    ['average_identity', 'all', 'adjacent']);
  assert.deepEqual([state.losatExecution.executionMode, state.losatExecution.totalThreadBudget], ['auto', 'safe']);
  assert.deepEqual([circularConservation.source, circularConservation.series.map(({ color, losat_gencode, sourceIndex }) => [color, losat_gencode, sourceIndex])],
    ['upload', [[null, 1, 0]]]);
  assert.deepEqual([drawing.linearRecordLayoutEnabled.value, drawing.linearRecordGap.value, [...drawing.linearRecordRows]],
    [true, null, [{ uid: 'a', row: 2 }, { uid: 'b', row: 3, canonicalRow: 3, canonicalColumn: 1 }]]);
  assert.equal(drawing.importedComparisonIntent.action, null);
  assert.equal(drawing.losatProgram.value, 'blastn');
});

// Request schemas 1 and 2 (PR-D): an invalid Linear comparison height of the
// stored full config is replaced by its default and listed (B17, F1), on the
// direct read of a schema-1 Session and on the Gallery promotion of a schema-2
// one; a flat override name loads as the decoder reads it (OV-799).
test('a schema 1/2 request lists an invalid comparison height of its full config and loads (B17)', async () => {
  for (const name of ['lambda_basic_linear.v31-schema1.gbdraw-session.json.gz', 'BGC0000708-BGC0000713.schema-v2.gbdraw-session.json.gz']) {
    const session = fixture(name);
    session.renderRequest.diagramOptions.config.canvas.linear.comparison_height = 0;
    const dialogs = [];
    const details = [];
    const loaded = await importSession(await input(session), {
      transformLegacyResultSvg, confirmLoadRepairs: async (dialog) => { dialogs.push(dialog.items); details.push(dialog.details); return true; }
    });
    assert.equal(loaded.status, 'ok', `${name}: ${JSON.stringify(loaded.error)}`);
    assert.deepEqual(loaded.repairs.filter(({ code }) => code === 'setting-replaced').map(({ path, effect, stored }) => [path, effect, stored]),
      [['renderRequest.diagramOptions.config.canvas.linear.comparison_height', 'defaulted', '0']], name);
    assert.ok(dialogs.flat().includes('Match height: the saved value "0" cannot be used; the default is used instead.'), name);
    assert.ok(details.flat().includes('renderRequest.diagramOptions.config.canvas.linear.comparison_height = "0"'), name);
    assert.equal(modeDrawing(state, 'linear').adv.comparison_height, 60, name);
  }
});

// A Session 31-39 draft the CLI wrote (no record layout, CLI options) gains no
// Web comparison; a Web draft without a stored layout keeps its adjacent plan
// and its request's alignment, as the old Load read them (OV-2048).
test('a Session 31-39 CLI draft loads with no comparison and a Web draft keeps its plan (OV-2048)', async () => {
  for (const [name, mode, translations, groupId] of [
    ['lambda_basic_linear.v31-schema1.gbdraw-session.json.gz', 'none', 0, null],
    ['BGC0000708-BGC0000713.schema-v2.gbdraw-session.json.gz', 'adjacent', 5, 'og_1']
  ]) {
    const loaded = await importSession(await input(fixture(name)), { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
    assert.equal(loaded.status, 'ok', `${name}: ${JSON.stringify(loaded.error)}`);
    assert.equal(modeDrawing(state, 'linear').linearComparisonPlan.mode, mode, name);
    assert.deepEqual([state.linearRecordTranslations.value.length, state.similarityAlignmentPlan.value?.groupId ?? null],
      [translations, groupId], name);
  }
});

// Each drawing of a Session 27-44 reads the draft without the other mode's
// own rows, as Python's split gives it its slice: a Linear `depth_height`
// fills no Circular Depth series (auto height, as the old Load; OV-2059).
test('a Session 27-44 Linear Depth height draws the Linear series and leaves the Circular one at auto (OV-2059)', async () => {
  for (const name of ['lambda_basic_linear.v31-schema1.gbdraw-session.json.gz', 'BGC0000708-BGC0000713.schema-v2.gbdraw-session.json.gz']) {
    const loaded = await importSession(await input(fixture(name)), { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
    assert.equal(loaded.status, 'ok', `${name}: ${JSON.stringify(loaded.error)}`);
    assert.deepEqual(['linear', 'circular'].map((mode) => modeDrawing(state, mode).adv.depth_tracks[0].height), [10, null], name);
  }
  // The drawings read the stored `depth_tracks: []` differently (Linear 10,
  // Circular auto), so Python receives it as stored and the Linear drawing
  // reads its `depth_height` series again (OV-2059). Its Circular drawing
  // takes no Linear-own row from its Circular request's projection: its Depth
  // series stays at auto and those rows keep their defaults, as the old Load
  // (OV-2049).
  const loaded = await importSession(await input(fixture('HmmtDNA_basic_circular.v32-schema1.gbdraw-session.json.gz')),
    { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.deepEqual(['linear', 'circular'].map((mode) => modeDrawing(state, mode).adv.depth_tracks[0].height), [10, null]);
  const circular = modeDrawing(state, 'circular').adv;
  assert.deepEqual(['depth_height', 'gc_height', 'scale_stroke_width', 'scale_stroke_color', 'ruler_label_color']
    .map((field) => circular[field]), [null, null, null, null, null]);
});

test('a flat configuration override name of a schema-1 request loads as the decoder reads it (OV-799)', async () => {
  const session = fixture('HmmtDNA_basic_circular.v32-schema1.gbdraw-session.json.gz');
  delete session.renderRequest.diagramOptions.config;
  session.renderRequest.diagramOptions.configOverrides = { show_gc: false };
  const loaded = await importSession(await input(session), { transformLegacyResultSvg, confirmLoadRepairs: async ({ items }) => assert.fail(items.join('\n')) });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.equal(modeDrawing(state, 'circular').form.suppress_gc, true);
});

// Only a stored request is read with the decoder's flat names (D-OD11): a
// draft's unmanaged overrides keep the base check. Load drops a path that
// check refuses, with a row (OV-764), and Save still refuses it.
test('a flat override name in a draft is not read: Load drops it with a row and Save refuses it (OV-799, OV-764)', async () => {
  for (const [overrides, reason] of [[{ gc_stroke_color: 'red' }, 'UNKNOWN_CONFIG_PATH'], [{ label_blacklist: 'foo,bar' }, 'UNKNOWN_CONFIG_PATH']]) {
    const [key] = Object.keys(overrides);
    const session = fixture('legend-renamed-rows.v46.gbdraw-session.json.gz');
    session.modes.circular.config.unmanagedConfigOverrides = overrides;
    const loaded = await importSession(await input(session), { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
    assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
    assert.deepEqual(loaded.repairs.map(({ code, path, effect }) => [code, path, effect]),
      [['setting-replaced', `modes.circular.config.unmanagedConfigOverrides["${key}"]`, 'dropped']], JSON.stringify(overrides));
    assert.equal(Object.hasOwn(modeDrawing(state, 'circular').unmanagedConfigOverrides, key), false);
    modeDrawing(state, 'circular').unmanagedConfigOverrides[key] = overrides[key];
    await assert.rejects(exportSession('flat-override', { askChoice: async () => 'download' }), (error) => {
      assert.deepEqual([error.code, error.context?.field, error.context?.reason], ['INPUT_INVALID', 'configOverrides', reason], JSON.stringify(error));
      return true;
    }, JSON.stringify(overrides));
    delete modeDrawing(state, 'circular').unmanagedConfigOverrides[key];
  }
});

// OV-1181: a Session 39 stores the protein table of its reversed record in
// the drawn frame. Python's conversion of the Session 27-44 moves it into the
// search frame (`drawn_frame_protein_results_to_search_frame`), so Load asks
// no second conversion (OV-1969); what Load commits and the Linear draft hold
// those bytes, under the ID Python's Session 49 gives the table (OV-1959).
test('a Session 39 with a protein table of a reversed record installs the bytes Python converted at Load', async () => {
  const session = fixture('BGC0000708-BGC0000709-rc.v39.gbdraw-session.json.gz');
  const rows = (text) => text.trimEnd().split('\n').map((line) => line.split('\t'));
  const [header, ...stored] = rows(resourceText(session.resources['comparison-resolved-1']));
  const column = (name) => header.indexOf(name);
  // BGC0000709 (50,466 bp) is drawn reversed: its search frame mirrors the drawn one.
  const searchFrame = (row) => [row[column('qstart')], row[column('qend')],
    String(50467 - Number(row[column('sstart')])), String(50467 - Number(row[column('send')]))];
  const calls = [];
  setStoredProteinResultFrameConverter(async (payload) => { calls.push(payload.version); return { result: { resources: {} } }; });
  try {
    const loaded = await importSession(await input(session), { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
    assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
    assert.deepEqual(calls, [], 'Python converted the table: Load asks no second conversion');
    const draft = modeDrawing(state, 'linear').files.linearCanonicalComparisons.find((item) => item.kind === 'precomputedProteinComparison');
    const text = await readSessionResourceText(state.inputFiles.fileOf(draft.file));
    const [, ...converted] = rows(text);
    assert.deepEqual(converted.map((row) => row.slice(column('qstart'), column('send') + 1)), stored.map(searchFrame),
      'the Linear draft holds the table in the search frame');
    const committed = getCommittedCanonicalSession();
    const ids = Object.keys(committed.resources).filter((id) => resourceText(committed.resources[id]) === text);
    assert.equal(ids.length, 1, 'the committed copy holds the same bytes under one ID');
  } finally {
    setStoredProteinResultFrameConverter(null);
  }
});

const COLLINEAR_RC = 'majanivirus_collinear-rc.v47.gbdraw-session.json.gz';
const COLLINEARITY_ID = 'comparison-canonical-collinearity-1';
const resourceText = (resource) => Buffer.from(resource.data, 'base64').toString('utf8');

// OV-1145 B-LOAD: the Collinear Session 47 with a reversed record asks Python
// once, before History's base; the returned bytes replace the stored ones
// under their ID in what Load commits, the Linear draft and the next Save.
test('a Collinear Session 47 with a reversed record installs the converted bytes Python returns at Load', async () => {
  const session = fixture(COLLINEAR_RC);
  const converted = `${resourceText(session.resources[COLLINEARITY_ID])}\n`;
  const calls = [];
  setStoredProteinResultFrameConverter(async (payload) => {
    calls.push({ version: payload.version, resources: Object.keys(payload.resources).sort() });
    return { result: { resources: { [COLLINEARITY_ID]: {
      data: Buffer.from(converted, 'utf8').toString('base64'), size: Buffer.byteLength(converted)
    } } } };
  });
  try {
    const loaded = await importSession(await input(session), { transformLegacyResultSvg, confirmLoadRepairs: async () => assert.fail('no row') });
    assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
    assert.deepEqual(calls, [{ version: 47, resources: Object.keys(session.resources).sort() }]);
    const draft = modeDrawing(state, 'linear').files.linearCanonicalComparisons.find((item) => item.kind === 'collinearityResult');
    assert.equal(await readSessionResourceText(state.inputFiles.fileOf(draft.file)), converted, 'the Linear draft holds the converted bytes');
    const saved = await savedSession('collinear rc');
    assert.equal(resourceText(saved.resources[COLLINEARITY_ID]), converted, 'Save writes the converted bytes');
    assert.equal(saved.resources[COLLINEARITY_ID].size, Buffer.byteLength(converted));
  } finally {
    setStoredProteinResultFrameConverter(null);
  }
});

// PD-OI-046: a conversion that fails fails the Load; the Session, Results
// and input files committed before it stay. The shown artifact's run
// metadata is the app's rollback extension (createSessionImportRollbackState),
// which this harness does not compose.
test('a failed protein result conversion fails the Load and keeps what was committed', async () => {
  await loadAnswering(fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz'));
  const before = loadedState();
  const savedBefore = await savedSession('before');
  setStoredProteinResultFrameConverter(async () => { throw new Error('probe: conversion failed'); });
  try {
    const loaded = await importSession(await input(fixture('BGC0000708-BGC0000713.v47.gbdraw-session.json.gz')), {
      transformLegacyResultSvg, confirmLoadRepairs: async () => true
    });
    assert.equal(loaded.status, 'error');
  } finally {
    setStoredProteinResultFrameConverter(null);
  }
  assert.equal(loadedState(), before);
  const savedAfter = await savedSession('before');
  assert.deepEqual({ ...savedAfter, createdAt: null, runMetadata: null }, { ...savedBefore, createdAt: null, runMetadata: null });
});

// A Session whose font this page cannot draw also asks the Font question
// (PD-OI-098) before it loads; it comes after the repair list, so [Cancel]
// there loads no font file either, and [Cancel] in the font question still
// loads nothing.
test('the font question of a lossy Session comes after the repair dialog', async () => {
  await loadAnswering(fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz'));
  const saved = await savedSession('fonts');
  const circularSaved = withSavedDrawingView(saved, 'circular', (view) => { view.modes.circular.config.adv.font_family = null; });
  const session = withSavedDrawingView(circularSaved, 'linear', (view) => {
    view.modes.linear.config.adv.font_family = "'Missing Probe Font'";
    view.modes.linear.config.adv.linear_label_spacing = -5;
  });
  /** @param {boolean} loadRepairs @param {boolean} loadFont */
  const answered = async (loadRepairs, loadFont) => {
    const asked = [];
    const loaded = await importSession(await input(session), {
      confirmLoadRepairs: async () => { asked.push('repairs'); return loadRepairs; },
      confirmSessionFonts: async (fonts) => { asked.push(['fonts', fonts]); return loadFont; }
    });
    return { status: loaded.status, asked };
  };
  const fonts = ['fonts', [null, "'Missing Probe Font'"]];
  assert.deepEqual(await answered(false, true), { status: 'canceled', asked: ['repairs'] });
  assert.deepEqual(await answered(true, false), { status: 'canceled', asked: ['repairs', fonts] });
  assert.deepEqual(await answered(true, true), { status: 'ok', asked: ['repairs', fonts] });
  assert.equal(modeDrawing(state, 'linear').adv.font_family, "'Missing Probe Font'");
});

// Review L3 (D-17): a Session table's label in a repair line is a key of the error wording
// owner (`SESSION_TABLE_LABELS`) and is shown in the UI language, inside the translated line.
test('a table repair line shows the table label in the UI language', async () => {
  const { SOURCE_LOCALE, setUiLocale } = await import('../../gbdraw/web/js/utils/i18n.js');
  try {
    await setUiLocale('ja', async () => ({ default: { 'Specific colors': '«Specific colors»' } }));
    const dialog = describeLoadRepairs([loadRepair({ code: 'table-row-joined', path: 'specific-colors', effect: 'changed', line: 3 }),
      loadRepair({ code: 'table-row-dropped', path: 'unknown-table', effect: 'dropped', line: 2 })]);
    assert.deepEqual(dialog.items, ['«Specific colors»: line 3 had extra cells, joined into the last column with one space.',
      'Other saved values: line 2 lacked a required column and was dropped.']);
    assert.deepEqual(dialog.details, ['specific-colors:3', 'unknown-table:2']);
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

// D-44 (S-3, R15: an atomic Load): the work of a drawing a Load does not keep (an open Similarity alignment review,
// OV-3618) ends when the Load succeeds, with the drawings it loaded, not at its commit: a Load that fails after its
// commit gives the drawings back, and their work stays with them.
test('a Load ends the work outside its drawings only when it succeeds', async () => {
  const ended = [];
  const port = { ...spyOnPort(() => {}), endWorkOutside: (/** @type {readonly string[]} */ ids) => { ended.push([...ids]); } };
  const before = state.drawingTabs.value.map((tab) => tab.id);
  const failed = await importSession(await input(fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz')), {
    confirmLoadRepairs: async () => true, rollbackState: port,
    afterImport: async () => { throw new Error('a failure after the commit'); }
  });
  assert.equal(failed.status, 'error');
  assert.deepEqual(state.drawingTabs.value.map((tab) => tab.id), before, 'the rollback gave the drawings back');
  assert.deepEqual(ended, [], 'and ended no work');
  const loaded = await importSession(await input(fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz')), {
    confirmLoadRepairs: async () => true, rollbackState: port
  });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.deepEqual(ended, [state.drawingTabs.value.map((tab) => tab.id)], 'a Load that succeeds ends it, once');
});

// OV-3351, OV-3496: a released Session 50 (v0.14.5) stored a Depth series
// tick never set as null and a cleared number field as '' (the fixture's
// provenance names the writer lines). Load reads the never-set tick as absent
// (a series shows the drawing's tick, as before), a cleared series tick as
// null (Auto: the field shows the drawing's tick as its Auto value, the tick
// Generate draws), a blank over an Auto number field as null and a blank over
// a number default as the default, with no row; no field holds ''. A blank
// comparison filter, whose kind rule counts a blank text as a number, reads
// as null too: the field stays blank and Generate takes the mode default.
test('a Session 50 Depth series and blank number fields read as one blank, with no row (OV-3351)', async () => {
  const session = fixture('HmmtDNA-depth-tick-cleared.v50-web0145.gbdraw-session.json.gz');
  const filters = ['min_bitscore', 'identity', 'alignment_length'];
  for (const mode of ['circular', 'linear']) {
    assert.deepEqual(session.modes[mode].config.adv.depth_tracks[1].large_tick_interval, '', 'the fixture holds the cleared tick');
    Object.assign(session.modes[mode].config.adv, Object.fromEntries(filters.map((field) => [field, ''])));
  }
  const { items } = await loadAnswering(session);
  assert.deepEqual(items, []);
  for (const mode of ['circular', 'linear']) {
    const { adv } = modeDrawing(state, mode);
    // A Circular series without its own large tick shows the drawing's, a Linear one after the first does not,
    // as before.
    const inherited = mode === 'circular' ? 5000 : undefined;
    assert.deepEqual(adv.depth_tracks.map((track) => [track.large_tick_interval, track.small_tick_interval, track.tick_font_size]),
      [[5000, undefined, undefined], [null, undefined, 9], [inherited, undefined, undefined]], mode);
    assert.deepEqual([adv.depth_large_tick_interval, adv.legend_font_size, adv.gc_content_tick_interval], [5000, null, 20], mode);
    assert.deepEqual(filters.map((field) => adv[field]), [null, null, null], mode);
  }
});

// OV-3772 and review M1: a drawing's CLI options are the drawing's. A Load that fails after its commit gives the
// drawing back with them, and a legacy configuration Load onto it, which changes its draft and not the committed
// request the options were written with, keeps them.
test('a drawing keeps its CLI options through a rolled-back Load and a legacy configuration Load', async () => {
  await loadAnswering(fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz'));
  const shownId = state.activeDrawingId.value;
  const cliOf = (document) => document.drawings.find((drawing) => drawing.id === shownId).cliOptions ?? null;
  const withCli = await savedSession('cli');
  withCli.drawings.find((drawing) => drawing.id === shownId).cliOptions = { marker: 'kept' };
  await loadAnswering(withCli);
  assert.deepEqual(cliOf(await savedSession('cli')), { marker: 'kept' });
  const failed = await importSession(await input(fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz')), {
    confirmLoadRepairs: async () => true, afterImport: async () => { throw new Error('a failure after the commit'); }
  });
  assert.equal(failed.status, 'error');
  assert.deepEqual(cliOf(await savedSession('cli')), { marker: 'kept' }, 'the rollback gives them back');
  const legacy = await importSession(await input({ form: { legend: 'left' } }), { confirmLoadRepairs: async () => true });
  assert.equal(legacy.status, 'legacy', JSON.stringify(legacy.error));
  assert.deepEqual(cliOf(await savedSession('cli')), { marker: 'kept' }, 'the legacy configuration keeps them');
});

// Review M3: every Load, whether it succeeds, fails after its commit or applies a legacy configuration, lets the
// History members it captured for its rollback go when it ends (the composition root's port), so they keep the
// previous project's files no longer.
test('every Load lets the History members it captured go when it ends', async () => {
  /** @type {object[]} */
  const captured = [];
  /** @type {object[]} */
  const released = [];
  const history = {
    captureMembers: () => { const members = Object.freeze({ histories: [] }); captured.push(members); return members; },
    replaceMembers: () => {},
    restoreMembers: () => {},
    releaseCapturedMembers: (/** @type {object} */ members) => { released.push(members); }
  };
  const rollbackState = await sessionRollbackPort(state, history);
  const session = fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz');
  const loaded = await importSession(await input(session), { confirmLoadRepairs: async () => true, rollbackState });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  const failed = await importSession(await input(session), {
    confirmLoadRepairs: async () => true, rollbackState, afterImport: async () => { throw new Error('a failure after the commit'); }
  });
  assert.equal(failed.status, 'error');
  const legacy = await importSession(await input({ form: { legend: 'left' } }), { confirmLoadRepairs: async () => true, rollbackState });
  assert.equal(legacy.status, 'legacy', JSON.stringify(legacy.error));
  assert.equal(captured.length, 3);
  assert.deepEqual(released, captured);
});

// OV-3774: a Load leaves the shown drawing with its Preview search, as a drawing switch does. A Load that fails
// after its commit shows that drawing again and gives the search back to it; a Load that succeeds shows the drawings
// it loaded, which have no search.
test('a rolled-back Load gives the shown drawing its Preview search back', async () => {
  await loadAnswering(fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz'));
  /** @type {[string, object][]} */
  const calls = [];
  const drawingSearch = {
    keepDrawingSearch: (/** @type {object} */ drawing) => { calls.push(['keep', drawing]); },
    returnToDrawingSearch: (/** @type {object} */ drawing) => { calls.push(['return', drawing]); }
  };
  const rollbackState = await sessionRollbackPort(state, null, undefined, drawingSearch);
  const shown = state.activeDrawing();
  const session = fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz');
  const failed = await importSession(await input(session), {
    confirmLoadRepairs: async () => true, rollbackState, afterImport: async () => { throw new Error('a failure after the commit'); }
  });
  assert.equal(failed.status, 'error');
  assert.equal(state.activeDrawing(), shown, 'the rollback shows the same drawing');
  assert.deepEqual(calls, [['keep', shown], ['return', shown]]);
  calls.length = 0;
  const loaded = await importSession(await input(session), { confirmLoadRepairs: async () => true, rollbackState });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.notEqual(state.activeDrawing(), shown);
  assert.deepEqual(calls, [['keep', shown]], 'a Load that succeeds gives no search back');
});

// Review 3 M1: the legacy configuration Load shows a same-ID copy of the shown drawing, which keeps its History. The
// copy takes every value kept by the drawing object through the rollback port's one reaction, each owner's follower
// called once with the drawing and its copy; the drawing keeps its own for a rollback. No value reaches the copy
// another way: without the CLI options' follower the copy has none.
test('a legacy configuration Load gives the copy it shows the values kept by the drawing, through one reaction', async () => {
  await loadAnswering(fixture('lambda_basic_linear.v44-schema8.gbdraw-session.json.gz'));
  const shownId = state.activeDrawingId.value;
  const withCli = await savedSession('cli');
  withCli.drawings.find((drawing) => drawing.id === shownId).cliOptions = { marker: 'kept' };
  await loadAnswering(withCli);
  /** @type {[object, object][]} */
  const followed = [];
  const rollbackState = await sessionRollbackPort(state, null, undefined, {
    drawingCopyFollowers: [(/** @type {object} */ drawing, /** @type {object} */ copy) => { followed.push([drawing, copy]); }]
  });
  const shown = state.activeDrawing();
  const legacy = await importSession(await input({ form: { legend: 'left' } }), { confirmLoadRepairs: async () => true, rollbackState });
  assert.equal(legacy.status, 'legacy', JSON.stringify(legacy.error));
  const copy = state.activeDrawing();
  assert.notEqual(copy, shown);
  assert.equal(copy.id, shown.id);
  assert.deepEqual(followed, [[shown, copy]]);
  const saved = await savedSession('cli');
  assert.equal(saved.drawings.find((drawing) => drawing.id === shownId).cliOptions ?? null, null,
    'the CLI options reach the copy only through their follower');
});
