// Load of a Session 46-50 whose Linear request holds a LOSATP search (OV-3545): the browser's render has no LOSAT,
// so Load gives the committed request the results of the LOSAT rows the file saved, in one Worker call, as a
// Generate commits them; a redraw before the first Generate then needs no search. The same call names the files of
// a CLI Session 46-50, which stores no name, as Python shows them: each table by the file the command read. Other
// Sessions make no call.
import assert from 'node:assert/strict';
import { test } from 'node:test';
import { readFileSync } from 'node:fs';
import { gunzipSync } from 'node:zlib';
import { installSessionImportWorker } from './helpers/session-import-node.mjs';
import { callerSession } from './helpers/session-caller.mjs';
import { sessionRollbackPort } from './helpers/session-rollback-port.mjs';
import { pythonLegacySessionUpgrader, validateWebConfigOverrides } from './helpers/python-evaluator.mjs';
import { sessionLoadEvent } from './helpers/session-documents.mjs';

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
const { setLegacySessionUpgrader, readSavedProteinResults } = await import('../../gbdraw/web/js/services/legacy-session-upgrade.js');
sessionConfig.setUnmanagedConfigOverrideValidator(async (payload) => ({ result: await validateWebConfigOverrides(payload) }));
const { state } = await import('../../gbdraw/web/js/state.js');
const { importSession } = callerSession(sessionConfig, state, await sessionRollbackPort(state));

const fixture = (name) => JSON.parse(gunzipSync(readFileSync(new URL(`../fixtures/sessions/${name}.gbdraw-session.json.gz`, import.meta.url))));
// The composition root's port of Load's Python steps, with the operation of each call.
const workerCalls = [];
setLegacySessionUpgrader(pythonLegacySessionUpgrader([], workerCalls));
// `dialogs` collects each Load repair dialog the Load shows.
const load = async (session, dialogs = []) => importSession(await sessionLoadEvent(session), {
  confirmLoadRepairs: async (dialog) => { dialogs.push(dialog); return true; },
  transformLegacyResultSvg: Object.assign(() => false, { appliesToContent: () => false, bindsComposition: () => {} })
});
const comparisonKinds = (request) => request.comparisons.map(({ kind, mode }) => [kind, mode ?? null]);

test('a CLI Session 47 Load commits its LOSATP search with the results of its saved rows', async () => {
  const session = fixture('BGC0000711-BGC0000713-losatp-cli.v47');
  assert.deepEqual(comparisonKinds(session.renderRequest), [['generatedProteinComparison', 'orthogroup']]);
  workerCalls.length = 0;
  const loaded = await load(session);
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.deepEqual(workerCalls, ['storeSavedProteinResults']);
  const committed = sessionConfig.getCommittedCanonicalSession();
  assert.deepEqual(comparisonKinds(committed.renderRequest), [
    ['precomputedProteinComparison', null], ['orthogroupResult', null], ['generatedProteinComparison', 'none']
  ]);
  // The tables the request names are held with the Session's inputs, which keep their IDs.
  const named = committed.renderRequest.comparisons.flatMap(({ resourceId }) => (resourceId ? [resourceId] : []));
  assert.equal(named.length, 2);
  for (const resourceId of [...named, ...Object.keys(session.resources)]) assert.ok(committed.resources[resourceId], resourceId);
});

test('a Session 46-50 a CLI did not write, without a LOSATP search or whose search has no saved rows, makes no Worker call', async () => {
  // A Pairwise search saved before any run (OV-3541's case).
  for (const name of ['python-api-linear-pairs.v50']) {
    workerCalls.length = 0;
    const loaded = await load(fixture(name));
    assert.equal(loaded.status, 'ok', `${name}: ${JSON.stringify(loaded.error)}`);
    assert.deepEqual(workerCalls, [], name);
  }
  // Sessions with saved LOSAT rows but no LOSATP search: committed protein results (mode none), a collinear
  // result, a nucleotide BLAST table, and a Circular drawing.
  for (const name of [
    'BGC0000708-BGC0000713.v47', 'majanivirus_collinear-rc.v47', 'two-mode-linear-shown.v48', 'web-losat-ring-copies.v50'
  ]) {
    const session = fixture(name);
    assert.ok(session.losatCache.entries.length > 0, name);
    workerCalls.length = 0;
    await load(session);
    assert.deepEqual(workerCalls, [], name);
  }
});

// What the v0.14.5 Web showed: the file the command read names each table, on the File card and in the Session a
// Save writes. The Session stores no name for its tables; Python gives them in the one call Load makes.
test('a CLI Session 46-50 Load names each table by the file the command read, in one Worker call', async () => {
  const session = fixture('cli-linear-tables.v50-cli0145');
  assert.equal(session.webFiles.resourceOriginalNames, undefined);
  workerCalls.length = 0;
  const loaded = await load(session);
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.deepEqual(workerCalls, ['storeSavedProteinResults']);
  const committed = sessionConfig.getCommittedCanonicalSession();
  const { colors, qualifierPriorityTable, labelWhitelistTable } = committed.renderRequest.diagramOptions;
  assert.deepEqual([colors.defaultColors, colors.colorTable, labelWhitelistTable, qualifierPriorityTable]
    .map(({ resourceId }) => committed.webFiles.resourceOriginalNames[resourceId]),
  ['default_colors.tsv', 'colors.tsv', 'whitelist.tsv', 'priority.tsv']);
  // A CLI Session without a table option or a search: one call, whose names change nothing it shows.
  workerCalls.length = 0;
  const plain = await load(fixture('cli-linear-blacklist-file.v47'));
  assert.equal(plain.status, 'ok', JSON.stringify(plain.error));
  assert.deepEqual(workerCalls, ['storeSavedProteinResults']);
  // A file Python refuses loads with the names the Web gives it, and no row: it saved no rows for a search.
  const refused = fixture('cli-linear-tables.v50-cli0145');
  setLegacySessionUpgrader(async () => { throw { code: 'INPUT_INVALID', stage: 'helper', operation: 'storeSavedProteinResults' }; });
  try {
    const dialogs = [];
    const kept = await load(refused, dialogs);
    assert.equal(kept.status, 'ok', JSON.stringify(kept.error));
    assert.deepEqual(dialogs.flatMap(({ items }) => items), []);
  } finally {
    setLegacySessionUpgrader(pythonLegacySessionUpgrader([], workerCalls));
  }
});

// OV-3323: Python reads a v0.14.x CLI Circular drawing's definition font size from its command. Load makes its one
// Worker call for every CLI Session 46-50 (it also names the files), so whatever the command's arguments say, the
// call is made and Python decides.
test('a CLI Circular Session 46-50 makes the one Worker call whether or not its command sets the definition font', async () => {
  const set18 = fixture('MERS-CoV-definition-font-18.v50-cli0145');
  const withArgs = (session, args) => ({ ...session, cliInvocation: { ...session.cliInvocation, args } });
  const flagless = set18.cliInvocation.args.filter((arg) => !['--definition_font_size', '18'].includes(arg));
  const twoMode = fixture('MERS-CoV-two-mode-linear-font-10.v50-cli0145');
  for (const [name, session, calls] of [
    ['set 18', set18, ['storeSavedProteinResults']],
    ['a unique prefix with =', withArgs(set18, [...flagless, '--definition_font=12']), ['storeSavedProteinResults']],
    ['no flag', withArgs(set18, flagless), ['storeSavedProteinResults']],
    // `--def` also starts `--default_colors`, so the parser refuses it and the command set no size.
    ['an ambiguous prefix', withArgs(set18, [...flagless, '--def', '12']), ['storeSavedProteinResults']],
    // The Linear command sets its own definition font; the Circular one sets none.
    ['two modes, Circular without the flag', twoMode, ['storeSavedProteinResults']]
  ]) {
    workerCalls.length = 0;
    const loaded = await load(session);
    assert.equal(loaded.status, 'ok', `${name}: ${JSON.stringify(loaded.error)}`);
    assert.deepEqual(workerCalls, calls, name);
  }
});

test('a saved-rows step Python refuses keeps the search and lists a Load row; a protocol failure stops the Load', async () => {
  // load_session_document is stricter than the Web reader: without the protein identity manifest Python refuses
  // the file, which the Web loads as before, with its search.
  const session = fixture('BGC0000711-BGC0000713-losatp-cli.v47');
  delete session.proteinIdentityManifest;
  workerCalls.length = 0;
  const dialogs = [];
  const loaded = await load(session, dialogs);
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.deepEqual(workerCalls, ['storeSavedProteinResults']);
  assert.deepEqual(comparisonKinds(sessionConfig.getCommittedCanonicalSession().renderRequest), [['generatedProteinComparison', 'orthogroup']]);
  assert.deepEqual(dialogs.flatMap(({ items }) => items), [
    'Saved diagram: the LOSAT results saved for its protein comparison could not be read. Click Generate to run the comparison again before you edit the diagram.'
  ]);
  assert.deepEqual(dialogs.flatMap(({ details }) => details), ['losatCache']);
  setLegacySessionUpgrader(async () => { throw { code: 'HELPER_PROTOCOL', stage: 'helper', operation: 'storeSavedProteinResults' }; });
  try {
    const failed = await load(fixture('BGC0000711-BGC0000713-losatp-cli.v47'));
    assert.equal(failed.status, 'error');
    assert.equal(failed.error.code, 'HELPER_PROTOCOL');
  } finally {
    setLegacySessionUpgrader(pythonLegacySessionUpgrader([], workerCalls));
  }
});

test('the Load dialog lists what Load could not restore of the stored request the step replaced', async () => {
  // Python's reply for the file as written; the file Load reads holds an alignment the Web reader cannot read.
  const session = fixture('BGC0000711-BGC0000713-losatp-cli.v47');
  const reply = await pythonLegacySessionUpgrader()('storeSavedProteinResults', { document: session });
  session.renderRequest.layout.similarityAlignment = 'unreadable';
  setLegacySessionUpgrader(async () => reply);
  try {
    const dialogs = [];
    const loaded = await load(session, dialogs);
    assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
    assert.deepEqual(comparisonKinds(sessionConfig.getCommittedCanonicalSession().renderRequest)[0], ['precomputedProteinComparison', null]);
    const items = dialogs.flatMap((dialog) => dialog.items);
    assert.deepEqual(items, ['Settings: 1 saved entry could not be read; it is left out.']);
    assert.deepEqual(dialogs.flatMap((dialog) => dialog.details), ['renderRequest.layout']);
  } finally {
    setLegacySessionUpgrader(pythonLegacySessionUpgrader([], workerCalls));
  }
});

test('a reply of another shape, one that adds a resource the file holds, or one naming a drawing Load did not send fails',
  async () => {
    const session = fixture('BGC0000711-BGC0000713-losatp-cli.v47');
    const failure = { code: 'RESULT_INVALID', stage: 'helper', operation: 'storeSavedProteinResults' };
    const reply = (result) => ({ upgrade: async () => ({ result }) });
    await assert.rejects(readSavedProteinResults(session, reply({
      requests: { linear: {} }, resources: { [Object.keys(session.resources)[0]]: {} }, resourceOriginalNames: {}
    })), failure);
    // The names are required, each a string, of a resource the file holds.
    const held = Object.keys(session.resources)[0];
    for (const resourceOriginalNames of [undefined, { [held]: 1 }, { 'resource-not-held': 'a.tsv' }]) {
      await assert.rejects(readSavedProteinResults(session, reply({ requests: {}, resources: {}, resourceOriginalNames })), failure);
    }
    await assert.rejects(readSavedProteinResults(session, reply(null)), failure);
    await assert.rejects(readSavedProteinResults(session, { upgrade: null }), { ...failure, code: 'HELPER_PROTOCOL' });
    setLegacySessionUpgrader(async () => ({ result: { requests: { circular: {} }, resources: {}, resourceOriginalNames: {} } }));
    try {
      const loaded = await load(session);
      assert.equal(loaded.status, 'error');
      assert.deepEqual({ code: loaded.error.code, operation: loaded.error.operation }, { code: 'RESULT_INVALID', operation: 'storeSavedProteinResults' });
    } finally {
      setLegacySessionUpgrader(pythonLegacySessionUpgrader([], workerCalls));
    }
  });

// OV-3541: a committed request whose LOSATP search no saved rows answered (a Session saved before any run) cannot be
// redrawn in the browser, which has no LOSAT. Every committed redraw (the label rerender, Reset record positions,
// Align at feature, a record rotation) renders the request `projectCommittedEditorIntent` projects, which refuses it
// with a notice to Generate once, and Align at feature's helper reads the Session through the same refusal; a Session
// whose rows answered its search redraws.
test('a committed redraw of a search no saved rows answered asks for one Generate (OV-3541)', async () => {
  const { projectCommittedEditorIntent, requireRedrawableCommittedSession } = await import('../../gbdraw/web/js/services/session-request.js');
  const { normalizeUserFacingError } = await import('../../gbdraw/web/js/utils/error-normalization.js');
  const redraw = () => projectCommittedEditorIntent({
    committed: sessionConfig.getCommittedCanonicalSession(), state, drawing: state.activeDrawing()
  });
  const unanswered = await load(fixture('python-api-linear-pairs.v50'));
  assert.equal(unanswered.status, 'ok', JSON.stringify(unanswered.error));
  assert.deepEqual(comparisonKinds(sessionConfig.getCommittedCanonicalSession().renderRequest),
    [['generatedProteinComparison', 'pairwise']]);
  let refusal = null;
  try { redraw(); } catch (error) { refusal = error; }
  assert.equal(refusal?.code, 'COMPARISON_REQUIRES_GENERATE');
  const notice = normalizeUserFacingError(refusal);
  assert.deepEqual(notice.actions, ['generate']);
  assert.match(notice.summary, /no saved comparison results/);
  assert.doesNotMatch(notice.summary, /LOSAT|BLAST\+/);
  assert.throws(() => requireRedrawableCommittedSession(sessionConfig.getCommittedCanonicalSession()),
    { code: 'COMPARISON_REQUIRES_GENERATE' });
  const answered = await load(fixture('BGC0000711-BGC0000713-losatp-cli.v47'));
  assert.equal(answered.status, 'ok', JSON.stringify(answered.error));
  assert.deepEqual(comparisonKinds(redraw().renderRequest).at(-1), ['generatedProteinComparison', 'none']);
  const committed = sessionConfig.getCommittedCanonicalSession();
  assert.equal(requireRedrawableCommittedSession(committed), committed);
});
