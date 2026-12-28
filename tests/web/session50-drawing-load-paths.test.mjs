// A Session 51 Load reads each drawing's parts once, at the path the file
// holds them (`drawings[i]`): the opened drawing's editor state and LOSAT
// caches as every other drawing's (OV-1791, OV-1797).
import assert from 'node:assert/strict';
import { test } from 'node:test';
import { execFileSync } from 'node:child_process';
import { readFileSync, writeFileSync } from 'node:fs';
import path from 'node:path';
import { installSessionImportWorker } from './helpers/session-import-node.mjs';
import { callerSession } from './helpers/session-caller.mjs';
import { sessionRollbackPort } from './helpers/session-rollback-port.mjs';
import { validateWebConfigOverrides } from './helpers/python-evaluator.mjs';
import { createHistoryRouter } from '../../gbdraw/web/js/services/history.js';
import { sessionLoadEvent, readSavedSession } from './helpers/session-documents.mjs';
import { makeTempDir } from './helpers/temp-dir.cjs';

// A case's look at the store at each Vue tick (OV-2132).
let onNextTick = () => {};
globalThis.window = {
  Vue: {
    ref: (value) => ({ value }), reactive: (value) => value,
    computed: (getter) => ({ get value() { return getter(); } }),
    nextTick: async () => { onNextTick(); }
  },
  DOMPurify: { sanitize: (value) => value }
};
globalThis.document = {
  body: { appendChild: () => {} },
  createElement: () => ({ addEventListener: () => {}, click: () => {}, parentNode: null })
};
globalThis.alert = () => {};
// Load parses a Result it writes a record into (OV-3848).
const { installSvgDom } = await import('../../tools/svg-dom.mjs');
installSvgDom();
installSessionImportWorker();

const sessionConfig = await import('../../gbdraw/web/js/services/config.js');
sessionConfig.setUnmanagedConfigOverrideValidator(async (payload) => ({ result: await validateWebConfigOverrides(payload) }));
const { state } = await import('../../gbdraw/web/js/state.js');
const { exportSession, importSession } = callerSession(sessionConfig, state, await sessionRollbackPort(state));
const { requestLegendEditLeaves } = await import('../../gbdraw/web/js/services/session-request.js');
const { featureTypeLegendGroups } = await import('../../gbdraw/web/js/services/feature-visibility.js');

const V49_SESSIONS = { 'drawings-circular-linear': await readSavedSession(new Blob([readFileSync(new URL('../fixtures/sessions/drawings-circular-linear.v51.gbdraw', import.meta.url))])) };
const v49Session = (name) => structuredClone(V49_SESSIONS[name]);
const load = async (session) => {
  const loaded = await importSession(await sessionLoadEvent(session), { confirmLoadRepairs: async () => true });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  return loaded;
};
const rowsAt = (loaded, part) => loaded.repairs.filter((repair) => repair.path.includes(part))
  .map((repair) => `${repair.code} ${repair.path}`).sort();

// OV-2131: a Load whose drawings the page does not hold (a second Circular
// drawing, on a page that starts with one Circular drawing) installs them with
// their tabs and gives each a History at the store commit, so a reader of the
// shown drawing's History before the Load's baseline finds it.
test('a Session 51 Load of two Circular drawings and a Linear one into one Circular drawing installs every drawing, its tab and its History', async () => {
  assert.deepEqual(state.drawingTabs.value.map((tab) => tab.id), ['circular'], 'the page starts with one Circular drawing');
  const router = createHistoryRouter({
    drawingIds: state.drawingTabs.value.map((tab) => tab.id),
    activeDrawingId: () => state.activeDrawingId.value,
    maxBytes: Number.MAX_SAFE_INTEGER,
    sessionHistory: { buildIntent: () => ({}), applyIntent: () => {} },
    estimateFileBytes: () => 0,
    retainOnlyFiles: () => {},
    managerOptions: () => ({ buildIntent: () => ({}), applyIntent: () => {}, buildCheckpoint: () => ({}), applyCheckpoint: () => {} })
  });
  const routed = callerSession(sessionConfig, state, await sessionRollbackPort(state, router));
  const session = v49Session('drawings-circular-linear');
  const [circular, linear] = session.drawings;
  session.drawings = [circular, { ...structuredClone(circular), id: 'circular-2', name: 'Plasmid map' }, linear];
  session.ui.activeDrawingId = 'circular-2';
  /** @type {string[]} */
  const historyAtAfterImport = [];
  const loaded = await routed.importSession(await sessionLoadEvent(session), {
    confirmLoadRepairs: async () => true,
    afterImport: async () => {
      router.canUndo();
      for (const tab of state.drawingTabs.value) historyAtAfterImport.push(router.managerOf(tab.id) ? tab.id : '');
    }
  });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  const stored = session.drawings.map(({ id, name }) => ({ id, name }));
  assert.deepEqual(state.drawingTabs.value.map(({ id, name }) => ({ id, name })), stored);
  assert.deepEqual(state.drawingList().map((drawing) => drawing.id), stored.map(({ id }) => id), 'every tab names a drawing');
  assert.equal(state.activeDrawing().id, 'circular-2', 'the stored shown drawing is shown');
  assert.deepEqual(historyAtAfterImport, stored.map(({ id }) => id), 'each loaded drawing has a History before the baseline');
});

// OV-2132: a Load that fails after its commit, whose shown drawing the page
// did not hold, rolls back to the held drawings, their tabs and the shown
// drawing; the shown drawing's History is the one the Load found already at
// the rollback's first tick, in the task that writes the store.
test('a Load that fails after its commit with a shown drawing the page did not hold rolls back drawings, tabs, shown drawing and Histories in one task', async () => {
  const tabsBefore = state.drawingTabs.value.map(({ id, name }) => ({ id, name }));
  const shownBefore = state.activeDrawingId.value;
  const router = createHistoryRouter({
    drawingIds: tabsBefore.map(({ id }) => id),
    activeDrawingId: () => state.activeDrawingId.value,
    maxBytes: Number.MAX_SAFE_INTEGER,
    sessionHistory: { buildIntent: () => ({}), applyIntent: () => {} },
    estimateFileBytes: () => 0,
    retainOnlyFiles: () => {},
    managerOptions: () => ({ buildIntent: () => ({}), applyIntent: () => {}, buildCheckpoint: () => ({}), applyCheckpoint: () => {} })
  });
  const historyBefore = router.managerOf(shownBefore);
  const routed = callerSession(sessionConfig, state, await sessionRollbackPort(state, router));
  const session = v49Session('drawings-circular-linear');
  const [circular, linear] = session.drawings;
  session.drawings = [circular, { ...structuredClone(circular), id: 'circular-9', name: 'Not held' }, linear];
  session.ui.activeDrawingId = 'circular-9';
  assert.ok(!tabsBefore.some(({ id }) => id === 'circular-9'), 'the page does not hold the shown drawing');
  /** @type {boolean[]} */
  const shownHistoryIsFound = [];
  onNextTick = () => {
    if (!state.sessionImportRollbackInProgress.value) return;
    // A render that reads the shown drawing's History (it throws for a drawing without one).
    let history = null;
    try { history = router.managerOf(state.activeDrawingId.value); } catch { history = null; }
    shownHistoryIsFound.push(state.activeDrawingId.value === shownBefore && history === historyBefore);
  };
  try {
    const loaded = await routed.importSession(await sessionLoadEvent(session), {
      confirmLoadRepairs: async () => true,
      afterImport: async () => { throw new Error('a failure after the commit'); }
    });
    assert.equal(loaded.status, 'error');
  } finally {
    onNextTick = () => {};
  }
  assert.notEqual(state.generationFailureRecovery.value, 'restore-failed');
  assert.deepEqual(state.drawingTabs.value.map(({ id, name }) => ({ id, name })), tabsBefore);
  assert.deepEqual(state.drawingList().map((drawing) => drawing.id), tabsBefore.map(({ id }) => id), 'every tab names a drawing');
  assert.equal(state.activeDrawing().id, shownBefore);
  assert.ok(shownHistoryIsFound.length > 0, 'the rollback awaits a tick');
  assert.deepEqual(shownHistoryIsFound, shownHistoryIsFound.map(() => true),
    'at each rollback tick the shown drawing is the held one with the History the Load found');
});

for (const opened of ['circular', 'linear']) {
  test(`a Session 51 Load lists the opened drawing's editor-state fault once, at its drawings[i] path (${opened} opened)`, async () => {
    const session = v49Session('drawings-circular-linear');
    session.ui.activeDrawingId = opened;
    const index = session.drawings.findIndex((entry) => entry.id === opened);
    session.drawings[index].editorState.originalSvgStroke = { color: 'not-a-color' };
    const loaded = await load(session);
    assert.deepEqual(rowsAt(loaded, 'originalSvgStroke'),
      [`setting-replaced drawings[${index}].editorState.originalSvgStroke.color`]);
  });

  test(`a Session 51 Load lists the opened drawing's dropped LOSAT entry once, at its drawings[i] path (${opened} opened)`, async () => {
    const session = v49Session('drawings-circular-linear');
    session.ui.activeDrawingId = opened;
    const index = session.drawings.findIndex((entry) => entry.id === opened);
    session.drawings[index].losatCache.entries = [{ no: 'entry' }];
    const loaded = await load(session);
    assert.deepEqual(rowsAt(loaded, 'losatCache'), [`cache-entry-dropped drawings[${index}].losatCache.entries[0]`]);
  });
}

// N1: the drawings Load does not open read their LOSAT caches through the
// one reader too, each at its own path.
test('a Session 51 Load reads every drawing\'s LOSAT caches, each at its drawings[i] path', async () => {
  const session = v49Session('drawings-circular-linear');
  session.drawings.forEach((entry) => {
    entry.losatCache.entries = [{ no: 'entry' }];
    entry.losatDerivedCache = [];
  });
  const loaded = await load(session);
  assert.deepEqual([...rowsAt(loaded, 'losatCache'), ...rowsAt(loaded, 'losatDerivedCache')].sort(), session.drawings
    .flatMap((_, index) => [`cache-entry-dropped drawings[${index}].losatCache.entries[0]`, `cache-entry-dropped drawings[${index}].losatDerivedCache`])
    .sort());
});

// OV-3848: Load records a renamed label's source text on each drawing's Result
// from that drawing's own saved rows (its draft part, read by its ID), so a
// Session saved at once holds the record a label click would have written. The
// fake SVG DOM serializes a Result as parsed, so the case reads the record on
// the SVG each Result is parsed into when Load writes it.
test('a Session 51 Load records each drawing\'s renamed label source text on that drawing\'s Result, from its own rows', async () => {
  const session = v49Session('drawings-circular-linear');
  /** @type {Record<string, [string, string]>} The renamed label of each drawing: its rendered feature ID and source text. */
  const renamed = { circular: ['f24a47546', 's-rRNA'], linear: ['f255e1d17', 'protein ninF'] };
  for (const entry of session.drawings) {
    const [featureId, sourceText] = renamed[entry.id];
    const shown = `${entry.id} renamed`;
    const [result] = entry.results;
    // The Result as Python draws the edit: the label shows the edited text, with no record.
    const drawn = result.content.replace(
      new RegExp(`(<text[^>]*data-label-feature-id="${featureId}"[^>]*>(?:<textPath[^>]*>)?)${sourceText}<`), `$1${shown}<`
    );
    assert.notEqual(drawn, result.content, `${entry.id}: the label is in the Result`);
    assert.equal(drawn.includes('data-label-source-text'), false);
    result.content = drawn;
    entry.features = {
      ...entry.features,
      featureOverrides: {
        [JSON.stringify(['record-1', featureId])]: {
          recordKey: 'record-1', biologicalFeatureId: featureId, featureVisibility: null, labelVisibility: null,
          labelText: shown, labelSourceText: sourceText
        }
      }
    };
  }
  const FakeParser = globalThis.DOMParser;
  /** @type {{ querySelectorAll: (selector: string) => { getAttribute: (name: string) => string | null }[] }[]} */
  const parsed = [];
  globalThis.DOMParser = class extends FakeParser {
    /** @param {string} content @param {string} type */
    parseFromString(content, type) {
      const document = super.parseFromString(content, type);
      parsed.push(document.documentElement);
      return document;
    }
  };
  try {
    await load(session);
  } finally {
    globalThis.DOMParser = FakeParser;
  }
  /** @param {string} featureId */
  const recordsOf = (featureId) => parsed.flatMap((svg) => svg.querySelectorAll(`text[data-label-feature-id="${featureId}"]`))
    .map((label) => label.getAttribute('data-label-source-text'));
  assert.deepEqual(Object.fromEntries(Object.entries(renamed).map(([id, [featureId]]) => [id, recordsOf(featureId)])),
    { circular: ['s-rRNA'], linear: ['protein ninF'] });
});

// N2: each loaded drawing installs the inputs paired with it; no drawing
// falls back to the shown drawing's inputs when its own are missing.
test('the Load install of each drawing\'s inputs takes them paired with the drawing, with no fallback', () => {
  const source = readFileSync(new URL('../../gbdraw/web/js/services/config.js', import.meta.url), 'utf8');
  const start = source.indexOf('const installLiveFileState = ');
  assert.ok(start >= 0);
  const body = source.slice(start, source.indexOf('\n};\n', start));
  assert.deepEqual(body.match(/\.get\([^)]*\)\s*\?\?[^;\n]*/g) ?? [], []);
});

// OV-1792: a legacy configuration Load returns before `afterImport`, which
// only a Session Load reaches, so it holds no legacy arm.
test('the Load afterImport hook holds no legacy-configuration arm', () => {
  const source = readFileSync(new URL('../../gbdraw/web/js/app/app-setup.js', import.meta.url), 'utf8');
  const start = source.indexOf('afterImport: async');
  assert.ok(start >= 0);
  assert.equal(source.slice(start, source.indexOf('\n  });\n', start)).includes("'legacy'"), false);
});

// OV-3532 (b), OV-3506: each Linear drawing loads its own request's Similarity
// alignment plan and record translations: the shown drawing's into the page,
// another's into its artifact slot. A Load that opens a drawing without one
// (a Circular one) leaves no previous plan, and a failed Load gives the page
// back the plan it had.
const ALIGNMENT_ANCHOR = { recordKey: 'record-1', biologicalFeatureId: 'f1', sourceFeatureIndex: 0, stableFeatureSvgId: null };
const ALIGNMENT_PLAN = {
  schema: 2, groupId: 'og-loaded', reference: ALIGNMENT_ANCHOR,
  records: [{ recordKey: 'record-1', status: 'reference', rationale: 'reference', anchor: ALIGNMENT_ANCHOR }]
};
/** Two Linear drawings, `linear` aligned and `linear-2` not, `shown` opened. @param {string} shown */
const twoLinearSession = (shown) => {
  const session = v49Session('drawings-circular-linear');
  const linear = session.drawings.find((entry) => entry.id === 'linear');
  const copy = { ...structuredClone(linear), id: 'linear-2', name: 'Linear copy' };
  linear.renderRequest.layout = {
    recordGapPx: 0, multiRecordPositions: null, similarityAlignment: ALIGNMENT_PLAN,
    recordTranslations: [{ recordKey: 'record-1', x: 0, y: 0 }]
  };
  session.drawings.push(copy);
  session.ui.activeDrawingId = shown;
  return session;
};
const shownAlignmentAfterLoad = () => ({
  plan: state.similarityAlignmentPlan.value?.groupId ?? null, translations: state.linearRecordTranslations.value
});
/** @param {unknown} session */
const loadKeepingSlots = async (session) => {
  /** @type {Map<string, Record<string, any>>} */
  const kept = new Map();
  const loaded = await importSession(await sessionLoadEvent(session), {
    confirmLoadRepairs: async () => true,
    installLoadedArtifactSlots: ({ stashed }) => stashed.forEach((slot) => kept.set(slot.drawingId, slot.values))
  });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  return kept;
};

test('a Session 51 Load gives each Linear drawing its own alignment plan and translations', async () => {
  let kept = await loadKeepingSlots(twoLinearSession('linear-2'));
  assert.deepEqual(shownAlignmentAfterLoad(), { plan: null, translations: [] }, 'the shown copy loads none');
  assert.equal(kept.get('linear')?.similarityAlignmentPlan?.groupId, 'og-loaded', 'the aligned drawing waits with its plan');
  assert.deepEqual(kept.get('linear')?.linearRecordTranslations, [{ recordKey: 'record-1', x: 0, y: 0 }]);

  kept = await loadKeepingSlots(twoLinearSession('linear'));
  assert.equal(shownAlignmentAfterLoad().plan, 'og-loaded');
  assert.equal(kept.get('linear-2')?.similarityAlignmentPlan, null, 'the copy waits without a plan');
  assert.deepEqual(kept.get('linear-2')?.linearRecordTranslations, []);

  const circularOnly = v49Session('drawings-circular-linear');
  circularOnly.drawings = circularOnly.drawings.filter((entry) => entry.mode === 'circular');
  circularOnly.ui.activeDrawingId = 'circular';
  await loadKeepingSlots(circularOnly);
  assert.deepEqual(shownAlignmentAfterLoad(), { plan: null, translations: [] }, 'a Circular Load leaves no previous plan');
});

// The page shows one aligned Linear drawing (a page every version loads aligned); a Load of the same Session with the
// record moved fails after its commit.
test('a Load that fails after its commit gives the page back its alignment plan and translations', async () => {
  /** The Session with its one Linear drawing aligned, its record at `x`, and shown. @param {number} x */
  const alignedLinearSession = (x) => {
    const session = v49Session('drawings-circular-linear');
    session.drawings.find((entry) => entry.id === 'linear').renderRequest.layout = {
      recordGapPx: 0, multiRecordPositions: null, similarityAlignment: ALIGNMENT_PLAN,
      recordTranslations: [{ recordKey: 'record-1', x, y: 0 }]
    };
    session.ui.activeDrawingId = 'linear';
    return session;
  };
  await loadKeepingSlots(alignedLinearSession(0));
  const before = structuredClone({ plan: state.similarityAlignmentPlan.value, translations: state.linearRecordTranslations.value });
  assert.equal(before.plan?.groupId, 'og-loaded', 'the page shows the aligned drawing');
  const loaded = await importSession(await sessionLoadEvent(alignedLinearSession(5)), {
    confirmLoadRepairs: async () => true,
    afterImport: async () => { throw new Error('a failure after the commit'); }
  });
  assert.equal(loaded.status, 'error');
  assert.deepEqual({ plan: state.similarityAlignmentPlan.value, translations: state.linearRecordTranslations.value }, before);
});

// D-44 (S-3, N-1; R15, an atomic Load): a Load that fails after its commit gives the drawings back, and the open
// Similarity alignment review of one of them stays open on it; a Load that succeeds without the review's drawing
// ends the review (OV-3618), and one that keeps it keeps it (PD-OI-039 r5). The Load runs through the composition
// root's own rollback port; the review ends as its owner ends it (similarity-alignment.js `endReviewOutside`: when
// the drawings the store holds do not include the review's).
test('a Load that fails after its commit leaves the open review of a drawing it gave back open on that drawing', async () => {
  const review = { drawingId: 'linear-7', open: true };
  const alignment = {
    endReviewOutside: (/** @type {readonly string[]} */ drawingIds) => {
      if (review.open && !drawingIds.includes(review.drawingId)) review.open = false;
    }
  };
  const routed = callerSession(sessionConfig, state, await sessionRollbackPort(state, null, alignment));
  const held = v49Session('drawings-circular-linear');
  const linear = held.drawings.find((drawing) => drawing.id === 'linear');
  held.drawings.push({ ...structuredClone(linear), id: 'linear-7', name: 'Reviewed' });
  held.ui.activeDrawingId = 'linear-7';
  const heldLoad = await routed.importSession(await sessionLoadEvent(held), { confirmLoadRepairs: async () => true });
  assert.equal(heldLoad.status, 'ok', JSON.stringify(heldLoad.error));
  assert.deepEqual({ shown: state.activeDrawingId.value, review }, { shown: 'linear-7', review: { drawingId: 'linear-7', open: true } },
    'a Load that keeps the review\'s drawing keeps the review');
  const tabsBefore = state.drawingTabs.value.map(({ id }) => id);
  const failed = await routed.importSession(await sessionLoadEvent(v49Session('drawings-circular-linear')), {
    confirmLoadRepairs: async () => true,
    afterImport: async () => { throw new Error('a failure after the commit'); }
  });
  assert.equal(failed.status, 'error');
  assert.deepEqual(state.drawingTabs.value.map(({ id }) => id), tabsBefore, 'the rollback gave the drawings back');
  assert.deepEqual({ shown: state.activeDrawingId.value, review }, { shown: 'linear-7', review: { drawingId: 'linear-7', open: true } },
    'the review is still open, on the restored drawing it was opened in');
  const loaded = await routed.importSession(await sessionLoadEvent(v49Session('drawings-circular-linear')), {
    confirmLoadRepairs: async () => true
  });
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.equal(review.open, false, 'a Load that succeeds without the review\'s drawing ends the review');
});

// Issue #1427: a Python Session of two Circular drawings whose requests each carry their own Legend row edits (the
// config leaves of a CLI or Python Session) and no Web editor state for them opens each drawing's Legend editor with
// its own edits, read from its own Result: the drawing Load opens and the one it does not.
test('a Session 51 Load gives each drawing the Legend edits its own request carries', async () => {
  const directory = await makeTempDir('gbdraw-drawings-legend-edits-');
  const built = path.join(directory, 'built.gbdraw');
  const drawn = path.join(directory, 'drawn.gbdraw');
  const options = { cwd: process.cwd(), env: { ...process.env, PYTHONPATH: process.cwd() }, stdio: 'pipe', timeout: 600_000 };
  execFileSync('python', ['-c', [
    'import sys',
    'from pathlib import Path',
    'from gbdraw.api import CircularDiagramOptions, CircularDiagramRequest, GenBankInputSource, RecordCardinality, RecordInput',
    'from gbdraw.session import SessionDrawingSpec, save_session_document',
    'def drawing(overrides):',
    '    return SessionDrawingSpec(CircularDiagramRequest(',
    '        records=(RecordInput(source=GenBankInputSource(Path(sys.argv[1])), cardinality=RecordCardinality.FIRST),),',
    '        options=CircularDiagramOptions(config_overrides=overrides)))',
    'save_session_document(sys.argv[2], drawings=[',
    '    drawing({"objects.legends.row_names": [["CDS", "Genes"]], "objects.legends.row_order": ["rRNA", "CDS"]}),',
    '    drawing({"objects.legends.row_names": [["tRNA", "Transfer RNA"]], "objects.legends.hidden_rows": ["rRNA"]})])'
  ].join('\n'), 'tests/test_inputs/HmmtDNA.gbk', built], options);
  // The CLI draws each drawing and saves its Result with it.
  execFileSync('python', ['-m', 'gbdraw.cli', 'render', '--session', built, '-o', path.join(directory, 'drawn'), '-f', 'svg',
    '--session_output', drawn], options);
  const session = await readSavedSession(new Blob([readFileSync(drawn)]));
  assert.deepEqual(session.drawings.map((entry) => [entry.id, entry.results.length, Object.hasOwn(entry.editorState ?? {}, 'legend')]),
    [['circular', 1, false], ['circular-2', 1, false]], 'each drawing has its Result and no Legend editor state');
  await load(session);
  assert.equal(state.activeDrawing().id, 'circular');
  /** @param {string} id */
  const legendOf = (id) => {
    const drawing = state.drawingOf(id);
    return {
      entries: drawing.legendEntries.value.map((entry) => [entry.originalCaption, entry.caption]),
      deleted: drawing.deletedLegendEntries.value.map((entry) => entry.originalCaption)
    };
  };
  const drawnRows = [['GC content', 'GC content'], ['GC skew (+)', 'GC skew (+)'], ['GC skew (-)', 'GC skew (-)']];
  assert.deepEqual(legendOf('circular'), {
    entries: [['rRNA', 'rRNA'], ['CDS', 'Genes'], ['tRNA', 'tRNA'], ...drawnRows], deleted: []
  }, 'the opened drawing: its rename and order');
  assert.deepEqual(legendOf('circular-2'), {
    entries: [['tRNA', 'Transfer RNA'], ['CDS', 'CDS'], ...drawnRows], deleted: ['rRNA']
  }, 'the drawing Load does not open: its rename and hidden row');
});

// OV-4832, OV-4764 (D-106): a CLI Session's Legend name of a color rule's row, keyed by the row's id or by the name the
// rule writes, has one carrier in the Web after Load: the rule's caption, as a rename made in the Web writes it. The
// editor lists the row under its own name, the next Generate sends no name for it (the request drops rule-row names),
// and the popup's list of color-rule groups names the group by the name the row shows; a type's name stays a name.
test('a CLI Session\'s Legend names of color-rule rows load as the rules\' captions', async () => {
  const directory = await makeTempDir('gbdraw-rule-row-names-');
  const options = { cwd: process.cwd(), env: { ...process.env, PYTHONPATH: process.cwd() }, stdio: 'pipe', timeout: 600_000 };
  const ruleA = 'rule:["CDS","product","^NADH dehydrogenase subunit 1$"]';
  const ruleB = 'rule:["CDS","product","^NADH dehydrogenase subunit 2$"]';
  const table = path.join(directory, 'rules.tsv');
  writeFileSync(table, ['CDS\tproduct\t^NADH dehydrogenase subunit 1$\t#ff0000\tX', 'CDS\tproduct\t^NADH dehydrogenase subunit 2$\t#00aa00\tW', ''].join('\n'));
  const rows = path.join(directory, 'rows.tsv');
  writeFileSync(rows, ['key\tname\thidden\tposition', `${ruleA}\tY\t\t`, 'W\tZ\t\t', 'CDS\tGenes\t\t', ''].join('\n'));
  const saved = path.join(directory, 'cli.gbdraw');
  execFileSync('python', ['-m', 'gbdraw.cli', 'circular', '--gbk', 'tests/test_inputs/HmmtDNA.gbk', '-o', path.join(directory, 'cli'),
    '-f', 'svg', '-t', table, '--legend_rows', rows, '--session_output', saved], options);
  const cliRows = [...readFileSync(path.join(directory, 'cli.svg'), 'utf8').matchAll(/data-legend-key="([^"]*)"[^>]*>.*?<text[^>]*>([^<]*)</gs)]
    .map(([, key, name]) => [key.replaceAll('&quot;', '"'), name]).filter(([key]) => key.startsWith('rule:'));
  assert.deepEqual(Object.fromEntries(cliRows), { [ruleA]: 'Y', [ruleB]: 'Z' }, 'the CLI draws the rule rows\' names');
  await load(await readSavedSession(new Blob([readFileSync(saved)])));
  const drawing = state.activeDrawing();
  assert.deepEqual(drawing.manualSpecificRules.map(({ val, cap }) => [val, cap]),
    [['^NADH dehydrogenase subunit 1$', 'Y'], ['^NADH dehydrogenase subunit 2$', 'Z']], 'each name is its rule\'s caption');
  assert.deepEqual(drawing.legendEntries.value.filter(({ originalCaption }) => originalCaption.startsWith('rule:'))
    .map(({ originalCaption, caption }) => [originalCaption, caption]), [[ruleA, ruleA], [ruleB, ruleB]],
  'the editor lists each rule row under its own key');
  assert.deepEqual(drawing.dormantLegendEntries.value.map(({ originalCaption, caption }) => [originalCaption, caption]), [['CDS', 'Genes']],
    'the type\'s name stays a name, on its "other proteins" row (D-76)');
  assert.deepEqual(requestLegendEditLeaves(state, drawing)['objects.legends.row_names'], [['CDS', 'Genes']],
    'the next Generate sends the type row\'s name only');
  assert.deepEqual(featureTypeLegendGroups(state, drawing, ['CDS']).map(({ name, rowKey }) => [name, rowKey]),
    [['Y', ruleA], ['Z', ruleB]], 'the popup\'s list names each group by the name its row shows');
});

// D-106 addendum 4 (2): the Load of a CLI Session whose `-t` table holds `rules` and whose `--legend_rows` table holds
// `rows` ([key, name, hidden, position]) over probe records of [type, product] features (`records`, one Result each).
/**
 * @param {string} prefix @param {[string, string][][]} records @param {string[]} rules @param {string[][]} rows
 */
const loadCliRuleRowNames = async (prefix, records, rules, rows) => {
  const directory = await makeTempDir(prefix);
  const options = { cwd: process.cwd(), env: { ...process.env, PYTHONPATH: process.cwd() }, stdio: 'pipe', timeout: 600_000 };
  const gbk = path.join(directory, 'records.gb');
  execFileSync('python', ['-c', [
    'import json, sys',
    'from Bio import SeqIO',
    'from Bio.Seq import Seq',
    'from Bio.SeqFeature import FeatureLocation, SeqFeature',
    'from Bio.SeqRecord import SeqRecord',
    'def record(at, features):',
    '    rec = SeqRecord(Seq("ATGC" * 1500), id=f"p{at}", name=f"p{at}", description="probe")',
    '    rec.annotations.update(molecule_type="DNA", topology="circular")',
    '    for i, (kind, product) in enumerate(features):',
    '        rec.features.append(SeqFeature(FeatureLocation(100 + 500 * i, 400 + 500 * i, strand=1), type=kind,',
    '            qualifiers={"product": [product], "locus_tag": [f"p{at}_{i}"]}))',
    '    return rec',
    'SeqIO.write([record(at, each) for at, each in enumerate(json.loads(sys.argv[2]))], sys.argv[1], "genbank")'
  ].join('\n'), gbk, JSON.stringify(records)], options);
  const table = path.join(directory, 'rules.tsv');
  writeFileSync(table, rules.map((rule) => `${rule}\n`).join(''));
  const rowTable = path.join(directory, 'rows.tsv');
  writeFileSync(rowTable, ['key\tname\thidden\tposition', ...rows.map(([key, name, hidden = '', position = '']) => `${key}\t${name}\t${hidden}\t${position}`), ''].join('\n'));
  const saved = path.join(directory, 'cli.gbdraw');
  execFileSync('python', ['-m', 'gbdraw.cli', 'circular', '--gbk', gbk, '-o', path.join(directory, 'cli'), '-f', 'svg', '-t', table,
    '--legend_rows', rowTable, '--session_output', saved], options);
  return readSavedSession(new Blob([readFileSync(saved)]));
};
/** @param {DrawingState} drawing */
const ruleRowNameState = (drawing) => ({
  rules: drawing.manualSpecificRules.map(({ feat, val, color, cap }) => [feat, val, color, cap].join(' ')),
  listed: drawing.legendEntries.value.map(({ originalCaption, caption }) => [originalCaption, caption]),
  deleted: drawing.deletedLegendEntries.value.map(({ originalCaption, caption }) => [originalCaption, caption]),
  dormant: drawing.dormantLegendEntries.value.map(({ originalCaption, caption }) => [originalCaption, caption]),
  colors: { ...drawing.legendColorOverrides },
  leaves: requestLegendEditLeaves(state, drawing)
});
const ruleRowOf = (feat, val) => `rule:["${feat}","product","${val}"]`;

// RV10e F3: a name keyed by the name rules write lands, in Python, on the rows of those rules in every Result of a
// batch and on a rule of that name that draws nothing yet; Load reads it into every rule of that written name, so the
// next Generate draws it in both Results and the request needs no name.
test('a CLI Session\'s Legend name keyed by a rule\'s written name becomes the caption of every rule of that name, in every Result', async () => {
  await load(await loadCliRuleRowNames('gbdraw-written-rule-name-', [[['CDS', 'A'], ['CDS', 'C']], [['CDS', 'B'], ['CDS', 'D']]],
    ['CDS\tproduct\t^A$\t#ff0000\tX', 'CDS\tproduct\t^B$\t#ff0000\tX', 'CDS\tproduct\t^NONE$\t#ff0000\tX'], [['X', 'Y']]));
  assert.deepEqual(ruleRowNameState(state.activeDrawing()), {
    rules: ['CDS ^A$ #ff0000 Y', 'CDS ^B$ #ff0000 Y', 'CDS ^NONE$ #ff0000 Y'],
    listed: [[ruleRowOf('CDS', '^A$'), ruleRowOf('CDS', '^A$')], ['other proteins', 'other proteins']], deleted: [], dormant: [], colors: {}, leaves: {}
  });
});

// RV10e F2: a named `*` rule of the type color value draws one row per type. Its name keyed by one row's id is read
// into a copy of the rule for that row's type, the type the id names (no match is known at Load); its name keyed by the
// rule's written name covers every row of the rule and is read into the rule itself.
test('a CLI Session\'s Legend name of a named `*` rule of the type color value is read by its row\'s type or into the rule', async () => {
  const records = [[['CDS', 'A'], ['CDS', 'B'], ['tRNA', 'A']]];
  const star = '*\tproduct\t^A$\tpalette\tX';
  await load(await loadCliRuleRowNames('gbdraw-star-rule-id-', records, [star], [[`${ruleRowOf('*', '^A$')}@CDS`, 'Y']]));
  const byId = ruleRowNameState(state.activeDrawing());
  assert.deepEqual([byId.rules, byId.dormant, byId.leaves], [['CDS ^A$ palette Y', '* ^A$ palette X'], [], {}], 'by its id: the CDS row\'s copy');
  await load(await loadCliRuleRowNames('gbdraw-star-rule-name-', records, [star], [['X', 'Y']]));
  const byName = ruleRowNameState(state.activeDrawing());
  assert.deepEqual([byName.rules, byName.dormant, byName.leaves], [['* ^A$ palette Y'], [], {}], 'by its written name: the rule');
});

// RV10e F4: a hidden rule row's name is its rule's caption too, so Restore all and the next Generate show it.
test('a CLI Session\'s Legend name of a hidden color-rule row loads as its rule\'s caption', async () => {
  const ruleA = ruleRowOf('CDS', '^A$');
  await load(await loadCliRuleRowNames('gbdraw-hidden-rule-name-', [[['CDS', 'A'], ['CDS', 'B']]], ['CDS\tproduct\t^A$\t#ff0000\tX'],
    [[ruleA, 'Y', 'true']]));
  assert.deepEqual(ruleRowNameState(state.activeDrawing()), {
    rules: ['CDS ^A$ #ff0000 Y'], listed: [['other proteins', 'other proteins']], deleted: [[ruleA, ruleA]], dormant: [],
    colors: {}, leaves: { 'objects.legends.hidden_rows': [ruleA] }
  });
});

// RV10e F7: a dormant entry keyed by a rule row's id, as a Session stores it, is folded into its rule's caption once:
// no dormant name is left beside the caption to hide a later rename of the rule.
test('a stored dormant Legend name of a color-rule row loads as its rule\'s caption only', async () => {
  const ruleA = ruleRowOf('CDS', '^A$');
  const session = await loadCliRuleRowNames('gbdraw-dormant-rule-name-', [[['CDS', 'A'], ['CDS', 'B']]], ['CDS\tproduct\t^A$\t#ff0000\tX'],
    [['other proteins', 'Rest']]);
  const [drawing] = session.drawings;
  drawing.editorState = { ...drawing.editorState, legend: {
    entries: [{ caption: 'Rest', originalCaption: 'other proteins', xPos: 0, yPos: 0, featureIds: [] },
      { caption: 'Y', originalCaption: ruleA, xPos: 0, yPos: 0, featureIds: [], dormant: true }],
    deletedEntries: [], originalOrder: ['other proteins']
  } };
  await load(session);
  const loaded = ruleRowNameState(state.activeDrawing());
  assert.deepEqual([loaded.rules, loaded.dormant], [['CDS ^A$ #ff0000 Y'], []], 'the name is the caption, and no dormant name is left');
});

// OV-4834 (D-106 addendum 6): the fold of a name keyed by a rule's written name changes the rule's caption, so every
// other edit under that written name (a hidden row, an order, a color) is read, in the same pass, under the rows it
// landed on at Load: the rule's row id. Before, it stayed under the written name, which no row writes after the fold,
// so the next Generate showed the hidden row, lost the order or dropped the color.
test('a CLI Session\'s hidden color-rule row named by its rule\'s written name stays hidden under the rule\'s caption', async () => {
  const ruleA = ruleRowOf('CDS', '^A$');
  await load(await loadCliRuleRowNames('gbdraw-hidden-written-rule-name-', [[['CDS', 'A'], ['CDS', 'B']]], ['CDS\tproduct\t^A$\t#ff0000\tX'],
    [['X', 'Y', 'true']]));
  assert.deepEqual(ruleRowNameState(state.activeDrawing()), {
    rules: ['CDS ^A$ #ff0000 Y'], listed: [['other proteins', 'other proteins']], deleted: [[ruleA, ruleA]], dormant: [],
    colors: {}, leaves: { 'objects.legends.hidden_rows': [ruleA] }
  });
});

// D-106 addendum 6: the hidden written name kept its place in Python's order before the row it hides (the inventory a
// Save writes and Restore places rows by); re-keyed in the same pass, the inventory names the rule's row once and no
// key that no row or edit holds any more.
test('a CLI Session\'s hidden color-rule row named by its rule\'s written name leaves no written name in the Legend inventory', async () => {
  const ruleA = ruleRowOf('CDS', '^A$');
  await load(await loadCliRuleRowNames('gbdraw-hidden-written-rule-order-', [[['CDS', 'A'], ['CDS', 'B']]], ['CDS\tproduct\t^A$\t#ff0000\tX'],
    [['X', 'Y', 'true']]));
  assert.deepEqual([...state.originalLegendOrder.value], [ruleA, 'other proteins'], 'the inventory holds the rule row, not X');
});

test('a CLI Session\'s order edit of a color-rule row by its rule\'s written name keeps its place under the rule\'s caption', async () => {
  const ruleA = ruleRowOf('CDS', '^A$');
  await load(await loadCliRuleRowNames('gbdraw-ordered-written-rule-name-', [[['CDS', 'A'], ['CDS', 'B']]], ['CDS\tproduct\t^A$\t#ff0000\tX'],
    [['other proteins', '', '', '1'], ['X', 'Y', '', '2']]));
  assert.deepEqual(ruleRowNameState(state.activeDrawing()), {
    rules: ['CDS ^A$ #ff0000 Y'], listed: [['other proteins', 'other proteins'], [ruleA, ruleA]], deleted: [], dormant: [],
    colors: {}, leaves: { 'objects.legends.row_order': ['other proteins', ruleA] }
  });
});

test('a stored Legend hide and color edit keyed by a rule\'s written name stay on the rule\'s row when its name folds into the caption', async () => {
  const ruleA = ruleRowOf('CDS', '^A$');
  const session = await loadCliRuleRowNames('gbdraw-colored-written-rule-name-', [[['CDS', 'A'], ['CDS', 'B']]], ['CDS\tproduct\t^A$\t#ff0000\tX'],
    [['other proteins', 'Rest']]);
  const [drawing] = session.drawings;
  drawing.editorState = { ...drawing.editorState, legend: {
    entries: [{ caption: 'Rest', originalCaption: 'other proteins', xPos: 0, yPos: 0, featureIds: [] },
      { caption: 'Y', originalCaption: 'X', xPos: 0, yPos: 0, featureIds: [], dormant: true }],
    deletedEntries: [{ caption: 'X', originalCaption: 'X', xPos: 0, yPos: 0, featureIds: [] }], colorOverrides: { X: '#00aa00' },
    originalOrder: ['X', ruleA, 'other proteins']
  } };
  await load(session);
  const loaded = ruleRowNameState(state.activeDrawing());
  assert.deepEqual([loaded.rules, loaded.dormant, loaded.deleted, loaded.colors, loaded.leaves['objects.legends.hidden_rows']],
    [['CDS ^A$ #ff0000 Y'], [], [[ruleA, ruleA]], { [ruleA]: '#00aa00' }, [ruleA]],
    'the name is the caption, and the hide and the color are the rule row\'s');
  assert.deepEqual([...state.originalLegendOrder.value], [ruleA, 'other proteins'], 'the inventory names the rule row once, and not X');
});

// RV10e F5 (D-106 addendum 6): rule A named "CDS" by its row id, and the type row named "Genes" by the type's key, which
// lands on the "other proteins" row (D-76). The fold makes A's caption "CDS", under which Python would read the type's
// name as A's; the name is read, in the same pass, under the row it landed on at Load, so the next Generate draws A
// "CDS" and the other row "Genes", as the CLI did.
test('a CLI Session\'s rule row named like a type keeps the type row\'s name on the row it landed on', async () => {
  const ruleA = ruleRowOf('CDS', '^A$');
  await load(await loadCliRuleRowNames('gbdraw-type-named-rule-', [[['CDS', 'A'], ['CDS', 'B'], ['CDS', 'C'], ['CDS', 'D']]],
    ['CDS\tproduct\t^A$\t#ff0000\tX'], [[ruleA, 'CDS'], ['CDS', 'Genes']]));
  assert.deepEqual(ruleRowNameState(state.activeDrawing()), {
    rules: ['CDS ^A$ #ff0000 CDS'], listed: [[ruleA, ruleA], ['other proteins', 'Genes']], deleted: [], dormant: [],
    colors: {}, leaves: { 'objects.legends.row_names': [['other proteins', 'Genes']] }
  });
});

// RV10f N1, N3, N7: Python lands every Legend name of a `--legend_rows` list by the rows' names BEFORE any edit
// (D-77), the later name of the list winning on a row, and only on the rows the key lands on. Load folds each name
// into the rules that write the rows it landed on, all at once: chained and swapped written names end on the rules
// the CLI drew them on; a type key that lands on its "other" or type row renames no rule captioned like it (it stays
// the row's edit); a written name after a row's own id name wins on that row, as in the CLI.
const FOUR_CDS = [[['CDS', 'A'], ['CDS', 'B'], ['CDS', 'C'], ['CDS', 'D']]];
const MIXED = [[['CDS', 'A'], ['CDS', 'B'], ['CDS', 'C'], ['CDS', 'D'], ['tRNA', 'A'], ['tRNA', 'Z'], ['rRNA', 'r']]];
const ruleLine = (val, cap = 'X', color = '#ff0000') => `CDS\tproduct\t${val}\t${color}\t${cap}`;
for (const [name, records, rules, rows, expected] of /** @type {const} */ ([
  ['three_groups', FOUR_CDS, [ruleLine('^A$', 'Group 1'), ruleLine('^B$', 'Group 2', '#00aa00'), ruleLine('^C$', 'Group 3', '#0000ff')],
    [['Group 1', 'Group 2'], ['Group 2', 'Group 3'], ['Group 3', 'Group 4']],
    { rules: ['CDS ^A$ #ff0000 Group 2', 'CDS ^B$ #00aa00 Group 3', 'CDS ^C$ #0000ff Group 4'], deleted: [], dormant: [], leaves: {} }],
  ['chain_written', FOUR_CDS, [ruleLine('^A$'), ruleLine('^B$', 'Y', '#00aa00')], [['X', 'Y'], ['Y', 'Z']],
    { rules: ['CDS ^A$ #ff0000 Y', 'CDS ^B$ #00aa00 Z'], deleted: [], dormant: [], leaves: {} }],
  ['chain_written_rev', FOUR_CDS, [ruleLine('^A$'), ruleLine('^B$', 'Y', '#00aa00')], [['Y', 'Z'], ['X', 'Y']],
    { rules: ['CDS ^A$ #ff0000 Y', 'CDS ^B$ #00aa00 Z'], deleted: [], dormant: [], leaves: {} }],
  ['swap_written', FOUR_CDS, [ruleLine('^A$'), ruleLine('^B$', 'Y', '#00aa00')], [['X', 'Y'], ['Y', 'X']],
    { rules: ['CDS ^A$ #ff0000 Y', 'CDS ^B$ #00aa00 X'], deleted: [], dormant: [], leaves: {} }],
  ['undrawn_type_named', FOUR_CDS, [ruleLine('^A$'), ruleLine('^NONE$', 'CDS', '#00aa00')], [['CDS', 'Genes']],
    { rules: ['CDS ^A$ #ff0000 X', 'CDS ^NONE$ #00aa00 CDS'], deleted: [], dormant: [['CDS', 'Genes']],
      leaves: { 'objects.legends.row_names': [['CDS', 'Genes']] } }],
  ['hidden_type_named', MIXED, [ruleLine('^A$', 'tRNA')], [['tRNA', 'Transfer', 'true']],
    { rules: ['CDS ^A$ #ff0000 tRNA'], deleted: [['tRNA', 'Transfer']], dormant: [],
      leaves: { 'objects.legends.hidden_rows': ['tRNA'] } }],
  ['id_and_written', FOUR_CDS, [ruleLine('^A$'), ruleLine('^B$', 'X', '#00aa00')], [[ruleRowOf('CDS', '^A$'), 'Y'], ['X', 'Z']],
    { rules: ['CDS ^A$ #ff0000 Z', 'CDS ^B$ #00aa00 Z'], deleted: [], dormant: [], leaves: {} }],
  ['written_and_id', FOUR_CDS, [ruleLine('^A$'), ruleLine('^B$', 'X', '#00aa00')], [['X', 'Z'], [ruleRowOf('CDS', '^A$'), 'Y']],
    { rules: ['CDS ^A$ #ff0000 Y', 'CDS ^B$ #00aa00 Z'], deleted: [], dormant: [], leaves: {} }]
])) {
  test(`a CLI Session's Legend names land on the rules the CLI drew them on, by the names before the edits (${name})`, async () => {
    await load(await loadCliRuleRowNames(`gbdraw-landed-names-${name}-`, records, rules, rows));
    const { rules: loaded, deleted, dormant, leaves } = ruleRowNameState(state.activeDrawing());
    assert.deepEqual({ rules: loaded, deleted, dormant, leaves }, expected);
  });
}

// RV10f N2: the fold reads a name keyed by a named `*` rule's row id (`rule:["*",...]@CDS`) into a copy of the rule for
// that row's type, which draws the row from then on under its own id (`rule:["CDS",...]`). Every edit under the old id
// (the hide, the order, the inventory, the listed row a later rename or color edit reads its rules by) and the saved
// Result's row move to the new id, so the hide and the order stay, the figure shows the names the CLI drew through a
// Legend edit of another row and its Undo, and the row's rules are the copy. N6 (OV-4873): a hide keyed by the
// numbered name Python drew on one of two rows of one name ("X (2)") stays on that row after the fold renames the
// other (no row is numbered any more).
const STAR_A = '*\tproduct\t^A$\tpalette\tX';
const starRow = (type) => `${ruleRowOf('*', '^A$')}@${type}`;
for (const [name, records, rules, rows, expected] of /** @type {const} */ ([
  ['hidden_star_id', MIXED, [STAR_A], [[starRow('CDS'), 'Y', 'true']], {
    rules: ['CDS ^A$ palette Y', '* ^A$ palette X'], deleted: [[ruleRowOf('CDS', '^A$'), ruleRowOf('CDS', '^A$')]],
    leaves: { 'objects.legends.hidden_rows': [ruleRowOf('CDS', '^A$')] },
    inventory: [ruleRowOf('CDS', '^A$'), 'other proteins', starRow('tRNA'), 'other tRNAs', 'rRNA'],
    shown: [['other proteins', 'other proteins'], [starRow('tRNA'), 'X'], ['other tRNAs', 'other tRNAs'], ['rRNA', 'rRNA']],
    rowRules: [[starRow('tRNA'), ['* X']], [ruleRowOf('CDS', '^A$'), ['CDS Y']]] }],
  ['star_order', MIXED, [STAR_A], [['rRNA', '', '', '1'], [starRow('CDS'), 'Y', '', '2']], {
    rules: ['CDS ^A$ palette Y', '* ^A$ palette X'], deleted: [],
    leaves: { 'objects.legends.row_order': ['rRNA', ruleRowOf('CDS', '^A$'), 'other proteins', starRow('tRNA'), 'other tRNAs'] },
    inventory: [ruleRowOf('CDS', '^A$'), 'other proteins', starRow('tRNA'), 'other tRNAs', 'rRNA'],
    shown: [['rRNA', 'rRNA'], [ruleRowOf('CDS', '^A$'), 'Y'], ['other proteins', 'other proteins'], [starRow('tRNA'), 'X'],
      ['other tRNAs', 'other tRNAs']], rowRules: [[ruleRowOf('CDS', '^A$'), ['CDS Y']], [starRow('tRNA'), ['* X']]] }],
  ['star_both_order', MIXED, [STAR_A], [['rRNA', '', '', '1'], [starRow('tRNA'), 'Z', '', '2'], [starRow('CDS'), 'Y', '', '3'],
    ['other proteins', '', '', '4'], ['other tRNAs', '', '', '5']], {
    rules: ['tRNA ^A$ palette Z', 'CDS ^A$ palette Y', '* ^A$ palette X'], deleted: [],
    leaves: { 'objects.legends.row_order': ['rRNA', ruleRowOf('tRNA', '^A$'), ruleRowOf('CDS', '^A$'), 'other proteins', 'other tRNAs'] },
    inventory: [ruleRowOf('CDS', '^A$'), 'other proteins', ruleRowOf('tRNA', '^A$'), 'other tRNAs', 'rRNA'],
    shown: [['rRNA', 'rRNA'], [ruleRowOf('tRNA', '^A$'), 'Z'], [ruleRowOf('CDS', '^A$'), 'Y'], ['other proteins', 'other proteins'],
      ['other tRNAs', 'other tRNAs']], rowRules: [[ruleRowOf('tRNA', '^A$'), ['tRNA Z']], [ruleRowOf('CDS', '^A$'), ['CDS Y']]] }],
  ['star_id', MIXED, [STAR_A], [[starRow('CDS'), 'Y']], {
    rules: ['CDS ^A$ palette Y', '* ^A$ palette X'], deleted: [], leaves: {},
    inventory: [ruleRowOf('CDS', '^A$'), 'other proteins', starRow('tRNA'), 'other tRNAs', 'rRNA'],
    shown: [[ruleRowOf('CDS', '^A$'), 'Y'], ['other proteins', 'other proteins'], [starRow('tRNA'), 'X'], ['other tRNAs', 'other tRNAs'],
      ['rRNA', 'rRNA']], rowRules: [[ruleRowOf('CDS', '^A$'), ['CDS Y']], [starRow('tRNA'), ['* X']]] }],
  ['star_both', MIXED, [STAR_A], [[starRow('CDS'), 'Y'], [starRow('tRNA'), 'Z']], {
    rules: ['CDS ^A$ palette Y', 'tRNA ^A$ palette Z', '* ^A$ palette X'], deleted: [], leaves: {},
    inventory: [ruleRowOf('CDS', '^A$'), 'other proteins', ruleRowOf('tRNA', '^A$'), 'other tRNAs', 'rRNA'],
    shown: [[ruleRowOf('CDS', '^A$'), 'Y'], ['other proteins', 'other proteins'], [ruleRowOf('tRNA', '^A$'), 'Z'],
      ['other tRNAs', 'other tRNAs'], ['rRNA', 'rRNA']], rowRules: [[ruleRowOf('CDS', '^A$'), ['CDS Y']], [ruleRowOf('tRNA', '^A$'), ['tRNA Z']]] }],
  ['numbered_hidden', FOUR_CDS, [ruleLine('^A$'), ruleLine('^B$', 'X', '#00aa00')], [[ruleRowOf('CDS', '^A$'), 'Y'], ['X (2)', '', 'true']], {
    rules: ['CDS ^A$ #ff0000 Y', 'CDS ^B$ #00aa00 X'], deleted: [[ruleRowOf('CDS', '^B$'), ruleRowOf('CDS', '^B$')]],
    leaves: { 'objects.legends.hidden_rows': [ruleRowOf('CDS', '^B$')] },
    inventory: [ruleRowOf('CDS', '^A$'), ruleRowOf('CDS', '^B$'), 'other proteins'],
    shown: [[ruleRowOf('CDS', '^A$'), 'Y'], ['other proteins', 'other proteins']],
    rowRules: [[ruleRowOf('CDS', '^A$'), ['CDS Y']], [ruleRowOf('CDS', '^B$'), ['CDS X']]] }]
])) {
  test(`a CLI Session's Legend edits of a rule row the fold gives a new id or unnumbers stay on that row (${name})`, async () => {
    const { displayedLegendRows, withTreeSerializer } = await import('./helpers/displayed-legend-rows.mjs');
    const { displayedLegendRowContext } = await import('../../gbdraw/web/js/services/feature-visibility.js');
    const { legendRowRules } = await import('../../gbdraw/web/js/services/specific-color-rules.js');
    const session = await loadCliRuleRowNames(`gbdraw-moved-rule-row-${name}-`, records, rules, rows);
    await withTreeSerializer(async () => load(session));
    const drawing = state.activeDrawing();
    const { rules: loaded, deleted, leaves } = ruleRowNameState(drawing);
    // The rows the figure shows, [key, name], after Load, after a delete of "other tRNAs" (or "rRNA") and after its Undo.
    const shownRows = async () => (await displayedLegendRows(state, drawing, { withShown: true })).shown
      .filter(([, , , , , shown]) => shown).map(([key, shownName]) => [key, shownName]);
    const seen = [await shownRows()];
    const [listed, hidden] = [drawing.legendEntries.value, drawing.deletedLegendEntries.value];
    const other = listed.find(({ originalCaption }) => originalCaption === 'other tRNAs' || originalCaption === 'other proteins');
    drawing.legendEntries.value = listed.filter((entry) => entry !== other);
    drawing.deletedLegendEntries.value = [...hidden, other];
    const afterDelete = await shownRows();
    drawing.legendEntries.value = listed;
    drawing.deletedLegendEntries.value = hidden;
    seen.push(await shownRows());
    assert.deepEqual({ rules: loaded, deleted, leaves, inventory: [...state.originalLegendOrder.value], seen },
      { rules: expected.rules, deleted: expected.deleted, leaves: expected.leaves, inventory: expected.inventory, seen: [expected.shown, expected.shown] });
    assert.deepEqual(afterDelete, expected.shown.filter(([key]) => key !== other.originalCaption), 'a Legend edit of another row keeps the names');
    // A later rename or color edit of a listed rule row revises the rules its key draws: the copy that draws the row.
    const context = displayedLegendRowContext(state, drawing);
    const ruleKeys = [...drawing.legendEntries.value, ...drawing.deletedLegendEntries.value].map(({ originalCaption }) => originalCaption)
      .filter((key) => key.startsWith('rule:'));
    assert.deepEqual(ruleKeys.map((key) => [key, legendRowRules(key, context).map(({ feat, cap }) => `${feat} ${cap}`)]), expected.rowRules,
      'each listed or hidden rule row draws by its own rules');
  });
}

// RV10f N5 (OV-4872): a Legend name or hide of a row only another Result of a batch draws is read at Load from that
// Result (Python lands each edit on the rows of every Result), so the fold reads it into the rules and the next
// Generate draws what the CLI drew; the shown figure after Load and after a switch to Result 2 shows the CLI's names.
// batch_type_rule: a key that lands on a rule row in Result 1 and on a type row in Result 2 stays the type row's
// name, which Python lands on both rows again. star_batch_both: the copy the fold writes for a `*` rule's row draws
// that row under one id in every Result that draws it, and the saved Results' rows take it. Each case: records, rules, `--legend_rows`, and the expected state and
// shown rows [key, name] of Result 1 and Result 2.
const OTHER_PROTEINS = ['other proteins', 'other proteins'];
for (const [name, records, rules, rows, expected] of /** @type {const} */ ([
  ['batch_second_written', [[['CDS', 'C'], ['tRNA', 't']], [['CDS', 'A'], ['CDS', 'D']]], [ruleLine('^A$')], [['X', 'Y']], {
    rules: ['CDS ^A$ #ff0000 Y'], deleted: [], dormant: [], leaves: {},
    shown: [[['CDS', 'CDS'], ['tRNA', 'tRNA']], [[ruleRowOf('CDS', '^A$'), 'Y'], OTHER_PROTEINS]] }],
  ['batch_second_id', [[['CDS', 'C'], ['tRNA', 't']], [['CDS', 'A'], ['CDS', 'D']]], [ruleLine('^A$')], [[ruleRowOf('CDS', '^A$'), 'Y']], {
    rules: ['CDS ^A$ #ff0000 Y'], deleted: [], dormant: [], leaves: {},
    shown: [[['CDS', 'CDS'], ['tRNA', 'tRNA']], [[ruleRowOf('CDS', '^A$'), 'Y'], OTHER_PROTEINS]] }],
  ['batch_second_hidden', [[['CDS', 'C'], ['tRNA', 't']], [['CDS', 'A'], ['CDS', 'D']]], [ruleLine('^A$')], [['X', '', 'true']], {
    rules: ['CDS ^A$ #ff0000 X'], deleted: [['X', 'X']], dormant: [], leaves: { 'objects.legends.hidden_rows': ['X'] },
    shown: [[['CDS', 'CDS'], ['tRNA', 'tRNA']], [OTHER_PROTEINS]] }],
  ['batch_id', [[['CDS', 'A'], ['CDS', 'C']], [['CDS', 'B'], ['CDS', 'D']]], [ruleLine('^A$'), ruleLine('^B$')], [[ruleRowOf('CDS', '^B$'), 'Y']], {
    rules: ['CDS ^A$ #ff0000 X', 'CDS ^B$ #ff0000 Y'], deleted: [], dormant: [], leaves: {},
    shown: [[[ruleRowOf('CDS', '^A$'), 'X'], OTHER_PROTEINS], [[ruleRowOf('CDS', '^B$'), 'Y'], OTHER_PROTEINS]] }],
  ['star_batch_id', [[['CDS', 'C'], ['CDS', 'D']], [['tRNA', 'A'], ['CDS', 'A'], ['CDS', 'E']]], [STAR_A], [[starRow('tRNA'), 'Y']], {
    rules: ['tRNA ^A$ palette Y', '* ^A$ palette X'], deleted: [], dormant: [], leaves: {},
    shown: [[['CDS', 'CDS']], [[ruleRowOf('tRNA', '^A$'), 'Y'], [starRow('CDS'), 'X'], OTHER_PROTEINS]] }],
  ['star_batch_both', [[['tRNA', 'A'], ['CDS', 'C']], [['tRNA', 'A'], ['CDS', 'A']]], [STAR_A], [[starRow('tRNA'), 'Y'], [starRow('CDS'), '', 'true']], {
    rules: ['tRNA ^A$ palette Y', '* ^A$ palette X'], deleted: [[starRow('CDS'), starRow('CDS')]], dormant: [],
    leaves: { 'objects.legends.hidden_rows': [starRow('CDS')] },
    shown: [[[ruleRowOf('tRNA', '^A$'), 'Y'], ['CDS', 'CDS']], [[ruleRowOf('tRNA', '^A$'), 'Y']]] }],
  ['batch_type_rule', [[['CDS', 'A'], ['CDS', 'C']], [['tRNA', 't'], ['CDS', 'D']]], [ruleLine('^A$', 'tRNA')], [['tRNA', 'Y']], {
    rules: ['CDS ^A$ #ff0000 tRNA'], deleted: [], dormant: [['tRNA', 'Y']], leaves: { 'objects.legends.row_names': [['tRNA', 'Y']] },
    shown: [[[ruleRowOf('CDS', '^A$'), 'Y'], OTHER_PROTEINS], [['tRNA', 'Y'], ['CDS', 'CDS']]] }]
])) {
  test(`a CLI Session's Legend edits of a row only another Result of a batch draws stay at Load (${name})`, async () => {
    const { displayedLegendRows, withTreeSerializer } = await import('./helpers/displayed-legend-rows.mjs');
    const session = await loadCliRuleRowNames(`gbdraw-batch-only-row-${name}-`, records, rules, rows);
    await withTreeSerializer(async () => load(session));
    const drawing = state.activeDrawing();
    const { rules: loaded, deleted, dormant, leaves } = ruleRowNameState(drawing);
    const shownRows = async () => (await displayedLegendRows(state, drawing, { withShown: true })).shown
      .filter(([, , , , , shown]) => shown).map(([key, shownName]) => [key, shownName]);
    const shown = [await shownRows()];
    state.selectedResultIndex.value = 1;
    shown.push(await shownRows());
    state.selectedResultIndex.value = 0;
    assert.deepEqual({ rules: loaded, deleted, dormant, leaves, shown }, expected);
  });
}

// D-106 addendum 4 (1): after Load, a rule row's name is its rule's caption, and the figure shows it: Python wrote the
// row with the rule's old caption (`data-legend-name`), and the live compile names a rule row by its rule's caption
// where Python wrote another name, so a Legend edit of another row, its Undo and the show of another Result of a batch
// keep the name (it used to return to Python's written name). Each case: the CLI's rules and `--legend_rows`, the
// figure's rule rows as [key, name, shown] after Load, after a delete of the "other proteins" row and after its Undo.
const RULE_ND1 = 'rule:["CDS","product","^NADH dehydrogenase subunit 1$"]';
const RULE_ND2 = 'rule:["CDS","product","^NADH dehydrogenase subunit 2$"]';
const ruleRowNamesShown = async (name, rules, rows, { batch = false } = {}) => {
  const directory = await makeTempDir(`gbdraw-rule-row-shown-${name}-`);
  const options = { cwd: process.cwd(), env: { ...process.env, PYTHONPATH: process.cwd() }, stdio: 'pipe', timeout: 600_000 };
  const genbank = readFileSync('tests/test_inputs/HmmtDNA.gbk', 'utf8');
  const records = path.join(directory, 'records.gbk');
  writeFileSync(records, batch ? genbank + genbank.replaceAll('NC_012920', 'NC_999999') : genbank);
  const table = path.join(directory, 'rules.tsv');
  writeFileSync(table, [...rules, ''].join('\n'));
  const named = path.join(directory, 'rows.tsv');
  writeFileSync(named, ['key\tname\thidden\tposition', ...rows, ''].join('\n'));
  const saved = path.join(directory, 'cli.gbdraw');
  execFileSync('python', ['-m', 'gbdraw.cli', 'circular', '--gbk', records, '-o', path.join(directory, 'cli'), '-f', 'svg', '-t', table,
    '--legend_rows', named, '--session_output', saved], options);
  const { displayedLegendRows, withTreeSerializer } = await import('./helpers/displayed-legend-rows.mjs');
  await withTreeSerializer(async () => load(await readSavedSession(new Blob([readFileSync(saved)]))));
  const drawing = state.activeDrawing();
  const ruleRows = async () => (await displayedLegendRows(state, drawing, { withShown: true })).shown
    .filter(([key]) => key.startsWith('rule:')).map(([key, shownName, , , , shown]) => [key, shownName, shown]);
  /** @type {Record<string, unknown>} */
  const seen = { loaded: await ruleRows() };
  const [listed, deleted] = [drawing.legendEntries.value, drawing.deletedLegendEntries.value];
  const other = listed.find(({ originalCaption }) => originalCaption === 'other proteins');
  drawing.legendEntries.value = listed.filter((entry) => entry !== other);
  drawing.deletedLegendEntries.value = [...deleted, other];
  seen.deleted = await ruleRows();
  drawing.legendEntries.value = listed;
  drawing.deletedLegendEntries.value = deleted;
  seen.undone = await ruleRows();
  if (batch) {
    state.selectedResultIndex.value = 1;
    seen.second = await ruleRows();
    state.selectedResultIndex.value = 0;
  }
  return { drawing, seen };
};

test('a CLI Session\'s Legend name of a color-rule row stays in the figure through another row\'s delete and its Undo (D-106)', async () => {
  const { drawing, seen } = await ruleRowNamesShown('one', ['CDS\tproduct\t^NADH dehydrogenase subunit 1$\t#ff0000\tX'], [`${RULE_ND1}\tY\t\t`]);
  assert.deepEqual(drawing.manualSpecificRules.map(({ cap }) => cap), ['Y']);
  const named = [[RULE_ND1, 'Y', true]];
  assert.deepEqual(seen, { loaded: named, deleted: named, undone: named });
});

test('a CLI Session\'s Legend name of one of two rule rows of one name and color draws as its rule\'s caption (D-106)', async () => {
  const { drawing, seen } = await ruleRowNamesShown('a-only', ['CDS\tproduct\t^NADH dehydrogenase subunit 1$\t#ff0000\tX',
    'CDS\tproduct\t^NADH dehydrogenase subunit 2$\t#ff0000\tX'], [`${RULE_ND1}\tY\t\t`]);
  // The name lands on the row of its key alone: Generate draws the two rules' rows apart, "Y" and "X", as shown.
  assert.deepEqual(drawing.manualSpecificRules.map(({ cap }) => cap), ['Y', 'X']);
  const named = [[RULE_ND1, 'Y', true], [RULE_ND2, 'X', true]];
  assert.deepEqual(seen, { loaded: named, deleted: named, undone: named });
});

test('a CLI Session\'s Legend name of a color-rule row shows on the second Result of a batch (D-106)', async () => {
  const { seen } = await ruleRowNamesShown('batch', ['CDS\tproduct\t^NADH dehydrogenase subunit 1$\t#ff0000\tX',
    'CDS\tproduct\t^NADH dehydrogenase subunit 2$\t#00aa00\tW'], ['X\tY\t\t'], { batch: true });
  assert.equal(state.results.value.length, 2, 'the CLI draws a Result per record');
  const named = [[RULE_ND1, 'Y', true], [RULE_ND2, 'W', true]];
  assert.deepEqual(seen, { loaded: named, deleted: named, undone: named, second: named });
});

// D-106 addendum 5: the commit of a whole-row rename of a drawn rule row (its rule's caption only; the row keeps its
// key) shows the Legend structure with no row added or retired (rule-actions.js `recaptionsRule`), and the shared
// compile names the row by the caption at once. That show keeps a row an earlier rule commit showed before Python
// draws it: such a row is the rules' (`SPECIFIC_COLOR_FILE_OWNER`), and the show removes the editor's rows only.
test('a rule commit that renames a drawn rule row shows the name at once and keeps a rule row not drawn yet (D-106)', async () => {
  const directory = await makeTempDir('gbdraw-rule-row-recaption-');
  const options = { cwd: process.cwd(), env: { ...process.env, PYTHONPATH: process.cwd() }, stdio: 'pipe', timeout: 600_000 };
  const table = path.join(directory, 'rules.tsv');
  writeFileSync(table, ['CDS\tproduct\t^NADH dehydrogenase subunit 1$\t#ff0000\tX', ''].join('\n'));
  const saved = path.join(directory, 'cli.gbdraw');
  execFileSync('python', ['-m', 'gbdraw.cli', 'circular', '--gbk', 'tests/test_inputs/HmmtDNA.gbk', '-o', path.join(directory, 'cli'),
    '-f', 'svg', '-t', table, '--session_output', saved], options);
  const { legendRowsOf, showOnResult, shownResultSvg, withTreeSerializer } = await import('./helpers/displayed-legend-rows.mjs');
  const { LIVE_EDIT_DOMAINS } = await import('../../gbdraw/web/js/app/candidate-render.js');
  const { replaceColorRules } = await import('../../gbdraw/web/js/services/drawing/color-rules.js');
  const { SPECIFIC_COLOR_FILE_OWNER } = await import('../../gbdraw/web/js/services/legend-svg.js');
  await withTreeSerializer(async () => load(await readSavedSession(new Blob([readFileSync(saved)]))));
  const drawing = state.activeDrawing();
  const svg = shownResultSvg(state);
  // The figure's rule rows by key (the test lays out no Legend): [key, name, shown].
  const ruleRows = async () => (await legendRowsOf(svg, { withShown: true }))
    .filter(([key]) => key.startsWith('rule:')).map(([key, name, , , , shown]) => [key, name, shown])
    .sort(([a], [b]) => a.localeCompare(b));
  const fills = LIVE_EDIT_DOMAINS.fills;
  const structure = [...fills, ...LIVE_EDIT_DOMAINS.legendStructure];
  // An earlier rule commit: a rule for ND2, whose row the commit shows before Python draws it.
  const [nd1] = drawing.manualSpecificRules;
  replaceColorRules(drawing.slices.colorRules, [nd1, { feat: 'CDS', qual: 'product', val: '^NADH dehydrogenase subunit 2$', color: '#00aa00', cap: 'W' }], [nd1]);
  await showOnResult(state, drawing, svg, { domains: structure, ruleRows: { add: [{ caption: RULE_ND2, name: 'W', color: '#00aa00' }], retire: [] } });
  assert.deepEqual(await ruleRows(), [[RULE_ND1, 'X', true], [RULE_ND2, 'W', true]], 'the commit shows the new rule\'s row');
  assert.equal([...svg.querySelectorAll('g[data-legend-key]')].find((row) => row.getAttribute('data-legend-key') === RULE_ND2)
    .getAttribute('data-legend-owner'), SPECIFIC_COLOR_FILE_OWNER, 'the rules own the row until Python draws it');
  // The rename: ND1's rule takes the caption "Renamed" in place, as the commit writes it.
  replaceColorRules(drawing.slices.colorRules, [{ ...nd1, cap: 'Renamed' }, drawing.manualSpecificRules[1]], drawing.manualSpecificRules);
  await showOnResult(state, drawing, svg, { domains: fills });
  assert.deepEqual(await ruleRows(), [[RULE_ND1, 'X', true], [RULE_ND2, 'W', true]], 'a show of the fills alone keeps Python\'s name');
  await showOnResult(state, drawing, svg, { domains: structure, ruleRows: { add: [], retire: [] } });
  assert.deepEqual(await ruleRows(), [[RULE_ND1, 'Renamed', true], [RULE_ND2, 'W', true]],
    'the commit\'s show names the row by its rule\'s caption and keeps the row not drawn yet');
  // OV-4871 (D-113): the name is the row's `data-legend-name` and its text, and the row keeps its key, the rule's id, as
  // Generate draws it; Python's name stays as a record, the export strips it, and a show that names the row as Python
  // did (the caption back at "X") returns Python's name from the record.
  const { drawnLegendRowName } = await import('../../gbdraw/web/js/services/legend-svg.js');
  const { stripResultBaseAttributes } = await import('../../gbdraw/web/js/services/result-paint-bases.js');
  const { serializeSvgTree } = await import('../../tools/svg-dom.mjs');
  const nd1Row = () => [...svg.querySelectorAll('g[data-legend-key]')]
    .find((row) => (row.getAttribute('data-gbdraw-base-data-legend-key') ?? row.getAttribute('data-legend-key')) === RULE_ND1);
  const nd1Facts = () => [...['data-legend-key', 'data-legend-name', 'data-gbdraw-base-data-legend-key', 'data-gbdraw-base-data-legend-name']
    .map((name) => nd1Row().getAttribute(name)), drawnLegendRowName(nd1Row())];
  assert.deepEqual(nd1Facts(), [RULE_ND1, 'Renamed', null, 'X', 'Renamed'], 'the row keeps its key and shows the name');
  await showOnResult(state, drawing, svg, { domains: structure, ruleRows: { add: [], retire: [] } });
  assert.deepEqual(nd1Facts(), [RULE_ND1, 'Renamed', null, 'X', 'Renamed'], 'a later show reads Python\'s name from its record');
  // A copy (the SVG DOM's deep clone of a root is the root itself).
  const exported = new globalThis.DOMParser().parseFromString(serializeSvgTree(svg), 'image/svg+xml').documentElement;
  stripResultBaseAttributes(exported);
  assert.doesNotMatch(serializeSvgTree(exported), /data-gbdraw-base-/, 'the exported figure carries no record');
  replaceColorRules(drawing.slices.colorRules, [{ ...nd1, cap: 'X' }, drawing.manualSpecificRules[1]], drawing.manualSpecificRules);
  await showOnResult(state, drawing, svg, { domains: structure, ruleRows: { add: [], retire: [] } });
  assert.deepEqual(nd1Facts(), [RULE_ND1, 'X', null, null, 'X'], 'Python\'s name returns from its record');
});

// OV-4560 on a drawing Load does not open: its saved Result set is keyed as the opened drawing's is, over Python's rows
// of each of its Results read from their SVG. A rule saved as "GC content [#a1a1a1]" in the GC content row's fill is
// drawn in the block stroke, the GC content row without a line, so the rename saved under the rule row's key stays
// on it; rows without their line made the GC content row look like the rule's own row, and the rename moved to it.
test('a Session 51 Load keeps a saved rule row named like a track row on the rule\'s row in a drawing it does not open', async () => {
  const session = v49Session('drawings-circular-linear');
  const circular = session.drawings.find((entry) => entry.id === 'circular');
  assert.notEqual(session.ui.activeDrawingId, 'circular', 'Load does not open the drawing');
  const ruleRow = 'GC content [#a1a1a1]';
  circular.config.rules = [{ feat: 'CDS', qual: 'product', val: '^NADH dehydrogenase subunit 1$', color: '#a1a1a1', cap: ruleRow }];
  const [result] = circular.results;
  // Python's rule row: the CDS row's swatch and text, in the rule's caption and color, before the GC content row.
  const cdsRow = /<g data-legend-key="CDS">.*?<\/g>/s.exec(result.content)[0];
  const ruleRowSvg = cdsRow.replace('data-legend-key="CDS"', `data-legend-key="${ruleRow}"`).replace('fill="#54bcf8"', 'fill="#a1a1a1"')
    .replace('>CDS</text>', `>${ruleRow}</text>`);
  assert.match(ruleRowSvg, /fill="#a1a1a1" stroke="gray"/, 'the rule row has the block stroke');
  result.content = result.content.replace('<g data-legend-key="GC content">', `${ruleRowSvg}<g data-legend-key="GC content">`);
  assert.match(result.content, /data-legend-key="GC content"><path [^>]*stroke="none"/, 'the GC content row has no line');
  const order = ['tRNA', 'rRNA', 'CDS', ruleRow, 'GC content', 'GC skew (+)', 'GC skew (-)'];
  circular.editorState = { ...circular.editorState, legend: {
    originalOrder: order,
    originalColors: { tRNA: '#e8b441', rRNA: '#71ee7d', CDS: '#54bcf8', [ruleRow]: '#a1a1a1', 'GC content': '#a1a1a1', 'GC skew (+)': '#6dded3', 'GC skew (-)': '#ad72e3' },
    entries: order.map((caption) => ({ caption: caption === ruleRow ? 'Respiratory chain I' : caption, originalCaption: caption, featureIds: [] })),
    orderEdited: false, deletedEntries: [], colorOverrides: {}, strokeOverrides: {}, addedCaptions: []
  } };
  const loaded = await load(session);
  assert.deepEqual(loaded.repairs.map(({ code, path: at }) => `${code} ${at}`).filter((row) => row.includes('legend')), []);
  assert.deepEqual(state.drawingOf('circular').legendEntries.value
    .filter(({ originalCaption }) => originalCaption.startsWith('GC content'))
    .map(({ originalCaption, caption }) => [originalCaption, caption]),
  [[ruleRow, 'Respiratory chain I'], ['GC content', 'GC content']]);
});

// Load reads Python's rows of a saved Result from its SVG only to key a rule caption it reads otherwise than saved (F2,
// a caption with its own color ID; the OV-4560 cases need them): a Load of rules read as saved parses no Result more
// than a Load without rules.
test('a Session 51 Load whose saved rule captions read as saved parses no Result for Python\'s rows', async () => {
  const FakeParser = globalThis.DOMParser;
  /** @param {boolean} withRule */
  const parsesOf = async (withRule) => {
    const session = v49Session('drawings-circular-linear');
    // The Circular drawing's own draft holds the rule (the Linear drawing's draft is its request).
    if (withRule) session.drawings[0].config.rules = [{ feat: 'CDS', qual: 'product', val: '.', color: '#123456', cap: 'Proteins' }];
    let parses = 0;
    globalThis.DOMParser = class extends FakeParser {
      /** @param {string} content @param {string} type */
      parseFromString(content, type) {
        if (session.drawings.some((entry) => entry.results.some((result) => result.content === content))) parses += 1;
        return super.parseFromString(content, type);
      }
    };
    try {
      await load(session);
    } finally {
      globalThis.DOMParser = FakeParser;
    }
    return parses;
  };
  assert.equal(await parsesOf(true), await parsesOf(false));
});

// The Circular drawing's saved Legend edit renames its CDS row to Genes, so Load applies an edit plan to its Result.
/** @param {Record<string, any>} circular The drawing's entry of a Session 51. */
const withSavedCdsRename = (circular) => {
  const order = ['tRNA', 'rRNA', 'CDS', 'GC content', 'GC skew (+)', 'GC skew (-)'];
  circular.editorState = { ...circular.editorState, legend: {
    originalOrder: order,
    originalColors: { tRNA: '#e8b441', rRNA: '#71ee7d', CDS: '#54bcf8', 'GC content': '#a1a1a1', 'GC skew (+)': '#6dded3', 'GC skew (-)': '#ad72e3' },
    entries: order.map((caption) => ({ caption: caption === 'CDS' ? 'Genes' : caption, originalCaption: caption, featureIds: [] })),
    orderEdited: false, deletedEntries: [], colorOverrides: {}, strokeOverrides: {}, addedCaptions: []
  } };
};

// OV-4563 (A20, E-OD16) on a drawing Load does not open: a Result whose SVG is not well-formed XML (Chromium refuses it)
// and whose saved Legend edit Load applies to it drops that drawing's Result set with its row; the Load and the drawing
// load.
test('a Session 51 Load drops and lists the Result set of a drawing it does not open whose Result SVG is malformed', async () => {
  const session = v49Session('drawings-circular-linear');
  const index = session.drawings.findIndex((entry) => entry.id === 'circular');
  const circular = session.drawings[index];
  assert.notEqual(session.ui.activeDrawingId, 'circular', 'Load does not open the drawing');
  withSavedCdsRename(circular);
  const loadedAsSaved = await load(structuredClone(session));
  assert.deepEqual(rowsAt(loadedAsSaved, 'results'), []);
  assert.equal(state.drawingOf('circular').legendEntries.value.find(({ originalCaption }) => originalCaption === 'CDS')?.caption, 'Genes',
    'the saved Legend edit applies to the Result');
  circular.results[0].content = '<svg xmlns="http://www.w3.org/2000/svg"><g></svg>';
  const loaded = await load(session);
  // The drawing's set is dropped where the file holds it; the drawing stays (`readDrawingResultSetParts`).
  assert.deepEqual(loaded.repairs.map(({ code, path: at }) => `${code} ${at}`), [`session-part-dropped drawings[${index}]`]);
  assert.deepEqual(state.drawingTabs.value.map((tab) => tab.id), session.drawings.map((entry) => entry.id));
  assert.equal(state.activeDrawing().id, session.ui.activeDrawingId);
});

// OV-4563 on the drawing a Session 51 Load opens: its set is admitted as the committed one, and a Result admission
// refuses drops the set where the file holds it (`drawings[i].`, `setSources`), not at the top level, which a
// Session 51 does not have; the Load and the drawing load.
test('a Session 51 Load drops and lists the Result set of the drawing it opens whose Result SVG is malformed', async () => {
  const session = v49Session('drawings-circular-linear');
  const index = session.drawings.findIndex((entry) => entry.id === 'circular');
  const circular = session.drawings[index];
  session.ui.activeDrawingId = 'circular';
  withSavedCdsRename(circular);
  await load(structuredClone(session));
  assert.equal(state.drawingOf('circular').legendEntries.value.find(({ originalCaption }) => originalCaption === 'CDS')?.caption, 'Genes',
    'the saved Legend edit applies to the Result');
  circular.results[0].content = '<svg xmlns="http://www.w3.org/2000/svg"><g></svg>';
  const loaded = await load(session);
  assert.deepEqual(loaded.repairs.map(({ code, path: at }) => `${code} ${at}`), [`session-part-dropped drawings[${index}].results`]);
  assert.deepEqual(state.drawingTabs.value.map((tab) => tab.id), session.drawings.map((entry) => entry.id));
  assert.equal(state.activeDrawing().id, 'circular');
});

// RV10g F1 (OV-4872): Python lands each `--legend_rows` edit in every Result of a batch, each Result alone, so a Load
// keeps the edits of rows only another Result draws, and the next request sends them as the CLI did: (a) the shown
// Result draws no feature Legend (a record without features) and another Result draws the named rows; (c) an order of
// rows only Result 2 draws ((b), a numbered key, is pinned at the end of this file, D-118). Each case: records, rules,
// `--legend_rows`, and the expected state, request leaves and the rows [key, name] each Result shows.
for (const [name, records, rules, rows, expected] of /** @type {const} */ ([
  ['batch_first_empty_gc', [[], [['CDS', 'A'], ['CDS', 'D']]], [ruleLine('^A$')], [['X', 'Y'], ['other proteins', 'Rest']], {
    rules: ['CDS ^A$ #ff0000 Y'], deleted: [], dormant: [['other proteins', 'Rest']],
    leaves: { 'objects.legends.row_names': [['other proteins', 'Rest']] },
    shown: [[], [[ruleRowOf('CDS', '^A$'), 'Y'], ['other proteins', 'Rest']]] }],
  ['batch_second_order', [[['CDS', 'C'], ['tRNA', 't']], [['CDS', 'A'], ['CDS', 'D']]], [ruleLine('^A$')],
    [['other proteins', '', '', '1'], [ruleRowOf('CDS', '^A$'), '', '', '2']], {
      rules: ['CDS ^A$ #ff0000 X'], deleted: [], dormant: [],
      leaves: { 'objects.legends.row_order': ['other proteins', ruleRowOf('CDS', '^A$'), 'CDS', 'tRNA'] },
      shown: [[['CDS', 'CDS'], ['tRNA', 'tRNA']], [OTHER_PROTEINS, [ruleRowOf('CDS', '^A$'), 'X']]] }]
])) {
  test(`a CLI Session's Legend edits that Python landed in each Result of a batch alone stay at Load and in the request (${name})`, async () => {
    const { displayedLegendRows, withTreeSerializer } = await import('./helpers/displayed-legend-rows.mjs');
    const session = await loadCliRuleRowNames(`gbdraw-batch-each-result-${name}-`, records, rules, rows);
    await withTreeSerializer(async () => load(session));
    const drawing = state.activeDrawing();
    const { rules: loaded, deleted, dormant, leaves } = ruleRowNameState(drawing);
    const shownRows = async () => (await displayedLegendRows(state, drawing, { withShown: true })).shown
      .filter(([, , , , , shown]) => shown).map(([key, shownName]) => [key, shownName]);
    const shown = [];
    for (let at = 0; at < records.length; at += 1) {
      state.selectedResultIndex.value = at;
      shown.push(await shownRows());
    }
    state.selectedResultIndex.value = 0;
    assert.deepEqual({ rules: loaded, deleted, dormant, leaves, shown }, expected);
    assert.deepEqual(requestLegendEditLeaves(state, drawing), expected.leaves, 'the request after a switch back to Result 1 sends the same leaves');
  });
}

// RV10g F2 (OV-4873), F3, F5 (OV-4942), F8: the Load fold of a CLI Session's Legend names into the rules' captions
// keeps every other edit on the row Python drew it on and lets the later name of the `--legend_rows` list win on a
// row, so the next request, Generate and `gbdraw render --session` draw what the CLI drew (the CLI's rows are in the
// comments). star_hide_numbered_other: the hide of the numbered "X (2)" moves to the `*` rule's tRNA row, which the
// typed copy no longer numbers (CLI: Y, other proteins, other tRNAs, rRNA). numbered_then_written: the later written
// name wins on the row the numbered name named first (CLI: W (1), W (2)); written_then_numbered stays (CLI: Z, W).
// batch_type_id_after, batch_type_two_rules: a rule row whose own name the fold moved into its rule keeps the rule's
// caption, not the name of a type key that also landed on it (CLI: Z | Y, CDS; Y, Z | Y, CDS). star_hide_written_name_id,
// star_hide_numbered_self: a name keyed by the id of a row hidden under another key is read into the rule, and the
// hide stays on that row under its new id (CLI: other proteins, other tRNAs, rRNA; other proteins, X, other tRNAs,
// rRNA). Each case: records, rules, `--legend_rows`, the expected state, and the shown rows [key, name] of each Result
// (omitted where the live figure is owned elsewhere: the type's name on a rule row whose rule has another caption).
const RV10G_RULE_A = ruleRowOf('CDS', '^A$');
const RV10G_RULE_B = ruleRowOf('CDS', '^B$');
const RV10G_BATCH_TRNA = [[['CDS', 'A'], ['CDS', 'C']], [['tRNA', 't'], ['CDS', 'D']]];
for (const [name, records, rules, rows, expected] of /** @type {const} */ ([
  ['star_hide_numbered_other', MIXED, [STAR_A], [['X (2)', '', 'true'], [starRow('CDS'), 'Y']], {
    rules: ['CDS ^A$ palette Y', '* ^A$ palette X'],
    listed: [[RV10G_RULE_A, RV10G_RULE_A], OTHER_PROTEINS, ['other tRNAs', 'other tRNAs'], ['rRNA', 'rRNA']],
    deleted: [[starRow('tRNA'), starRow('tRNA')]], dormant: [], leaves: { 'objects.legends.hidden_rows': [starRow('tRNA')] },
    inventory: [RV10G_RULE_A, 'other proteins', starRow('tRNA'), 'other tRNAs', 'rRNA'],
    shown: [[[RV10G_RULE_A, 'Y'], OTHER_PROTEINS, ['other tRNAs', 'other tRNAs'], ['rRNA', 'rRNA']]] }],
  ['numbered_then_written', FOUR_CDS, [ruleLine('^A$'), ruleLine('^B$', 'X', '#00aa00')], [['X (1)', 'Z'], ['X', 'W']], {
    rules: ['CDS ^A$ #ff0000 W', 'CDS ^B$ #00aa00 W'],
    listed: [[RV10G_RULE_A, RV10G_RULE_A], [RV10G_RULE_B, RV10G_RULE_B], OTHER_PROTEINS], deleted: [], dormant: [], leaves: {},
    inventory: [RV10G_RULE_A, RV10G_RULE_B, 'other proteins'],
    shown: [[[RV10G_RULE_A, 'W (1)'], [RV10G_RULE_B, 'W (2)'], OTHER_PROTEINS]] }],
  ['written_then_numbered', FOUR_CDS, [ruleLine('^A$'), ruleLine('^B$', 'X', '#00aa00')], [['X', 'W'], ['X (1)', 'Z']], {
    rules: ['CDS ^A$ #ff0000 Z', 'CDS ^B$ #00aa00 W'],
    listed: [[RV10G_RULE_A, RV10G_RULE_A], [RV10G_RULE_B, RV10G_RULE_B], OTHER_PROTEINS], deleted: [], dormant: [], leaves: {},
    inventory: [RV10G_RULE_A, RV10G_RULE_B, 'other proteins'],
    shown: [[[RV10G_RULE_A, 'Z'], [RV10G_RULE_B, 'W'], OTHER_PROTEINS]] }],
  ['batch_type_id_after', RV10G_BATCH_TRNA, [ruleLine('^A$', 'tRNA')], [['tRNA', 'Y'], [RV10G_RULE_A, 'Z']], {
    rules: ['CDS ^A$ #ff0000 Z'], listed: [[RV10G_RULE_A, RV10G_RULE_A], OTHER_PROTEINS], deleted: [], dormant: [['tRNA', 'Y']],
    leaves: { 'objects.legends.row_names': [['tRNA', 'Y']] }, inventory: [RV10G_RULE_A, 'other proteins'] }],
  ['batch_type_two_rules', [[['CDS', 'A'], ['CDS', 'B'], ['CDS', 'C']], [['tRNA', 't'], ['CDS', 'D']]],
    [ruleLine('^A$', 'tRNA'), ruleLine('^B$', 'tRNA', '#00aa00')], [['tRNA', 'Y'], [RV10G_RULE_B, 'Z']], {
      rules: ['CDS ^A$ #ff0000 tRNA', 'CDS ^B$ #00aa00 Z'], listed: [[RV10G_RULE_A, RV10G_RULE_A], [RV10G_RULE_B, RV10G_RULE_B], OTHER_PROTEINS],
      deleted: [], dormant: [['tRNA', 'Y']], leaves: { 'objects.legends.row_names': [['tRNA', 'Y']] },
      inventory: [RV10G_RULE_A, RV10G_RULE_B, 'other proteins'] }],
  ['star_hide_written_name_id', MIXED, [STAR_A], [['X', '', 'true'], [starRow('CDS'), 'Y']], {
    rules: ['CDS ^A$ palette Y', '* ^A$ palette X'],
    listed: [OTHER_PROTEINS, ['other tRNAs', 'other tRNAs'], ['rRNA', 'rRNA']],
    deleted: [[RV10G_RULE_A, RV10G_RULE_A], [starRow('tRNA'), starRow('tRNA')]], dormant: [],
    leaves: { 'objects.legends.hidden_rows': [RV10G_RULE_A, starRow('tRNA')] },
    inventory: [RV10G_RULE_A, starRow('tRNA'), 'other proteins', 'other tRNAs', 'rRNA'],
    shown: [[OTHER_PROTEINS, ['other tRNAs', 'other tRNAs'], ['rRNA', 'rRNA']]] }],
  ['star_hide_numbered_self', MIXED, [STAR_A], [['X (1)', '', 'true'], [starRow('CDS'), 'Y']], {
    rules: ['CDS ^A$ palette Y', '* ^A$ palette X'],
    listed: [OTHER_PROTEINS, [starRow('tRNA'), starRow('tRNA')], ['other tRNAs', 'other tRNAs'], ['rRNA', 'rRNA']],
    deleted: [[RV10G_RULE_A, RV10G_RULE_A]], dormant: [], leaves: { 'objects.legends.hidden_rows': [RV10G_RULE_A] },
    inventory: [RV10G_RULE_A, 'other proteins', starRow('tRNA'), 'other tRNAs', 'rRNA'],
    shown: [[OTHER_PROTEINS, [starRow('tRNA'), 'X'], ['other tRNAs', 'other tRNAs'], ['rRNA', 'rRNA']]] }]
])) {
  test(`a CLI Session's Legend edits stay on the rows the CLI drew them on when Load folds a rule row's name (${name})`, async () => {
    const { displayedLegendRows, withTreeSerializer } = await import('./helpers/displayed-legend-rows.mjs');
    const session = await loadCliRuleRowNames(`gbdraw-rv10g-fold-${name}-`, records, rules, rows);
    await withTreeSerializer(async () => load(session));
    const drawing = state.activeDrawing();
    const { rules: loaded, listed, deleted, dormant, leaves } = ruleRowNameState(drawing);
    const shownRows = async () => (await displayedLegendRows(state, drawing, { withShown: true })).shown
      .filter(([, , , , , shown]) => shown).map(([key, shownName]) => [key, shownName]);
    const { shown: expectedShown, ...expectedState } = expected;
    assert.deepEqual({ rules: loaded, listed, deleted, dormant, leaves, inventory: [...state.originalLegendOrder.value] }, expectedState);
    if (expectedShown) assert.deepEqual([await shownRows()], expectedShown, 'the shown figure after Load draws what the CLI drew');
  });
}

// RV10g F4 (D-118, Owner F4=C): a `--legend_rows` key names or hides, in every Result of a batch, every row it lands on
// in any Result, by the row's identity. A key numbered by the name Python drew ("X (2)": rule B's row in Result 2,
// which also draws rule A's row X; Result 3 draws rule B's row alone as "X") lands on rule B's row in every Result, so
// Load holds its edit under that row's id, also when no name folds into a rule's caption, and the live figure of each
// Result, the request and the next Generate draw what the CLI drew (CLI: CDS | X, other proteins | other proteins for
// the hide). Each case: records, rules, `--legend_rows`, and the expected state, request leaves and the rows
// [key, name] each Result shows.
const F4_THREE = [[['CDS', 'C'], ['CDS', 'D']], [['CDS', 'A'], ['CDS', 'B'], ['CDS', 'D']], [['CDS', 'B'], ['CDS', 'D']]];
const F4_RULES = [ruleLine('^A$'), ruleLine('^B$', 'X', '#00aa00')];
for (const [name, rows, expected] of /** @type {const} */ ([
  ['batch_second_numbered_hidden', [['X (2)', '', 'true']], {
    rules: ['CDS ^A$ #ff0000 X', 'CDS ^B$ #00aa00 X'], deleted: [[RV10G_RULE_B, RV10G_RULE_B]], dormant: [],
    leaves: { 'objects.legends.hidden_rows': [RV10G_RULE_B] },
    shown: [[['CDS', 'CDS']], [[RV10G_RULE_A, 'X'], OTHER_PROTEINS], [OTHER_PROTEINS]] }],
  ['batch_second_numbered_hidden_self_named', [['X (2)', 'Y', 'true']], {
    rules: ['CDS ^A$ #ff0000 X', 'CDS ^B$ #00aa00 Y'], deleted: [[RV10G_RULE_B, RV10G_RULE_B]], dormant: [],
    leaves: { 'objects.legends.hidden_rows': [RV10G_RULE_B] },
    shown: [[['CDS', 'CDS']], [[RV10G_RULE_A, 'X'], OTHER_PROTEINS], [OTHER_PROTEINS]] }],
  ['batch_second_numbered', [['X (2)', 'Y']], {
    rules: ['CDS ^A$ #ff0000 X', 'CDS ^B$ #00aa00 Y'], deleted: [], dormant: [], leaves: {},
    shown: [[['CDS', 'CDS']], [[RV10G_RULE_A, 'X'], [RV10G_RULE_B, 'Y'], OTHER_PROTEINS], [[RV10G_RULE_B, 'Y'], OTHER_PROTEINS]] }]
])) {
  test(`a CLI Session's Legend edit keyed by a numbered name lands on its row in every Result of a batch (${name})`, async () => {
    const { displayedLegendRows, withTreeSerializer } = await import('./helpers/displayed-legend-rows.mjs');
    const session = await loadCliRuleRowNames(`gbdraw-rv10g-f4-${name}-`, F4_THREE, F4_RULES, rows);
    await withTreeSerializer(async () => load(session));
    const drawing = state.activeDrawing();
    const { rules: loaded, deleted, dormant, leaves } = ruleRowNameState(drawing);
    const shownByResult = async () => {
      const shown = [];
      for (let at = 0; at < F4_THREE.length; at += 1) {
        state.selectedResultIndex.value = at;
        shown.push((await displayedLegendRows(state, drawing, { withShown: true })).shown
          .filter(([, , , , , isShown]) => isShown).map(([key, shownName]) => [key, shownName]));
      }
      state.selectedResultIndex.value = 0;
      return shown;
    };
    assert.deepEqual({ rules: loaded, deleted, dormant, leaves, shown: await shownByResult() }, expected);
    assert.deepEqual(requestLegendEditLeaves(state, drawing), expected.leaves, 'the request after a switch back to Result 1 sends the same leaves');
    // A delete of another row (the type row CDS) and its Undo leave the edit on its row in every Result.
    const [listed, hiddenRows] = [drawing.legendEntries.value, drawing.deletedLegendEntries.value];
    const other = listed.find(({ originalCaption }) => originalCaption === 'CDS');
    assert.ok(other, 'Result 1 lists the CDS row');
    drawing.legendEntries.value = listed.filter((entry) => entry !== other);
    drawing.deletedLegendEntries.value = [...hiddenRows, other];
    // The CDS key hides the type's row in every Result, "other proteins" where rules color some of its features (CLI too).
    assert.deepEqual(await shownByResult(), expected.shown.map((rows) => rows.filter(([key]) => key !== 'CDS' && key !== 'other proteins')),
      'each Result after another row\'s delete');
    drawing.legendEntries.value = listed;
    drawing.deletedLegendEntries.value = hiddenRows;
    assert.deepEqual(await shownByResult(), expected.shown, 'each Result after another row\'s delete and its Undo');
    assert.deepEqual(requestLegendEditLeaves(state, drawing), expected.leaves, 'the request after the Undo');
  });
}

// RV10h H1 (OV-4941 rest, OV-4816): a drawing's Legend renames are the drawing's. Showing a Result that draws no Legend
// (the first record of the batch has no features) keeps the renames of the rows the Result shown before draws, as a
// Result that draws other rows keeps them, so the request, the next Generate and that Result shown again keep them.
// Load holds the CLI's `other proteins -> Rest` (its row only Result 2 draws); Result 2 is shown, its row renamed
// again in the Web ("W"), Result 1 shown, then Result 2.
test('a Legend rename of a row only another Result draws stays when a Result without a Legend is shown (OV-4941)', async () => {
  const { mountedResults, withTreeSerializer } = await import('./helpers/displayed-legend-rows.mjs');
  const session = await loadCliRuleRowNames('gbdraw-rv10h-h1-', [[], [['CDS', 'A'], ['CDS', 'D']]], [ruleLine('^A$')],
    [['X', 'Y'], ['other proteins', 'Rest']]);
  await withTreeSerializer(async () => load(session));
  const drawing = state.activeDrawing();
  const results = await mountedResults(state);
  await results.mountLoaded();
  const loadedLeaves = requestLegendEditLeaves(state, drawing);
  assert.deepEqual(loadedLeaves, { 'objects.legends.row_names': [['other proteins', 'Rest']] });
  await results.switchTo(1);
  assert.deepEqual(await results.shownRows(), [[RV10G_RULE_A, 'Y'], ['other proteins', 'Rest']], 'Result 2 after Load');
  await results.switchTo(0);
  assert.deepEqual(requestLegendEditLeaves(state, drawing), loadedLeaves, 'Result 1 shown again keeps the CLI\'s rename');
  await results.switchTo(1);
  assert.deepEqual(await results.shownRows(), [[RV10G_RULE_A, 'Y'], ['other proteins', 'Rest']], 'Result 2 shown again');
  drawing.legendEntries.value = drawing.legendEntries.value.map((entry) => (
    entry.originalCaption === 'other proteins' ? { ...entry, caption: 'W' } : entry));
  await results.switchTo(0);
  assert.deepEqual(requestLegendEditLeaves(state, drawing), { 'objects.legends.row_names': [['other proteins', 'W']] },
    'Result 1 shown keeps the Web\'s rename for the next Generate');
  await results.switchTo(1);
  assert.deepEqual(await results.shownRows(), [[RV10G_RULE_A, 'Y'], ['other proteins', 'W']], 'Result 2 shown after the rename');
  state.selectedResultIndex.value = 0;
});

// RV10h H3 (OV-4942 rest, D-106): a rule row's one name is its rule's caption. A CLI name keyed by a type (`tRNA -> Y`)
// that Python also landed on rule A's row, whose rule writes "tRNA", stays the type's name at Load and names rule A's
// row by its caption, live and in the request; Load names no rule row with it. So a Save and a second Load draw what
// the CLI drew, a new caption of rule A shows at once (the type's name no longer lands on it), and a rename of the type
// row in Result 2 lands on rule A's row in Result 1. CLI: Result 1 A "Y", B "Z"; Result 2 tRNA "Y".
const H3_RECORDS = [[['CDS', 'A'], ['CDS', 'B'], ['CDS', 'C']], [['tRNA', 't'], ['CDS', 'D']]];
const H3_CLI = [[[RV10G_RULE_A, 'Y'], [RV10G_RULE_B, 'Z'], OTHER_PROTEINS], [['tRNA', 'Y'], ['CDS', 'CDS']]];
const loadH3 = async (name) => {
  const { withTreeSerializer } = await import('./helpers/displayed-legend-rows.mjs');
  const session = await loadCliRuleRowNames(`gbdraw-rv10h-h3-${name}-`, H3_RECORDS,
    [ruleLine('^A$', 'tRNA'), ruleLine('^B$', 'tRNA', '#00aa00')], [['tRNA', 'Y'], [RV10G_RULE_B, 'Z']]);
  await withTreeSerializer(async () => load(session));
  return state.activeDrawing();
};
const shownH3 = async (drawing) => {
  const { displayedLegendRows } = await import('./helpers/displayed-legend-rows.mjs');
  const shown = [];
  for (let at = 0; at < H3_RECORDS.length; at += 1) {
    state.selectedResultIndex.value = at;
    shown.push((await displayedLegendRows(state, drawing, { withShown: true })).shown
      .filter(([, , , , , isShown]) => isShown).map(([key, shownName]) => [key, shownName]));
  }
  state.selectedResultIndex.value = 0;
  return shown;
};
const H3_LOADED = {
  rules: ['CDS ^A$ #ff0000 tRNA', 'CDS ^B$ #00aa00 Z'], listed: [[RV10G_RULE_A, RV10G_RULE_A], [RV10G_RULE_B, RV10G_RULE_B], OTHER_PROTEINS],
  dormant: [['tRNA', 'Y']], leaves: { 'objects.legends.row_names': [['tRNA', 'Y']] }, shown: H3_CLI
};
const h3State = async (drawing) => {
  const { rules, listed, dormant, leaves } = ruleRowNameState(drawing);
  return { rules, listed, dormant, leaves, shown: await shownH3(drawing) };
};

test('a CLI Session\'s type name Python landed on a rule row stays one carrier through a Save and a second Load (OV-4942)', async () => {
  const { withTreeSerializer } = await import('./helpers/displayed-legend-rows.mjs');
  const drawing = await loadH3('save');
  assert.deepEqual(await h3State(drawing), H3_LOADED, 'after Load');
  const saved = await exportSession('h3', { askChoice: async () => 'download' });
  assert.equal(saved.status, 'saved');
  await withTreeSerializer(async () => load(await readSavedSession(saved.blob)));
  assert.deepEqual(await h3State(state.activeDrawing()), H3_LOADED, 'after a Save and a second Load');
});

test('a new caption of a rule row a CLI type name landed on shows at once (OV-4942)', async () => {
  const drawing = await loadH3('caption');
  drawing.manualSpecificRules[0].cap = 'P';
  assert.deepEqual((await shownH3(drawing))[0], [[RV10G_RULE_A, 'P'], [RV10G_RULE_B, 'Z'], OTHER_PROTEINS]);
  assert.deepEqual(requestLegendEditLeaves(state, drawing), { 'objects.legends.row_names': [['tRNA', 'Y']] },
    'the next Generate draws rule A as "P" (the type\'s name lands on no row of that name in Result 1)');
});

test('a rename of a type row in one Result lands on the rule row of its name in another, after a CLI Load (OV-4942)', async () => {
  const { mountedResults } = await import('./helpers/displayed-legend-rows.mjs');
  const drawing = await loadH3('type');
  const results = await mountedResults(state);
  await results.mountLoaded();
  await results.switchTo(1);
  drawing.legendEntries.value = drawing.legendEntries.value.map((entry) => (entry.originalCaption === 'tRNA' ? { ...entry, caption: 'W' } : entry));
  assert.deepEqual(await results.shownRows(), [['tRNA', 'W'], ['CDS', 'CDS']], 'Result 2 after the rename');
  await results.switchTo(0);
  assert.deepEqual(await results.shownRows(), [[RV10G_RULE_A, 'W'], [RV10G_RULE_B, 'Z'], OTHER_PROTEINS], 'Result 1 shown');
  assert.deepEqual(requestLegendEditLeaves(state, drawing), { 'objects.legends.row_names': [['tRNA', 'W']] });
});
