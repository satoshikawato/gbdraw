// Two Linear File cards whose files have the same bytes stay two File cards after Save and Load (OV-3703). Save
// stores one resource for equal bytes, so each Linear row binding names its File card (`fileUid`); Load gives the
// rows of one card one file and each card its own source. What reads the File grouping then acts on one card:
// the card list, Move, Replace, Remove and the LOSAT job plan; and the request names one resource per card, as before
// Save (OV-3710). A Session without `fileUid` keeps the rule of one source per resource.
import assert from 'node:assert/strict';
import { test } from 'node:test';
import { execFileSync } from 'node:child_process';
import { readFileSync } from 'node:fs';
import { mkdir, readFile, rm, writeFile } from 'node:fs/promises';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { File } from 'node:buffer';
import { installSessionImportWorker } from './helpers/session-import-node.mjs';
import { makeTempDir } from './helpers/temp-dir.cjs';
import {
  gallerySessionDocument, readSavedSession, sessionLoadEvent, sessionLoadEventOfBytes
} from './helpers/session-documents.mjs';
import { validateWebConfigOverrides, pythonLegacySessionUpgrader } from './helpers/python-evaluator.mjs';
import { installFakeSvgDom } from './fake-svg-dom.mjs';
import { modeDrawing } from './helpers/drawing-state.mjs';
import { callerSession } from './helpers/session-caller.mjs';
import { sessionRollbackPort } from './helpers/session-rollback-port.mjs';

globalThis.window = {
  Vue: {
    ref: (value) => ({ value }), reactive: (value) => value,
    computed: (getter) => ({ get value() { return getter(); } }),
    nextTick: async () => {}
  },
  DOMPurify: { sanitize: (value) => value }
};
globalThis.document = { createElement: () => ({ click: () => {} }) };
installFakeSvgDom();
globalThis.File = File;
globalThis.alert = () => {};
installSessionImportWorker();
const { setLegacySessionUpgrader } = await import('../../gbdraw/web/js/services/legacy-session-upgrade.js');
setLegacySessionUpgrader(pythonLegacySessionUpgrader());
const sessionConfig = await import('../../gbdraw/web/js/services/config.js');
sessionConfig.setUnmanagedConfigOverrideValidator(async (payload) => ({ result: await validateWebConfigOverrides(payload) }));
const { transformLegacyResultSvg } = await import('../../gbdraw/web/js/app/app-setup.js');
const { state } = await import('../../gbdraw/web/js/state.js');
await (await import('./helpers/drawing-state.mjs')).addStartLinearDrawing();
const { createLinearSeq, sessionFilesOfKind } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
const { groupLinearSourceRecords, planLinearSourceRemoval, planLosatSourceJobs } = await import(
  '../../gbdraw/web/js/services/linear-sources.js'
);
const { createLinearSourceFileReplacement } = await import('../../gbdraw/web/js/app/linear-source-edits.js');
const { planLinearSourceRowMove } = await import('../../gbdraw/web/js/services/linear-record-layout.js');
const { webFileBindingFaults } = await import('../../gbdraw/web/js/services/session-resource-backing.js');
const { buildCanonicalRenderRequest, linearRecordCardIndexes } = await import('../../gbdraw/web/js/services/session-request.js');
const { resolveLinearComparisonPlan } = await import('../../gbdraw/web/js/services/linear-comparisons.js');
const { adoptRuntimeCanonicalSession } = await import('../../gbdraw/web/js/services/session-authority.js');
const { buildSessionDrawingResources } = await import('../../gbdraw/web/js/services/session-resources.js');
const { resourceIdOwnedBy } = await import('../../gbdraw/web/js/services/resource-payload-owner.js');
const { exportSession, importSession } = callerSession(sessionConfig, state, await sessionRollbackPort(state));
const { readOfDrawing } = (await import('../../gbdraw/web/js/services/artifact-slot.js')).createArtifactSlotStore();

const TWO_RECORDS = readFileSync(new URL('../fixtures/web_batch_two_records.gb', import.meta.url), 'utf8');
const LAMBDA = await gallerySessionDocument('lambda_basic_linear');
const linear = () => modeDrawing(state, 'linear');
const load = async (document) => {
  const loaded = await importSession(await sessionLoadEvent(document), { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
  assert.ok(['ok', 'legacy'].includes(loaded.status), JSON.stringify(loaded.error));
};
const save = async () => {
  const result = await exportSession('cards', { askChoice: async () => 'download' });
  assert.equal(result?.status, 'saved', JSON.stringify(result?.error ?? result));
  return readSavedSession(result.blob);
};
/** The Linear drawing's File cards, each as the uids of its rows. */
const cards = () => groupLinearSourceRecords(linear().linearSeqs).map(({ records }) => records.map(({ sequence }) => sequence.uid));
/** The Linear drawing's row bindings as Save wrote them. */
const linearBindings = (document) => document.drawings.find((drawing) => drawing.mode === 'linear').webFiles.bindings.linearSeqs;

/**
 * The Linear drawing with card A (its two records) and card B (one record), two files chosen separately with equal
 * bytes, named `x.gb` both unless `names` says otherwise; under one name Save stores one resource for them (it shares
 * a resource only between files of one name, OV-4123), and only `fileUid` tells the two cards apart.
 * @param {[string, string]} [names]
 */
const twoCardsOfEqualBytes = async ([nameA, nameB] = ['x.gb', 'x.gb']) => {
  await load(structuredClone(LAMBDA));
  const fileA = state.inputFiles.registerFile(new File([TWO_RECORDS], nameA, { type: 'text/plain', lastModified: 1000 }));
  const fileB = state.inputFiles.registerFile(new File([TWO_RECORDS], nameB, { type: 'text/plain', lastModified: 1000 }));
  linear().linearSeqs.splice(0, Infinity,
    createLinearSeq({ uid: 'card-a', gb: fileA, region_record_id: 'TESTA' }),
    createLinearSeq({ uid: 'card-a-2', gb: fileA, region_record_id: 'TESTB' }),
    createLinearSeq({ uid: 'card-b', gb: fileB, region_record_id: 'TESTA' }));
  assert.deepEqual(cards(), [['card-a', 'card-a-2'], ['card-b']]);
};

test('two File cards of equal bytes stay two after Save and Load', async () => {
  await twoCardsOfEqualBytes();
  const document = await save();
  const rows = linearBindings(document);
  assert.deepEqual(rows.map(({ fileUid }) => fileUid), ['card-a', 'card-a', 'card-b'], 'each row names its File card');
  assert.equal(new Set(rows.map(({ gb }) => gb.resourceId)).size, 1, 'equal bytes are stored once');
  await load(document);
  assert.deepEqual(cards(), [['card-a', 'card-a-2'], ['card-b']]);
  const [a, a2, b] = linear().linearSeqs;
  assert.equal(a.gb, a2.gb, 'the rows of one card share its file');
  assert.notEqual(a.gb.sourceId, b.gb.sourceId);
  // The page holds the stored bytes once: the History estimate counts the two cards' files as one payload.
  assert.equal(sessionConfig.inputFilePayload(state.inputFiles.fileOf(a.gb)), sessionConfig.inputFilePayload(state.inputFiles.fileOf(b.gb)));
  assert.deepEqual([a.gb.name, b.gb.name], ['x.gb', 'x.gb']);
  // A second Save of the loaded drawing writes the same cards.
  assert.deepEqual(linearBindings(await save()).map(({ fileUid }) => fileUid), ['card-a', 'card-a', 'card-b']);
});

test('two File cards of equal bytes and different names keep a resource each, and their names, after Save and Load', async () => {
  await twoCardsOfEqualBytes(['a.gb', 'b.gb']);
  const document = await save();
  const rows = linearBindings(document);
  assert.deepEqual(rows.map(({ fileUid }) => fileUid), ['card-a', 'card-a', 'card-b']);
  assert.equal(new Set(rows.map(({ gb }) => gb.resourceId)).size, 2, 'files of two names keep a resource each (OV-4123)');
  // Load reads two cards with their own files, also from rows without `fileUid` (a Session saved before it).
  for (const withoutFileUid of [false, true]) {
    const copy = structuredClone(document);
    if (withoutFileUid) for (const row of linearBindings(copy)) delete row.fileUid;
    await load(copy);
    assert.deepEqual(cards(), [['card-a', 'card-a-2'], ['card-b']], `withoutFileUid=${withoutFileUid}`);
    assert.deepEqual(linear().linearSeqs.map(({ gb }) => gb.name), ['a.gb', 'a.gb', 'b.gb'], `withoutFileUid=${withoutFileUid}`);
  }
});

test('after Load, Move, Replace and Remove act on one card, and the LOSAT plan searches each card as its own file', async () => {
  await twoCardsOfEqualBytes();
  await load(await save());
  // Move (`planLinearSourceRowMove`): card B moves above card A, with its own rows.
  const move = planLinearSourceRowMove({
    sourceGroups: groupLinearSourceRecords(linear().linearSeqs), entries: linear().linearRecordRows, sourceIndex: 1, direction: -1
  });
  assert.equal(move.allowed, true, JSON.stringify(move));
  // Remove (`planLinearSourceRemoval`): card B alone.
  const removal = planLinearSourceRemoval({ sequences: linear().linearSeqs, sourceUid: 'card-b', intent: 'delete' });
  assert.equal(removal.allowed, true);
  assert.deepEqual(removal.allowed && removal.removedUids, ['card-b']);
  // The LOSAT job of a card A record against card B's record searches card B's file, not card A's other record
  // (the database per File).
  const { jobs } = planLosatSourceJobs({
    sequences: linear().linearSeqs, specs: [{ queryIndex: 0, subjectIndex: 2 }], buildArgs: () => []
  });
  assert.deepEqual(jobs.map(({ scope, queryIndexes, subjectIndexes }) => ({ scope, queryIndexes, subjectIndexes })),
    [{ scope: 'between-sources', queryIndexes: [0, 1], subjectIndexes: [2] }]);
  // Replace of card B's file keeps card A.
  const { replaceLinearSourceFile } = createLinearSourceFileReplacement({
    state, shownAction: (_mode, action) => action(linear()),
    pendingDiscoveryOf: () => ({ expansions: new Map(), uploads: new Set() }),
    applyLinearSeqMutation: (drawing, items) => { drawing.linearSeqs.splice(0, Infinity, ...items); },
    askLinearFileRemoval: () => { throw new Error('no question asked'); },
    sourceReplacementRetiresPresentation: () => false
  });
  replaceLinearSourceFile(linear(), 'card-b', 'gb', new File(['LOCUS other\n//\n'], 'c.gb'));
  assert.deepEqual(cards(), [['card-a', 'card-a-2'], ['card-b']]);
  assert.deepEqual(linear().linearSeqs.map(({ gb }) => gb.name), ['x.gb', 'x.gb', 'c.gb']);
});

test('the request after Load reads each File card from a resource of its own, as before Save', async () => {
  // The request builder that Generate and a draft Save share (`buildCanonicalRenderRequest` through
  // `projectDraftRequest`): Python reads each resource as one source file, so one resource for both cards would
  // make the two files one genome to its LOSAT planner (OV-3710).
  const sources = async () => {
    const { envelope, filesByResource } = await sessionConfig.projectDraftRequest(state, linear(), {
      linearRecordCatalog: null, recordDisplayRows: [], omittedAnnotationRecordKeys: [], readOfDrawing
    });
    const ids = envelope.renderRequest.records.map(({ source }) => source.resourceId);
    return { ids, names: [...new Set(ids)].map((id) => filesByResource.get(id)?.name) };
  };
  await twoCardsOfEqualBytes();
  const before = await sources();
  assert.equal(new Set(before.ids).size, 2, JSON.stringify(before));
  await load(await save());
  const after = await sources();
  assert.equal(after.ids[0], after.ids[1], 'the records of card A read one resource');
  assert.notEqual(after.ids[0], after.ids[2], JSON.stringify(after));
  assert.deepEqual(after.names, ['x.gb', 'x.gb']);
});

/** The committed Session a Linear Generate builds and adopts (run-analysis.js), without a comparison. */
const generateLinear = async () => {
  const drawing = linear();
  const comparisonPlanSnapshot = resolveLinearComparisonPlan({
    plan: { mode: 'none', defaultSource: 'losat', edges: [] }, sequences: drawing.linearSeqs,
    recordsOff: drawing.recordsOff, layout: [], losatProgram: 'blastn', blastpMode: 'orthogroup'
  });
  const filesData = await sessionConfig.serializeActiveRenderFiles(state, drawing);
  return adoptRuntimeCanonicalSession(buildCanonicalRenderRequest({ state, drawing, filesData, comparisonPlanSnapshot }));
};
/** The File card of each record of a committed Linear Session (`linearRecordCardIndexes`), or null. */
const committedCardIndexes = (committed) => linearRecordCardIndexes(
  committed.renderRequest,
  { linearSeqs: linear().linearSeqs, fileOf: (ref) => state.inputFiles.fileOf(ref) },
  committed.resources
);

test('Save after a Generate of two loaded cards of equal bytes binds each row to its own record\'s resource', async () => {
  // The loaded cards read one stored resource; Generate gives each card a resource of its own (OV-3710), and Save
  // binds each row to the resource its record reads, so Load matches each File card to its record (OV-3708).
  const fixture = readFileSync(new URL('../fixtures/sessions/web-linear-equal-file-cards.v51.gbdraw', import.meta.url));
  const loaded = await importSession(await sessionLoadEventOfBytes(fixture), { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
  assert.ok(['ok', 'legacy'].includes(loaded.status), JSON.stringify(loaded.error));
  const drawing = linear();
  const committed = await generateLinear();
  // Save Session's allocator, with the committed resource lookup Save passes it (config.js).
  const { written: [saved] } = await buildSessionDrawingResources(state, [{ drawing, committed }], resourceIdOwnedBy);
  const read = Object.fromEntries(saved.renderRequest.records.map(({ recordKey, source }) => [recordKey, source.resourceId]));
  const bound = Object.fromEntries(saved.webFiles.bindings.linearSeqs.map(({ uid, gb }) => [uid, gb.resourceId]));
  assert.deepEqual(bound, read);
  assert.equal(new Set(Object.values(bound)).size, 2, JSON.stringify(bound));
});

test('the positive fixture, a Web Save of two cards of equal bytes, loads as two File cards', async () => {
  const fixture = readFileSync(new URL('../fixtures/sessions/web-linear-equal-file-cards.v51.gbdraw', import.meta.url));
  const loaded = await importSession(await sessionLoadEventOfBytes(fixture), { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
  assert.ok(['ok', 'legacy'].includes(loaded.status), JSON.stringify(loaded.error));
  assert.equal(cards().length, 2);
  assert.deepEqual(linear().linearSeqs.map(({ gb }) => gb.name), ['a.gb', 'b.gb']);
});

/**
 * Whether the loaded Result still matches the File cards that draw it: each committed record has its card
 * (`committedLinearRecordCards`, which the record lengths and the wrap estimate read), and a record name edit applies
 * to the Result live (`committedSettingNotePredicate`, the Setting note's: no "waits for Generate").
 */
const resultMatchesCards = () => {
  const shown = state.drawingOf(state.generatedDrawingId.value);
  return {
    records: sessionConfig.committedLinearRecordCards(shown)?.length ?? null,
    recordEditsApply: sessionConfig.committedSettingNotePredicate()('records')
  };
};

test('a loaded Linear Result still matches its File card after Save and Load', async () => {
  await load(structuredClone(LAMBDA));
  assert.deepEqual(resultMatchesCards(), { records: 1, recordEditsApply: true });
  const document = await save();
  assert.deepEqual(linearBindings(document).map(({ fileUid }) => fileUid), ['record-1']);
  await load(document);
  assert.deepEqual(resultMatchesCards(), { records: 1, recordEditsApply: true });
  await load(await save());
  assert.deepEqual(resultMatchesCards(), { records: 1, recordEditsApply: true });
});

const ROOT = fileURLToPath(new URL('../..', import.meta.url));
/** The Session the CLI writes for `gbdraw linear --gbk <files>` (in a temporary folder, removed after). */
const cliLinearSession = async (files) => {
  const directory = await makeTempDir('gbdraw-cli-file-cards-');
  try {
    const output = path.join(directory, 'cli');
    execFileSync('python', ['-m', 'gbdraw.cli', 'linear', '--gbk', ...files, '-o', output, '-f', 'svg',
      '--session_output', `${output}.gbdraw`], { cwd: directory, env: { ...process.env, PYTHONPATH: ROOT }, stdio: 'pipe' });
    return await readFile(`${output}.gbdraw`);
  } finally {
    await rm(directory, { recursive: true, force: true });
  }
};
const loadBytes = async (bytes) => {
  const loaded = await importSession(await sessionLoadEventOfBytes(bytes), { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
  assert.ok(['ok', 'legacy'].includes(loaded.status), JSON.stringify(loaded.error));
};
const FORCED_LABEL = fileURLToPath(new URL('../fixtures/forced_label_underlay.gb', import.meta.url));

test('a CLI Session loads with its Result matched to its File cards, also after a Web Save and Load', async () => {
  // One --gbk file: one card. The same file given twice: two cards that read one stored resource, each drawing
  // its own record of it.
  for (const [files, cardCount] of [[[FORCED_LABEL], 1], [[FORCED_LABEL, FORCED_LABEL], 2]]) {
    await loadBytes(await cliLinearSession(files));
    assert.equal(cards().length, cardCount);
    assert.deepEqual(resultMatchesCards(), { records: cardCount, recordEditsApply: true }, JSON.stringify(files));
    await load(await save());
    assert.equal(cards().length, cardCount);
    assert.deepEqual(resultMatchesCards(), { records: cardCount, recordEditsApply: true }, JSON.stringify(files));
  }
});

test('two CLI files of equal bytes keep their Result matched to their two File cards, also after a Web Save and Load', async () => {
  // Two files with one name and equal bytes: the request reads one resource for each, and each row binding names
  // its own file's (OV-3708).
  const directory = await makeTempDir('gbdraw-equal-file-cards-');
  try {
    const bytes = await readFile(FORCED_LABEL);
    const files = ['a', 'b'].map((folder) => path.join(directory, folder, 'x.gb'));
    for (const file of files) {
      await mkdir(path.dirname(file));
      await writeFile(file, bytes);
    }
    await loadBytes(await cliLinearSession(files));
    assert.equal(cards().length, 2);
    assert.deepEqual(resultMatchesCards(), { records: 2, recordEditsApply: true });
    await load(await save());
    assert.equal(cards().length, 2);
    assert.deepEqual(resultMatchesCards(), { records: 2, recordEditsApply: true });
  } finally {
    await rm(directory, { recursive: true, force: true });
  }
});

test('CLI same file twice, Load, Generate: linearRecordCardIndexes [0,1], also for one name in two folders', async () => {
  // The views of both cards have the stored resource's name; each card's request file is still its own, so the
  // Result a Generate commits matches both cards (record name edits live, record lengths known).
  const directory = await makeTempDir('gbdraw-equal-file-cards-');
  try {
    const bytes = await readFile(FORCED_LABEL);
    const folders = ['a', 'b'].map((folder) => path.join(directory, folder, 'x.gb'));
    for (const file of folders) {
      await mkdir(path.dirname(file));
      await writeFile(file, bytes);
    }
    for (const files of [[folders[0], folders[0]], folders]) {
      await loadBytes(await cliLinearSession(files));
      // Generate after the Load, and again after a Web Save and Load (which stores the equal bytes once).
      for (const step of ['CLI Load', 'Web Save and Load']) {
        if (step !== 'CLI Load') await load(await save());
        assert.equal(cards().length, 2);
        const committed = await generateLinear();
        assert.deepEqual(committedCardIndexes(committed), [0, 1], `${step} ${JSON.stringify(files)}`);
        const owned = linear().linearSeqs.map(({ gb }) => resourceIdOwnedBy(committed.resources, state.inputFiles.fileOf(gb), 'genbank'));
        assert.equal(new Set(owned).size, 2, `${step} ${JSON.stringify(owned)}`);
      }
    }
  } finally {
    await rm(directory, { recursive: true, force: true });
  }
});

test('the records of one file read one file at every Load, whether the rows name their File card or not', async () => {
  // A CLI Session of one file of two records, loaded as written (its row names its File card, `fileUid`), with no
  // File card named (an older Save), and with no row bindings (the request's records alone). Each Load gives the two
  // rows one file, as the upload of that file does, so a Save and Load leaves the same files.
  const TWO_RECORDS_FILE = fileURLToPath(new URL('../fixtures/web_batch_two_records.gb', import.meta.url));
  const written = await readSavedSession(new Blob([await cliLinearSession([TWO_RECORDS_FILE])]));
  const linearFiles = (document) => document.drawings.find((drawing) => drawing.mode === 'linear').webFiles.bindings;
  const readings = {
    'as written': () => {},
    'rows name no File card': (document) => linearBindings(document).forEach((row) => { delete row.fileUid; }),
    'no row bindings': (document) => { delete linearFiles(document).linearSeqs; }
  };
  /** How many files the rows read, of how many rows, and how many the list of this Session's files offers. */
  const filesOfRows = () => {
    const fileIds = linear().linearSeqs.map(({ gb }) => gb?.fileId);
    return `${new Set(fileIds).size} of ${fileIds.length}, listed ${sessionFilesOfKind(state, 'genbank').length}`;
  };
  const read = {};
  for (const [reading, edit] of Object.entries(readings)) {
    const document = structuredClone(written);
    edit(document);
    await load(document);
    const loaded = filesOfRows();
    await load(await save());
    read[reading] = { loaded, 'after Save and Load': filesOfRows() };
  }
  const oneFile = { loaded: '1 of 2, listed 1', 'after Save and Load': '1 of 2, listed 1' };
  assert.deepEqual(read, Object.fromEntries(Object.keys(readings).map((reading) => [reading, oneFile])));
});

test('a Session whose rows name no File card keeps one source per resource', async () => {
  await twoCardsOfEqualBytes();
  const document = await save();
  linearBindings(document).forEach((row) => { delete row.fileUid; });
  await load(document);
  assert.deepEqual(cards(), [['card-a', 'card-a-2', 'card-b']]);
  // The rows of that one card read one file.
  const [a, a2, b] = linear().linearSeqs;
  assert.equal(a.gb, a2.gb);
  assert.equal(a.gb, b.gb);
});

// The values Python's reader accepts and refuses too (tests/test_session_linear_file_cards.py).
const FILE_UID_VECTORS = JSON.parse(readFileSync(new URL('../fixtures/linear-file-uid-vectors.json', import.meta.url), 'utf8'));

test('a File card name that is no non-empty string is dropped from its row', async () => {
  await twoCardsOfEqualBytes();
  const document = await save();
  const drawing = document.drawings.find(({ mode }) => mode === 'linear');
  const bindings = drawing.webFiles.bindings;
  for (const { case: label, fileUid } of FILE_UID_VECTORS.refused) {
    bindings.linearSeqs[0].fileUid = fileUid;
    assert.deepEqual(webFileBindingFaults(drawing.webFiles, document.resources, 'linearSeqs'),
      [{ at: ['linearSeqs', 0, 'fileUid'], field: true }], label);
  }
  for (const { case: label, fileUid } of FILE_UID_VECTORS.accepted) {
    bindings.linearSeqs[0].fileUid = fileUid;
    assert.deepEqual(webFileBindingFaults(drawing.webFiles, document.resources, 'linearSeqs'), [], label);
  }
  delete bindings.linearSeqs[0].fileUid;
  assert.deepEqual(webFileBindingFaults(drawing.webFiles, document.resources, 'linearSeqs'), [], 'left out');
});
