// The Linear Add files writer (`addLinearSourceFiles`, app/linear-source-edits.js;
// Owner F3=B, 2026-12-24) and the Linear File card's Remove
// (`requestLinearSourceRemoval`). One pick, drop or Session-file choice is one
// History step `Add File`: its files become new Files at the end of the list,
// one per file, a GFF3 file and its FASTA paired by file-name stem, a file of
// this Session in the slot of the kind it is bound as. When the list is only
// the blank File 1, the new Files take its place, so Undo brings the blank
// File 1 back; a blank File among others stays. Each new File waits for its
// records. A blank File's Remove takes it at once unless it is the only File;
// any other File's Remove opens the File removal dialog. The real record-row
// transition runs; History is a fake that counts steps and keeps the rows
// before each one. tests/web/linear-add-files.playwright.spec.js runs the zone
// in the browser.
import assert from 'node:assert/strict';
import { test } from 'node:test';
import { File } from 'node:buffer';
import { installFakeSvgDom } from './fake-svg-dom.mjs';

globalThis.window = {
  Vue: {
    ref: (value) => ({ value }), reactive: (value) => value,
    computed: (getter) => ({ get value() { return getter(); } }),
    nextTick: async () => {}
  },
  DOMPurify: { sanitize: (value) => value }
};
globalThis.document = {
  createElement: () => ({ click: () => {} }),
  querySelector: () => null,
  querySelectorAll: () => []
};
installFakeSvgDom();
globalThis.File = File;
const { state, createDrawingState } = await import('../../gbdraw/web/js/state.js');
const { bindLinearSeqFile } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
const { groupLinearSourceRecords } = await import('../../gbdraw/web/js/services/linear-sources.js');
const {
  adoptCurrentSessionResources, createSessionResourceFileView
} = await import('../../gbdraw/web/js/services/session-resource-backing.js');
const {
  createLinearSourceEdits, createLinearSourceFileReplacement, createLinearSourceRemovalDialog
} = await import('../../gbdraw/web/js/app/linear-source-edits.js');

const file = (name) => new File([`content of ${name}`], name, { type: 'text/plain' });
const SLOTS = ['gb', 'gff', 'fasta'];
/** The files of each row, by slot: what a File card shows. */
const rowsOf = (seqs) => seqs.map((seq) => Object.fromEntries(SLOTS.filter((slot) => seq[slot]).map((slot) => [slot, seq[slot].name])));

/**
 * The writers of one Linear drawing with the app's record-row transition. `bindings` is what `state` gives the
 * writer: the Session's files and drawings (the shown drawing alone unless a test adds another).
 */
const linearEdits = (name, { bindings = null } = {}) => {
  const drawing = createDrawingState(name, 'linear');
  const steps = [];
  const pending = { expansions: new Map(), uploads: new Set() };
  const through = (_drawing, change) => change();
  const runUndoable = async (label, fn) => {
    steps.push({ label, before: rowsOf(drawing.linearSeqs), beforeUids: drawing.linearSeqs.map((seq) => seq.uid) });
    return fn();
  };
  const shownAction = (_mode, action) => action(drawing);
  const { applyLinearSeqMutation, addLinearSeq, removeLinearSource } = createLinearSourceEdits({
    sessionOperationAvailability: () => null, shownAction, retireLegendStylesOfUnnamedCaptions: through,
    changeLinearDepthSources: through, linearDepthSourceLoss: () => null, changeRecordSources: through,
    askingStackPorts: () => { throw new Error('no question asked'); }, pendingDiscoveryOf: () => pending,
    replaceLinearComparisonPlan: () => {}, invalidateLinearComparisonArtifacts: () => {}, linearReorderNotice: { value: '' },
    retainAlignmentForStableReorder: () => {}, clearAlignmentForMutation: () => {}, rebindAnnotationRecords: () => {},
    discoverDrawingRecords: async () => {}
  });
  const { addLinearSourceFiles } = createLinearSourceFileReplacement({
    state: bindings ?? { inputFiles: state.inputFiles, drawingList: () => [drawing] },
    shownAction, runUndoable, pendingDiscoveryOf: () => pending, applyLinearSeqMutation,
    askLinearFileRemoval: () => null, sourceReplacementRetiresPresentation: () => false
  });
  const dialog = { open: false, sourceUid: '', origin: '' };
  const { requestLinearSourceRemoval } = createLinearSourceRemovalDialog({
    linearSourceGroups: { get value() { return groupLinearSourceRecords(drawing.linearSeqs); } },
    linearSourceRemovalDialog: dialog, linearSourceRemovalReturnFocus: { value: null },
    sessionOperationAvailability: () => null, shownDrawingOfMode: () => drawing, runUndoable, removeLinearSource,
    askLinearFileRemoval: () => null
  });
  const groups = () => groupLinearSourceRecords(drawing.linearSeqs);
  return { drawing, steps, pending, dialog, addLinearSeq, addLinearSourceFiles, requestLinearSourceRemoval, groups };
};

test('files added to the blank File 1 take its place, in one step whose Undo brings the blank File 1 back', async () => {
  const { drawing, steps, pending, addLinearSourceFiles } = linearEdits('linear-add-replace');
  assert.deepEqual(rowsOf(drawing.linearSeqs), [{}]);
  const blankUid = drawing.linearSeqs[0].uid;
  await addLinearSourceFiles([file('b.gb'), file('a.gb')]);
  // The files' own order, one File each.
  assert.deepEqual(rowsOf(drawing.linearSeqs), [{ gb: 'b.gb' }, { gb: 'a.gb' }]);
  assert.deepEqual(steps.map((step) => step.label), ['Add File']);
  // History keeps the rows before the step: the blank File 1 alone, which Undo restores.
  assert.deepEqual(steps[0].before, [{}]);
  assert.deepEqual(steps[0].beforeUids, [blankUid]);
  assert.ok(!drawing.linearSeqs.some((seq) => seq.uid === blankUid));
  // Each new File waits for its records, as an upload into a File does.
  const added = drawing.linearSeqs.map((seq) => seq.uid);
  assert.deepEqual([...pending.uploads], added);
  assert.deepEqual([...pending.expansions], added.map((uid) => [uid, true]));
});

test('files added to a list with a file append; a blank File among others stays', async () => {
  const { drawing, steps, addLinearSeq, addLinearSourceFiles } = linearEdits('linear-add-append');
  await addLinearSourceFiles([file('a.gb')]);
  await addLinearSourceFiles([file('b.gb'), file('c.gb')]);
  assert.deepEqual(rowsOf(drawing.linearSeqs), [{ gb: 'a.gb' }, { gb: 'b.gb' }, { gb: 'c.gb' }]);
  assert.deepEqual(steps.map((step) => step.label), ['Add File', 'Add File']);
  // A blank File that is not the only File is the user's (Add sequence until C3): new files go after it.
  addLinearSeq();
  await addLinearSourceFiles([file('d.gb')]);
  assert.deepEqual(rowsOf(drawing.linearSeqs), [{ gb: 'a.gb' }, { gb: 'b.gb' }, { gb: 'c.gb' }, {}, { gb: 'd.gb' }]);
});

test('an empty pick is no step', async () => {
  const { drawing, steps, addLinearSourceFiles } = linearEdits('linear-add-empty');
  await addLinearSourceFiles([]);
  assert.deepEqual(steps, []);
  assert.deepEqual(rowsOf(drawing.linearSeqs), [{}]);
});

test('GFF3 + FASTA: the files of one pick pair by file-name stem, still one step', async () => {
  const { drawing, steps, addLinearSourceFiles } = linearEdits('linear-add-gff');
  drawing.inputType.value = 'gff';
  await addLinearSourceFiles([file('a.fasta'), file('a.gff3'), file('b.GFF.gz'), file('c.fna')]);
  assert.deepEqual(rowsOf(drawing.linearSeqs), [{ gff: 'a.gff3', fasta: 'a.fasta' }, { gff: 'b.GFF.gz' }, { fasta: 'c.fna' }]);
  assert.equal(steps.length, 1);
});

test('a Session file goes to the slot of the kind it is bound as, not by its name, and is not stored twice', async () => {
  const other = createDrawingState('linear-add-session-other', 'linear');
  const row = other.linearSeqs[0].uid;
  bindLinearSeqFile(state.inputFiles, other.slices.inputs, row, 'fasta', file('genome.fna'));
  bindLinearSeqFile(state.inputFiles, other.slices.inputs, row, 'gff', file('annotation.txt'));
  const [fasta, gff] = [other.linearSeqs[0].fasta, other.linearSeqs[0].gff];
  /** @type {ReturnType<typeof createDrawingState> | null} */
  let shown = null;
  const bindings = { inputFiles: state.inputFiles, drawingList: () => [other, shown] };
  const edits = linearEdits('linear-add-session', { bindings });
  shown = edits.drawing;
  shown.inputType.value = 'gff';
  // By its name, annotation.txt would be a FASTA.
  await edits.addLinearSourceFiles([gff]);
  await edits.addLinearSourceFiles([fasta]);
  assert.deepEqual(rowsOf(shown.linearSeqs), [{ gff: 'annotation.txt' }, { fasta: 'genome.fna' }]);
  assert.equal(shown.linearSeqs[0].gff.fileId, gff.fileId);
  assert.equal(shown.linearSeqs[1].fasta.fileId, fasta.fileId);
});

test('a file the list already reads, chosen again, is a new File of its own (OV-4587)', async () => {
  const { drawing, steps, addLinearSourceFiles, groups } = linearEdits('linear-add-again');
  await addLinearSourceFiles([file('a.gb')]);
  const first = drawing.linearSeqs[0].gb;
  // Its ref, as the zone's "Files in this Session" offers it: a second File card, not a record row of File 1.
  await addLinearSourceFiles([first]);
  assert.deepEqual(rowsOf(drawing.linearSeqs), [{ gb: 'a.gb' }, { gb: 'a.gb' }]);
  assert.equal(groups().length, 2);
  assert.notEqual(drawing.linearSeqs[1].gb.sourceId, first.sourceId);
  assert.equal(drawing.linearSeqs[0].gb.fileId, first.fileId);
  assert.equal(await state.inputFiles.fileOf(drawing.linearSeqs[1].gb).text(), 'content of a.gb');
  assert.deepEqual(steps.map((step) => step.label), ['Add File', 'Add File']);
});

test('a Session file the list already reads, chosen again, is a new File of its own (OV-4587)', async () => {
  const { drawing, addLinearSourceFiles, groups } = linearEdits('linear-add-again-session');
  const table = adoptCurrentSessionResources({
    source: { kind: 'web-file', name: 'session.gb', type: 'text/plain', encoding: 'base64', data: '', size: 0, lastModified: 0 }
  });
  const ref = state.inputFiles.registerFile(createSessionResourceFileView(table, 'source'));
  await addLinearSourceFiles([ref]);
  assert.equal(drawing.linearSeqs[0].gb.fileId, ref.fileId);
  await addLinearSourceFiles([ref]);
  assert.deepEqual(rowsOf(drawing.linearSeqs), [{ gb: 'session.gb' }, { gb: 'session.gb' }]);
  assert.equal(groups().length, 2);
  assert.notEqual(drawing.linearSeqs[1].gb.sourceId, ref.sourceId);
});

test('a blank File\'s Remove takes it at once unless it is the only File; any other File\'s Remove asks', async () => {
  const { drawing, steps, dialog, addLinearSeq, addLinearSourceFiles, requestLinearSourceRemoval, groups } = linearEdits('linear-remove');
  // The only File, blank: it has no Remove, and a call does nothing.
  assert.equal(await requestLinearSourceRemoval(groups()[0]), false);
  assert.deepEqual(steps, []);
  assert.equal(dialog.open, false);
  await addLinearSourceFiles([file('a.gb')]);
  addLinearSeq();
  await addLinearSourceFiles([file('b.gb')]);
  assert.deepEqual(rowsOf(drawing.linearSeqs), [{ gb: 'a.gb' }, {}, { gb: 'b.gb' }]);
  steps.length = 0;
  // A blank File among others goes in one step, without the dialog.
  await requestLinearSourceRemoval(groups()[1]);
  assert.deepEqual(rowsOf(drawing.linearSeqs), [{ gb: 'a.gb' }, { gb: 'b.gb' }]);
  assert.deepEqual(steps.map((step) => step.label), ['Delete Linear File']);
  assert.equal(dialog.open, false);
  // A File with a file opens the dialog on it and changes nothing yet.
  const target = groups()[1];
  assert.equal(await requestLinearSourceRemoval(target), true);
  assert.deepEqual(dialog, { open: true, sourceUid: target.uid, origin: 'card' });
  assert.deepEqual(rowsOf(drawing.linearSeqs), [{ gb: 'a.gb' }, { gb: 'b.gb' }]);
  assert.equal(steps.length, 1);
});
