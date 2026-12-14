// Record discovery runs from the transitions that change a drawing's inputs
// (R10): each one calls the discovery of its own drawing, and the discovery
// writes only that drawing. A drawing switch calls none. Vue's `watch` is a
// no-op here, so a discovery seen below was started by the transition itself.
import assert from 'node:assert/strict';
import { File } from 'node:buffer';
import test from 'node:test';
import { installFakeSvgDom } from './fake-svg-dom.mjs';
import { modeDrawing } from './helpers/drawing-state.mjs';

globalThis.window = {
  Vue: {
    ref: (value) => ({ value }), shallowRef: (value) => ({ value }), reactive: (value) => value,
    isRef: (value) => Boolean(value && typeof value === 'object' && 'value' in value),
    computed: (getter) => ({ get value() { return getter(); } }), nextTick: async () => {},
    watch: () => () => {}, onMounted: () => {}, onUnmounted: () => {}, provide: () => {}
  },
  DOMPurify: { sanitize: (value) => value }
};
globalThis.document = { createElement: () => ({ click: () => {} }), querySelector: () => null };
installFakeSvgDom();
globalThis.File = File;

const { state } = await import('../../gbdraw/web/js/state.js');
await (await import('./helpers/drawing-state.mjs')).addStartLinearDrawing();
const { createAppSetup } = await import('../../gbdraw/web/js/app/app-setup.js');

const genbank = (name, ...records) => new File([records.map(([id, length]) => (
  `LOCUS       ${id} ${length} bp DNA\nACCESSION   ${id}\nORIGIN\n        1 ${'a'.repeat(length)}\n//\n`
)).join('')], name);
const settle = async () => { for (let i = 0; i < 20; i += 1) await new Promise((resolve) => setTimeout(resolve, 0)); };
const app = createAppSetup();
const circular = modeDrawing(state, 'circular');
const linear = modeDrawing(state, 'linear');
// The GenBank file of the drawing's one File card: an upload into the card (a new card while there is none),
// or, with null, a Remove (which removes the card holding no other file).
const setCircularGenbank = (file) => {
  const uid = circular.circularSources[0]?.uid;
  if (uid) app.setCircularSourceFile(uid, 'gb', file);
  else if (file) app.addCircularSourceFiles([file]);
};
const recordIds = (drawing) => drawing.circularRecordList.value.map((record) => record.record_id);
// A pick on a File card's file control, as its uploader makes it (FileUploader `select` in components.js): the
// upload runs in the uploader's own History step, which ends after one tick, while the Replace may still read its
// new file; resolves with the upload's own outcome.
const pickCardFile = (uid, field, file) => {
  let upload;
  const step = window.__GBDRAW_HISTORY__.runUndoable('Change uploaded file', async () => {
    upload = app.uploadCircularSourceFile(uid, field, file);
    await window.Vue.nextTick();
  });
  return step.then(() => upload);
};

test('a Circular upload discovers that drawing only; a switch writes no record list', async () => {
  app.selectDrawing('linear');
  app.setLinearSeqPrimaryFile(0, 'gb', genbank('l.gb', ['L1', 30]));
  await settle();
  app.selectDrawing('circular');
  const linearRecordsBefore = linear.linearSeqs.map((seq) => app.linearRecordOptions(seq).map((option) => option.value));
  setCircularGenbank(genbank('c.gb', ['C1', 40], ['C2', 50]));
  await settle();
  assert.deepEqual(recordIds(circular), ['C1', 'C2'], 'the upload discovers its drawing\'s records');
  assert.deepEqual(linear.linearSeqs.map((seq) => app.linearRecordOptions(seq).map((option) => option.value)),
    linearRecordsBefore, 'the other drawing\'s records are as they were');
  const list = circular.circularRecordList.value;
  app.selectDrawing('linear');
  app.selectDrawing('circular');
  await settle();
  assert.equal(circular.circularRecordList.value, list, 'a drawing switch writes no record list');
  assert.equal(circular.circularRecordDiscovery.status, 'ready');
});

test('the input type change and a Circular Remove discover that drawing again', async () => {
  app.selectDrawing('circular');
  app.setCircularInputType('gff');
  await settle();
  assert.equal(circular.circularRecordDiscovery.status, 'idle', 'GFF without its pair: nothing to read');
  assert.deepEqual(recordIds(circular), []);
  app.setCircularInputType('gb');
  await settle();
  assert.deepEqual(recordIds(circular), ['C1', 'C2'], 'back to GenBank: its file is read again');
  setCircularGenbank(null);
  await settle();
  assert.equal(circular.circularRecordDiscovery.status, 'idle');
  assert.deepEqual(recordIds(circular), []);
});

// OV-1669: the idle record has one owner, so a History restore that runs the
// discovery again leaves the record it captured.
test('a discovery with nothing to read leaves the idle record of a new drawing', async () => {
  const { INPUTS_SLICE } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
  const recordOf = (slice) => INPUTS_SLICE.capture(slice).circularRecordDiscovery;
  const idle = recordOf(INPUTS_SLICE.create().handle);
  app.selectDrawing('circular');
  setCircularGenbank(genbank('c.gb', ['C1', 40]));
  await settle();
  assert.equal(circular.circularRecordDiscovery.status, 'ready');
  app.setCircularInputType('gff');
  await settle();
  assert.deepEqual(recordOf(circular.slices.inputs), idle, 'GFF without its pair');
  app.setCircularInputType('gb');
  await settle();
  setCircularGenbank(null);
  await settle();
  assert.deepEqual(recordOf(circular.slices.inputs), idle, 'no file');
});

test('a Linear card upload, add, and input type change discover the Linear drawing', async () => {
  app.selectDrawing('linear');
  app.addLinearSeq();
  const added = linear.linearSeqs[linear.linearSeqs.length - 1];
  assert.equal(app.linearRecordOptions(added)[0].value, '', 'an empty card has no records');
  app.setLinearSeqPrimaryFile(linear.linearSeqs.length - 1, 'gb', genbank('l2.gb', ['L2', 20]));
  await settle();
  const uploaded = linear.linearSeqs.find((seq) => app.linearRecordOptions(seq).some((option) => option.value === 'L2'));
  assert.ok(uploaded, 'the upload read the card\'s records without an Inspect');
  app.setLinearInputType('gff');
  await settle();
  assert.ok(linear.linearSeqs.every((seq) => app.linearRecordSelectorDisabled(seq)), 'GFF cards without files read nothing');
  app.setLinearInputType('gb');
  await settle();
  assert.ok(linear.linearSeqs.every((seq) => !app.linearRecordSelectorDisabled(seq)), 'GenBank cards are read again');
  app.selectDrawing('circular');
});

test('no discovery starts while a Load rolls back', async () => {
  app.selectDrawing('circular');
  state.sessionImportRollbackInProgress.value = true;
  try {
    setCircularGenbank(genbank('r.gb', ['R1', 10]));
    await settle();
    assert.notEqual(circular.circularRecordDiscovery.status, 'ready', 'the rollback admits no discovery');
    assert.deepEqual(recordIds(circular), []);
  } finally {
    state.sessionImportRollbackInProgress.value = false;
  }
});

// OV-2489: a Load leaves a Circular record list deferred until Generate reads
// it; the drawing's record identities read it now, as they read a deferred
// Linear card, so New drawing from a region offers the record before a Generate.
test('the record identities read a Circular list still deferred after a Load', async () => {
  app.selectDrawing('circular');
  setCircularGenbank(genbank('d.gb', ['D1', 60]));
  await settle();
  assert.equal(circular.circularRecordDiscovery.status, 'ready');
  // The state a Session Load leaves: the list deferred for the current file.
  circular.circularRecordDiscovery.status = 'deferred';
  circular.circularRecordList.value = [];
  await app.regionDrawings.open();
  assert.deepEqual(app.regionDrawings.dialog.rows.map((row) => [row.caption, row.length]), [['D1', 60]]);
  assert.equal(circular.circularRecordDiscovery.status, 'ready', 'the list was read once, through its owner');
  app.regionDrawings.close();
});

// OV-2492 (D-15-205 A): the region dialog's read of a deferred list writes no
// setting. Record Order (`adv.multi_record_positions`, the request's
// `layout.multiRecordPositions`) stays as the Load left it until Generate or
// Reload Records, which apply the read.
test('the region dialog reads a deferred Circular list without writing Record Order', async () => {
  const { projectDraftRequest } = await import('../../gbdraw/web/js/services/config.js');
  const { createArtifactSlotStore } = await import('../../gbdraw/web/js/services/artifact-slot.js');
  const requestPositions = async () => (await projectDraftRequest(state, circular, {
    linearRecordCatalog: null, recordDisplayRows: [], omittedAnnotationRecordKeys: [],
    readOfDrawing: createArtifactSlotStore().readOfDrawing
  })).envelope.renderRequest.layout.multiRecordPositions;
  app.selectDrawing('circular');
  setCircularGenbank(genbank('p.gb', ['P1', 70]));
  await settle();
  assert.equal(circular.circularRecordDiscovery.status, 'ready');
  // The state a Session Load without stored Record Order leaves.
  circular.circularRecordDiscovery.status = 'deferred';
  circular.circularRecordList.value = [];
  circular.adv.multi_record_positions.splice(0, circular.adv.multi_record_positions.length);
  const before = await requestPositions();
  await app.regionDrawings.open();
  assert.deepEqual(app.regionDrawings.dialog.rows.map((row) => row.caption), ['P1'], 'the dialog offers the record');
  app.regionDrawings.close();
  assert.deepEqual(circular.adv.multi_record_positions, [], 'the read writes no Record Order');
  assert.deepEqual(await requestPositions(), before, 'the request carries the Record Order the Load left');
  await app.refreshCircularRecordOrder();
  assert.deepEqual(circular.adv.multi_record_positions, [{ selector: circular.circularSources[0].uid, row: 1 }],
    'Reload Records applies the read, under the record\'s identity (the card\'s uid, a one-record file)');
});

// The region dialog's rows come from the record list the deferred read
// writes: the read finishes before the shown request is projected, so a
// Multi-Record Canvas projected after a Load offers every record, not only
// the ones of the empty list the read starts from.
test('the region dialog offers every record of a deferred Multi-Record Canvas', async () => {
  app.selectDrawing('circular');
  setCircularGenbank(genbank('m.gb', ['M1', 80], ['M2', 90]));
  await settle();
  assert.equal(circular.circularRecordDiscovery.status, 'ready');
  circular.form.multi_record_canvas = true;
  // The state a Session Load leaves: the list deferred for the current file.
  circular.circularRecordDiscovery.status = 'deferred';
  circular.circularRecordList.value = [];
  await app.regionDrawings.open();
  assert.deepEqual(app.regionDrawings.dialog.rows.map((row) => [row.caption, row.length]), [['M1', 80], ['M2', 90]]);
  app.regionDrawings.close();
  circular.form.multi_record_canvas = false;
});

// OV-2868: a record-major Depth matrix keeps one row per record of the cards.
// A card edit changes the records; the read after it moves each row with its
// record (a card's records keep their places in its file, D-20), so a Replace
// that changes a card's record count, a Move, and a Move made while a read
// still runs leave every record its own row.
test('a record-major Depth matrix follows its records through a Replace and a Move', async () => {
  const { bindDrawingInputFileTree } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
  app.selectDrawing('circular');
  circular.form.multi_record_canvas = false;
  while (circular.circularSources.length > 0) await app.removeCircularSourceCard(circular.circularSources[0].uid);
  await app.addCircularSourceFiles([genbank('a.gb', ['A1', 40]), genbank('b.gb', ['B1', 50])]);
  await settle();
  assert.deepEqual(recordIds(circular), ['A1', 'B1']);
  const depth = (name) => state.inputFiles.registerFile(new File(['1\t1\n'], name));
  bindDrawingInputFileTree(state.inputFiles, circular.slices.inputs, 'c_depth', [[depth('a.tsv')], [depth('b.tsv')]]);
  const rows = () => circular.files.c_depth.map((row) => row.map((ref) => ref?.name ?? null));
  const [cardA, cardB] = circular.circularSources.map((card) => card.uid);
  await app.setCircularSourceFile(cardA, 'gb', genbank('a2.gb', ['A1', 40], ['A2', 45]));
  await settle();
  assert.deepEqual(recordIds(circular), ['A1', 'A2', 'B1']);
  assert.deepEqual(rows(), [['a.tsv'], [], ['b.tsv']], 'B keeps its row; A\'s first record keeps A\'s');
  // OV-3706: rows that followed their records stand for the cards as read: no marks, as before any edit.
  assert.equal(circular.files.c_depth_rows, null);
  // Three Moves, each made while the read of the one before still runs.
  await app.moveCircularSourceCard(1, -1);
  await app.moveCircularSourceCard(0, 1);
  await app.moveCircularSourceCard(1, -1);
  await settle();
  assert.deepEqual(circular.circularSources.map((card) => card.uid), [cardB, cardA]);
  assert.deepEqual(rows(), [['b.tsv'], ['a.tsv'], []]);
  assert.equal(circular.files.c_depth_rows, null);
  // OV-3706: a Load marks the cards as loaded (their record IDs unread); the settled read of the same cards
  // leaves the rows and gives the one form of a page that never saved: no marks.
  const { markCircularDepthRows } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
  const { circularSourceInputs } = await import('../../gbdraw/web/js/services/input-types.js');
  markCircularDepthRows(circular.slices.inputs, circularSourceInputs('gb', circular.circularSources)
    .map(({ uid, primaryFile, pairedFile }) => ({ uid, primaryFile, pairedFile, recordIds: null })));
  await app.refreshCircularRecordOrder();
  await settle();
  assert.deepEqual(rows(), [['b.tsv'], ['a.tsv'], []]);
  assert.equal(circular.files.c_depth_rows, null);
  // Marks whose records are not the matrix's rows (B marked with 5 records, 7 against 3 rows): the rows cannot be
  // placed and stay for Generate to report; the read still ends the marks, as a second read of the same cards would.
  markCircularDepthRows(circular.slices.inputs, circularSourceInputs('gb', circular.circularSources)
    .map(({ uid, primaryFile, pairedFile }, index) => ({
      uid, primaryFile, pairedFile, recordIds: index === 0 ? ['B1', 'x2', 'x3', 'x4', 'x5'] : ['A1', 'A2']
    })));
  await app.refreshCircularRecordOrder();
  await settle();
  assert.deepEqual(rows(), [['b.tsv'], ['a.tsv'], []]);
  assert.equal(circular.files.c_depth_rows, null);
  // Undo gives each Move's matrix back with the records it stood for (the
  // test's Replace is no History step of its own: the file input makes it one).
  for (let step = 0; step < 3; step += 1) await app.undoHistory();
  await settle();
  assert.deepEqual(recordIds(circular), ['A1', 'A2', 'B1']);
  assert.deepEqual(rows(), [['a.tsv'], [], ['b.tsv']]);
  bindDrawingInputFileTree(state.inputFiles, circular.slices.inputs, 'c_depth', null);
});

// OV-2318: a Replace in the same card keeps the rows of the records the new
// file has at their places (D-20), so the Depth files of the records past the
// new file's last one leave the matrix. The card's file control asks first,
// naming them: Cancel changes nothing, Replace is one Undo step. A new file
// with every place keeps every row and asks nothing.
test('a card Replace that would remove Depth files asks first and names them', async () => {
  const { bindDrawingInputFileTree, markCircularDepthRows } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
  const history = window.__GBDRAW_HISTORY__;
  app.selectDrawing('circular');
  circular.form.multi_record_canvas = false;
  while (circular.circularSources.length > 0) await app.removeCircularSourceCard(circular.circularSources[0].uid);
  await app.addCircularSourceFiles([genbank('ab.gb', ['A1', 40], ['B1', 50])]);
  await settle();
  const depth = (name) => state.inputFiles.registerFile(new File(['1\t1\n'], name));
  bindDrawingInputFileTree(state.inputFiles, circular.slices.inputs, 'c_depth', [[depth('a.tsv'), null], [null, depth('b.tsv')]]);
  // The rows stand for the cards as read now, not for the cards of the test before.
  markCircularDepthRows(circular.slices.inputs, null);
  const rows = () => circular.files.c_depth.map((row) => row.map((ref) => ref?.name ?? null));
  const [card] = circular.circularSources.map((source) => source.uid);
  const undoCount = history.getUndoCount();

  const cancelled = pickCardFile(card, 'gb', genbank('a.gb', ['A1', 40]));
  await settle();
  assert.equal(app.choicePrompt.show, true, 'the Replace asks before it removes a Depth file');
  assert.deepEqual(app.choicePrompt.items, ['#2 B1: b.tsv']);
  app.resolveChoicePrompt('cancel');
  await cancelled;
  await settle();
  assert.equal(circular.circularSources[0].gb.name, 'ab.gb', 'Cancel keeps the file');
  assert.deepEqual(recordIds(circular), ['A1', 'B1']);
  assert.deepEqual(rows(), [['a.tsv', null], [null, 'b.tsv']]);
  assert.equal(history.getUndoCount(), undoCount, 'and records no step');

  const replaced = pickCardFile(card, 'gb', genbank('a.gb', ['A1', 40]));
  await settle();
  app.resolveChoicePrompt('replace');
  await replaced;
  await settle();
  assert.deepEqual(recordIds(circular), ['A1']);
  assert.deepEqual(rows(), [['a.tsv', null]]);
  assert.equal(history.getUndoCount(), undoCount + 1, 'Replace is one step');
  await app.undoHistory();
  await settle();
  assert.deepEqual(recordIds(circular), ['A1', 'B1']);
  assert.deepEqual(rows(), [['a.tsv', null], [null, 'b.tsv']]);

  // A new file with a record at every place keeps every row, without a question.
  await pickCardFile(card, 'gb', genbank('ab2.gb', ['A1', 40], ['B1', 50]));
  await settle();
  assert.equal(app.choicePrompt.show, false);
  assert.equal(circular.circularSources[0].gb.name, 'ab2.gb');
  assert.deepEqual(rows(), [['a.tsv', null], [null, 'b.tsv']]);
  bindDrawingInputFileTree(state.inputFiles, circular.slices.inputs, 'c_depth', null);
});

// The drawing's one card holding ab.gb (A1, B1), a.tsv on record 1 and b.tsv on record 2, the rows marked as
// `marks` gives them; returns the rows' file names.
const twoRecordsWithDepth = async (marks) => {
  const { bindDrawingInputFileTree, markCircularDepthRows } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
  app.selectDrawing('circular');
  circular.form.multi_record_canvas = false;
  while (circular.circularSources.length > 0) await app.removeCircularSourceCard(circular.circularSources[0].uid);
  await app.addCircularSourceFiles([genbank('ab.gb', ['A1', 40], ['B1', 50])]);
  await settle();
  const depth = (name) => state.inputFiles.registerFile(new File(['1\t1\n'], name));
  const bindRows = (names) => bindDrawingInputFileTree(state.inputFiles, circular.slices.inputs, 'c_depth',
    names.map((row) => row.map((name) => (name ? depth(name) : null))));
  bindRows([['a.tsv', null], [null, 'b.tsv']]);
  markCircularDepthRows(circular.slices.inputs, marks);
  return { bindRows, unbind: () => bindDrawingInputFileTree(state.inputFiles, circular.slices.inputs, 'c_depth', null) };
};
const depthNames = (drawing) => drawing.files.c_depth?.map((row) => row.map((ref) => ref?.name ?? null)) ?? null;

test('after a Load, whose marks hold no record IDs, the Replace still asks before it removes a Depth file', async () => {
  const { settledCircularCardMarks } = await import('../../gbdraw/web/js/services/record-discovery.js');
  const { markCircularDepthRows } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
  const { unbind } = await twoRecordsWithDepth(null);
  // As Load writes them (config.js): the cards as loaded, their record IDs not read. The first settled read of
  // the same cards keeps them.
  markCircularDepthRows(circular.slices.inputs, settledCircularCardMarks(circular).map((mark) => ({ ...mark, recordIds: null })));
  const [card] = circular.circularSources.map((source) => source.uid);
  const pending = pickCardFile(card, 'gb', genbank('a.gb', ['A1', 40]));
  await settle();
  assert.equal(app.choicePrompt.show, true, 'the Replace asks, counting the marks as the read after it does');
  assert.deepEqual(app.choicePrompt.items, ['#2 B1: b.tsv']);
  app.resolveChoicePrompt('cancel');
  await pending;
  await settle();
  assert.equal(circular.circularSources[0].gb.name, 'ab.gb');
  assert.deepEqual(depthNames(circular), [['a.tsv', null], [null, 'b.tsv']]);
  unbind();
});

test('a Replace in every drawing that uses the file names the Depth files each drawing loses', async () => {
  const { bindDrawingInputFileTree, markCircularDepthRows } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
  const history = window.__GBDRAW_HISTORY__;
  const { unbind } = await twoRecordsWithDepth(null);
  const out = app.drawingList.duplicateDrawing(circular.id);
  await settle();
  const copy = state.drawingOf(out.drawingId);
  // The copy holds a Depth file on record 1 only, so nothing of its own leaves.
  bindDrawingInputFileTree(state.inputFiles, copy.slices.inputs, 'c_depth',
    [[state.inputFiles.registerFile(new File(['1\t1\n'], 'c.tsv')), null], [null, null]]);
  markCircularDepthRows(copy.slices.inputs, null);
  const [card] = copy.circularSources.map((source) => source.uid);
  const sourceName = state.drawingTabs.value.find((tab) => tab.id === circular.id).name;
  const undoCount = history.getUndoCount();
  const upload = async (scope, answer) => {
    const pending = pickCardFile(card, 'gb', genbank('a.gb', ['A1', 40]));
    await settle();
    assert.equal(app.choicePrompt.title, 'Replace input file?');
    app.resolveChoicePrompt(scope);
    await settle();
    const asked = app.choicePrompt.show ? [...app.choicePrompt.items] : null;
    if (asked) app.resolveChoicePrompt(answer);
    await pending;
    await settle();
    return asked;
  };

  // This drawing only: the copy loses nothing, so only the scope is asked.
  assert.equal(await upload('drawing', null), null);
  assert.equal(copy.circularSources[0].gb.name, 'a.gb');
  assert.equal(circular.circularSources[0].gb.name, 'ab.gb');
  await app.undoHistory();
  await settle();
  assert.equal(copy.circularSources[0].gb.name, 'ab.gb');

  // Every drawing: the other drawing's b.tsv leaves, named with its drawing, in one question; Cancel changes nothing.
  assert.deepEqual(await upload('all', 'cancel'), [`#2 B1 in ${sourceName}: b.tsv`]);
  assert.deepEqual([copy.circularSources[0].gb.name, circular.circularSources[0].gb.name], ['ab.gb', 'ab.gb']);
  assert.deepEqual(depthNames(circular), [['a.tsv', null], [null, 'b.tsv']]);
  assert.equal(history.getUndoCount(), undoCount);
  // Replace file: both drawings take the file in one Undo step.
  assert.deepEqual(await upload('all', 'replace'), [`#2 B1 in ${sourceName}: b.tsv`]);
  app.selectDrawing(circular.id);
  await settle();
  assert.deepEqual([copy.circularSources[0].gb.name, circular.circularSources[0].gb.name], ['a.gb', 'a.gb']);
  assert.deepEqual(depthNames(circular), [['a.tsv', null]]);
  assert.deepEqual(depthNames(copy), [['c.tsv', null]]);
  app.drawingList.deleteDrawing(copy.id);
  await settle();
  unbind();
});

// A GenBank file of 40 bp records `ids` whose read waits for `release()`, as a large .gb.gz does.
const slowGenbank = (name, ids) => {
  let release = () => {};
  const gate = new Promise((resolve) => { release = resolve; });
  class SlowFile extends File {
    async arrayBuffer() { await gate; return super.arrayBuffer(); }
    async text() { await gate; return super.text(); }
  }
  const body = ids.map((id) => `LOCUS       ${id} 40 bp DNA\nACCESSION   ${id}\nORIGIN\n        1 ${'a'.repeat(40)}\n//\n`).join('');
  return { file: new SlowFile([body], name), release };
};

test('a Replace whose Depth files change while it reads names them as they are, and an answer after a change does nothing', async () => {
  const history = window.__GBDRAW_HISTORY__;
  const { bindRows, unbind } = await twoRecordsWithDepth(null);
  const [card] = circular.circularSources.map((source) => source.uid);
  const { file: slow, release } = slowGenbank('a.gb', ['A1']);
  const undoCount = history.getUndoCount();
  const pending = pickCardFile(card, 'gb', slow);
  await settle();
  assert.equal(app.choicePrompt.show, false, 'the new file is still read');
  bindRows([['a.tsv', null], [null, 'c.tsv']]);
  release();
  await settle();
  assert.deepEqual(app.choicePrompt.items, ['#2 B1: c.tsv'], 'the dialog names the Depth file the record holds now');
  bindRows([['a.tsv', null], [null, 'd.tsv']]);
  app.resolveChoicePrompt('replace');
  await pending;
  await settle();
  assert.equal(circular.circularSources[0].gb.name, 'ab.gb', 'an answer to a question that no longer holds does nothing');
  assert.deepEqual(depthNames(circular), [['a.tsv', null], [null, 'd.tsv']]);
  assert.equal(history.getUndoCount(), undoCount);
  unbind();
});

// The Depth files a record would lose are shown items: the UI language's list, each file isolated in Persian
// (listText), never an English ", " written by the dialog.
test('the Replace question lists the Depth files of a record with the UI language\'s "and" (listText)', async () => {
  const { SOURCE_LOCALE, setUiLocale } = await import('../../gbdraw/web/js/utils/i18n.js');
  const { bindRows, unbind } = await twoRecordsWithDepth(null);
  const [card] = circular.circularSources.map((source) => source.uid);
  bindRows([['a.tsv', null], ['c.tsv', 'e.tsv']]);
  try {
    await setUiLocale('fa', async () => ({ default: {} }));
    const pending = pickCardFile(card, 'gb', genbank('a.gb', ['A1', 40]));
    await settle();
    // ⟨ FSI, ⟦ LRI, ⟪ RLI, ⟩ PDI.
    const isolated = (text) => text.replaceAll('⟨', '\u2068').replaceAll('⟦', '\u2066').replaceAll('⟪', '\u2067').replaceAll('⟩', '\u2069');
    // The line has no letter of its own, so it is one right-to-left isolate (OV-4401).
    assert.deepEqual(app.choicePrompt.items, [isolated('⟪⟦#⟨2⟩⟩ ⟨B1⟩: ⟨⟪⟨c.tsv⟩ و ⟨e.tsv⟩⟩⟩⟩')], 'the files of record 2 as the Persian list of items');
    app.resolveChoicePrompt('cancel');
    await pending;
    await settle();
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
  unbind();
});

// A drawing switch does not supersede the pick, so the notice says the file was not put on the card (D-09).
test('a drawing switch while a Replace reads its new file ends the Replace without writing, and says so', async () => {
  const history = window.__GBDRAW_HISTORY__;
  const { unbind } = await twoRecordsWithDepth(null);
  const [card] = circular.circularSources.map((source) => source.uid);
  const { file: slow, release } = slowGenbank('a.gb', ['A1']);
  const circularUndo = history.getUndoCount();
  app.dismissNotice();
  const pending = pickCardFile(card, 'gb', slow);
  await settle();
  app.selectDrawing('linear');
  await settle();
  const linearUndo = history.getUndoCount();
  release();
  await settle();
  const asked = app.choicePrompt.show;
  if (asked) app.resolveChoicePrompt('replace');
  await pending;
  await settle();
  assert.equal(asked, false, 'no question opens over the other drawing');
  const drawingName = state.drawingTabs.value.find((tab) => tab.id === circular.id).name;
  assert.equal(app.notice.text,
    `a.gb was not put on File 1 of the drawing “${drawingName}”: another drawing was shown while it was read. Pick it again.`);
  assert.equal(app.notice.tone, 'warning');
  assert.equal(history.getUndoCount(), linearUndo);
  app.selectDrawing('circular');
  await settle();
  assert.equal(circular.circularSources[0].gb.name, 'ab.gb', 'the drawing switched from keeps its file');
  assert.deepEqual(depthNames(circular), [['a.tsv', null], [null, 'b.tsv']]);
  assert.equal(history.getUndoCount(), circularUndo);
  unbind();
});

test('a later pick on the same card wins over an earlier pick whose read ends after it', async () => {
  const { unbind } = await twoRecordsWithDepth(null);
  const [card] = circular.circularSources.map((source) => source.uid);
  const { file: slowX, release } = slowGenbank('x-wrong.gb', ['A1', 'B1']);
  app.dismissNotice();
  const first = pickCardFile(card, 'gb', slowX);
  await settle();
  await pickCardFile(card, 'gb', genbank('y-right.gb', ['A1', 40], ['B1', 40]));
  await settle();
  assert.equal(circular.circularSources[0].gb.name, 'y-right.gb');
  release();
  await settle();
  const asked = app.choicePrompt.show;
  if (asked) app.resolveChoicePrompt('replace');
  await first;
  await settle();
  assert.equal(asked, false);
  assert.equal(circular.circularSources[0].gb.name, 'y-right.gb', 'the earlier pick does not overwrite the later one');
  assert.equal(app.notice.text, '', 'the user\'s own later pick needs no notice');
  unbind();
});

test('an Undo while a Replace reads its new file ends the Replace without writing', async () => {
  const history = window.__GBDRAW_HISTORY__;
  const { unbind } = await twoRecordsWithDepth(null);
  const [card] = circular.circularSources.map((source) => source.uid);
  // A step to undo that leaves the card as it is: the card's own Replace with a file of the same records.
  await pickCardFile(card, 'gb', genbank('ab2.gb', ['A1', 40], ['B1', 50]));
  await settle();
  const { file: slow, release } = slowGenbank('a.gb', ['A1']);
  app.dismissNotice();
  const pending = pickCardFile(card, 'gb', slow);
  await settle();
  await app.undoHistory();
  await settle();
  assert.equal(circular.circularSources[0].gb.name, 'ab.gb');
  const redoCount = history.getRedoCount();
  release();
  await settle();
  const asked = app.choicePrompt.show;
  if (asked) app.resolveChoicePrompt('replace');
  await pending;
  await settle();
  assert.equal(asked, false);
  assert.equal(circular.circularSources[0].gb.name, 'ab.gb', 'the Undo stands');
  assert.deepEqual(depthNames(circular), [['a.tsv', null], [null, 'b.tsv']]);
  assert.equal(history.getRedoCount(), redoCount, 'and its Redo stays');
  assert.equal(app.notice.text, '');
  unbind();
});

// The user's own later act ends a pick silently, even when another drawing is shown by the time its read ends:
// the notice would invite a pick over the later one (D-09).
test('a later pick and then a drawing switch end an earlier pick still reading without a notice', async () => {
  const { unbind } = await twoRecordsWithDepth(null);
  const [card] = circular.circularSources.map((source) => source.uid);
  const { file: slowX, release } = slowGenbank('x-wrong.gb', ['A1']);
  app.dismissNotice();
  const first = pickCardFile(card, 'gb', slowX);
  await settle();
  await pickCardFile(card, 'gb', genbank('y-right.gb', ['A1', 40], ['B1', 40]));
  await settle();
  app.selectDrawing('linear');
  await settle();
  release();
  await settle();
  const asked = app.choicePrompt.show;
  if (asked) app.resolveChoicePrompt('replace');
  await first;
  await settle();
  assert.equal(asked, false);
  assert.equal(app.notice.text, '', 'no notice asks to pick x-wrong.gb over y-right.gb');
  app.selectDrawing('circular');
  await settle();
  assert.equal(circular.circularSources[0].gb.name, 'y-right.gb');
  unbind();
});

test('a drawing deleted while a Replace reads its new file ends the Replace without a notice', async () => {
  const { bindDrawingInputFileTree } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
  const made = app.drawingList.newDrawing('circular');
  await settle();
  const other = state.drawingOf(made.drawingId);
  app.selectDrawing(other.id);
  await settle();
  await app.addCircularSourceFiles([genbank('cd.gb', ['C1', 40], ['D1', 50])]);
  await settle();
  const depth = (name) => state.inputFiles.registerFile(new File(['1\t1\n'], name));
  bindDrawingInputFileTree(state.inputFiles, other.slices.inputs, 'c_depth', [[depth('c.tsv'), null], [null, depth('d.tsv')]]);
  const [card] = other.circularSources.map((source) => source.uid);
  const { file: slow, release } = slowGenbank('c.gb', ['C1']);
  const pending = pickCardFile(card, 'gb', slow);
  await settle();
  app.drawingList.deleteDrawing(other.id);
  await settle();
  assert.equal(state.drawingList().includes(other), false);
  app.dismissNotice();
  release();
  await settle();
  const asked = app.choicePrompt.show;
  if (asked) app.resolveChoicePrompt('replace');
  await pending;
  await settle();
  assert.equal(asked, false);
  assert.equal(app.notice.text, '', 'no notice asks to pick a file again on a drawing that is gone');
  app.selectDrawing('circular');
  await settle();
});

// A switch away and back during the read leaves the same drawing and card shown, so the pick still holds (D-13).
test('a switch away and back while a Replace reads its new file leaves the Replace to ask and write', async () => {
  const { unbind } = await twoRecordsWithDepth(null);
  const [card] = circular.circularSources.map((source) => source.uid);
  const { file: slow, release } = slowGenbank('a.gb', ['A1']);
  app.dismissNotice();
  const pending = pickCardFile(card, 'gb', slow);
  await settle();
  app.selectDrawing('linear');
  await settle();
  app.selectDrawing('circular');
  await settle();
  release();
  await settle();
  assert.deepEqual(app.choicePrompt.items, ['#2 B1: b.tsv']);
  app.resolveChoicePrompt('replace');
  await pending;
  await settle();
  assert.equal(circular.circularSources[0].gb.name, 'a.gb');
  assert.deepEqual(depthNames(circular), [['a.tsv', null]]);
  assert.equal(app.notice.text, '');
  await app.undoHistory();
  await settle();
  unbind();
});

// Only what changes the pick ends it: a History step of another setting while the new file is read (the uploader's
// own step, a commit on focus-out, a Generate) leaves it, and its question and write follow.
test('a History step of another setting while a Replace reads its new file leaves the Replace to ask and write', async () => {
  const history = window.__GBDRAW_HISTORY__;
  const { unbind } = await twoRecordsWithDepth(null);
  const [card] = circular.circularSources.map((source) => source.uid);
  const { file: slow, release } = slowGenbank('a.gb', ['A1']);
  const pending = pickCardFile(card, 'gb', slow);
  await settle();
  await history.runUndoable('Change species', () => { circular.form.species = 'Picked while read'; });
  await settle();
  release();
  await settle();
  assert.deepEqual(app.choicePrompt.items, ['#2 B1: b.tsv']);
  app.resolveChoicePrompt('replace');
  await pending;
  await settle();
  assert.equal(circular.circularSources[0].gb.name, 'a.gb');
  assert.deepEqual(depthNames(circular), [['a.tsv', null]]);
  await app.undoHistory();
  await settle();
  assert.equal(circular.circularSources[0].gb.name, 'ab.gb');
  assert.equal(circular.form.species, 'Picked while read', 'the Replace is a step of its own: one Undo takes back the Replace only');
  await app.undoHistory();
  await settle();
  unbind();
});

// OV-3846 (D-05): a Replace in the same card continues each record by its
// record ID when every ID of both files is unique, else by place (D-20), so a
// file with the same records in another order keeps each Depth row with its
// record (A's Depth is not drawn on B), and the question names the record
// whose ID leaves.
test('a reordered Replace keeps each Depth row with its record ID, through Undo and Redo (OV-3846)', async () => {
  const history = window.__GBDRAW_HISTORY__;
  const { unbind } = await twoRecordsWithDepth(null);
  const [card] = circular.circularSources.map((source) => source.uid);
  await app.uploadCircularSourceFile(card, 'gb', genbank('ba.gb', ['B1', 50], ['A1', 40]));
  await settle();
  assert.equal(app.choicePrompt.show, false, 'no record leaves, so nothing is asked');
  assert.deepEqual(recordIds(circular), ['B1', 'A1']);
  assert.deepEqual(depthNames(circular), [[null, 'b.tsv'], ['a.tsv', null]]);
  await app.undoHistory();
  await settle();
  assert.deepEqual(recordIds(circular), ['A1', 'B1']);
  assert.deepEqual(depthNames(circular), [['a.tsv', null], [null, 'b.tsv']]);
  await app.redoHistory();
  await settle();
  assert.deepEqual(recordIds(circular), ['B1', 'A1']);
  assert.deepEqual(depthNames(circular), [[null, 'b.tsv'], ['a.tsv', null]]);
  assert.ok(history.getUndoCount() > 0);
  unbind();
});

test('a Replace whose record IDs repeat keeps the Depth rows by place (D-20)', async () => {
  const { unbind } = await twoRecordsWithDepth(null);
  const [card] = circular.circularSources.map((source) => source.uid);
  await app.uploadCircularSourceFile(card, 'gb', genbank('bb.gb', ['B1', 50], ['B1', 50]));
  await settle();
  assert.equal(app.choicePrompt.show, false);
  assert.deepEqual(recordIds(circular), ['B1', 'B1']);
  assert.deepEqual(depthNames(circular), [['a.tsv', null], [null, 'b.tsv']]);
  unbind();
});

test('a Replace whose new file lacks a record ID names that record and keeps the others with theirs', async () => {
  const { unbind } = await twoRecordsWithDepth(null);
  const [card] = circular.circularSources.map((source) => source.uid);
  const pending = app.uploadCircularSourceFile(card, 'gb', genbank('b.gb', ['B1', 50]));
  await settle();
  assert.equal(app.choicePrompt.show, true);
  assert.deepEqual(app.choicePrompt.items, ['#1 A1: a.tsv'], 'A1 leaves, not the record past the new file\'s last one');
  app.resolveChoicePrompt('replace');
  await pending;
  await settle();
  assert.deepEqual(recordIds(circular), ['B1']);
  assert.deepEqual(depthNames(circular), [[null, 'b.tsv']]);
  await app.undoHistory();
  await settle();
  assert.deepEqual(depthNames(circular), [['a.tsv', null], [null, 'b.tsv']]);
  unbind();
});

test('a reordered Replace in every drawing keeps each drawing\'s Depth rows with their record IDs', async () => {
  const { bindDrawingInputFileTree, markCircularDepthRows } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
  const { unbind } = await twoRecordsWithDepth(null);
  const out = app.drawingList.duplicateDrawing(circular.id);
  await settle();
  const copy = state.drawingOf(out.drawingId);
  bindDrawingInputFileTree(state.inputFiles, copy.slices.inputs, 'c_depth',
    [[state.inputFiles.registerFile(new File(['1\t1\n'], 'c.tsv')), null], [null, null]]);
  markCircularDepthRows(copy.slices.inputs, null);
  const [card] = copy.circularSources.map((source) => source.uid);
  const pending = app.uploadCircularSourceFile(card, 'gb', genbank('ba.gb', ['B1', 50], ['A1', 40]));
  await settle();
  assert.equal(app.choicePrompt.title, 'Replace input file?');
  app.resolveChoicePrompt('all');
  await settle();
  assert.equal(app.choicePrompt.show, false, 'no record leaves in either drawing');
  await pending;
  await settle();
  assert.deepEqual(depthNames(copy), [[null, null], ['c.tsv', null]]);
  app.selectDrawing(circular.id);
  await settle();
  assert.deepEqual(recordIds(circular), ['B1', 'A1']);
  assert.deepEqual(depthNames(circular), [[null, 'b.tsv'], ['a.tsv', null]]);
  app.drawingList.deleteDrawing(copy.id);
  await settle();
  unbind();
});

// OV-2869, OV-2903: a Session 46-50 whose cards drew one combined source kept
// each `#N` it named as the N-th record of all its cards' records, in card
// order. The first settled read places it: the Record select, the OFF records
// and the Record Order name that record's identity (a `#N` past the cards
// still held as loaded is dropped), and a Record select value that names one
// record by its record ID becomes that record's identity.
test('the first settled read places a Session\'s flat #N and a record ID Record select at their records', async () => {
  const { INPUTS_SLICE, installBoundInputs } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
  const { circularSourceInputs } = await import('../../gbdraw/web/js/services/input-types.js');
  const { circularDrawingRecordSet } = await import('../../gbdraw/web/js/services/record-options.js');
  app.selectDrawing('circular');
  circular.form.multi_record_canvas = false;
  while (circular.circularSources.length > 0) await app.removeCircularSourceCard(circular.circularSources[0].uid);
  await app.addCircularSourceFiles([genbank('a.gb', ['A1', 40]), genbank('b.gb', ['B1', 50], ['B2', 60])]);
  await settle();
  const [cardA, cardB] = circular.circularSources.map((card) => card.uid);
  // The cards as a Load of that Session installs them (`c_legacy_record_cards`).
  const loadedInputs = () => {
    const captured = INPUTS_SLICE.capture(circular.slices.inputs);
    const marks = circularSourceInputs('gb', circular.circularSources)
      .map(({ uid, primaryFile, pairedFile }) => ({ uid, primaryFile, pairedFile, recordIds: null }));
    installBoundInputs(state.inputFiles, circular.slices.inputs, { ...captured, files: { ...captured.files, c_legacy_record_cards: marks } });
  };
  loadedInputs();
  circular.form.circular_record_selector = '#2';
  circular.recordsOff.splice(0, Infinity, '#3');
  circular.adv.multi_record_positions = [{ selector: '#3', row: 1 }, { selector: '#2', row: 2 }];
  await app.refreshCircularRecordOrder();
  await settle();
  // Flat #2 is B's first record (A holds one), not B's second.
  assert.deepEqual(circularDrawingRecordSet(circular.circularRecordList.value, circular).records.map((record) => record.value), [`${cardB}:1`]);
  assert.equal(circular.form.circular_record_selector, `${cardB}:1`);
  assert.deepEqual([...circular.recordsOff], [`${cardB}:2`]);
  const rowOf = (key) => circular.adv.multi_record_positions.find((position) => position.selector === key)?.row;
  assert.deepEqual([rowOf(`${cardB}:2`), rowOf(`${cardB}:1`)], [1, 2]);
  assert.equal(circular.adv.multi_record_positions.some((position) => position.selector.startsWith('#')), false);
  // A record ID names one record: the Record select takes its identity.
  circular.form.circular_record_selector = 'B2';
  circular.recordsOff.splice(0);
  await app.refreshCircularRecordOrder();
  await settle();
  assert.equal(circular.form.circular_record_selector, `${cardB}:2`);
  // A #N past the cards still held as loaded names no record now: it is dropped.
  loadedInputs();
  await app.setCircularSourceFile(cardA, 'gb', genbank('a2.gb', ['A1', 40], ['A3', 45]));
  await settle();
  circular.form.circular_record_selector = '#2';
  circular.recordsOff.splice(0, Infinity, '#3');
  await app.refreshCircularRecordOrder();
  await settle();
  assert.equal(circular.form.circular_record_selector, '');
  assert.deepEqual([...circular.recordsOff], []);
  assert.ok(cardA);
});

// OV-2906: a CLI Session of one-record files names its Record Order rows by
// record ID (`--multi_record_position BA000007.3@1`), and its committed
// records carry no selector to read the ID from, so Load keeps the token.
// The first settled read places each row at the record of that ID.
test('the first settled read places a Record Order row named by record ID at its record', async () => {
  app.selectDrawing('circular');
  circular.form.multi_record_canvas = true;
  while (circular.circularSources.length > 0) await app.removeCircularSourceCard(circular.circularSources[0].uid);
  await app.addCircularSourceFiles([genbank('a.gb', ['A1', 40]), genbank('b.gb', ['B1', 50]), genbank('c.gb', ['C1', 60])]);
  await settle();
  const [cardA, cardB, cardC] = circular.circularSources.map((card) => card.uid);
  circular.adv.multi_record_positions = [{ selector: 'A1', row: 1 }, { selector: 'C1', row: 2 }, { selector: 'B1', row: 2 }];
  await app.refreshCircularRecordOrder();
  await settle();
  assert.deepEqual(circular.adv.multi_record_positions.map(({ selector, row }) => [selector, row]),
    [[cardA, 1], [cardC, 2], [cardB, 2]]);
  circular.form.multi_record_canvas = false;
});
