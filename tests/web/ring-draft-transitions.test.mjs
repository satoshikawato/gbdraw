// #1777 review 7: the draft's similarity rings through a rerender of the committed request, a Generate after a Load
// that lost a ring's genome, a ring label with a comma, and a ring edit beside another drawing's LOSAT cache rows.
// - OV-3194: a rerender of the committed request (a Rotate, an Align, a placement: R1 (c)) replaces only the committed
//   Session; the draft's ring inputs, series, label list and stack rows stay as each kind of ring edit left them.
// - OV-3195: a Generate after a replay Load that lost ring 0's genome gives each ring the genetic code, label and row
//   it searched it with, and the next Generate and Add Seq read the same rings.
// - OV-3199: a Generate that searched no ring, after a replay Load that lost every ring's genome, leaves the rings.
// - OV-3193: a ring label with a comma names no later ring; OV-3200: nor does an older Session's label list in a replay.
// - OV-3196: a ring edit clears only its drawing's LOSAT cache-info rows.
// - OV-2317: while a run processes, the ring controls it would undo refuse in their handlers, as their controls are disabled.
// - OV-2445: a Generate's History step holds its ring adoption (series, stack rows, replayed tables) before and after it,
//   so the Undo of an earlier stack edit, past the Generate, finds the rows on their rings.
// Generate runs as production builds it: the rings its ring keys read (`searchedRingSources`), the request's rings
// (`losatRequestRings`) and the request builder (`buildCanonicalRenderRequest`), then the composition root's adoption.
import assert from 'node:assert/strict';
import { test } from 'node:test';
import { isDeepStrictEqual } from 'node:util';
import { modeDrawing } from './helpers/drawing-state.mjs';
import { readSavedSession, sessionLoadEvent } from './helpers/session-documents.mjs';
import { installFakeSvgDom } from './fake-svg-dom.mjs';
import { installSessionImportWorker } from './helpers/session-import-node.mjs';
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

const { state } = await import('../../gbdraw/web/js/state.js');
await (await import('./helpers/drawing-state.mjs')).addStartLinearDrawing();
const sessionConfig = await import('../../gbdraw/web/js/services/config.js');
const { buildCanonicalRenderRequest } = await import('../../gbdraw/web/js/services/session-request.js');
const {
  createCircularConservationSources, createCircularConservationSeriesPanel, createCircularConservationComparisonFiles
} = await import('../../gbdraw/web/js/app/circular-conservation.js');
const { createCircularTrackSlotEditor } = await import('../../gbdraw/web/js/app/circular-track-slots.js');
const { ringGenomeFileLists } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
const {
  circularRingSources, isManagedConservationSlot, orderedConservationSources
} = await import('../../gbdraw/web/js/services/conservation-series.js');
const ringKeys = await import('../../gbdraw/web/js/services/circular-conservation-keys.js');
const { readFileText } = await import('../../gbdraw/web/js/services/file-content-cache.js');
const { ringIdentityDefects } = await import('./helpers/ring-identity.mjs');
const { transformLegacyResultSvg } = await import('../../gbdraw/web/js/app/app-setup.js');
const { exportSession, importSession } = callerSession(sessionConfig, state, await sessionRollbackPort(state));
// Each drawing's LOSAT result rows, as the History snapshot service keeps them (D-221): an edit reaches one drawing's.
/** @type {Map<string, readonly object[]>} */
const losatRowsByDrawing = new Map();
/** @type {import('../../gbdraw/web/js/services/losat-cache.js').EditLosatRows} */
const editLosatRows = (drawingId, edit) => { losatRowsByDrawing.set(drawingId, edit(losatRowsByDrawing.get(drawingId) ?? [])); };

const circular = () => modeDrawing(state, 'circular');
sessionConfig.installShownDrawing('circular');
// The composition root's admission (`shownAction`): a handler that passes 'not-during-run' is refused while a run
// processes (`running`), as `sessionOperationAvailability('not-during-run')` refuses it.
let running = false;
const RUN_BUSY = Object.freeze({ status: 'busy', reason: 'Generating diagram. Retry after generation finishes.' });
const shownAction = (mode, action, operation = 'mutation') => (
  operation === 'not-during-run' && running ? RUN_BUSY : action(modeDrawing(state, mode))
);
const askingStackPorts = () => ({
  askChoice: async () => null, runUndoable: (_label, fn) => fn(), busy: () => false, rows: () => [], mode: 'circular'
});
const editor = createCircularTrackSlotEditor({ state });
const { applyIntentPatch, buildIntentPatch } = await import('../../gbdraw/web/js/services/history.js');
const sources = createCircularConservationSources({
  state, buildIntentPatch, applyIntentPatch, editLosatRows, askingStackPorts,
  syncCircularConservationSlots: (drawing) => editor.syncCircularConservationSlots(drawing),
  rekeyCircularConservationRows: (drawing, keyChanges) => editor.rekeyCircularConservationRows(drawing, keyChanges),
  circularConservationRowsLeaving: (drawing, entries, keyChanges) => editor.circularConservationRowsLeaving(drawing, entries, keyChanges)
});
const panel = createCircularConservationSeriesPanel({
  state, shownAction, shownDrawingOfMode: (mode) => modeDrawing(state, mode), editLosatRows,
  circularConservationFastaInput: { value: null },
  reconcileCircularConservation: sources.reconcileCircularConservation,
  refreshCircularConservationSlots: sources.refreshCircularConservationSlots,
  askRingSourceRemoval: sources.askRingSourceRemoval
});
const files = createCircularConservationComparisonFiles({
  state, shownAction, editLosatRows, runUndoable: async () => undefined,
  setRingGenomeLists: sources.setRingGenomeLists,
  setCircularConservationSourceFiles: sources.setCircularConservationSourceFiles,
  reconcileCircularConservation: sources.reconcileCircularConservation,
  refreshCircularConservationSlots: sources.refreshCircularConservationSlots,
  askRingSourceRemoval: sources.askRingSourceRemoval
});

/** A text file as the uploader hands it: `arrayBuffer` lets Generate's serializer read it. */
const textFile = (name, text) => ({
  name, type: 'text/plain', size: text.length, lastModified: 0, data: btoa(text),
  arrayBuffer: async () => new TextEncoder().encode(text).buffer
});
const genome = (same, bases) => (same ? textFile('sequence.fasta', `>r\n${bases}\n`) : textFile(`g_${bases}.fasta`, `>r\n${bases}\n`));
const REFERENCE_GENBANK = 'LOCUS       REFERENCE                   8 bp    DNA     linear   UNK 01-JAN-1980\nFEATURES             Location/Qualifiers\nORIGIN\n        1 aaccggtt\n//\n';
const addSeq = (file) => files.addCircularConservationComparisonFile(/** @type {any} */ ({ target: { files: [file], value: 'x' } }));
const ringRows = (drawing) => drawing.adv.circular_track_slots.filter((slot) => isManagedConservationSlot(slot));
const bases = async (file) => (await readFileText(state.inputFiles.fileOf(file))).split('\n')[1];

/**
 * What the last `generate` adoption changed (`adoptCircularRingResult`'s answer): the rings right before and right after
 * it wrote, which its Generate's History step holds (OV-2445).
 * @type {{ before: unknown, after: unknown } | null}
 */
let adopted = null;
/**
 * A LOSAT Generate of the draft's rings as production runs it: the rings its ring keys read, their tables, the request's
 * rings and the request builder, then the composition root's adoption of the request with Generate's own rings.
 * `duringSearch` is an edit made while the run searches: after the request is built, before the adoption.
 * @param {import('../../gbdraw/web/js/state.js').DrawingState} drawing
 * @param {(drawing: import('../../gbdraw/web/js/state.js').DrawingState) => void} [duringSearch]
 */
const generate = async (drawing, duringSearch = () => {}) => {
  const searched = ringKeys.searchedRingSources(drawing);
  const filesData = await sessionConfig.serializeActiveRenderFiles(state, drawing);
  const tables = searched.map((ring, index) => ({
    name: `${ring.fileName.replace(/\.[^.]+$/, '')}.circular_conservation.losatn.tsv`,
    text: `q\ts\t100\t8\t0\t0\t1\t8\t1\t8\t1e-9\t2${index}\n`
  }));
  const canonical = buildCanonicalRenderRequest({
    state, drawing, filesData,
    resolvedCircularConservation: ringKeys.losatRequestRings(searched, tables, ringGenomeFileLists(filesData.c_conservation_fastas))
  });
  // Like production, a Generate with no ring genome searches no ring and adopts no ring result.
  duringSearch(drawing);
  const ringAdoption = searched.length === 0 ? null : { searched };
  adopted = sources.adoptCircularRingResult(drawing, (installRings) => sessionConfig.adoptCanonicalRenderArtifacts(canonical, {
    adoptOwnedRequest: true, drawing, conservationPairs: ringKeys.NO_CONSERVATION_PAIRS, installRings
  }), ringAdoption);
  assert.equal(drawing.files.c_conservation_blasts_source, 'losat-cache', 'the Generate adopted a LOSAT-cache result');
  return canonical;
};
/**
 * A rerender of the committed request (a Rotate): the candidate of the committed request, adopted as
 * `runCommittedCanonicalCandidateInternal` adopts it, through the composition root's adoption (no ring adoption).
 * @param {import('../../gbdraw/web/js/state.js').DrawingState} drawing
 * @param {Parameters<typeof sessionConfig.adoptCanonicalRenderArtifacts>[0]} canonical
 */
const rerender = (drawing, canonical) => sources.adoptCircularRingResult(drawing, (installRings) => sessionConfig.adoptCanonicalRenderArtifacts(
  canonical, { adoptOwnedRequest: true, drawing, conservationPairs: 'committed', installRings }
), null);

/** Everything of the draft's rings a rerender of the committed request must leave as it is. */
const draftRings = (drawing) => JSON.parse(JSON.stringify({
  series: drawing.circularConservation.series,
  labels: drawing.circularConservation.labels,
  fastas: ringGenomeFileLists(drawing.files.c_conservation_fastas).map((list) => list.map((file) => file.fileId)),
  blasts: drawing.files.c_conservation_blasts.map((file) => file.fileId),
  blastsSource: drawing.files.c_conservation_blasts_source,
  rows: ringRows(drawing).map((slot) => [slot.id, slot.width, slot.params.series_key, slot.params.label])
}));

const placeReference = (drawing) => {
  drawing.circularSources.splice(0, drawing.circularSources.length,
    { uid: 'record-1', gb: state.inputFiles.registerFile(textFile('reference.gb', REFERENCE_GENBANK)), gff: null, fasta: null });
  drawing.circularRecordList.value = [{ uid: 'record-1', k: 1, identity: 'record-1', selector: '#1', record_id: 'REFERENCE',
    record_length: 8, detectedTopology: 'linear' }];
  drawing.circularConservation.enabled = true;
  drawing.adv.circular_track_slots_enabled = true;
};
const clearRings = (drawing) => {
  while (drawing.circularConservation.series.length > 0) files.removeCircularConservationSource(0);
  sources.setRingGenomeLists(drawing, [], { setsFile: false, series: 'removed' });
  drawing.circularConservation.labels = '';
  drawing.adv.circular_track_slots.splice(0, drawing.adv.circular_track_slots.length,
    ...drawing.adv.circular_track_slots.filter((slot) => !isManagedConservationSlot(slot)));
};
/** Rings GA, GB, GC of genomes AAAAA, CCCCC, GGGGG with codes 11, 4, 2 and rows 10, 11, 12 px wide. */
const threeRings = async (same) => {
  const drawing = circular();
  clearRings(drawing);
  placeReference(drawing);
  for (const ring of ['AAAAA', 'CCCCC', 'GGGGG']) await addSeq(genome(same, ring));
  drawing.circularConservation.series.forEach((entry, index) => Object.assign(entry, {
    label: `G${'ABC'[index]}`, color: ['#110000', '#001100', '#000011'][index], losat_gencode: [11, 4, 2][index]
  }));
  sources.refreshCircularConservationSlots(drawing);
  ringRows(drawing).forEach((slot, index) => { slot.width = `${10 + index}px`; });
  return drawing;
};

/** Each kind of ring edit after a Generate, as the review's q4 probe made them. */
const EDITS = {
  'Remove series 1': () => files.removeCircularConservationSource(1),
  'Remove series 0': () => files.removeCircularConservationSource(0),
  'Move series 0 down': () => panel.moveCircularConservationSeries(0, 1),
  'a label and colour': (drawing) => {
    Object.assign(drawing.circularConservation.series[0], { label: 'EDITED', color: '#abcdef' });
    panel.refreshCircularConservationSlots();
  },
  'a genetic code': (drawing) => { drawing.circularConservation.series[2].losat_gencode = 25; },
  'Add Seq': () => addSeq(textFile('new.fasta', '>r\nTTTTT\n')),
  'a ring row\'s Add file': () => files.addRingRowFiles(1, /** @type {any} */ ({ target: { files: [textFile('plasmid.fasta', '>p\nACACA\n')], value: 'x' } })),
  'a stack row\'s width': (drawing) => { ringRows(drawing)[2].width = '30px'; }
};

test('a rerender of the committed request leaves the draft\'s rings as each ring edit left them (#1777 review 7, OV-3194)', async () => {
  /** Each edit after which the rerender changed the draft's rings or broke their identity. */
  const changed = [];
  for (const same of [false, true]) {
    for (const [name, edit] of Object.entries(EDITS)) {
      const drawing = await threeRings(same);
      const canonical = await generate(drawing);
      await edit(drawing);
      const edited = draftRings(drawing);
      rerender(drawing, canonical);
      const where = `${name} (${same ? 'sequence.fasta x3' : 'distinct files'})`;
      if (!isDeepStrictEqual(draftRings(drawing), edited)) changed.push(`${where}: the draft's rings changed`);
      if (ringIdentityDefects(drawing).length > 0) changed.push(`${where}: ${ringIdentityDefects(drawing).join('; ')}`);
      clearRings(drawing);
    }
  }
  assert.deepEqual(changed, [], 'the draft\'s rings after a rerender of the committed request');
});

test('a Generate after a replay Load that lost ring 0\'s genome gives each ring its own code, label and row (#1777 review 7, OV-3195)', async () => {
  let drawing = await threeRings(false);
  await generate(drawing);
  const rows = Object.fromEntries(ringRows(drawing).map((slot) => [slot.params.label, [slot.id, slot.width]]));
  const result = await exportSession('ring loss', { askChoice: async () => 'download' });
  const saved = await readSavedSession(result.blob);
  const savedDrawing = saved.drawings.find((candidate) => candidate.mode === 'circular');
  savedDrawing.webFiles.bindings.c_conservation_fastas[0].forEach((file, index) => { file.resourceId = `missing-0-${index}`; });
  const loaded = await importSession(await sessionLoadEvent(saved),
    { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
  assert.equal(loaded.status, 'ok');
  drawing = circular();
  sources.reconcileLoadedCircularConservation(drawing, true);
  /** The rings as drawn and as the next Generate searches them: label, genome bases, genetic code, stack row. */
  const rings = async () => {
    const drawn = await Promise.all(orderedConservationSources(circularRingSources(drawing), drawing.circularConservation)
      .map(async (ring) => {
        const row = ringRows(drawing).find((slot) => slot.params.series_key === ring.sourceKey);
        return [ring.label, ring.losat_gencode, row ? [row.id, row.width] : null];
      }));
    const searched = await Promise.all(ringKeys.searchedRingSources(drawing)
      .map(async (ring) => [ring.label, (await Promise.all(ring.files.map(bases))).join('+'), ring.losat_gencode]));
    return { drawn, searched };
  };
  assert.deepEqual((await rings()).searched, [['GB', 'CCCCC', 4], ['GC', 'GGGGG', 2]], 'the Load lost ring 0\'s genome');
  await generate(drawing);
  const afterGenerate = {
    drawn: [['GB', 4, rows.GB], ['GC', 2, rows.GC]],
    searched: [['GB', 'CCCCC', 4], ['GC', 'GGGGG', 2]]
  };
  assert.deepEqual(await rings(), afterGenerate, 'the Generate after the Load');
  assert.equal(ringGenomeFileLists(drawing.files.c_conservation_fastas).length, drawing.files.c_conservation_blasts.length,
    'one genome list per table');
  assert.deepEqual(ringIdentityDefects(drawing), []);
  await generate(drawing);
  assert.deepEqual(await rings(), afterGenerate, 'the next Generate');
  await addSeq(textFile('g_TTTTT.fasta', '>r\nTTTTT\n'));
  const added = await rings();
  assert.deepEqual(added.drawn.slice(0, 2), afterGenerate.drawn, 'Add Seq keeps the rings before it');
  assert.deepEqual(added.searched, [...afterGenerate.searched, ['g_TTTTT', 'TTTTT', 1]], 'then Add Seq');
  assert.deepEqual(ringIdentityDefects(drawing), []);
  clearRings(drawing);
});

test('a Generate after a replay Load that lost every ring\'s genome leaves each ring\'s code, label and row (#1777 review 8, OV-3199)', async () => {
  let drawing = await threeRings(false);
  await generate(drawing);
  const result = await exportSession('every ring lost', { askChoice: async () => 'download' });
  const saved = await readSavedSession(result.blob);
  saved.drawings.find((candidate) => candidate.mode === 'circular').webFiles.bindings.c_conservation_fastas
    .forEach((list, place) => list.forEach((file, index) => { file.resourceId = `missing-${place}-${index}`; }));
  const loaded = await importSession(await sessionLoadEvent(saved),
    { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
  assert.equal(loaded.status, 'ok');
  drawing = circular();
  sources.reconcileLoadedCircularConservation(drawing, true);
  assert.deepEqual(ringKeys.searchedRingSources(drawing), [], 'the Load lost every ring\'s genome');
  const view = () => ({
    series: drawing.circularConservation.series.map((entry) => [entry.label, entry.losat_gencode]),
    rows: ringRows(drawing).map((slot) => [slot.id, slot.width, slot.params.label])
  });
  const loadedRings = view();
  assert.deepEqual(loadedRings.series, [['GA', 11], ['GB', 4], ['GC', 2]]);
  assert.deepEqual(loadedRings.rows.map(([, width]) => width), ['10px', '11px', '12px']);
  await generate(drawing);
  assert.deepEqual(view(), loadedRings, 'a Generate that searched no ring');
  assert.deepEqual(ringIdentityDefects(drawing), []);
  clearRings(drawing);
});

test('a Generate\'s History step gives back its ring adoption as one value, so an earlier step\'s Undo finds the rows on their rings (OV-2445)', async () => {
  for (const same of [false, true]) {
    const drawing = await threeRings(same);
    // The History intent holds the stack rows as one array: a stack edit's Undo puts back the array its step began with.
    const rowsBeforeEdit = structuredClone(drawing.adv.circular_track_slots);
    const beforeEdit = draftRings(drawing);
    ringRows(drawing)[0].width = '30px';
    const rowsAfterEdit = structuredClone(drawing.adv.circular_track_slots);
    const edited = draftRings(drawing);
    // Generate: its step holds the rings as its adoption found and left them (`adoptCircularRingResult`'s answer).
    await generate(drawing);
    const { before, after } = /** @type {NonNullable<typeof adopted>} */ (adopted);
    const generated = draftRings(drawing);
    assert.notDeepEqual(generated.rows.map((row) => row[2]), edited.rows.map((row) => row[2]), 'the Generate re-keyed the rows');
    const where = same ? 'sequence.fasta x3' : 'distinct files';
    // Undo the Generate, then the stack edit; Redo both; Undo both again.
    sources.installAdoptedRings(drawing, before);
    assert.deepEqual(draftRings(drawing), edited, `${where}: Undo of the Generate`);
    drawing.adv.circular_track_slots.splice(0, drawing.adv.circular_track_slots.length, ...structuredClone(rowsBeforeEdit));
    assert.deepEqual(draftRings(drawing), beforeEdit, `${where}: then Undo of the stack edit`);
    assert.deepEqual(ringIdentityDefects(drawing), [], `${where}: after the Undos`);
    drawing.adv.circular_track_slots.splice(0, drawing.adv.circular_track_slots.length, ...structuredClone(rowsAfterEdit));
    sources.installAdoptedRings(drawing, after);
    assert.deepEqual(draftRings(drawing), generated, `${where}: Redo of both`);
    assert.deepEqual(ringIdentityDefects(drawing), [], `${where}: after the Redos`);
    sources.installAdoptedRings(drawing, before);
    drawing.adv.circular_track_slots.splice(0, drawing.adv.circular_track_slots.length, ...structuredClone(rowsBeforeEdit));
    assert.deepEqual(ringIdentityDefects(drawing), [], `${where}: Undo of both again`);
    // The next Generate searches the rings the rows are on.
    await generate(drawing);
    assert.deepEqual(ringIdentityDefects(drawing), [], `${where}: the next Generate`);
    clearRings(drawing);
  }
});

// Review of 19062f0c6, HIGH 1: the adoption's answer holds the rings as the adoption found and left them, not as the run
// found them, so an edit made while the run searched (a stack row that is no ring, Track type, Separate Strands, a Wrap
// Rows setting) is in both, and the Undo of the Generate, or a failed Generate's rollback, keeps it.
test('a Generate\'s adoption answers the rings as it found and left them, so an edit made during the search stays (OV-2445)', async () => {
  const drawing = await threeRings(false);
  const layout = () => ({
    otherRows: drawing.adv.circular_track_slots.filter((slot) => !isManagedConservationSlot(slot)).map((slot) => slot.id),
    trackType: drawing.form.track_type, strands: drawing.form.separate_strands, normalize: drawing.form.normalize_length
  });
  const original = layout();
  const editedRows = draftRings(drawing).rows;
  await generate(drawing, () => {
    const slots = drawing.adv.circular_track_slots;
    const at = slots.findIndex((slot, index) => !isManagedConservationSlot(slot) && slots[index + 1]
      && !isManagedConservationSlot(slots[index + 1]) && editor.canMoveCircularTrackSlot(index, 1));
    assert.ok(at >= 0, 'a stack row that is no ring moves');
    editor.moveCircularTrackSlot(at, at + 1);
    drawing.form.track_type = drawing.form.track_type === 'middle' ? 'tuckin' : 'middle';
    drawing.form.separate_strands = !drawing.form.separate_strands;
    drawing.form.normalize_length = !drawing.form.normalize_length;
  });
  const edited = layout();
  assert.notDeepEqual(edited, original);
  assert.ok(adopted, 'a Generate that searched rings answers its adoption');
  const generatedRows = draftRings(drawing).rows;
  assert.notDeepEqual(generatedRows.map((row) => row[2]), editedRows.map((row) => row[2]), 'the adoption re-keyed the rows');
  sources.installAdoptedRings(drawing, adopted.before);
  assert.deepEqual(layout(), edited, 'the Undo of the Generate keeps the edits made during its search');
  assert.deepEqual(draftRings(drawing).rows.map((row) => row[2]), editedRows.map((row) => row[2]), 'and gives the rows their keys back');
  assert.deepEqual(ringIdentityDefects(drawing), [], 'after the Undo');
  sources.installAdoptedRings(drawing, adopted.after);
  assert.deepEqual(layout(), edited, 'the Redo keeps them');
  assert.deepEqual(draftRings(drawing).rows, generatedRows, 'and gives the adopted rows back');
  const canonical = await generate(drawing);
  assert.equal(rerender(drawing, canonical), null, 'a rerender of the committed request adopts no ring and answers none');
  Object.assign(drawing.form, { track_type: original.trackType, separate_strands: original.strands, normalize_length: original.normalize });
  clearRings(drawing);
});

// Review r2 of 688f9e1a8, MEDIUM 2 (D-38 A): a value typed while the search runs, in a field that keeps the focus until
// after the commit (a ring's label, a ring row's width), is one History step that closes after the Generate's, so its
// Undo comes first. The Generate's step holds only the values its adoption changed, so its Undo and Redo leave that
// value as the step before it left it, and the Undo of both gives back the value the drawing had before the Generate.
test('the Undo and Redo of a Generate give back only what its adoption changed, so a value typed across its commit stays the user\'s (D-38)', async () => {
  const drawing = await threeRings(false);
  const typed = () => [drawing.circularConservation.series[1].label, ringRows(drawing)[2].width];
  const original = typed();
  const keyed = () => ({ series: drawing.circularConservation.series.map((entry) => entry.sourceKey),
    rows: ringRows(drawing).map((slot) => slot.params.series_key) });
  const draftKeys = keyed();
  await generate(drawing, () => {
    drawing.circularConservation.series[1].label = 'typed during the search';
    ringRows(drawing)[2].width = '30px';
    sources.refreshCircularConservationSlots(drawing);
  });
  const { before, after } = /** @type {NonNullable<typeof adopted>} */ (adopted);
  const adoptedKeys = keyed();
  assert.notDeepEqual(adoptedKeys, draftKeys, 'the adoption re-keyed the rings');
  // The typed step's Undo: the values typed go back (its own step began before the adoption).
  drawing.circularConservation.series[1].label = original[0];
  ringRows(drawing)[2].width = original[1];
  sources.refreshCircularConservationSlots(drawing);
  sources.installAdoptedRings(drawing, before);
  assert.deepEqual(typed(), original, 'the Undo of the Generate leaves the values as the typed step\'s Undo left them');
  assert.deepEqual(keyed(), draftKeys, 'and gives the rings their keys back');
  assert.deepEqual(ringIdentityDefects(drawing), [], 'after the Undo of both');
  sources.installAdoptedRings(drawing, after);
  assert.deepEqual(typed(), original, 'the Redo of the Generate does not type them either');
  assert.deepEqual(keyed(), adoptedKeys, 'and gives the adopted keys back');
  assert.deepEqual(ringIdentityDefects(drawing), [], 'after the Redo');
  clearRings(drawing);
});

test('while a run processes, each ring control a Generate\'s adoption would undo refuses and changes no ring (OV-2317)', async () => {
  const drawing = await threeRings(false);
  await generate(drawing);
  const replayed = draftRings(drawing);
  const ringFile = () => ({ target: { files: [textFile('late.fasta', '>r\nTTTTT\n')], value: 'x' } });
  const CONTROLS = {
    'the source radio (Upload BLAST TSV)': () => panel.changeCircularConservationSource('upload'),
    'Add comparison sequence': () => files.addCircularConservationComparisonFile(/** @type {any} */ (ringFile())),
    'a ring row\'s Add file': () => files.addRingRowFiles(1, /** @type {any} */ (ringFile())),
    'a ring row\'s file remove': () => files.removeRingRowFile(0, 0),
    'Move series': () => panel.moveCircularConservationSeries(0, 1),
    'Remove series': () => files.removeCircularConservationSource(1),
    'Re-assign colors': () => panel.reassignCircularConservationColors()
  };
  running = true;
  try {
    for (const [name, control] of Object.entries(CONTROLS)) {
      assert.deepEqual(await control(), RUN_BUSY, `${name} answers the run's busy reason`);
      assert.deepEqual(draftRings(drawing), replayed, `${name} changes no ring while the run processes`);
    }
  } finally {
    running = false;
  }
  await panel.changeCircularConservationSource('upload');
  assert.equal(drawing.circularConservation.source, 'upload', 'after the run the radio applies');
  clearRings(drawing);
  drawing.circularConservation.source = 'losat';
});

/** The stack as rings (by label) and other rows (by id), with `|` at the Axis: the rows before it are outside. */
const stackSides = (drawing) => {
  const byKey = new Map(drawing.circularConservation.series.map((entry) => [String(entry.sourceKey), String(entry.label)]));
  const names = drawing.adv.circular_track_slots.map((slot) => (
    isManagedConservationSlot(slot) ? byKey.get(String(slot.params.series_key)) ?? `?${slot.id}` : slot.id));
  names.splice(Number(drawing.adv.circular_track_slots_axis_index), 0, '|');
  return names;
};
/** Rings GA, GB, GC with GA's row outside the Axis (Row actions: Move outside Axis) and Ticks between GB's and GC's rows. */
const ringsAcrossAxis = async () => {
  const drawing = await threeRings(false);
  const at = (id) => drawing.adv.circular_track_slots.findIndex((slot) => slot.id === id);
  const [ringA, , ringC] = ringRows(drawing).map((slot) => slot.id);
  editor.moveCircularTrackSlotOutside(at(ringA));
  editor.moveCircularTrackSlot(at('ticks'), at(ringC));
  assert.deepEqual(stackSides(drawing), ['GA', '|', 'features', 'GB', 'ticks', 'GC', 'gc_content', 'gc_skew']);
  return drawing;
};

// Review of 19062f0c6, MEDIUM 2 (D-24 A): Move series follows the stack's rule. A move that would swap a ring row across
// the Axis is refused, as the stack's arrows refuse a move across it (one predicate); on one side the list, the rows and
// the drawn rings keep one order (D-14), and a row that is no ring keeps its place. With Use custom stack off no row
// draws, so the list moves freely.
test('Move series never moves a ring across the Axis; on one side the list and the stack rows keep one order (D-24)', async () => {
  const drawing = await ringsAcrossAxis();
  const labels = () => drawing.circularConservation.series.map((entry) => entry.label);
  assert.equal(panel.canMoveCircularConservationSeries(0, 1), false, 'GA (outside) and GB (inside): Move series inward is disabled');
  assert.equal(panel.canMoveCircularConservationSeries(1, -1), false, 'and GB\'s Move series outward too');
  panel.moveCircularConservationSeries(0, 1);
  panel.moveCircularConservationSeries(1, -1);
  assert.deepEqual(labels(), ['GA', 'GB', 'GC'], 'the refused moves leave the list');
  assert.deepEqual(stackSides(drawing), ['GA', '|', 'features', 'GB', 'ticks', 'GC', 'gc_content', 'gc_skew'], 'and the stack');
  assert.equal(panel.canMoveCircularConservationSeries(1, 1), true, 'GB and GC are both inside');
  panel.moveCircularConservationSeries(1, 1);
  assert.deepEqual(labels(), ['GA', 'GC', 'GB']);
  assert.deepEqual(stackSides(drawing), ['GA', '|', 'features', 'GC', 'ticks', 'GB', 'gc_content', 'gc_skew'],
    'the rows take the list order in their places; Ticks keeps its place');
  assert.deepEqual(ringIdentityDefects(drawing), [], 'after the moves');
  drawing.adv.circular_track_slots_enabled = false;
  assert.equal(panel.canMoveCircularConservationSeries(0, 1), true, 'with Use custom stack off the list moves freely');
  drawing.adv.circular_track_slots_enabled = true;
  clearRings(drawing);
});

// OV-3958 (found in the review fixes, D-24 applied): a Move series made while Use custom stack is off may put a ring that
// the stack holds outside the Axis after one inside it. Turning the stack on again keeps each row on its side; the rows
// take the list order on each side, and the list takes the rows' order, so the list, the rows and the drawn rings
// keep one order.
test('turning Use custom stack on after a Move series made while it was off keeps each ring on its side of the Axis (OV-3958)', async () => {
  const drawing = await ringsAcrossAxis();
  editor.setCircularTrackSlotsEnabled(false);
  panel.moveCircularConservationSeries(0, 1);
  panel.moveCircularConservationSeries(2, -1);
  assert.deepEqual(drawing.circularConservation.series.map((entry) => entry.label), ['GB', 'GC', 'GA'], 'the list moved freely');
  editor.setCircularTrackSlotsEnabled(true);
  assert.deepEqual(stackSides(drawing), ['GA', '|', 'features', 'GB', 'ticks', 'GC', 'gc_content', 'gc_skew'],
    'GA stays outside; GB and GC take the list order inside');
  assert.deepEqual(drawing.circularConservation.series.map((entry) => entry.label), ['GA', 'GB', 'GC'], 'the list takes the rows\' order');
  assert.deepEqual(ringIdentityDefects(drawing), [], 'after the stack is on again');
  clearRings(drawing);
});

// Review r2 of 688f9e1a8, HIGH 1: a change of the series order while a Generate searches (here Use custom stack turned
// on after a Move series made while it was off, as a handler that skipped the run's admission would make it) leaves the
// draft's rings those it searched in another order. The adoption finds each draft ring by its genome files, so each
// ring keeps its own stack row (its side of the Axis, its width, its id) and the label typed during the search, and
// the list ends in the rows' order. Before, every ring row went and came back as a new row inside the Axis.
test('a series order changed while a Generate searches keeps each ring\'s own stack row and values (review r2 HIGH 1)', async () => {
  const drawing = await ringsAcrossAxis();
  const rows = () => ringRows(drawing).map((slot) => [slot.id, slot.width]);
  const ownRows = rows();
  editor.setCircularTrackSlotsEnabled(false);
  panel.moveCircularConservationSeries(0, 1);
  await generate(drawing, () => {
    editor.setCircularTrackSlotsEnabled(true);
    drawing.circularConservation.series[0].label = 'GA renamed during the search';
    sources.refreshCircularConservationSlots(drawing);
  });
  assert.deepEqual(stackSides(drawing),
    ['GA renamed during the search', '|', 'features', 'GB', 'ticks', 'GC', 'gc_content', 'gc_skew'],
    'GA stays outside the Axis with the label typed during the search; Ticks keeps its place');
  assert.deepEqual(rows(), ownRows, 'each ring keeps its own row and width');
  assert.deepEqual(drawing.circularConservation.series.map((entry) => entry.label), ['GA renamed during the search', 'GB', 'GC'],
    'the list takes the rows\' order');
  assert.deepEqual(ringIdentityDefects(drawing), [], 'after the adoption');
  clearRings(drawing);
});

// #1777 review 5, kept by the adoption itself: three rings of `sequence.fasta` files of one size and date carry keys
// that name files by name, size and date, so after the first goes and a new one comes the three carry the keys the
// first three had. A Generate's adoption tells the rings apart by their files: the two rings left keep their own rows,
// the new ring (not searched) takes none of them, and the searched ring the draft lost comes back with a new row.
test('a ring change while a Generate searches keeps the rows of the rings left, though their keys repeat (#1777 review 5)', async () => {
  const drawing = await threeRings(true);
  const rowOf = (label) => {
    const key = drawing.circularConservation.series.find((entry) => entry.label === label)?.sourceKey;
    const slot = ringRows(drawing).find((row) => row.params.series_key === key);
    return slot ? [slot.id, slot.width] : null;
  };
  const kept = { GB: rowOf('GB'), GC: rowOf('GC') };
  const firstRow = rowOf('GA');
  await generate(drawing, () => {
    files.removeCircularConservationSource(0);
    addSeq(genome(true, 'TTTTT'));
  });
  assert.deepEqual(await Promise.all(ringKeys.searchedRingSources(drawing).map(async (ring) => [ring.label, await bases(ring.file)])),
    [['GA', 'AAAAA'], ['GB', 'CCCCC'], ['GC', 'GGGGG']], 'the searched rings, each with its own label');
  assert.deepEqual({ GB: rowOf('GB'), GC: rowOf('GC') }, kept, 'the rings left keep their own rows');
  assert.notDeepEqual(rowOf('GA'), firstRow, 'the ring removed during the search comes back with a new row');
  assert.deepEqual(ringIdentityDefects(drawing), [], 'after the adoption');
  clearRings(drawing);
});

// Review r2 of 688f9e1a8, HIGH 1 (D-34 A): turning Use custom stack on may reorder the rings (OV-3958), so the toggle
// is admitted as Move series is: while a run processes it answers the run's reason, either way, and changes nothing.
test('while a run processes, Use custom stack answers the run\'s reason and changes no ring order (D-34)', async () => {
  const drawing = await ringsAcrossAxis();
  editor.setCircularTrackSlotsEnabled(false);
  panel.moveCircularConservationSeries(0, 1);
  const before = { list: drawing.circularConservation.series.map((entry) => entry.label), stack: stackSides(drawing) };
  state.processing.value = true;
  try {
    assert.match(String(editor.setCircularTrackSlotsEnabled(true)?.reason), /Generating diagram/, 'turning it on');
    assert.equal(drawing.adv.circular_track_slots_enabled, false);
    assert.deepEqual({ list: drawing.circularConservation.series.map((entry) => entry.label), stack: stackSides(drawing) }, before);
    drawing.adv.circular_track_slots_enabled = true;
    assert.match(String(editor.setCircularTrackSlotsEnabled(false)?.reason), /Generating diagram/, 'turning it off');
    assert.equal(drawing.adv.circular_track_slots_enabled, true);
    drawing.adv.circular_track_slots_enabled = false;
  } finally {
    state.processing.value = false;
  }
  const { readFile } = await import('node:fs/promises');
  const html = await readFile(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  assert.match(html, /<input type="checkbox" :checked="adv\.circular_track_slots_enabled" @change="setCircularTrackSlotsEnabled\([^"]*\)" class="form-checkbox" :disabled="Boolean\(sessionOperationAvailability\('not-during-run'\)\)" aria-describedby="circular-track-slots-enabled-run-reason">/,
    'Use custom stack reads the run admission its handler reads (D-34)');
  assert.equal(editor.setCircularTrackSlotsEnabled(true), undefined, 'after the run it turns on');
  assert.deepEqual(drawing.circularConservation.series.map((entry) => entry.label), ['GA', 'GB', 'GC']);
  clearRings(drawing);
});

// Review of 19062f0c6, LOW 3 (D-25 A): a stack move of a ring row also moves its ring in the list (one ring order), so
// while a run processes it refuses with the run's reason, as Move series does; the template's arrows and Axis items of
// that row read the same answer. A row that is no ring still moves.
test('while a run processes, a stack move of a ring row is refused as Move series is; another row still moves (D-25)', async () => {
  const drawing = await ringsAcrossAxis();
  const before = { list: drawing.circularConservation.series.map((entry) => entry.label), stack: stackSides(drawing) };
  const at = (label) => stackSides(drawing).filter((name) => name !== '|').indexOf(label);
  state.processing.value = true;
  try {
    for (const [name, move] of [
      ['Move inward', () => editor.moveCircularTrackSlot(at('GB'), at('GB') + 1)],
      ['Move outward', () => editor.moveCircularTrackSlot(at('GC'), at('GC') - 1)],
      ['Move inside Axis', () => editor.moveCircularTrackSlotInside(at('GA'))],
      ['Move outside Axis', () => editor.moveCircularTrackSlotOutside(at('GB'))]
    ]) {
      assert.match(String(move()?.reason), /Generating diagram/, `${name} of a ring row answers the run's reason`);
      assert.ok(editor.circularTrackSlotMoveAvailability(at('GB')), `${name}: the row's controls read the same answer`);
      assert.deepEqual({ list: drawing.circularConservation.series.map((entry) => entry.label), stack: stackSides(drawing) }, before, name);
    }
    assert.equal(editor.circularTrackSlotMoveAvailability(at('gc_content')), null, 'a row that is no ring is not refused');
    editor.moveCircularTrackSlot(at('gc_content'), at('gc_content') + 1);
    assert.deepEqual(stackSides(drawing).slice(-2), ['gc_skew', 'gc_content'], 'and moves');
  } finally {
    state.processing.value = false;
  }
  assert.equal(editor.circularTrackSlotMoveAvailability(at('GB')), null, 'after the run');
  clearRings(drawing);
});

test('the Track stack row arrows and Axis items read the row\'s move answer (D-25)', async () => {
  const { readFile } = await import('node:fs/promises');
  const html = await readFile(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  for (const control of ['Move outward', 'Move inward']) {
    assert.match(html, new RegExp(`aria-label="t\\('Circular track slot \\{id\\} ${control}'[^>]*:disabled="Boolean\\(circularTrackSlotMoveAvailability\\(entry\\.index\\)\\) \\|\\|`), control);
  }
  for (const item of ['Move outside Axis', 'Move inside Axis']) {
    assert.match(html, new RegExp(`label: t\\('${item}'\\), icon: '[^']+', disabled: Boolean\\(circularTrackSlotMoveAvailability\\(entry\\.index\\)\\) \\|\\|`), item);
  }
});

test('a ring label with a comma names no later ring (#1777 review 7, OV-3193)', async () => {
  const drawing = circular();
  clearRings(drawing);
  placeReference(drawing);
  for (const ring of ['AAAAA', 'CCCCC']) await addSeq(genome(false, ring));
  drawing.circularConservation.series[0].label = 'E. coli, K-12';
  await addSeq(genome(false, 'GGGGG'));
  await addSeq(genome(false, 'TTTTT'));
  assert.deepEqual(drawing.circularConservation.series.map((entry) => entry.label), ['E. coli, K-12', 'g_CCCCC', 'g_GGGGG', 'g_TTTTT']);
  files.removeCircularConservationSource(1);
  await addSeq(genome(false, 'ACACA'));
  assert.deepEqual(drawing.circularConservation.series.map((entry) => entry.label), ['E. coli, K-12', 'g_GGGGG', 'g_TTTTT', 'g_ACACA']);
  clearRings(drawing);
});

test('a replay Load folds an older Session\'s ring label list into the series, so it names no later ring (#1777 review 8, OV-3200)', async () => {
  let drawing = await threeRings(false);
  drawing.circularConservation.series[0].label = 'E. coli, K-12';
  await generate(drawing);
  const result = await exportSession('older list', { askChoice: async () => 'download' });
  const saved = await readSavedSession(result.blob);
  const savedRings = saved.drawings.find((candidate) => candidate.mode === 'circular').config.circularConservation;
  // dev and main write the series labels' comma join at a LOSAT Generate's adoption.
  savedRings.labels = savedRings.series.map((entry) => entry.label).join(',');
  const loaded = await importSession(await sessionLoadEvent(saved),
    { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
  assert.equal(loaded.status, 'ok');
  drawing = circular();
  sources.reconcileLoadedCircularConservation(drawing, true);
  assert.equal(drawing.files.c_conservation_blasts_source, 'losat-cache', 'the Load replays the LOSAT tables');
  assert.equal(drawing.circularConservation.labels, '', 'the Load read the list into the series');
  await addSeq(textFile('g_TTTTT.fasta', '>r\nTTTTT\n'));
  assert.deepEqual(drawing.circularConservation.series.map((entry) => entry.label), ['E. coli, K-12', 'GB', 'GC', 'g_TTTTT']);
  assert.deepEqual(ringIdentityDefects(drawing), []);
  clearRings(drawing);
});

test('a ring edit clears only its drawing\'s LOSAT cache-info rows (#1777 review 7, OV-3196)', async () => {
  const drawing = circular();
  const linear = modeDrawing(state, 'linear');
  clearRings(drawing);
  placeReference(drawing);
  const ringRow = { key: 'ring-key', filename: 'g_AAAAA.circular_conservation.losatn.tsv', display: true };
  const linearRow = { key: 'pair-key', filename: 'pair.tsv', display: true, edgeKey: 'edge-1' };
  const linearRows = [linearRow];
  for (const [name, edit] of /** @type {const} */ ([
    ['Add Seq', () => addSeq(genome(false, 'AAAAA'))],
    ['a ring row\'s Add file', () => files.addRingRowFiles(0, /** @type {any} */ ({ target: { files: [textFile('plasmid.fasta', '>p\nACACA\n')], value: 'x' } }))],
    ['Remove series', () => files.removeCircularConservationSource(0)]
  ])) {
    losatRowsByDrawing.set(drawing.id, [ringRow]);
    losatRowsByDrawing.set(linear.id, linearRows);
    await edit();
    assert.deepEqual(losatRowsByDrawing.get(drawing.id), [], `${name}: the ring drawing's rows go`);
    assert.equal(losatRowsByDrawing.get(linear.id), linearRows, `${name}: the Linear drawing's rows stay`);
  }
  losatRowsByDrawing.clear();
  clearRings(drawing);
});
