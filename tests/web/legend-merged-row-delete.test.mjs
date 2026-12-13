// D-43 (form 2 option B): rows of one drawn name and one swatch are one row
// after the edits (D-28), the later one hidden under `data-legend-merged`. A
// delete of that row writes a record for every row it stands for, as a Legend
// color or stroke does (`legendRowKeys`, D-35), so neither row is drawn, and
// both stay deleted when a recolor splits them. Restore shows one entry while
// the deleted rows would be one row and returns them together.
import assert from 'node:assert/strict';
import test from 'node:test';
import { File } from 'node:buffer';
import { installFakeSvgDom } from './fake-svg-dom.mjs';
import { installSessionImportWorker } from './helpers/session-import-node.mjs';
import { withDrawings } from './helpers/drawing-state.mjs';
import { row, svgOf } from './helpers/legend-result-svg.mjs';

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
globalThis.CSS = { escape: (value) => String(value) };
installSessionImportWorker();

const { createLegendEntryActions } = await import('../../gbdraw/web/js/app/legend/entry-actions.js');
const { displayedLegendRowColors } = await import('../../gbdraw/web/js/app/candidate-render.js');

const ref = (value) => ({ value });
const RED = '#e63946';
const TEAL = '#2a9d8f';
// HmmtDNA, rules `CDS gene ^ND1$ #e63946 "Hits"` and `CDS gene ^COX1$ #e63946 "Hits"`: two rule rows, one drawn row.
const ND1 = 'rule:["CDS","gene","^ND1$"]';
const COX1 = 'rule:["CDS","gene","^COX1$"]';
// A rule captioned "tRNA" in tRNA's color: its row joins the type row tRNA.
const TRNA_RULE = 'rule:["CDS","gene","^ND2$"]';

const hitsRows = () => [
  row(ND1, RED, 0, { 'data-legend-name': 'Hits' }),
  row(COX1, RED, 20, { 'data-legend-name': 'Hits', display: 'none', 'data-legend-merged': ND1 }),
  row('CDS', '#84b9ec', 40)
];
const joinedRows = () => [
  row('tRNA', '#ddce76', 0),
  row(TRNA_RULE, '#ddce76', 20, { 'data-legend-name': 'tRNA', display: 'none', 'data-legend-merged': 'tRNA' }),
  row('CDS', '#84b9ec', 40)
];

const editorOf = (rows) => {
  const result = { svg: svgOf(rows) };
  const state = withDrawings({
    results: ref([{ name: 'r.svg', content: 'unchanged' }]), selectedResultIndex: ref(0),
    svgContainer: ref({ querySelector: (selector) => (selector === 'svg' ? result.svg : null) }),
    displayedResultMetadata: () => null, extractedFeatures: ref([]), adv: {},
    legendEntries: ref([]), deletedLegendEntries: ref([]), dormantLegendEntries: ref([]),
    originalLegendOrder: ref([]), originalLegendColors: ref({}),
    legendStrokeOverrides: {}, legendColorOverrides: {}, manualSpecificRules: [],
    skipCaptureBaseConfig: ref(false), svgContent: ref(null),
    sessionOperationAvailability: () => null, legendKeyIsStale: () => false
  });
  const actions = createLegendEntryActions({ state, readLegendRowColors: (drawing) => displayedLegendRowColors(state, drawing, []) });
  actions.extractLegendEntries({ replaceGeneratedInventory: true });
  const drawing = state.activeDrawing();
  const keys = (list) => list.value.map((entry) => entry.originalCaption || entry.caption);
  // The Result as the executor leaves it after a delete: each deleted row hidden, merged with no row.
  const showDeleted = () => {
    const deleted = new Set(keys(drawing.deletedLegendEntries));
    result.svg.querySelectorAll('g[data-legend-key]').forEach((each) => {
      if (!deleted.has(each.getAttribute('data-legend-key'))) return;
      each.attributes.delete('data-legend-merged');
      each.setAttribute('display', 'none');
    });
  };
  return { result, state, actions, drawing, keys, showDeleted };
};

test('a delete of a merged rule row deletes every row it stands for (D-43)', () => {
  const { actions, drawing, keys } = editorOf(hitsRows());
  assert.deepEqual(keys(drawing.legendEntries), [ND1, COX1, 'CDS']);
  assert.notEqual(actions.deleteLegendEntry(0), false);
  assert.deepEqual(keys(drawing.deletedLegendEntries), [ND1, COX1], 'both rows of "Hits" are deleted');
  assert.deepEqual(keys(drawing.legendEntries), ['CDS']);
});

test('a delete of a type row that a rule row of its caption joins deletes both (D-43)', () => {
  const { actions, drawing, keys } = editorOf(joinedRows());
  assert.notEqual(actions.deleteLegendEntry(0), false);
  assert.deepEqual(keys(drawing.deletedLegendEntries), ['tRNA', TRNA_RULE]);
  assert.deepEqual(keys(drawing.legendEntries), ['CDS']);
});

test('a Restore of one deleted row of one name and one swatch returns every row of them (D-43)', () => {
  const { actions, drawing, keys, showDeleted } = editorOf(hitsRows());
  // As a delete of the merged row leaves the drawing.
  drawing.deletedLegendEntries.value = drawing.legendEntries.value.filter((entry) => entry.caption !== 'CDS');
  drawing.legendEntries.value = drawing.legendEntries.value.filter((entry) => entry.caption === 'CDS');
  showDeleted();
  actions.extractLegendEntries();
  const restored = actions.restoreDeletedLegendEntries([0]);
  assert.deepEqual(keys(drawing.deletedLegendEntries), [], 'the Restore of the one entry returns both rows');
  assert.deepEqual([...keys(drawing.legendEntries)].sort(), ['CDS', COX1, ND1].sort());
  assert.deepEqual([...restored].sort(), [COX1, ND1].sort());
});

test('Restore lists deleted rows of one name and one swatch as one entry (D-43)', () => {
  const { actions, drawing, showDeleted } = editorOf(hitsRows());
  drawing.deletedLegendEntries.value = drawing.legendEntries.value.filter((entry) => entry.caption !== 'CDS');
  drawing.legendEntries.value = drawing.legendEntries.value.filter((entry) => entry.caption === 'CDS');
  showDeleted();
  actions.extractLegendEntries();
  assert.deepEqual([0, 1].map((index) => actions.deletedLegendEntryMerged(index)), [false, true], 'one "Hits" entry');
});

test('after a recolor splits the deleted rows, both stay deleted and Restore lists each (D-43, V8)', () => {
  const { result, actions, drawing, keys, showDeleted } = editorOf(hitsRows());
  actions.deleteLegendEntry(0);
  showDeleted();
  // The COX1 rule recolored to teal: its row (hidden, deleted) shows another swatch.
  const cox1 = result.svg.querySelectorAll('g[data-legend-key]').find((each) => each.getAttribute('data-legend-key') === COX1);
  cox1.querySelector('path').setAttribute('fill', TEAL);
  actions.extractLegendEntries();
  assert.deepEqual(keys(drawing.deletedLegendEntries), [ND1, COX1], 'both rows stay deleted');
  assert.deepEqual([0, 1].map((index) => actions.deletedLegendEntryMerged(index)), [false, false], 'two entries');
  actions.restoreDeletedLegendEntries([1]);
  assert.deepEqual(keys(drawing.deletedLegendEntries), [ND1], 'the teal row returns alone');
});
