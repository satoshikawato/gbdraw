// The Record Order list of a Circular drawing (app/circular-record-panel.js, `createCircularRecordOrder`, PD-OI-2242):
// on One circle it lists the records in the order the renderer draws them around the circle (by row, then list order,
// as `resolve_record_row_positions` of gbdraw/layout/record_placement.py sorts them), with no row, and Up/Down trade
// the records of two places next to each other in that order, in any row; each place keeps its row, so the Canvas
// keeps its count of records per row. On the Canvas, Up/Down trade two records of one row, as before.
import assert from 'node:assert/strict';
import test from 'node:test';
import { loadPageVue } from './helpers/vue-runtime.mjs';
import { modeDrawing } from './helpers/drawing-state.mjs';

globalThis.window = { Vue: loadPageVue(), DOMPurify: { sanitize: (value) => value } };
globalThis.document = {};
const { createCircularRecordOrder } = await import('../../gbdraw/web/js/app/circular-record-panel.js');
const { state } = await import('../../gbdraw/web/js/state.js');
const { serializeActiveRenderFiles, installShownDrawing } = await import('../../gbdraw/web/js/services/config.js');
const { buildCanonicalRenderRequest } = await import('../../gbdraw/web/js/services/session-request.js');

/**
 * A Circular drawing on the Canvas or One circle with the Record Order `positions`, and the list's actions on it.
 * @param {'grid' | 'one_circle'} layout @param {{ selector: string, row: number }[]} positions
 */
const recordOrder = (layout, positions) => {
  const drawing = {
    form: { multi_record_canvas: true },
    adv: { circular_record_layout: layout, multi_record_positions: positions.map((position) => ({ ...position })) },
    circularRecordList: { value: positions.map(({ selector }) => ({ identity: selector })) }
  };
  const actions = createCircularRecordOrder({
    shownAction: (_mode, action) => action(drawing), shownDrawingOfMode: () => drawing
  });
  // The list as it shows: each place's record, in the list's order.
  const listed = () => actions.circularRecordOrderPlaces().map(({ position }) => position.selector);
  // The place of the record `selector` (its entry in adv.multi_record_positions), as the list's buttons pass it.
  const placeOf = (selector) => actions.circularRecordOrderPlaces().find(({ position }) => position.selector === selector).index;
  return { drawing, actions, listed, placeOf };
};

// Loaded from a CLI or Python Session, the list need not be in row order: c (row 1) is drawn before b (row 2).
const LOADED = [{ selector: 'a', row: 1 }, { selector: 'b', row: 2 }, { selector: 'c', row: 1 }, { selector: 'd', row: 2 }];

test('One circle lists the records in drawn order, by row, then list order', () => {
  assert.deepEqual(recordOrder('one_circle', LOADED).listed(), ['a', 'c', 'b', 'd']);
  // The Canvas lists the stored order, each record with its row.
  assert.deepEqual(recordOrder('grid', LOADED).listed(), ['a', 'b', 'c', 'd']);
});

test('Up and Down on One circle move a record across rows; each place keeps its row', () => {
  const { drawing, actions, listed, placeOf } = recordOrder('one_circle', LOADED);
  // c is last in row 1 and b first in row 2: on dev neither could move to the other row.
  assert.equal(actions.canMoveCircularRecordOrderDown(placeOf('c')), true);
  assert.equal(actions.canMoveCircularRecordOrderUp(placeOf('b')), true);
  actions.moveCircularRecordOrderDown(placeOf('c'));
  assert.deepEqual(listed(), ['a', 'b', 'c', 'd']);
  // The places keep their rows: row 1 holds two records and row 2 two, as the Canvas shows them again.
  assert.deepEqual(drawing.adv.multi_record_positions,
    [{ selector: 'a', row: 1 }, { selector: 'c', row: 2 }, { selector: 'b', row: 1 }, { selector: 'd', row: 2 }]);
  actions.moveCircularRecordOrderUp(placeOf('b'));
  assert.deepEqual(listed(), ['b', 'a', 'c', 'd']);
  // The first record moves no higher and the last no lower.
  assert.equal(actions.canMoveCircularRecordOrderUp(placeOf('b')), false);
  assert.equal(actions.canMoveCircularRecordOrderDown(placeOf('d')), false);
  actions.moveCircularRecordOrderUp(placeOf('b'));
  assert.deepEqual(listed(), ['b', 'a', 'c', 'd']);
  drawing.adv.circular_record_layout = 'grid';
  const perRow = (row) => drawing.adv.multi_record_positions.filter((position) => position.row === row).length;
  assert.deepEqual([perRow(1), perRow(2)], [2, 2]);
});

test('Up and Down on the Canvas trade two records of one row, as before', () => {
  const { drawing, actions } = recordOrder('grid', [
    { selector: 'a', row: 1 }, { selector: 'b', row: 1 }, { selector: 'c', row: 2 }]);
  assert.equal(actions.canMoveCircularRecordOrderDown(1), false, 'b is the last record of row 1');
  assert.equal(actions.canMoveCircularRecordOrderUp(2), false, 'c is the first record of row 2');
  actions.moveCircularRecordOrderDown(1);
  assert.deepEqual(drawing.adv.multi_record_positions.map(({ selector }) => selector), ['a', 'b', 'c']);
  actions.moveCircularRecordOrderDown(0);
  assert.deepEqual(drawing.adv.multi_record_positions,
    [{ selector: 'b', row: 1 }, { selector: 'a', row: 1 }, { selector: 'c', row: 2 }]);
});

// The request names the moved records by their place among the drawn records and keeps each place's row (`#k@row`),
// so the renderer draws them in the order the list shows.
test('a move on One circle reaches the request as each place\'s #k@row', async () => {
  const text = ['a', 'b', 'c', 'd'].map((id) => `LOCUS       ${id} 100 bp DNA circular\n//\n`).join('');
  const bytes = new TextEncoder().encode(text);
  const file = state.inputFiles.registerFile({ name: 'four.gb', type: 'text/plain', size: bytes.byteLength,
    lastModified: 1, arrayBuffer: async () => bytes.slice().buffer });
  installShownDrawing('circular');
  const drawing = modeDrawing(state, 'circular');
  drawing.inputType.value = 'gb';
  drawing.circularSources.splice(0, Infinity, { uid: 'card', gb: file, gff: null, fasta: null });
  drawing.circularRecordList.value = ['a', 'b', 'c', 'd'].map((id, index) => ({ uid: 'card', k: index + 1,
    identity: `card:${index + 1}`, record_id: id, record_length: 100, selector: `#${index + 1}`, detectedTopology: 'circular' }));
  drawing.form.multi_record_canvas = true;
  drawing.adv.circular_record_layout = 'one_circle';
  drawing.adv.multi_record_positions.splice(0, Infinity,
    ...LOADED.map(({ row }, index) => ({ selector: `card:${index + 1}`, row })));
  const filesData = await serializeActiveRenderFiles(state, drawing);
  const positions = () => buildCanonicalRenderRequest({ state, drawing, filesData, recordDisplayRows: [] })
    .renderRequest.layout.multiRecordPositions;
  assert.deepEqual(positions(), ['#1@1', '#2@2', '#3@1', '#4@2']);
  const actions = createCircularRecordOrder({
    shownAction: (_mode, action) => action(drawing), shownDrawingOfMode: () => drawing
  });
  // c (`#3`, row 1) moves down past b (`#2`, row 2): the renderer draws a, b in row 1, then c, d.
  actions.moveCircularRecordOrderDown(2);
  assert.deepEqual(positions(), ['#1@1', '#3@2', '#2@1', '#4@2']);
});
