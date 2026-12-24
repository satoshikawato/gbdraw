// The Legend tab reads a type key's edits on the row the executor lands them on (D-73, D-76, D-77): while a
// captioned rule splits the type, the type key's delete, color and stroke show on its "other" row.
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
const { createLegendStrokeActions } = await import('../../gbdraw/web/js/app/legend/stroke-actions.js');
const { displayedLegendRowColors } = await import('../../gbdraw/web/js/app/candidate-render.js');

const ref = (value) => ({ value });
// `CDS product p0 #ff0000 "Marker"` splits CDS: Python draws the rule row and 'other proteins', no row 'CDS'.
const RULE = 'rule:["CDS","product","p0"]';
const OTHER = 'other proteins';
const RED = '#ff0000';
const splitRows = () => [row(RULE, RED, 0, { 'data-legend-name': 'Marker' }), row(OTHER, '#84b9ec', 20)];

const editorOf = ({ deleted = [], colors = {}, strokes = {}, inventory = ['CDS'], listedEntries = [], dormant = [] } = {}) => {
  const svg = svgOf(splitRows());
  const state = withDrawings({
    results: ref([{ name: 'r.svg', content: 'unchanged' }]), selectedResultIndex: ref(0),
    svgContainer: ref({ querySelector: (selector) => (selector === 'svg' ? svg : null) }),
    displayedResultMetadata: () => null, extractedFeatures: ref([]), adv: {},
    legendEntries: ref(listedEntries), deletedLegendEntries: ref(deleted.map((key) => ({ caption: key, originalCaption: key }))),
    dormantLegendEntries: ref(dormant), originalLegendOrder: ref(inventory), originalLegendColors: ref({}),
    legendStrokeOverrides: { ...strokes }, legendColorOverrides: { ...colors }, manualSpecificRules: [],
    skipCaptureBaseConfig: ref(false), svgContent: ref(null),
    sessionOperationAvailability: () => null, legendKeyIsStale: () => false, legendStrokeOptionsOpen: new Set()
  });
  const actions = createLegendEntryActions({ state, readLegendRowColors: (drawing) => displayedLegendRowColors(state, drawing, []) });
  actions.extractLegendEntries({ replaceGeneratedInventory: true });
  const drawing = state.activeDrawing();
  const listed = () => drawing.legendEntries.value.map((entry) => entry.originalCaption || entry.caption);
  return { state, actions, drawing, listed, strokes: createLegendStrokeActions({ state }) };
};

test('a hidden type key hides its "other" row in the Legend tab while a captioned rule splits the type (D-76)', () => {
  const { listed, drawing } = editorOf({ deleted: ['CDS'] });
  assert.deepEqual(listed(), [RULE], `the tab lists ${OTHER} hidden, as the figure draws it`);
  assert.deepEqual(drawing.deletedLegendEntries.value.map((entry) => entry.originalCaption), ['CDS'], 'Restore returns the edit under its key');
});

// The tab reads the deletes the compile sends (`draftLegendRows`' `deletedCaptions`, over the inventory and Python's
// rows), also when the inventory no longer holds the type key (OV-4672): it lists no row the figure hides.
test('a hidden type key hides its "other" row in the Legend tab when the inventory does not list the key (OV-4672)', () => {
  const { listed } = editorOf({ deleted: ['CDS'], inventory: [RULE, OTHER] });
  assert.deepEqual(listed(), [RULE], `the tab lists ${OTHER} hidden, as live and Generate draw it`);
});

// The tab names a row by the rename the executor lands on it (the compile's renames, `legendRowEditKeys`): a type
// key's dormant name lands on its "other" row while a captioned rule splits the type, so the tab shows the name the
// figure draws.
test('the Legend tab shows a type key\'s dormant name on its "other" row while a captioned rule splits the type (D-76)', () => {
  const { drawing } = editorOf({ inventory: [RULE, OTHER, 'CDS'], dormant: [{ caption: 'Coding', originalCaption: 'CDS' }] });
  const other = drawing.legendEntries.value.find((entry) => entry.originalCaption === OTHER);
  assert.equal(other?.caption, 'Coding', 'the name field shows the name the figure draws');
});

test('a rename of the "other" row itself wins over its type key\'s dormant name in the Legend tab (D-76)', () => {
  const { drawing } = editorOf({
    inventory: [RULE, OTHER, 'CDS'], listedEntries: [{ caption: 'Rest', originalCaption: OTHER }],
    dormant: [{ caption: 'Coding', originalCaption: 'CDS' }]
  });
  const other = drawing.legendEntries.value.find((entry) => entry.originalCaption === OTHER);
  assert.equal(other?.caption, 'Rest', 'the row\'s own rename lands on it, so the type key\'s does not');
});

test('the Legend tab records no user color of a type key as Python\'s swatch of its "other" row (D-73)', () => {
  const { drawing } = editorOf({ colors: { CDS: '#84b9ec' } });
  assert.equal(Object.hasOwn(drawing.originalLegendColors.value, OTHER), false,
    `${OTHER} shows the CDS color the executor painted, not Python's swatch`);
});

test('the Legend tab stroke editor shows and resets a type key\'s stroke on its "other" row (D-73)', () => {
  const { drawing, listed, strokes } = editorOf({ strokes: { CDS: { strokeColor: RED, strokeWidth: 3 } } });
  const at = listed().indexOf(OTHER);
  assert.notEqual(at, -1);
  assert.deepEqual([strokes.getLegendEntryStrokeColor(at), strokes.getLegendEntryStrokeWidth(at)], [RED, 3]);
  assert.equal(strokes.getLegendEntryStrokeColor(listed().indexOf(RULE)), '', 'the rule row shows no stroke');
  assert.equal(strokes.resetLegendEntryStroke(at), true, 'Reset removes the stroke the row shows');
  assert.deepEqual(drawing.legendStrokeOverrides, {});
});

test('a stroke field edit on the "other" row keeps the type key\'s other field it shows (D-73)', () => {
  const { drawing, listed, strokes } = editorOf({ strokes: { CDS: { strokeColor: RED, strokeWidth: 3 } } });
  assert.equal(strokes.updateLegendEntryStrokeWidth(listed().indexOf(OTHER), 5), true);
  assert.deepEqual(drawing.legendStrokeOverrides[OTHER], { strokeColor: RED, strokeWidth: 5 });
});

test('a Legend row color that its type default color takes retires the type key\'s color on the row (D-73, OIC-029)', () => {
  const { actions, drawing } = editorOf({ colors: { CDS: '#00ff00', [RULE]: '#0000ff' } });
  actions.writeLegendRowColor(drawing, [], '#123456', { inherit: [OTHER] });
  assert.deepEqual(drawing.legendColorOverrides, { [RULE]: '#0000ff' }, 'no Legend color lands on the row again');
});

// OV-4671 (D-73, D-77): the color a Legend row shows, read for the shown drawing (the Legend panel, "Use existing
// color", the rename and color requests) and for a drawing that is not shown (its kept Result's rows), is the color
// the executor paints on it: a type key's Legend color lands on its "other" row while a captioned rule splits the type.
test('OV-4671: the color the "other" row shows is its type key\'s Legend color, for the shown and a kept drawing', async () => {
  const GREEN = '#00ff00';
  const { state, drawing } = editorOf({ colors: { CDS: GREEN } });
  const other = drawing.legendEntries.value.find((entry) => entry.originalCaption === OTHER);
  state.svgContent.value = 'mounted';
  assert.equal(displayedLegendRowColors(state, drawing, []).listed(other), GREEN, 'the shown drawing');
  const { keptLegendRowColors } = await import('../../gbdraw/web/js/app/candidate-render.js');
  const kept = keptLegendRowColors(drawing, { originalOrder: [RULE, OTHER], originalColors: { [RULE]: RED, [OTHER]: '#84b9ec' } });
  assert.equal(kept.listed(other), GREEN, 'a kept drawing');
});
