// The Legend tab reads a type key's edits on the row the executor lands them on (D-73, D-76, D-77): while a
// captioned rule splits the type, the type key's delete, color and stroke show on its "other" row.
import assert from 'node:assert/strict';
import test from 'node:test';
import { File } from 'node:buffer';
import { installSvgDom } from '../../tools/svg-dom.mjs';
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
installSvgDom();
globalThis.File = File;
globalThis.CSS = { escape: (value) => String(value) };
installSessionImportWorker();

const { createLegendEntryActions } = await import('../../gbdraw/web/js/app/legend/entry-actions.js');
const { createLegendStrokeActions } = await import('../../gbdraw/web/js/app/legend/stroke-actions.js');
const { displayedLegendRowColors } = await import('../../gbdraw/web/js/app/candidate-render.js');
const { legendEditConfigLeaves } = await import('../../gbdraw/web/js/services/legend-draft-rows.js');
const { landedLegendRowKeys } = await import('../../gbdraw/web/js/services/specific-color-rules.js');
const { pythonLegendRows } = await import('../../gbdraw/web/js/services/legend-svg.js');
const { resultBaseAttribute } = await import('../../gbdraw/web/js/services/result-paint-bases.js');
const { createLegendSortActions } = await import('../../gbdraw/web/js/app/legend/sort-actions.js');

const ref = (value) => ({ value });
// `CDS product p0 #ff0000 "Marker"` splits CDS: Python draws the rule row and 'other proteins', no row 'CDS'.
const RULE = 'rule:["CDS","product","p0"]';
const OTHER = 'other proteins';
const RED = '#ff0000';
const splitRows = () => [row(RULE, RED, 0, { 'data-legend-name': 'Marker' }), row(OTHER, '#84b9ec', 20)];

// A Result Generate drew: Python's rows, `named` the names Python drew on them (by key).
const resultOf = (rows, named = {}) => {
  rows.forEach((each) => {
    const key = each.getAttribute('data-legend-key');
    if (Object.hasOwn(named, key)) each.querySelector('text').textContent = named[key];
  });
  return svgOf(rows);
};

// A row Python renamed: it shows the name as its key and records Python's key (gbdraw/legend/table.py).
const pythonRenamed = (key, name, fill, y) => row(name, fill, y, { [resultBaseAttribute('data-legend-key')]: key });

const editorOf = ({
  deleted = [], colors = {}, strokes = {}, inventory = ['CDS'], listedEntries = [], dormant = [], result = svgOf(splitRows()), results = 1,
  rules = []
} = {}) => {
  let svg = result;
  const state = withDrawings({
    results: ref(Array.from({ length: results }, (_, at) => ({ name: `r${at}.svg`, content: 'unchanged' }))), selectedResultIndex: ref(0),
    svgContainer: ref({ querySelector: (selector) => (selector === 'svg' ? svg : null) }),
    displayedResultMetadata: () => null, extractedFeatures: ref([]), adv: {},
    legendEntries: ref(listedEntries), deletedLegendEntries: ref(deleted.map((key) => ({ caption: key, originalCaption: key }))),
    dormantLegendEntries: ref(dormant), originalLegendOrder: ref(inventory), originalLegendColors: ref({}),
    legendStrokeOverrides: { ...strokes }, legendColorOverrides: { ...colors }, manualSpecificRules: rules,
    skipCaptureBaseConfig: ref(false), svgContent: ref(null),
    sessionOperationAvailability: () => null, legendKeyIsStale: () => false, legendStrokeOptionsOpen: new Set()
  });
  const actions = createLegendEntryActions({ state, readLegendRowColors: (drawing) => displayedLegendRowColors(state, drawing, []) });
  actions.extractLegendEntries({ replaceGeneratedInventory: true });
  const drawing = state.activeDrawing();
  const listed = () => drawing.legendEntries.value.map((entry) => entry.originalCaption || entry.caption);
  /** Generate drew `next`: the tab lists its rows (`extractLegendEntries`). */
  const draw = (next) => {
    svg = next;
    actions.extractLegendEntries({ replaceGeneratedInventory: true });
  };
  return { state, actions, drawing, listed, draw, strokes: createLegendStrokeActions({ state }) };
};
const named = (entries) => entries.map((entry) => `${entry.originalCaption}=${entry.caption}`);
// The names Generate's request sends (`objects.legends.row_names`) and the name Python draws on each row of `svg`
// (`landedLegendRowKeys`, the twin of Python's landing; the last name that lands on a row is drawn).
const drawnNames = (drawing, svg) => {
  const names = legendEditConfigLeaves({
    rules: [], results: { renderedFeaturesByResult: [], palette: {} }, canvasPadding: { top: 0, right: 0, bottom: 0, left: 0 },
    legendEntries: drawing.legendEntries.value, deletedLegendEntries: drawing.deletedLegendEntries.value,
    dormantLegendEntries: drawing.dormantLegendEntries.value, originalLegendOrder: drawing.originalLegendOrder.value,
    pythonRowKeys: drawing.originalLegendOrder.value, orderEdited: false
  })['objects.legends.row_names'] ?? [];
  const landed = landedLegendRowKeys(pythonLegendRows(svg), names.map(([key]) => key));
  /** @type {Map<string, string>} */
  const drawn = new Map();
  names.forEach(([, name], at) => landed[at].forEach((key) => drawn.set(key, name)));
  return { names, drawn };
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

// A type key's dormant name lands on its "other" row while a captioned rule splits the type (D-76). The tab keeps
// the row's own entry under its own name, the type key's name under the type key, and shows the name the figure
// draws (`shownLegendEntryName`): what Save writes draws the same figure again.
test('the Legend tab shows a type key\'s dormant name on its "other" row and keeps it under the type key (D-76)', () => {
  const dormant = [{ caption: 'Coding', originalCaption: 'CDS' }];
  const { actions, drawing } = editorOf({ inventory: [RULE, OTHER, 'CDS'], dormant, result: resultOf(splitRows(), { [OTHER]: 'Coding' }) });
  const other = drawing.legendEntries.value.find((entry) => entry.originalCaption === OTHER);
  assert.equal(actions.shownLegendEntryName(other), 'Coding', 'the name field shows the name the figure draws');
  assert.equal(other?.caption, OTHER, 'the row keeps its own name: the user renamed the type, not this row');
  assert.deepEqual(named(drawing.dormantLegendEntries.value), ['CDS=Coding'], 'the name stays the type key\'s');
  assert.equal(drawnNames(drawing, svgOf(splitRows())).drawn.get(OTHER), 'Coding', 'Save writes the name the figure draws');
});

// A type key's name the tab had stored as its "other" row's own rename outlived the split and hid the user's later rename of the type key when a captioned rule split the type again.
test('a rename of a type key made after a split ended is the name its "other" row draws when a rule splits it again', () => {
  const { drawing, draw } = editorOf({
    inventory: [RULE, OTHER], dormant: [{ caption: 'Coding', originalCaption: 'CDS' }], result: resultOf(splitRows(), { [OTHER]: 'Coding' })
  });
  // 1. The rule is removed: Generate draws CDS's own row under its dormant name.
  draw(resultOf([row('CDS', '#84b9ec', 0)], { CDS: 'Coding' }));
  assert.deepEqual(named(drawing.legendEntries.value), ['CDS=Coding']);
  // 2. The user renames CDS to Proteins.
  drawing.legendEntries.value = drawing.legendEntries.value.map((entry) => ({ ...entry, caption: 'Proteins' }));
  // 3. The rule is added again: Generate (and live, and the CLI replay of a saved Session) draw the latest name.
  const { names, drawn } = drawnNames(drawing, svgOf(splitRows()));
  assert.equal(drawn.get(OTHER), 'Proteins', `${OTHER} draws the latest name of CDS`);
  assert.deepEqual(names, [['CDS', 'Proteins']], 'the request sends the user\'s latest name alone');
  assert.deepEqual(named(drawing.dormantLegendEntries.value), [], `${OTHER} holds no name of its own`);
});

// An Undo of a History step made on another batch Result (B19): Result A, shown, is split and its "other" row shows
// `X`, the name a dormant CDS rename lands there; the step renamed CDS `Coding` -> `X` on Result B, which draws CDS.
// The Undo restores B's list [CDS=Coding]; A's list is written from the rows A shows. The "other" row keeps its own
// name (the rename of its own key in the lists A was drawn from, else its key), never the name CDS's edit lands on
// it, and CDS's restored name stays as a draw keeps the rename of a row it does not draw (OV-120).
const undoneOnOtherResult = () => {
  const editor = editorOf({
    results: 2, inventory: [RULE, OTHER], dormant: [{ caption: 'X', originalCaption: 'CDS' }],
    result: svgOf([row(RULE, RED, 0, { 'data-legend-name': 'Marker' }), pythonRenamed(OTHER, 'X', '#84b9ec', 20)])
  });
  editor.drawing.legendEntries.value = [{ caption: 'Coding', originalCaption: 'CDS' }];
  editor.drawing.dormantLegendEntries.value = [];
  assert.equal(editor.actions.adoptRestoredLegend({ from: [{ caption: 'X', originalCaption: 'CDS' }] }), true);
  return editor;
};

test('an Undo of a step made on another Result lists the shown Result\'s "other" row under its own name (B19)', () => {
  const { drawing } = undoneOnOtherResult();
  assert.deepEqual(named(drawing.legendEntries.value), [`${RULE}=${RULE}`, `${OTHER}=${OTHER}`], `${OTHER} holds no name of CDS's`);
  assert.deepEqual(named(drawing.dormantLegendEntries.value), ['CDS=Coding'], 'the name the Undo restored stays CDS\'s');
  const { names, drawn } = drawnNames(drawing, svgOf(splitRows()));
  assert.deepEqual(names, [['CDS', 'Coding']], 'the request sends no name the Undo took back');
  assert.equal(drawn.get(OTHER), 'Coding', `${OTHER} draws the name the Undo restored`);
});

test('after such an Undo a later rename of the type key is the name its "other" row draws when a rule splits it again', () => {
  const { drawing, draw } = undoneOnOtherResult();
  draw(svgOf([row(RULE, RED, 0, { 'data-legend-name': 'Marker' }), pythonRenamed(OTHER, 'Coding', '#84b9ec', 20)]));
  // The rule is removed, CDS is renamed Proteins, the rule is added again.
  draw(svgOf([pythonRenamed('CDS', 'Coding', '#84b9ec', 0)]));
  assert.deepEqual(named(drawing.legendEntries.value), ['CDS=Coding']);
  drawing.legendEntries.value = drawing.legendEntries.value.map((entry) => ({ ...entry, caption: 'Proteins' }));
  const { names, drawn } = drawnNames(drawing, svgOf(splitRows()));
  assert.deepEqual(names, [['CDS', 'Proteins']], 'the request sends the user\'s latest name alone');
  assert.equal(drawn.get(OTHER), 'Proteins', `${OTHER} draws the latest name of CDS`);
});

// Sort A-Z orders the rows by the name each shows (`shownLegendEntryName`): the "other" row by the type key's name
// it shows, a captioned rule row by its caption, never by a stored caption or a key the row does not show.
const sortedAZ = (rows, inventory, dormant = []) => {
  const { state, actions, drawing } = editorOf({ inventory, dormant, result: svgOf(rows) });
  createLegendSortActions({ state, showLegendStructure: () => {}, shownLegendEntryName: actions.shownLegendEntryName })
    .sortLegendEntries('asc');
  return drawing.legendEntries.value.map((entry) => actions.shownLegendEntryName(entry));
};
const markerRow = () => resultOf([row(RULE, RED, 0, { 'data-legend-name': 'Marker' })], { [RULE]: 'Marker' }).querySelector('g[data-legend-key]');

test('Sort A-Z places the "other" row by the type key\'s name it shows', () => {
  const rows = [markerRow(), pythonRenamed(OTHER, 'Coding', '#84b9ec', 20), row('gene', '#aaaaaa', 40)];
  assert.deepEqual(sortedAZ(rows, [RULE, OTHER, 'gene'], [{ caption: 'Coding', originalCaption: 'CDS' }]), ['Coding', 'gene', 'Marker']);
});

test('Sort A-Z places a captioned rule row by its caption, not its key', () => {
  assert.deepEqual(sortedAZ([row('ncRNA', '#aaaaaa', 0), markerRow()], ['ncRNA', RULE]), ['Marker', 'ncRNA']);
});

// Two names for one row: the executor and Python draw the last one (`landedLegendEdits`, `names.update`), so the
// tab lists the last too.
test('the Legend tab lists the last of two names a row\'s key holds, as the figure draws it', () => {
  const { drawing } = editorOf({
    inventory: [RULE, OTHER], listedEntries: [{ caption: 'First', originalCaption: OTHER }, { caption: 'Last', originalCaption: OTHER }]
  });
  assert.equal(drawnNames(drawing, svgOf(splitRows())).drawn.get(OTHER), 'Last', 'the figure draws the last name');
  assert.equal(drawing.legendEntries.value.find((entry) => entry.originalCaption === OTHER)?.caption, 'Last');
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

// B19: a step made on the shown Result A itself. A draws CDS under Python's rename `Coding`; the step renamed gene to
// `Genes`. The Undo's `from` lists A's own rows, so it lists the rows A shows under their own names and the restored
// list already describes A: it stays (the adopt compares own names, so a row Python renamed counts as shown).
test('an Undo of a step made on the shown Result keeps the restored list when a row of Python\'s renaming is shown (B19)', () => {
  const editor = editorOf({
    results: 2, inventory: ['CDS', 'gene'],
    result: svgOf([pythonRenamed('CDS', 'Coding', '#84b9ec', 0), pythonRenamed('gene', 'Genes', '#aaaaaa', 20)])
  });
  const from = [{ caption: 'Coding', originalCaption: 'CDS', featureIds: [] }, { caption: 'Genes', originalCaption: 'gene', featureIds: [] }];
  const restored = [{ caption: 'Coding', originalCaption: 'CDS', featureIds: [] }, { caption: 'gene', originalCaption: 'gene', featureIds: [] }];
  editor.drawing.legendEntries.value = restored;
  editor.drawing.dormantLegendEntries.value = [];
  assert.equal(editor.actions.adoptRestoredLegend({ from }), false, 'no row of this Result changed');
  assert.equal(editor.drawing.legendEntries.value, restored, 'the restored list stays');
});

// Sort by default: rows the generated order lists keep its places; the rest follow, ordered by the names they show
// (`shownLegendEntryName`), never by a stored caption.
test('Sort by default orders the rows outside the generated order by the names they show, not their captions', () => {
  const { state, actions, drawing } = editorOf({
    inventory: ['gene'], dormant: [{ caption: 'Coding', originalCaption: 'CDS' }],
    result: svgOf([pythonRenamed(OTHER, 'Coding', '#84b9ec', 0), row('gene', '#aaaaaa', 20)])
  });
  drawing.legendEntries.value = [
    { caption: 'Dune', originalCaption: 'Dune', color: '#00ff00' }, { caption: OTHER, originalCaption: OTHER }, { caption: 'gene', originalCaption: 'gene' }
  ];
  state.ruleMatchingPending = ref(false);
  drawing.originalLegendOrder.value = ['gene'];
  createLegendSortActions({ state, showLegendStructure: () => {}, shownLegendEntryName: actions.shownLegendEntryName })
    .sortLegendEntriesByDefault();
  const shown = drawing.legendEntries.value.map((entry) => actions.shownLegendEntryName(entry));
  assert.deepEqual(shown, ['gene', 'Coding', 'Dune'], 'the "other" row shown Coding comes before the editor row Dune');
});

// OV-4943 (D-117): the Legend tab reads an edit keyed by a name on the rows by the names the next Generate writes them
// with, as the live figure and Generate land it: Python drew the rule row "Marker" under an earlier caption; the rule
// is now captioned "Q", so a hide, a color and a stroke of "Marker" land on no row.
const RECAPTIONED = [{ feat: 'CDS', qual: 'product', val: 'p0', color: RED, cap: 'Q' }];
test('OV-4943: the Legend tab lists a rule row a hide of the name Python wrote it with does not hide', () => {
  const { listed } = editorOf({ deleted: ['Marker'], rules: RECAPTIONED });
  assert.ok(listed().includes(RULE), 'the rule row is listed, as Generate draws it');
});
test('OV-4943: a Legend color of the name Python wrote a rule row with is not that row\'s color', () => {
  const { actions, drawing } = editorOf({ colors: { Marker: '#00ff00' }, rules: RECAPTIONED });
  actions.writeLegendRowColor(drawing, [], '#123456', { inherit: [RULE] });
  assert.deepEqual(drawing.legendColorOverrides, { Marker: '#00ff00' }, 'the color lands on no row: the rule row inherits none of it');
});
test('OV-4943: the Legend tab shows no stroke of the name Python wrote a rule row with on that row', () => {
  const { listed, strokes } = editorOf({ strokes: { Marker: { strokeColor: RED, strokeWidth: 3 } }, rules: RECAPTIONED });
  assert.equal(strokes.getLegendEntryStrokeColor(listed().indexOf(RULE)), '', 'the rule row shows no stroke');
});
