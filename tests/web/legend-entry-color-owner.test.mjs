// OV-282 (D-26, V-OD22): a Legend row of Python's holds no color; Python's
// swatch is the Result's (`originalLegendColors`), the user's Legend color is
// `legendColorOverrides`', and the palette, the rules and the slots derive
// what a row shows. An editor row holds its own color. The writer
// (`listLegendRows` through `extractLegendEntries`), Save (`captureLegendPaint`),
// Load (`normalizeEditorStateData`) and the reader of a drawing that is not
// shown (`keptLegendRowColors`) keep to that one owner per value.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import test from 'node:test';
import { File } from 'node:buffer';
import { installSvgDom } from '../../tools/svg-dom.mjs';
import { installSessionImportWorker } from './helpers/session-import-node.mjs';
import { shownLegendRowColorsReader, withDrawings } from './helpers/drawing-state.mjs';
import { Node, row, svgOf } from './helpers/legend-result-svg.mjs';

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

const { normalizeEditorStateData } = await import('../../gbdraw/web/js/services/config.js');
const { captureLegendPaint } = await import('../../gbdraw/web/js/services/drawing/paint.js');
const { createLegendEntryActions } = await import('../../gbdraw/web/js/app/legend/entry-actions.js');
const { createShownLegendRowColors, keptLegendRowColors } = await import('../../gbdraw/web/js/app/candidate-render.js');
const shownLegendRowColors = shownLegendRowColorsReader(createShownLegendRowColors);

const ref = (value) => ({ value });

const drawnResult = () => {
  const legend = new Node('g', { id: 'legend' }, [new Node('g', { id: 'feature_legend' }, [
    row('CDS', '#84b9ec', 0), row('tRNA', '#ddce76', 20), row('Mine', '#123456', 40, { 'data-legend-owner': 'direct-editor' })
  ])]);
  return new Node('svg', {}, [legend]);
};

test('a Generate lists the rows of Python\'s with no color, and Save writes neither a swatch nor a user color', () => {
  const svg = drawnResult();
  const state = withDrawings({
    results: ref([{ name: 'r.svg', content: 'unchanged' }]), selectedResultIndex: ref(0),
    svgContainer: ref({ querySelector: (selector) => (selector === 'svg' ? svg : null) }),
    displayedResultMetadata: () => null, extractedFeatures: ref([]), adv: {},
    legendEntries: ref([{ caption: 'Mine', originalCaption: 'Mine', color: '#123456', featureIds: [] }]),
    deletedLegendEntries: ref([]), dormantLegendEntries: ref([]),
    originalLegendOrder: ref([]), originalLegendColors: ref({}),
    legendStrokeOverrides: {}, legendColorOverrides: { tRNA: '#ff8800' }, manualSpecificRules: [],
    skipCaptureBaseConfig: ref(false), svgContent: ref(null)
  });
  const actions = createLegendEntryActions({
    state, readLegendRowColors: (drawing) => shownLegendRowColors(state, drawing, [])
  });
  actions.extractLegendEntries({ replaceGeneratedInventory: true });
  const saved = captureLegendPaint(state.activeDrawing().slices.paint).legendEntries;
  assert.deepEqual(saved.map((entry) => [entry.originalCaption, Object.hasOwn(entry, 'color') ? entry.color : null]), [
    ['CDS', null], ['tRNA', null], ['Mine', '#123456']
  ], 'the rows of Python\'s hold no color, the user-colored one neither; the editor row its own');
  assert.deepEqual(state.originalLegendColors.value, { CDS: '#84b9ec', tRNA: '#ddce76' }, 'Python\'s swatches are the Result\'s');
  const shown = shownLegendRowColors(state, state.activeDrawing(), []);
  assert.deepEqual(state.activeDrawing().legendEntries.value.map((entry) => shown.listed(entry)), ['#84b9ec', '#ff8800', '#123456']);
});

// V-OD22: the user's Legend color of a row of Python's has one owner, the
// drawing's `legendColorOverrides`; a recolor writes no copy into the row, and
// a Session saved after it shows the user's color after Load.
test('a recolored row of Python\'s holds no color, its override does, and Load shows it', () => {
  const svg = drawnResult();
  const state = withDrawings({
    results: ref([{ name: 'r.svg', content: 'unchanged' }]), selectedResultIndex: ref(0),
    svgContainer: ref({ querySelector: (selector) => (selector === 'svg' ? svg : null) }),
    displayedResultMetadata: () => null, extractedFeatures: ref([]), adv: {},
    legendEntries: ref([{ caption: 'Mine', originalCaption: 'Mine', color: '#123456', featureIds: [] }]),
    deletedLegendEntries: ref([]), dormantLegendEntries: ref([]),
    originalLegendOrder: ref([]), originalLegendColors: ref({}),
    legendStrokeOverrides: {}, legendColorOverrides: {}, manualSpecificRules: [],
    skipCaptureBaseConfig: ref(false), svgContent: ref(null)
  });
  const actions = createLegendEntryActions({ state, readLegendRowColors: (drawing) => shownLegendRowColors(state, drawing, []) });
  actions.extractLegendEntries({ replaceGeneratedInventory: true });
  const drawing = state.activeDrawing();
  assert.equal(actions.updateLegendEntryColor(0, '#00aa00'), true);
  assert.equal(actions.updateLegendEntryColor(2, '#654321'), true);
  const colors = (list) => list.map((entry) => [entry.originalCaption, Object.hasOwn(entry, 'color') ? entry.color : null]);
  assert.deepEqual(colors(captureLegendPaint(drawing.slices.paint).legendEntries), [['CDS', null], ['tRNA', null], ['Mine', '#654321']]);
  // A deleted row is kept as it was listed: no copy either.
  assert.notEqual(actions.deleteLegendEntry(1), false);
  const paint = captureLegendPaint(drawing.slices.paint);
  assert.deepEqual(colors(paint.legendEntries), [['CDS', null], ['Mine', '#654321']]);
  assert.deepEqual(colors(paint.deletedLegendEntries), [['tRNA', null]]);
  assert.deepEqual(paint.legendColorOverrides, { CDS: '#00aa00', Mine: '#654321' });
  const repairs = [];
  const { legend } = normalizeEditorStateData({ legend: {
    entries: paint.legendEntries, deletedEntries: paint.deletedLegendEntries, originalOrder: [...state.originalLegendOrder.value],
    originalColors: { ...state.originalLegendColors.value }, colorOverrides: paint.legendColorOverrides
  } }, { repairs });
  assert.deepEqual(repairs, []);
  assert.deepEqual(colors(legend.entries), [['CDS', null], ['Mine', '#654321']]);
  const shown = keptLegendRowColors({ legendColorOverrides: legend.colorOverrides }, legend);
  assert.deepEqual(legend.entries.map((entry) => shown.listed(entry)), ['#00aa00', '#654321']);
  assert.deepEqual(legend.deletedEntries.map((entry) => shown.deleted(entry)), ['#ddce76']);
});

// The Legend popup asks whether a pick is the paint a row shows; a
// color with alpha below 1 is its own paint, not black and not another one.
test('a Legend pick of black, or of another translucent color, on a translucent row is applied', () => {
  const svg = drawnResult();
  const state = withDrawings({
    results: ref([{ name: 'r.svg', content: 'unchanged' }]), selectedResultIndex: ref(0),
    svgContainer: ref({ querySelector: (selector) => (selector === 'svg' ? svg : null) }),
    displayedResultMetadata: () => null, extractedFeatures: ref([]), adv: {},
    legendEntries: ref([]), deletedLegendEntries: ref([]), dormantLegendEntries: ref([]),
    originalLegendOrder: ref([]), originalLegendColors: ref({}),
    legendStrokeOverrides: {}, legendColorOverrides: { CDS: '#00000080', tRNA: '#ff000080' }, manualSpecificRules: [],
    skipCaptureBaseConfig: ref(false), svgContent: ref(null)
  });
  const actions = createLegendEntryActions({ state, readLegendRowColors: (drawing) => shownLegendRowColors(state, drawing, []) });
  actions.extractLegendEntries({ replaceGeneratedInventory: true });
  assert.equal(actions.updateLegendEntryColor(0, '#000000'), true, '#000000 on a row shown #00000080 is a change');
  assert.equal(actions.updateLegendEntryColor(1, '#00000080'), true, '#00000080 on a row shown #ff000080 is a change');
  assert.equal(actions.updateLegendEntryColor(1, '#00000080'), false, 'the paint the row shows is no change');
  assert.equal(actions.updateLegendEntryColor(0, 'black'), false, 'black is #000000');
  assert.deepEqual(captureLegendPaint(state.activeDrawing().slices.paint).legendColorOverrides, { CDS: '#000000', tRNA: '#00000080' });
});

// OV-1725: each extraction writes Python's swatch of every row the Result
// draws, so a second Generate's swatches replace the first's, and a row with
// no derived color shows its swatch of the newest Result.
test('a second Generate\'s swatches replace the first\'s, and the rows show them', () => {
  let svg = svgOf([row('CDS', '#84b9ec', 0), row('tRNA', '#ddce76', 20)]);
  const state = withDrawings({
    results: ref([{ name: 'r.svg', content: 'unchanged' }]), selectedResultIndex: ref(0),
    svgContainer: ref({ querySelector: (selector) => (selector === 'svg' ? svg : null) }),
    displayedResultMetadata: () => null, extractedFeatures: ref([]), adv: {},
    legendEntries: ref([]), deletedLegendEntries: ref([]), dormantLegendEntries: ref([]),
    originalLegendOrder: ref([]), originalLegendColors: ref({}),
    legendStrokeOverrides: {}, legendColorOverrides: {}, manualSpecificRules: [],
    skipCaptureBaseConfig: ref(false), svgContent: ref(null)
  });
  const actions = createLegendEntryActions({ state, readLegendRowColors: (drawing) => shownLegendRowColors(state, drawing, []) });
  actions.extractLegendEntries({ replaceGeneratedInventory: true });
  const first = state.originalLegendColors.value;
  svg = svgOf([row('CDS', '#2e7d32', 0), row('tRNA', '#ddce76', 20), row('My regions', '#abcdef', 40)]);
  actions.extractLegendEntries({ replaceGeneratedInventory: true });
  assert.deepEqual(state.originalLegendColors.value, { CDS: '#2e7d32', tRNA: '#ddce76', 'My regions': '#abcdef' });
  assert.deepEqual(first, { CDS: '#84b9ec', tRNA: '#ddce76' }, 'the first Result\'s colors, which a held figure keeps, stay as they were');
  const shown = shownLegendRowColors(state, state.activeDrawing(), []);
  assert.deepEqual(state.activeDrawing().legendEntries.value.map((entry) => [entry.originalCaption, shown.listed(entry)]),
    [['CDS', '#2e7d32'], ['tRNA', '#ddce76'], ['My regions', '#abcdef']]);
  // A row the user colored shows the edit; its record keeps Python's swatch, which the extraction reads.
  svg = svgOf([row('CDS', '#ff0000', 0, {}, { 'data-gbdraw-base-fill': '#2e7d32' }), row('tRNA', '#ddce76', 20)]);
  state.activeDrawing().legendColorOverrides.CDS = '#ff0000';
  actions.extractLegendEntries();
  assert.equal(state.originalLegendColors.value.CDS, '#2e7d32');
  assert.equal(state.originalLegendColors.value['My regions'], '#abcdef', 'a row this Result does not draw keeps its swatch');
});

// A Session saved before this change holds the swatch of each row of
// Python's; Load reads only the colors a row owns.
const storedLegend = () => ({
  entries: [
    { caption: 'CDS', originalCaption: 'CDS', color: '#84b9ec', featureIds: [] },
    { caption: 'tRNA', originalCaption: 'tRNA', color: '#ff8800', featureIds: [] },
    { caption: 'Mine', originalCaption: 'Mine', color: '#123456', featureIds: [] },
    { caption: 'Plain', originalCaption: 'Plain', featureIds: [] }
  ],
  deletedEntries: [{ caption: 'rRNA', originalCaption: 'rRNA', color: '#7cecd5', featureIds: [] }],
  originalOrder: ['CDS', 'tRNA', 'rRNA', 'Plain'],
  originalColors: { CDS: '#84b9ec', tRNA: '#ddce76', rRNA: '#7cecd5', Plain: '#eeeeee' },
  colorOverrides: { tRNA: '#ff8800' }
});

test('Load keeps an entry\'s color only for an editor row, and reads an entry without one', () => {
  const repairs = [];
  const { legend } = normalizeEditorStateData({ legend: storedLegend() }, { repairs });
  const colors = (list) => list.map((entry) => [entry.originalCaption, Object.hasOwn(entry, 'color') ? entry.color : null]);
  assert.deepEqual(colors(legend.entries), [['CDS', null], ['tRNA', null], ['Mine', '#123456'], ['Plain', null]]);
  assert.deepEqual(colors(legend.deletedEntries), [['rRNA', null]]);
  assert.deepEqual(repairs, [], 'a recorded swatch is no loss');
  // An editor row without a color it can draw is still dropped and listed.
  const lost = [];
  const read = normalizeEditorStateData({ legend: { ...storedLegend(), entries: [{ caption: 'Bad', originalCaption: 'Bad', color: 'url(x)' }] } },
    { repairs: lost });
  assert.deepEqual(read.legend.entries, []);
  assert.deepEqual(lost.map((repair) => [repair.code, repair.label]), [['legend-color-dropped', 'Bad']]);
  // An editor row's color is read as every Session reader reads a paint (`readCommittedPaint`): without the
  // spaces JavaScript's trim() takes around it, then without those Python's check takes.
  const spaced = [];
  const around = normalizeEditorStateData({ legend: { ...storedLegend(), entries: [
    { caption: 'Mine', originalCaption: 'Mine', color: '\ufeff#123456' }, { caption: 'Own', originalCaption: 'Own', color: '\u0085red\u001c' }
  ] } }, { repairs: spaced });
  assert.deepEqual(colors(around.legend.entries), [['Mine', '#123456'], ['Own', '#FF0000']]);
  assert.deepEqual(spaced, []);
  // A dormant row is a renamed row of Python's (OV-120): its copy is discarded too. A stored color of a row of
  // Python's is a copy (V-OD22), whatever it holds and whether or not the user colored the row: no loss. A stored
  // color of an editor row that the user's Legend color replaces, which Save writes again, is listed (G2).
  const kept = [];
  const copies = normalizeEditorStateData({ legend: { ...storedLegend(),
    entries: [
      { caption: 'C', originalCaption: 'CDS', color: 'url(x)' }, { caption: 'tRNA', originalCaption: 'tRNA', color: 'url(x)' },
      { caption: 'rRNA', originalCaption: 'rRNA', color: '#123123' }, { caption: 'Mine', originalCaption: 'Mine', color: 'url(x)' }
    ],
    dormantEntries: [{ caption: 'Renamed', originalCaption: 'Gone', color: '#999999' }],
    colorOverrides: { tRNA: '#ff8800', rRNA: '#ff0000', Mine: '#00ff00' } } }, { repairs: kept });
  assert.deepEqual(colors(copies.legend.entries), [['CDS', null], ['tRNA', null], ['rRNA', null], ['Mine', '#00ff00']]);
  assert.deepEqual(colors(copies.legend.dormantEntries), [['Gone', null]]);
  assert.deepEqual(kept.map((repair) => [repair.code, repair.label]), [['legend-color-dropped', 'Mine']]);
});

// OV-4541: a Session keeps each Legend edit under the row's Python key, the "(+)" and "(-)" rows of a GC content or
// Depth track included, and Load gives each back under that key: the listed, the waiting (dormant) and the deleted
// rows with their names, and the colors and strokes. Which form the next Generate draws decides which wait.
test('a Session keeps the edits of the (+) and (-) rows of a track under their keys through Save and Load', () => {
  const written = JSON.parse(JSON.stringify({ legend: { ...storedLegend(),
    entries: [{ caption: 'High GC', originalCaption: 'GC content (+)' }, { caption: 'GC content (-)', originalCaption: 'GC content (-)' }],
    dormantEntries: [{ caption: 'Coverage up', originalCaption: 'Depth (+)' }, { caption: 'GC', originalCaption: 'GC content' }],
    deletedEntries: [{ caption: 'Depth (-)', originalCaption: 'Depth (-)' }],
    colorOverrides: { 'GC content (-)': '#0000ff', 'Depth (+)': '#ff0000' },
    strokeOverrides: { 'GC content (-)': { strokeColor: '#445566', strokeWidth: 2 } } } }));
  const repairs = [];
  const { legend } = normalizeEditorStateData(written, { repairs });
  const rows = (list) => list.map(({ originalCaption, caption }) => [originalCaption, caption]);
  assert.deepEqual(rows(legend.entries), [['GC content (+)', 'High GC'], ['GC content (-)', 'GC content (-)']]);
  assert.deepEqual(rows(legend.dormantEntries), [['Depth (+)', 'Coverage up'], ['GC content', 'GC']]);
  assert.deepEqual(rows(legend.deletedEntries), [['Depth (-)', 'Depth (-)']]);
  assert.deepEqual(legend.colorOverrides, { 'GC content (-)': '#0000ff', 'Depth (+)': '#ff0000' });
  assert.deepEqual(Object.keys(legend.strokeOverrides), ['GC content (-)']);
  assert.deepEqual(repairs, []);
});

test('a Session that recorded swatches shows the same Legend colors after Load', () => {
  const session = JSON.parse(readFileSync(new URL('../fixtures/sessions/HmmtDNA_ATskew.v40-schema5.json', import.meta.url), 'utf8'));
  const stored = session.editorState.legend;
  const { legend } = normalizeEditorStateData(session.editorState, { repairs: [], sessionVersion: session.version });
  const shown = keptLegendRowColors({ legendColorOverrides: legend.colorOverrides }, legend);
  assert.ok(legend.entries.length > 0);
  assert.equal(legend.entries.some((entry) => Object.hasOwn(entry, 'color')), false, 'no row of Python\'s holds its swatch');
  assert.deepEqual(legend.entries.map((entry) => shown.listed(entry)), stored.entries.map((entry) => entry.color));
});

// A drawing that is not shown reads its kept Result's swatches: after a
// palette switch and a Generate in another drawing, its rows show Python's
// swatch of its own Result, not a copy an earlier extraction recorded.
test('a drawing that is not shown shows its kept Result\'s swatches, the user\'s colors and its editor rows\' own', () => {
  const drawing = { legendColorOverrides: { tRNA: '#ff8800' } };
  const shown = keptLegendRowColors(drawing, { originalOrder: ['CDS', 'tRNA'], originalColors: { CDS: '#2e7d32', tRNA: '#ddce76' } });
  assert.equal(shown.listed({ caption: 'CDS', originalCaption: 'CDS', color: '#84b9ec' }), '#2e7d32', 'not a stale copy');
  assert.equal(shown.listed({ caption: 'CDS', originalCaption: 'CDS' }), '#2e7d32');
  assert.equal(shown.deleted({ caption: 'tRNA', originalCaption: 'tRNA' }), '#ff8800');
  assert.equal(shown.listed({ caption: 'Mine', originalCaption: 'Mine', color: '#123456' }), '#123456');
});
