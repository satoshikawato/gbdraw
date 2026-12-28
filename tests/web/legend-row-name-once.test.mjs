// OV-4201: the Legend tab names its rows on every render, and a row the
// displayed Result does not hold is named as the color rules that draw it are
// captioned (`legendRowName`, app/legend/entry-actions.js). It reads the rules
// of every row from one reading of the displayed Legend state
// (`legendRowRulesByKey`, services/specific-color-rules.js), not one reading
// per row per render; the reading follows each input of that state, so every
// name stays the one a fresh reading gives (`legendRowRules`).
import assert from 'node:assert/strict';
import test from 'node:test';
import { File } from 'node:buffer';
import { loadPageVue } from './helpers/vue-runtime.mjs';
import { installSvgDom } from '../../tools/svg-dom.mjs';
import { installSessionImportWorker } from './helpers/session-import-node.mjs';
import { row, svgOf } from './helpers/legend-result-svg.mjs';
import { withDrawings } from './helpers/drawing-state.mjs';

const Vue = loadPageVue();
globalThis.window = { Vue, DOMPurify: { sanitize: (value) => value } };
globalThis.document = { createElement: () => ({ click: () => {} }) };
installSvgDom();
globalThis.File = File;
globalThis.CSS = { escape: (value) => String(value) };
installSessionImportWorker();

const { createLegendEntryActions } = await import('../../gbdraw/web/js/app/legend/entry-actions.js');
const { legendRowRules } = await import('../../gbdraw/web/js/services/specific-color-rules.js');
const { createDisplayedPythonLegendRows, displayedLegendRowContext } = await import('../../gbdraw/web/js/services/feature-visibility.js');
const { ruleKey } = await import('../../gbdraw/web/js/services/rule-matchers.js');
const { recordColorMatches, requestWithoutResources } = await import('./helpers/rule-matches.mjs');

// The drawn features, counting each reading of them: one reading is one scan of the displayed Legend state.
const countedFeatures = (features) => {
  const counted = [...features];
  counted.scans = 0;
  counted[Symbol.iterator] = function* readFeatures() {
    counted.scans += 1;
    yield* features;
  };
  return counted;
};

// The Legend owner of one drawing, its mounted root, and the Vue state the Legend tab reads.
const legendOwner = ({ rules, svg, features = [], order = [], readLegendRowColors = () => { throw new Error('the names read no colors'); } }) => {
  const drawing = Vue.reactive({ manualSpecificRules: rules });
  // The preview surface: each Result root is mounted on a new surface element, as Vue mounts it.
  const surfaceOf = (root) => ({ querySelector: () => root });
  const svgContainer = Vue.shallowRef(surfaceOf(svg));
  const mounted = {
    get root() { return svgContainer.value.querySelector('svg'); },
    set root(root) { svgContainer.value = surfaceOf(root); }
  };
  // The revisions of the mounted root and Python's rows read from it, as state.js builds them.
  const resultEditRevision = Vue.shallowRef(0);
  const mountedResultRevision = Vue.shallowRef(0);
  const state = {
    results: Vue.ref([]), svgContainer, resultEditRevision, mountedResultRevision,
    displayedPythonLegendRows: createDisplayedPythonLegendRows({
      surface: svgContainer, editRevision: resultEditRevision, mountedRevision: mountedResultRevision
    }),
    displayedResultMetadata: () => null, legendKeyIsStale: () => false,
    extractedFeatures: Vue.shallowRef(countedFeatures(features)),
    originalLegendOrder: Vue.ref(order), originalLegendColors: Vue.ref({}),
    activeDrawing: () => drawing, ruleMatchingPending: Vue.ref(false)
  };
  const actions = createLegendEntryActions({
    state, readLegendRowColors,
    legendRowNames: Vue.shallowRef(new Map())
  });
  actions.readLegendRowNames();
  // The name a fresh reading of the displayed Legend state gives a key (the base's reading).
  const freshName = (key) => legendRowRules(key, displayedLegendRowContext(state, drawing))[0]?.cap ?? key;
  const scans = () => state.extractedFeatures.value.scans;
  return { actions, drawing, state, mounted, freshName, scans };
};

const sharedRules = () => ['#112233', '#445566', '#778899'].map((color) => ({ feat: 'CDS', qual: 'gene', val: color, color, cap: 'Shared' }));
const cds = (id) => ({ type: 'CDS', svg_id: id, fill_color: '#84b9ec', qualifiers: {} });

test('the Legend tab names every row of one Legend state from one reading of it, render after render', () => {
  const owner = legendOwner({ rules: sharedRules(), svg: svgOf([row('CDS', '#84b9ec', 0)]), features: [cds('f1'), cds('f2')] });
  const keys = ['Shared [#112233]', 'Shared [#445566]', 'Shared [#778899]', 'Deleted', 'CDS'];
  const before = owner.scans();
  for (let render = 0; render < 4; render += 1) {
    assert.deepEqual(keys.map(owner.actions.legendRowName), ['Shared', 'Shared', 'Shared', 'Deleted', 'CDS']);
    assert.deepEqual(keys.map(owner.actions.shownLegendName), ['Shared', 'Shared', 'Shared', 'Deleted', 'CDS']);
  }
  assert.equal(owner.scans() - before, 1, 'four renders of five rows read the features once');
});

test('a rule edit renames the rows it draws at the next render', () => {
  const owner = legendOwner({ rules: sharedRules(), svg: svgOf([]), features: [cds('f1')] });
  const keys = ['Shared [#112233]', 'Shared [#445566]', 'Solo', 'Solo [#778899]'];
  assert.deepEqual(keys.map(owner.actions.legendRowName), ['Shared', 'Shared', 'Solo', 'Solo [#778899]']);
  owner.drawing.manualSpecificRules[0].cap = 'Solo';
  owner.drawing.manualSpecificRules.splice(1, 1);
  assert.deepEqual(keys.map(owner.actions.legendRowName), keys.map(owner.freshName));
  assert.deepEqual(keys.map(owner.actions.legendRowName), ['Shared [#112233]', 'Shared [#445566]', 'Solo', 'Solo [#778899]']);
  owner.drawing.manualSpecificRules.push({ feat: 'CDS', qual: 'gene', val: 'x', color: '#778899', cap: 'Solo' });
  assert.deepEqual(keys.map(owner.actions.legendRowName), keys.map(owner.freshName));
  assert.equal(owner.actions.legendRowName('Solo [#778899]'), 'Solo');
});

// A rule of another color captioned as a row of Python's is compared with
// that row: the rule's row is named as the rule while the Result draws a CDS
// row, and is its key once a Result draws none.
const typedRule = () => ({ feat: 'gene', cap: 'CDS', color: '#ff0000' });

test('a new Result renames the rows it changes once its Legend is read', () => {
  const owner = legendOwner({ rules: [typedRule()], svg: svgOf([row('CDS', '#84b9ec', 0)]), order: ['CDS'] });
  assert.equal(owner.actions.legendRowName('CDS [#ff0000]'), 'CDS');
  owner.mounted.root = svgOf([row('tRNA', '#ddce76', 0)]);
  owner.actions.readLegendRowNames();
  assert.equal(owner.actions.legendRowName('CDS [#ff0000]'), 'CDS [#ff0000]');
  assert.equal(owner.freshName('CDS [#ff0000]'), 'CDS [#ff0000]');
});

// The mounted root's rows change in place (no new root): Python's rows of the
// root, and so the rules of each row, are read again when the edit is
// committed (`resultEditRevision`); the names the Result shows are read again
// by `readLegendRowNames`.
test('rows changed in place on the same root rename the rows they change once its Legend is read', () => {
  const svg = svgOf([row('CDS', '#84b9ec', 0)]);
  const owner = legendOwner({ rules: [typedRule()], svg, order: ['CDS'] });
  assert.equal(owner.actions.legendRowName('CDS [#ff0000]'), 'CDS');
  svg.querySelector('g[data-legend-key]').setAttribute('data-legend-key', 'tRNA');
  // The executor's commit of an edit of the mounted root (`commitActiveResultEdit`).
  owner.state.resultEditRevision.value += 1;
  owner.actions.readLegendRowNames();
  assert.equal(owner.mounted.root, svg, 'the root stays');
  assert.equal(owner.freshName('CDS [#ff0000]'), 'CDS [#ff0000]');
  assert.equal(owner.actions.legendRowName('CDS [#ff0000]'), owner.freshName('CDS [#ff0000]'));
});

// Before the binder reads a newly mounted root's Legend, the renders read the
// state once for that root, not once per row.
test('a root mounted before its Legend is read is read once, and its names are a fresh reading\'s', () => {
  const owner = legendOwner({ rules: [typedRule()], svg: svgOf([row('CDS', '#84b9ec', 0)]), order: ['CDS'], features: [cds('f1')] });
  const keys = ['CDS [#ff0000]', 'Deleted'];
  assert.deepEqual(keys.map(owner.actions.legendRowName), ['CDS', 'Deleted']);
  const before = owner.scans();
  owner.mounted.root = svgOf([row('tRNA', '#ddce76', 0)]);
  for (let render = 0; render < 3; render += 1) {
    assert.deepEqual(keys.map(owner.actions.legendRowName), ['CDS [#ff0000]', 'Deleted']);
  }
  assert.equal(owner.scans() - before, 1, 'three renders of the new root read the features once');
  owner.mounted.root = null;
  assert.deepEqual(keys.map(owner.actions.legendRowName), keys.map(owner.freshName), 'a removed root is read again');
  owner.mounted.root = svgOf([row('CDS', '#84b9ec', 0)]);
  assert.deepEqual(keys.map(owner.actions.legendRowName), keys.map(owner.freshName), 'a root mounted after another is read again');
});

// OV-307: a feature Python drew in the color of a row it drew for a rule
// takes the rule of the row's caption, once the rule matches are recorded;
// the matches recorded while the rule preparation runs show when it ends.
test('the rule matches recorded while the preparation runs name the rows once it ends', () => {
  const feature = {
    type: 'CDS', svg_id: 'fl2', record_key: 'record-1', biological_feature_id: 'fl2', fill_color: '#2266aa', qualifiers: {}
  };
  const rule = { feat: 'CDS', qual: 'locus_tag', val: '^FL2$', color: '#11aa55', cap: 'Group' };
  const owner = legendOwner({
    rules: [rule], svg: svgOf([row('CDS', '#54bcf8', 0), row('Group', '#2266aa', 20)]), features: [feature], order: ['CDS', 'Group']
  });
  assert.equal(owner.actions.legendRowName('Group [#11aa55]'), 'Group');
  owner.state.ruleMatchingPending.value = true;
  recordColorMatches(requestWithoutResources(), [feature], [ruleKey(owner.drawing.manualSpecificRules[0])], () => ({ matched: [0], priorities: [0] }));
  owner.state.ruleMatchingPending.value = false;
  assert.equal(owner.actions.legendRowName('Group [#11aa55]'), 'Group [#11aa55]');
  assert.equal(owner.freshName('Group [#11aa55]'), 'Group [#11aa55]');
});

// The Result of the highlight case: two drawn blocks (the first one's feature is the rule's) with Python's block stroke
// (`stroke`, `width`), the Legend rows of CDS and the rule "Mine", the Legend owner, and the similarity-group editor
// whose group holds the first block.
const highlightCase = async ({ stroke = '#000000', width = '0.5' } = {}) => {
  const { createOrthogroupEditor } = await import('../../gbdraw/web/js/app/orthogroups.js');
  const block = (id, stable, fill) => `<path id="${id}" data-gbdraw-feature-id="${id}" data-gbdraw-record-index="0"`
    + ` data-gbdraw-stable-feature-id="${stable}" fill="${fill}" stroke="${stroke}" stroke-width="${width}" d="M0 0h1"/>`;
  const legendRow = (key, fill, y) => `<g data-legend-key="${key}" transform="translate(0,${y})">`
    + `<path fill="${fill}" stroke="${stroke}" stroke-width="${width}" d="M0 0h1"/><text>${key}</text></g>`;
  const svg = new DOMParser().parseFromString(`<svg xmlns="http://www.w3.org/2000/svg"><g id="features">${block('f1', 's1', '#ff0000')}`
    + `${block('f2', 's2', '#84b9ec')}</g><g id="legend"><g id="feature_legend">${legendRow('CDS', '#84b9ec', 0)}`
    + `${legendRow('Mine', '#ff0000', 20)}</g></g></svg>`, 'image/svg+xml').documentElement;
  const feature = (id, stable, gene) => ({ type: 'CDS', svg_id: id, record_idx: 0, stable_feature_id: stable, qualifiers: { gene: [gene] } });
  const rule = { feat: 'CDS', qual: 'gene', val: '^b$', color: '#ff0000', cap: 'Mine' };
  const owner = legendOwner({ rules: [rule], svg, features: [feature('f1', 's1', 'b'), feature('f2', 's2', 'a')], order: ['CDS', 'Mine'] });
  const editor = createOrthogroupEditor({
    state: withDrawings({
      mode: 'linear', orthogroups: Vue.ref([{ id: 'og_1', members: [{ recordIndex: 0, stableFeatureId: 's1' }] }]),
      selectedOrthogroupId: Vue.ref('og_1'), orthogroupSearch: Vue.ref(''), orthogroupSortMode: Vue.ref('id'),
      clickedFeature: Vue.ref(null), showRightDrawer: Vue.ref(false), rightDrawerTab: Vue.ref('features'),
      svgContainer: owner.state.svgContainer, linearSeqs: Vue.reactive([]),
      extractedFeatures: owner.state.extractedFeatures, biologicalFeatures: Vue.ref([])
    }),
    memberAction: () => null
  });
  const read = () => ({
    ruleLine: Object.fromEntries([...owner.state.displayedPythonLegendRows.value].map(([key, row]) => [key, row.ruleLine])),
    rules: ['CDS', 'Mine'].map((key) => legendRowRules(key, displayedLegendRowContext(owner.state, owner.drawing)).length)
  });
  return { svg, owner, editor, read };
};

// OV-3738 review 2 N1: the similarity-group highlight strokes the mounted feature paths blue until it is cleared
// (app/orthogroups.js). It is no value of the drawing: a rule row's line is compared with the block stroke Python
// drew, read through the highlight, so its rules stay those before the highlight while it is on, after an edit
// committed during it, and after it is cleared.
test('a similarity-group highlight changes neither the rows read from the Result nor their rules', async () => {
  const { svg, owner, editor, read } = await highlightCase();
  const before = read();
  assert.deepEqual(before, { ruleLine: { CDS: true, Mine: true }, rules: [0, 1] });
  const firstBlock = svg.getElementById('f1');
  editor.highlightOrthogroupById('og_1');
  assert.equal(firstBlock.getAttribute('stroke'), '#2563eb', 'the first drawn block is highlighted');
  assert.deepEqual(read(), before, 'highlighted');
  // An edit of the mounted root committed while the group is highlighted (`commitActiveResultEdit`).
  owner.state.resultEditRevision.value += 1;
  assert.deepEqual(read(), before, 'an edit committed while highlighted');
  editor.clearOrthogroupHighlight();
  assert.equal(firstBlock.getAttribute('stroke'), '#000000', 'the highlight is cleared');
  assert.deepEqual(read(), before, 'highlight cleared');
  owner.state.resultEditRevision.value += 1;
  assert.deepEqual(read(), before, 'the next edit committed');
});

/** @param {{ svg: Element, owner: { state: { resultEditRevision: { value: number } } } }} highlighted */
const strokeEditor = async ({ svg, owner }) => {
  const { createEmptySvgMutationPlan, reconcileMountedResult } = await import('../../gbdraw/web/js/services/svg-result-ingestion.js');
  return (featureStrokes) => {
    reconcileMountedResult(svg, { ...createEmptySvgMutationPlan(1).operationsByResult[0], featureStrokes });
    // The executor's commit of an edit of the mounted root (`commitActiveResultEdit`).
    owner.state.resultEditRevision.value += 1;
  };
};

// OV-3738 review 3 P1: the highlight's record holds the stroke a path showed before it, which is the user's stroke edit
// when the feature was edited. An edit withdrawn while the group is highlighted returns the path and that record to
// Python's stroke, so the rows keep their rules.
test('a stroke edit withdrawn while its feature is highlighted is not read as Python\'s stroke', async () => {
  const { svg, owner, editor, read } = await highlightCase();
  const { pythonDrawnAttribute } = await import('../../gbdraw/web/js/services/result-paint-bases.js');
  const firstBlock = svg.getElementById('f1');
  const edit = await strokeEditor({ svg, owner });
  edit([{ renderedId: 'f1', strokeColor: '#ff0000', strokeWidth: 3 }]);
  assert.equal(firstBlock.getAttribute('stroke'), '#ff0000', 'the stroke edit is drawn');
  editor.highlightOrthogroupById('og_1');
  assert.equal(firstBlock.getAttribute('stroke'), '#2563eb', 'the first drawn block is highlighted');
  edit([]);
  assert.equal(firstBlock.getAttribute('stroke'), '#000000', 'the withdrawn edit returns the path to Python\'s stroke');
  assert.equal(pythonDrawnAttribute(firstBlock, 'stroke'), '#000000');
  assert.deepEqual(read(), { ruleLine: { CDS: true, Mine: true }, rules: [0, 1] }, 'the edit withdrawn while highlighted');
});

// OV-3738 review 4 P1: Python's own block stroke may have the highlight's color or width. The highlight's record is
// kept in step by the executor's writers, so a stroke edit withdrawn while the feature is highlighted leaves Python's
// stroke in the record, whatever its value, and nothing reads the highlight's value to tell the two apart.
for (const [stroke, width] of [['#2563eb', '0.5'], ['#000000', '2.4']]) {
  test(`a stroke edit withdrawn while highlighted reads Python's block stroke ${stroke} / ${width}`, async () => {
    const { svg, owner, editor, read } = await highlightCase({ stroke, width });
    const { pythonDrawnAttribute } = await import('../../gbdraw/web/js/services/result-paint-bases.js');
    const firstBlock = svg.getElementById('f1');
    const edit = await strokeEditor({ svg, owner });
    const before = read();
    assert.deepEqual(before, { ruleLine: { CDS: true, Mine: true }, rules: [0, 1] });
    edit([{ renderedId: 'f1', strokeColor: '#ff0000', strokeWidth: 3 }]);
    editor.highlightOrthogroupById('og_1');
    edit([]);
    assert.deepEqual(['stroke', 'stroke-width'].map((name) => pythonDrawnAttribute(firstBlock, name)), [stroke, width]);
    assert.deepEqual(read(), before, 'the edit withdrawn while highlighted');
    editor.clearOrthogroupHighlight();
    assert.deepEqual(['stroke', 'stroke-width'].map((name) => firstBlock.getAttribute(name)), [stroke, width], 'cleared');
    assert.deepEqual(read(), before, 'highlight cleared');
  });
}

// OV-4616: a typed row name is read as the Legend reads a caption (`writtenLegendCaption`): a name of only a forbidden
// or ignorable character names no row, and a name with a character XML forbids inside names the row whose key the
// Result writes with a space there.
test('a typed name is read as the Legend reads a caption when it names a row', () => {
  const owner = legendOwner({
    rules: [], svg: svgOf([row('Ribo somal', '#84b9ec', 0)]), order: ['Ribo somal'],
    readLegendRowColors: () => ({ listed: () => null, deleted: () => null })
  });
  Object.assign(owner.drawing, { legendEntries: { value: [{ caption: 'Ribo somal', originalCaption: 'Ribo somal' }] }, deletedLegendEntries: { value: [] } });
  owner.actions.readLegendRowNames();
  assert.equal(owner.actions.legendRowIsNamed('Ribo somal', 'Ribo\u000bsomal'), true, 'the key, typed with a forbidden character');
  assert.equal(owner.actions.findLegendRowNamed('Ribo\u000bsomal', ''), 'Ribo somal');
  // The sanitized Result holds keys and names trimmed as JavaScript trims (OV-4826), so a U+FEFF at an edge of the typed
  // name still names the row: no rename by an invisible character, and the Merge / Keep both dialog still finds it.
  for (const typed of ['Ribo somal\ufeff', '\ufeffRibo somal']) {
    assert.equal(owner.actions.legendRowIsNamed('Ribo somal', typed), true, `${JSON.stringify(typed)} names the row`);
    assert.equal(owner.actions.findLegendRowNamed(typed, ''), 'Ribo somal', `${JSON.stringify(typed)} finds the row`);
  }
  for (const blank of ['\u0001', '\u200b', '\ufeff', '\u0085']) {
    assert.equal(owner.actions.legendRowIsNamed('Ribo somal', blank), false, `${JSON.stringify(blank)} is no name of the row`);
    assert.equal(owner.actions.findLegendRowNamed(blank, ''), null, `${JSON.stringify(blank)} names no row`);
  }
});
