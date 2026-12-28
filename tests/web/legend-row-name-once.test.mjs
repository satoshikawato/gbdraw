// OV-4201: the Legend tab names its rows on every render, and a row the
// displayed Result does not hold is named as the color rules that draw it are
// captioned (`legendRowName`, app/legend/entry-actions.js). It reads the rules
// of every row from one reading of the displayed Legend state
// (`legendRowRulesByKey`, services/specific-color-rules.js), not one reading
// per row per render; the reading follows each input of that state, so every
// name stays the one a fresh reading gives (`legendRowRules`). A rule's row is
// keyed by its selector (`ruleRowId`), never by its caption and color, so its
// name is the name the displayed Result draws for it, else its rule's caption:
// the rules of a row read no row of the mounted root, so a new root or a new
// reading of its Legend reads the state no further.
import assert from 'node:assert/strict';
import test from 'node:test';
import { File } from 'node:buffer';
import { loadPageVue } from './helpers/vue-runtime.mjs';
import { installSvgDom } from '../../tools/svg-dom.mjs';
import { installSessionImportWorker } from './helpers/session-import-node.mjs';
import { row, svgOf } from './helpers/legend-result-svg.mjs';

const Vue = loadPageVue();
globalThis.window = { Vue, DOMPurify: { sanitize: (value) => value } };
globalThis.document = { createElement: () => ({ click: () => {} }) };
installSvgDom();
globalThis.File = File;
globalThis.CSS = { escape: (value) => String(value) };
installSessionImportWorker();

const { createLegendEntryActions } = await import('../../gbdraw/web/js/app/legend/entry-actions.js');
const { legendRowRules, ruleRowId } = await import('../../gbdraw/web/js/services/specific-color-rules.js');
const { displayedLegendRowContext } = await import('../../gbdraw/web/js/services/feature-visibility.js');
const { recordVisibilityMatchesOf, requestWithoutResources } = await import('./helpers/rule-matches.mjs');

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
const legendOwner = ({ rules, svg, features = [], order = [], visibilityRules = [] }) => {
  const drawing = Vue.reactive({ manualSpecificRules: rules, featureVisibilityManualRules: visibilityRules });
  const mounted = { root: svg };
  const state = {
    results: Vue.ref([]), svgContainer: Vue.shallowRef({ querySelector: () => mounted.root }),
    displayedResultMetadata: () => null, legendKeyIsStale: () => false,
    extractedFeatures: Vue.shallowRef(countedFeatures(features)),
    originalLegendOrder: Vue.ref(order), originalLegendColors: Vue.ref({}),
    activeDrawing: () => drawing, ruleMatchingPending: Vue.ref(false)
  };
  const actions = createLegendEntryActions({
    state, readLegendRowColors: () => { throw new Error('the names read no colors'); },
    legendRowNames: Vue.shallowRef(new Map())
  });
  actions.readLegendRowNames();
  // The name a fresh reading of the displayed Legend state gives a key (the base's reading).
  const freshName = (key) => legendRowRules(key, displayedLegendRowContext(state, drawing))[0]?.cap ?? key;
  const scans = () => state.extractedFeatures.value.scans;
  return { actions, drawing, state, mounted, freshName, scans };
};

const sharedRules = () => ['#112233', '#445566', '#778899'].map((color) => ({ feat: 'CDS', qual: 'gene', val: color, color, cap: 'Shared' }));
const SHARED = sharedRules().map((rule) => ruleRowId(rule));
const cds = (id) => ({ type: 'CDS', svg_id: id, fill_color: '#84b9ec', qualifiers: {} });

// A rule for every type of the type color value draws a row per drawn type, so its rows' keys need the features
// (`ruleFillsOf`): the names of one Legend state read them once.
test('the Legend tab names every row of one Legend state from one reading of it, render after render', () => {
  const every = { feat: '*', qual: 'gene', val: 'x', color: 'palette', cap: 'Every' };
  const owner = legendOwner({ rules: [...sharedRules(), every], svg: svgOf([row('CDS', '#84b9ec', 0)]), features: [cds('f1'), cds('f2')] });
  const keys = [...SHARED, ruleRowId(every, 'CDS'), 'Deleted', 'CDS'];
  const names = ['Shared', 'Shared', 'Shared', 'Every', 'Deleted', 'CDS'];
  const before = owner.scans();
  for (let render = 0; render < 4; render += 1) {
    assert.deepEqual(keys.map(owner.actions.legendRowName), names);
    assert.deepEqual(keys.map(owner.actions.shownLegendName), names);
  }
  assert.equal(owner.scans() - before, 1, 'four renders of six rows read the features once');
});

// A renamed rule keeps its row; a removed rule's row names no rule; a rule
// added with that selector draws that row again (the receipt).
test('a rule edit renames the rows it draws at the next render', () => {
  const owner = legendOwner({ rules: sharedRules(), svg: svgOf([]), features: [cds('f1')] });
  const keys = [...SHARED, 'Solo'];
  assert.deepEqual(keys.map(owner.actions.legendRowName), ['Shared', 'Shared', 'Shared', 'Solo']);
  owner.drawing.manualSpecificRules[0].cap = 'Solo';
  owner.drawing.manualSpecificRules.splice(1, 1);
  assert.deepEqual(keys.map(owner.actions.legendRowName), keys.map(owner.freshName));
  assert.deepEqual(keys.map(owner.actions.legendRowName), ['Solo', SHARED[1], 'Shared', 'Solo']);
  owner.drawing.manualSpecificRules.push({ feat: 'CDS', qual: 'gene', val: '#445566', color: '#778899', cap: 'Back' });
  assert.deepEqual(keys.map(owner.actions.legendRowName), keys.map(owner.freshName));
  assert.deepEqual(keys.map(owner.actions.legendRowName), ['Solo', 'Back', 'Shared', 'Solo']);
});

// A rule of another color captioned as a row of Python's draws a row of its
// own, keyed by its selector: never compared with Python's CDS row, it is
// named as the rule is captioned whatever rows the Result draws, and as the
// Result names it where the Result draws it (`data-legend-name`; here a Result
// drawn before the rule was renamed).
const typedRule = () => ({ feat: 'gene', cap: 'CDS', color: '#ff0000' });
const TYPED = ruleRowId(typedRule());
const typedRow = (y) => row(TYPED, '#ff0000', y, { 'data-legend-name': 'Marker' });

test('a new Result renames the rows it changes once its Legend is read, and reads the state no further', () => {
  const owner = legendOwner({ rules: [typedRule()], svg: svgOf([row('CDS', '#84b9ec', 0)]), order: ['CDS'], features: [cds('f1')] });
  assert.equal(owner.actions.legendRowName(TYPED), 'CDS');
  const before = owner.scans();
  owner.mounted.root = svgOf([row('CDS', '#84b9ec', 0), typedRow(20)]);
  owner.actions.readLegendRowNames();
  assert.equal(owner.actions.legendRowName(TYPED), 'Marker');
  owner.mounted.root = svgOf([row('tRNA', '#ddce76', 0)]);
  owner.actions.readLegendRowNames();
  assert.equal(owner.actions.legendRowName(TYPED), 'CDS');
  assert.equal(owner.scans() - before, 0, 'reading a root\'s Legend rows reads no rule of a row again');
  assert.equal(owner.freshName(TYPED), 'CDS');
});

// The mounted root's rows change in place (no new root): the names follow
// once its Legend is read again (`legendRowNames`, the signal of that read).
test('rows changed in place on the same root rename the rows they change once its Legend is read', () => {
  const svg = svgOf([row('CDS', '#84b9ec', 0)]);
  const owner = legendOwner({ rules: [typedRule()], svg, order: ['CDS'] });
  assert.equal(owner.actions.legendRowName(TYPED), 'CDS');
  const drawn = svg.querySelector('g[data-legend-key]');
  drawn.setAttribute('data-legend-key', TYPED);
  drawn.setAttribute('data-legend-name', 'Marker');
  assert.equal(owner.actions.legendRowName(TYPED), 'CDS', 'the names follow the root once its Legend is read');
  owner.actions.readLegendRowNames();
  assert.equal(owner.mounted.root, svg, 'the root stays');
  assert.equal(owner.actions.legendRowName(TYPED), 'Marker');
  drawn.setAttribute('data-legend-key', 'tRNA');
  owner.actions.readLegendRowNames();
  assert.equal(owner.actions.legendRowName(TYPED), owner.freshName(TYPED));
  assert.equal(owner.actions.legendRowName(TYPED), 'CDS');
});

// A root mounted, removed or mounted again changes no rule of a row (a rule's
// row is keyed by its selector, never by the root's rows): the renders read
// the state no further, and each name is a fresh reading's.
test('a root mounted, removed or mounted again reads the state no further, and its names are a fresh reading\'s', () => {
  const owner = legendOwner({ rules: [typedRule()], svg: svgOf([row('CDS', '#84b9ec', 0)]), order: ['CDS'], features: [cds('f1')] });
  const keys = [TYPED, 'Deleted'];
  assert.deepEqual(keys.map(owner.actions.legendRowName), ['CDS', 'Deleted']);
  let scans = 0;
  for (const root of [svgOf([row('tRNA', '#ddce76', 0)]), null, svgOf([row('CDS', '#84b9ec', 0)])]) {
    owner.mounted.root = root;
    const fresh = keys.map(owner.freshName);
    const before = owner.scans();
    for (let render = 0; render < 3; render += 1) assert.deepEqual(keys.map(owner.actions.legendRowName), fresh);
    scans += owner.scans() - before;
  }
  assert.equal(scans, 0, 'nine renders under three roots read the features no further');
});

// OV-307 today: the rule preparation records Python's Feature visibility
// matches while `ruleMatchingPending` holds. Those matches decide the features
// the displayed Result draws, and so the rows of a rule for every type of the
// type color value (one row per drawn type). While the preparation runs the
// Legend tab keeps the rows' names, by row id; once it ends they follow the
// recorded matches: a type no feature is drawn of any more has no row of the
// rule, and its row id names no rule.
test('the Feature visibility matches recorded while the rule preparation runs rename the rows of a rule per type once it ends', () => {
  const gene = { type: 'CDS', svg_id: 'c1', record_key: 'record-1', biological_feature_id: 'c1', fill_color: '#84b9ec', qualifiers: {} };
  const trna = { type: 'tRNA', svg_id: 't1', record_key: 'record-1', biological_feature_id: 't1', fill_color: '#ddce76', qualifiers: { product: ['tRNA-Leu'] } };
  const hideTrna = { recordId: '*', featureType: 'tRNA', qualifier: 'product', value: '.', action: 'off' };
  const rule = { feat: '*', qual: 'gene', val: '.', color: 'palette', cap: 'Typed' };
  const owner = legendOwner({ rules: [rule], svg: svgOf([]), features: [gene, trna], visibilityRules: [hideTrna] });
  const keys = ['CDS', 'tRNA'].map((type) => ruleRowId(rule, type));
  assert.deepEqual(keys.map(owner.actions.legendRowName), ['Typed', 'Typed'], 'unknown matches keep the tRNA drawn');
  owner.state.ruleMatchingPending.value = true;
  assert.deepEqual(keys.map(owner.actions.legendRowName), ['Typed', 'Typed']);
  recordVisibilityMatchesOf(requestWithoutResources(), [gene, trna], hideTrna, [trna]);
  assert.deepEqual(keys.map(owner.actions.legendRowName), ['Typed', 'Typed'], 'the names hold while the preparation runs');
  owner.state.ruleMatchingPending.value = false;
  assert.deepEqual(keys.map(owner.actions.legendRowName), keys.map(owner.freshName));
  assert.deepEqual(keys.map(owner.actions.legendRowName), ['Typed', keys[1]], 'the hidden type has no row of the rule');
});
