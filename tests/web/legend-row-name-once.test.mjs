// OV-4201: the Legend tab names its rows on every render, and a row the
// displayed Result does not hold is named as the color rules that draw it are
// captioned (`legendRowName`, app/legend/entry-actions.js). It reads the rules
// of every row from one reading of the displayed Legend state
// (`legendRowRulesByKey`, services/specific-color-rules.js), not one reading
// per row per render; the reading follows each input of that state, so every
// name stays the one a fresh reading gives (`legendRowRules`). A rule's row is
// keyed by its selector (`ruleRowId`), never by its caption and color, so its
// name is the name the displayed Result draws for it, else its rule's caption.
import assert from 'node:assert/strict';
import test from 'node:test';
import { File } from 'node:buffer';
import { loadPageVue } from './helpers/vue-runtime.mjs';
import { installFakeSvgDom } from './fake-svg-dom.mjs';
import { installSessionImportWorker } from './helpers/session-import-node.mjs';
import { row, svgOf } from './helpers/legend-result-svg.mjs';

const Vue = loadPageVue();
globalThis.window = { Vue, DOMPurify: { sanitize: (value) => value } };
globalThis.document = { createElement: () => ({ click: () => {} }) };
installFakeSvgDom();
globalThis.File = File;
globalThis.CSS = { escape: (value) => String(value) };
installSessionImportWorker();

const { createLegendEntryActions } = await import('../../gbdraw/web/js/app/legend/entry-actions.js');
const { legendRowRules, ruleRowId } = await import('../../gbdraw/web/js/services/specific-color-rules.js');
const { displayedLegendRowContext } = await import('../../gbdraw/web/js/services/feature-visibility.js');
const { recordRuleMatches, ruleKey } = await import('../../gbdraw/web/js/services/rule-matchers.js');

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
const legendOwner = ({ rules, svg, features = [], order = [] }) => {
  const drawing = Vue.reactive({ manualSpecificRules: rules });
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

test('the Legend tab names every row of one Legend state from one reading of it, render after render', () => {
  const owner = legendOwner({ rules: sharedRules(), svg: svgOf([row('CDS', '#84b9ec', 0)]), features: [cds('f1'), cds('f2')] });
  const keys = [...SHARED, 'Deleted', 'CDS'];
  const before = owner.scans();
  for (let render = 0; render < 4; render += 1) {
    assert.deepEqual(keys.map(owner.actions.legendRowName), ['Shared', 'Shared', 'Shared', 'Deleted', 'CDS']);
    assert.deepEqual(keys.map(owner.actions.shownLegendName), ['Shared', 'Shared', 'Shared', 'Deleted', 'CDS']);
  }
  assert.equal(owner.scans() - before, 1, 'four renders of five rows read the features once');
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

test('a new Result renames the rows it changes once its Legend is read', () => {
  const owner = legendOwner({ rules: [typedRule()], svg: svgOf([row('CDS', '#84b9ec', 0)]), order: ['CDS'] });
  assert.equal(owner.actions.legendRowName(TYPED), 'CDS');
  owner.mounted.root = svgOf([row('CDS', '#84b9ec', 0), typedRow(20)]);
  owner.actions.readLegendRowNames();
  assert.equal(owner.actions.legendRowName(TYPED), 'Marker');
  owner.mounted.root = svgOf([row('tRNA', '#ddce76', 0)]);
  owner.actions.readLegendRowNames();
  assert.equal(owner.actions.legendRowName(TYPED), 'CDS');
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

// Before the binder reads a newly mounted root's Legend, the renders read the
// state once for that root, not once per row.
test('a root mounted before its Legend is read is read once, and its names are a fresh reading\'s', () => {
  const owner = legendOwner({ rules: [typedRule()], svg: svgOf([row('CDS', '#84b9ec', 0)]), order: ['CDS'], features: [cds('f1')] });
  const keys = [TYPED, 'Deleted'];
  assert.deepEqual(keys.map(owner.actions.legendRowName), ['CDS', 'Deleted']);
  const before = owner.scans();
  owner.mounted.root = svgOf([row('tRNA', '#ddce76', 0)]);
  for (let render = 0; render < 3; render += 1) {
    assert.deepEqual(keys.map(owner.actions.legendRowName), ['CDS', 'Deleted']);
  }
  assert.equal(owner.scans() - before, 1, 'three renders of the new root read the features once');
  owner.mounted.root = null;
  assert.deepEqual(keys.map(owner.actions.legendRowName), keys.map(owner.freshName), 'a removed root is read again');
  owner.mounted.root = svgOf([row('CDS', '#84b9ec', 0)]);
  assert.deepEqual(keys.map(owner.actions.legendRowName), keys.map(owner.freshName), 'a root mounted after another is read again');
});

// OV-307: a feature Python drew in the color of a row it drew for a rule
// takes the rule of that row once the rule matches are recorded. The rule's
// row is keyed by its selector, so the matches recorded while the rule
// preparation runs, and those it ends with, leave the row's name the rule's.
test('the rule matches recorded while the preparation runs name the rows once it ends', () => {
  const feature = { type: 'CDS', svg_id: 'fl2', fill_color: '#2266aa', qualifiers: {} };
  const rule = { feat: 'CDS', qual: 'locus_tag', val: '^FL2$', color: '#11aa55', cap: 'Group' };
  const owner = legendOwner({
    rules: [rule], svg: svgOf([row('CDS', '#54bcf8', 0), row('Group', '#2266aa', 20)]), features: [feature], order: ['CDS', 'Group']
  });
  const key = ruleRowId(rule);
  assert.equal(owner.actions.legendRowName(key), 'Group');
  owner.state.ruleMatchingPending.value = true;
  recordRuleMatches([feature], [ruleKey(owner.drawing.manualSpecificRules[0])], () => ({ matched: [0], priorities: [0], declined: [] }));
  assert.equal(owner.actions.legendRowName(key), 'Group');
  owner.state.ruleMatchingPending.value = false;
  assert.equal(owner.actions.legendRowName(key), 'Group');
  assert.equal(owner.freshName(key), 'Group');
});
