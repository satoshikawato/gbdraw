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

const Vue = loadPageVue();
globalThis.window = { Vue, DOMPurify: { sanitize: (value) => value } };
globalThis.document = { createElement: () => ({ click: () => {} }) };
installSvgDom();
globalThis.File = File;
globalThis.CSS = { escape: (value) => String(value) };
installSessionImportWorker();

const { createLegendEntryActions } = await import('../../gbdraw/web/js/app/legend/entry-actions.js');
const { legendRowRules } = await import('../../gbdraw/web/js/services/specific-color-rules.js');
const { displayedLegendRowContext } = await import('../../gbdraw/web/js/services/feature-visibility.js');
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
  const mounted = { root: svg };
  const state = {
    results: Vue.ref([]), svgContainer: Vue.shallowRef({ querySelector: () => mounted.root }),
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

// The mounted root's rows change in place (no new root): the names follow
// once its Legend is read again (`legendRowNames`, the signal of that read).
test('rows changed in place on the same root rename the rows they change once its Legend is read', () => {
  const svg = svgOf([row('CDS', '#84b9ec', 0)]);
  const owner = legendOwner({ rules: [typedRule()], svg, order: ['CDS'] });
  assert.equal(owner.actions.legendRowName('CDS [#ff0000]'), 'CDS');
  svg.querySelector('g[data-legend-key]').setAttribute('data-legend-key', 'tRNA');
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
