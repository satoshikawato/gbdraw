import assert from 'node:assert/strict';
import test from 'node:test';

import { resultCatalogFeatures } from '../../gbdraw/web/js/services/feature-catalog.js';
import {
  featureDrawnContext,
  legendRowsShowable,
  legendRuleOrder,
  resultLegendRowKeys,
  resultLegendSources,
  sameLegendSources,
  setFeatureVisibilityOverride
} from '../../gbdraw/web/js/services/feature-visibility.js';
import { ruleKey } from '../../gbdraw/web/js/services/rule-matchers.js';
import { recordColorMatches } from './helpers/rule-matches.mjs';
import { FEATURE_EDITS_SLICE } from '../../gbdraw/web/js/services/drawing/feature-edits.js';
// A feature-edits slice over a draft map, so a writer writes the map.
const editsOf = (featureOverrides, featurePlacementOverrides) => FEATURE_EDITS_SLICE.create({ featureOverrides, featurePlacementOverrides }).handle;

// OV-42, OV-43 (Owner decision 2026-10-06, option A): a live edit that changes
// what a Result's Legend derives from asks for the automatic rerender, so the
// source must change with the drawn types, their first-drawn order, and the
// specific color rules a drawn feature uses, and with nothing else.
const anchorProfile = { precision: 'exact', operator: 'single', partOrder: 'biological', strand: '+' };
const biological = (id, type, start) => ({
  recordKey: 'REC1', biologicalFeatureId: id, record_id: 'REC1', type, start, end: start + 30, strand: 1,
  anchorProfile, qualifiers: { locus_tag: [id] }
});
const rendered = (id) => ({
  svgId: `svg-${id}`, recordKey: 'REC1', biologicalFeatureId: id, fillColor: '#000000',
  drawnSelector: { hash: `svg-${id}`, location: null, recordLocation: null }
});
// Python draws the CDS A first, then the repeat_region R, then the CDS B.
const catalog = {
  schema: 5,
  items: [{
    resultIndex: 0,
    resultName: 'result-0.svg',
    recordKeys: ['REC1'],
    biologicalFeatures: [biological('A', 'CDS', 0), biological('R', 'repeat_region', 100), biological('B', 'CDS', 200)],
    features: ['A', 'R', 'B'].map(rendered),
    orthogroups: [],
    annotations: [],
    comparisonMatches: []
  }]
};
const stateOf = (featureOverrides = {}, rules = []) => ({
  featureCatalog: { value: catalog },
  results: { value: [{ name: 'result-0.svg', content: '<svg />' }] },
  selectedResultIndex: { value: 0 },
  featureOverrides,
  featureVisibilityManualRules: [],
  manualSpecificRules: rules
});
const sourcesOf = (hidden = [], rules = []) => {
  const featureOverrides = {};
  const { biological: features } = resultCatalogFeatures(stateOf(), 'circular');
  hidden.forEach((id) => setFeatureVisibilityOverride(
    editsOf(featureOverrides), features.find((feature) => feature.biological_feature_id === id), 'off'
  ));
  const state = stateOf(featureOverrides, rules);
  const context = {
    ...featureDrawnContext(state, { diagramOptions: { selectedFeaturesSet: ['CDS', 'repeat_region'] } }),
    colorRules: rules
  };
  return resultLegendSources(state, 'circular', context);
};
const rule = (cap, color = '#ff0000') => ({ feat: 'CDS', qual: 'locus_tag', val: '^A$', color, cap });

test('hiding the first drawn feature of a type that Python draws first changes the source', () => {
  assert.equal(sameLegendSources(sourcesOf(), sourcesOf(['A'])), false, 'the CDS row moves behind repeat_region');
  assert.equal(sameLegendSources(sourcesOf(), sourcesOf(['A', 'B'])), false, 'the CDS row is gone');
});

test('hiding a later feature of a drawn type leaves the source as it is', () => {
  assert.equal(sameLegendSources(sourcesOf(), sourcesOf(['B'])), true);
});

test('a rule match that is not known yet reads as a changed source', () => {
  // The match of a rule is Python's, prepared before the edit commits; until
  // then no source equals another, so a missed change cannot hide here.
  const unknown = sourcesOf([], [rule('alpha')]);
  assert.deepEqual(unknown, [null]);
  assert.equal(sameLegendSources(unknown, unknown), false);
  assert.equal(sameLegendSources([], []), true);
  assert.equal(sameLegendSources(['a'], ['a', 'b']), false);
});

test('a type without a captioned rule needs no match, whatever its rules match', () => {
  // The rule has no caption, so Python draws the type's default row either way.
  const uncaptioned = { feat: 'CDS', qual: 'locus_tag', val: '^A$', color: '#ff0000', cap: '' };
  const [source] = sourcesOf([], [uncaptioned]);
  assert.notEqual(source, null);
  assert.equal(sameLegendSources(sourcesOf(), sourcesOf([], [uncaptioned])), true, 'an uncaptioned rule draws no row');
  assert.equal(sameLegendSources(sourcesOf([], [uncaptioned]), sourcesOf([], [{ ...uncaptioned, val: '^B$' }])), true);
});

// U3a 1d (R14-8): a rule change asks for the automatic rerender only when the
// Legend rows it regroups cannot be shown live. Each row of the displayed
// Result keeps its features together: it is relabeled (its old row hidden,
// the new one shown), merged into a row it joins, or recolored. A row that
// loses part of its features, a row built from parts of others, a merge into
// a new row, an unknown match, or a row of another batch Result that changes
// asks Python. `rows` are each Result's features, `[id, type]`; the rules
// match by locus_tag.
const batchStateOf = (rows, rules) => {
  const items = rows.map((features, resultIndex) => {
    const record = `REC${resultIndex + 1}`;
    const drawn = features.map(([id, type], index) => ({
      ...biological(id, type, index * 100), recordKey: record, record_id: record
    }));
    return {
      resultIndex,
      resultName: `result-${resultIndex}.svg`,
      recordKeys: [record],
      biologicalFeatures: drawn,
      features: features.map(([id]) => ({ ...rendered(id), recordKey: record })),
      orthogroups: [],
      annotations: [],
      comparisonMatches: []
    };
  });
  return {
    featureCatalog: { value: { schema: 5, items } },
    results: { value: rows.map((_, index) => ({ name: `result-${index}.svg`, content: '<svg />' })) },
    selectedResultIndex: { value: 0 },
    featureOverrides: {},
    featureVisibilityManualRules: [],
    manualSpecificRules: rules
  };
};
const tagRule = (pattern, cap, color = '#ff0000') => ({ feat: 'CDS', qual: 'locus_tag', val: `^(${pattern})$`, color, cap });
// Records each rule's match on the rendered features of every Result, as the
// rule preparation does with Python's answers.
const prepareMatches = (state, rules) => {
  const request = { renderRequest: {}, resources: {} };
  state.results.value.forEach((_, index) => {
    const features = [...resultCatalogFeatures(state, 'circular', index).renderedByIdentity.values()];
    const keys = rules.map(ruleKey);
    recordColorMatches(request, features, keys, (featureIndex) => {
      const tag = features[featureIndex].locus_tag || features[featureIndex].biological_feature_id;
      const matched = rules.flatMap((rule, ruleIndex) => (
        rule.feat === features[featureIndex].type && new RegExp(rule.val).test(tag) ? [ruleIndex] : []
      ));
      return { matched, priorities: matched.map(() => 0) };
    });
  });
};
const rowKeysOf = (rows, rules, { prepared = true } = {}) => {
  const state = batchStateOf(rows, rules);
  if (prepared) prepareMatches(state, rules);
  const context = {
    ...featureDrawnContext(state, { diagramOptions: { selectedFeaturesSet: ['CDS', 'repeat_region'] } }),
    colorRules: rules
  };
  return resultLegendRowKeys(state, 'circular', context);
};
/** @param {string[]} shown */
const showing = (shown) => (key) => shown.includes(key);
const ONE = [[['A', 'CDS'], ['R', 'repeat_region'], ['B', 'CDS']]];

// Whether the displayed Result shows the rows the rules regroup (`before`
// rules to `after` rules), with Python's rule order of the rules before.
const showable = (rows, before, after, options) => legendRowsShowable(
  rowKeysOf(rows, before), rowKeysOf(rows, after), { displayed: 0, firstRule: legendRuleOrder(before, { palette: {}, types: [] }), ...options }
);

// Option B (PRODUCT_DECISION legend.row-identity, 2026-12-13): Python keys a rule row by its rule's selector
// (`rule:` + JSON [type, qualifier, pattern]), whichever caption or color the rule has, and a History restore reads
// the same keys (the caption keys of OV-1235 and the restore by caption of D-15-38 retired).
const shared = [tagRule('A', 'alpha'), tagRule('B', 'alpha', '#00ff00')];
const idOf = (pattern) => `rule:${JSON.stringify(['CDS', 'locus_tag', `^(${pattern})$`])}`;

// U3a 1d (R14-8), as the rule rows are keyed now: a caption or a color is no part of a rule row's key, so a rule edit
// moves a key only when it changes the selector (type, qualifier, pattern) of a rule that draws a row, or adds or
// removes such a rule. A row whose key moves is relabeled in place (the old key hidden, the new one shown), merged
// into a row it joins, or built anew (asks Python).
test('a caption or color change moves no row key; a selector change relabels its row, a merge into a shown row is shown live', () => {
  const AB = idOf('A|B');
  const alpha = [tagRule('A|B', 'alpha')];
  const reselected = [tagRule('A|B|Z', 'alpha')];
  const ZB = idOf('A|B|Z');
  // The caption or the color of a rule names no key: the row stays, whatever the displayed Result shows.
  assert.equal(showable(ONE, alpha, [tagRule('A|B', 'beta')], { shows: showing(['repeat_region']) }), true, 'relabel: the key stays');
  assert.equal(showable(ONE, alpha, [tagRule('A|B', 'alpha', '#00ff00')], { shows: showing([AB, 'repeat_region']) }), true, 'recolor');
  // A selector change takes the row's features to a new key: it relabels the row in place.
  assert.equal(showable(ONE, alpha, reselected, { shows: showing([ZB, 'repeat_region']) }), true,
    'selector change: the old row hidden, the new row shown');
  assert.equal(showable(ONE, alpha, reselected, { shows: showing([AB, ZB, 'repeat_region']) }), false,
    'selector change while the old row stays shown');
  assert.equal(showable(ONE, alpha, reselected, { shows: showing(['repeat_region']) }), false, 'selector change without the new row');
  assert.equal(showable(ONE, alpha, reselected, {
    shows: showing([ZB, 'repeat_region']), placed: (key, next) => key === AB && next === ZB
  }), true, 'selector change whose new row takes the old row\'s place');
  assert.equal(showable(ONE, alpha, reselected, { shows: showing([ZB, 'repeat_region']), placed: () => false }),
    false, 'selector change whose new row is appended: Python keeps it in the old row\'s place');
  // Two rules whose captions are written alike keep two rows before the edits (the name merge runs after them).
  assert.equal(showable(ONE, [tagRule('A', 'alpha'), tagRule('B', 'beta')], [tagRule('A', 'alpha'), tagRule('B', 'alpha')],
    { shows: showing([idOf('A'), idOf('B'), 'repeat_region']) }), true, 'a caption written like another rule\'s moves no key');
  // The palette row of a type with features is renamed by rules of its features (P-1).
  assert.equal(showable(ONE, [], [tagRule('A|B', 'gamma')], { shows: showing([AB, 'repeat_region']) }), true,
    'the CDS row relabeled');
});

// U3a review H2: Python places a merged row at the first rule of its row, so a merge into a row whose rule comes
// later moves that row. A rule row is merged into another by a rule that stops drawing one (the features then take
// the next rule that matches them, or the type's "other" row).
test('a merge into a row whose rule comes later asks Python; a merge into an "other" row does not', () => {
  const THREE = [[['A', 'CDS'], ['G', 'CDS'], ['B', 'CDS'], ['D', 'CDS']]];
  const [A, G, B, AB] = ['A', 'G', 'B', 'A|B'].map(idOf);
  const rules = [tagRule('A', 'alpha'), tagRule('G', 'gamma', '#00ff00'), tagRule('B', 'beta')];
  const later = [tagRule('B', 'beta'), rules[1], tagRule('A|B', 'alpha')];
  assert.equal(showable(THREE, later, [later[1], later[2]], { shows: showing([G, AB, 'other proteins']) }), false,
    'the row of B (an earlier rule) merged into the row of A|B, whose rule comes later');
  // The row of an earlier rule that takes a later rule's features keeps its place (`firstRule`).
  const keysOf = (...pairs) => new Map(pairs);
  const earlier = legendRuleOrder([tagRule('A', 'alpha'), tagRule('B', 'beta')], { palette: {}, types: [] });
  assert.equal(legendRowsShowable([keysOf(['a', A], ['b', B])], [keysOf(['a', A], ['b', A])],
    { displayed: 0, shows: showing([A]), firstRule: earlier }), true, 'the row of B merged into the earlier row of A');
  assert.equal(legendRowsShowable([keysOf(['a', A], ['b', B])], [keysOf(['a', B], ['b', B])],
    { displayed: 0, shows: showing([B]), firstRule: earlier }), false, 'the row of A merged into the later row of B');
  assert.equal(showable(THREE, rules, [rules[1], rules[2]], { shows: showing([G, B, 'other proteins']) }), true,
    'the row of A merged into other proteins (its rule removed)');
});

// The merge of OV-1235 (a caption written in several colors) is no key move now: the rows keep their keys and
// the one-name-one-swatch merge runs on the drawn names after the edits.
test('a rule renamed or recolored to join the name of another rule\'s row moves no key', () => {
  const THREE = [[['A', 'CDS'], ['G', 'CDS'], ['B', 'CDS']]];
  const tail = [tagRule('G', 'alpha'), tagRule('B', 'alpha', '#00ff00')];
  const shows = showing([idOf('A'), idOf('G'), idOf('B')]);
  assert.equal(showable(THREE, [tagRule('A', 'beta', '#00ff00'), ...tail], [tagRule('A', 'alpha', '#00ff00'), ...tail], { shows }), true,
    'beta renamed alpha');
  assert.equal(showable(THREE, [tagRule('A', 'alpha', '#111111'), ...tail], [tagRule('A', 'alpha', '#00ff00'), ...tail], { shows }), true,
    'alpha [#111111] recolored');
  assert.equal(showable(THREE, [...tail, tagRule('A', 'beta', '#00ff00')], [...tail, tagRule('A', 'alpha', '#00ff00')], { shows }), true,
    'a row of a later rule renamed alpha');
});

// U3a review M1, L1: a History restore shows the bytes History kept. A
// relabel shows only where the new row took the old row's place; the rows a
// restore splits are exact when the restored Result shows Python's rows.
test('a History restore accepts a relabel in place and an exact split', () => {
  const [A, B, ZB] = ['A', 'B', 'A|B|Z'].map(idOf);
  const alpha = [tagRule('A|B', 'alpha')];
  const reselected = [tagRule('A|B|Z', 'alpha')];
  assert.equal(showable(ONE, alpha, reselected, { shows: showing([ZB, 'repeat_region']), placed: () => false, restored: () => true }),
    false, 'a relabel whose new row the restored Result appended');
  const two = [tagRule('A', 'alpha'), tagRule('B', 'beta')];
  const merged = [tagRule('A|B', 'alpha')];
  assert.equal(showable(ONE, merged, two, { shows: showing([A, B, 'repeat_region']) }), false,
    'a split asks Python');
  assert.equal(showable(ONE, merged, two, { shows: showing([A, B, 'repeat_region']), restored: () => true }), true,
    'Undo of a merge: the restored Result shows Python\'s rows of both keys');
  assert.equal(showable(ONE, merged, two, { shows: showing([A, B, 'repeat_region']), restored: (key) => key !== B }),
    false, 'a split whose new row a commit showed before Python drew it');
  assert.equal(showable(ONE, merged, two, { shows: showing([A, 'repeat_region']), restored: showing([A, 'repeat_region']) }),
    false, 'a split whose new row the restored Result lacks');
});

test('a split, a merge into a new row, a caption swap, an unknown match or a generated caption', () => {
  const [A, B, AB] = ['A', 'B', 'A|B'].map(idOf);
  const alpha = [tagRule('A|B', 'alpha')];
  const all = showing([AB, A, B, idOf('A|B|Z'), 'other proteins', 'repeat_region']);
  assert.equal(showable(ONE, alpha, [tagRule('A', 'alpha')], { shows: all }), false, 'B leaves the row for other proteins');
  assert.equal(showable(ONE, [], [tagRule('A', 'gamma')], { shows: all }), false, 'a row built from part of the CDS row');
  const two = [tagRule('A', 'alpha'), tagRule('B', 'beta')];
  assert.equal(showable(ONE, two, [tagRule('A|B', 'gamma')], { shows: showing([AB, 'repeat_region']) }),
    false, 'a merge into a new row');
  assert.equal(showable(ONE, two, [tagRule('A', 'beta'), tagRule('B', 'alpha')], { shows: all }), true,
    'a swap of two captions moves no key');
  assert.deepEqual(rowKeysOf(ONE, alpha, { prepared: false }), [null], 'a match not known yet');
  assert.equal(legendRowsShowable([null], rowKeysOf(ONE, alpha), { displayed: 0, firstRule: () => -1, shows: all }), false);
  assert.deepEqual(rowKeysOf(ONE, [tagRule('A', 'repeat_region')]), [null], 'Python suffixes a caption of a generated row');
});

test('another batch Result changes no row live; its colors may change', () => {
  const BATCH = [...ONE, [['C', 'CDS'], ['D', 'CDS']]];
  const [ABCD, ABCDZ, ABZ] = ['A|B|C|D', 'A|B|C|D|Z', 'A|B|Z'].map(idOf);
  assert.equal(showable(BATCH, [tagRule('A|B|C|D', 'alpha')], [tagRule('A|B|C|D|Z', 'alpha')], { shows: showing([ABCDZ, 'repeat_region']) }),
    false, 'Result 2 draws the reselected row');
  assert.equal(showable(BATCH, [tagRule('A|B|C|D', 'alpha')], [tagRule('A|B|C|D', 'beta')], { shows: showing(['repeat_region']) }),
    true, 'a caption change moves no key');
  assert.equal(showable(BATCH, [tagRule('A|B|C|D', 'alpha')], [tagRule('A|B|C|D', 'alpha', '#00ff00')],
    { shows: showing([ABCD, 'repeat_region']) }), true, 'a recolor');
  assert.equal(showable(BATCH, [tagRule('A|B', 'alpha')], [tagRule('A|B|Z', 'alpha')], { shows: showing([ABZ, 'repeat_region']) }), true,
    'a row only the displayed Result draws');
});

test('a rule row is keyed by its rule\'s selector, whichever caption or color it has', () => {
  assert.deepEqual(rowKeysOf(ONE, shared).map((keys) => [...keys.values()]),
    [[idOf('A'), 'repeat_region', idOf('B')]]);
  assert.deepEqual(rowKeysOf(ONE, [tagRule('A', 'alpha'), tagRule('B', 'alpha')]).map((keys) => [...keys.values()]),
    [[idOf('A'), 'repeat_region', idOf('B')]], 'one color: still one row per rule before the edits');
  assert.equal(legendRuleOrder(shared, { palette: {}, types: [] })(idOf('A')), 0);
  assert.equal(legendRuleOrder(shared, { palette: {}, types: [] })(idOf('B')), 1);
  assert.equal(legendRuleOrder(shared, { palette: {}, types: [] })('alpha'), -1, 'a caption names no rule row');
});

test('a rule color or caption written alike or apart moves no key of the rows of one caption (OV-1235)', () => {
  const [A, B] = [idOf('A'), idOf('B')];
  const all = showing([A, B, 'repeat_region']);
  assert.equal(showable(ONE, [tagRule('A', 'alpha'), tagRule('B', 'alpha')], shared, { shows: all }), true,
    'B takes a color of its own: no row splits before the edits');
  assert.equal(showable(ONE, shared, [tagRule('A', 'alpha'), tagRule('B', 'alpha')], { shows: all }), true,
    'the two colors of alpha become one: no row merges before the edits');
  const before = [tagRule('A', 'alpha'), tagRule('B', 'beta', '#00ff00')];
  assert.equal(showable(ONE, before, shared, { shows: all, placed: () => false }), true, 'each row keeps its key');
});

test('hiding the only feature of one color of a caption written in several colors changes the source (OV-1236)', () => {
  const sourcesWith = (rules, hidden = []) => {
    const state = batchStateOf(ONE, rules);
    prepareMatches(state, rules);
    const { biological: features } = resultCatalogFeatures(state, 'circular');
    hidden.forEach((id) => setFeatureVisibilityOverride(
      editsOf(state.featureOverrides), features.find((feature) => feature.biological_feature_id === id), 'off'
    ));
    return resultLegendSources(state, 'circular', {
      ...featureDrawnContext(state, { diagramOptions: { selectedFeaturesSet: ['CDS', 'repeat_region'] } }),
      colorRules: rules
    });
  };
  assert.equal(sameLegendSources(sourcesWith(shared), sourcesWith(shared, ['B'])), false, 'the alpha [#00ff00] row is gone');
  const oneColor = [tagRule('A', 'alpha'), tagRule('B', 'alpha')];
  assert.equal(sameLegendSources(sourcesWith(oneColor), sourcesWith(oneColor, ['B'])), true, 'A still draws the alpha row');
});
