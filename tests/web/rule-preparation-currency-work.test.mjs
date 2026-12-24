// S7 (perf 0.14.x, counts not timings): the currency checks of the rule
// preparation (`snapshot`, `isCurrent`; a rule commit runs about ten) read the
// drawing inputs as JSON computed from the reactive drawing, so the N-sized
// feature color overrides are stringified once per change, not once per check;
// and every kind of write to an input makes an earlier snapshot stale.
import assert from 'node:assert/strict';
import { test } from 'node:test';
import { withModeDrawings } from './helpers/drawing-state.mjs';
import { loadPageVue } from './helpers/vue-runtime.mjs';

const Vue = loadPageVue();
globalThis.window = { Vue };
const { ref, reactive, toRaw } = Vue;
const { createRulePreparation } = await import('../../gbdraw/web/js/app/rule-matching.js');
const { catalogRulesOver } = await import('./helpers/python-evaluator.mjs');

const COUNT = 500;
const drawing = () => ({
  manualSpecificRules: reactive([{ feat: 'CDS', qual: 'product', val: 'p0', color: '#111111', cap: 'CDS' }]),
  legendEntries: ref([{ caption: 'CDS', color: '#111111', featureIds: ['f0'] }]),
  legendColorOverrides: reactive({ CDS: '#111111' }),
  legendStrokeOverrides: reactive({ CDS: { strokeColor: '#000000', strokeWidth: 1 } }),
  featureColorOverrides: reactive(Object.fromEntries(Array.from({ length: COUNT }, (_, index) => (
    [`f${index}`, { color: '#111111', caption: 'CDS' }]
  )))),
  featureOverrides: reactive({
    row: { recordKey: 'r', biologicalFeatureId: 'f0', featureVisibility: 'shown', labelText: 'a' }
  })
});
const setup = () => {
  const drawings = { circular: drawing(), linear: drawing() };
  const state = withModeDrawings({
    mode: ref('circular'), extractedFeatures: ref([]), biologicalFeatures: ref([]), svgResultIdentity: ref('one'),
    linearSeqs: [], results: ref([]), selectedResultIndex: ref(0)
  }, drawings);
  return { drawings, state, preparation: createRulePreparation({ committedRequest: () => null, state, evaluate: async () => ({ records: [] }) }) };
};

// JSON.stringify calls whose argument is the given reactive object.
const stringifications = (target, run) => {
  const raw = toRaw(target);
  const stringify = JSON.stringify;
  let count = 0;
  JSON.stringify = (value, ...rest) => {
    if (value && typeof value === 'object' && toRaw(value) === raw) count += 1;
    return stringify(value, ...rest);
  };
  try { run(); } finally { JSON.stringify = stringify; }
  return count;
};

test('the currency checks of one commit stringify the feature color overrides once per change', () => {
  const { drawings, preparation } = setup();
  const overrides = drawings.circular.featureColorOverrides;
  // A commit: its snapshots and checks before the write, then the check that reads the write.
  const before = stringifications(overrides, () => {
    const inputs = preparation.snapshot();
    const candidate = preparation.snapshot();
    for (let check = 0; check < 8; check += 1) assert.equal(preparation.isCurrent(candidate), true);
    assert.equal(preparation.isCurrent(inputs), true);
  });
  assert.equal(before, 1);
  const inputs = preparation.snapshot();
  const after = stringifications(overrides, () => {
    overrides.f1 = { color: '#222222', caption: 'CDS' };
    assert.equal(preparation.isCurrent(inputs), false);
    const next = preparation.snapshot();
    for (let check = 0; check < 8; check += 1) assert.equal(preparation.isCurrent(next), true);
  });
  assert.equal(after, 1);
});

// Each kind of write to a drawing input the matches depend on (the writers
// reach these values through the reactive drawing only).
const WRITES = {
  'rule added': (d) => { d.manualSpecificRules.push({ feat: 'CDS', qual: 'product', val: 'p1', color: '#222222', cap: 'B' }); },
  'rule table replaced in place': (d) => { d.manualSpecificRules.splice(0, 1, { ...d.manualSpecificRules[0], val: 'p9' }); },
  'rule field edited': (d) => { d.manualSpecificRules[0].color = '#333333'; },
  'Legend replaced': (d) => { d.legendEntries.value = [{ caption: 'B', color: '#111111', featureIds: [] }]; },
  'Legend row edited': (d) => { d.legendEntries.value[0].caption = 'B'; },
  'Legend row member added': (d) => { d.legendEntries.value[0].featureIds.push('f9'); },
  'Legend color set': (d) => { d.legendColorOverrides.CDS = '#444444'; },
  'Legend color removed': (d) => { delete d.legendColorOverrides.CDS; },
  'Legend stroke edited': (d) => { d.legendStrokeOverrides.CDS.strokeWidth = 2; },
  'feature color added': (d) => { d.featureColorOverrides.new = { color: '#555555', caption: 'CDS' }; },
  'feature color edited': (d) => { d.featureColorOverrides.f3.color = '#555555'; },
  'feature color removed': (d) => { delete d.featureColorOverrides.f4; },
  'feature hidden': (d) => { d.featureOverrides.row.featureVisibility = 'hidden'; },
  'feature edit added': (d) => {
    d.featureOverrides.other = { recordKey: 'r', biologicalFeatureId: 'f1', featureVisibility: 'hidden' };
  },
  'feature edit removed': (d) => { delete d.featureOverrides.row; }
};

for (const [name, write] of Object.entries(WRITES)) {
  test(`an earlier snapshot is stale after a write: ${name}`, () => {
    const { drawings, preparation } = setup();
    const before = preparation.snapshot();
    assert.equal(preparation.isCurrent(before), true);
    write(drawings.circular);
    assert.equal(preparation.isCurrent(before), false);
    assert.equal(preparation.isCurrent(preparation.snapshot()), true);
    // The other mode's drawing is not an input of the shown one.
    const shown = preparation.snapshot();
    write(drawings.linear);
    assert.equal(preparation.isCurrent(shown), true);
  });
}

// OV-2159 (R16-4, D-15-126): a drawing's Specific rules match on its own
// inputs. Another drawing's input type, record rows, and cards are not inputs
// of the shown one, so a failed import's Retry stays while they change.
test('another drawing\'s input type, record rows, and cards keep the shown drawing\'s snapshot current', () => {
  const { drawings, preparation } = setup();
  const shown = preparation.snapshot();
  drawings.linear.inputType.value = 'gff';
  drawings.linear.linearSeqs.push({ gb: null, gff: null, fasta: null });
  drawings.linear.files.d_color = { name: 'colors.tsv' };
  assert.equal(preparation.isCurrent(shown), true);
  drawings.circular.files.d_color = { name: 'colors.tsv' };
  assert.equal(preparation.isCurrent(shown), false);
});

test('a mode switch reads the inputs of the drawing it shows', () => {
  const { drawings, state, preparation } = setup();
  drawings.linear.featureColorOverrides.f2 = { color: '#666666', caption: 'CDS' };
  const before = preparation.snapshot();
  state.mode.value = 'linear';
  assert.equal(preparation.isCurrent(before), false);
  assert.equal(preparation.snapshot().featureColors, JSON.stringify(drawings.linear.featureColorOverrides));
});

test('an edit outside the inputs keeps a snapshot current', () => {
  const { drawings, preparation } = setup();
  const before = preparation.snapshot();
  drawings.circular.featureOverrides.row.labelText = 'b';
  assert.equal(preparation.isCurrent(before), true);
});

// A render prepares the rule matches of the features of the catalog it admits
// before its commit (app/run-analysis.js `legendRowMatchesPort`): they are the
// objects the commit's Legend row stroke reads (each Result's rendered
// features) and, once committed, the page's features, so the page's next
// preparation finds them prepared and asks Python nothing. The committed
// request and the request the render commits are two objects: until the
// commit installs the render's, the admitted rows read its results, never
// the previous request's (`admitRuleRows`).
const { FEATURE_CATALOG_SCHEMA, admitFeatureCatalog } = await import('../../gbdraw/web/js/services/feature-catalog.js');
const { ruleTargets } = await import('../../gbdraw/web/js/app/rule-matching.js');
const { admitRuleRows, ruleMatcher } = await import('../../gbdraw/web/js/services/rule-matchers.js');
// The feature state of a one-Result catalog a render admits (two drawn features of three).
const admittedFeatureState = () => {
  const ids = ['f1', 'f2'];
  const catalog = {
    schema: FEATURE_CATALOG_SCHEMA,
    items: [{
      resultIndex: 0, resultName: 'diagram.svg', recordKeys: ['r'],
      features: ids.map((id) => ({ svgId: id, recordKey: 'r', biologicalFeatureId: id, fillColor: '#111111',
        drawnSelector: { hash: id, location: '0..3', recordLocation: 'r:0..3:+' } })),
      biologicalFeatures: [...ids, 'f3'].map((id, index) => ({
        recordKey: 'r', biologicalFeatureId: id, stableFeatureId: `s-${id}`, record_id: 'r', type: 'CDS',
        start: index * 10, end: index * 10 + 3, strand: 1,
        anchorProfile: { precision: 'exact', operator: 'single', partOrder: 'biological', strand: '+' }
      })),
      orthogroups: [], annotations: [], comparisonMatches: []
    }]
  };
  return admitFeatureCatalog(catalog, [{ name: 'diagram.svg', content: '<svg/>' }], { adopt: true, mode: 'circular' }).featureState;
};
test('the matches a render prepares on its admitted catalog are the matches the page reads after the commit', async () => {
  const featureState = admittedFeatureState();
  const { state } = setup();
  /** @type {string[]} The request of each evaluation. */
  const evaluated = [];
  const previous = { renderRequest: {}, resources: {} };
  const request = { renderRequest: {}, resources: {} };
  let committed = previous;
  const preparation = createRulePreparation({
    committedRequest: () => committed,
    state,
    evaluate: async (payload) => {
      evaluated.push(payload.canonicalRequest === request.renderRequest ? 'render' : 'other');
      return catalogRulesOver(() => targets)(payload);
    }
  });
  const rules = [{ feat: 'CDS', qual: 'product', val: 'p0', color: '#111111', cap: 'CDS' }];
  const targets = ruleTargets(featureState);
  const rendered = [...featureState.renderedFeaturesByResult[0].values()];
  assert.ok(rendered.every((feature) => targets.includes(feature)), 'the commit reads the prepared objects');
  admitRuleRows(request, targets, 'rows-render');
  assert.equal(await preparation.prepare(rules, { targets, request }), true);
  assert.deepEqual(evaluated, ['render']);
  assert.ok(rendered.every((feature) => ruleMatcher(rules).firstIfKnown(feature) !== undefined));
  // The commit makes the admitted features the page's, then installs the request they were rendered from.
  state.extractedFeatures.value = featureState.extractedFeatures;
  state.biologicalFeatures.value = featureState.biologicalFeatures;
  assert.equal(preparation.isPrepared(rules), true, 'between the two, the rows read their own request\'s results');
  assert.equal(preparation.prepare(rules), true);
  committed = request;
  assert.equal(preparation.isPrepared(rules), true);
  assert.equal(preparation.prepare(rules), true, 'the page\'s preparation finds them prepared');
  assert.deepEqual(evaluated, ['render']);
});

// A render whose Worker reuses the catalog it holds (no catalog change: Generate with nothing changed, a plot-title
// edit) admits the rows the page already reads, the same objects, under the request it rendered, a new object: the
// rows are the same, so are their results, and neither the render nor the page asks Python again.
test('a render that reuses the held catalog keeps the rule results of its rows', async () => {
  const featureState = admittedFeatureState();
  const { state } = setup();
  /** @type {string[]} */
  const evaluated = [];
  const first = { renderRequest: {}, resources: {} };
  const next = { renderRequest: {}, resources: {} };
  let committed = first;
  const preparation = createRulePreparation({
    committedRequest: () => committed,
    state,
    evaluate: async (payload) => {
      evaluated.push(payload.canonicalRequest === next.renderRequest ? 'next' : 'first');
      return catalogRulesOver(() => targets)(payload);
    }
  });
  const rules = [{ feat: 'CDS', qual: 'product', val: 'p0', color: '#111111', cap: 'CDS' }];
  const targets = ruleTargets(featureState);
  admitRuleRows(first, targets, 'rows-held');
  assert.equal(await preparation.prepare(rules, { targets, request: first }), true);
  state.extractedFeatures.value = featureState.extractedFeatures;
  state.biologicalFeatures.value = featureState.biologicalFeatures;
  assert.deepEqual(evaluated, ['first']);
  // The next render admits the held catalog's rows under its own request; Python names the same rows.
  admitRuleRows(next, targets, 'rows-held');
  assert.equal(preparation.prepare(rules, { targets, request: next }), true, 'the render finds its rows prepared');
  assert.equal(preparation.isPrepared(rules), true, 'before the commit, the page\'s rows stay prepared');
  committed = next;
  assert.equal(preparation.prepare(rules), true, 'after the commit, the page finds them prepared');
  assert.deepEqual(evaluated, ['first']);
});

// A render whose Worker sends a new catalog over the same rows (a label text edit changes the catalog items, not the
// records Python matches rules over) admits new row objects under a new request. Python names the rows by their
// revision (`ruleRowsRevision`, gbdraw/web_support/catalog_sequences.py `rule_rows_revision`): an equal revision names
// equal rows, so they keep their results and no rule is matched again; another revision names other rows (a crop, a
// record selection), whose rules are matched again. A rule added over equal rows has no result yet, so it is matched.
// Only the rows the last render admitted keep their results by revision: rows of an earlier revision are matched
// again, whatever still holds their objects, so no garbage collection decides the work.
test('renders that name equal rows revisions match the rules of their rows once', async () => {
  const { state } = setup();
  /** @type {string[]} */
  const evaluated = [];
  let targets = ruleTargets(admittedFeatureState());
  const requests = [1, 2, 3, 4, 5].map(() => ({ renderRequest: {}, resources: {} }));
  let committed = requests[0];
  const preparation = createRulePreparation({
    committedRequest: () => committed,
    state,
    evaluate: async (payload) => {
      evaluated.push(`request ${requests.findIndex((request) => request.renderRequest === payload.canonicalRequest)}`);
      return catalogRulesOver(() => targets)(payload);
    }
  });
  const rules = [{ feat: 'CDS', qual: 'product', val: 'p0', color: '#111111', cap: 'CDS' }];
  const renderOver = async (request, rowsRevision, drawn = rules) => {
    const featureState = admittedFeatureState();
    targets = ruleTargets(featureState);
    admitRuleRows(request, targets, rowsRevision);
    assert.equal(await preparation.prepare(drawn, { targets, request }), true);
    state.extractedFeatures.value = featureState.extractedFeatures;
    state.biologicalFeatures.value = featureState.biologicalFeatures;
    committed = request;
    assert.equal(preparation.prepare(drawn), true, 'the page finds its rows prepared');
    return [...featureState.renderedFeaturesByResult[0].values()];
  };
  await renderOver(requests[0], 'rows-a');
  const fresh = await renderOver(requests[1], 'rows-a');
  assert.deepEqual(evaluated, ['request 0'], 'equal rows keep their results');
  assert.ok(fresh.every((feature) => ruleMatcher(rules).firstIfKnown(feature) !== undefined));
  await renderOver(requests[2], 'rows-b');
  assert.deepEqual(evaluated, ['request 0', 'request 2'], 'other rows are matched again');
  const added = [...rules, { feat: 'CDS', qual: 'product', val: 'p1', color: '#222222', cap: 'CDS one' }];
  await renderOver(requests[3], 'rows-b', added);
  // Python matches the added rule over request 3, the render's own: the Worker keeps its resources, while those of
  // request 2, which first admitted these rows, a later render releases (the Worker's cache missed them, OV-4405).
  assert.deepEqual(evaluated, ['request 0', 'request 2', 'request 3'], 'an added rule is matched over equal rows');
  await renderOver(requests[4], 'rows-a');
  assert.deepEqual(evaluated, ['request 0', 'request 2', 'request 3', 'request 4'], 'an earlier revision is matched again');
  // A render that admits equal rows and is not committed (superseded): the page's rows still match over the committed
  // request, whose resources the Worker keeps, not over the request it never committed.
  const superseded = { renderRequest: {}, resources: {} };
  admitRuleRows(superseded, ruleTargets(admittedFeatureState()), 'rows-a');
  const third = [...added, { feat: 'CDS', qual: 'product', val: 'p2', color: '#333333', cap: 'CDS two' }];
  assert.equal(await preparation.prepare(third), true);
  assert.deepEqual(evaluated.at(-1), 'request 4', 'the page matches over its committed request');
});
