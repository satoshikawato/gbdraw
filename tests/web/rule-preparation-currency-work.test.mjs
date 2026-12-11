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
// preparation finds them prepared and asks Python nothing.
test('the matches a render prepares on its admitted catalog are the matches the page reads after the commit', async () => {
  const { FEATURE_CATALOG_SCHEMA, admitFeatureCatalog } = await import('../../gbdraw/web/js/services/feature-catalog.js');
  const { ruleTargets } = await import('../../gbdraw/web/js/app/rule-matching.js');
  const { ruleMatcher } = await import('../../gbdraw/web/js/services/rule-matchers.js');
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
  const { featureState } = admitFeatureCatalog(catalog, [{ name: 'diagram.svg', content: '<svg/>' }], { adopt: true, mode: 'circular' });
  const { state } = setup();
  let evaluations = 0;
  const request = { renderRequest: {}, resources: {} };
  const preparation = createRulePreparation({
    committedRequest: () => request,
    state,
    evaluate: async (payload) => {
      evaluations += 1;
      return catalogRulesOver(() => targets)(payload);
    }
  });
  const rules = [{ feat: 'CDS', qual: 'product', val: 'p0', color: '#111111', cap: 'CDS' }];
  const targets = ruleTargets(featureState);
  const rendered = [...featureState.renderedFeaturesByResult[0].values()];
  assert.ok(rendered.every((feature) => targets.includes(feature)), 'the commit reads the prepared objects');
  assert.equal(await preparation.prepare(rules, { targets, request }), true);
  assert.equal(evaluations, 1);
  assert.ok(rendered.every((feature) => ruleMatcher(rules).firstIfKnown(feature) !== undefined));
  // The commit makes the admitted features the page's.
  state.extractedFeatures.value = featureState.extractedFeatures;
  state.biologicalFeatures.value = featureState.biologicalFeatures;
  assert.equal(preparation.isPrepared(rules), true);
  assert.equal(preparation.prepare(rules), true, 'the page\'s preparation finds them prepared');
  assert.equal(evaluations, 1);
});
