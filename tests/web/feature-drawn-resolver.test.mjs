import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { test } from 'node:test';
import {
  featureDrawnContext,
  requestFeatureVisibilityRules,
  resolveFeatureDrawn,
  setFeatureVisibilityOverride
} from '../../gbdraw/web/js/services/feature-visibility.js';
import { createRulePreparation } from '../../gbdraw/web/js/app/rule-matching.js';
import { catalogRulesOver, ownCommittedRequest } from './helpers/python-evaluator.mjs';
import { withDrawings } from './helpers/drawing-state.mjs';
import { FEATURE_EDITS_SLICE } from '../../gbdraw/web/js/services/drawing/feature-edits.js';
// A feature-edits slice over a draft map, so a writer writes the map.
const editsOf = (featureOverrides, featurePlacementOverrides) => FEATURE_EDITS_SLICE.create({ featureOverrides, featurePlacementOverrides }).handle;

// R4: tests/test_web_rule_matching.py runs the same cases through
// gbdraw/features/visibility.py::should_render_feature, which Generate uses.
const DRAWN = JSON.parse(readFileSync(new URL('../fixtures/feature_drawn_cases.json', import.meta.url), 'utf8'));

// A rendered feature of the catalog, as the Web holds it (admission stamps
// the Result's mode as `scope`, which the identity key of an edit names).
const catalogFeature = (name, index) => {
  const spec = DRAWN.features[name];
  return {
    scope: 'circular',
    svg_id: spec.drawnSelector.hash,
    type: spec.type,
    record_id: spec.recordId,
    record_key: spec.recordId,
    biological_feature_id: `${name}-${index}`,
    qualifiers: spec.qualifiers,
    drawnSelector: spec.drawnSelector
  };
};

// The rows a preparation matches are the catalog and biological features of its state.
let rows = () => [];
const evaluatePythonRules = (payload) => catalogRulesOver(rows)(payload);
const preparationFor = (state, evaluate = evaluatePythonRules) => (rows = () => [...state.extractedFeatures.value, ...state.biologicalFeatures.value], createRulePreparation({
  committedRequest: ownCommittedRequest(),
  state: withDrawings(state),
  evaluate,
  visibilityRules: () => requestFeatureVisibilityRules(state.featureVisibilityManualRules)
}));

test('resolveFeatureDrawn answers every shared case as should_render_feature does', async () => {
  const features = DRAWN.cases.map((vector, index) => catalogFeature(vector.feature, index));
  // One preparation evaluates every case's rules; a match is a fact of one
  // feature and one rule, so each case reads only its own rules.
  const state = {
    extractedFeatures: { value: features },
    biologicalFeatures: { value: [] }, svgResultIdentity: { value: null }, mode: { value: 'circular' }, results: { value: [] }, selectedResultIndex: { value: 0 },
    featureOverrides: {},
    featureVisibilityManualRules: DRAWN.cases.flatMap((vector) => vector.visibilityRules || []),
    manualSpecificRules: DRAWN.cases.flatMap((vector) => vector.colorRules || [])
  };
  assert.equal(await preparationFor(state).prepareDrawn(), true);
  DRAWN.cases.forEach((vector, index) => {
    const featureOverrides = {};
    if (vector.override) setFeatureVisibilityOverride(editsOf(featureOverrides), features[index], vector.override);
    const context = featureDrawnContext({
      featureOverrides,
      featureVisibilityManualRules: vector.visibilityRules || [],
      manualSpecificRules: vector.colorRules || []
    }, { diagramOptions: { selectedFeaturesSet: vector.selectedFeatures } });
    assert.equal(resolveFeatureDrawn(features[index], context), vector.drawn, vector.name);
  });
});

const offRule = (qualifier, value) => ({ recordId: '*', featureType: '*', qualifier, value, action: 'off' });
const contextFor = (state) => featureDrawnContext(state, { diagramOptions: { selectedFeaturesSet: ['CDS'] } });

test('resolveFeatureDrawn is unknown until Python has matched the rule it reaches', async () => {
  const feature = catalogFeature('cds_fl1', 0);
  const state = {
    extractedFeatures: { value: [feature] },
    biologicalFeatures: { value: [] }, svgResultIdentity: { value: null }, mode: { value: 'circular' }, results: { value: [] }, selectedResultIndex: { value: 0 },
    featureOverrides: {},
    featureVisibilityManualRules: [offRule('locus_tag', '^fl1$')],
    manualSpecificRules: []
  };
  assert.equal(resolveFeatureDrawn(feature, contextFor(state)), null);
  // An override decides before any rule, so it needs no match.
  setFeatureVisibilityOverride(editsOf(state.featureOverrides), feature, 'on');
  assert.equal(resolveFeatureDrawn(feature, contextFor(state)), true);
  setFeatureVisibilityOverride(editsOf(state.featureOverrides), feature, 'default');
  let calls = 0;
  const preparation = preparationFor(state, async (payload) => { calls += 1; return evaluatePythonRules(payload); });
  assert.equal(await preparation.prepareDrawn(), true);
  assert.equal(resolveFeatureDrawn(feature, contextFor(state)), false);
  assert.equal(preparation.prepareDrawn(), true, 'prepared matches are reused synchronously');
  assert.equal(calls, 1);
  // A rule Generate rejects leaves its matches unknown, and the preparation
  // resolves to Generate's error, which names the table row (OV-19).
  assert.equal(preparation.visibilityTableRejected(), false, 'an accepted table');
  state.featureVisibilityManualRules.push(offRule('product', '('));
  assert.equal(preparation.visibilityTableRejected(), false, 'a table no evaluation read: it evaluates nothing');
  const drawn = preparation.prepareDrawn();
  // While the evaluation runs, the verdict is its promise; once it settles, a value read at once.
  const verdict = preparation.visibilityTableRejected();
  assert.ok(verdict instanceof Promise);
  const rejected = await drawn;
  assert.match(String(rejected.error?.message), /Invalid regex in feature visibility table at row 2:/);
  assert.equal(await verdict, true);
  assert.equal(preparation.visibilityTableRejected(), true, 'the verdict on the table the drawing holds');
  assert.equal(calls, 2, 'reading the verdict evaluates nothing');
  state.featureVisibilityManualRules.reverse();
  assert.equal(preparation.visibilityTableRejected(), false, 'another table: no evaluation read it');
  assert.equal(resolveFeatureDrawn(feature, contextFor(state)), null);
});

// A drawn-coordinate rule over a feature the Result does not draw is answered from the committed request
// (tests/web/rule-matching-identity.test.mjs); the page no longer declines it.

// OV-4621: with no feature to match, the rule editor still asks Python to read
// the table (as Generate does), once per table, so a pattern Generate refuses
// shows when it is typed, with Generate's row.
test('a visibility table Generate refuses is refused with no feature loaded, and an accepted one is read once', async () => {
  const state = {
    extractedFeatures: { value: [] },
    biologicalFeatures: { value: [] }, svgResultIdentity: { value: null }, mode: { value: 'circular' }, results: { value: [] }, selectedResultIndex: { value: 0 },
    featureOverrides: {},
    featureVisibilityManualRules: [offRule('product', 'dnaA'), offRule('product', '(?<g>x)')],
    manualSpecificRules: []
  };
  let calls = 0;
  const preparation = preparationFor(state, async (payload) => { calls += 1; return evaluatePythonRules(payload); });
  const rejected = await preparation.prepareDrawn();
  assert.match(String(rejected.error?.message), /Invalid regex in feature visibility table at row 2:/);
  assert.equal(preparation.visibilityTableRejected(), true);
  state.featureVisibilityManualRules.splice(1, 1, offRule('product', '(?P<g>x)'));
  assert.equal(await preparation.prepareDrawn(), true, 'a pattern only Python reads is taken');
  assert.equal(preparation.prepareDrawn(), true, 'the accepted table is not read again');
  assert.equal(calls, 2);
});
