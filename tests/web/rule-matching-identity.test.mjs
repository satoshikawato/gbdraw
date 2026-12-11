// OV-4126: the page matches color and visibility rules over the rows of the committed request, as Generate does, not
// over the catalog rows it holds. A qualifier without a value (`/pseudo`) is not in a catalog row (the catalog drops
// empty values), but Generate's matcher reads it from the record: a rule on it colors the feature live too.
import assert from 'node:assert/strict';
import { test } from 'node:test';
import { createRulePreparation } from '../../gbdraw/web/js/app/rule-matching.js';
import { admitFeatureCatalog } from '../../gbdraw/web/js/services/feature-catalog.js';
import { ruleMatchesFeature, visibilityRuleMatchesFeature } from '../../gbdraw/web/js/services/rule-matchers.js';
import { withDrawings } from './helpers/drawing-state.mjs';
import { evaluatePython } from './helpers/python-evaluator.mjs';

// A Linear request of one record whose second CDS is `/pseudo`, rendered as the Web renders it: the request, its
// staged resources, the output folder and the feature catalog the page admits (tests/test_web_catalog_rules.py).
const rendered = async () => JSON.parse(await evaluatePython(`
import json, tempfile
from pathlib import Path
from tests.test_web_catalog_rules import _record
from tests.test_web_catalog_sequences import _rendered
from gbdraw.web_support.feature_catalog import FEATURE_CATALOG_SCHEMA
request, paths, output, item = _rendered(Path(tempfile.mkdtemp()), _record()).__enter__()
result = json.dumps({'request': request, 'paths': paths, 'output': output,
                     'catalog': {'schema': FEATURE_CATALOG_SCHEMA, 'items': [item]}})
`));

// The diagram Worker's `evaluateCatalogRules` over the rendered request: the Worker stages the request's resources,
// here already written to `paths`.
const workerOver = ({ paths, output }) => async ({ canonicalRequest, rules, kind }) => JSON.parse(await evaluatePython(`
import json
from gbdraw.web_support.catalog_sequences import evaluate_catalog_rules_json
result = evaluate_catalog_rules_json(*payload)
`, [JSON.stringify(canonicalRequest), JSON.stringify(paths), output, JSON.stringify(rules), kind]));

const setup = async () => {
  const render = await rendered();
  const [item] = render.catalog.items;
  const admission = admitFeatureCatalog(render.catalog, [{ name: item.resultName, content: '<svg />' }], { mode: 'linear' });
  const { extractedFeatures, biologicalFeatures } = admission.featureState;
  const state = {
    extractedFeatures: { value: extractedFeatures }, biologicalFeatures: { value: biologicalFeatures },
    files: { t_color: null }, circularSources: [], manualSpecificRules: [], visibilityRules: [],
    svgResultIdentity: { value: 'one' }, mode: { value: 'linear' }, results: { value: [] }, selectedResultIndex: { value: 0 }
  };
  const committed = { renderRequest: render.request, resources: {} };
  const preparation = createRulePreparation({
    state: withDrawings(state), evaluate: workerOver(render), committedRequest: () => committed,
    visibilityRules: () => state.visibilityRules
  });
  const product = (feature) => feature.qualifiers?.product?.[0];
  const cds = (rows, name) => rows.find((feature) => feature.type === 'CDS' && product(feature) === name);
  return { state, preparation, extractedFeatures, biologicalFeatures, cds };
};

test('a color rule on a qualifier without a value colors the feature live as Generate colors it (OV-4126)', async () => {
  const { preparation, extractedFeatures, biologicalFeatures, cds } = await setup();
  const pseudo = { feat: 'CDS', qual: 'pseudo', val: '.*' };
  assert.equal(await preparation.prepare([pseudo]), true);
  for (const rows of [extractedFeatures, biologicalFeatures]) {
    assert.equal(ruleMatchesFeature(cds(rows, 'second protein'), pseudo), true);
    assert.equal(ruleMatchesFeature(cds(rows, 'first protein'), pseudo), false);
  }
});

test('a visibility rule on a qualifier without a value hides the feature live as Generate hides it (OV-4126)', async () => {
  const { state, preparation, extractedFeatures, cds } = await setup();
  const hide = { recordId: '*', featureType: 'CDS', qualifier: 'pseudo', value: '.*', action: 'hide' };
  state.visibilityRules.push(hide);
  assert.equal(await preparation.prepareDrawn(), true);
  assert.equal(visibilityRuleMatchesFeature(cds(extractedFeatures, 'second protein'), hide), true);
  assert.equal(visibilityRuleMatchesFeature(cds(extractedFeatures, 'first protein'), hide), false);
});

// A drawn-coordinate rule (location) over a feature the Result does not draw: Python reads the row's location from
// the committed request's record as Generate does, so the page knows the match; it no longer declines it.
test('a location rule over an undrawn feature is answered from the committed request', async () => {
  const { preparation, biologicalFeatures, extractedFeatures } = await setup();
  const gene = biologicalFeatures.find((feature) => feature.type === 'gene');
  assert.equal(extractedFeatures.some((feature) => feature.type === 'gene'), false, 'the gene is not drawn');
  const here = { feat: 'gene', qual: 'location', val: '^12\\.\\.21$' };
  const elsewhere = { feat: 'gene', qual: 'location', val: '^0\\.\\.9$' };
  assert.equal(await preparation.prepare([here, elsewhere]), true);
  assert.equal(ruleMatchesFeature(gene, here), true);
  assert.equal(ruleMatchesFeature(gene, elsewhere), false);
});
