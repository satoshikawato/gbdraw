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
// `record`: a Python expression of another record, and `options` of the request's options, over the names the
// snippet imports.
const rendered = async (record = '_record()', options = 'None') => JSON.parse(await evaluatePython(`
import json, tempfile
from pathlib import Path
import pandas as pd
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from tests.test_web_catalog_rules import _feature, _record
from tests.test_web_catalog_sequences import _rendered
from gbdraw.api import LinearDiagramOptions
from gbdraw.web_support.feature_catalog import FEATURE_CATALOG_SCHEMA
request, paths, output, item = _rendered(Path(tempfile.mkdtemp()), ${record}, options=${options}).__enter__()
result = json.dumps({'request': request, 'paths': paths, 'output': output,
                     'catalog': {'schema': FEATURE_CATALOG_SCHEMA, 'items': [item]}})
`));

// The diagram Worker's `evaluateCatalogRules` over the rendered request: the Worker stages the request's resources,
// here already written to `paths`.
// Without a request (a Result without one) it stages nothing and sends the Result's stored rows, if any.
const workerOver = ({ paths, output }, calls = []) => async (payload) => {
  const { canonicalRequest, rules, kind, labels } = payload;
  calls.push(payload);
  return JSON.parse(await evaluatePython(`
import json
from gbdraw.web_support.catalog_sequences import evaluate_catalog_rules_json
result = evaluate_catalog_rules_json(*payload)
`, [JSON.stringify(canonicalRequest), canonicalRequest === null ? '{}' : JSON.stringify(paths), output,
    JSON.stringify(rules), kind, kind === 'label' ? JSON.stringify(labels) : 'null',
    JSON.stringify(/** @type {{ storedRows?: unknown }} */ (payload).storedRows ?? null)]));
};
// The diagram Worker's `synthesizeColorRules` over the rendered request, or over the Result's stored rows.
const synthesisOver = ({ paths, output }) => async (payload) => JSON.parse(await evaluatePython(`
import json
from gbdraw.web_support.catalog_sequences import synthesize_catalog_color_rules_json
result = synthesize_catalog_color_rules_json(*payload)
`, [JSON.stringify(payload.canonicalRequest), payload.canonicalRequest === null ? '{}' : JSON.stringify(paths), output,
  JSON.stringify(payload.edit), JSON.stringify(payload.storedRows ?? null)]));

// `withRequest` false: a Result without its request (a Result-only Session), whose catalog rows are its stored rows.
const setup = async ({ withRequest = true, calls = [], record = undefined, options = undefined } = {}) => {
  const render = await rendered(record, options);
  const [item] = render.catalog.items;
  const admission = admitFeatureCatalog(render.catalog, [{ name: item.resultName, content: '<svg />' }], { mode: 'linear' });
  const { extractedFeatures, biologicalFeatures } = admission.featureState;
  const state = {
    extractedFeatures: { value: extractedFeatures }, biologicalFeatures: { value: biologicalFeatures },
    files: { t_color: null }, circularSources: [], manualSpecificRules: [], visibilityRules: [],
    svgResultIdentity: { value: 'one' }, mode: { value: 'linear' }, results: { value: [] }, selectedResultIndex: { value: 0 },
    featureOverrides: {}, legendEntries: { value: [] }, legendColorOverrides: {}, legendStrokeOverrides: {}, featureColorOverrides: {}
  };
  const committed = { renderRequest: render.request, resources: {} };
  const preparation = createRulePreparation({
    state: withDrawings(state), evaluate: workerOver(render, calls), committedRequest: () => (withRequest ? committed : null),
    synthesize: synthesisOver(render),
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

// The Label TSV import matches its rows over the committed request's rows too, by identity, with the text each label
// shows: a label rule on a qualifier without a value decides the label as Generate decides it (OV-4126).
test('a label rule is matched over the committed request\'s row of each label, by identity', async () => {
  const { preparation, extractedFeatures, cds } = await setup();
  const first = cds(extractedFeatures, 'first protein');
  const second = cds(extractedFeatures, 'second protein');
  const rows = [
    { recordId: '*', featureType: 'CDS', qualifier: 'pseudo', valueRegex: '.*', labelText: 'pseudo', line: 1 },
    { recordId: '*', featureType: 'CDS', qualifier: 'label', valueRegex: '^abc$', labelText: 'shown', line: 2 }
  ];
  const targets = [
    { feature: first, sourceText: 'abc' }, { feature: second, sourceText: 'def' },
    { feature: null, sourceText: 'no feature' }
  ];
  assert.deepEqual(await preparation.labelWinners(rows, targets), [1, 0, -1]);
});

// OV-4561: a label whose product holds U+000B shows it as a space. The CLI and Generate rename it by a Label TSV `label`
// row written as drawn (`^foo bar$`) or with the character (`^foo\\vbar$`, or the character itself); the Web import
// sends the text the label shows, and Python matches the label the request's qualifier priority names when that text
// is it as drawn, so each picks the label there too, also for a label named from another qualifier (a qualifier
// priority that puts `gene` first).
test('a Label TSV label row spelled with a character XML forbids picks the label as the CLI does (OV-4561)', async () => {
  const { preparation, extractedFeatures } = await setup({
    record: "SeqRecord(Seq('ATGAAATAAGGGATGCCCTAA'), id='vt-record', features=["
      + "_feature('CDS', 0, 9, product=['foo\\x0bbar']), _feature('CDS', 12, 21, gene=['foo\\x0bbaz'], product=['other'])])",
    options: "LinearDiagramOptions(qualifier_priority_table=pd.DataFrame({'feature_type': ['CDS'], 'priorities': ['gene,product']}))"
  });
  const [first, second] = extractedFeatures.filter((feature) => feature.type === 'CDS');
  const targets = [{ feature: first, sourceText: 'foo bar' }, { feature: second, sourceText: 'foo baz' }];
  /** @param {string} valueRegex */
  const row = (valueRegex) => ({ recordId: '*', featureType: 'CDS', qualifier: 'label', valueRegex, labelText: 'renamed', line: 1 });
  const cases = { '^foo\\vbar$': [0, -1], '^foo\u000bbar$': [0, -1], '^foo bar$': [0, -1], '^foo\\vbaz$': [-1, 0], '^foo baz$': [-1, 0] };
  /** @type {Record<string, number[] | null>} */
  const winners = {};
  for (const valueRegex of Object.keys(cases)) winners[valueRegex] = await preparation.labelWinners([row(valueRegex)], targets);
  assert.deepEqual(winners, cases);
});

// A group color edit names its features by identity: Python writes the rules over the committed request's rows,
// drawn or not, so a condition that would color another row is refused there.
test('a group color edit is written over the committed request\'s rows, by identity', async () => {
  const { preparation, extractedFeatures, cds } = await setup();
  const first = cds(extractedFeatures, 'first protein');
  const answer = await preparation.synthesizeGroup({
    scope: 'group', features: [first], labels: [['abc']], color: '#ff0000', caption: 'first', joins: null,
    drawn: extractedFeatures
  }, []);
  assert.deepEqual(answer.table, [{ feat: 'CDS', qual: 'product', val: '^first protein$', color: '#ff0000', cap: 'first' }]);
});

// F4 (D-99): a Result without its request (a Result-only Session) has no request to match over, but its catalog holds
// the rows it was drawn with. The page sends them as stored; Python reads them as dev's page did and matches every rule
// kind over them with the one matcher, so a rule or an edit the user makes applies as it did before E6.
test('a Result without its request matches color and visibility rules over its stored rows', async () => {
  const calls = [];
  const { state, preparation, extractedFeatures, biologicalFeatures, cds } = await setup({ withRequest: false, calls });
  const second = { feat: 'CDS', qual: 'product', val: '^second protein$' };
  assert.equal(await preparation.prepare([second]), true);
  for (const rows of [extractedFeatures, biologicalFeatures]) {
    assert.equal(ruleMatchesFeature(cds(rows, 'second protein'), second), true);
    assert.equal(ruleMatchesFeature(cds(rows, 'first protein'), second), false);
  }
  const hide = { recordId: '*', featureType: 'CDS', qualifier: 'product', value: '^first protein$', action: 'hide' };
  state.visibilityRules.push(hide);
  assert.equal(await preparation.prepareDrawn(), true);
  assert.equal(visibilityRuleMatchesFeature(cds(extractedFeatures, 'first protein'), hide), true);
  assert.equal(visibilityRuleMatchesFeature(cds(extractedFeatures, 'second protein'), hide), false);
  assert.ok(calls.length > 0 && calls.every((payload) => payload.canonicalRequest === null && payload.storedRows.length > 0));
});

test('a Result without its request picks the Label TSV winners over its stored rows', async () => {
  const { preparation, extractedFeatures, cds } = await setup({ withRequest: false });
  const rows = [
    { recordId: '*', featureType: 'CDS', qualifier: 'product', valueRegex: '^second protein$', labelText: 'second', line: 1 },
    { recordId: '*', featureType: 'CDS', qualifier: 'label', valueRegex: '^abc$', labelText: 'shown', line: 2 }
  ];
  const targets = [
    { feature: cds(extractedFeatures, 'first protein'), sourceText: 'abc' },
    { feature: cds(extractedFeatures, 'second protein'), sourceText: 'def' }, { feature: null, sourceText: 'no feature' }
  ];
  assert.deepEqual(await preparation.labelWinners(rows, targets), [1, 0, -1]);
});

// The group color edit and the Legend row it joins are written over the stored rows as over the request's rows, and
// the rule Python writes paints the feature at once.
test('a group color edit of a Result without its request is written over its stored rows and paints its rule', async () => {
  const answers = [];
  for (const withRequest of [true, false]) {
    const { preparation, extractedFeatures, cds } = await setup({ withRequest });
    const first = cds(extractedFeatures, 'first protein');
    const second = cds(extractedFeatures, 'second protein');
    const group = await preparation.synthesizeGroup({
      scope: 'group', features: [first], labels: [['abc']], color: '#ff0000', caption: 'first', joins: null,
      drawn: extractedFeatures
    }, []);
    const [rule] = group.table;
    assert.equal(await preparation.prepare([rule]), true);
    assert.equal(ruleMatchesFeature(first, rule), true);
    assert.equal(ruleMatchesFeature(second, rule), false);
    const joined = await preparation.synthesizeGroup({
      scope: 'row', features: [second], labels: [['def']], color: '#ff0000', caption: 'first', joins: { at: 0, rows: [] },
      drawn: extractedFeatures
    }, [rule]);
    answers.push({ group, joined });
  }
  assert.deepEqual(answers[1], answers[0]);
  assert.deepEqual(answers[0].group.table, [{ feat: 'CDS', qual: 'product', val: '^first protein$', color: '#ff0000', cap: 'first' }]);
});

// With neither a request nor stored rows there is nothing to match over: the rules are still checked, and settled as
// unknown; a color edit and the Label TSV winners are declined.
test('without a request or stored rows, the rules are declined and an edit has no rows', async () => {
  const { state, preparation, extractedFeatures, cds } = await setup({ withRequest: false });
  const first = cds(extractedFeatures, 'first protein');
  state.extractedFeatures.value = [];
  state.biologicalFeatures.value = [];
  assert.equal(await preparation.prepare([{ feat: 'CDS', qual: 'product', val: '^first protein$' }]), true);
  assert.equal(await preparation.labelWinners([], [{ feature: first, sourceText: 'abc' }]), null);
  await assert.rejects(preparation.synthesizeGroup({
    scope: 'group', features: [first], labels: [['abc']], color: '#ff0000', caption: 'first', joins: null, drawn: []
  }, []), (error) => error.code === 'HELPER_PROTOCOL');
});
