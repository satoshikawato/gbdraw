// The Legend row edits Python draws equal what the Web's executor makes of
// Python's un-edited Legend (vector:tests/fixtures/legend_row_edit_vectors.json,
// tools/twins.json). Each case runs Generate admission (`applyLegendOperations`
// and `nameLegendRows`) over `unedited` with the case's operations: the feature
// Legend rows it leaves equal `expected` (Python's `edited` without geometry),
// and a second pass over Python's `edited` changes nothing.
// tools/generate_legend_row_edit_vectors.py writes the cases;
// tests/test_legend_row_edit_vectors.py redraws them with Python.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import test from 'node:test';

import { installFakeSvgDom } from './fake-svg-dom.mjs';
import { normalizeGenerationResponse } from '../../gbdraw/web/js/services/diagram-generation.js';
import { FEATURE_CATALOG_SCHEMA, admitFeatureCatalog } from '../../gbdraw/web/js/services/feature-catalog.js';
import { getAllFeatureLegendGroups } from '../../gbdraw/web/js/services/legend-svg.js';
import { legendEditConfigLeaves } from '../../gbdraw/web/js/services/legend-draft-rows.js';
import { ruleRowId } from '../../gbdraw/web/js/services/specific-color-rules.js';
import { admitCurrentGeneratedResults, createEmptySvgMutationPlan } from '../../gbdraw/web/js/services/svg-result-ingestion.js';

installFakeSvgDom();

const VECTORS = JSON.parse(readFileSync(new URL('../fixtures/legend_row_edit_vectors.json', import.meta.url), 'utf8'));
// The executor keeps the rows' places until the Web lays the Legend out; Python lays it out again.
const GEOMETRY = new Set(['transform']);

// The fake DOM gives attribute values decoded, as DOMParser does.
const attributesOf = (element) => Object.fromEntries([...element.attributes.entries()]
  .filter(([name]) => !GEOMETRY.has(name)));

const nodeOf = (element) => ({
  tag: element.localName,
  attributes: attributesOf(element),
  text: element.children.length > 0 ? null : element.textContent,
  children: element.children.map(nodeOf)
});

// The feature Legend groups as the vectors hold them: each group and its rows, in document order.
const legendGroupsOf = (svg) => getAllFeatureLegendGroups(svg).map((group) => {
  const direct = group.children.filter((child) => child.localName === 'g' && child.hasAttribute('data-legend-key'));
  const rows = direct.length > 0 ? direct : group.querySelectorAll('g[data-legend-key]');
  return { attributes: attributesOf(group), rows: rows.map(nodeOf) };
});

const catalog = () => ({
  schema: FEATURE_CATALOG_SCHEMA,
  items: [{
    resultIndex: 0,
    resultName: 'diagram.svg',
    recordKeys: [],
    features: [],
    biologicalFeatures: [],
    orthogroups: [],
    annotations: [],
    comparisonMatches: []
  }]
});

// Generate admission of one Result with the case's Legend operations. Returns
// the committed content, the feature Legend groups the executor left, and how
// many times admission serialized the Result (none when nothing changed).
const admit = (content, operations) => {
  const featureCatalog = catalog();
  const response = normalizeGenerationResponse({
    results: [{ name: 'diagram.svg', content }], metadata: {}, featureCatalog, ruleRowsRevision: 'a'.repeat(64)
  });
  const catalogAdmission = admitFeatureCatalog(featureCatalog, response.results, { adopt: true, mode: 'linear' });
  let groups = null;
  const plan = createEmptySvgMutationPlan(1);
  const mutationPlan = {
    ...plan,
    kind: 'MUTATING',
    operationsByResult: [{
      ...plan.operationsByResult[0],
      ...operations,
      // Reads the executor's rows; returning false, it changes nothing itself.
      callerTransforms: [(svg) => { groups = legendGroupsOf(svg); return false; }]
    }]
  };
  const metrics = [];
  globalThis.__GBDRAW_TEST_HOOKS__ = { onStructuralMetric: (metric) => metrics.push(metric) };
  try {
    const [result] = admitCurrentGeneratedResults(response, {
      catalogAdmission,
      mutationPlan,
      sanitizer: { sanitize: (value) => String(value) },
      parser: globalThis.DOMParser
    });
    const serialized = metrics.filter(({ name }) => name === 'svgSerializationCount').reduce((total, { value }) => total + value, 0);
    return { content: result.content, groups, serialized };
  } finally {
    delete globalThis.__GBDRAW_TEST_HOOKS__;
  }
};

test('the vectors cover every edit kind in both modes, with a comparison block in each', () => {
  const ids = VECTORS.cases.map(({ id }) => id);
  for (const kind of ['rename-plain', 'rename-merges', 'rename-numbers', 'delete-one', 'delete-all-but-one',
    'order-reverse', 'order-sort-a-z', 'combined']) {
    assert.ok(ids.includes(`circular-${kind}`) && ids.includes(`linear-${kind}`), kind);
  }
  for (const id of ['circular-delete-merged', 'circular-order-move', 'circular-order-partial', 'circular-missing-key',
    'circular-comparison-ring', 'linear-pairwise-comparison', 'linear-combined-top', 'circular-delete-all',
    'linear-delete-all', 'circular-rule-rows', 'linear-rule-rows', 'linear-missing-key']) {
    assert.ok(ids.includes(id), id);
  }
});

// OV-4212 in the order it was found: the rRNA type row renamed or deleted
// before a rule of its name and color ("rRNA", #71ee7d) exists. The Web sends
// the type's key alone, as a CLI table does; Generate then draws the rule's row
// alone with its caption (D-64), the drawing the joined vectors pin for Python
// and for the executor.
test('OV-4212: a type row edited before a rule of its name and color exists leaves the rule\'s row drawn alone', () => {
  const rule = { feat: 'misc_feature', qual: 'product', val: 'p5', color: '#71ee7d', cap: 'rRNA' };
  const id = ruleRowId(rule);
  const results = {
    renderedFeaturesByResult: [[{ type: 'misc_feature', qualifiers: { product: ['p5'] } }, { type: 'rRNA' }, { type: 'tRNA' }]],
    palette: { CDS: '#54bcf8', rRNA: '#71ee7d', tRNA: '#e8b441', default: '#d3d3d3' }
  };
  const pythonRowKeys = ['CDS', 'tRNA', 'rRNA', 'repeat_region', id];
  const entry = (caption, originalCaption) => ({ caption, originalCaption, color: '#71ee7d', xPos: 0, yPos: 0, featureIds: [] });
  const others = ['CDS', 'tRNA', 'repeat_region'].map((key) => entry(key, key));
  const state = { originalLegendOrder: pythonRowKeys, pythonRowKeys, rules: [rule], results,
    canvasPadding: { top: 0, right: 0, bottom: 0, left: 0 } };
  const leaves = {
    'circular-rename-joined-one-key': legendEditConfigLeaves({ ...state,
      legendEntries: [...others, entry('ribosomal', 'rRNA'), entry('rRNA', id)], deletedLegendEntries: [] }),
    'circular-delete-joined-one-key': legendEditConfigLeaves({ ...state,
      legendEntries: [...others, entry('rRNA', id)], deletedLegendEntries: [entry('rRNA', 'rRNA')] })
  };
  for (const [caseId, sent] of Object.entries(leaves)) {
    const vector = VECTORS.cases.find(({ id: vectorId }) => vectorId === caseId);
    assert.ok(vector, caseId);
    assert.deepEqual({
      row_names: sent['objects.legends.row_names'] ?? [],
      hidden_rows: sent['objects.legends.hidden_rows'] ?? [],
      row_order: sent['objects.legends.row_order'] ?? []
    }, vector.edits, caseId);
    const ruleRows = vector.expected.flatMap(({ rows }) => rows).filter(({ attributes }) => attributes['data-legend-key'] === id);
    assert.deepEqual(ruleRows.map(({ attributes, children }) => [attributes.display ?? null,
      children.find(({ tag }) => tag === 'text')?.text]), [[null, 'rRNA']], `${caseId}: the rule's row is drawn alone`);
  }
});

for (const vector of VECTORS.cases) {
  test(`${vector.id}: the executor over Python's un-edited Legend draws Python's edited rows`, () => {
    const { groups } = admit(vector.unedited, vector.operations);
    assert.deepEqual(groups, vector.expected);
    const none = { legendRenames: [], legendDeletes: [], legendOrder: [] };
    assert.notDeepEqual(admit(vector.unedited, none).groups, vector.expected, 'the edits change the rows');
  });

  test(`${vector.id}: a second pass over Python's edited Legend changes nothing`, () => {
    const { content, groups, serialized } = admit(vector.edited, vector.operations);
    assert.equal(serialized, 0, 'admission keeps the bytes of a Result it leaves as it is');
    assert.equal(content, vector.edited);
    assert.deepEqual(groups, vector.expected);
  });
}

// OV-4651 (D-73): a type key's Legend color and stroke land where its name lands (`apply_legend_row_edits` step 1,
// `landedLegendRowKeys` and `landedLegendEdits`): its own row; else, while the Result has no row of the type's key (a captioned rule draws
// some of its features), the type's "other" row, unless an edit of the same kind names that row. Python draws no
// Legend color or stroke, so the rule is the executor's alone; the names of the same Results are the vectors'.
test('OV-4651: a type key\'s Legend color and stroke land on its "other" row while the Result has no row of the type', () => {
  const caseOf = (id) => VECTORS.cases.find((vector) => vector.id === id);
  const reach = { listedIds: [], namedIds: [], ownStrokes: new Map(), featureRows: () => [] };
  const styled = (key) => ({
    legendFills: [{ caption: key, color: '#123456', allowMissing: true }],
    legendStrokes: [{ caption: key, strokeColor: '#ff0000', strokeWidth: 3, allowMissing: true, reach, deletedKeys: [] }]
  });
  const swatchOf = (groups, key) => {
    const rows = groups.flatMap(({ rows: groupRows }) => groupRows)
      .filter(({ attributes }) => (attributes['data-gbdraw-base-data-legend-key'] ?? attributes['data-legend-key']) === key);
    return rows.map(({ children }) => {
      const { fill, stroke, 'stroke-width': width } = children.find(({ tag }) => tag === 'path').attributes;
      return [fill, stroke, width];
    });
  };
  const split = caseOf('circular-type-name-other-row').unedited;
  const { groups } = admit(split, styled('CDS'));
  assert.deepEqual(swatchOf(groups, 'other proteins'), [['#123456', '#ff0000', '3']], 'the "other" row takes the type\'s color and stroke');
  // The "other" row's own color and stroke win over the type key's.
  const own = styled('other proteins');
  const both = admit(split, {
    legendFills: [...styled('CDS').legendFills, { ...own.legendFills[0], color: '#abcdef' }],
    legendStrokes: [...styled('CDS').legendStrokes, { ...own.legendStrokes[0], strokeColor: '#00ff00' }]
  });
  assert.deepEqual(swatchOf(both.groups, 'other proteins'), [['#abcdef', '#00ff00', '3']], 'the "other" row\'s own edits win');
  // While the Result draws the type's own row, the edits are that row's (the rule is gone).
  const whole = admit(caseOf('circular-rename-plain').unedited, styled('CDS'));
  assert.deepEqual(swatchOf(whole.groups, 'CDS'), [['#123456', '#ff0000', '3']], 'the type\'s own row');
  // A key that is no feature type's has no "other" row: its edits land nowhere.
  const missing = admit(split, styled('No such type'));
  assert.deepEqual(swatchOf(missing.groups, 'other proteins'), [['#54bcf8', 'gray', '2.0']]);
});
