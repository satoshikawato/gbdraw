import assert from 'node:assert/strict';
import test, { describe } from 'node:test';
import { readFileSync } from 'node:fs';

import { compileDirectEditorMutationPlan, namedLegendCaption } from '../../gbdraw/web/js/app/candidate-render.js';
import { legendRowFeatureIds, legendRowsFeatureStrokes, orderLegendEntries, ownStrokeFieldsOf } from '../../gbdraw/web/js/services/legend-svg.js';
import { editedLegendRowOrder } from '../../gbdraw/web/js/services/legend-draft-rows.js';
import { biologicalFeatureKey } from '../../gbdraw/web/js/services/feature-catalog.js';

const stableKey = biologicalFeatureKey('record-a', 'feature-a');
// Per-feature visibility and label edits are identity rows (design Q4); each
// Result reaches them through the rendered targets of their identity.
const identityRow = (fields, featureId = 'feature-a') => ({
  [JSON.stringify(['record-a', featureId])]: {
    recordKey: 'record-a',
    biologicalFeatureId: featureId,
    featureVisibility: null,
    labelVisibility: null,
    labelText: null,
    labelSourceText: null,
    ...fields
  }
});

const admission = () => ({
  resultNames: ['diagram.svg'],
  renderedTargetsByOverrideKey: new Map([[
    stableKey,
    [{ resultIndex: 0, renderedId: 'f0001' }]
  ]]),
  resultIndexesByRenderedId: new Map([['f0001', new Set([0])]]),
  // The rendered features of each Result with the renderer's fill.
  renderedFeaturesByResult: [new Map([['f0001', { fill_color: '#94a3b8' }]])]
});

test('empty, default, stale, renderer, manual-rule, and legacy inputs compile to EMPTY', () => {
  const currentAdmission = admission();
  const plan = compileDirectEditorMutationPlan({
    catalogAdmission: currentAdmission,
    featureColorOverrides: {
      stale: '#112233',
      [stableKey]: ''
    },
    featureStrokeOverrides: {
      stale: { strokeColor: '#223344' },
      [stableKey]: {}
    },
    featureOverrides: {
      ...identityRow({ featureVisibility: 'off', labelText: 'ignored' }, 'stale'),
      ...identityRow({ featureVisibility: 'exclude_matching', labelSourceText: 'source' })
    },
    manualSpecificRules: [{ cap: 'manual', color: '#abcdef' }],
    legendEntries: [{ caption: 'file-derived', color: '#abcdef' }],
    originalLegendOrder: ['CDS'],
    addedLegendCaptions: new Set(['file-derived']),
    paletteDefinitions: { default: { CDS: '#000000' } },
    selectedPalette: 'default',
    comparisonSettings: { showLegend: false },
    legacyFeatures: [{ svg_id: 'f0001' }],
    suppressPairwiseIdentityLegend: true
  });

  assert.equal(plan.kind, 'EMPTY');
  assert.equal(Object.isFrozen(plan), true);
  assert.equal(Object.isFrozen(plan.operationsByResult), true);
  assert.equal(Object.values(plan.operationsByResult[0]).flat().length, 0);
});

test('rule-derived fill residue is excluded without matching rules against Features', () => {
  const plan = compileDirectEditorMutationPlan({
    catalogAdmission: admission(),
    featureColorOverrides: {
      [stableKey]: { color: '#abcdef', caption: 'manual' }
    },
    manualSpecificRules: [{ feat: 'CDS', cap: 'manual', color: '#abcdef' }]
  });
  assert.equal(plan.kind, 'EMPTY');
});

// A fill override is the rule's copy when it is in the rule's Legend group: the
// same caption and the same fill, however the color is spelled (Python's row
// identity, gbdraw/legend/table.py). An override saved with another spelling of
// the rule's color is excluded as well, and names no Legend row.
test('a rule-derived fill override in another spelling of the rule color is excluded', () => {
  [['#ABC', '#aabbcc'], ['#AABBCC', '#aabbcc'], ['Red', '#ff0000'], ['#ff0000', 'red']].forEach(([overrideColor, ruleColor]) => {
    const override = { color: overrideColor, caption: 'manual' };
    const rules = [{ feat: 'CDS', cap: 'manual', color: ruleColor }];
    const plan = compileDirectEditorMutationPlan({
      catalogAdmission: admission(),
      featureColorOverrides: { [stableKey]: override },
      manualSpecificRules: rules
    });
    assert.equal(plan.kind, 'EMPTY', `${overrideColor} / ${ruleColor}`);
    assert.equal(namedLegendCaption(override, rules), '', `${overrideColor} / ${ruleColor}`);
  });
  // Another caption or another fill is a standalone edit.
  const other = compileDirectEditorMutationPlan({
    catalogAdmission: admission(),
    featureColorOverrides: { [stableKey]: { color: '#ABC', caption: 'manual' } },
    manualSpecificRules: [{ feat: 'CDS', cap: 'other', color: '#aabbcc' }, { feat: 'CDS', cap: 'manual', color: '#aabbcd' }]
  });
  assert.equal(other.kind, 'MUTATING');
  assert.equal(namedLegendCaption({ color: '#ABC', caption: 'manual' }, [{ cap: 'manual', color: '#aabbcd' }]), 'manual');
});

test('each direct editor domain and their combination compile to MUTATING', () => {
  const cases = {
    fill: { featureColorOverrides: { [stableKey]: '#112233' } },
    stroke: {
      featureStrokeOverrides: {
        [stableKey]: { strokeColor: '#223344', strokeWidth: 2 }
      }
    },
    visibility: { featureOverrides: identityRow({ featureVisibility: 'off' }) },
    labelText: { featureOverrides: identityRow({ labelText: 'renamed' }) },
    labelVisibility: { featureOverrides: identityRow({ labelVisibility: 'off' }) },
    legendFill: {
      legendEntries: [{ caption: 'CDS', originalCaption: 'CDS', color: '#334455' }],
      originalLegendOrder: ['CDS'],
      legendColorOverrides: { CDS: '#334455' }
    },
    legendStroke: {
      legendEntries: [{ caption: 'CDS', originalCaption: 'CDS', color: '#aaaaaa' }],
      originalLegendOrder: ['CDS'],
      legendStrokeOverrides: { CDS: { strokeColor: '#445566', strokeWidth: 3 } }
    },
    legendRename: {
      legendEntries: [{
        caption: 'Genes', originalCaption: 'CDS', color: '#aaaaaa', xPos: 20, yPos: 30
      }],
      originalLegendOrder: ['CDS']
    },
    legendDelete: {
      legendEntries: [],
      deletedLegendEntries: [{ caption: 'CDS', originalCaption: 'CDS' }],
      originalLegendOrder: ['CDS']
    },
    legendAdd: {
      legendEntries: [{
        caption: 'New', originalCaption: 'New', color: '#556677', xPos: 40, yPos: 50
      }],
      originalLegendOrder: ['CDS']
    },
    callerTransform: { transformSvg() {} }
  };

  Object.entries(cases).forEach(([name, options]) => {
    const plan = compileDirectEditorMutationPlan({
      catalogAdmission: admission(),
      ...options
    });
    assert.equal(plan.kind, 'MUTATING', name);
  });

  const combined = compileDirectEditorMutationPlan({
    catalogAdmission: admission(),
    ...cases.fill,
    ...cases.stroke,
    featureOverrides: identityRow({ featureVisibility: 'off', labelText: 'renamed', labelVisibility: 'off' }),
    ...cases.legendFill,
    ...cases.legendStroke,
    transformSvg() {}
  });
  assert.equal(combined.kind, 'MUTATING');
  assert.equal(Object.isFrozen(combined.operationsByResult[0]), true);
  Object.values(combined.operationsByResult[0]).forEach((entries) => {
    assert.equal(Object.isFrozen(entries), true);
  });
  assert.deepEqual(combined.operationsByResult[0].labelText, [{
    renderedId: 'f0001',
    value: 'renamed'
  }]);
  assert.deepEqual(combined.operationsByResult[0].labelVisibility, [{
    renderedId: 'f0001',
    mode: 'off'
  }]);
});

test('plan construction uses admission indexes and never enumerates catalog Features', () => {
  const currentAdmission = admission();
  currentAdmission.catalog = {
    items: new Proxy([], {
      get() {
        throw new Error('Feature catalog was enumerated');
      }
    })
  };
  const plan = compileDirectEditorMutationPlan({
    catalogAdmission: currentAdmission,
    featureColorOverrides: { [stableKey]: '#112233' },
    manualSpecificRules: [{ feat: 'CDS', cap: 'manual', color: '#abcdef' }]
  });
  assert.equal(plan.kind, 'MUTATING');
  assert.deepEqual(plan.operationsByResult[0].featureFills, [{
    renderedId: 'f0001',
    color: '#112233'
  }]);
});


test('decoration transforms mutate only their matched batch output; zero keeps EMPTY', () => {
  const catalogAdmission = { ...admission(), resultNames: ['a', 'b'] };
  const transform = () => {};
  const plan = compileDirectEditorMutationPlan({ catalogAdmission, resultTransforms: [null, transform] });
  assert.equal(plan.operationsByResult[0].callerTransforms.length, 0);
  assert.deepEqual(plan.operationsByResult[1].callerTransforms, [transform]);
  assert.equal(compileDirectEditorMutationPlan({ catalogAdmission, resultTransforms: [null, null] }).kind, 'EMPTY');
});

test('an edited Legend order compiles to one order operation; the default order compiles none (D-08)', async () => {
  const cds = { caption: 'CDS', originalCaption: 'CDS', color: '#111111', xPos: 22, yPos: 7 };
  // The live Legend may draw the renamed row elsewhere (a longer caption wraps).
  const gc = { caption: 'GC percent', originalCaption: 'GC content', color: '#222222', xPos: 140, yPos: 7 };
  const manual = { caption: 'Manual', originalCaption: 'Manual', color: '#333333', xPos: 22, yPos: 55 };
  // The order acts record whether the order is the user's own (`legendOrderEdited`).
  const compile = (legendEntries, legendOrderEdited = false) => compileDirectEditorMutationPlan({
    catalogAdmission: admission(),
    legendEntries,
    originalLegendOrder: ['CDS', 'GC content'],
    legendOrderEdited
  }).operationsByResult[0];

  const defaultOrder = compile([cds, gc, manual]);
  assert.equal(defaultOrder.legendOrder.length, 0);
  // A rename carries no position: the row keeps its place and the Legend
  // layout places it (OV-156).
  assert.deepEqual(defaultOrder.legendRenames, [{ from: 'GC content', to: 'GC percent', allowMissing: false }]);

  const reordered = compile([gc, manual, cds], true);
  // The order names each row by its key (PR 3, D-25).
  assert.deepEqual(reordered.legendOrder.map(({ captions }) => [...captions]), [['GC content', 'Manual', 'CDS']]);
  assert.deepEqual(reordered.legendRenames, [{ from: 'GC content', to: 'GC percent', allowMissing: false }]);

  const { installSvgDom } = await import('../../tools/svg-dom.mjs');
  const { reconcileMountedResult } = await import('../../gbdraw/web/js/services/svg-result-ingestion.js');
  installSvgDom();
  const entry = (caption, y) => `<g data-legend-key="${caption}"><path fill="#123456" transform="translate(0, ${y})"/><text transform="translate(22, ${y})"/></g>`;
  const svg = new DOMParser().parseFromString(
    `<svg viewBox="0 0 100 100"><g id="legend"><g id="feature_legend">${entry('CDS', 7)}${entry('GC content', 31)}${entry('Other', 55)}</g></g></svg>`
  ).documentElement;
  reconcileMountedResult(svg, { ...reordered, legendAdds: [] });
  const placed = svg.querySelectorAll('g[data-legend-key]').map((group) => [
    group.getAttribute('data-legend-key'), group.querySelector('text').getAttribute('transform')
  ]);
  // Missing captions keep their place after the ordered ones.
  assert.deepEqual(placed, [
    ['GC percent', 'translate(22, 7)'],
    ['CDS', 'translate(22, 31)'],
    ['Other', 'translate(22, 55)']
  ]);

  // OV-156: renaming a row that is not last, in the default order, keeps the
  // row in its place, even when the live Legend drew it elsewhere.
  const renamedInPlace = new DOMParser().parseFromString(
    `<svg viewBox="0 0 100 100"><g id="legend"><g id="feature_legend">${entry('CDS', 7)}${entry('GC content', 31)}${entry('Other', 55)}</g></g></svg>`
  ).documentElement;
  reconcileMountedResult(renamedInPlace, { ...defaultOrder, legendAdds: [] });
  assert.deepEqual(renamedInPlace.querySelectorAll('g[data-legend-key]').map((group) => [
    group.getAttribute('data-legend-key'), group.querySelector('text').getAttribute('transform')
  ]), [
    ['CDS', 'translate(22, 7)'],
    ['GC percent', 'translate(22, 31)'],
    ['Other', 'translate(22, 55)']
  ]);
});

test('canvas padding reaches every candidate Result once and is idempotent (D-09)', async () => {
  const { installSvgDom } = await import('../../tools/svg-dom.mjs');
  const { applyCanvasToSvg } = await import('../../gbdraw/web/js/app/legend-layout/composition-actions.js');
  const { captureDecorationContinuity } = await import('../../gbdraw/web/js/app/legend-layout/decoration-continuity.js');
  installSvgDom();
  const parse = () => new DOMParser().parseFromString('<svg viewBox="0 0 100 50" width="100px" height="50px"></svg>').documentElement;

  assert.equal(captureDecorationContinuity({ results: [], canvasPadding: { top: 0, right: 0, bottom: 0, left: 0 } }), null);
  const continuity = captureDecorationContinuity({ results: [], canvasPadding: { top: 0, right: 150, bottom: 0, left: 10 } });
  const transforms = continuity(null, { catalog: { items: [{}, {}] } });
  assert.equal(transforms.length, 2);
  const svgs = [parse(), parse()];
  transforms.forEach((transform, index) => transform(svgs[index]));
  svgs.forEach((svg) => {
    assert.equal(svg.getAttribute('viewBox'), '-10 0 260 50');
    assert.equal(svg.getAttribute('width'), '260px');
    assert.equal(svg.getAttribute('data-original-view-box'), '0 0 100 50');
  });
  assert.equal(applyCanvasToSvg(svgs[0], { right: 150, left: 10 }), false);
  assert.equal(svgs[0].getAttribute('viewBox'), '-10 0 260 50');
  assert.equal(applyCanvasToSvg(svgs[0], {}), true);
  assert.equal(svgs[0].getAttribute('viewBox'), '0 0 100 50');
  assert.equal(svgs[0].getAttribute('width'), '100px');
  // Zero padding leaves an unpadded Result byte-identical.
  const plain = parse();
  assert.equal(applyCanvasToSvg(plain, {}), false);
  assert.equal(plain.getAttribute('data-original-view-box'), null);
});

// Design Q4 6.2: an identity row reaches each Result through the rendered ID
// that Result draws it with, not through one rendered ID string.
test('an identity row projects onto every Result that draws its feature', () => {
  const plan = compileDirectEditorMutationPlan({
    catalogAdmission: {
      resultNames: ['one.svg', 'two.svg'],
      renderedTargetsByOverrideKey: new Map([[stableKey, [
        { resultIndex: 0, renderedId: 'f0001_record_1' },
        { resultIndex: 1, renderedId: 'f0001__instance_record_2_0123456789abcdef' }
      ]]]),
      resultIndexesByRenderedId: new Map()
    },
    featureOverrides: identityRow({ featureVisibility: 'off', labelText: 'renamed' })
  });
  assert.deepEqual(plan.operationsByResult.map((operations) => operations.featureVisibility), [
    [{ renderedId: 'f0001_record_1', mode: 'off' }],
    [{ renderedId: 'f0001__instance_record_2_0123456789abcdef', mode: 'off' }]
  ]);
  assert.deepEqual(plan.operationsByResult.map((operations) => operations.labelText.map(({ value }) => value)), [
    ['renamed'], ['renamed']
  ]);
});

// OV-45, D-38: a batch Result that draws none of a styled Legend row's
// features draws no row for it, so its Legend style may find the row absent;
// the Result that draws them still requires it, and so does a Result whose
// features' matches are not known yet. A rule row's features are those each
// Result draws in it, by the rule's id.
test('a Legend style may miss its row only in a Result that draws none of its features', async () => {
  const { ruleKey } = await import('../../gbdraw/web/js/services/rule-matchers.js');
  const { recordColorMatches, requestWithoutResources } = await import('./helpers/rule-matches.mjs');
  const rule = { feat: 'CDS', qual: 'hash', val: 'fef810304', color: '#123456', cap: 'codon start two' };
  const row = 'rule:["CDS","hash","fef810304"]';
  // Result a draws the rule's feature, b a CDS the rule does not take, c a CDS whose match is not known.
  const [taken, untaken, pending] = ['f0001', 'f0002', 'f0003'].map((svg_id) => ({
    svg_id, record_key: 'record-a', biological_feature_id: svg_id === 'f0001' ? 'feature-a' : svg_id, type: 'CDS', fill_color: '#94a3b8'
  }));
  recordColorMatches(requestWithoutResources(), [taken, untaken], [ruleKey(rule)], (index) => {
    const matched = index === 0 ? [0] : [];
    return { matched, priorities: matched.map(() => 0) };
  });
  const options = {
    catalogAdmission: {
      ...admission(), resultNames: ['record-a.svg', 'record-b.svg', 'record-c.svg'],
      renderedFeaturesByResult: [taken, untaken, pending].map((feature) => new Map([[feature.svg_id, feature]]))
    },
    featureColorOverrides: { [stableKey]: { color: '#123456', caption: 'codon start two' } },
    manualSpecificRules: [rule],
    legendEntries: [{ caption: row, originalCaption: row, color: '#123456' }],
    originalLegendOrder: [row, 'CDS'],
    legendColorOverrides: { [row]: '#123456' },
    legendStrokeOverrides: { [row]: { strokeColor: '#445566', strokeWidth: 2 } }
  };
  const plan = compileDirectEditorMutationPlan(options);
  assert.deepEqual(plan.operationsByResult.map(({ legendFills }) => legendFills), [
    [{ caption: row, color: '#123456', allowMissing: false }],
    [{ caption: row, color: '#123456', allowMissing: true }],
    [{ caption: row, color: '#123456', allowMissing: false }]
  ]);
  // A rule draws the feature's color edit, so the edit names no row: the
  // stroke reaches the feature in the rule's row by the rule's id (OV-3811).
  assert.deepEqual(plan.operationsByResult.map(({ legendStrokes }) => legendStrokes.map(
    ({ allowMissing, reach }) => ({ allowMissing, namedIds: reach.namedIds, featureRows: [...reach.featureRows()] })
  )), [
    [{ allowMissing: false, namedIds: [], featureRows: [['f0001', row]] }],
    [{ allowMissing: true, namedIds: [], featureRows: [['f0002', 'CDS']] }],
    [{ allowMissing: false, namedIds: [], featureRows: [['f0003', undefined]] }]
  ]);
  // A color edit no rule draws names its feature into the row by its caption.
  const direct = compileDirectEditorMutationPlan({
    ...options,
    manualSpecificRules: [],
    legendEntries: [{ caption: 'codon start two', originalCaption: 'codon start two', color: '#123456' }],
    originalLegendOrder: ['codon start two', 'CDS'],
    legendColorOverrides: { 'codon start two': '#123456' },
    legendStrokeOverrides: { 'codon start two': { strokeColor: '#445566', strokeWidth: 2 } }
  });
  assert.deepEqual(direct.operationsByResult.map(({ legendStrokes }) => legendStrokes.map(({ allowMissing, reach }) => [allowMissing, reach.namedIds])), [
    [[false, ['f0001']]], [[true, ['f0001']]], [[true, ['f0001']]]
  ]);
});

// OV-4385, D-53: Load writes the records of a Session 46-50 rule row whose caption also had its fill (`kept`)
// under the caption and under each rule's id. A rule draws its row under its id, so a row of the caption's key
// is the renderer's (a type, track or other row of that name) if any: a style under a current rule's written
// name may find no row in a Result, while the rule's row stays required where the Result draws its features.
test('a Legend style under a rule\'s written name may find no row; the rule\'s row stays required', async () => {
  const { ruleKey } = await import('../../gbdraw/web/js/services/rule-matchers.js');
  const { recordColorMatches, requestWithoutResources } = await import('./helpers/rule-matches.mjs');
  const rule = { feat: 'tRNA', qual: 'hash', val: 'f571eb983', color: '#e8b441', cap: 'tRNA_RENAMED' };
  const row = 'rule:["tRNA","hash","f571eb983"]';
  const taken = { svg_id: 'f0001', record_key: 'record-a', biological_feature_id: 'feature-a', type: 'tRNA', fill_color: '#e8b441' };
  recordColorMatches(requestWithoutResources(), [taken], [ruleKey(rule)], () => ({ matched: [0], priorities: [0] }));
  const plan = compileDirectEditorMutationPlan({
    catalogAdmission: { ...admission(), renderedFeaturesByResult: [new Map([[taken.svg_id, taken]])] },
    manualSpecificRules: [rule],
    legendEntries: [
      { caption: 'Z', originalCaption: 'tRNA_RENAMED' }, { caption: 'Z', originalCaption: row }
    ],
    originalLegendOrder: ['tRNA_RENAMED', row],
    legendColorOverrides: { tRNA_RENAMED: '#0000ff', [row]: '#0000ff' },
    legendStrokeOverrides: { tRNA_RENAMED: { strokeColor: '#333333', strokeWidth: 1.5 }, [row]: { strokeColor: '#333333', strokeWidth: 1.5 } }
  });
  const [operations] = plan.operationsByResult;
  assert.deepEqual(operations.legendFills.map(({ caption, allowMissing }) => [caption, allowMissing]),
    [['tRNA_RENAMED', true], [row, false]]);
  assert.deepEqual(operations.legendStrokes.map(({ caption, allowMissing }) => [caption, allowMissing]),
    [['tRNA_RENAMED', true], [row, false]]);
  // A row the user added under the rule's caption is no row the renderer keyed: it stays required (D-60).
  const added = compileDirectEditorMutationPlan({
    catalogAdmission: { ...admission(), renderedFeaturesByResult: [new Map([[taken.svg_id, taken]])] },
    manualSpecificRules: [rule],
    legendEntries: [
      { caption: 'tRNA_RENAMED', originalCaption: 'tRNA_RENAMED', color: '#123456' }, { caption: 'Z', originalCaption: row }
    ],
    originalLegendOrder: [row],
    legendColorOverrides: { tRNA_RENAMED: '#0000ff' },
    legendStrokeOverrides: { tRNA_RENAMED: { strokeColor: '#333333', strokeWidth: 1.5 } }
  });
  const [addedOperations] = added.operationsByResult;
  assert.deepEqual(addedOperations.legendAdds.map(({ caption }) => caption), ['tRNA_RENAMED']);
  assert.deepEqual(addedOperations.legendFills.map(({ caption, allowMissing }) => [caption, allowMissing]), [['tRNA_RENAMED', false]]);
  assert.deepEqual(addedOperations.legendStrokes.map(({ caption, allowMissing }) => [caption, allowMissing]), [['tRNA_RENAMED', false]]);
});

// OV-4385, D-53, D-61: Load writes a Session 46-50 rule row's rename under the rule's caption, the key v0.14.5 gave
// the row, and under each rule's id, the rows the rules now draw (`legendEditsByRuleRowId`). The caption's own
// rename is dormant where the Result draws no feature in a row of that key; each rule row is renamed by its own
// copy. A row renamed to the rules' caption keeps its own rename and row.
test('a rename under a rule\'s written name is dormant; each rule row is renamed by its own record, per Result', async () => {
  const { ruleKey } = await import('../../gbdraw/web/js/services/rule-matchers.js');
  const { recordColorMatches, requestWithoutResources } = await import('./helpers/rule-matches.mjs');
  const rules = ['f571eb983', 'f88047061'].map((val, at) => ({
    feat: 'tRNA', qual: 'hash', val, color: at === 0 ? '#e8b441' : '#41b4e8', cap: 'tRNA_RENAMED'
  }));
  const rows = rules.map(({ val }) => `rule:["tRNA","hash","${val}"]`);
  const taken = [{ svg_id: 'f0001', record_key: 'record-a', biological_feature_id: 'feature-a', type: 'tRNA', fill_color: '#e8b441' }, { svg_id: 'f0002', record_key: 'record-a', biological_feature_id: 'f0002', type: 'tRNA', fill_color: '#41b4e8' }];
  const cds = { svg_id: 'f0003', record_key: 'record-a', biological_feature_id: 'f0003', type: 'CDS', fill_color: '#94a3b8' };
  recordColorMatches(requestWithoutResources(), [...taken, cds], rules.map(ruleKey), (index) => (
    index < taken.length ? { matched: [index], priorities: [0] } : { matched: [], priorities: [] }
  ));
  const plan = compileDirectEditorMutationPlan({
    catalogAdmission: {
      ...admission(), resultNames: ['record-a.svg', 'record-b.svg'],
      renderedFeaturesByResult: [new Map([[cds.svg_id, cds], ...taken.map((f) => [f.svg_id, f])]), new Map([[taken[0].svg_id, taken[0]]])]
    },
    manualSpecificRules: rules,
    legendEntries: [
      { caption: 'tRNA_RENAMED', originalCaption: 'CDS' }, { caption: 'Z', originalCaption: 'tRNA_RENAMED' },
      ...rows.map((row) => ({ caption: 'Z', originalCaption: row }))
    ],
    originalLegendOrder: ['CDS', 'tRNA_RENAMED', ...rows]
  });
  const renames = plan.operationsByResult.map(({ legendRenames }) => legendRenames.map(({ from, to, allowMissing }) => [from, to, allowMissing]));
  assert.deepEqual(renames, [
    [['CDS', 'tRNA_RENAMED', false], ['tRNA_RENAMED', 'Z', true], [rows[0], 'Z', false], [rows[1], 'Z', false]],
    [['CDS', 'tRNA_RENAMED', false], ['tRNA_RENAMED', 'Z', true], [rows[0], 'Z', false], [rows[1], 'Z', false]]
  ]);
});

// OV-4385, D-60, D-61: at Generate, the rule matches of the admitted catalog are known only where a render prepared
// them (app/run-analysis.js `legendRowMatchesPort`, a Legend row stroke). Without them, a record under a drawn rule's
// caption that is no row of the plan stays dormant: Generate after Load of a Session 46-50 whose rule row was renamed
// or recolored does not require a row Python never draws (RESULT_INVALID); the rule's row stays required.
test('a Legend record under a rule\'s written name is dormant while the rule matches are not known', () => {
  const rule = { feat: 'tRNA', qual: 'hash', val: 'f571eb983', color: '#e8b441', cap: 'tRNA_RENAMED' };
  const row = 'rule:["tRNA","hash","f571eb983"]';
  const pending = { svg_id: 'f0001', type: 'tRNA', fill_color: '#e8b441' };
  const plan = compileDirectEditorMutationPlan({
    catalogAdmission: { ...admission(), renderedFeaturesByResult: [new Map([[pending.svg_id, pending]])] },
    manualSpecificRules: [rule],
    legendEntries: [{ caption: 'Z', originalCaption: 'tRNA_RENAMED' }, { caption: 'Z', originalCaption: row }],
    originalLegendOrder: ['tRNA_RENAMED', row],
    legendColorOverrides: { tRNA_RENAMED: '#0000ff', [row]: '#0000ff' }
  });
  const [operations] = plan.operationsByResult;
  assert.deepEqual(operations.legendFills.map(({ caption, allowMissing }) => [caption, allowMissing]),
    [['tRNA_RENAMED', true], [row, false]]);
  assert.deepEqual(operations.legendRenames.map(({ from, to, allowMissing }) => [from, to, allowMissing]),
    [['tRNA_RENAMED', 'Z', true], [row, 'Z', false]]);
});

// Receipt (a Legend edit belongs to the row itself, not to its name or color): a type row renamed while it was
// drawn keeps its rename when a rule captioned like the type later takes all of its features; the rule's row is
// another row and keeps its own name.
test('a type row\'s rename does not reach a rule row captioned like it that takes all of the type\'s features', async () => {
  const { ruleKey } = await import('../../gbdraw/web/js/services/rule-matchers.js');
  const { recordColorMatches, requestWithoutResources } = await import('./helpers/rule-matches.mjs');
  const rule = { feat: 'tRNA', qual: 'type', val: '.*', color: '#e8b441', cap: 'tRNA' };
  const taken = { svg_id: 'f0001', record_key: 'record-a', biological_feature_id: 'feature-a', type: 'tRNA', fill_color: '#e8b441' };
  recordColorMatches(requestWithoutResources(), [taken], [ruleKey(rule)], () => ({ matched: [0], priorities: [0] }));
  const plan = compileDirectEditorMutationPlan({
    catalogAdmission: { ...admission(), renderedFeaturesByResult: [new Map([[taken.svg_id, taken]])] },
    manualSpecificRules: [rule],
    legendEntries: [{ caption: 'transfer RNA', originalCaption: 'tRNA' }],
    originalLegendOrder: ['tRNA']
  });
  assert.deepEqual(plan.operationsByResult[0].legendRenames.map(({ from, to, allowMissing }) => [from, to, allowMissing]),
    [['tRNA', 'transfer RNA', true]]);
});

// D-60, D-61: the caption relation joins a rule row to a key only where the key is no row identity of the plan.
// A type row the plan draws (here in Result A) and a track row keep their keys: their rename names their own row
// alone, never a rule row captioned like them, whichever Result of a batch draws that rule row (receipt: a rule row
// is not joined with another row of its written name before edits).
test('a rename of a type or track row does not reach a rule row captioned like it', async () => {
  const { ruleKey } = await import('../../gbdraw/web/js/services/rule-matchers.js');
  const { recordColorMatches, requestWithoutResources } = await import('./helpers/rule-matches.mjs');
  const rule = { feat: 'CDS', qual: 'product', val: 'kinase', color: '#e8b441', cap: 'CDS' };
  const plain = { svg_id: 'f0001', record_key: 'record-a', biological_feature_id: 'feature-a', type: 'CDS', fill_color: '#94a3b8' };
  const kinase = { svg_id: 'f0002', record_key: 'record-a', biological_feature_id: 'f0002', type: 'CDS', fill_color: '#e8b441' };
  recordColorMatches(requestWithoutResources(), [plain, kinase], [ruleKey(rule)], (index) => (
    index === 1 ? { matched: [0], priorities: [0] } : { matched: [], priorities: [] }
  ));
  const plan = compileDirectEditorMutationPlan({
    catalogAdmission: {
      ...admission(), resultNames: ['record-a.svg', 'record-b.svg'],
      renderedFeaturesByResult: [new Map([[plain.svg_id, plain]]), new Map([[kinase.svg_id, kinase]])]
    },
    manualSpecificRules: [rule],
    legendEntries: [{ caption: 'Coding', originalCaption: 'CDS' }],
    originalLegendOrder: ['CDS']
  });
  assert.deepEqual(plan.operationsByResult.map(({ legendRenames }) => legendRenames.map(({ from, to }) => [from, to])),
    [[['CDS', 'Coding']], [['CDS', 'Coding']]]);
  const track = { ...rule, cap: 'GC content' };
  recordColorMatches(requestWithoutResources(), [plain, kinase], [ruleKey(track)], (index) => (
    index === 1 ? { matched: [0], priorities: [0] } : { matched: [], priorities: [] }
  ));
  const tracked = compileDirectEditorMutationPlan({
    catalogAdmission: { ...admission(), renderedFeaturesByResult: [new Map([[kinase.svg_id, kinase]])] },
    manualSpecificRules: [track],
    legendEntries: [{ caption: 'GC', originalCaption: 'GC content' }],
    originalLegendOrder: ['GC content']
  });
  assert.deepEqual(tracked.operationsByResult[0].legendRenames.map(({ from, to }) => [from, to]), [['GC content', 'GC']]);
});

// A caption written in two colors draws one row per rule, each under its
// rule's id (`rule:` + its selector); the rules keep the caption as written,
// and so does the color edit a rule's feature carries. The edit reaches its row
// through the rule's id, live and at Generate. The rule's feature is in the
// row by its recorded match (the rule takes it by its hash). At Generate each
// Result reads its own features, so the Result that draws none of them may lack
// the row; live, every Result reads the displayed Result's features, so the row
// is required in each.
test('a Legend style on a row of a caption written in two colors knows the row\'s features by its key', async () => {
  const { ruleKey } = await import('../../gbdraw/web/js/services/rule-matchers.js');
  const { recordColorMatches, requestWithoutResources } = await import('./helpers/rule-matches.mjs');
  const feature = { svg_id: 'f0001', record_key: 'record-a', biological_feature_id: 'feature-a', type: 'CDS', fill_color: '#94a3b8' };
  const options = {
    catalogAdmission: {
      ...admission(), resultNames: ['record-a.svg', 'record-b.svg'],
      renderedFeaturesByResult: [new Map([['f0001', feature]]), new Map()]
    },
    featureColorOverrides: { [stableKey]: { color: '#112233', caption: 'Shared' } },
    manualSpecificRules: [
      { feat: 'CDS', qual: 'hash', val: 'fef810304', color: '#112233', cap: 'Shared' },
      { feat: 'CDS', qual: 'gene', val: '^b$', color: '#445566', cap: 'Shared' }
    ],
    legendEntries: [
      { caption: 'rule:["CDS","hash","fef810304"]', originalCaption: 'rule:["CDS","hash","fef810304"]', color: '#112233' },
      { caption: 'rule:["CDS","gene","^b$"]', originalCaption: 'rule:["CDS","gene","^b$"]', color: '#445566' }
    ],
    originalLegendOrder: ['rule:["CDS","hash","fef810304"]', 'rule:["CDS","gene","^b$"]', 'CDS'],
    legendColorOverrides: { 'rule:["CDS","hash","fef810304"]': '#123456' },
    legendStrokeOverrides: { 'rule:["CDS","hash","fef810304"]': { strokeColor: '#445566', strokeWidth: 2 } }
  };
  // The hash rule takes the feature; the other rule does not.
  recordColorMatches(requestWithoutResources(), [feature], options.manualSpecificRules.map(ruleKey), () => ({ matched: [0], priorities: [0] }));
  const live = { drawnTracks: [], domains: ['legendFills', 'legendStrokes'], paletteColors: {}, drawnContext: null, features: [feature] };
  for (const livePreview of [null, live]) {
    const plan = compileDirectEditorMutationPlan({ ...options, livePreview });
    const state = livePreview ? 'live' : 'at Generate';
    // Whether the second Result, which draws none of the row's features, may lack the row.
    const excused = livePreview === null;
    // (Live, the other row also shows its rule's color.)
    assert.deepEqual(plan.operationsByResult.map(({ legendFills }) => legendFills
      .filter(({ caption }) => caption === 'rule:["CDS","hash","fef810304"]').map(({ color, allowMissing }) => [color, allowMissing])), [
      [['#123456', false]], [['#123456', excused]]
    ], `${state}: the Result that draws none of the row's features may lack the row`);
    assert.deepEqual(plan.operationsByResult.map(({ legendStrokes }) => legendStrokes.map(
      ({ caption, allowMissing, reach }) => ({ caption, allowMissing, namedIds: reach.namedIds })
    )), [
      [{ caption: 'rule:["CDS","hash","fef810304"]', allowMissing: false, namedIds: [] }],
      [{ caption: 'rule:["CDS","hash","fef810304"]', allowMissing: excused, namedIds: [] }]
    ], `${state}: the rule draws the edit, so the stroke reaches the feature by the row's color`);
  }
});

// OV-643: a listed row is a rule's row by its key, never by the rule's name.
// The rows of a caption written in two colors are keyed by their rules' ids
// (`rule:` + the selector) and Python draws them, so the compile adds neither, also when neither the
// generated order nor the renderer-drawn set holds them. Added, a row would be
// drawn by its key.
test('a listed row of a caption written in two colors is its rule\'s row by its key', () => {
  const options = {
    catalogAdmission: admission(),
    manualSpecificRules: [
      { feat: 'CDS', qual: 'gene', val: '^a$', color: '#112233', cap: 'Shared' },
      { feat: 'CDS', qual: 'gene', val: '^b$', color: '#445566', cap: 'Shared' }
    ],
    legendEntries: [
      { caption: 'CDS', originalCaption: 'CDS', color: '#aaaaaa' },
      { caption: 'rule:["CDS","gene","^a$"]', originalCaption: 'rule:["CDS","gene","^a$"]', color: '#112233' },
      { caption: 'rule:["CDS","gene","^b$"]', originalCaption: 'rule:["CDS","gene","^b$"]', color: '#445566' },
      { caption: 'Mine', originalCaption: 'Mine', color: '#778899' }
    ],
    originalLegendOrder: ['CDS']
  };
  const live = { drawnTracks: [], domains: ['legendRenames', 'legendDeletes', 'legendAdds', 'legendOrder'], paletteColors: {}, drawnContext: null };
  for (const livePreview of [null, live]) {
    const { legendAdds } = compileDirectEditorMutationPlan({ ...options, livePreview }).operationsByResult[0];
    assert.deepEqual(legendAdds.map(({ caption, name }) => [caption, name]), [['Mine', undefined]],
      `${livePreview ? 'live' : 'at Generate'}: only the editor row is added`);
  }
});

// OV-3803: the rows of a rule of the type color value are keyed by the rule's
// selector, live and at Generate, as Python keys them
// (gbdraw/legend/table.py::rule_row_id, tests/fixtures/legend_generated_rows.json):
// a rule for every type draws a row per drawn type (`@<type>`), and a caption
// also written in a literal color is another rule's row, under that rule's
// own selector. The compile adds none of them.
test('the rows of a rule of the type color value are its rule\'s rows by their keys, live and at Generate', () => {
  const palette = { rRNA: '#71ee7d', CDS: '#54bcf8', default: '#d3d3d3' };
  const rendered = new Map([['f0001', { type: 'rRNA', fill_color: '#71ee7d' }], ['f0002', { type: 'CDS', fill_color: '#54bcf8' }]]);
  for (const [shape, rules, keys] of [
    ['a rule for every type', [{ feat: '*', qual: 'product', val: 'x', color: 'palette', cap: 'Ribosomal' }],
      ['rule:["*","product","x"]@rRNA', 'rule:["*","product","x"]@CDS']],
    ['a caption also written in a literal color', [
      { feat: 'rRNA', qual: 'product', val: 'x', color: 'palette', cap: 'small rRNA' },
      { feat: 'rRNA', qual: 'product', val: 'y', color: '#ff00ff', cap: 'small rRNA' }
    ], ['rule:["rRNA","product","x"]', 'rule:["rRNA","product","y"]']]
  ]) {
    const options = {
      catalogAdmission: { ...admission(), renderedFeaturesByResult: [rendered] },
      manualSpecificRules: rules,
      paletteColors: palette,
      legendEntries: [
        ...keys.map((key) => ({ caption: key, originalCaption: key, color: '#000000' })),
        { caption: 'Mine', originalCaption: 'Mine', color: '#778899' }
      ],
      originalLegendOrder: ['CDS']
    };
    const live = {
      drawnTracks: [], domains: ['legendRenames', 'legendDeletes', 'legendAdds', 'legendOrder'], paletteColors: palette,
      features: [...rendered.values()], drawnContext: null
    };
    for (const livePreview of [null, live]) {
      const { legendAdds } = compileDirectEditorMutationPlan({ ...options, livePreview }).operationsByResult[0];
      assert.deepEqual(legendAdds.map(({ caption }) => caption), ['Mine'],
        `${shape}, ${livePreview ? 'live' : 'at Generate'}: only the editor row is added`);
    }
  }
});

// RV10f N4: two rules of one selector draw one row, which Python names by the first (its first matching rule colors
// every feature the second would): the live compile names the row as Python wrote it, never by the shadowed rule's
// caption, and where Python wrote another name it shows the first rule's caption, as the next Generate draws it.
test('the live compile names a repeated selector\'s row by its first rule, as Python draws it', () => {
  const key = 'rule:["CDS","product","^A$"]';
  const options = {
    catalogAdmission: admission(),
    manualSpecificRules: [
      { feat: 'CDS', qual: 'product', val: '^A$', color: '#ff0000', cap: 'X' },
      { feat: 'CDS', qual: 'product', val: '^A$', color: '#00aa00', cap: 'W' }
    ],
    legendEntries: [{ caption: key, originalCaption: key, color: '#ff0000' }],
    originalLegendOrder: [key]
  };
  const renamesWhenPythonWrote = (name) => compileDirectEditorMutationPlan({ ...options, livePreview: {
    drawnTracks: [], domains: ['legendRenames', 'legendDeletes', 'legendAdds', 'legendOrder'], paletteColors: {}, drawnContext: null,
    features: [], pythonRows: new Map([[key, { key, name, color: '#ff0000' }]])
  } }).operationsByResult[0].legendRenames.map(({ from, to }) => [from, to]);
  assert.deepEqual(renamesWhenPythonWrote('X'), [[key, 'X']], 'Python wrote the first rule\'s caption: the name it has (D-117)');
  assert.deepEqual(renamesWhenPythonWrote('Old'), [[key, 'X']], 'the row shows the first rule\'s caption');
});

// D-113: a live rename that keeps the row's key writes its name (`data-legend-name`) with Python's name as a record;
// the Result then shows a Legend structure edit (`legendStructureEdited`), so a later projection with no operation
// returns the row to Python's name, and the reconcile's reverse leaves no structure edit.
test('a live name that keeps the row key is a Legend structure edit until the reconcile returns it', async () => {
  const { installSvgDom } = await import('../../tools/svg-dom.mjs');
  const { reconcileMountedResult, createEmptySvgMutationPlan } = await import('../../gbdraw/web/js/services/svg-result-ingestion.js');
  const { legendStructureEdited } = await import('../../gbdraw/web/js/services/legend-svg.js');
  installSvgDom();
  const key = 'rule:["CDS","product","^A$"]';
  const svg = new DOMParser().parseFromString(`<svg viewBox="0 0 100 100"><g id="legend"><g id="feature_legend"><g data-legend-key='${key}' data-legend-name="Old"><path fill="#123456" transform="translate(0, 7)"/><text transform="translate(22, 7)">Old</text></g></g></g></svg>`).documentElement;
  const none = createEmptySvgMutationPlan(1).operationsByResult[0];
  assert.equal(legendStructureEdited(svg), false);
  reconcileMountedResult(svg, { ...none, legendRenames: [{ from: key, to: 'New', allowMissing: false, keepsKey: true }] });
  const row = svg.querySelector('g[data-legend-key]');
  assert.deepEqual([row.getAttribute('data-legend-key'), row.getAttribute('data-legend-name')], [key, 'New']);
  assert.equal(legendStructureEdited(svg), true, 'the live name is a structure edit');
  reconcileMountedResult(svg, none);
  assert.equal(row.getAttribute('data-legend-name'), 'Old');
  assert.equal(legendStructureEdited(svg), false, 'back to Python\'s name');
});

// A batch is keyed per Result at Generate, as Python keys each Result of
// `gbdraw circular` with several records: a rule for every type of the type
// color value draws a row per drawn type, keyed by its selector and the type
// (gbdraw/legend/table.py::rule_row_id), in each Result. Every
// one of them is a rule row, whichever Result is shown; the compile adds none
// of them.
test('a batch keys the rows of a rule for every type of the type color value in each Result alone at Generate', () => {
  const palette = { rRNA: '#71ee7d', CDS: '#54bcf8', default: '#d3d3d3' };
  const id = 'rule:["*","translation","."]';
  const [twoTypes, oneType] = [{ types: ['rRNA', 'CDS'], keys: [[`${id}@rRNA`, `${id}@CDS`]] }, { types: ['CDS'], keys: [[`${id}@CDS`]] }];
  /** @param {string} result @param {string[]} types */
  const renderedOf = (result, types) => new Map(types.map((type, index) => [`${result}${index}`, { type, fill_color: palette[type] }]));
  const options = {
    catalogAdmission: {
      ...admission(), resultNames: ['a.svg', 'b.svg'],
      renderedFeaturesByResult: [renderedOf('a', twoTypes.types), renderedOf('b', oneType.types)]
    },
    manualSpecificRules: [{ feat: '*', qual: 'translation', val: '.', color: 'palette', cap: 'Ribosomal' }],
    paletteColors: palette,
    originalLegendOrder: ['CDS']
  };
  for (const shown of [twoTypes.keys[0], oneType.keys[0]]) {
    const plan = compileDirectEditorMutationPlan({ ...options, legendEntries: [
      ...shown.map((key) => ({ caption: key, originalCaption: key, color: '#000000' })),
      { caption: 'Mine', originalCaption: 'Mine', color: '#778899' }
    ] });
    assert.deepEqual(plan.operationsByResult.map(({ legendAdds }) => legendAdds.map(({ caption }) => caption)), [['Mine'], ['Mine']],
      `shown: ${shown.join(', ')}`);
  }
});

// OV-46, OV-63: a Legend row with no known features is required by the plan in each
// Result. Admission lets Python's Legend row facts excuse the absence (suppressed by
// the draft, or drawn by another Result), so the plan carries no guess of its own.
test('a Legend row with no known features stays required in each Result of a batch', () => {
  const plan = compileDirectEditorMutationPlan({
    catalogAdmission: { ...admission(), resultNames: ['record-a.svg', 'record-b.svg'] },
    legendEntries: [{ caption: 'other proteins', originalCaption: 'other proteins', color: '#00aa00' }],
    originalLegendOrder: ['other proteins'],
    legendColorOverrides: { 'other proteins': '#00aa00' },
    legendStrokeOverrides: { 'other proteins': { strokeColor: '#445566', strokeWidth: 2 } }
  });
  assert.deepEqual(plan.operationsByResult.map(({ legendFills }) => legendFills), [
    [{ caption: 'other proteins', color: '#00aa00', allowMissing: false }],
    [{ caption: 'other proteins', color: '#00aa00', allowMissing: false }]
  ]);
  assert.deepEqual(plan.operationsByResult.map(({ legendStrokes }) => legendStrokes.map(
    ({ allowMissing, reach: { listedIds, namedIds, ownStrokes } }) => ({ allowMissing, listedIds, namedIds, ownStrokes: [...ownStrokes] })
  )), [
    [{ allowMissing: false, listedIds: [], namedIds: [], ownStrokes: [] }],
    [{ allowMissing: false, listedIds: [], namedIds: [], ownStrokes: [] }]
  ]);
});

test('a Legend rename and style of a generated row are compiled the same way whatever the draft hides', () => {
  const compile = (extra = {}) => compileDirectEditorMutationPlan({
    catalogAdmission: admission(),
    legendEntries: [{ caption: 'Repeats', originalCaption: 'repeat_region', color: '#7b2cbf' }],
    originalLegendOrder: ['repeat_region'],
    legendColorOverrides: { repeat_region: '#7b2cbf' },
    ...extra
  }).operationsByResult[0];
  const plain = compile();
  const hidden = compile({ featureOverrides: identityRow({ featureVisibility: 'off' }) });
  assert.deepEqual(hidden.legendFills, plain.legendFills);
  assert.deepEqual(hidden.legendRenames, plain.legendRenames);
  assert.deepEqual(plain.legendFills, [{ caption: 'repeat_region', color: '#7b2cbf', allowMissing: false }]);
  assert.equal(plain.legendRenames[0].allowMissing, false);
});

test('a Legend row in a single Result stays required in that Result', () => {
  const plan = compileDirectEditorMutationPlan({
    catalogAdmission: admission(),
    legendEntries: [{ caption: 'other proteins', originalCaption: 'other proteins', color: '#00aa00' }],
    originalLegendOrder: ['other proteins'],
    legendColorOverrides: { 'other proteins': '#00aa00' }
  });
  assert.deepEqual(plan.operationsByResult[0].legendFills, [
    { caption: 'other proteins', color: '#00aa00', allowMissing: false }
  ]);
});

// OV-81: Show Depth off sends Python no Depth source, so it cannot report the Depth
// row; the draft names it, and only that row may be absent (a Ghost row stays stale).
test('a Legend style on a Depth series the request left out may miss its row', () => {
  const compile = (unrequestedDepthCaptions) => compileDirectEditorMutationPlan({
    catalogAdmission: admission(),
    legendEntries: [
      { caption: 'depth', originalCaption: 'depth', color: '#7b2cbf' },
      { caption: 'Ghost', originalCaption: 'Ghost', color: '#123456' }
    ],
    originalLegendOrder: ['depth', 'Ghost'],
    legendColorOverrides: { depth: '#7b2cbf', Ghost: '#123456' },
    legendStrokeOverrides: { depth: { strokeColor: '#445566', strokeWidth: 2 } },
    unrequestedDepthCaptions
  }).operationsByResult[0];
  const requested = compile([]);
  assert.deepEqual(requested.legendFills.map(({ caption, allowMissing }) => [caption, allowMissing]), [
    ['depth', false], ['Ghost', false]
  ]);
  const hidden = compile(['depth']);
  assert.deepEqual(hidden.legendFills.map(({ caption, allowMissing }) => [caption, allowMissing]), [
    ['depth', true], ['Ghost', false]
  ]);
  assert.deepEqual(hidden.legendStrokes.map(({ caption, allowMissing }) => [caption, allowMissing]), [['depth', true]]);
});

// OV-88: one rule for the row Python is not sent: a Depth row renamed in the
// Legend is excused like an unrenamed one, its rename and the styles stored
// under the new name included.
test('a renamed Depth row the request left out may miss its row, rename and styles alike', () => {
  const compile = (unrequestedDepthCaptions) => compileDirectEditorMutationPlan({
    catalogAdmission: admission(),
    legendEntries: [
      { caption: 'Coverage', originalCaption: 'depth', color: '#7b2cbf' },
      { caption: 'Ghost name', originalCaption: 'Ghost', color: '#123456' }
    ],
    originalLegendOrder: ['depth', 'Ghost'],
    legendColorOverrides: { depth: '#7b2cbf', Ghost: '#123456' },
    legendStrokeOverrides: { depth: { strokeColor: '#445566', strokeWidth: 2 } },
    unrequestedDepthCaptions
  }).operationsByResult[0];
  const pairs = (operations, key) => operations.map((operation) => [operation[key], operation.allowMissing]);
  const requested = compile([]);
  assert.deepEqual(pairs(requested.legendRenames, 'from'), [['depth', false], ['Ghost', false]]);
  assert.deepEqual(pairs(requested.legendFills, 'caption'), [['depth', false], ['Ghost', false]]);
  const hidden = compile(['depth']);
  assert.deepEqual(pairs(hidden.legendRenames, 'from'), [['depth', true], ['Ghost', false]]);
  assert.deepEqual(pairs(hidden.legendFills, 'caption'), [['depth', true], ['Ghost', false]]);
  assert.deepEqual(pairs(hidden.legendStrokes, 'caption'), [['depth', true]]);
});

// OV-123, OV-288 (R3, PD-OI-066; Owner 2026-11-14): one rule says which
// features a Legend row's stroke reaches: the listed ones, else the named ones
// and those in the row, by the key of the row each feature is in, never by a
// color; a feature whose row is not known yet is pending.
test('a Legend row stroke reaches the listed, named, and own-row features', () => {
  const featureRows = [['f1', 'CDS'], ['f1', 'CDS'], ['f2', 'Complex I'], ['f3', 'CDS'], ['f4', null], ['f5', undefined]];
  const reach = (fields = {}) => ({ listedIds: [], namedIds: [], ...fields });
  assert.deepEqual(legendRowFeatureIds(reach(), 'CDS', featureRows), { reached: ['f1', 'f3'], pending: ['f5'] });
  assert.deepEqual(legendRowFeatureIds(reach({ namedIds: ['f4'] }), 'CDS', featureRows), { reached: ['f1', 'f3', 'f4'], pending: ['f5'] });
  assert.deepEqual(legendRowFeatureIds(reach({ listedIds: ['f2', 'f5', 'f9'] }), 'CDS', featureRows), { reached: ['f2', 'f5'], pending: [] });
  assert.deepEqual(legendRowFeatureIds(reach(), 'Complex I', featureRows), { reached: ['f2'], pending: ['f5'] });
  assert.deepEqual(legendRowFeatureIds(reach({ namedIds: ['f2'] }), null, featureRows), { reached: ['f2'], pending: [] });
  // A row the Result does not draw reaches no feature by its row, as Generate
  // draws it (OV-1987), and leaves none pending.
  assert.deepEqual(legendRowFeatureIds(reach(), null, featureRows), { reached: [], pending: [] });
});

// D-62 (OV-4370): a feature's own stroke edit wins over its Legend row's field
// by field: the row gives each feature it reaches the fields the feature's own
// edits leave unset, and none to a feature whose edits set every field the row
// sets. A row width under a popup color edit stays; so does a row color under
// a popup width edit.
test('a Legend row stroke gives each feature the fields its own stroke edit leaves unset', () => {
  const featureRows = [['f1', 'CDS'], ['f2', 'CDS'], ['f3', 'CDS'], ['f4', 'CDS'], ['f5', undefined]];
  const ownStrokes = ownStrokeFieldsOf([
    ['f1', { strokeColor: '', strokeWidth: 4 }], ['f2', { strokeColor: '#2a9d8f', strokeWidth: null }],
    ['f3', { strokeColor: '#111111' }], ['f3', { strokeWidth: 5 }], ['f5', { strokeColor: '#222222' }]
  ]);
  const reach = { listedIds: [], namedIds: [], ownStrokes };
  /** @param {{ strokeColor: string, strokeWidth: number | null }} stroke */
  const legendRowFeatureStrokes = (stroke) => legendRowsFeatureStrokes([{ reach, stroke, rowKey: 'CDS', featureRows }]);
  assert.deepEqual(legendRowFeatureStrokes({ strokeColor: '#e63946', strokeWidth: 3 }), {
    reached: [
      { renderedId: 'f1', strokeColor: '#e63946', strokeWidth: null },
      { renderedId: 'f2', strokeColor: '', strokeWidth: 3 },
      { renderedId: 'f4', strokeColor: '#e63946', strokeWidth: 3 }
    ],
    pending: [{ renderedId: 'f5', strokeColor: '', strokeWidth: 3 }]
  }, 'f3\'s two edits set both fields');
  assert.deepEqual(legendRowFeatureStrokes({ strokeColor: '', strokeWidth: 3 }).reached
    .map(({ renderedId, strokeWidth }) => [renderedId, strokeWidth]), [['f2', 3], ['f4', 3]], 'a row width under a popup color edit stays');
  assert.deepEqual(legendRowFeatureStrokes({ strokeColor: '#e63946', strokeWidth: null }).reached
    .map(({ renderedId, strokeColor }) => [renderedId, strokeColor]), [['f1', '#e63946'], ['f4', '#e63946']], 'a row color under a popup width edit stays');
  assert.deepEqual(legendRowsFeatureStrokes([{ reach: { listedIds: [], namedIds: [], ownStrokes: new Map() }, stroke: { strokeColor: '#e63946', strokeWidth: 3 }, rowKey: 'CDS', featureRows: [['f4', 'CDS']] }]).reached,
    [{ renderedId: 'f4', strokeColor: '#e63946', strokeWidth: 3 }]);
});

// OV-4370 review r1 (D-67): one rule gives a feature the stroke of several
// Legend rows together with its own fields: the rows in the compile's order,
// a later row's field winning, then the feature's own fields kept. The
// executor, Load and the feature popup read it (`legendRowsFeatureStrokes`).
test('several Legend rows give a feature their layered stroke beside the fields its own edit sets', () => {
  const ownStrokes = ownStrokeFieldsOf([['f1', { strokeColor: '#2a9d8f' }]]);
  /** @param {string} rowKey @param {{ strokeColor: string, strokeWidth: number | null }} stroke */
  const row = (rowKey, stroke) => ({ reach: { listedIds: [], namedIds: [], ownStrokes }, stroke, rowKey, featureRows: [['f1', rowKey === 'CDS' ? 'CDS' : undefined], ['f2', 'CDS']] });
  const cds = row('CDS', { strokeColor: '#e63946', strokeWidth: 3 });
  const rrna = { ...row('rRNA', { strokeColor: '', strokeWidth: 5 }), reach: { listedIds: ['f1', 'f2'], namedIds: [], ownStrokes } };
  assert.deepEqual(legendRowsFeatureStrokes([cds, rrna]), {
    reached: [{ renderedId: 'f1', strokeColor: '', strokeWidth: 5 }, { renderedId: 'f2', strokeColor: '#e63946', strokeWidth: 5 }],
    pending: []
  }, 'rRNA after CDS: its width wins; f1 keeps its own color');
  assert.deepEqual(legendRowsFeatureStrokes([rrna, cds]), {
    reached: [{ renderedId: 'f1', strokeColor: '', strokeWidth: 3 }, { renderedId: 'f2', strokeColor: '#e63946', strokeWidth: 3 }],
    pending: []
  }, 'CDS after rRNA: its width wins');
  assert.deepEqual(legendRowsFeatureStrokes([row('Ghost', { strokeColor: '#111111', strokeWidth: 2 }), rrna]), {
    reached: [{ renderedId: 'f1', strokeColor: '', strokeWidth: 5 }, { renderedId: 'f2', strokeColor: '', strokeWidth: 5 }],
    pending: [{ renderedId: 'f1', strokeColor: '', strokeWidth: 2 }]
  }, 'a row a feature may be in leaves it pending beside the row that reaches it');
});

test('a stroke on a generated Legend row gives each Result the features that keep their own stroke', () => {
  const featureB = biologicalFeatureKey('record-a', 'feature-b');
  const plan = compileDirectEditorMutationPlan({
    catalogAdmission: {
      resultNames: ['record-a.svg', 'record-b.svg'],
      renderedTargetsByOverrideKey: new Map([
        [stableKey, [{ resultIndex: 0, renderedId: 'f0001' }]],
        [featureB, [{ resultIndex: 1, renderedId: 'f0002' }]]
      ]),
      resultIndexesByRenderedId: new Map([['f0001', new Set([0])], ['f0002', new Set([1])]]),
      renderedFeaturesByResult: [
        new Map(['f0001', 'f0003', 'f0004'].map((svg_id) => [svg_id, { svg_id, type: 'CDS', fill_color: '#54bcf8' }])),
        new Map([['f0002', { svg_id: 'f0002', type: 'CDS', fill_color: '#d3d3d3' }], ['f0005', { svg_id: 'f0005', type: 'tRNA', fill_color: '#54bcf8' }]])
      ]
    },
    // f0001 keeps its own stroke; f0002 has a fill edit of its own, which leaves it in its type's row.
    featureStrokeOverrides: { [stableKey]: { strokeColor: '#2a9d8f' } },
    featureColorOverrides: { [featureB]: { color: '#54bcf8' } },
    legendEntries: [{ caption: 'CDS', originalCaption: 'CDS', color: '#54bcf8' }],
    originalLegendOrder: ['CDS'],
    legendStrokeOverrides: { CDS: { strokeColor: '#e63946', strokeWidth: 3 } }
  });
  // The executor keys each Result's features against Python's rows there; the
  // compile gives each Result the features with their own stroke and the row
  // each of its catalog features is in.
  const pythonRows = new Map([['CDS', { key: 'CDS', color: '#54bcf8' }], ['tRNA', { key: 'tRNA', color: '#54bcf8' }]]);
  assert.deepEqual(plan.operationsByResult.map(({ legendStrokes }) => legendStrokes.map(
    ({ caption, allowMissing, reach }) => ({ caption, allowMissing, ownStrokes: [...reach.ownStrokes], rows: [...reach.featureRows(pythonRows)] })
  )), [
    [{ caption: 'CDS', allowMissing: false, ownStrokes: [['f0001', { color: true, width: false }]], rows: [['f0001', 'CDS'], ['f0003', 'CDS'], ['f0004', 'CDS']] }],
    [{ caption: 'CDS', allowMissing: false, ownStrokes: [], rows: [['f0002', 'CDS'], ['f0005', 'tRNA']] }]
  ]);
});

// OV-120: a renamed row that an earlier Generate did not draw (GC off, Show
// Depth off) waits in the drawing. Each later plan renames and styles the
// generated row where a Result draws it, and may miss it elsewhere; a row the
// drawing shows or deleted is not renamed twice. A shown row stays required.
test('a renamed row an earlier Generate hid is renamed and styled where a Result draws it (OV-120)', () => {
  const dormant = { caption: 'GC percent', originalCaption: 'GC content', color: '#7b2cbf' };
  const compile = (options) => compileDirectEditorMutationPlan({
    catalogAdmission: admission(),
    legendEntries: [{ caption: 'Ghost', originalCaption: 'Ghost', color: '#123456' }],
    originalLegendOrder: ['Ghost'],
    legendColorOverrides: { 'GC content': '#7b2cbf', Ghost: '#123456' },
    legendStrokeOverrides: { 'GC content': { strokeColor: '#445566', strokeWidth: 2 } },
    dormantLegendEntries: [dormant],
    ...options
  }).operationsByResult[0];
  const waiting = compile({});
  assert.deepEqual(waiting.legendRenames.map(({ from, to, allowMissing }) => [from, to, allowMissing]),
    [['GC content', 'GC percent', true]]);
  assert.deepEqual(waiting.legendFills.map(({ caption, allowMissing }) => [caption, allowMissing]), [
    ['GC content', true], ['Ghost', false]
  ]);
  assert.deepEqual(waiting.legendStrokes.map(({ caption, allowMissing }) => [caption, allowMissing]), [['GC content', true]]);
  // Without the waiting row, its style names a caption no Result draws.
  assert.deepEqual(compile({ dormantLegendEntries: [] }).legendRenames, []);
  // Shown again, or deleted, the row is not renamed from the waiting entry.
  const shown = compile({
    legendEntries: [{ caption: 'GC percent', originalCaption: 'GC content', color: '#7b2cbf' }],
    originalLegendOrder: ['GC content']
  });
  assert.deepEqual(shown.legendRenames.map(({ from, to, allowMissing }) => [from, to, allowMissing]),
    [['GC content', 'GC percent', false]]);
  const deleted = compile({
    deletedLegendEntries: [{ caption: 'GC content', originalCaption: 'GC content', color: '#a1a1a1' }],
    originalLegendOrder: ['Ghost', 'GC content']
  });
  assert.deepEqual(deleted.legendRenames, []);
});

// D-41 (OV-300): a feature fill override is read with the Default colors (-d)
// domain of `normalizeDefaultColor`: a name becomes its table hex, `none` and
// `transparent` lower-case, hex and rgb()/hsl() stay as written, and anything
// else fails with the same message as before.
test('a feature fill override is read with the Default colors domain (D-41, OV-300)', () => {
  const fill = (color) => compileDirectEditorMutationPlan({
    catalogAdmission: admission(),
    featureColorOverrides: { [stableKey]: { color, caption: 'edited' } }
  }).operationsByResult[0].featureFills.map((operation) => operation.color);
  assert.deepEqual(fill('Red'), ['#FF0000']);
  assert.deepEqual(fill('NONE'), ['none']);
  assert.deepEqual(fill('#AABBCC'), ['#AABBCC']);
  assert.deepEqual(fill('rgb(1,2,3)'), ['rgb(1,2,3)']);
  assert.deepEqual(fill('rgb(1e2 0 0)'), ['rgb(1e2 0 0)']);
  for (const color of ['buttonface', 'rgb(1/2/3)']) {
    assert.throws(() => fill(color), { message: 'Invalid feature fill override in the committed editor state.' }, color);
  }
});

// Python draws a palette color only CairoSVG reads as written in the
// spelling a browser draws; the live compile reads both as one paint,
// so it writes nothing over the fill Python drew, and an edit to another
// paint is written (the executor spells it as Python does).
test('a live palette color only CairoSVG reads as written is the fill Python drew in a browser spelling', () => {
  const fills = (paletteColor, pythonFill) => compileDirectEditorMutationPlan({
    catalogAdmission: { ...admission(), renderedFeaturesByResult: [new Map([['f0001', { type: 'CDS', fill_color: pythonFill }]])] },
    livePreview: { drawnTracks: [], domains: ['featureFills'], paletteColors: { CDS: paletteColor }, drawnContext: null, features: [] }
  }).operationsByResult[0].featureFills.map(({ color }) => color);
  assert.deepEqual(fills('rgb(50%, 128, 128)', 'rgb(127.5, 128, 128)'), []);
  assert.deepEqual(fills('rgba(50%, 128, 128, 50%)', 'rgba(127.5, 128, 128, 0.5)'), []);
  assert.deepEqual(fills('rgba(50%, 128, 128, 50%)', '#94a3b8'), ['rgba(50%, 128, 128, 50%)']);
});

// U3a A2a: a live fill or stroke of a renamed row addresses Python's key,
// which the executor's Legend index keeps for the row (A1); no shown caption
// rides along.
test('a live Legend fill and stroke of a renamed row address Python\'s key only', () => {
  const operations = compileDirectEditorMutationPlan({
    catalogAdmission: admission(),
    legendEntries: [{ caption: 'Proteins', originalCaption: 'CDS', color: '#aaaaaa' }],
    originalLegendOrder: ['CDS', 'tRNA'],
    legendColorOverrides: { CDS: '#ff0000' },
    legendStrokeOverrides: { CDS: { strokeColor: '#00ff00' } },
    livePreview: { drawnTracks: [], domains: ['legendFills', 'featureStrokes', 'legendStrokes'], paletteColors: { tRNA: '#0000ff' } }
  }).operationsByResult[0];
  assert.deepEqual(operations.legendFills.map(({ caption, color }) => [caption, color]), [['CDS', '#ff0000'], ['tRNA', '#0000ff']]);
  assert.deepEqual(operations.legendStrokes.map(({ caption }) => caption), ['CDS']);
  assert.doesNotMatch(JSON.stringify(operations), /renamedCaption/);
});

// U3a A2a (gaps 1 and 2): a rule commit shows its new row where the displayed
// Result lacks it and retires the row of a removed rule at once; Python draws
// both at the next Generate, which compiles neither.
test('a rule commit\'s Legend rows show once on the displayed Result and never at Generate', () => {
  const intent = {
    catalogAdmission: admission(),
    legendEntries: [
      { caption: 'CDS', originalCaption: 'CDS', color: '#aaaaaa' },
      { caption: 'Rule', originalCaption: 'Rule', color: '#123456' }
    ],
    originalLegendOrder: ['CDS', 'Old'],
    manualSpecificRules: [{ feat: 'CDS', qual: 'gene', val: 'a', cap: 'Rule', color: '#123456' }],
    addedLegendCaptions: new Set(['Rule'])
  };
  const ruleRows = { add: [{ caption: 'Rule', color: '#123456', before: 'Old' }], retire: ['Old'] };
  const live = compileDirectEditorMutationPlan({
    ...intent,
    livePreview: { domains: ['legendRenames', 'legendDeletes', 'legendAdds', 'legendOrder'], ruleRows, drawnTracks: [] }
  }).operationsByResult[0];
  assert.deepEqual(live.legendAdds, [{ caption: 'Rule', color: '#123456', xPos: null, yPos: null, ifAbsent: true, before: 'Old' }]);
  assert.deepEqual(live.legendDeletes, [{ caption: 'Old', allowMissing: true, retire: true }]);
  assert.deepEqual(live.legendOrder, [], 'the list keeps the default order');
  // Python's answer in the default order, when it moves a listed row, is shown at once too.
  const ordered = compileDirectEditorMutationPlan({
    ...intent,
    livePreview: { domains: ['legendOrder'], ruleRows: { ...ruleRows, order: ['Rule', 'CDS'] }, drawnTracks: [] }
  }).operationsByResult[0];
  assert.deepEqual(ordered.legendOrder.map(({ captions }) => [...captions]), [['Rule', 'CDS']]);
  const generated = compileDirectEditorMutationPlan(intent).operationsByResult[0];
  assert.deepEqual([generated.legendAdds, generated.legendDeletes, generated.legendOrder], [[], [], []]);
});

// PD-OI-104 scenario revision 5: a hidden drawn track leaves the Result
// through the live redraw, which draws no Legend row for it, so the live
// compile deletes no track row of its own: it compiles what Generate does.
test('the live compile deletes no Legend row of a drawn track: the live redraw leaves it out', () => {
  const intent = {
    catalogAdmission: admission(),
    legendEntries: [{ caption: 'CDS', originalCaption: 'CDS', color: '#aaaaaa' }],
    deletedLegendEntries: [{ caption: 'Gone', originalCaption: 'Gone' }],
    originalLegendOrder: ['CDS', 'depth', 'Gone']
  };
  const live = compileDirectEditorMutationPlan({
    ...intent,
    livePreview: { domains: ['legendRenames', 'legendDeletes', 'legendAdds', 'legendOrder'], drawnTracks: [] }
  }).operationsByResult[0];
  const generated = compileDirectEditorMutationPlan(intent).operationsByResult[0];
  assert.deepEqual(live.legendDeletes, [{ caption: 'Gone', allowMissing: true }]);
  assert.deepEqual(live.legendDeletes, generated.legendDeletes);
});

// OV-4482: a Generate while Result 1 of a batch is shown replays the edited order on every Result. A row only
// Result 0 draws, which the user moved to the top there, keeps that place: the replay is the order the request sends
// Python (`editedLegendRowOrder`), not Result 1's list with Result 0's own rows last.
test('OV-4482: the replayed order keeps the place of a row only another Result of a batch draws', async () => {
  const listed = ['CDS', 'tRNA', 'GC content'];
  const intent = {
    catalogAdmission: { ...admission(), resultNames: ['a.svg', 'b.svg'], renderedFeaturesByResult: [new Map(), new Map()] },
    legendEntries: listed.map((key) => ({ caption: key, originalCaption: key, color: '#aaaaaa' })),
    originalLegendOrder: listed,
    legendOrderEdited: true
  };
  const pythonRowKeys = ['other proteins', 'codon start two', ...listed];
  const plan = compileDirectEditorMutationPlan({ ...intent, pythonRowKeys });
  const replayed = ['other proteins', 'codon start two', ...listed];
  assert.deepEqual(plan.operationsByResult.map(({ legendOrder }) => legendOrder.map(({ captions }) => [...captions])),
    [[replayed], [replayed]], 'each Result replays the order the request sends');
  assert.deepEqual(replayed, editedLegendRowOrder(listed, { pythonRowKeys, originalLegendOrder: listed }));

  const { installSvgDom } = await import('../../tools/svg-dom.mjs');
  installSvgDom();
  const entry = (key, y) => `<g data-legend-key="${key}" transform="translate(0, ${y})"><path/><text/></g>`;
  // Result 0 as Python drew it from the request's order: the moved row first.
  const drawn = ['other proteins', 'codon start two', 'tRNA', 'GC content'];
  const svg = new DOMParser().parseFromString(
    `<svg viewBox="0 0 100 100"><g id="legend"><g id="feature_legend">${drawn.map((key, row) => entry(key, row * 20)).join('')}</g></g></svg>`
  ).documentElement;
  orderLegendEntries(svg.querySelector('#feature_legend'), plan.operationsByResult[0].legendOrder[0].captions);
  assert.deepEqual(svg.querySelectorAll('g[data-legend-key]').map((row) => [row.getAttribute('data-legend-key'), row.getAttribute('transform')]),
    drawn.map((key, row) => [key, `translate(0, ${row * 20})`]), 'Result 0 keeps the order Python drew');

  // A single Result, or a drawing without the keys of other Results, replays its list as before.
  assert.deepEqual(compileDirectEditorMutationPlan(intent).operationsByResult[0].legendOrder.map(({ captions }) => [...captions]), [listed]);
});

// PR 3 (D-25): the Legend stores, an editor row's addition, and the order
// address each row by its key, never by the name it shows, so two rows of one
// name keep their own edits, live and at Generate.
test('two rows of one name keep their own Legend edits: fills, strokes, additions, and the order go by row key', async () => {
  const legendEntries = [
    { caption: 'GC skew', originalCaption: 'GC content', color: '#aaaaaa' },
    { caption: 'Own', originalCaption: 'Mine', color: '#333333' },
    { caption: 'GC skew', originalCaption: 'GC skew', color: '#bbbbbb' }
  ];
  const operations = compileDirectEditorMutationPlan({
    catalogAdmission: admission(),
    legendEntries,
    originalLegendOrder: ['GC skew', 'GC content'],
    legendOrderEdited: true,
    legendColorOverrides: { 'GC content': '#ff0000', 'GC skew': '#0000ff', Mine: '#00ff00' },
    legendStrokeOverrides: { 'GC content': { strokeColor: '#123456' } }
  }).operationsByResult[0];
  assert.deepEqual(operations.legendRenames, [{ from: 'GC content', to: 'GC skew', allowMissing: false }]);
  assert.deepEqual(operations.legendAdds, [{ caption: 'Mine', name: 'Own', color: '#333333', xPos: null, yPos: null }],
    'an editor row is added under its key, with its name');
  assert.deepEqual(operations.legendFills.map(({ caption, color }) => [caption, color]),
    [['GC content', '#ff0000'], ['GC skew', '#0000ff'], ['Mine', '#00ff00']]);
  assert.deepEqual(operations.legendStrokes.map(({ caption }) => caption), ['GC content']);
  assert.deepEqual(operations.legendOrder.map(({ captions }) => [...captions]), [['GC content', 'Mine', 'GC skew']]);

  const { installSvgDom } = await import('../../tools/svg-dom.mjs');
  const { reconcileMountedResult } = await import('../../gbdraw/web/js/services/svg-result-ingestion.js');
  installSvgDom();
  const entry = (key, fill, y) => `<g data-legend-key="${key}"><path fill="${fill}" transform="translate(0, ${y})"/><text transform="translate(22, ${y})"/></g>`;
  const svg = new DOMParser().parseFromString(
    `<svg viewBox="0 0 100 100"><g id="legend"><g id="feature_legend">${entry('GC skew', '#bbbbbb', 7)}${entry('GC content', '#aaaaaa', 31)}</g></g></svg>`
  ).documentElement;
  // (The fake DOM clones no row: the editor row's addition is left out here.)
  reconcileMountedResult(svg, {
    ...operations, legendAdds: [], legendFills: operations.legendFills.filter(({ caption }) => caption !== 'Mine')
  });
  const rows = svg.querySelectorAll('g[data-legend-key]').map((row) => [
    row.getAttribute('data-gbdraw-base-data-legend-key') || row.getAttribute('data-legend-key'),
    row.querySelector('path').getAttribute('fill'), row.querySelector('text').getAttribute('transform'), row.querySelector('text').textContent
  ]);
  assert.deepEqual(rows, [
    ['GC content', '#ff0000', 'translate(22, 7)', 'GC skew (1)'],
    ['GC skew', '#0000ff', 'translate(22, 31)', 'GC skew (2)']
  ], 'each row takes its own fill and its place in the order');
});

// OV-4940 (RV10g F6): a rename keyed by a name lands on a rule row by the name the row has where it is drawn, its
// rule's caption (D-106), not by the name Python wrote under an earlier caption. A batch draws rule A's row as "tRNA"
// in Result 1; the rule is renamed "Q" there, and the tRNA row of Result 2 is renamed "Y" (dormant in Result 1).
// Generate draws "Q" in Result 1 (Python lands "tRNA" on no row there); the live figure draws "Q" too.
test('a rename keyed by a name lands on a rule row by its rule\'s caption on the live figure, as Generate draws it', async () => {
  const { installSvgDom } = await import('../../tools/svg-dom.mjs');
  const { reconcileMountedResult } = await import('../../gbdraw/web/js/services/svg-result-ingestion.js');
  const { legendRowName, pythonLegendRows } = await import('../../gbdraw/web/js/services/legend-svg.js');
  installSvgDom();
  const key = 'rule:["CDS","product","^A$"]';
  const svg = new DOMParser().parseFromString(`<svg viewBox="0 0 100 100"><g id="legend"><g id="feature_legend"><g data-legend-key='${key}' data-legend-name="tRNA"><path fill="#ff0000" transform="translate(0, 7)"/><text transform="translate(22, 7)">tRNA</text></g><g data-legend-key="other proteins"><path fill="#94a3b8" transform="translate(0, 31)"/><text transform="translate(22, 31)">other proteins</text></g></g></g></svg>`).documentElement;
  const { operationsByResult } = compileDirectEditorMutationPlan({
    catalogAdmission: admission(),
    manualSpecificRules: [{ feat: 'CDS', qual: 'product', val: '^A$', color: '#ff0000', cap: 'Q' }],
    legendEntries: [
      { caption: key, originalCaption: key, color: '#ff0000' },
      { caption: 'other proteins', originalCaption: 'other proteins', color: '#94a3b8' }
    ],
    dormantLegendEntries: [{ caption: 'Y', originalCaption: 'tRNA', color: '#123456' }],
    originalLegendOrder: [key, 'other proteins'],
    livePreview: {
      drawnTracks: [], domains: ['legendRenames', 'legendDeletes', 'legendAdds', 'legendOrder'], paletteColors: {}, drawnContext: null,
      features: [], pythonRows: pythonLegendRows(svg)
    }
  });
  reconcileMountedResult(svg, operationsByResult[0]);
  const row = svg.querySelector('#feature_legend > g');
  assert.deepEqual([legendRowName(row), row.querySelector('text').textContent], ['Q', 'Q'],
    'the rule row is drawn as its rule\'s caption, as Generate draws it');
});

// OV-4943 (D-117): every Legend edit keyed by a name lands on a rule row by the name the next Generate writes the row
// with, its rule's caption, on the live figure as at Generate; never by the name Python wrote under an earlier caption.
// Python drew rule A's row as "tRNA" (its caption at the last Generate); the rule is now captioned "Q", and the edits
// name the tRNA type row, which this Result does not draw. Generate draws the rule row "Q", shown, in its rule's
// color, unstroked, after "other proteins" where the order asks it (Python lands "tRNA" on no row). The live
// preview reads the displayed Result's rows as the app does (`displayedLegendRowContext`).
describe('OV-4943: a Legend edit keyed by a name lands on a rule row by its rule\'s caption, live as at Generate', () => {
  const key = 'rule:["CDS","product","^A$"]';
  const listed = [{ caption: key, originalCaption: key, color: '#ff0000' }, { caption: 'other proteins', originalCaption: 'other proteins', color: '#94a3b8' }];
  const tRNA = { caption: 'tRNA', originalCaption: 'tRNA', color: '#123456' };
  // The rule row and "other proteins" of the displayed Result as Python drew them, after the live edits `edits`.
  const liveRows = async (edits, { color = '#ff0000' } = {}) => {
    const { installSvgDom } = await import('../../tools/svg-dom.mjs');
    const { reconcileMountedResult } = await import('../../gbdraw/web/js/services/svg-result-ingestion.js');
    const { displayedLegendRowContext } = await import('../../gbdraw/web/js/services/feature-visibility.js');
    installSvgDom();
    const svg = new DOMParser().parseFromString(`<svg viewBox="0 0 100 100"><g id="legend"><g id="feature_legend"><g data-legend-key='${key}' data-legend-name="tRNA"><path fill="#ff0000" transform="translate(0, 7)"/><text transform="translate(22, 7)">tRNA</text></g><g data-legend-key="other proteins"><path fill="#94a3b8" transform="translate(0, 31)"/><text transform="translate(22, 31)">other proteins</text></g></g></g></svg>`).documentElement;
    const rules = [{ feat: 'CDS', qual: 'product', val: '^A$', color, cap: 'Q' }];
    const originalLegendOrder = [key, 'other proteins', 'tRNA'];
    const state = {
      svgContainer: { value: { querySelector: () => svg } }, originalLegendOrder: { value: originalLegendOrder },
      // A drawn CDS whose rule match is not known yet: the rule colors its row (`draftLegendRowColors`).
      extractedFeatures: { value: [{ type: 'CDS', svg_id: 'f1', fill_color: '#ff0000', qualifiers: {} }] }, displayedResultMetadata: () => null
    };
    const { pythonRows, features, sharedLegendKeys } = displayedLegendRowContext(state, { manualSpecificRules: rules });
    const { operationsByResult } = compileDirectEditorMutationPlan({
      catalogAdmission: admission(), manualSpecificRules: rules, legendEntries: listed, originalLegendOrder, ...edits,
      livePreview: {
        drawnTracks: [], domains: ['legendRenames', 'legendDeletes', 'legendAdds', 'legendOrder', 'legendFills', 'legendStrokes'],
        paletteColors: {}, drawnContext: null, pythonRows, features, sharedLegendKeys
      }
    });
    reconcileMountedResult(svg, operationsByResult[0]);
    return svg.querySelectorAll('#feature_legend > g').map((row) => [row.getAttribute('data-legend-key'), row.getAttribute('display'),
      row.querySelector('path').getAttribute('fill'), row.querySelector('path').getAttribute('stroke'), row.querySelector('text').textContent]);
  };
  const ruleRow = (fill = '#ff0000') => [key, null, fill, null, 'Q'];
  const otherRow = ['other proteins', null, '#94a3b8', null, 'other proteins'];

  test('a hide of the name the rule row had hides no row', async () => {
    assert.deepEqual(await liveRows({ deletedLegendEntries: [tRNA] }), [ruleRow(), otherRow]);
  });
  test('a Legend color of the name the rule row had colors no row', async () => {
    assert.deepEqual(await liveRows({ dormantLegendEntries: [tRNA], legendColorOverrides: { tRNA: '#00ff00' } }), [ruleRow(), otherRow]);
  });
  test('a Legend stroke of the name the rule row had strokes no row', async () => {
    assert.deepEqual(await liveRows({ dormantLegendEntries: [tRNA], legendStrokeOverrides: { tRNA: { strokeColor: '#00ff00', strokeWidth: 2 } } }),
      [ruleRow(), otherRow]);
  });
  test('an order of the name the rule row had moves no row', async () => {
    assert.deepEqual(await liveRows({ legendOrderEdited: true, legendEntries: [tRNA, listed[1], listed[0]] }), [otherRow, ruleRow()]);
  });
  // The compile's own fill of the rule row (its rule's new color) is sent: no user fill lands on the row.
  test('a rule\'s new color shows on its row beside a Legend color of the name the row had', async () => {
    assert.deepEqual(await liveRows({ dormantLegendEntries: [tRNA], legendColorOverrides: { tRNA: '#00ff00' } }, { color: '#0000ff' }),
      [ruleRow('#0000ff'), otherRow]);
  });
});

// The Legend panel's readers of a row, the rows' colors and the Legend item popup read one Legend row context per
// change of what it reads (`createShownLegendRowContext`), not one per row: a pass over the rows builds it once, a
// committed edit or a mount of the root builds it again, and a root mounted since, or another drawing, reads its own.
test('the shown Legend row context is built once per change of the mounted root', async () => {
  const { loadPageVue } = await import('./helpers/vue-runtime.mjs');
  const { installSvgDom } = await import('../../tools/svg-dom.mjs');
  const { createShownLegendRowContext } = await import('../../gbdraw/web/js/app/legend.js');
  const { legendRowRules } = await import('../../gbdraw/web/js/services/specific-color-rules.js');
  installSvgDom();
  const key = 'rule:["CDS","product","^A$"]';
  const root = (name) => new DOMParser().parseFromString(`<svg viewBox="0 0 100 100"><g id="legend"><g id="feature_legend"><g data-legend-key='${key}' data-legend-name="${name}"><path fill="#ff0000" transform="translate(0, 7)"/><text transform="translate(22, 7)">${name}</text></g></g></g></svg>`).documentElement;
  const previousWindow = globalThis.window;
  const Vue = loadPageVue();
  globalThis.window = { Vue };
  try {
    let mounted = root('Old');
    const drawing = { manualSpecificRules: [{ feat: 'CDS', qual: 'product', val: '^A$', color: '#ff0000', cap: 'Q' }] };
    const edits = Vue.shallowRef(0);
    const state = {
      svgContainer: { value: { querySelector: () => mounted } }, originalLegendOrder: { value: [key] },
      extractedFeatures: { value: [{ type: 'CDS', svg_id: 'f1', fill_color: '#ff0000', qualifiers: { product: ['A'] } }] },
      displayedResultMetadata: () => null, activeDrawing: () => drawing
    };
    const read = createShownLegendRowContext(state, [edits]);
    const shown = read(drawing);
    assert.equal(shown.pythonRows.get(key)?.name, 'Q', 'the rows by the names the next Generate writes');
    const rows = Array.from({ length: 20 }, () => read(drawing));
    assert.ok(rows.every((each) => each === shown), 'a pass over 20 rows reads one context');
    assert.deepEqual(rows.map((each) => legendRowRules(key, each).length), Array(20).fill(1));
    edits.value += 1;
    assert.notEqual(read(drawing), shown, 'a committed edit of the root builds it again');
    const edited = read(drawing);
    mounted = root('Q');
    assert.notEqual(read(drawing), edited, 'a root mounted since reads its own');
    assert.notEqual(read({ manualSpecificRules: [] }), read({ manualSpecificRules: [] }), 'another drawing reads its own');
  } finally {
    globalThis.window = previousWindow;
  }
});

// D-119: the rows by the names the next Generate writes (`nextGenerateLegendRows`) read the mounted Result's Legend
// once, also while a rule's caption has changed since the last Generate: the names pass renames the parse's rows.
test('the rows by the next Generate\'s names parse the Legend once while a rule\'s caption changed', async () => {
  const { installSvgDom } = await import('../../tools/svg-dom.mjs');
  const { displayedLegendRowContext, nextGenerateLegendRows } = await import('../../gbdraw/web/js/services/feature-visibility.js');
  const { pythonLegendRows } = await import('../../gbdraw/web/js/services/legend-svg.js');
  installSvgDom();
  const key = 'rule:["CDS","product","^A$"]';
  const svg = new DOMParser().parseFromString(`<svg viewBox="0 0 100 100"><g id="legend"><g id="feature_legend"><g data-legend-key='${key}' data-legend-name="Old"><path fill="#ff0000" transform="translate(0, 7)"/><text transform="translate(22, 7)">Old</text></g><g data-legend-key="tRNA" data-legend-name="tRNA"><path fill="#00ff00" transform="translate(0, 21)"/><text transform="translate(22, 21)">tRNA</text></g></g></g></svg>`).documentElement;
  let parses = 0;
  const byId = svg.getElementById.bind(svg);
  svg.getElementById = (id) => { if (id === 'legend') parses += 1; return byId(id); };
  const table = (cap) => ({
    rules: [{ feat: 'CDS', qual: 'product', val: '^A$', color: '#ff0000', cap }],
    features: [{ type: 'CDS', svg_id: 'f1', fill_color: '#ff0000', qualifiers: { product: ['A'] } }],
    palette: {}, originalLegendOrder: [key, 'tRNA']
  });
  const rows = nextGenerateLegendRows(svg, table('Q'));
  assert.equal(parses, 1, 'one parse while the caption changed');
  assert.equal(rows.get(key)?.name, 'Q');
  assert.deepEqual(rows.get(key), pythonLegendRows(svg, new Map([[key, 'Q']])).get(key));
  assert.deepEqual(rows.get('tRNA'), pythonLegendRows(svg).get('tRNA'));
  parses = 0;
  assert.deepEqual(nextGenerateLegendRows(svg, table('Old')), pythonLegendRows(svg));
  assert.equal(parses, 2, 'one parse for the rows of the names Python wrote, one for the reference');
  // The context's rows and its drawn rows (`drawnLegendRows`) read the one parse.
  const { features, originalLegendOrder, rules } = table('Q');
  const state = {
    svgContainer: { value: { querySelector: () => svg } }, originalLegendOrder: { value: originalLegendOrder },
    extractedFeatures: { value: features }, displayedResultMetadata: () => null
  };
  parses = 0;
  const context = displayedLegendRowContext(state, { manualSpecificRules: rules });
  assert.equal(parses, 1, 'one parse per build of the context');
  assert.equal(context.pythonRows.get(key)?.name, 'Q');
  assert.deepEqual([...context.drawnRows], [[key, key], ['tRNA', 'tRNA']]);
});
