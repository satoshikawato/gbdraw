import assert from 'node:assert/strict';
import { createFeatureVisibilityActions } from '../../gbdraw/web/js/app/feature-editor/visibility-actions.js';
import { setFeatureVisibilityOverride } from '../../gbdraw/web/js/services/feature-visibility.js';
import { createRulePreparation } from '../../gbdraw/web/js/app/rule-matching.js';
import { admitFeatureCatalog, resultCatalogFeatures } from '../../gbdraw/web/js/services/feature-catalog.js';
import { featureDrawnContext } from '../../gbdraw/web/js/services/feature-visibility.js';
import { displayedFeatureAddressing } from '../../gbdraw/web/js/services/feature-override-identity.js';
import { compileDirectEditorMutationPlan } from '../../gbdraw/web/js/app/candidate-render.js';
import { catalogRulesOver, ownCommittedRequest } from './helpers/python-evaluator.mjs';
import { withDrawings } from './helpers/drawing-state.mjs';
import { FEATURE_EDITS_SLICE } from '../../gbdraw/web/js/services/drawing/feature-edits.js';
// A feature-edits slice over a draft map, so a writer writes the map.
const editsOf = (featureOverrides, featurePlacementOverrides) => FEATURE_EDITS_SLICE.create({ featureOverrides, featurePlacementOverrides }).handle;

const ref = (value) => ({ value });
// The live projection reads Python's rule matches (R4) and the committed
// request's feature types.
const rulePreparationFor = (state) => createRulePreparation({
  state: withDrawings(state),
  committedRequest: ownCommittedRequest(),
  evaluate: catalogRulesOver(() => [...state.extractedFeatures.value, ...state.biologicalFeatures.value]),
  visibilityRules: () => state.featureVisibilityManualRules
});
const committedRequest = (selectedFeaturesSet) => () => ({ diagramOptions: { selectedFeaturesSet } });
// The root's port (R13) as it shows Feature visibility: the compile hides the
// rendered features `resolveFeatureDrawn` does not draw. `show` receives each
// rendered feature's mode and answers whether the Result changed.
const visibilityPort = (state, getCommittedRequest, show, addressing = () => displayedFeatureAddressing(
  state.extractedFeatures.value, ['one.svg'], 0
)) => ({ domains }) => {
  assert.deepEqual(domains, ['featureVisibility']);
  const catalogAdmission = addressing();
  const hidden = new Set(compileDirectEditorMutationPlan({
    catalogAdmission,
    livePreview: {
      domains,
      paletteColors: {},
      drawnTracks: [],
      drawnContext: featureDrawnContext(state.activeDrawing(), { diagramOptions: getCommittedRequest()?.diagramOptions })
    }
  }).operationsByResult[0].featureVisibility.map(({ renderedId }) => renderedId));
  return show(Object.fromEntries([...catalogAdmission.renderedFeaturesByResult[0].keys()]
    .map((renderedId) => [renderedId, hidden.has(renderedId) ? 'off' : 'on'])));
};
// Per-feature visibility is the identity row of the feature (design Q4).
const identity = (id) => ({ scope: 'circular', record_key: 'record-1', biological_feature_id: `bio-${id}` });
const modes = (overrides) => Object.fromEntries(Object.values(overrides)
  .filter((row) => row.featureVisibility !== null)
  .map((row) => [row.biologicalFeatureId.replace(/^bio-/, ''), row.featureVisibility]));
const clear = (overrides) => Object.keys(overrides).forEach((key) => delete overrides[key]);
const featureA = { svg_id: 'feature-a', type: 'CDS', label: 'A', ...identity('feature-a') };
const featureB = { svg_id: 'feature-b', type: 'CDS', label: 'B', ...identity('feature-b') };
const extractedFeatures = ref([featureA, featureB]);
const orthogroups = ref([]);
const featureVisibilityOverrides = {};
const clickedFeature = ref({ svg_id: 'feature-a', featureVisibility: 'default' });
const featureVisibilityScopeDialog = {};
const selectedResultIndex = ref(0);
const resultGenerationKey = ref('generation-1');
const appliedPreviewChanges = [];
// F-3: each visibility edit hands the feature's label to the label owner,
// through the port the composition root registers (R13).
const labelVisibilityCalls = [];

const actionState = {
  clickedFeature,
  extractedFeatures,
  orthogroups,
  featureVisibilityManualRules: [],
  featureVisibilityRules: ref([]),
  featureOverrides: featureVisibilityOverrides,
  featureVisibilityScopeDialog,
  resultGenerationKey,
  results: ref([{ name: 'one.svg', content: '<svg></svg>' }]),
  selectedResultIndex,
  // The fixture is its own drawing (withDrawings), so `mode` is the drawing's, as the visibility actions read it.
  biologicalFeatures: ref([]), svgResultIdentity: ref(null), mode: 'circular',
  svgContainer: ref({
    querySelector: (selector) => (selector === 'svg' ? {} : null)
  }),
  labelReflowProcessing: ref(false),
  errorLog: ref(null),
  labelReflowLastError: ref(null),
  manualSpecificRules: [], legendEntries: ref([]), legendColorOverrides: {}, legendStrokeOverrides: {}, featureColorOverrides: {}
};
const actions = createFeatureVisibilityActions({
  state: withDrawings(actionState),
  prepareDrawnRuleMatches: rulePreparationFor(actionState).prepareDrawn,
  getCommittedRequest: committedRequest(['CDS']),
  showEditorIntent: visibilityPort(actionState, committedRequest(['CDS']), (modes) => {
    appliedPreviewChanges.push(modes);
    return true;
  }),
  ports: {
    applyFeatureVisibilityToLabels: (options = {}) => {
      labelVisibilityCalls.push(options.reflow !== false);
      return true;
    }
  },
  selectResult: (index) => {
    selectedResultIndex.value = index;
    return true;
  }
});

const command = actions.buildSelectedFeaturesVisibilityCommand([featureA, featureB], 'off');
assert.ok(command);
assert.equal(await command.apply(), true);
assert.deepEqual(modes(featureVisibilityOverrides), {
  'feature-a': 'off',
  'feature-b': 'off'
});
assert.equal(appliedPreviewChanges.length, 1);
assert.deepEqual(appliedPreviewChanges[0], { 'feature-a': 'off', 'feature-b': 'off' });

assert.equal(await command.revert(), true);
assert.deepEqual(featureVisibilityOverrides, {});
assert.equal(appliedPreviewChanges.length, 2);
assert.deepEqual(labelVisibilityCalls, [
  true,
  true
]);
assert.deepEqual(appliedPreviewChanges[1], { 'feature-a': 'on', 'feature-b': 'on' });

assert.equal(actions.setFeatureVisibility(featureA, 'off', {
  triggerReflow: false,
  scope: { id: 'feature' }
}), true);
assert.equal(modes(featureVisibilityOverrides)['feature-a'], 'off');
assert.equal(appliedPreviewChanges.length, 3);
assert.deepEqual(labelVisibilityCalls.at(-1), false,
  'the label follows the feature even when the caller declines the reflow');
assert.deepEqual(appliedPreviewChanges[2], { 'feature-a': 'off', 'feature-b': 'on' });
clear(featureVisibilityOverrides);

const sourceIdFeature = {
  svg_id: 'feature-source-id',
  type: 'CDS',
  proteinId: 'h_aaaaaaaaaaaaaaaaaaaaaaaaaa',
  sourceProteinId: 'WP_012345678.1'
};
clickedFeature.value = {
  svg_id: sourceIdFeature.svg_id,
  featureVisibility: 'default',
  feat: sourceIdFeature
};
await actions.updateClickedFeatureVisibility('off');
assert.equal(featureVisibilityScopeDialog.show, true);
assert.ok(featureVisibilityScopeDialog.scopes.some((scope) => (
  scope.id === 'protein_id' &&
  scope.value === 'WP_012345678.1' &&
  scope.label === 'Exact protein ID: WP_012345678.1'
)));
assert.ok(featureVisibilityScopeDialog.scopes.every((scope) => !scope.label.includes('h_')));

const runtimeOnlyFeature = {
  svg_id: 'feature-runtime-only',
  type: 'CDS',
  proteinId: 'h_bbbbbbbbbbbbbbbbbbbbbbbbbb'
};
clickedFeature.value = {
  svg_id: runtimeOnlyFeature.svg_id,
  featureVisibility: 'default',
  feat: runtimeOnlyFeature
};
featureVisibilityScopeDialog.show = false;
await actions.updateClickedFeatureVisibility('off');
assert.equal(featureVisibilityScopeDialog.show, false);
clear(featureVisibilityOverrides);

const reversedFeature = {
  svg_id: 'display-feature_record_3',
  stable_feature_id: 'source-feature',
  record_idx: 2,
  type: 'CDS',
  orthogroupId: 'og_reverse'
};
const groupedFeature = {
  svg_id: 'grouped-feature_record_1',
  stable_feature_id: 'grouped-source-feature',
  record_idx: 0,
  type: 'CDS',
  orthogroupId: 'og_reverse'
};
extractedFeatures.value.push(reversedFeature, groupedFeature);
orthogroups.value = [{
  id: 'og_reverse',
  members: [
    {
      recordIndex: 2,
      featureSvgId: 'source-feature',
      stableFeatureSvgId: 'source-feature',
      renderedFeatureSvgId: 'display-feature_record_3'
    },
    {
      recordIndex: 0,
      featureSvgId: 'grouped-source-feature',
      stableFeatureSvgId: 'grouped-source-feature',
      renderedFeatureSvgId: 'grouped-feature_record_1'
    }
  ]
}];
clickedFeature.value = {
  svg_id: reversedFeature.svg_id,
  featureVisibility: 'default',
  feat: reversedFeature
};
await actions.updateClickedFeatureVisibility('off');
const reversedGroupScope = featureVisibilityScopeDialog.scopes.find((scope) => scope.id === 'orthogroup');
assert.ok(reversedGroupScope);
assert.deepEqual(
  reversedGroupScope.features.map((feature) => feature.svg_id),
  ['display-feature_record_3', 'grouped-feature_record_1']
);

const strictTrigger = {
  svg_id: 'strict-trigger-rendered',
  stable_feature_id: 'strict-trigger-source',
  record_idx: 2,
  type: 'CDS',
  orthogroupId: 'og_strict'
};
const wrongRecordFeature = {
  svg_id: 'shared-rendered',
  stable_feature_id: 'shared-source',
  record_idx: 0,
  type: 'CDS',
  orthogroupId: 'og_strict'
};
extractedFeatures.value = [strictTrigger, wrongRecordFeature];
orthogroups.value = [{
  id: 'og_strict',
  members: [
    {
      recordIndex: 2,
      featureSvgId: 'strict-trigger-source',
      stableFeatureSvgId: 'strict-trigger-source',
      renderedFeatureSvgId: 'strict-trigger-rendered'
    },
    {
      recordIndex: 1,
      featureSvgId: 'shared-source',
      stableFeatureSvgId: 'shared-source',
      renderedFeatureSvgId: 'shared-rendered'
    }
  ]
}];
clickedFeature.value = {
  svg_id: strictTrigger.svg_id,
  featureVisibility: 'default',
  feat: strictTrigger
};
featureVisibilityScopeDialog.show = false;
featureVisibilityScopeDialog.scopes = [];
await actions.updateClickedFeatureVisibility('off');
assert.equal(featureVisibilityScopeDialog.show, false);
clear(featureVisibilityOverrides);

const duplicateA = {
  svg_id: 'duplicate-rendered',
  stable_feature_id: 'duplicate-source',
  record_idx: 1,
  type: 'CDS',
  orthogroupId: 'og_strict'
};
const duplicateB = { ...duplicateA, label: 'duplicate metadata row' };
extractedFeatures.value = [strictTrigger, duplicateA, duplicateB];
orthogroups.value[0].members[1] = {
  recordIndex: 1,
  featureSvgId: 'duplicate-source',
  stableFeatureSvgId: 'duplicate-source',
  renderedFeatureSvgId: 'duplicate-rendered'
};
featureVisibilityScopeDialog.show = false;
featureVisibilityScopeDialog.scopes = [];
await actions.updateClickedFeatureVisibility('off');
assert.equal(featureVisibilityScopeDialog.show, false);
clear(featureVisibilityOverrides);

extractedFeatures.value = [strictTrigger, duplicateA];
orthogroups.value = [orthogroups.value[0], { ...orthogroups.value[0] }];
featureVisibilityScopeDialog.show = false;
featureVisibilityScopeDialog.scopes = [];
await actions.updateClickedFeatureVisibility('off');
assert.equal(featureVisibilityScopeDialog.show, false);
clear(featureVisibilityOverrides);

const previewChangeCountBeforeStaleApply = appliedPreviewChanges.length;
resultGenerationKey.value = 'generation-2';
assert.equal(await command.apply(), false);
assert.deepEqual(featureVisibilityOverrides, {});
assert.equal(appliedPreviewChanges.length, previewChangeCountBeforeStaleApply);

// FE-04: an Exact product hide is committed as an editor qualifier rule. The
// projection that History runs after Undo/Redo resolves it with the action's
// resolver (Python's matches), so the feature stays hidden. R-2: every rule,
// also one typed in the Features panel or loaded from a TSV, hides live as
// Generate hides.
{
  const nd1 = { svg_id: 'nd1', type: 'CDS', qualifiers: { product: ['NADH dehydrogenase subunit 1'] }, ...identity('nd1') };
  const nd1Case = {
    svg_id: 'nd1-case', type: 'CDS', qualifiers: { product: ['nadh DEHYDROGENASE subunit 1'] }, ...identity('nd1-case')
  };
  const nd2 = { svg_id: 'nd2', type: 'CDS', qualifiers: { product: ['NADH dehydrogenase subunit 2'] }, ...identity('nd2') };
  const geneRna = {
    svg_id: 'nd1-rna', type: 'tRNA', qualifiers: { product: ['NADH dehydrogenase subunit 1'] }, ...identity('nd1-rna')
  };
  const manualRules = [];
  const overrides = {};
  const reconciled = [];
  const scopeDialog = {};
  const productState = {
    clickedFeature: ref({ svg_id: nd1.svg_id, featureVisibility: 'default', feat: nd1 }),
    extractedFeatures: ref([nd1, nd1Case, nd2, geneRna]),
    orthogroups: ref([]),
    featureVisibilityManualRules: manualRules,
    featureVisibilityRules: ref([]),
    featureOverrides: overrides,
    featureVisibilityScopeDialog: scopeDialog,
    resultGenerationKey: ref('generation-1'),
    results: ref([{ name: 'one.svg', content: '<svg></svg>' }]),
    selectedResultIndex: ref(0),
    biologicalFeatures: ref([]), svgResultIdentity: ref(null), mode: 'circular',
    svgContainer: ref({ querySelector: (selector) => (selector === 'svg' ? {} : null) }),
    labelReflowProcessing: ref(false),
    errorLog: ref(null),
    labelReflowLastError: ref(null),
    manualSpecificRules: [], legendEntries: ref([]), legendColorOverrides: {}, legendStrokeOverrides: {}, featureColorOverrides: {}
  };
  const productPreparation = rulePreparationFor(productState);
  const productActions = createFeatureVisibilityActions({
    state: withDrawings(productState),
    prepareDrawnRuleMatches: productPreparation.prepareDrawn,
    getCommittedRequest: committedRequest(['CDS', 'tRNA']),
    showEditorIntent: visibilityPort(productState, committedRequest(['CDS', 'tRNA']), (modes) => {
      reconciled.push(modes);
      return true;
    }),
    ports: { applyFeatureVisibilityToLabels: () => true },
    selectResult: () => true
  });
  await productActions.updateClickedFeatureVisibility('off');
  assert.equal(scopeDialog.show, true);
  assert.equal(await productActions.handleFeatureVisibilityScopeChoice('product'), true);
  const hidden = { nd1: 'off', 'nd1-case': 'off', nd2: 'on', 'nd1-rna': 'on' };
  assert.deepEqual(reconciled.at(-1), hidden);
  assert.equal(manualRules.length, 1);
  assert.equal(await productActions.projectFeatureVisibility(), true);
  assert.deepEqual(reconciled.at(-1), hidden);
  setFeatureVisibilityOverride(editsOf(overrides), nd1Case, 'on');
  await productActions.projectFeatureVisibility();
  assert.equal(reconciled.at(-1)['nd1-case'], 'on', 'a per-feature override takes precedence');
  clear(overrides);
  manualRules.splice(0, manualRules.length, {
    ...manualRules[0], source: 'file', recordId: '*', featureType: '*', qualifier: 'Product', value: 'subunit 2$'
  });
  assert.equal(await productPreparation.prepareDrawn(), true);
  await productActions.projectFeatureVisibility();
  assert.deepEqual(reconciled.at(-1), { nd1: 'on', 'nd1-case': 'on', nd2: 'off', 'nd1-rna': 'on' },
    'a loaded rule hides live as Generate does');
}

// OV-19 (PD-OI-066, R10): every Features panel rule edit is one transition
// that writes the rules and projects them onto the displayed Result as
// Generate draws them. A table Generate rejects stays in the draft, changes
// nothing, and reports Generate's error until an edit leaves a table Generate
// accepts.
{
  const fl1 = { svg_id: 'fl1', type: 'CDS', qualifiers: { locus_tag: ['FL1'] }, ...identity('fl1') };
  const fl2 = { svg_id: 'fl2', type: 'CDS', qualifiers: { locus_tag: ['FL2'] }, ...identity('fl2') };
  const rules = [];
  const shown = { fl1: 'on', fl2: 'on' };
  const labelProjections = [];
  const panelState = {
    clickedFeature: ref(null),
    extractedFeatures: ref([fl1, fl2]),
    orthogroups: ref([]),
    featureVisibilityManualRules: rules,
    featureVisibilityRules: ref([]),
    featureOverrides: {},
    featureVisibilityScopeDialog: {},
    resultGenerationKey: ref('generation-1'),
    results: ref([{ name: 'one.svg', content: '<svg></svg>' }]),
    selectedResultIndex: ref(0),
    biologicalFeatures: ref([]), svgResultIdentity: ref(null), mode: 'circular',
    svgContainer: ref({ querySelector: (selector) => (selector === 'svg' ? {} : null) }),
    labelReflowProcessing: ref(false),
    errorLog: ref(null),
    labelReflowLastError: ref(null),
    manualSpecificRules: [], legendEntries: ref([]), legendColorOverrides: {}, legendStrokeOverrides: {}, featureColorOverrides: {}
  };
  const panel = createFeatureVisibilityActions({
    state: withDrawings(panelState),
    prepareDrawnRuleMatches: rulePreparationFor(panelState).prepareDrawn,
    getCommittedRequest: committedRequest(['CDS']),
    showEditorIntent: visibilityPort(panelState, committedRequest(['CDS']), (modes) => Object.entries(modes)
      .reduce((changed, [featureId, mode]) => {
        if (shown[featureId] === mode) return changed;
        shown[featureId] = mode;
        return true;
      }, false)),
    ports: { applyFeatureVisibilityToLabels: (options) => labelProjections.push(options) },
    selectResult: () => true
  });
  const field = (index, name, value) => panel.setFeatureVisibilityRuleField(index, name, value);

  await panel.addFeatureVisibilityRule();
  await field(0, 'qualifier', 'locus_tag');
  assert.deepEqual(shown, { fl1: 'on', fl2: 'on' }, 'a rule without a value is not in the request');
  await field(0, 'value', '^fl1$');
  assert.deepEqual(shown, { fl1: 'off', fl2: 'on' }, 'a rule edit hides live');
  assert.deepEqual(labelProjections, [{ rerender: false }], 'the labels follow the features the edit hides');
  await field(0, 'action', 'show');
  assert.deepEqual(shown, { fl1: 'on', fl2: 'on' });
  await panel.addFeatureVisibilityRule();
  await field(1, 'qualifier', 'locus_tag');
  await field(1, 'value', '^fl');
  assert.deepEqual(shown, { fl1: 'on', fl2: 'off' }, 'the first matching rule decides');
  await panel.moveFeatureVisibilityRuleUp(1);
  assert.deepEqual(rules.map((rule) => rule.value), ['^fl', '^fl1$']);
  assert.deepEqual(shown, { fl1: 'off', fl2: 'off' });

  await field(1, 'value', '^fl1(');
  assert.equal(rules[1].value, '^fl1(', 'the draft keeps a regex Generate rejects');
  assert.deepEqual(shown, { fl1: 'off', fl2: 'off' });
  assert.equal(panelState.errorLog.value?.operation, 'evaluateRules');
  await panel.removeFeatureVisibilityRule(0);
  assert.deepEqual(shown, { fl1: 'off', fl2: 'off' }, 'no edit shows a table Generate rejects');
  assert.notEqual(panelState.errorLog.value, null);
  await field(0, 'value', '^fl1$');
  assert.equal(panelState.errorLog.value, null, 'an edit that Generate accepts clears the report');
  assert.deepEqual(shown, { fl1: 'on', fl2: 'on' });

  assert.equal(await panel.removeFeatureVisibilityRule(5), false, 'an edit of no rule changes nothing');
  assert.equal(await panel.moveFeatureVisibilityRuleDown(0), false);
  assert.equal(rules.length, 1);
}

// R13, R3: the owner reaches the label owner through the one port the
// composition root registers once the label owner exists. Its projection, which
// History apply, the display of a Result, and Load Feature Edits TSV call
// through `projectMountedEditorIntent`, hands the label owner every feature it
// hides or shows (OV-35), asks for the rerender only when a History step or a
// loaded table (`rerender`) must draw a feature the Result does not draw, and
// after a loaded table (`reflow`) also places the labels. A later projection
// supersedes one that still waits for its matches.
{
  const recordFeature = (id, start) => ({
    recordKey: 'REC1', biologicalFeatureId: id, record_id: 'REC1', type: 'CDS', start, end: start + 30, strand: 1,
    anchorProfile: { precision: 'exact', operator: 'single', partOrder: 'biological', strand: '+' },
    qualifiers: { locus_tag: [id] }
  });
  // The Result draws A; B is not drawn.
  const catalog = {
    schema: 5,
    items: [{
      resultIndex: 0,
      resultName: 'result-0.svg',
      recordKeys: ['REC1'],
      biologicalFeatures: [recordFeature('A', 0), recordFeature('B', 100)],
      features: [{
        svgId: 'svg-A', recordKey: 'REC1', biologicalFeatureId: 'A', fillColor: '#000000',
        drawnSelector: { hash: 'svg-A', location: null, recordLocation: null }
      }],
      orthogroups: [],
      annotations: [],
      comparisonMatches: []
    }]
  };
  const overrides = {};
  const mounted = { 'svg-A': 'on' };
  let projections = 0;
  const follows = [];
  const portState = {
    clickedFeature: ref(null),
    extractedFeatures: ref([]),
    orthogroups: ref([]),
    featureVisibilityManualRules: [],
    featureVisibilityRules: ref([]),
    featureOverrides: overrides,
    featureVisibilityScopeDialog: {},
    featureCatalog: ref(catalog),
    resultGenerationKey: ref('generation-1'),
    results: ref([{ name: 'result-0.svg', content: '<svg />' }]),
    selectedResultIndex: ref(0),
    biologicalFeatures: ref([]), svgResultIdentity: ref(null), mode: 'circular',
    svgContainer: ref({ querySelector: (selector) => (selector === 'svg' ? {} : null) }),
    labelReflowProcessing: ref(false),
    errorLog: ref(null),
    labelReflowLastError: ref(null),
    manualSpecificRules: [], legendEntries: ref([]), legendColorOverrides: {}, legendStrokeOverrides: {}, featureColorOverrides: {}
  };
  const ports = {};
  const owner = createFeatureVisibilityActions({
    state: withDrawings(portState),
    prepareDrawnRuleMatches: rulePreparationFor(portState).prepareDrawn,
    getCommittedRequest: committedRequest(['CDS']),
    showEditorIntent: visibilityPort(portState, committedRequest(['CDS']), (modes) => {
      projections += 1;
      return Object.entries(modes).reduce((changed, [featureId, mode]) => {
        if (mounted[featureId] === mode) return changed;
        mounted[featureId] = mode;
        return true;
      }, false);
    }, () => admitFeatureCatalog(catalog, portState.results.value, { mode: 'circular' })),
    ports,
    selectResult: () => true
  });
  // The root registers the port after both owners exist.
  ports.applyFeatureVisibilityToLabels = (options) => follows.push(options);
  const featureOf = (id) => resultCatalogFeatures(portState, 'circular').biological
    .find((feature) => feature.biological_feature_id === id);
  setFeatureVisibilityOverride(editsOf(overrides), featureOf('B'), 'off');

  assert.equal(await owner.projectFeatureVisibility({ rerender: true }), false);
  assert.deepEqual(follows, [], 'nothing to follow when the Result draws what Generate draws');
  // U2BFIX2 review M1: a caller that also projects the label intent (a loaded
  // table, a History step) has the label owner project it in the same follow.
  assert.equal(await owner.projectFeatureVisibility({ rerender: true, labels: true }), false);
  assert.deepEqual(follows, [{ reflow: false, rerender: false, labels: true }]);
  follows.length = 0;

  // OV-35: a Result display (or a History step) that hides A hides its label.
  setFeatureVisibilityOverride(editsOf(overrides), featureOf('A'), 'off');
  assert.equal(await owner.projectFeatureVisibility(), true);
  assert.deepEqual(mounted, { 'svg-A': 'off' });
  assert.deepEqual(follows, [{ reflow: false, rerender: false, labels: false }], 'the label follows the feature');

  // B is shown, which the Result does not draw.
  setFeatureVisibilityOverride(editsOf(overrides), featureOf('A'), 'default');
  setFeatureVisibilityOverride(editsOf(overrides), featureOf('B'), 'on');
  await owner.projectFeatureVisibility();
  assert.deepEqual(follows.at(-1), { reflow: false, rerender: false, labels: false }, 'a Result display does not rerender');
  await owner.projectFeatureVisibility({ rerender: true });
  assert.deepEqual(follows.at(-1), { reflow: false, rerender: true, labels: false }, 'a History step rerenders to draw B');
  await owner.projectFeatureVisibility({ rerender: true, reflow: true });
  assert.deepEqual(follows.at(-1), { reflow: true, rerender: true, labels: false }, 'a loaded table also places the labels');
  setFeatureVisibilityOverride(editsOf(overrides), featureOf('B'), 'off');
  await owner.projectFeatureVisibility({ rerender: true, reflow: true });
  assert.deepEqual(follows.at(-1), { reflow: true, rerender: false, labels: false });

  setFeatureVisibilityOverride(editsOf(overrides), featureOf('A'), 'off');
  const projectionsBefore = projections;
  const followCount = follows.length;
  const [waiting, latest] = await Promise.all([
    owner.projectFeatureVisibility({ rerender: true }),
    owner.projectFeatureVisibility({ rerender: true })
  ]);
  assert.deepEqual([waiting, latest], [false, true], 'the later projection supersedes the waiting one');
  assert.equal(projections, projectionsBefore + 1);
  assert.equal(follows.length, followCount + 1);
}

// OV-330, OV-3845: a rule edit made while an automatic rerender runs asks for
// no rerender by itself. A rerender that read the rules before the edit does
// not keep its Result: its admission (`committedEditorIntentIsCurrent`, pinned
// in tests/web/session-request.test.mjs) runs it again from the edited
// rules. So the edit asks for what it asks with no rerender running: nothing
// when the displayed Result draws what the edited rules draw, also when that
// Result's display supersedes the edit's projection (OV-1134).
{
  const catalog = {
    schema: 5,
    items: [{
      resultIndex: 0,
      resultName: 'result-0.svg',
      recordKeys: ['REC1'],
      biologicalFeatures: [{
        recordKey: 'REC1', biologicalFeatureId: 'A', record_id: 'REC1', type: 'CDS', start: 0, end: 30, strand: 1,
        anchorProfile: { precision: 'exact', operator: 'single', partOrder: 'biological', strand: '+' },
        qualifiers: { locus_tag: ['A'] }
      }],
      features: [{
        svgId: 'svg-A', recordKey: 'REC1', biologicalFeatureId: 'A', fillColor: '#000000',
        drawnSelector: { hash: 'svg-A', location: null, recordLocation: null }
      }],
      orthogroups: [],
      annotations: [],
      comparisonMatches: []
    }]
  };
  const follows = [];
  const rerenderState = {
    clickedFeature: ref(null),
    extractedFeatures: ref([]),
    orthogroups: ref([]),
    featureVisibilityManualRules: [],
    featureVisibilityRules: ref([]),
    featureOverrides: {},
    featureVisibilityScopeDialog: {},
    featureCatalog: ref(catalog),
    labelReflowProcessing: ref(false),
    resultGenerationKey: ref('generation-1'),
    results: ref([{ name: 'result-0.svg', content: '<svg />' }]),
    selectedResultIndex: ref(0),
    biologicalFeatures: ref([]), svgResultIdentity: ref(null), mode: 'circular',
    svgContainer: ref({ querySelector: (selector) => (selector === 'svg' ? {} : null) }),
    errorLog: ref(null),
    labelReflowLastError: ref(null),
    manualSpecificRules: [], legendEntries: ref([]), legendColorOverrides: {}, legendStrokeOverrides: {}, featureColorOverrides: {}
  };
  const owner = createFeatureVisibilityActions({
    state: withDrawings(rerenderState),
    prepareDrawnRuleMatches: rulePreparationFor(rerenderState).prepareDrawn,
    getCommittedRequest: committedRequest(['CDS']),
    showEditorIntent: visibilityPort(rerenderState, committedRequest(['CDS']), () => false,
      () => admitFeatureCatalog(catalog, rerenderState.results.value, { mode: 'circular' })),
    ports: { applyFeatureVisibilityToLabels: (options) => follows.push(options) },
    selectResult: () => true
  });
  await owner.addFeatureVisibilityRule();
  for (const [field, value] of [['featureType', 'CDS'], ['qualifier', 'locus_tag'], ['action', 'show'], ['value', '^A$']]) {
    await owner.setFeatureVisibilityRuleField(0, field, value);
  }
  assert.deepEqual(follows, [], 'a rule that draws what the Result draws asks for nothing');
  rerenderState.labelReflowProcessing.value = true;
  await owner.setFeatureVisibilityRuleField(0, 'value', '^(A)$');
  assert.deepEqual(follows, [], 'an edit during a rerender asks for nothing more');
  // OV-1134: the display of the rerender's Result projects while the edit
  // still waits for its matches, which supersedes the edit's projection; that
  // Result draws what the edited rules draw, so the edit asks for nothing.
  const edit = owner.setFeatureVisibilityRuleField(0, 'value', '^((A))$');
  await owner.projectFeatureVisibility();
  await edit;
  assert.deepEqual(follows, [], 'a superseded edit during a rerender asks for nothing');
  // Nor does a burst of edits superseded by that display projection.
  const first = owner.setFeatureVisibilityRuleField(0, 'value', '^(((A)))$');
  const second = owner.setFeatureVisibilityRuleField(0, 'value', '^((((A))))$');
  await owner.projectFeatureVisibility();
  await Promise.all([first, second]);
  assert.deepEqual(follows, [], 'a burst of superseded edits asks for nothing');
  // A rule table Generate rejects asks for none: the rerender would fail.
  rerenderState.biologicalFeatures = ref(catalog.items[0].biologicalFeatures);
  follows.length = 0;
  await owner.setFeatureVisibilityRuleField(0, 'value', '[');
  assert.deepEqual(follows, [], 'a rejected table asks for nothing');
  assert.ok(rerenderState.errorLog.value, 'and reports why');
  // Also when the display of the rerender's Result supersedes that edit.
  follows.length = 0;
  const rejected = owner.setFeatureVisibilityRuleField(0, 'value', '[[');
  await owner.projectFeatureVisibility();
  await rejected;
  assert.deepEqual(follows, [], 'a superseded edit of a rejected table asks for nothing');
  // OV-4001: a rerender run while the table was rejected read it and failed. A table Generate accepts again asks for
  // it once more, though the shown Result draws its rules; with no failure shown it asks for nothing.
  rerenderState.labelReflowProcessing.value = false;
  await owner.setFeatureVisibilityRuleField(0, 'value', '^A$');
  assert.deepEqual(follows, [], 'an accepted table after a rejected one, no rerender failed: nothing');
  await owner.setFeatureVisibilityRuleField(0, 'value', '[');
  rerenderState.labelReflowLastError.value = { code: 'REGEX_SYNTAX' };
  follows.length = 0;
  await owner.setFeatureVisibilityRuleField(0, 'value', '^A$');
  assert.deepEqual(follows, [{ rerender: true }], 'an accepted table after a failed rerender asks for it again');
  // Review r3 N3: a projection that replaces a table Generate accepted changes nothing the failed rerender read, so a
  // Result display (`rerender` from its first display, OV-2293) leaves a failure of another cause alone (PD-OI-102).
  rerenderState.labelReflowLastError.value = { code: 'LIVE_EDIT_REQUIRES_GENERATE' };
  follows.length = 0;
  await owner.projectFeatureVisibility({ rerender: true });
  assert.deepEqual(follows, [], 'an accepted Result display with an unrelated failure shown asks for no rerender');
  // An Undo back to the accepted table after a rejected one, with the failure shown, reruns the failed rerender.
  const [rule] = rerenderState.featureVisibilityManualRules;
  await owner.setFeatureVisibilityRuleField(0, 'value', '[');
  rerenderState.labelReflowLastError.value = { code: 'REGEX_SYNTAX' };
  rerenderState.featureVisibilityManualRules.splice(0, 1, rule);
  follows.length = 0;
  await owner.projectFeatureVisibility({ rerender: true });
  assert.deepEqual(follows, [{ reflow: false, rerender: true, labels: false }], 'an Undo to an accepted table reruns it');
  // A rejected verdict of a run a later one superseded counts too: a rerender may have read that table meanwhile.
  // (A verdict that arrives after a newer table's is the rerender admission's: that rerender still runs.)
  follows.length = 0;
  const typed = owner.setFeatureVisibilityRuleField(0, 'value', '[');
  await owner.setFeatureVisibilityRuleField(0, 'value', '^(A|Z)$');
  await typed;
  assert.deepEqual(follows, [{ rerender: true }], 'an accepted table typed over a superseded rejected one reruns it');
  follows.length = 0;
  await owner.projectFeatureVisibility({ rerender: true });
  assert.deepEqual(follows, [], 'the edit that replaced the rejected table asked; a later display does not');
}

// OV-1141: with no rerender running, a Result display (`projectFeatureVisibility`
// without `rerender`) supersedes the projection of the newest rule edit. The
// display asks for no rerender by design, so the edit asks when the displayed
// Result lacks what the edited rules draw, and only then. A History step that
// supersedes it asks itself.
{
  const biologicalFeature = (id, start) => ({
    recordKey: 'REC1', biologicalFeatureId: id, record_id: 'REC1', type: 'CDS', start, end: start + 30, strand: 1,
    anchorProfile: { precision: 'exact', operator: 'single', partOrder: 'biological', strand: '+' },
    qualifiers: { locus_tag: [id] }
  });
  const catalog = {
    schema: 5,
    items: [{
      resultIndex: 0,
      resultName: 'result-0.svg',
      recordKeys: ['REC1'],
      biologicalFeatures: [biologicalFeature('A', 0), biologicalFeature('B', 100)],
      features: [{
        svgId: 'svg-A', recordKey: 'REC1', biologicalFeatureId: 'A', fillColor: '#000000',
        drawnSelector: { hash: 'svg-A', location: null, recordLocation: null }
      }],
      orthogroups: [],
      annotations: [],
      comparisonMatches: []
    }]
  };
  const follows = [];
  const displayState = {
    clickedFeature: ref(null),
    extractedFeatures: ref([]),
    orthogroups: ref([]),
    featureVisibilityManualRules: [],
    featureVisibilityRules: ref([]),
    featureOverrides: {},
    featureVisibilityScopeDialog: {},
    featureCatalog: ref(catalog),
    labelReflowProcessing: ref(false),
    resultGenerationKey: ref('generation-1'),
    results: ref([{ name: 'result-0.svg', content: '<svg />' }]),
    selectedResultIndex: ref(0),
    biologicalFeatures: ref([]), svgResultIdentity: ref(null), mode: 'circular',
    svgContainer: ref({ querySelector: (selector) => (selector === 'svg' ? {} : null) }),
    errorLog: ref(null),
    labelReflowLastError: ref(null),
    manualSpecificRules: [], legendEntries: ref([]), legendColorOverrides: {}, legendStrokeOverrides: {}, featureColorOverrides: {}
  };
  // Python's rule matches are evaluated over the catalog's biological features.
  displayState.biologicalFeatures = ref(resultCatalogFeatures(displayState, 'circular').biological);
  // While `holding`, each prepareDrawn call waits for its own release.
  const basePreparation = rulePreparationFor(displayState);
  const held = [];
  let holding = false;
  const gatedPreparation = {
    ...basePreparation,
    prepareDrawn: async (...args) => {
      if (holding) await new Promise((release) => held.push(release));
      return basePreparation.prepareDrawn(...args);
    }
  };
  const owner = createFeatureVisibilityActions({
    state: withDrawings(displayState),
    prepareDrawnRuleMatches: gatedPreparation.prepareDrawn,
    getCommittedRequest: committedRequest(['CDS']),
    showEditorIntent: visibilityPort(displayState, committedRequest(['CDS']), () => false,
      () => admitFeatureCatalog(catalog, displayState.results.value, { mode: 'circular' })),
    ports: { applyFeatureVisibilityToLabels: (options) => follows.push(options) },
    selectResult: () => true
  });
  // The Result draws A and not B, which the rule hides.
  await owner.addFeatureVisibilityRule();
  for (const [field, value] of [['featureType', 'CDS'], ['qualifier', 'locus_tag'], ['action', 'hide'], ['value', '^B$']]) {
    await owner.setFeatureVisibilityRuleField(0, field, value);
  }
  assert.deepEqual(follows, [], 'the Result draws what the rules draw');
  const editSupersededBy = async (value, display) => {
    follows.length = 0;
    const edit = owner.setFeatureVisibilityRuleField(0, 'value', value);
    await display();
    await edit;
    return [...follows];
  };
  assert.deepEqual(
    await editSupersededBy('^C$', () => owner.projectFeatureVisibility()),
    [{ rerender: true }],
    'an edit that draws B, superseded by a Result display, asks for the rerender once'
  );
  assert.deepEqual(
    await editSupersededBy('^B$', () => owner.projectFeatureVisibility()),
    [],
    'an edit that the displayed Result already draws asks for none'
  );
  assert.deepEqual(
    await editSupersededBy('^C$', () => owner.projectFeatureVisibility({ rerender: true })),
    [{ reflow: false, rerender: true, labels: false }],
    'a History step that supersedes the edit asks; the edit asks nothing more'
  );
  // Review finding 1 (D-109). The settle step lets the awaiting edits run.
  const settle = () => new Promise((resolve) => setTimeout(resolve, 50));
  const display = () => owner.projectFeatureVisibility();
  // (a) The edit follows the newest display while a later one replaces it.
  holding = true;
  held.length = 0;
  follows.length = 0;
  const followEdit = owner.setFeatureVisibilityRuleField(0, 'value', '^D$');
  const display1 = display();
  await settle();
  held.shift()(); // the edit's preparation: superseded by D1, so it follows D1
  await settle();
  const display2 = display();
  await settle();
  held.shift()(); // D1: superseded by D2
  held.shift()(); // D2: projects
  await Promise.all([followEdit, display1, display2]);
  holding = false;
  assert.deepEqual(follows, [{ rerender: true }], 'an edit superseded by two displays asks once');
  // (b) A burst: only the newest edit asks, though a display supersedes both.
  holding = true;
  held.length = 0;
  follows.length = 0;
  const burst1 = owner.setFeatureVisibilityRuleField(0, 'value', '^E$');
  const burst2 = owner.setFeatureVisibilityRuleField(0, 'value', '^F$');
  await settle();
  const display3 = display();
  await settle();
  held.shift()(); // E1
  held.shift()(); // E2
  held.shift()(); // the display
  await Promise.all([burst1, burst2, display3]);
  holding = false;
  assert.deepEqual(follows, [{ rerender: true }], 'a burst superseded by a display asks once');
}

console.log('feature visibility action tests passed');
