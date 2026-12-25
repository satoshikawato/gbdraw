// OV-253: Reset fill color on a feature whose caption no other feature
// shares commits without a dialog. The reset is one undoable step: its
// History step ends after the reset's rule commit, not before it.
import assert from 'node:assert/strict';
import { test } from 'node:test';
import { createRulePreparation, runWhenPrepared } from '../../gbdraw/web/js/app/rule-matching.js';
import { createFeatureColorActions } from '../../gbdraw/web/js/app/feature-editor/color-actions.js';
import { createShownLegendRowColors } from '../../gbdraw/web/js/app/candidate-render.js';
import { createHistoryManager } from '../../gbdraw/web/js/services/history.js';
import { shownLegendRowColorsReader, withDrawings } from './helpers/drawing-state.mjs';
import { catalogRulesOver, groupColorRulesOver, ownCommittedRequest, synthesisOver } from './helpers/python-evaluator.mjs';
const shownLegendRowColors = shownLegendRowColorsReader(createShownLegendRowColors);
// The color actions with the Legend panel's reader of the shown Legend row colors (app-setup.js), uncached here.
const colorActionsOn = (ports) => createFeatureColorActions({ readLegendRowColors: (drawing) => shownLegendRowColors(ports.state, drawing, []), ...ports });

// The Legend owner's writer of a row's own color (app/feature-editor.js wires it); these tests record its calls.
const legendRowColorWrites = [];
/** @param {unknown[]} write */
const recordLegendRowColor = (...write) => { legendRowColorWrites.push(write); };

const ref = (value) => ({ value });

const features = ['p0', 'p1'].map((product, index) => ({
  id: `feature-${index}`, svg_id: `f${index}`, record_key: 'record-1', biological_feature_id: `f${index}`,
  type: 'CDS', product, qualifiers: { product: [product] }
}));
const savedRule = { feat: 'CDS', qual: 'product', val: '^p1$', color: '#111111', cap: 'p1' };
const hashRule = { feat: 'CDS', qual: 'hash', val: 'f0', color: '#222222', cap: 'p0' };

test('a popup fill reset without a dialog commits inside its History step', async () => {
  /** @type {string[]} */
  const stages = [];
  const manualSpecificRules = [savedRule, hashRule];
  const resetColorDialog = { show: false };
  const state = withDrawings({
    errorLog: ref(null), extractedFeatures: ref(features), biologicalFeatures: ref(features), manualSpecificRules,
    svgResultIdentity: ref('one'), legendEntries: ref([{ caption: 'CDS', color: '#cccccc' }]),
    featureColorOverrides: {}, legendColorOverrides: {}, legendStrokeOverrides: {}, featureStrokeOverrides: {}, featureOverrides: {},
    addedLegendCaptions: ref(new Set()), results: ref([]), selectedResultIndex: ref(0), mode: ref('circular'), svgContent: ref(null),
    svgContainer: ref({ querySelector: () => null }),
    clickedFeature: ref({ feat: features[0], svg_id: features[0].svg_id, legendName: '' }),
    featureStyleScopeDialog: { show: false }, resetColorDialog, legendRenameDialog: {},
    originalLegendOrder: ref([]), originalLegendColors: ref({}), originalSvgStroke: ref({ color: null, width: null }),
    appliedPaletteColors: ref({ CDS: '#cccccc' }), skipCaptureBaseConfig: ref(false), skipExtractOnSvgChange: ref(false)
  });
  const preparation = createRulePreparation({
    committedRequest: ownCommittedRequest(),
    state,
    evaluate: (payload) => {
      stages.push(`worker:evaluateRules:${payload.kind}:${payload.rules.map((rule) => rule.qual).join('+')}`);
      return catalogRulesOver(() => features)(payload);
    },
    synthesize: (request) => {
      stages.push(`worker:synthesizeColorRules:${request.edit.scope}`);
      return synthesisOver(() => features)(request);
    }
  });
  const history = createHistoryManager({
    buildIntent: () => { stages.push('history:buildIntent'); return { rules: JSON.parse(JSON.stringify(manualSpecificRules)) }; },
    signatureFor: (value) => { stages.push('history:signature'); return JSON.stringify(value); },
    applyIntent: () => {}, buildCheckpoint: () => ({}), applyCheckpoint: () => {}
  });
  const actions = colorActionsOn({ writeLegendRowColor: recordLegendRowColor, findLegendRowNamed: () => null,
    state, nextTick: async () => {}, onLegendGeometryChanged: () => {}, extractLegendEntries: () => {},
    getFeatureElements: () => [], getFeatureFillElements: () => [],
    runWithRuleMatches: (rules, commit) => runWhenPrepared(state, () => [preparation.prepare(rules)], commit),
    // The rule owner's commit lands after its own preparation (a later task).
    commitSpecificRules: async (build) => {
      stages.push('commitSpecificRules');
      const rules = await build(manualSpecificRules, (row, patch) => ({ ...row, ...patch }));
      await new Promise((resolve) => setTimeout(resolve, 0));
      manualSpecificRules.splice(0, manualSpecificRules.length, ...rules);
      return true;
    },
    countFeaturesMatchingRule: () => 0, findExistingColorForCaption: () => null,
    findFeaturesWithSameDisplayedLabel: () => [], findFeaturesWithSameIndividualLabel: () => [],
    findFeaturesWithSameLegendItem: () => [], findMatchingRegexRule: () => null, getDisplayedFeatureLabel: () => '',
    getIndividualFeatureLabel: (feature) => feature.qualifiers.product[0],
    effectiveLegendCaptions: () => () => 'CDS',
    getFeatureQualifier: (feature) => ({ qual: 'hash', val: feature.svg_id }),
    // Python takes the feature's own rules back (PD-OI-069 revision 2).
    groupColorRules: groupColorRulesOver(preparation),
    getLegendRowRules: () => [],
    otherLegendRowType: () => null
  });
  assert.equal(await preparation.prepare([savedRule, hashRule]), true);
  stages.length = 0;
  // history-wrappers.js: `undoableAction('Reset feature color', resetClickedFeatureFillColor)`.
  await history.runUndoable('Reset feature color', () => actions.resetClickedFeatureFillColor());
  assert.equal(resetColorDialog.show, false);
  assert.deepEqual(manualSpecificRules, [savedRule]);
  assert.deepEqual(stages, [
    // The rules it may add are prepared already: no label rule is a candidate since OV-244.
    'history:buildIntent', 'history:signature', 'commitSpecificRules', 'worker:synthesizeColorRules:reset',
    'history:buildIntent', 'history:signature'
  ]);
  assert.equal(history.getUndoCount(), 1);
});
