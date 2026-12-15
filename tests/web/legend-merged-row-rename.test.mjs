// OV-3815 (form 2 option B, D-43): rows of one drawn name and one swatch are
// one row after the edits (D-28), the later one hidden under
// `data-legend-merged`. A rename of that row, from the Legend tab or the
// feature popup, writes every row it stands for (`legendRowKeys`, D-35), as
// its color, stroke and delete do, so the row stays one row under its new
// name. HmmtDNA: `* product tRNA|COX palette "Highlighted"` draws a tRNA row
// and a CDS row; `CDS product ^ND1$ #54bcf8 "Highlighted"` draws a row of the
// same name and swatch, merged into the `*` rule's CDS row.
import assert from 'node:assert/strict';
import test from 'node:test';
import { evaluatePythonRules, synthesisPythonQualifiers, synthesizePythonColorRules } from './helpers/python-evaluator.mjs';
import { withDrawings } from './helpers/drawing-state.mjs';
import { ruleOwnerPorts } from './helpers/rule-preparation-ports.mjs';
import { row, svgOf } from './helpers/legend-result-svg.mjs';

const { createFeatureColorActions } = await import('../../gbdraw/web/js/app/feature-editor/color-actions.js');
const { createFeatureRuleActions } = await import('../../gbdraw/web/js/app/feature-editor/rule-actions.js');
const { createRulePreparation, runWhenPrepared } = await import('../../gbdraw/web/js/app/rule-matching.js');
const { legendRowRules, ruleRowId } = await import('../../gbdraw/web/js/services/specific-color-rules.js');
const { featuresOfLegendRows } = await import('../../gbdraw/web/js/services/legend-svg.js');

const ref = (value) => ({ value });
const BLUE = '#54bcf8';
const star = { feat: '*', qual: 'product', val: 'tRNA|COX', color: 'palette', cap: 'Highlighted' };
const literal = { feat: 'CDS', qual: 'product', val: '^ND1$', color: BLUE, cap: 'Highlighted' };
const [STAR_TRNA, STAR_CDS, LITERAL] = [ruleRowId(star, 'tRNA'), ruleRowId(star, 'CDS'), ruleRowId(literal)];
const cds = (id, product, legendCaption) => ({ id, svg_id: id, record_key: 'record-1', biological_feature_id: id, type: 'CDS', product,
  legendCaption, qualifiers: { product: [product] }, start: 1, end: 90 });
const features = () => [
  { id: 't1', svg_id: 't1', record_key: 'record-1', biological_feature_id: 't1', type: 'tRNA', product: 'tRNA-Leu', legendCaption: STAR_TRNA,
    qualifiers: { product: ['tRNA-Leu'] }, start: 1, end: 70 },
  cds('c1', 'COX1', STAR_CDS), cds('n1', 'ND1', LITERAL)
];

// The Legend owner's edits of the displayed Result: its rows (the literal rule's row hidden, merged into the `*`
// rule's CDS row), the listed rows (the merged row is listed once), and the rules each commit writes.
const editorOf = ({ clicked = null, rowNamed = () => null } = {}) => {
  const rules = [star, literal];
  const svg = svgOf([
    row(STAR_TRNA, '#e8b441', 0, { 'data-legend-name': 'Highlighted' }),
    row(STAR_CDS, BLUE, 20, { 'data-legend-name': 'Highlighted' }),
    row(LITERAL, BLUE, 40, { 'data-legend-name': 'Highlighted', display: 'none', 'data-legend-merged': STAR_CDS })
  ]);
  const entries = [{ caption: 'Highlighted', originalCaption: STAR_TRNA, color: '#e8b441' }, { caption: 'Highlighted', originalCaption: STAR_CDS, color: BLUE }];
  const featureList = ref(features());
  if (clicked) clicked.feat = featureList.value.find((feature) => feature.svg_id === clicked.svg_id);
  const prepState = { svgResultIdentity: ref(null), mode: ref('circular'), results: ref([]), selectedResultIndex: ref(0),
    extractedFeatures: featureList, biologicalFeatures: featureList, manualSpecificRules: rules };
  const preparation = createRulePreparation({ state: withDrawings(prepState), evaluate: evaluatePythonRules,
    synthesize: synthesizePythonColorRules, synthesisQualifiers: synthesisPythonQualifiers });
  const order = [STAR_TRNA, STAR_CDS, LITERAL];
  const legendRows = () => ({ rules, originalLegendOrder: order, features: featureList.value, palette: { tRNA: '#e8b441', CDS: BLUE },
    pythonRows: new Map([[STAR_TRNA, '#e8b441'], [STAR_CDS, BLUE], [LITERAL, BLUE]].map(([key, color]) => [key, { key, color }])) });
  const ruleOwner = createFeatureRuleActions({
    state: withDrawings({ ...prepState, errorLog: ref(null), newSpecRule: {}, specificRulePresets: [], selectedSpecificPreset: ref(''),
      specificRulePresetLoading: ref(false), editableLabels: ref([]) }),
    ref, computed: (get) => ({ get value() { return get(); } }), watch: () => () => {}, nextTick: async () => {},
    ...ruleOwnerPorts(preparation)
  });
  const committed = [];
  const commitOptions = [];
  const legendRenameDialog = {};
  const featureStyleScopeDialog = {};
  const errorLog = ref(null);
  const legendStrokeOverrides = {};
  const actions = createFeatureColorActions({ readDrawnTracks: () => [], runUndoableCheckpoint: (_label, fn) => fn(),
    writeLegendRowColor: () => {}, findLegendRowNamed: rowNamed,
    state: Object.assign(withDrawings({
      results: ref([]), selectedResultIndex: ref(0), appliedPaletteColors: ref({ tRNA: '#e8b441', CDS: BLUE }),
      manualSpecificRules: rules, extractedFeatures: featureList, biologicalFeatures: featureList, featureColorOverrides: {},
      svgContainer: ref({ querySelector: (selector) => (selector === 'svg' ? svg : null) }), displayedResultMetadata: () => null,
      clickedFeature: ref(clicked), featureStyleScopeDialog, resetColorDialog: {}, legendRenameDialog,
      legendEntries: ref(entries.map((entry) => ({ featureIds: [], ...entry }))), deletedLegendEntries: ref([]), dormantLegendEntries: ref([]),
      legendStrokeOverrides, legendColorOverrides: {}, originalLegendOrder: ref(order),
      originalLegendColors: ref({ [STAR_TRNA]: '#e8b441', [STAR_CDS]: BLUE, [LITERAL]: BLUE }),
      featureStrokeOverrides: {}, skipCaptureBaseConfig: ref(false), skipExtractOnSvgChange: ref(false),
      addedLegendCaptions: ref(new Set()), errorLog, svgContent: ref(null)
    }), { sessionOperationAvailability: () => null }),
    nextTick: async () => {},
    runWithRuleMatches: (next, commit) => runWhenPrepared(prepState, () => [preparation.prepare(next)], commit),
    commitSpecificRules: async (next, _label, options) => {
      commitOptions.push(options);
      const built = await next(rules, (rule, patch) => ({ ...rule, ...patch }), () => featureList.value, legendRows);
      committed.push((Array.isArray(built) ? built : built.rules).map(({ feat, val, color, cap }) => [feat, val, color, cap]));
      return true;
    },
    effectiveLegendCaptions: () => (feature) => feature.legendCaption,
    getLegendRowRules: (_drawing, key) => legendRowRules(key, legendRows()),
    otherLegendRowType: () => null,
    getFeatureQualifier: (feature) => ({ qual: 'hash', val: feature.svg_id }),
    findFeaturesWithSameDisplayedLabel: () => [], findFeaturesWithSameIndividualLabel: () => [],
    getDisplayedFeatureLabel: (feature) => feature.product, getIndividualFeatureLabel: (feature) => feature.product,
    groupColorRules: ruleOwner.groupColorRules, reviseColorRules: ruleOwner.reviseColorRules,
    findMatchingRegexRule: ruleOwner.findMatchingRegexRule, countFeaturesMatchingRule: ruleOwner.countFeaturesMatchingRule,
    findExistingColorForCaption: ruleOwner.findExistingColorForCaption, readUserDefaultColor: () => null, setDefaultColor: () => {},
    getFeatureElements: () => [], getFeatureFillElements: () => []
  });
  return { actions, committed, commitOptions, legendRenameDialog, featureStyleScopeDialog, legendStrokeOverrides, featureList, errorLog };
};

// Every member takes the name: the `*` rule's copy for CDS (Q5 (i)) and the literal rule; the tRNA row keeps the `*` rule.
const RENAMED_BOTH = [[['CDS', 'tRNA|COX', 'palette', 'Renamed'], ['*', 'tRNA|COX', 'palette', 'Highlighted'], ['CDS', '^ND1$', BLUE, 'Renamed']]];

test('a Legend-tab rename of a merged row renames every row it stands for', async () => {
  const editor = editorOf();
  await editor.actions.renameLegendEntry(1, 'Renamed');
  if (editor.legendRenameDialog.mode === 'scope') await editor.actions.handleLegendRenameChoice('group');
  assert.deepEqual(editor.committed, RENAMED_BOTH);
});

// OV-4387: the Legend row popup counts the features of every row a merged row stands for, as its rules and its edits
// read them (D-43), not only those of the shown row's own key.
test('the popup of a merged Legend row counts the features of every row it stands for', () => {
  const editor = editorOf();
  assert.deepEqual([STAR_TRNA, STAR_CDS].map((key) => editor.actions.countLegendRowFeatures(key)), [1, 2]);
});

// Rule rows are told apart by their selectors, whose patterns are case-sensitive: the rows of `^abc$` and `^ABC$`
// are two rows, and each reads only its own features (a key is compared as it is written, not in lower case).
test('the features of a rule row are those of its own selector, not of one that differs only in letter case', () => {
  const lower = { feat: 'CDS', qual: 'product', val: '^abc$', color: '#ff0000', cap: 'Lower' };
  const upper = { ...lower, val: '^ABC$', color: '#0000ff', cap: 'Upper' };
  const drawn = [cds('a1', 'abc', ruleRowId(lower)), cds('a2', 'ABC', ruleRowId(upper)), cds('a3', 'abc', ruleRowId(lower))];
  const rowOf = (feature) => feature.legendCaption;
  assert.deepEqual([lower, upper].map((rule) => featuresOfLegendRows(drawn, rowOf, ruleRowId(rule)).map((feature) => feature.svg_id)),
    [['a1', 'a3'], ['a2']]);
  assert.deepEqual(featuresOfLegendRows(drawn, rowOf, '', drawn[0]).map((feature) => feature.svg_id), ['a3'],
    'an empty key is the left-out feature\'s own row');
});

for (const svgId of ['c1', 'n1']) {
  test(`a popup rename of a merged row's feature (${svgId}) counts and renames every member's features`, async () => {
    const featureRow = svgId === 'c1' ? STAR_CDS : LITERAL;
    const editor = editorOf({ clicked: { svg_id: svgId, color: BLUE, legendName: 'Renamed', appliedLegendName: featureRow } });
    await editor.actions.handleLegendNameCommit();
    assert.deepEqual([editor.legendRenameDialog.show, editor.legendRenameDialog.mode, editor.legendRenameDialog.siblingCount], [true, 'scope', 1],
      'the scope dialog counts the other member\'s feature');
    await editor.actions.handleLegendRenameChoice('group');
    assert.deepEqual(editor.committed, RENAMED_BOTH);
  });
}

// The feature popup's "Legend item" scope of a color or a stroke edits the drawn row, wherever the clicked feature's
// own row is: a feature of the merged (hidden) member row offers and edits the whole row (D-43), as one of the shown row.
const RED = '#ff0000';
const RECOLORED_BOTH = [[['CDS', 'tRNA|COX', RED, 'Highlighted'], ['*', 'tRNA|COX', 'palette', 'Highlighted'], ['CDS', '^ND1$', RED, 'Highlighted']]];
for (const svgId of ['c1', 'n1']) {
  test(`a popup color of a merged row's feature (${svgId}) offers and recolors the whole row`, async () => {
    const editor = editorOf();
    const feat = editor.featureList.value.find((feature) => feature.svg_id === svgId);
    await editor.actions.requestFeatureColorChange(feat, RED);
    assert.equal(editor.errorLog.value, null);
    assert.deepEqual([editor.featureStyleScopeDialog.legendName, editor.featureStyleScopeDialog.siblingCount], [STAR_CDS, 1],
      'the Legend item choice names the drawn row and counts the other member\'s feature');
    await editor.actions.handleFeatureStyleScopeChoice('caption');
    assert.deepEqual(editor.committed, RECOLORED_BOTH);
  });

  test(`a popup stroke of a merged row's feature (${svgId}) strokes every row the drawn row stands for`, async () => {
    // The popup's Legend name is the feature's own row key (`effectiveLegendCaptions`), until the user types one.
    const ownRow = svgId === 'c1' ? STAR_CDS : LITERAL;
    const editor = editorOf({ clicked: { svg_id: svgId, color: BLUE, legendName: ownRow, appliedLegendName: ownRow } });
    await editor.actions.setClickedFeatureStrokeColorValue(RED);
    assert.equal(editor.errorLog.value, null);
    assert.deepEqual([editor.featureStyleScopeDialog.kind, editor.featureStyleScopeDialog.legendName], ['stroke', STAR_CDS]);
    await editor.actions.handleFeatureStyleScopeChoice('caption');
    assert.deepEqual(Object.keys(editor.legendStrokeOverrides).sort(), [STAR_CDS, LITERAL].sort());
    assert.deepEqual(Object.values(editor.legendStrokeOverrides).map((override) => override.strokeColor), [RED, RED]);
  });
}

// A color given to every feature of a rule row under the row's name (Selected features, or the Legend item scope of a
// row its rules do not draw alone) replaces that row: the commit names the row it replaces by its key, so the row's
// edits go to the row the new rules draw (a selector change moves a row's edits). The row is found by its key and the
// keys it stands for (D-35), never by its written name, which is not a rule row's key.
test('a color given to every feature of a merged rule row under its name replaces that row', async () => {
  const editor = editorOf({ rowNamed: (name) => (name === 'Highlighted' ? STAR_CDS : null) });
  const rowFeatures = editor.featureList.value.filter((feature) => feature.type === 'CDS');
  assert.equal(await editor.actions.applyColorToSelectedFeatures(rowFeatures, RED, 'Highlighted'), true);
  assert.deepEqual(editor.commitOptions.map((options) => options.previousLegendIntents), [[{ caption: STAR_CDS }]]);
});
