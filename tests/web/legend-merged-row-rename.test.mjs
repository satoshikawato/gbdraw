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

import { installFakeSvgDom } from './fake-svg-dom.mjs';

// The Legend owner (the real `findLegendRowNamed`) reads the displayed Result through Vue and the SVG DOM.
globalThis.window = { Vue: { ref: (value) => ({ value }), reactive: (value) => value,
  computed: (getter) => ({ get value() { return getter(); } }), nextTick: async () => {} }, DOMPurify: { sanitize: (value) => value } };
installFakeSvgDom();
globalThis.CSS = { escape: (value) => String(value) };

const { createLegendEntryActions } = await import('../../gbdraw/web/js/app/legend/entry-actions.js');
const { displayedLegendRowColors } = await import('../../gbdraw/web/js/app/candidate-render.js');
const { createFeatureColorActions } = await import('../../gbdraw/web/js/app/feature-editor/color-actions.js');
const { createFeatureRuleActions } = await import('../../gbdraw/web/js/app/feature-editor/rule-actions.js');
const { createRulePreparation, ruleFeaturePayload, runWhenPrepared } = await import('../../gbdraw/web/js/app/rule-matching.js');
const { legendRowRules, ruleRowId } = await import('../../gbdraw/web/js/services/specific-color-rules.js');
const { featuresOfLegendRows } = await import('../../gbdraw/web/js/services/legend-svg.js');

const ref = (value) => ({ value });
// The Legend owner's lookup of a typed name (PD-OI-061), on the Legend rows it lists from the displayed Result.
const realRowNamed = (state) => {
  const legend = createLegendEntryActions({ state, readLegendRowColors: (drawing) => displayedLegendRowColors(state, drawing, []) });
  legend.extractLegendEntries({ replaceGeneratedInventory: true });
  return legend.findLegendRowNamed;
};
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
const HMMT = {
  rules: [star, literal],
  rows: [
    row(STAR_TRNA, '#e8b441', 0, { 'data-legend-name': 'Highlighted' }),
    row(STAR_CDS, BLUE, 20, { 'data-legend-name': 'Highlighted' }),
    row(LITERAL, BLUE, 40, { 'data-legend-name': 'Highlighted', display: 'none', 'data-legend-merged': STAR_CDS })
  ],
  entries: [{ caption: 'Highlighted', originalCaption: STAR_TRNA, color: '#e8b441' }, { caption: 'Highlighted', originalCaption: STAR_CDS, color: BLUE }],
  features,
  order: [STAR_TRNA, STAR_CDS, LITERAL],
  colors: [[STAR_TRNA, '#e8b441'], [STAR_CDS, BLUE], [LITERAL, BLUE]]
};
const editorOf = ({ clicked = null, rowNamed = () => null, realLookup = false, fixture = HMMT } = {}) => {
  const { rules, order } = fixture;
  const svg = svgOf(fixture.rows);
  const entries = fixture.entries;
  const featureList = ref(fixture.features());
  if (clicked) clicked.feat = featureList.value.find((feature) => feature.svg_id === clicked.svg_id);
  const prepState = { svgResultIdentity: ref(null), mode: ref('circular'), results: ref([]), selectedResultIndex: ref(0),
    extractedFeatures: featureList, biologicalFeatures: featureList, manualSpecificRules: rules };
  const preparation = createRulePreparation({ state: withDrawings(prepState), evaluate: evaluatePythonRules,
    synthesize: synthesizePythonColorRules, synthesisQualifiers: synthesisPythonQualifiers });
  const legendRows = () => ({ rules, originalLegendOrder: order, features: featureList.value, palette: { tRNA: '#e8b441', CDS: BLUE },
    pythonRows: new Map(fixture.colors.map(([key, color]) => [key, { key, color }])) });
  const ruleOwner = createFeatureRuleActions({
    state: withDrawings({ ...prepState, errorLog: ref(null), newSpecRule: {}, specificRulePresets: [], selectedSpecificPreset: ref(''),
      specificRulePresetLoading: ref(false), editableLabels: ref([]) }),
    ref, computed: (get) => ({ get value() { return get(); } }), watch: () => () => {}, nextTick: async () => {},
    ...ruleOwnerPorts(preparation)
  });
  const committed = [];
  const committedRules = [];
  const commitOptions = [];
  const legendRenameDialog = {};
  const featureStyleScopeDialog = {};
  const errorLog = ref(null);
  const legendStrokeOverrides = {};
  const dormantLegendEntries = ref([]);
  const legendEntries = ref(entries.map((entry) => ({ featureIds: [], ...entry })));
  const state = Object.assign(withDrawings({
    results: ref([{ name: 'r.svg', content: 'unchanged' }]), adv: {}, selectedResultIndex: ref(0), appliedPaletteColors: ref({ tRNA: '#e8b441', CDS: BLUE }),
    manualSpecificRules: rules, extractedFeatures: featureList, biologicalFeatures: featureList, featureColorOverrides: {},
    svgContainer: ref({ querySelector: (selector) => (selector === 'svg' ? svg : null) }), displayedResultMetadata: () => null,
    clickedFeature: ref(clicked), featureStyleScopeDialog, resetColorDialog: {}, legendRenameDialog,
    legendEntries, deletedLegendEntries: ref([]), dormantLegendEntries,
    legendStrokeOverrides, legendColorOverrides: {}, originalLegendOrder: ref(order),
    originalLegendColors: ref(Object.fromEntries(fixture.colors)),
    featureStrokeOverrides: {}, skipCaptureBaseConfig: ref(false), skipExtractOnSvgChange: ref(false),
    addedLegendCaptions: ref(new Set()), errorLog, svgContent: ref(null)
  }), { sessionOperationAvailability: () => null, legendKeyIsStale: () => false });
  const actions = createFeatureColorActions({ readDrawnTracks: () => [], runUndoableCheckpoint: (_label, fn) => fn(),
    writeLegendRowColor: () => {}, findLegendRowNamed: realLookup ? realRowNamed(state) : rowNamed,
    state,
    nextTick: async () => {},
    runWithRuleMatches: (next, commit) => runWhenPrepared(prepState, () => [preparation.prepare(next)], commit),
    commitSpecificRules: async (next, _label, options) => {
      commitOptions.push(options);
      const built = await next(rules, (rule, patch) => ({ ...rule, ...patch }), () => featureList.value, legendRows);
      committedRules.push(Array.isArray(built) ? built : built.rules);
      committed.push(committedRules.at(-1).map(({ feat, val, color, cap }) => [feat, val, color, cap]));
      options.afterCommit?.(Array.isArray(built) ? [] : built.legend ?? []);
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
  return { actions, committed, committedRules, commitOptions, legendRenameDialog, featureStyleScopeDialog, legendStrokeOverrides, featureList, errorLog,
    legendEntries, dormantLegendEntries };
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

// OV-4389: a color given to every feature of a rule row under the row's name (Selected features, or the Legend item
// scope of a row its rules do not draw alone) replaces that row: the commit names the row it replaces by its key, so
// the row's edits go to the row the new rules draw (a selector change moves a row's edits). The row is found by its key
// and the keys it stands for (D-35), never by its written name, which is not a rule row's key. HmmtDNA, rules
// `CDS product ^ND1$ #e63946 "Hits"` and `CDS product ^COX1$ #e63946 "Hits"`: two rule rows, one drawn row "Hits",
// which the Legend owner's own lookup finds.
const HITS_RED = '#e63946';
const hitsNd1 = { feat: 'CDS', qual: 'product', val: '^ND1$', color: HITS_RED, cap: 'Hits' };
const hitsCox1 = { ...hitsNd1, val: '^COX1$' };
const [HITS_ND1, HITS_COX1] = [ruleRowId(hitsNd1), ruleRowId(hitsCox1)];
const HITS = {
  rules: [hitsNd1, hitsCox1],
  rows: [row(HITS_ND1, HITS_RED, 0, { 'data-legend-name': 'Hits' }),
    row(HITS_COX1, HITS_RED, 20, { 'data-legend-name': 'Hits', display: 'none', 'data-legend-merged': HITS_ND1 })],
  entries: [{ caption: 'Hits', originalCaption: HITS_ND1, color: HITS_RED }],
  features: () => [cds('n1', 'ND1', HITS_ND1), cds('c1', 'COX1', HITS_COX1)],
  order: [HITS_ND1, HITS_COX1],
  colors: [[HITS_ND1, HITS_RED], [HITS_COX1, HITS_RED]]
};

test('OV-4389: a color given to every feature of a merged rule row under its name replaces that row', async () => {
  const editor = editorOf({ fixture: HITS, realLookup: true });
  assert.equal(await editor.actions.applyColorToSelectedFeatures(editor.featureList.value, BLUE, 'Hits'), true);
  assert.deepEqual(editor.commitOptions.map((options) => options.previousLegendIntents), [[{ caption: HITS_ND1 }]]);
});

// A merged row of a rule row and a type's palette row (RB3 finding 3): `tRNA product ^tRNA-Leu` in tRNA's palette color,
// captioned "tRNA", takes the two tRNA-Leu features; the three tRNA-Ser features stay in the type row "tRNA", which is
// merged into the rule's row (one name, one swatch). Renaming that row for all its features names every row it stands
// for (D-43): the rule takes the name, and the type row, which no rule draws, takes it as its row name, so the five
// features stay one row under the new name, live and at Generate.
const TRNA = '#e8b441';
const leu = { feat: 'tRNA', qual: 'product', val: '^tRNA-Leu', color: TRNA, cap: 'tRNA' };
const LEU = ruleRowId(leu);
const trna = (id, product, legendCaption) => ({ id, svg_id: id, record_key: 'record-1', biological_feature_id: id, type: 'tRNA', product,
  legendCaption, qualifiers: { product: [product] }, start: 1, end: 70 });
const TYPE_MERGED = {
  rules: [leu],
  rows: [row(LEU, TRNA, 0, { 'data-legend-name': 'tRNA' }),
    row('tRNA', TRNA, 20, { 'data-legend-name': 'tRNA', display: 'none', 'data-legend-merged': LEU })],
  entries: [{ caption: 'tRNA', originalCaption: LEU, color: TRNA }],
  features: () => [trna('l1', 'tRNA-Leu', LEU), trna('l2', 'tRNA-Leu', LEU),
    trna('s1', 'tRNA-Ser', 'tRNA'), trna('s2', 'tRNA-Ser', 'tRNA'), trna('s3', 'tRNA-Ser', 'tRNA')],
  order: [LEU, 'tRNA'],
  colors: [[LEU, TRNA], ['tRNA', TRNA]]
};

test('OV-4520: renaming a merged rule row and type row for all its features names the type row too', async () => {
  const editor = editorOf({ fixture: TYPE_MERGED });
  assert.equal(editor.actions.countLegendRowFeatures(LEU), 5, 'the row stands for the rule\'s and the type row\'s features');
  await editor.actions.renameLegendEntry(0, 'transfer RNA');
  if (editor.legendRenameDialog.mode === 'scope') await editor.actions.handleLegendRenameChoice('group');
  assert.equal(editor.errorLog.value, null);
  assert.deepEqual(editor.committed, [[['tRNA', '^tRNA-Leu', TRNA, 'transfer RNA']]]);
  const names = new Map([...editor.legendEntries.value, ...editor.dormantLegendEntries.value]
    .map((entry) => [entry.originalCaption, entry.caption]));
  assert.equal(names.get('tRNA'), 'transfer RNA', 'the type row\'s features take the new name');
});

// A rename of that merged row that joins another row (onto "Glycine", a rule row of the same swatch, which joins it) writes
// every member too: the rule joins "Glycine" and the type row takes the name, so the five tRNA-Leu and tRNA-Ser
// features and the tRNA-Gly feature draw one row (D-43; the rows of one name and one swatch are one row).
const gly = { feat: 'tRNA', qual: 'product', val: '^tRNA-Gly', color: TRNA, cap: 'Glycine' };
const GLY = ruleRowId(gly);
const JOINS_GLYCINE = {
  ...TYPE_MERGED,
  rules: [leu, gly],
  rows: [...TYPE_MERGED.rows, row(GLY, TRNA, 40, { 'data-legend-name': 'Glycine' })],
  entries: [...TYPE_MERGED.entries, { caption: 'Glycine', originalCaption: GLY, color: TRNA }],
  features: () => [...TYPE_MERGED.features(), trna('g1', 'tRNA-Gly', GLY)],
  order: [LEU, 'tRNA', GLY],
  colors: [...TYPE_MERGED.colors, [GLY, TRNA]]
};

test('OV-4520: a rename of a merged rule row and type row that joins another row names the type row too', async () => {
  const editor = editorOf({ fixture: JOINS_GLYCINE, rowNamed: (name) => (name === 'Glycine' ? GLY : null) });
  // One name in one swatch joins without the Name Conflict dialog.
  await editor.actions.renameLegendEntry(0, 'Glycine');
  assert.equal(editor.legendRenameDialog.show, false);
  assert.equal(editor.errorLog.value, null);
  assert.deepEqual(editor.committed.at(-1).map(([, val, , cap]) => [val, cap]), [['^tRNA-Leu', 'Glycine'], ['^tRNA-Gly', 'Glycine']]);
  const names = new Map(editor.dormantLegendEntries.value.map((entry) => [entry.originalCaption, entry.caption]));
  assert.equal(names.get('tRNA'), 'Glycine', 'the type row\'s features join the row too');
});

// D-66: a Merge of that merged row into a row of ANOTHER color ("Glycine" in red) writes the type row's features into the
// joined row's rules in the same commit, as a type row's own Merge does: the rule and the tRNA-Ser features join "Glycine"
// in its color, so the name draws one row in one color, not the type row in its type color as a numbered second row.
const RED_GLY = { ...gly, color: RED };
const MERGES_RED = {
  ...TYPE_MERGED,
  rules: [leu, RED_GLY],
  rows: [...TYPE_MERGED.rows, row(ruleRowId(RED_GLY), RED, 40, { 'data-legend-name': 'Glycine' })],
  entries: [...TYPE_MERGED.entries, { caption: 'Glycine', originalCaption: ruleRowId(RED_GLY), color: RED }],
  features: () => [...TYPE_MERGED.features(), trna('g1', 'tRNA-Gly', ruleRowId(RED_GLY))],
  order: [LEU, 'tRNA', ruleRowId(RED_GLY)],
  colors: [...TYPE_MERGED.colors, [ruleRowId(RED_GLY), RED]]
};

test('D-66: a Merge of a merged rule row and type row into a row of another color takes every feature into that row', async () => {
  const editor = editorOf({ fixture: MERGES_RED, rowNamed: (name) => (name === 'Glycine' ? ruleRowId(RED_GLY) : null) });
  await editor.actions.renameLegendEntry(0, 'Glycine');
  assert.equal(editor.legendRenameDialog.mode, 'target', 'another color asks first');
  await editor.actions.handleLegendRenameChoice('merge');
  assert.equal(editor.errorLog.value, null);
  assert.equal(editor.committedRules.length, 1, 'one commit');
  const rules = editor.committedRules[0];
  const { winners } = await evaluatePythonRules({ features: editor.featureList.value.map((feature) => ruleFeaturePayload(feature)),
    rules, kind: 'color' });
  assert.deepEqual(winners.map((index) => (index < 0 ? null : [rules[index].color, rules[index].cap])),
    editor.featureList.value.map(() => [RED, 'Glycine']), 'every feature draws in the joined row\'s color and name');
  assert.equal(editor.dormantLegendEntries.value.some((entry) => entry.originalCaption === 'tRNA'), false,
    'the type row draws nothing, so it takes no name of its own');
});

// The same for a Merge into a color-rule group of another color that draws no row of its own (it joins no listed row).
test('D-66: a Merge of a merged rule row and type row into a group of another color without a row takes every feature', async () => {
  const ghost = { feat: 'tRNA', qual: 'product', val: '^tRNA-Nope$', color: RED, cap: 'Ghost' };
  const editor = editorOf({ fixture: { ...TYPE_MERGED, rules: [leu, ghost] } });
  await editor.actions.renameLegendEntry(0, 'Ghost');
  assert.deepEqual([editor.legendRenameDialog.mode, editor.legendRenameDialog.mergeAvailable], ['target', true]);
  await editor.actions.handleLegendRenameChoice('merge');
  assert.equal(editor.errorLog.value, null);
  const rules = editor.committedRules.at(-1);
  const { winners } = await evaluatePythonRules({ features: editor.featureList.value.map((feature) => ruleFeaturePayload(feature)),
    rules, kind: 'color' });
  assert.deepEqual(winners.map((index) => (index < 0 ? null : [rules[index].color, rules[index].cap])),
    editor.featureList.value.map(() => [RED, 'Ghost']));
});

// The same merged row, its SHOWN row the type row: a Legend order edit puts the type row "tRNA" before the rule row, so the
// rule row (one name, one swatch) is hidden, merged into the type row. The members come from the rows' identities, not
// their place: the type row, which no rule draws, is a member whether it is shown or merged (D-43).
const SHOWN_TYPE = {
  ...TYPE_MERGED,
  rows: [row('tRNA', TRNA, 0, { 'data-legend-name': 'tRNA' }),
    row(LEU, TRNA, 20, { 'data-legend-name': 'tRNA', display: 'none', 'data-legend-merged': 'tRNA' })],
  entries: [{ caption: 'tRNA', originalCaption: 'tRNA', color: TRNA }],
  order: ['tRNA', LEU],
  colors: [['tRNA', TRNA], [LEU, TRNA]]
};
const namesOf = (editor) => new Map([...editor.legendEntries.value, ...editor.dormantLegendEntries.value]
  .map((entry) => [entry.originalCaption, entry.caption]));

test('D-66: a Merge into a row of another color takes every feature when the merged row shows its type row', async () => {
  const fixture = { ...SHOWN_TYPE, rules: [leu, RED_GLY], rows: [...SHOWN_TYPE.rows, row(ruleRowId(RED_GLY), RED, 40, { 'data-legend-name': 'Glycine' })],
    entries: [...SHOWN_TYPE.entries, { caption: 'Glycine', originalCaption: ruleRowId(RED_GLY), color: RED }],
    features: MERGES_RED.features, order: [...SHOWN_TYPE.order, ruleRowId(RED_GLY)], colors: [...SHOWN_TYPE.colors, [ruleRowId(RED_GLY), RED]] };
  const editor = editorOf({ fixture, rowNamed: (name) => (name === 'Glycine' ? ruleRowId(RED_GLY) : null) });
  assert.equal(editor.actions.countLegendRowFeatures('tRNA'), 5, 'the shown type row stands for its own and the rule\'s features');
  await editor.actions.renameLegendEntry(0, 'Glycine');
  assert.equal(editor.legendRenameDialog.mode, 'target', 'another color asks first');
  await editor.actions.handleLegendRenameChoice('merge');
  assert.equal(editor.errorLog.value, null);
  assert.equal(editor.committedRules.length, 1, 'one commit');
  const rules = editor.committedRules[0];
  const { winners } = await evaluatePythonRules({ features: editor.featureList.value.map((feature) => ruleFeaturePayload(feature)),
    rules, kind: 'color' });
  assert.deepEqual(winners.map((index) => (index < 0 ? null : [rules[index].color, rules[index].cap])),
    editor.featureList.value.map(() => [RED, 'Glycine']), 'every feature draws in the joined row\'s color and name');
  assert.equal(editor.dormantLegendEntries.value.some((entry) => entry.originalCaption === 'tRNA'), false,
    'the type row draws nothing, so it takes no name of its own');
});

test('OV-4520: renaming a merged row that shows its type row names the type row and keeps it', async () => {
  const editor = editorOf({ fixture: SHOWN_TYPE });
  assert.equal(editor.actions.countLegendRowFeatures('tRNA'), 5);
  await editor.actions.renameLegendEntry(0, 'transfer RNA');
  if (editor.legendRenameDialog.mode === 'scope') await editor.actions.handleLegendRenameChoice('group');
  assert.equal(editor.errorLog.value, null);
  assert.deepEqual(editor.committed, [[['tRNA', '^tRNA-Leu', TRNA, 'transfer RNA']]]);
  assert.equal(namesOf(editor).get('tRNA'), 'transfer RNA', 'the type row\'s features take the new name');
  assert.deepEqual(editor.legendEntries.value.map((entry) => entry.originalCaption), ['tRNA'], 'the type row stays listed in its place');
  assert.equal(editor.dormantLegendEntries.value.some((entry) => entry.originalCaption === 'tRNA'), false,
    'a listed row takes its name on its listed entry');
  assert.deepEqual(editor.commitOptions.map(({ previousLegendIntents, legendPlacement }) => [previousLegendIntents, legendPlacement]),
    [[[], null]], 'the commit retires and replaces no row whose features stay drawn');
});

// One name in two swatches (HmmtDNA's "Highlighted": the `*` rule's tRNA row and the merged CDS row): a color given to
// every feature of the CDS row under that name replaces the CDS row, found by its features' rows, not the tRNA row
// the name finds first.
test('a color given to every feature of one of two rows of one name replaces that row', async () => {
  const editor = editorOf({ realLookup: true });
  const rowFeatures = editor.featureList.value.filter((feature) => feature.type === 'CDS');
  assert.equal(await editor.actions.applyColorToSelectedFeatures(rowFeatures, RED, 'Highlighted'), true);
  assert.deepEqual(editor.commitOptions.map((options) => options.previousLegendIntents), [[{ caption: STAR_CDS }]]);
});
