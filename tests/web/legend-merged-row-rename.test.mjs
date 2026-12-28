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
import { catalogRulesOver, ownCommittedRequest, synthesisOver } from './helpers/python-evaluator.mjs';
import { withDrawings } from './helpers/drawing-state.mjs';
import { ruleOwnerPorts } from './helpers/rule-preparation-ports.mjs';
import { row, svgOf } from './helpers/legend-result-svg.mjs';

import { installSvgDom } from '../../tools/svg-dom.mjs';

// The Legend owner (the real `findLegendRowNamed`) reads the displayed Result through Vue and the SVG DOM.
globalThis.window = { Vue: { ref: (value) => ({ value }), reactive: (value) => value,
  computed: (getter) => ({ get value() { return getter(); } }), nextTick: async () => {} }, DOMPurify: { sanitize: (value) => value } };
installSvgDom();
globalThis.CSS = { escape: (value) => String(value) };

const { createLegendEntryActions } = await import('../../gbdraw/web/js/app/legend/entry-actions.js');
const { displayedLegendRowColors } = await import('../../gbdraw/web/js/app/candidate-render.js');
const { createFeatureColorActions } = await import('../../gbdraw/web/js/app/feature-editor/color-actions.js');
const { createFeatureRuleActions } = await import('../../gbdraw/web/js/app/feature-editor/rule-actions.js');
const { createRulePreparation, runWhenPrepared } = await import('../../gbdraw/web/js/app/rule-matching.js');
const { legendRowRules, ruleRowId } = await import('../../gbdraw/web/js/services/specific-color-rules.js');
const { featuresOfLegendRows } = await import('../../gbdraw/web/js/services/legend-svg.js');

const ref = (value) => ({ value });
// The rule Python gives each feature (its index, -1 for none), over the rows of the features by identity.
const pythonWinners = async (features, rules) => {
  const { records } = await catalogRulesOver(() => features)({ kind: 'color', rules });
  return features.map(({ record_key: recordKey, biological_feature_id: id }) => (
    records.find((record) => record.recordKey === recordKey)?.winners.findIndex((ids) => ids.includes(id)) ?? -1));
};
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
// `realCommit`: the rename commits through the rule owner's own commit (`commitSpecificRules`: the candidate's Legend
// rows from the Legend owner's preparation, one History step, `afterCommit`), as the app wires it, not a recorder of
// what the build returns; `orderEdited`: the Legend order is the user's (a Legend order edit lists the rows).
const editorOf = ({ clicked = null, rowNamed = () => null, realLookup = false, fixture = HMMT, realCommit = false, orderEdited = false } = {}) => {
  // A copy of the fixture's rules: a commit writes the drawing's rules in place, and the next test starts from the fixture.
  const { order } = fixture;
  const rules = fixture.rules.map((rule) => ({ ...rule }));
  const svg = svgOf(fixture.rows);
  const entries = fixture.entries;
  const featureList = ref(fixture.features());
  if (clicked) clicked.feat = featureList.value.find((feature) => feature.svg_id === clicked.svg_id);
  const prepState = { svgResultIdentity: ref(null), mode: ref('circular'), results: ref([]), selectedResultIndex: ref(0),
    sessionOperationAvailability: () => null,
    extractedFeatures: featureList, biologicalFeatures: featureList, manualSpecificRules: rules };
  // The drawing members the preparation reads (`drawingInputReaders`), empty: this fixture's edits are in the rules.
  const preparation = createRulePreparation({ committedRequest: ownCommittedRequest(), state: withDrawings({
    legendEntries: ref([]), legendColorOverrides: {}, legendStrokeOverrides: {}, featureColorOverrides: {}, featureOverrides: {}, ...prepState }),
    evaluate: catalogRulesOver(() => featureList.value), synthesize: synthesisOver(() => featureList.value) });
  const palette = fixture.palette ?? { tRNA: '#e8b441', CDS: BLUE };
  const legendRows = () => ({ rules, originalLegendOrder: order, features: featureList.value, palette,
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
  const legendStrokeOverrides = { ...fixture.strokes };
  const dormantLegendEntries = ref(fixture.dormant ?? []);
  const legendEntries = ref(entries.map((entry) => ({ featureIds: [], ...entry })));
  const state = Object.assign(withDrawings({
    results: ref([{ name: 'r.svg', content: 'unchanged' }]), adv: {}, selectedResultIndex: ref(0), appliedPaletteColors: ref(palette),
    manualSpecificRules: rules, extractedFeatures: featureList, biologicalFeatures: featureList, featureColorOverrides: {}, featureOverrides: {},
    svgContainer: ref({ querySelector: (selector) => (selector === 'svg' ? svg : null) }), displayedResultMetadata: () => null,
    clickedFeature: ref(clicked), featureStyleScopeDialog, resetColorDialog: {}, legendRenameDialog,
    legendEntries, deletedLegendEntries: ref([]), dormantLegendEntries,
    legendStrokeOverrides, legendColorOverrides: {}, originalLegendOrder: ref(order),
    originalLegendColors: ref(Object.fromEntries(fixture.colors)),
    featureStrokeOverrides: {}, skipCaptureBaseConfig: ref(false), skipExtractOnSvgChange: ref(false),
    addedLegendCaptions: ref(new Set()), errorLog, svgContent: ref(null)
  }), { sessionOperationAvailability: () => null, legendKeyIsStale: () => false });
  state.activeDrawing().legendOrderEdited.value = orderEdited;
  const steps = [];
  const shows = [];
  const realOwner = realCommit ? realRuleOwner(state, svg, steps, shows) : null;
  const actions = createFeatureColorActions({ readDrawnTracks: () => [], runUndoableCheckpoint: (_label, fn) => fn(),
    writeLegendRowColor: () => {}, findLegendRowNamed: realLookup ? realRowNamed(state) : rowNamed,
    state,
    nextTick: async () => {},
    runWithRuleMatches: (next, commit) => runWhenPrepared(prepState, () => [preparation.prepare(next)], commit),
    commitSpecificRules: realOwner ? realOwner.commitSpecificRules : async (next, _label, options) => {
      commitOptions.push(options);
      const built = await next(rules, (rule, patch) => ({ ...rule, ...patch }), () => featureList.value, legendRows);
      committedRules.push(Array.isArray(built) ? built : built.rules);
      committed.push(committedRules.at(-1).map(({ feat, val, color, cap }) => [feat, val, color, cap]));
      options.afterCommit?.(Array.isArray(built) ? [] : built.legend ?? []);
      return true;
    },
    effectiveLegendCaptions: () => (feature) => feature.legendCaption,
    getLegendRowRules: (_drawing, key) => legendRowRules(key, legendRows()),
    otherLegendRowType: realOwner ? realOwner.otherLegendRowType : () => null,
    ...(realOwner ? { legendEntryName: realOwner.legendEntryName } : {}),
    getFeatureQualifier: (feature) => ({ qual: 'hash', val: feature.svg_id }),
    findFeaturesWithSameDisplayedLabel: () => [], findFeaturesWithSameIndividualLabel: () => [],
    getDisplayedFeatureLabel: (feature) => feature.product, getIndividualFeatureLabel: (feature) => feature.product,
    groupColorRules: ruleOwner.groupColorRules, reviseColorRules: ruleOwner.reviseColorRules,
    findMatchingRegexRule: ruleOwner.findMatchingRegexRule, countFeaturesMatchingRule: ruleOwner.countFeaturesMatchingRule,
    findExistingColorForCaption: ruleOwner.findExistingColorForCaption, readUserDefaultColor: () => null, setDefaultColor: () => {},
    getFeatureElements: () => [], getFeatureFillElements: () => []
  });
  return { actions, state, steps, shows, committed, committedRules, commitOptions, legendRenameDialog, featureStyleScopeDialog, legendStrokeOverrides, featureList, errorLog,
    legendEntries, dormantLegendEntries, realOwner };
};

// The rule owner over the editor's own state, with a real preparation, the Legend owner's preparation of the rows a
// commit draws, the Legend owner's row names, and a History that records each step it takes (`steps`: its label, and
// whether it changed the rules and the Legend strokes), and the options of each show a commit makes (`shows`).
const realRuleOwner = (state, svg, steps, shows) => {
  Object.assign(state, { svgResultIdentity: ref(null), mode: ref('circular'), labelReflowProcessing: ref(false), newSpecRule: {},
    specificRulePresets: [], selectedSpecificPreset: ref(''), specificRulePresetLoading: ref(false), editableLabels: ref([]) });
  const rows = () => state.extractedFeatures.value;
  const preparation = createRulePreparation({ committedRequest: ownCommittedRequest(), state, evaluate: catalogRulesOver(rows),
    synthesize: synthesisOver(rows) });
  const legend = createLegendEntryActions({ state, readLegendRowColors: (drawing) => displayedLegendRowColors(state, drawing, []) });
  legend.readLegendRowNames();
  const transact = async (label, commit) => {
    const read = () => [state.activeDrawing().manualSpecificRules, state.activeDrawing().legendStrokeOverrides].map((value) => JSON.stringify(value));
    const [rules, strokes] = read();
    const outcome = await commit();
    const [rulesAfter, strokesAfter] = read();
    steps.push({ label, outcome: outcome !== false, rulesChanged: rules !== rulesAfter, strokesChanged: strokes !== strokesAfter });
    return outcome;
  };
  const owner = createFeatureRuleActions({ state, ref, computed: (get) => ({ get value() { return get(); } }), watch: () => () => {},
    nextTick: async () => {}, ...ruleOwnerPorts(preparation), prepareFileLegendEntries: legend.prepareFileLegendEntries,
    moveLegendRecords: () => assert.fail('no row moves'), runUndoable: transact, runUndoableCheckpoint: transact,
    projectPaletteAndRules: (options) => { shows.push(options); return true; }, ports: { requestAutomaticRerender: () => true } });
  // The Legend owner's name of a listed row, as the app wires it: the displayed Result's drawn name (V-OD27).
  return { ...owner, legendEntryName: legend.legendEntryName };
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
  const winners = await pythonWinners(editor.featureList.value, rules);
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
  const winners = await pythonWinners(editor.featureList.value, rules);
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
  const winners = await pythonWinners(editor.featureList.value, rules);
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

// OV-4600, OV-4601 (HmmtDNA, as the Web draws it): rules `tRNA product ^tRNA-Ser$ #e8b441 "tRNA"` and `tRNA product
// ^tRNA-Leu$ #cc3333 "Leucine"`. The tRNA features no rule draws are in tRNA's "other" row (`other tRNAs`), renamed
// "tRNA" (a name on the type's key, V-OD27), so it and the Ser rule row are one row of one name and one swatch; a Legend
// order edit lists the "other" row first, so it is the shown row and the Ser rule row is merged into it.
const SER = { feat: 'tRNA', qual: 'product', val: '^tRNA-Ser$', color: TRNA, cap: 'tRNA' };
const LEUCINE = { feat: 'tRNA', qual: 'product', val: '^tRNA-Leu$', color: RED, cap: 'Leucine' };
const [SER_ROW, LEUCINE_ROW] = [ruleRowId(SER), ruleRowId(LEUCINE)];
const OTHER_SHOWN = {
  rules: [SER, LEUCINE],
  rows: [row(LEUCINE_ROW, RED, 0, { 'data-legend-name': 'Leucine' }),
    row('other tRNAs', TRNA, 20, { 'data-legend-name': 'tRNA' }),
    row(SER_ROW, TRNA, 40, { 'data-legend-name': 'tRNA', display: 'none', 'data-legend-merged': 'other tRNAs' })],
  entries: [{ caption: 'Leucine', originalCaption: LEUCINE_ROW, color: RED }, { caption: 'other tRNAs', originalCaption: 'other tRNAs', color: TRNA },
    { caption: 'tRNA', originalCaption: SER_ROW, color: TRNA }],
  dormant: [{ caption: 'tRNA', originalCaption: 'tRNA', featureIds: [] }],
  features: () => [trna('s1', 'tRNA-Ser', SER_ROW), trna('s2', 'tRNA-Ser', SER_ROW), trna('l1', 'tRNA-Leu', LEUCINE_ROW),
    trna('g1', 'tRNA-Gly', 'other tRNAs'), trna('g2', 'tRNA-Gly', 'other tRNAs')],
  order: [LEUCINE_ROW, 'other tRNAs', SER_ROW],
  colors: [[LEUCINE_ROW, RED], ['other tRNAs', TRNA], [SER_ROW, TRNA]]
};
const drawnBy = async (editor) => {
  const rules = editor.state.activeDrawing().manualSpecificRules;
  const winners = await pythonWinners(editor.featureList.value, rules);
  return winners.map((index) => (index < 0 ? null : [rules[index].color, rules[index].cap]));
};

// OV-4600: a rename that keeps the color writes every member, committed through the rule owner's own commit: the Ser
// rule takes the name and the "other" row's name on the type's key takes it, in one History step that changes the rules
// (so Undo takes it back); not a "name only" rename of the shown "other" row that writes nothing.
test('OV-4600: a rename of a merged row whose shown row is the "other" row writes every member in one step', async () => {
  const editor = editorOf({ fixture: OTHER_SHOWN, realCommit: true, orderEdited: true });
  await editor.actions.renameLegendEntry(1, 'Transfer RNA');
  assert.equal(editor.legendRenameDialog.show, false, 'a rename that keeps the color asks nothing');
  assert.equal(editor.errorLog.value, null);
  assert.deepEqual(await drawnBy(editor), [[TRNA, 'Transfer RNA'], [TRNA, 'Transfer RNA'], [RED, 'Leucine'], null, null]);
  assert.deepEqual(editor.steps.map(({ outcome, rulesChanged }) => [outcome, rulesChanged]), [[true, true]], 'one History step of the rename');
  assert.equal(namesOf(editor).get('tRNA'), 'Transfer RNA', 'the "other" row\'s features take the new name');
  assert.deepEqual(editor.legendEntries.value.map((entry) => entry.originalCaption).slice(0, 2), [LEUCINE_ROW, 'other tRNAs'], 'the shown row stays in its place');
});

// OV-4601: a rename of that row onto "Leucine" (a tRNA rule row of another color) offers the Merge, as with the rule
// row shown (D-66): the row's features are those of every member, so it draws one feature type, tRNA, as "Leucine" does.
test('OV-4601: a Merge of a merged row whose shown row is the "other" row into a row of another color takes every feature', async () => {
  const editor = editorOf({ fixture: OTHER_SHOWN, realCommit: true, orderEdited: true, rowNamed: (name) => (name === 'Leucine' ? LEUCINE_ROW : null) });
  await editor.actions.renameLegendEntry(1, 'Leucine');
  assert.deepEqual([editor.legendRenameDialog.mode, editor.legendRenameDialog.mergeAvailable], ['target', true], 'the Merge is offered');
  await editor.actions.handleLegendRenameChoice('merge');
  assert.equal(editor.errorLog.value, null);
  assert.deepEqual(await drawnBy(editor), editor.featureList.value.map(() => [RED, 'Leucine']), 'every tRNA feature draws in "Leucine"');
  assert.deepEqual(editor.steps.map(({ outcome, rulesChanged }) => [outcome, rulesChanged]), [[true, true]], 'one History step of the Merge');
});

// R6A's target side: a rename of another tRNA row ("Leucine") onto that merged row, whose shown row is the "other" row,
// offers the Merge: the target's feature types are those of every row it stands for (`renamedRowFeatures`), tRNA, as
// the source side reads them; not none, as for an "other" row alone (D-23). After the Merge the "Leucine" feature draws
// in the merged row's name and color.
test('a rename onto a merged row whose shown row is the "other" row offers the Merge and takes the merged row', async () => {
  const editor = editorOf({ fixture: OTHER_SHOWN, realCommit: true, orderEdited: true, rowNamed: (name) => (name === 'tRNA' ? 'other tRNAs' : null) });
  await editor.actions.renameLegendEntry(0, 'tRNA');
  assert.deepEqual([editor.legendRenameDialog.mode, editor.legendRenameDialog.mergeAvailable], ['target', true], 'the Merge is offered');
  await editor.actions.handleLegendRenameChoice('merge');
  assert.equal(editor.errorLog.value, null);
  assert.deepEqual(await drawnBy(editor), [[TRNA, 'tRNA'], [TRNA, 'tRNA'], [TRNA, 'tRNA'], null, null], 'the "Leucine" feature joins "tRNA"');
  assert.deepEqual(editor.steps.map(({ outcome, rulesChanged }) => [outcome, rulesChanged]), [[true, true]], 'one History step of the Merge');
});

// OV-4650 (HmmtDNA, the v0.14.5 Reset fill Session after Load, D-71): rules `rRNA product ^s-rRNA$ #ff00ff "small rRNA"`
// and the Reset fill rule read as `rRNA hash <s-rRNA> palette ""`, which draws s-rRNA as a feature of no rule
// (`drawsAsTypeColor`), in the type's row `rRNA`; l-rRNA no rule draws. The Load keeps the saved figure, whose `rRNA` row
// shows the name it was drawn with, "other rRNAs". A Legend-tab rename of that row names the type's row only (D-23): no
// rule is written or retired (no rule `rRNA product ^l-rRNA$`, the s-rRNA feature stays on its Reset rule), and the
// row's features take the new name.
const RRNA = '#71ee7d';
const SMALL = { feat: 'rRNA', qual: 'product', val: '^s-rRNA$', color: '#ff00ff', cap: 'small rRNA' };
const RESET = { feat: 'rRNA', qual: 'hash', val: '^f24a47546@record-1$', color: 'palette', cap: '' };
const rrna = (id, product) => ({ id, svg_id: id, record_key: 'record-1', biological_feature_id: id, type: 'rRNA', product,
  legendCaption: 'rRNA', qualifiers: { product: [product] }, start: 1, end: 900 });
const RESET_LOADED = {
  rules: [SMALL, RESET],
  rows: [row('rRNA', RRNA, 0, { 'data-legend-name': 'other rRNAs' })],
  entries: [{ caption: 'rRNA', originalCaption: 'rRNA', color: RRNA }],
  features: () => [rrna('f24a47546', 's-rRNA'), rrna('f9c0d1e2a', 'l-rRNA')],
  order: ['rRNA'],
  colors: [['rRNA', RRNA]],
  palette: { rRNA: RRNA, tRNA: TRNA, CDS: BLUE }
};

test('OV-4650: a Legend-tab rename of a type row a Reset fill rule draws in names the row and writes no rule', async () => {
  const editor = editorOf({ fixture: RESET_LOADED, realCommit: true });
  assert.deepEqual(await drawnBy(editor), [['palette', ''], null], 'the Reset rule draws s-rRNA, no rule draws l-rRNA');
  await editor.actions.renameLegendEntry(0, 'Ribosomal RNA');
  if (editor.legendRenameDialog.mode === 'scope') await editor.actions.handleLegendRenameChoice('group');
  assert.equal(editor.errorLog.value, null);
  assert.deepEqual(editor.state.activeDrawing().manualSpecificRules, [SMALL, RESET], 'no rule is written or retired');
  assert.equal(namesOf(editor).get('rRNA'), 'Ribosomal RNA', 'the type row takes the name');
  assert.deepEqual(editor.legendEntries.value.map((entry) => entry.originalCaption), ['rRNA'], 'the row stays listed in its place');
});

// OV-4763 (D-105, PD-OI-061 revision 4: a pick from the list puts the features into that item): a group row "X" (rules
// ^A$ and ^B$ in red, B's row merged into A's) with a Legend stroke, stored on each key the row stands for (D-35). A pick
// of "X" from the popup of the CDS feature C, drawn in the CDS row with D, for C only, writes C's rule into the group, and its row
// takes the row's stroke in the same History step (Undo takes both back), so Generate draws one stroked row "X", not
// "X (1)" stroked and "X (2)" in gray. Control: the same rule added in the Color rules table is a new row the user did
// not ask to join (the receipt: a Legend edit belongs to its row), so it takes no stroke and Generate numbers the rows.
const RULE_A = { feat: 'CDS', qual: 'product', val: '^A$', color: RED, cap: 'X' };
const RULE_B = { ...RULE_A, val: '^B$' };
const RULE_C = { ...RULE_A, val: '^C$' };
const [A_ROW, B_ROW, C_ROW] = [RULE_A, RULE_B, RULE_C].map((rule) => ruleRowId(rule));
const LINE = { strokeColor: '#0000ff', strokeWidth: 3 };
const STROKED_X = {
  rules: [RULE_A, RULE_B],
  rows: [row(A_ROW, RED, 0, { 'data-legend-name': 'X' }), row(B_ROW, RED, 20, { 'data-legend-name': 'X', display: 'none', 'data-legend-merged': A_ROW }),
    row('CDS', BLUE, 40)],
  entries: [{ caption: 'X', originalCaption: A_ROW, color: RED }, { caption: 'CDS', originalCaption: 'CDS', color: BLUE }],
  features: () => [cds('a1', 'A', A_ROW), cds('b1', 'B', B_ROW), cds('c1', 'C', 'CDS'), cds('d1', 'D', 'CDS')],
  order: [A_ROW, B_ROW, 'CDS'],
  colors: [[A_ROW, RED], [B_ROW, RED], ['CDS', BLUE]],
  strokes: { [A_ROW]: LINE, [B_ROW]: LINE }
};

test('OV-4763: a pick of a stroked group from the popup\'s list gives the joined feature\'s row the group row\'s stroke', async () => {
  const editor = editorOf({ fixture: STROKED_X, realCommit: true, clicked: { svg_id: 'c1', legendName: 'CDS', appliedLegendName: 'CDS' } });
  await editor.actions.joinLegendGroup({ name: 'X', color: RED });
  assert.equal(editor.legendRenameDialog.mode, 'scope', 'the pick asks for which features of the CDS row');
  await editor.actions.handleLegendRenameChoice('single');
  assert.equal(editor.errorLog.value, null);
  assert.deepEqual(editor.state.activeDrawing().manualSpecificRules, [RULE_C, RULE_A, RULE_B], 'C joins the group before its first rule');
  assert.deepEqual(editor.state.activeDrawing().legendStrokeOverrides, { [A_ROW]: LINE, [B_ROW]: LINE, [C_ROW]: LINE },
    'the row C\'s rule draws takes the group row\'s stroke');
  assert.deepEqual(editor.steps.map(({ outcome, rulesChanged, strokesChanged }) => [outcome, rulesChanged, strokesChanged]), [[true, true, true]],
    'the rule and the stroke are one History step');
});

test('OV-4763 control: the same rule added in the Color rules table takes no stroke', async () => {
  const editor = editorOf({ fixture: STROKED_X, realCommit: true });
  Object.assign(editor.state.newSpecRule, RULE_C);
  const { document } = globalThis;
  globalThis.document = { querySelector: () => null };
  await editor.realOwner.addSpecificRule().finally(() => { globalThis.document = document; });
  assert.equal(editor.errorLog.value, null);
  assert.deepEqual(editor.state.activeDrawing().manualSpecificRules, [RULE_A, RULE_B, RULE_C], 'the rule is added');
  assert.deepEqual(editor.state.activeDrawing().legendStrokeOverrides, { [A_ROW]: LINE, [B_ROW]: LINE }, 'no stroke is copied');
});

// OV-4763 (D-110): every join the user chose puts the features into the joined item, not only a pick from the list. A
// typed name that joins a group of the row's color with no dialog, and a dialog's Merge into, give the rows the write
// writes the joined row's Legend-only records, which replace the joining row's own records in the same History step
// (Undo takes the rules and the records back together), so Generate draws one stroked row "X", not "X (1)" / "X (2)".
const OWN_LINE = { strokeColor: '#00ff00', strokeWidth: 1 };
const RULE_Y = { ...RULE_C, cap: 'Y' };
const STROKED_X_AND_Y = {
  ...STROKED_X,
  rules: [RULE_A, RULE_B, RULE_Y],
  rows: [...STROKED_X.rows.slice(0, 2), row(C_ROW, RED, 40, { 'data-legend-name': 'Y' }), row('CDS', BLUE, 60)],
  entries: [STROKED_X.entries[0], { caption: 'Y', originalCaption: C_ROW, color: RED }, STROKED_X.entries[1]],
  features: () => [cds('a1', 'A', A_ROW), cds('b1', 'B', B_ROW), cds('c1', 'C', C_ROW), cds('d1', 'D', 'CDS')],
  order: [A_ROW, B_ROW, C_ROW, 'CDS'],
  colors: [[A_ROW, RED], [B_ROW, RED], [C_ROW, RED], ['CDS', BLUE]],
  strokes: { [A_ROW]: LINE, [B_ROW]: LINE, [C_ROW]: OWN_LINE }
};
const historySteps = (editor) => editor.steps.map(({ outcome, rulesChanged, strokesChanged }) => [outcome, rulesChanged, strokesChanged]);

test('OV-4763: a typed name that joins a stroked row of its color gives the row the joined row\'s stroke, not its own', async () => {
  const editor = editorOf({ fixture: STROKED_X_AND_Y, realCommit: true, rowNamed: (name) => (name === 'X' ? A_ROW : null) });
  await editor.actions.renameLegendEntry(1, 'X');
  assert.equal(editor.legendRenameDialog.show, false, 'one name in one swatch joins with no dialog');
  assert.equal(editor.errorLog.value, null);
  assert.deepEqual(editor.state.activeDrawing().manualSpecificRules.map(({ val, cap }) => [val, cap]),
    [['^A$', 'X'], ['^B$', 'X'], ['^C$', 'X']], 'C\'s rule takes the group\'s name in its place');
  assert.deepEqual(editor.state.activeDrawing().legendStrokeOverrides, { [A_ROW]: LINE, [B_ROW]: LINE, [C_ROW]: LINE },
    'the joined row\'s stroke replaces the row\'s own stroke');
  assert.deepEqual(historySteps(editor), [[true, true, true]], 'the rule and the stroke are one History step');
});

test('OV-4763: a rule row with its own stroke that joins a row with no stroke by a typed name is left with no stroke', async () => {
  const editor = editorOf({ fixture: { ...STROKED_X_AND_Y, strokes: { [C_ROW]: OWN_LINE } }, realCommit: true,
    rowNamed: (name) => (name === 'X' ? A_ROW : null) });
  await editor.actions.renameLegendEntry(1, 'X');
  assert.equal(editor.legendRenameDialog.show, false, 'one name in one swatch joins with no dialog');
  assert.equal(editor.errorLog.value, null);
  assert.deepEqual(editor.state.activeDrawing().manualSpecificRules.map(({ val, cap }) => [val, cap]),
    [['^A$', 'X'], ['^B$', 'X'], ['^C$', 'X']], 'C\'s rule takes the group\'s name in its place');
  assert.deepEqual(editor.state.activeDrawing().legendStrokeOverrides, {},
    'the joined row has no stroke, so the row C\'s rule draws loses its own');
  assert.deepEqual(historySteps(editor), [[true, true, true]], 'the rule and the stroke are one History step');
});

test('OV-4763: a Merge of a stroked type row into a stroked group gives its rows the group row\'s stroke', async () => {
  const editor = editorOf({ fixture: { ...STROKED_X, strokes: { ...STROKED_X.strokes, CDS: OWN_LINE } }, realCommit: true,
    rowNamed: (name) => (name === 'X' ? A_ROW : null) });
  await editor.actions.renameLegendEntry(1, 'X');
  assert.equal(editor.legendRenameDialog.mode, 'target', 'another color asks first');
  await editor.actions.handleLegendRenameChoice('merge');
  assert.equal(editor.errorLog.value, null);
  const rules = editor.state.activeDrawing().manualSpecificRules;
  const written = rules.filter((rule) => ![A_ROW, B_ROW].includes(ruleRowId(rule)));
  assert.ok(written.length > 0 && written.every((rule) => rule.cap === 'X' && rule.color === RED), 'the type row\'s features join the group');
  assert.deepEqual(editor.state.activeDrawing().legendStrokeOverrides,
    Object.fromEntries([[A_ROW, LINE], [B_ROW, LINE], ...written.map((rule) => [ruleRowId(rule), LINE])]),
    'each written row takes the group row\'s stroke; the type row\'s own stroke goes with it');
  assert.deepEqual(historySteps(editor), [[true, true, true]], 'the rules and the strokes are one History step');
});

test('OV-4763: a Merge into a group row with no stroke leaves the joining row\'s own stroke behind', async () => {
  const editor = editorOf({ fixture: { ...STROKED_X, strokes: { CDS: OWN_LINE } }, realCommit: true,
    rowNamed: (name) => (name === 'X' ? A_ROW : null) });
  await editor.actions.renameLegendEntry(1, 'X');
  await editor.actions.handleLegendRenameChoice('merge');
  assert.equal(editor.errorLog.value, null);
  assert.deepEqual(editor.state.activeDrawing().legendStrokeOverrides, {}, 'the joined item has no stroke, so its new rows have none');
  assert.deepEqual(historySteps(editor), [[true, true, true]], 'the rules and the strokes are one History step');
});

// D-106 addendum 5: a whole-row rename of a drawn rule row typed in the Legend tab writes only its rule's caption (the
// row keeps its key, its rule's selector) and adds or retires no row; its commit shows the Legend structure at once,
// as every other Legend edit does, so the shared compile names the row by the caption before Generate. It used to show
// the fills alone, and the row kept Python's written name until the next Legend edit or Generate.
const ONE = { rules: [literal], rows: [row(LITERAL, BLUE, 0, { 'data-legend-name': 'Highlighted' })],
  entries: [{ caption: 'Highlighted', originalCaption: LITERAL, color: BLUE }], features: () => [cds('n1', 'ND1', LITERAL)],
  order: [LITERAL], colors: [[LITERAL, BLUE]] };
test('a Legend-tab rename of a drawn rule row shows the Legend structure at once (D-106)', async () => {
  const editor = editorOf({ fixture: ONE, realCommit: true });
  await editor.actions.renameLegendEntry(0, 'Renamed');
  if (editor.legendRenameDialog.mode === 'scope') await editor.actions.handleLegendRenameChoice('group');
  assert.equal(editor.errorLog.value, null);
  assert.deepEqual(editor.state.activeDrawing().manualSpecificRules.map(({ val, cap }) => [val, cap]), [['^ND1$', 'Renamed']]);
  assert.deepEqual(editor.shows.map(({ prepareRules, legendRows }) => [prepareRules, legendRows]),
    [[false, { add: [], retire: [] }]], 'one show, with the Legend structure and no row added or retired');
});

// OV-4870: a Legend name typed in the feature popup on the only feature of a rule row recaptions that rule (the build
// returns a new rule of the same selector), and its commit shows the Legend structure at once, as the Legend-tab rename
// above does, so the live preview names the row before Generate. It used to show the fills alone: the commit found
// the revised rule by its index among the rows the build revised, and a build Python answers revises none.
test('OV-4870: a popup Legend name on a rule row\'s only feature shows the Legend structure at once', async () => {
  const editor = editorOf({ fixture: ONE, realCommit: true,
    clicked: { svg_id: 'n1', color: BLUE, legendName: 'Renamed', appliedLegendName: LITERAL } });
  await editor.actions.handleLegendNameCommit();
  if (editor.legendRenameDialog.mode === 'scope') await editor.actions.handleLegendRenameChoice('group');
  assert.equal(editor.errorLog.value, null);
  assert.deepEqual(editor.state.activeDrawing().manualSpecificRules.map(({ val, cap }) => [val, cap]), [['^ND1$', 'Renamed']]);
  assert.deepEqual(editor.shows.map(({ prepareRules, legendRows }) => [prepareRules, legendRows]),
    [[false, { add: [], retire: [] }]], 'one show, with the Legend structure and no row added or retired');
});
