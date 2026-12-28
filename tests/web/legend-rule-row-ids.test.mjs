// Stable Legend row identity (form ② option B): a rule row is keyed by its rule's selector
// (`ruleRowId`), never by its caption or color. Pins the readings of the outcomes: V7 (a removed
// rule's row records retire, so a rule added again starts without them), V8 (a recolor that splits a row of two
// rules keeps each rule's records), and the OV-3807 batch leaf (a type row's rename reaches Python whichever
// Result of a batch draws a rule row captioned like the type).
import assert from 'node:assert/strict';
import test from 'node:test';

import { installSvgDom } from '../../tools/svg-dom.mjs';
import { ownCommittedRequest } from './helpers/python-evaluator.mjs';

installSvgDom();
globalThis.CSS ||= { escape: (value) => String(value) };

const { ruleRowId, movedRuleRows, retiredRuleRows } = await import('../../gbdraw/web/js/services/specific-color-rules.js');
const { PAINT_SLICE, retireRuleRowRecords } = await import('../../gbdraw/web/js/services/drawing/paint.js');
const { legendEditConfigLeaves } = await import('../../gbdraw/web/js/services/legend-draft-rows.js');

const FILLS = { palette: { CDS: '#54bcf8', rRNA: '#71ee7d', default: '#d3d3d3' }, types: ['CDS', 'rRNA'] };
const ND1 = { feat: 'CDS', qual: 'gene', val: '^ND1$', color: '#e63946', cap: 'Hits' };
const COX1 = { feat: 'CDS', qual: 'gene', val: '^COX1$', color: '#e63946', cap: 'Hits' };
const OTHER = { feat: 'rRNA', qual: 'product', val: '12S', color: '#123456', cap: '12S' };
const idOf = (rule) => ruleRowId(rule);
const { biologicalFeatureKey } = await import('../../gbdraw/web/js/services/feature-catalog.js');
// A feature's identity in record `record-1`, the key its edits are stored under.
const idKey = (/** @type {string} */ id) => biologicalFeatureKey('record-1', id);
// Python's color rule matches over `features` (all of record `record-1`), for a preparation's `evaluate`: a rule
// takes a feature of its type whose first value of its qualifier its pattern finds.
const regexRuleMatchesOver = (features) => async ({ rules: read }) => {
  const matches = read.map((rule) => features.filter((feature) => (
    rule.feat === feature.type && new RegExp(rule.val).test(String(feature.qualifiers?.[rule.qual]?.[0] ?? ''))
  )).map((feature) => feature.biological_feature_id));
  return { records: [{ recordKey: 'record-1', matches, priorities: matches.map((ids) => ids.map(() => 0)), winners: matches.map(() => []) }] };
};

test('a rule row id is its selector: caption and color do not change it', () => {
  assert.equal(idOf(ND1), 'rule:["CDS","gene","^ND1$"]');
  assert.equal(idOf({ ...ND1, cap: 'Marker', color: '#2a9d8f' }), idOf(ND1));
  assert.notEqual(idOf(COX1), idOf(ND1), 'two rules of one caption and color are two rows');
});

test('V7: removing a rule retires its row records; adding it again starts without them', () => {
  const retired = retiredRuleRows([ND1, OTHER], [OTHER], FILLS, new Map());
  assert.deepEqual([...retired], [idOf(ND1)]);

  const id = idOf(ND1);
  const keep = idOf(OTHER);
  const members = {
    legendColorOverrides: { [id]: '#000000', [keep]: '#111111' },
    legendStrokeOverrides: { [id]: { color: '#000000', width: 2 }, [keep]: { color: '#111111', width: 1 } },
    legendEntries: { value: [{ caption: 'Renamed', originalCaption: id }, { caption: '12S', originalCaption: keep }] },
    deletedLegendEntries: { value: [{ caption: 'Hits', originalCaption: id }] },
    dormantLegendEntries: { value: [{ caption: 'Dormant', originalCaption: id }] }
  };
  const slice = PAINT_SLICE.create(members).handle;
  retireRuleRowRecords(slice, retired);
  assert.deepEqual(members.legendColorOverrides, { [keep]: '#111111' });
  assert.deepEqual(members.legendStrokeOverrides, { [keep]: { color: '#111111', width: 1 } });
  assert.deepEqual(members.legendEntries.value, [{ caption: id, originalCaption: id }, { caption: '12S', originalCaption: keep }],
    'the retired rename shows the key again');
  assert.deepEqual(members.deletedLegendEntries.value, [], 'the deletion of the removed rule retires (s42 residual)');
  assert.deepEqual(members.dormantLegendEntries.value, []);

  // Adding the same rule again draws the same id, which now has no record.
  assert.deepEqual([...retiredRuleRows([OTHER], [ND1, OTHER], FILLS, new Map())], []);
  assert.equal(idOf({ ...ND1 }), id);
  assert.equal(members.legendColorOverrides[id], undefined);
  assert.equal(members.legendStrokeOverrides[id], undefined);
});

test('V7: a commit that keeps every rule retires nothing', () => {
  assert.deepEqual([...retiredRuleRows([ND1, OTHER], [OTHER, ND1], FILLS, new Map())], []);
  const members = { legendColorOverrides: { [idOf(ND1)]: '#000000' } };
  retireRuleRowRecords(PAINT_SLICE.create(members).handle, new Set());
  assert.deepEqual(members.legendColorOverrides, { [idOf(ND1)]: '#000000' });
});

test('V8: recoloring one of two rules of one row splits it; both rows keep their records', () => {
  const current = [ND1, COX1];
  for (const recolored of [[{ ...ND1, color: '#2a9d8f' }, COX1], [ND1, { ...COX1, color: '#2a9d8f' }]]) {
    assert.deepEqual([...movedRuleRows(current, recolored, FILLS)], [], 'a color change moves no record');
    assert.deepEqual([...retiredRuleRows(current, recolored, FILLS, new Map())], [], 'and retires none');
    assert.deepEqual(recolored.map(idOf), current.map(idOf), 'each rule keeps its row id');
  }
  // Recolor back: the ids are still the same, so nothing is left under a key no row draws.
  assert.deepEqual([...movedRuleRows([{ ...ND1, color: '#2a9d8f' }, COX1], current, FILLS)], []);
});

test('a selector edit moves the row records old id -> new id; a caption edit moves none', () => {
  const edited = { ...ND1, val: '^ND2$' };
  assert.deepEqual([...movedRuleRows([ND1, COX1], [edited, COX1], FILLS)], [[idOf(ND1), idOf(edited)]]);
  assert.deepEqual([...retiredRuleRows([ND1, COX1], [edited, COX1], FILLS, movedRuleRows([ND1, COX1], [edited, COX1], FILLS))], []);
  assert.deepEqual([...movedRuleRows([ND1, COX1], [{ ...ND1, cap: 'Marker' }, COX1], FILLS)], []);
});

test('OV-3807: in a batch, a type row rename reaches Python although another Result draws a rule row captioned like it', () => {
  const rule = { feat: 'rRNA', qual: 'product', val: '12S', color: '#123456', cap: 'CDS' };
  const results = {
    renderedFeaturesByResult: [[{ type: 'CDS' }], [{ type: 'CDS' }, { type: 'rRNA', qualifiers: { product: ['12S'] } }]],
    palette: FILLS.palette
  };
  const ruleId = idOf(rule);
  const leaves = legendEditConfigLeaves({
    legendEntries: [
      { caption: 'Genes', originalCaption: 'CDS', color: '#54bcf8', xPos: 0, yPos: 0, featureIds: [] },
      { caption: 'Renamed rule', originalCaption: ruleId, color: '#123456', xPos: 0, yPos: 0, featureIds: [] }
    ],
    deletedLegendEntries: [],
    originalLegendOrder: ['CDS', ruleId],
    rules: [rule],
    results,
    canvasPadding: { top: 0, right: 0, bottom: 0, left: 0 },
    pythonRowKeys: ['CDS', ruleId]
  });
  assert.deepEqual(leaves, { 'objects.legends.row_names': [['CDS', 'Genes']] },
    'the leaf names the type row by its key; the rule row is a different key, renamed through its rule');
});

// OV-3811: a Legend stroke on a rule row reaches the features of that rule, by the row id. Every feature a rule
// colors carries a fill record of the rule's caption and color (`refreshFeatureOverrides`); under option B that
// caption and color name no row (two rules of one caption and color draw two rows), so the record leaves the feature
// in the row of the rule it takes (`editLegendRow`), as Generate draws it.
test('OV-3811: a stroke on a rule row reaches that rule\'s features; a fill record of the rule names no row', async () => {
  const { drawnFeatureRowKeys } = await import('../../gbdraw/web/js/services/specific-color-rules.js');
  const { legendRowFeatureIds } = await import('../../gbdraw/web/js/services/legend-svg.js');
  const { editLegendRow } = await import('../../gbdraw/web/js/app/candidate-render.js');
  const { ruleKey } = await import('../../gbdraw/web/js/services/rule-matchers.js');
  const { recordColorMatches, requestWithoutResources } = await import('./helpers/rule-matches.mjs');
  const genes = { f_nd1: '^ND1$', f_cox1: '^COX1$', f_cox2: null };
  for (const rules of [[{ ...ND1, cap: 'Marker' }], [ND1, COX1]]) {
    const features = Object.keys(genes).map((svg_id) => ({ svg_id, record_key: 'record-1', biological_feature_id: svg_id, type: 'CDS' }));
    const keys = rules.map(ruleKey);
    recordColorMatches(requestWithoutResources(), features, keys, (index) => {
      const matched = keys.flatMap((key, at) => (rules[at].val === genes[features[index].svg_id] ? [at] : []));
      return { matched, priorities: matched.map(() => 0) };
    });
    const context = { rules, features, palette: FILLS.palette };
    // The fill record each colored feature carries: the caption and color of the rule it takes.
    const edits = new Map(rules.map((rule) => [Object.keys(genes).find((id) => genes[id] === rule.val), { color: rule.color, caption: rule.cap }]));
    const rows = drawnFeatureRowKeys(context, { editRowOf: (feature) => editLegendRow(edits.get(feature.svg_id), rules) });
    const featureRows = features.map((feature) => [feature.svg_id, rows.keyOf(feature)]);
    const reach = { listedIds: [], namedIds: [], ownStrokes: new Map() };
    for (const rule of rules) {
      const featureId = Object.keys(genes).find((id) => genes[id] === rule.val);
      assert.deepEqual(legendRowFeatureIds(reach, idOf(rule), featureRows), { reached: [featureId], pending: [] },
        `${rules.length} rule(s): the stroke on ${idOf(rule)} reaches ${featureId}`);
    }
    assert.equal(rows.keyOf(features[2]), 'other proteins', 'a feature of no rule stays in its type\'s other row');
  }
});

// RB2 finding 2: a feature color edit that carries the caption and color of a rule puts a feature no captioned rule
// takes in the row of the first rule of that caption and color, by the rule's id; the Legend editor (its count, the
// scope dialog) and the compile (a Legend row stroke's reach at Generate) read the one owner `editLegendRow`, as both
// did on dev (there by the caption and color's allocation). A feature a captioned rule takes stays in its rule's row.
test('a color edit in a rule\'s caption and color puts a feature of no rule in that rule\'s row for the editor and the compile', async () => {
  const { drawnFeatureRowKeys } = await import('../../gbdraw/web/js/services/specific-color-rules.js');
  const { legendRowFeatureIds } = await import('../../gbdraw/web/js/services/legend-svg.js');
  const { editLegendRow } = await import('../../gbdraw/web/js/app/candidate-render.js');
  const { createRulePreparation } = await import('../../gbdraw/web/js/app/rule-matching.js');
  const { createFeatureRuleActions } = await import('../../gbdraw/web/js/app/feature-editor/rule-actions.js');
  const { withDrawings } = await import('./helpers/drawing-state.mjs');
  const { ruleOwnerPorts } = await import('./helpers/rule-preparation-ports.mjs');
  const ref = (value) => ({ value });
  const ENZ = { feat: 'CDS', qual: 'product', val: '^kinase$', color: '#e63946', cap: 'Enz' };
  const ENZ2 = { ...ENZ, val: '^ligase$' };
  const features = [
    { id: 'f_kin', svg_id: 'f_kin', record_key: 'record-1', biological_feature_id: 'f_kin', type: 'CDS', qualifiers: { product: ['kinase'] } },
    { id: 'f_lig', svg_id: 'f_lig', record_key: 'record-1', biological_feature_id: 'f_lig', type: 'CDS', qualifiers: { product: ['ligase'] } },
    { id: 'f_trna', svg_id: 'f_trna', record_key: 'record-1', biological_feature_id: 'f_trna', type: 'tRNA', qualifiers: { product: ['tRNA-Leu'] } }
  ];
  const rules = [ENZ, ENZ2];
  // An older Session's edit of the tRNA in Enz's caption and color; each rule-colored feature's fill record.
  const featureColorOverrides = {
    [idKey('f_trna')]: { color: '#e63946', caption: 'Enz' }, [idKey('f_kin')]: { color: '#e63946', caption: 'Enz' },
    [idKey('f_lig')]: { color: '#e63946', caption: 'Enz' }
  };
  const state = withDrawings({
    extractedFeatures: ref(features), biologicalFeatures: ref(features), manualSpecificRules: rules,
    svgResultIdentity: ref('one'), legendEntries: ref([]), deletedLegendEntries: ref([]),
    featureColorOverrides, legendColorOverrides: {}, legendStrokeOverrides: {}, featureStrokeOverrides: {}, featureOverrides: {},
    addedLegendCaptions: ref(new Set()), mode: ref('circular'), results: ref([]), selectedResultIndex: ref(0)
  });
  const preparation = createRulePreparation({ committedRequest: ownCommittedRequest(), state, evaluate: regexRuleMatchesOver(features) });
  assert.equal(await preparation.prepare(rules), true);
  Object.assign(state, {
    files: { t_color: null }, originalLegendOrder: ref([]), svgContainer: ref(null), displayedResultMetadata: () => null
  });
  const actions = createFeatureRuleActions({
    ref, computed: (get) => ({ get value() { return get(); } }), watch() {}, state, ...ruleOwnerPorts(preparation),
    runUndoable: async (_, commit) => commit(), runUndoableCheckpoint: async (_, commit) => commit(),
    prepareFileLegendEntries: async () => false, projectPaletteAndRules: () => true,
    ports: { requestAutomaticRerender: () => true }, getCommittedRequest: () => null, isPatternEditAvailable: () => true
  });
  const editorRowOf = actions.effectiveLegendCaptions();
  const compiled = drawnFeatureRowKeys({ rules, features, palette: FILLS.palette },
    { editRowOf: (feature) => editLegendRow(featureColorOverrides[idKey(feature.svg_id)], rules) });
  const expected = { f_kin: idOf(ENZ), f_lig: idOf(ENZ2), f_trna: idOf(ENZ) };
  for (const feature of features) {
    assert.equal(editorRowOf(feature), expected[feature.svg_id], `the editor puts ${feature.svg_id} in ${expected[feature.svg_id]}`);
    assert.equal(compiled.keyOf(feature), expected[feature.svg_id], `the compile puts ${feature.svg_id} in ${expected[feature.svg_id]}`);
  }
  // A stroke on Enz's row reaches the kinase and the edited tRNA at Generate; the ligase rule's row keeps its own.
  const featureRows = features.map((feature) => [feature.svg_id, compiled.keyOf(feature)]);
  assert.deepEqual(legendRowFeatureIds({ listedIds: [], namedIds: [], ownStrokes: new Map() }, idOf(ENZ), featureRows),
    { reached: ['f_kin', 'f_trna'], pending: [] });
  // An edit in a caption and color no rule draws names its own row (the caption), as before.
  const named = { color: '#00ff00', caption: 'Mine' };
  assert.equal(editLegendRow(named, rules), 'Mine');
  assert.equal(editLegendRow('#00ff00', rules), undefined, 'a bare color names no row');
});

// OV-4521: the Legend editor reads the row a feature is in from the compile's one decision
// (`drawnFeatureRowKeys().keyOf`), not its own order of checks. A popup color edit in a caption and color no rule
// draws ({caption Mine, #00ff00}) on a feature a captioned rule takes (Enz, CDS kinase) puts it in the edit's row for
// the compile, so a stroke on "Mine" reaches it at Generate; the editor (its row count, the popup's Legend name, the
// scope dialog) now puts it there too, where it used to count it in Enz's row.
test('OV-4521: a named color edit on a feature a captioned rule takes puts it in one row for the editor and the compile', async () => {
  const { drawnFeatureRowKeys } = await import('../../gbdraw/web/js/services/specific-color-rules.js');
  const { legendRowFeatureIds } = await import('../../gbdraw/web/js/services/legend-svg.js');
  const { editLegendRow } = await import('../../gbdraw/web/js/app/candidate-render.js');
  const { createRulePreparation } = await import('../../gbdraw/web/js/app/rule-matching.js');
  const { createFeatureRuleActions } = await import('../../gbdraw/web/js/app/feature-editor/rule-actions.js');
  const { featuresOfLegendRows } = await import('../../gbdraw/web/js/services/legend-svg.js');
  const { withDrawings } = await import('./helpers/drawing-state.mjs');
  const { ruleOwnerPorts } = await import('./helpers/rule-preparation-ports.mjs');
  const ref = (value) => ({ value });
  const ENZ = { feat: 'CDS', qual: 'product', val: '^kinase$', color: '#ff0000', cap: 'Enz' };
  const features = [
    { id: 'f_kin', svg_id: 'f_kin', record_key: 'record-1', biological_feature_id: 'f_kin', type: 'CDS', qualifiers: { product: ['kinase'] } },
    { id: 'f_kin2', svg_id: 'f_kin2', record_key: 'record-1', biological_feature_id: 'f_kin2', type: 'CDS', qualifiers: { product: ['kinase'] } },
    { id: 'f_hyp', svg_id: 'f_hyp', record_key: 'record-1', biological_feature_id: 'f_hyp', type: 'CDS', qualifiers: { product: ['hypothetical'] } }
  ];
  const rules = [ENZ];
  const featureColorOverrides = { [idKey('f_kin')]: { color: '#00ff00', caption: 'Mine' } };
  const state = withDrawings({
    extractedFeatures: ref(features), biologicalFeatures: ref(features), manualSpecificRules: rules,
    svgResultIdentity: ref('one'), legendEntries: ref([]), deletedLegendEntries: ref([]),
    featureColorOverrides, legendColorOverrides: {}, legendStrokeOverrides: {}, featureStrokeOverrides: {}, featureOverrides: {},
    addedLegendCaptions: ref(new Set()), mode: ref('circular'), results: ref([]), selectedResultIndex: ref(0)
  });
  const preparation = createRulePreparation({ committedRequest: ownCommittedRequest(), state, evaluate: regexRuleMatchesOver(features) });
  assert.equal(await preparation.prepare(rules), true);
  Object.assign(state, {
    files: { t_color: null }, originalLegendOrder: ref([]), svgContainer: ref(null), displayedResultMetadata: () => null
  });
  const actions = createFeatureRuleActions({
    ref, computed: (get) => ({ get value() { return get(); } }), watch() {}, state, ...ruleOwnerPorts(preparation),
    runUndoable: async (_, commit) => commit(), runUndoableCheckpoint: async (_, commit) => commit(),
    prepareFileLegendEntries: async () => false, projectPaletteAndRules: () => true,
    ports: { requestAutomaticRerender: () => true }, getCommittedRequest: () => null, isPatternEditAvailable: () => true
  });
  const editorRowOf = actions.effectiveLegendCaptions();
  const compiled = drawnFeatureRowKeys({ rules, features, palette: FILLS.palette },
    { editRowOf: (feature) => editLegendRow(featureColorOverrides[idKey(feature.svg_id)], rules) });
  const expected = { f_kin: 'Mine', f_kin2: idOf(ENZ), f_hyp: 'other proteins' };
  for (const feature of features) {
    assert.equal(compiled.keyOf(feature), expected[feature.svg_id], `the compile puts ${feature.svg_id} in ${expected[feature.svg_id]}`);
    assert.equal(editorRowOf(feature), expected[feature.svg_id], `the editor puts ${feature.svg_id} in ${expected[feature.svg_id]}`);
  }
  // The editor's row counts (`countLegendRowFeatures` reads `featuresOfLegendRows` with this reader).
  assert.deepEqual(featuresOfLegendRows(features, editorRowOf, 'Mine').map(({ svg_id }) => svg_id), ['f_kin']);
  assert.deepEqual(featuresOfLegendRows(features, editorRowOf, idOf(ENZ)).map(({ svg_id }) => svg_id), ['f_kin2']);
  // A stroke on "Mine" reaches the edited kinase at Generate, one on Enz the other kinase.
  const featureRows = features.map((feature) => [feature.svg_id, compiled.keyOf(feature)]);
  const reach = { listedIds: [], namedIds: [], ownStrokes: new Map() };
  assert.deepEqual(legendRowFeatureIds(reach, 'Mine', featureRows), { reached: ['f_kin'], pending: [] });
  assert.deepEqual(legendRowFeatureIds(reach, idOf(ENZ), featureRows), { reached: ['f_kin2'], pending: [] });
});
