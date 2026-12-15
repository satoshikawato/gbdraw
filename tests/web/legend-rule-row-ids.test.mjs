// Prototype of form ② option B (stable Legend row identity): a rule row is keyed by its rule's selector
// (`ruleRowId`), never by its caption or color. Pins the prototype readings of the OPEN outcomes: V7 (a removed
// rule's row records retire, so a rule added again starts without them), V8 (a recolor that splits a row of two
// rules keeps each rule's records), and the OV-3807 batch leaf (a type row's rename reaches Python whichever
// Result of a batch draws a rule row captioned like the type).
import assert from 'node:assert/strict';
import test from 'node:test';

import { installFakeSvgDom } from './fake-svg-dom.mjs';

installFakeSvgDom();
globalThis.CSS ||= { escape: (value) => String(value) };

const { ruleRowId, movedRuleRows, retiredRuleRows } = await import('../../gbdraw/web/js/services/specific-color-rules.js');
const { PAINT_SLICE, retireRuleRowRecords } = await import('../../gbdraw/web/js/services/drawing/paint.js');
const { legendEditConfigLeaves } = await import('../../gbdraw/web/js/services/legend-draft-rows.js');

const FILLS = { palette: { CDS: '#54bcf8', rRNA: '#71ee7d', default: '#d3d3d3' }, types: ['CDS', 'rRNA'] };
const ND1 = { feat: 'CDS', qual: 'gene', val: '^ND1$', color: '#e63946', cap: 'Hits' };
const COX1 = { feat: 'CDS', qual: 'gene', val: '^COX1$', color: '#e63946', cap: 'Hits' };
const OTHER = { feat: 'rRNA', qual: 'product', val: '12S', color: '#123456', cap: '12S' };
const idOf = (rule) => ruleRowId(rule);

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
  const { recordRuleMatches, ruleKey } = await import('../../gbdraw/web/js/services/rule-matchers.js');
  const genes = { f_nd1: '^ND1$', f_cox1: '^COX1$', f_cox2: null };
  for (const rules of [[{ ...ND1, cap: 'Marker' }], [ND1, COX1]]) {
    const features = Object.keys(genes).map((svg_id) => ({ svg_id, type: 'CDS' }));
    const keys = rules.map(ruleKey);
    recordRuleMatches(features, keys, (index) => {
      const matched = keys.flatMap((key, at) => (rules[at].val === genes[features[index].svg_id] ? [at] : []));
      return { matched, priorities: matched.map(() => 0), declined: [] };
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
