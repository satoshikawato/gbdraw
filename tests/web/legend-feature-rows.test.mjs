// The feature rows of a Legend and the row of each drawn feature: the Web's
// twin (`featureLegendRows`) answers the vector Python's owner answers
// (gbdraw/legend/table.py::FeatureLegendRows, tests/test_legend_row_facts.py).
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import test from 'node:test';
import { legendRowIdentity, legendSwatch, sameLegendLine } from '../../gbdraw/web/js/services/legend-row-names.js';
import { ruleKey } from '../../gbdraw/web/js/services/rule-matchers.js';
import {
  colorRuleLegendGroups, featureLegendRows, isTrackLegendKey, legendRowType, ruleCommitLegendRows, ruleRowId
} from '../../gbdraw/web/js/services/specific-color-rules.js';
import { recordColorMatches, requestWithoutResources } from './helpers/rule-matches.mjs';

const fixture = JSON.parse(readFileSync(new URL('../fixtures/legend_generated_rows.json', import.meta.url), 'utf8'));

test('each drawn feature is in the row Python draws for it', () => {
  for (const { name, palette, rules, drawn, feature_rows: featureRows, type_rows: typeRows, rows: order, ids } of fixture.feature_rows) {
    const table = rules.map(([feat, cap, color, qual, val]) => ({ feat, qual, val, color, cap }));
    const uses = drawn.map(([type, winner]) => ({ type, winner: winner === null ? null : table[winner] }));
    const rows = featureLegendRows(table, uses, palette);
    const answer = (/** @type {ReturnType<typeof rows.rowOf>} */ row) => (row && typeof row === 'object' ? [row.cap, row.color] : row);
    assert.deepEqual(uses.map(({ type, winner }) => answer(rows.rowOf(type, winner))), featureRows, name);
    assert.deepEqual(Object.fromEntries(rows.present.map((type) => [type, rows.typeRow(type)])), typeRows, name);
    // A key is a type's "other" row exactly when the type draws its features of no rule in it (D-23).
    for (const type of rows.present) {
      const other = type === 'CDS' ? 'other proteins' : `other ${type}s`;
      assert.equal(rows.otherRowType(other), typeRows[type] === other ? type : null, `${name}: ${other}`);
      assert.equal(rows.otherRowType(type), null, `${name}: ${type} is no "other" row`);
    }
    // The Legend adds the rows in Python's order (`FeatureLegendRows.rows`): a rule row as the index of its own
    // rule (by its selector), a renderer row as its key; and each row's key, a rule row's id (`ruleRowId`).
    const ruleIndex = (/** @type {{ qual: string, val: string }} */ rule) => rules.findIndex(
      ([, , , qual, val]) => qual === rule.qual && val === rule.val);
    assert.deepEqual(rows.rows().map((row) => (typeof row === 'string' ? row : ruleIndex(row))), order, `${name}: row order`);
    assert.deepEqual(rows.rows().map((row) => (typeof row === 'string' ? row : row.rowId)), ids, `${name}: row ids`);
    // A captioned rule draws a row exactly when a drawn feature is in its row, by the row's id for a drawn type
    // (D-44: not when only another rule of its caption and color is taken).
    const drawnRowIds = new Set(uses.map(({ type, winner }) => rows.rowOf(type, winner))
      .flatMap((row) => (row && typeof row === 'object' && typeof row.rowId === 'string' ? [row.rowId] : [])));
    for (const rule of table.filter((each) => each.cap)) {
      const types = rows.present.filter((type) => rule.feat === '*' || rule.feat === type);
      assert.equal(rows.drawsRow(rule), types.some((type) => drawnRowIds.has(ruleRowId(rule, type))), `${name}: ${rule.val}`);
    }
  }
});

// The default rows Python generates (tests/test_legend_row_facts.py): a track's
// row, whose fill the track rows of the request give
// (tests/web/track-legend-row-colors.test.mjs), or a present type's own or
// "other" row, whose type's palette color fills it.
test('the generated Legend rows read from their keys are Python\'s', () => {
  for (const { name, features_present: types, rows } of fixture.cases) {
    for (const [key, paletteKey] of rows) {
      const track = !types.includes(paletteKey);
      assert.equal(isTrackLegendKey(key), track, `${name}: ${key} is a track row or a present type's row`);
      if (!track) assert.equal(legendRowType(key, types), paletteKey, `${name}: ${key}`);
    }
  }
  assert.equal(legendRowType('Group', ['CDS']), 'Group', 'any other key names a type\'s row');
});

// The joined feature rows Generate draws for a rule table (`fixture.joined_rows`, Python's answer from
// `prepare_legend_table` and `apply_legend_row_edits` in tests/test_legend_row_facts.py): no row is joined to a rule
// row before the edits, so the Web's rows of a rule table (`featureLegendRows`; the rule rows a rule commit lists,
// `ruleCommitLegendRows`) hold each rule's row under its id (`ruleRowId`); the naming pass then draws rows of one
// name and one swatch as one row, under the first one's key (D-28, `legendRowIdentity`, which `nameLegendRows`
// merges the shown rows by; PD-OI-095). The GC content row follows the feature rows, as Python adds it.
test('rows of one name and one swatch are one row, as Python joins them', () => {
  for (const { name, palette, block_stroke: [blockStroke, blockWidth], gc, rules, drawn, feature_rows: featureRows, rows } of fixture.joined_rows) {
    const table = rules.map(([feat, cap, color, qual, val]) => ({ feat, qual, val, color, cap }));
    const uses = drawn.map(([type, winner]) => ({ type, winner: winner === null ? null : table[winner] }));
    const legend = featureLegendRows(table, uses, palette);
    const line = { stroke: blockStroke, width: blockWidth };
    const typeFill = (/** @type {string} */ key) => palette[legend.otherRowType(key) ?? key] ?? palette.default;
    // A rule row per type that has one id (a rule for every type in one fill) is one row, as Python adds it once.
    const drawnRows = [
      ...legend.rows().filter((row, index, all) => typeof row === 'string'
        || all.findIndex((each) => typeof each !== 'string' && each.rowId === row.rowId) === index).map((row) => (typeof row === 'string'
        ? { key: row, name: row, kind: 'type', swatch: legendSwatch({ type: 'solid', fill: typeFill(row), ...line }) }
        : { key: row.rowId, name: row.cap, kind: 'rule', swatch: legendSwatch({ type: 'solid', fill: row.color, ...line }) })),
      ...(gc === null ? [] : [{
        key: 'GC content', name: 'GC content', kind: 'track', swatch: legendSwatch({ type: 'solid', fill: gc[0], stroke: gc[1], width: gc[2] })
      }])
    ];
    // The rule rows a commit of this table lists are the rule rows above, each its own, none joined yet.
    const features = drawn.map(([type, winner], index) => ({
      type, svg_id: `f${index}`, record_key: 'record-1', biological_feature_id: `f${index}`,
      fill_color: winner === null ? palette[type] ?? palette.default : table[winner].color, qualifiers: {}
    }));
    recordColorMatches(requestWithoutResources(), features, table.map(ruleKey), (index) => {
      const winner = drawn[index][1];
      return winner === null ? { matched: [], priorities: [] } : { matched: [winner], priorities: [0] };
    });
    const pythonRows = new Map(gc === null ? [] : [['GC content', {
      key: 'GC content', color: gc[0], ruleLine: sameLegendLine({ stroke: gc[1], width: gc[2] }, line)
    }]]);
    const context = { rules: table, features, palette, pythonRows, originalLegendOrder: [...pythonRows.keys()] };
    assert.deepEqual(ruleCommitLegendRows(context, [], table).intents.map(({ caption, name: written }) => [caption, written ?? caption]),
      drawnRows.filter((row) => row.kind === 'rule').map(({ key, name: written }) => [key, written]), `${name}: the rule rows a commit lists`);
    /** @type {Map<string, typeof drawnRows[number]>} */
    const first = new Map();
    drawnRows.forEach((row) => { if (!first.has(legendRowIdentity(row))) first.set(legendRowIdentity(row), row); });
    const shown = drawnRows.filter((row) => first.get(legendRowIdentity(row)) === row);
    assert.deepEqual(shown.map(({ key, name: written, kind }) => [key, written, kind]), rows, `${name}: the rows`);
    // A color-rule Legend group's row (`colorRuleLegendGroups(...).rowKey`: the row the feature popup's list names and
    // a pick from it joins) is the row Python draws for the group's rules: the shown row of their name and swatch,
    // whichever type was clicked (D-97).
    for (const type of [undefined, ...legend.present]) {
      for (const row of drawnRows.filter((each) => each.kind === 'rule')) {
        const group = colorRuleLegendGroups(context, type).find((each) => each.name === row.name
          && legendSwatch({ type: 'solid', fill: each.color, ...line }) === row.swatch);
        if (type !== undefined && !group) continue;
        assert.equal(group?.rowKey, first.get(legendRowIdentity(row))?.key, `${name}: the row of the group ${row.name} (${type ?? 'any type'})`);
      }
    }
    const joinedKey = new Map(drawnRows.map((row) => [row.key, first.get(legendRowIdentity(row))?.key]));
    const rowOf = (/** @type {typeof uses[number]} */ { type, winner }) => {
      const row = legend.rowOf(type, winner);
      return row === null ? null : joinedKey.get(typeof row === 'string' ? row : row.rowId) ?? null;
    };
    assert.deepEqual(uses.map(rowOf), featureRows, `${name}: the row of each drawn feature`);
  }
});

// A color rule's row id (`ruleRowId`) is Python's (gbdraw/legend/table.py::rule_row_id,
// tests/test_legend_row_facts.py): its trimmed selector as JSON, and the drawn type for a rule
// for every type in the type color value; never its caption or color.
test('a color rule\'s Legend row id is the id Python gives it', () => {
  assert.ok(fixture.rule_row_ids.length > 0);
  for (const { name, rule: [feat, cap, color, qual, val], type, id } of fixture.rule_row_ids) {
    assert.equal(ruleRowId({ feat, cap, color, qual, val }, type), id, name);
  }
});
