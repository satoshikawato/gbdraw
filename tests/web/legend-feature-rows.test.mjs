// The feature rows of a Legend and the row of each drawn feature: the Web's
// twin (`featureLegendRows`) answers the vector Python's owner answers
// (gbdraw/legend/table.py::FeatureLegendRows, tests/test_legend_row_facts.py).
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import test from 'node:test';
import { TYPE_COLOR_VALUE } from '../../gbdraw/web/js/contracts/schema.generated.js';
import { sameLegendLine } from '../../gbdraw/web/js/services/legend-row-names.js';
import { ruleKey } from '../../gbdraw/web/js/services/rule-matchers.js';
import {
  featureLegendRows, isTrackLegendKey, legendRowType, ruleCommitLegendRows
} from '../../gbdraw/web/js/services/specific-color-rules.js';
import { recordColorMatches, requestWithoutResources } from './helpers/rule-matches.mjs';

const fixture = JSON.parse(readFileSync(new URL('../fixtures/legend_generated_rows.json', import.meta.url), 'utf8'));

test('each drawn feature is in the row Python draws for it', () => {
  for (const { name, palette, rules, drawn, feature_rows: featureRows, type_rows: typeRows, rows: order } of fixture.feature_rows) {
    const table = rules.map(([feat, cap, color]) => ({ feat, qual: 'product', val: '.*', color, cap }));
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
    // The Legend adds the rows in Python's order (`FeatureLegendRows.rows`): a rule row as the index of its
    // rule (the first of the table with its type, caption and color, as Python's tuple; a rule of the type color
    // value in the fill it draws a drawn type in), a renderer row as its key.
    /** @param {string} feat @param {string} color The fills a rule of `feat` and `color` draws a drawn type in. */
    const fillsOf = (feat, color) => (String(color).toLowerCase() === TYPE_COLOR_VALUE
      ? rows.present.filter((type) => feat === '*' || feat === type).map((type) => String(palette[type] ?? palette.default).toLowerCase())
      : [String(color).toLowerCase()]);
    const ruleIndex = (/** @type {{ feat: string, cap: string, color: string }} */ rule) => rules.findIndex(
      ([feat, cap, color]) => feat === rule.feat && cap === rule.cap && fillsOf(feat, color).includes(rule.color));
    assert.deepEqual(rows.rows().map((row) => (typeof row === 'string' ? row : ruleIndex(row))), order, `${name}: row order`);
    // A captioned rule draws a row exactly when a drawn feature is in it, in a fill the rule draws a drawn type in
    // (the type color value: each type's own color).
    const drawnRows = new Set(uses.map(({ type, winner }) => JSON.stringify(answer(rows.rowOf(type, winner)))));
    for (const rule of table.filter((each) => each.cap)) {
      const fills = rule.color.toLowerCase() === TYPE_COLOR_VALUE
        ? rows.present.filter((type) => rule.feat === '*' || rule.feat === type).map((type) => palette[type] ?? palette.default)
        : [rule.color];
      assert.equal(rows.drawsRow(rule), fills.some((fill) => drawnRows.has(JSON.stringify([rule.cap, fill]))), `${name}: ${rule.cap}`);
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
// `prepare_legend_table` in tests/test_legend_row_facts.py): rows of one name and one swatch are one row, under the
// first one's key (PD-OI-095). The Web's copy of the join is `tableLegendRows`, read through `ruleCommitLegendRows`:
// its `intents` are the rows whose first row joined is a rule's, its `typeRowKeys` those whose first is a type's,
// each kind in Legend order. The order of the two kinds together is `FeatureLegendRows.rows`, which the test above
// pins. The row of each drawn feature is read from `rowSources`: the current table holds one "tracer" rule per
// feature (a row of its own, `f<i>`), so the candidate row whose sources hold `f<i>` is the row feature i is in.
test('rows of one name and one swatch are one row, as Python joins them', () => {
  for (const { name, palette, block_stroke: [blockStroke, blockWidth], gc, rules, drawn, feature_rows: featureRows, rows } of fixture.joined_rows) {
    const candidate = rules.map(([feat, cap, color], index) => ({ feat, qual: 'locus_tag', val: `^rule${index}$`, color, cap }));
    const tracers = drawn.map(([type], index) => ({ feat: type, qual: 'locus_tag', val: `^f${index}$`, color: '#123456', cap: `f${index}` }));
    const features = drawn.map(([type, winner], index) => ({
      type, svg_id: `f${index}`, record_key: 'record-1', biological_feature_id: `f${index}`,
      fill_color: winner === null ? palette[type] ?? palette.default : candidate[winner].color, qualifiers: {}
    }));
    const keys = [...tracers, ...candidate].map(ruleKey);
    recordColorMatches(requestWithoutResources(), features, keys, (index) => {
      const winner = drawn[index][1];
      return winner === null
        ? { matched: [index], priorities: [0] }
        : { matched: [index, tracers.length + winner], priorities: [0, 0] };
    });
    // The GC content row Python draws, with the line its paint has (a track row's line can differ from a rule row's).
    const pythonRows = new Map(gc === null ? [] : [['GC content', {
      key: 'GC content', color: gc[0], ruleLine: sameLegendLine({ stroke: gc[1], width: gc[2] }, { stroke: blockStroke, width: blockWidth })
    }]]);
    const context = { rules: [...tracers, ...candidate], features, palette, pythonRows, originalLegendOrder: [...pythonRows.keys()] };
    const result = ruleCommitLegendRows(context, tracers, candidate);
    const ofKind = (/** @type {string} */ kind) => rows.filter((row) => row[2] === kind);
    assert.deepEqual(result.intents.map(({ caption, name: written }) => [caption, written ?? caption]),
      ofKind('rule').map(([key, written]) => [key, written]), `${name}: the rule-first rows`);
    assert.deepEqual([...result.typeRowKeys], ofKind('type').map(([key]) => key), `${name}: the type-first rows`);
    ofKind('type').forEach(([key, written]) => assert.equal(written, key, `${name}: a type row is named by its key`));
    const rowOf = (/** @type {number} */ index) => [...result.rowSources].find(([, sources]) => sources.has(`f${index}`))?.[0] ?? null;
    assert.deepEqual(drawn.map((_, index) => rowOf(index)), featureRows, `${name}: the row of each drawn feature`);
  }
});
