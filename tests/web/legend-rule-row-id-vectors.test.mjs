// @ts-check
// The Web reading of a Session 46-50 Legend's rule rows by rule id (Session 51),
// against the vectors it shares with the Python twin
// (tests/fixtures/sessions/legend-rule-row-id-vectors.json, tests/test_session_io.py).
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import test from 'node:test';
import { gunzipSync } from 'node:zlib';

import {
  legendEditsByRuleRowId,
  legendRuleRowRekeys,
  NO_SAVED_TYPE_COLORS,
  sessionLegendEditsByRuleRowId
} from '../../gbdraw/web/js/services/session-drawings-upgrade.js';
import { RULE_ROW_ID_LEGEND_SESSION_VERSION, SESSION_VERSION } from '../../gbdraw/web/js/contracts/schema.generated.js';
/** @import { DroppedRuleRowRecord } from '../../gbdraw/web/js/services/session-drawings-upgrade.js' */

/**
 * @typedef {Record<string, unknown>} Fields
 * @type {{ readsSessionVersion: number,
 *   cases: { name: string, legend: Fields, rules: Fields[], typeColors?: Record<string, string>[], rekeys: unknown[],
 *     expected: Fields, dropped?: unknown[] }[],
 *   sessionCases: { name: string, session: Fields, typeColors?: Record<string, Record<string, string>[]>,
 *     typeColorsOfSlice?: boolean, rekeys: unknown[], expected: Fields, dropped?: unknown[] }[] }}
 */
const vectors = JSON.parse(readFileSync(new URL('../fixtures/sessions/legend-rule-row-id-vectors.json', import.meta.url), 'utf8'));

// A case of `typeColorsOfSlice` reads each slice's type colors as Load does
// (`storedSliceTypeColors`, Python's `stored_slice_type_colors`), in the packaged palettes.
Object.assign(globalThis, {
  window: {
    Vue: {
      ref: (/** @type {unknown} */ value) => ({ value }), reactive: (/** @type {unknown} */ value) => value,
      computed: (/** @type {() => unknown} */ getter) => ({ get value() { return getter(); } }), nextTick: async () => {}
    },
    DOMPurify: { sanitize: (/** @type {unknown} */ value) => value }
  },
  document: {}
});
const { storedSliceTypeColors } = await import('../../gbdraw/web/js/services/config.js');
const { state } = await import('../../gbdraw/web/js/state.js');
const { normalizePaletteDefinitions } = await import('../../gbdraw/web/js/utils/color-utils.js');
const palettes = JSON.parse(readFileSync(new URL('../../gbdraw/web/gallery/palettes/palettes.json', import.meta.url), 'utf8'));
state.paletteDefinitions.value = normalizePaletteDefinitions(palettes.palettes || palettes);

test('the vectors read Session 50, the version before the rule-keyed Legend', () => {
  assert.equal(RULE_ROW_ID_LEGEND_SESSION_VERSION, vectors.readsSessionVersion + 1);
});

for (const { name, legend, rules, typeColors = [], rekeys, expected, dropped = [] } of vectors.cases) {
  test(`legend rule row id vector: ${name}`, () => {
    const source = structuredClone(legend);
    const read = legendRuleRowRekeys(source, rules, () => typeColors);
    assert.deepEqual(read, rekeys);
    /** @type {DroppedRuleRowRecord[]} */
    const lost = [];
    assert.deepEqual(legendEditsByRuleRowId(source, read, lost), expected);
    assert.deepEqual(lost, dropped);
    assert.deepEqual(source, legend);
  });
}

for (const { name, session, typeColors = {}, typeColorsOfSlice = false, rekeys, expected, dropped = [] } of vectors.sessionCases) {
  test(`legend rule row id session vector: ${name}`, () => {
    const source = structuredClone(session);
    /** @type {DroppedRuleRowRecord[]} */
    const lost = [];
    const read = sessionLegendEditsByRuleRowId(
      source, 50, typeColorsOfSlice ? storedSliceTypeColors : ({ mode }) => () => typeColors[mode] ?? [], lost
    );
    assert.deepEqual(read, { session: expected, rekeys });
    assert.deepEqual(lost, dropped);
    assert.deepEqual(source, session);
  });
}

test('a Session 51 is read as it is', () => {
  const [{ session }] = vectors.sessionCases;
  const current = { ...session, version: SESSION_VERSION };
  const read = sessionLegendEditsByRuleRowId(current, SESSION_VERSION, NO_SAVED_TYPE_COLORS);
  assert.equal(read.session, current);
  assert.deepEqual(read.rekeys, []);
});

// The Session 50 the v0.14.5 Web wrote after Legend edits of rule rows
// (tests/fixtures/sessions/HmmtDNA-legend-rule-rows.v50-web0145.provenance.json): Python's
// reading of it is tests/test_session_io.py::test_session_50_legend_edits_of_rule_rows_move_to_the_rule_row_ids.
test('the v0.14.5 rule rows Session reads its Legend edits under the rule ids', () => {
  const fixture = JSON.parse(gunzipSync(readFileSync(new URL('../fixtures/sessions/HmmtDNA-legend-rule-rows.v50-web0145.gbdraw-session.json.gz', import.meta.url))).toString('utf8'));
  const { session, rekeys } = sessionLegendEditsByRuleRowId(fixture, fixture.version, NO_SAVED_TYPE_COLORS);
  /** @param {string} gene */
  const id = (gene) => `rule:["CDS","gene","^${gene}$"]`;
  assert.deepEqual(rekeys.map(({ fromKey, toKeys, kept }) => [fromKey, toKeys, kept]), [
    ['Dark', [id('ND5')], false],
    ['Hits [#2a9d8f]', [id('COX1')], false],
    ['Hits [#e63946]', [id('ND1'), id('COX3')], false],
    ['Marker', [id('ND4')], false],
    ['fake rRNA', [id('ND3')], false],
    ['tRNA', [id('ND2')], true]
  ]);
  const legend = /** @type {Fields} */ (/** @type {Fields} */ (/** @type {Fields} */ (/** @type {Fields} */ (session.modes).circular).editorState).legend);
  assert.deepEqual(Object.keys(/** @type {Fields} */ (legend.strokeOverrides)), [id('ND1'), id('COX3'), id('COX1'), 'rRNA']);
  assert.deepEqual(/** @type {Fields[]} */ (legend.deletedEntries).map((entry) => [entry.caption, entry.originalCaption]),
    [['Marker', id('ND4')], ['tRNA', 'tRNA'], ['tRNA', id('ND2')]]);
  // A merged row's record is every member's (D-56).
  assert.deepEqual(/** @type {Fields[]} */ (legend.entries).slice(0, 6).map((entry) => [entry.caption, entry.originalCaption]),
    [['Dark', id('ND5')], ['rRNA', 'rRNA'], ['Hits', id('ND1')], ['Hits', id('COX3')], ['Hits', id('COX1')], ['fake rRNA', id('ND3')]]);
  const order = /** @type {Fields} */ (/** @type {Fields} */ (session.editorState).legend).originalOrder;
  assert.deepEqual(/** @type {string[]} */ (order).slice(0, 9), ['tRNA', id('ND2'), 'rRNA', id('ND1'), id('COX3'), id('COX1'), id('ND3'), id('ND4'), id('ND5')]);
});

// OV-4751: when the rules exist at the drawing's first Generate, the v0.14.x Web lists every drawn row in
// `originalColors`, the rule rows under their own keys. Such a key is its rule's row, not a collision, so the
// row's edits still move to the rule's ids. Python's reading: tests/test_session_io.py::
// test_session_50_rule_rows_listed_in_original_colors_move_their_edits_to_the_rule_row_ids.
test('the v0.14.5 rule rows Session with its rule rows in originalColors reads their edits under the rule ids', () => {
  const fixture = JSON.parse(gunzipSync(readFileSync(new URL('../fixtures/sessions/HmmtDNA-legend-rule-rows.v50-web0145.gbdraw-session.json.gz', import.meta.url))).toString('utf8'));
  Object.assign(fixture.editorState.legend.originalColors, {
    'Hits [#e63946]': '#e63946', 'Hits [#2a9d8f]': '#2a9d8f', 'fake rRNA': '#123456', Marker: '#f4a261', Dark: '#ff00ff'
  });
  const { session } = sessionLegendEditsByRuleRowId(fixture, fixture.version, NO_SAVED_TYPE_COLORS);
  /** @param {string} gene */
  const id = (gene) => `rule:["CDS","gene","^${gene}$"]`;
  const legend = /** @type {Fields} */ (/** @type {Fields} */ (/** @type {Fields} */ (/** @type {Fields} */ (session.modes).circular).editorState).legend);
  assert.deepEqual(Object.keys(/** @type {Fields} */ (legend.strokeOverrides)), [id('ND1'), id('COX3'), id('COX1'), 'rRNA']);
  const colors = /** @type {Record<string, string>} */ (/** @type {Fields} */ (/** @type {Fields} */ (session.editorState).legend).originalColors);
  assert.deepEqual([colors[id('ND1')], colors[id('COX3')], colors[id('COX1')]], ['#e63946', '#e63946', '#2a9d8f']);
  assert.equal(Object.hasOwn(colors, 'Hits [#e63946]') || Object.hasOwn(colors, 'Hits [#2a9d8f]'), false);
});
