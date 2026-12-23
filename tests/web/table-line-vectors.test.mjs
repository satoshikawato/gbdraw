// The lines of every text table, read by the Web as Python reads them (tests/fixtures/table-line-vectors.json).
// The Python twin is tests/test_table_line_vectors.py; both compare the feature types (annotation set ids; for
// Specific colors the type, qualifier and value) of the rows drawn, in order, or the 1-based line of the first refusal.
import assert from 'node:assert/strict';
import test from 'node:test';
import { readFileSync } from 'node:fs';
import { parseColorTable, parsePriorityRules, parseSpecificRules, parseWhitelistRules } from '../../gbdraw/web/js/services/file-imports.js';
import { parseFeatureVisibilityRules } from '../../gbdraw/web/js/services/feature-visibility.js';
import { parseLabelOverrideTsv } from '../../gbdraw/web/js/services/label-override-table.js';
import { parseAnnotationTableWithNotice } from '../../gbdraw/web/js/app/annotations/table-codec.js';

const { cases } = JSON.parse(readFileSync(new URL('../fixtures/table-line-vectors.json', import.meta.url), 'utf8'));

/** @type {Record<string, (text: string, legacyRows: boolean) => string[]>} */
const READERS = {
  'default-colors': (text, legacyRows) => Object.keys(parseColorTable(text, { legacyRows }).colors),
  'specific-colors': (text) => parseSpecificRules(text).rules.map((rule) => `${rule.feat}\t${rule.qual}\t${rule.val}`),
  'qualifier-priority': (text, legacyRows) => parsePriorityRules(text, { legacyRows }).rules.map((rule) => rule.feat),
  'label-whitelist': (text, legacyRows) => parseWhitelistRules(text, { legacyRows }).rules.map((rule) => rule.feat),
  'feature-visibility': (text) => parseFeatureVisibilityRules(text).rules.map((rule) => rule.featureType),
  'label-override': (text) => parseLabelOverrideTsv(text).map((row) => row.featureType),
  annotations: (text) => parseAnnotationTableWithNotice(text).sets
    .flatMap((set) => set.annotations.map(() => set.id))
};

// The line a refusal names: the diagnostic row of the file imports, the row of an annotation refusal, or the line
// in the message of the other readers.
/** @param {{ context?: { row?: unknown }, parts?: { params?: { row?: unknown } }[], message?: unknown }} error */
const refusedLine = (error) => {
  const row = error.context?.row ?? error.parts?.[0]?.params?.row;
  if (typeof row === 'number') return row;
  const match = /\bline (\d+)/.exec(String(error.message ?? ''));
  return match ? Number(match[1]) : null;
};

test('every Web table reader reads the lines of each vector as Python does', () => {
  const differences = cases.flatMap((vector) => {
    let outcome;
    try {
      outcome = { rows: READERS[vector.table](vector.text, Boolean(vector.legacyRows)) };
    } catch (error) {
      outcome = { refusedLine: refusedLine(/** @type {Parameters<typeof refusedLine>[0]} */ (error)) };
    }
    // A refusal whose Python message names no line (refusedLine null) only needs the Web to refuse too.
    const expected = 'rows' in vector ? { rows: vector.rows }
      : { refusedLine: vector.refusedLine ?? ('refusedLine' in outcome ? outcome.refusedLine : null) };
    return JSON.stringify(outcome) === JSON.stringify(expected)
      ? [] : [`${vector.table}: ${vector.name}: Web ${JSON.stringify(outcome)}, Python ${JSON.stringify(expected)}`];
  });
  assert.deepEqual(differences, []);
});
