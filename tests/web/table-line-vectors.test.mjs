// The lines of every text table, read by the Web as Python reads them (tests/fixtures/table-line-vectors.json).
// The Python twin is tests/test_table_line_vectors.py; both compare the feature types (annotation set ids; for
// Specific colors the type, qualifier and value) of the rows drawn, in order, or the 1-based line of the first refusal.
// A vector with `cells` compares every key cell of each rule instead.
import assert from 'node:assert/strict';
import test from 'node:test';
import { readFileSync } from 'node:fs';
import { parseColorTable, parsePriorityRules, parseSpecificRules, parseWhitelistRules } from '../../gbdraw/web/js/services/file-imports.js';
import { parseFeatureVisibilityRules } from '../../gbdraw/web/js/services/feature-visibility.js';
import { parseLabelOverrideTsv } from '../../gbdraw/web/js/services/label-override-table.js';
import { parseAnnotationTableWithNotice } from '../../gbdraw/web/js/app/annotations/table-codec.js';
import { pythonTableLines, stripTableCell } from '../../gbdraw/web/js/utils/python-spaces.js';

const { cases, regexCases } = JSON.parse(readFileSync(new URL('../fixtures/table-line-vectors.json', import.meta.url), 'utf8'));

// The cell of the feature type, where it is not the first key cell.
/** @type {Record<string, number>} */
const TYPE_CELL = { 'feature-visibility': 1, 'label-override': 1 };
// The key cells of each rule a reader keeps, in column order.
/** @type {Record<string, (text: string, legacyRows: boolean) => string[][]>} */
const READERS = {
  'default-colors': (text, legacyRows) => Object.keys(parseColorTable(text, { legacyRows }).colors).map((type) => [type]),
  'specific-colors': (text) => parseSpecificRules(text).rules.map((rule) => [rule.feat, rule.qual, rule.val]),
  'qualifier-priority': (text, legacyRows) => parsePriorityRules(text, { legacyRows }).rules.map((rule) => [rule.feat]),
  'label-whitelist': (text, legacyRows) => parseWhitelistRules(text, { legacyRows }).rules
    .map((rule) => [rule.feat, rule.qual, rule.key]),
  'feature-visibility': (text) => parseFeatureVisibilityRules(text).rules
    .map((rule) => [rule.recordId, rule.featureType, rule.qualifier, rule.value, rule.action]),
  'label-override': (text) => parseLabelOverrideTsv(text)
    .map((row) => [row.recordId, row.featureType, row.qualifier, row.valueRegex]),
  annotations: (text) => parseAnnotationTableWithNotice(text).sets
    .flatMap((set) => set.annotations.map(() => [set.id]))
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
      const rules = READERS[vector.table](vector.text, Boolean(vector.legacyRows));
      // `rows`: the feature type of each rule (the annotation set id); for Specific colors its three key cells.
      outcome = 'cells' in vector ? { cells: rules }
        : { rows: rules.map((rule) => (vector.table === 'specific-colors' ? rule.join('\t') : rule[TYPE_CELL[vector.table] ?? 0])) };
    } catch (error) {
      outcome = { refusedLine: refusedLine(/** @type {Parameters<typeof refusedLine>[0]} */ (error)) };
    }
    const expected = 'rows' in vector ? { rows: vector.rows }
      : 'cells' in vector ? { cells: vector.cells } : { refusedLine: vector.refusedLine };
    return JSON.stringify(outcome) === JSON.stringify(expected)
      ? [] : [`${vector.table}: ${vector.name}: Web ${JSON.stringify(outcome)}, Python ${JSON.stringify(expected)}`];
  });
  assert.deepEqual(differences, []);
});

// A cell Python compiles as a regular expression is Python's to decide (D-91): the Web reads the rows and gives each
// its file line, which the import sends to Python's check (the `evaluateCatalogRules` Worker operation: `label` for the
// rows of a Label override table, `color` for the rows of a Specific colors table, in the fields Python reads); the
// Python twin checks that Python's verdict on these rows is the command line's. The Whitelist card sends the file's
// text instead (kind `whitelist`, through the rule preparation's `checkWhitelist`), which Python reads with the command
// line's reader (OV-4645): it has no rows here.
/** @type {Record<string, (text: string) => unknown[]>} */
const CHECKED_ROWS = {
  'label-override': (text) => parseLabelOverrideTsv(text)
    .map(({ recordId, featureType, qualifier, valueRegex, line }) => ({ recordId, featureType, qualifier, valueRegex, line })),
  'specific-colors': (text) => {
    const { rules, lines } = parseSpecificRules(text);
    return rules.map(({ feat, qual, val }, index) => ({ feat, qual, val, line: lines[index] }));
  }
};

test('the Web reads each regex vector into the rows and file lines its import sends to Python', () => {
  const differences = regexCases.filter((vector) => vector.table in CHECKED_ROWS).flatMap((vector) => {
    const checked = CHECKED_ROWS[vector.table](vector.text);
    return JSON.stringify(checked) === JSON.stringify(vector.checked)
      ? [] : [`${vector.table}: ${vector.name}: Web ${JSON.stringify(checked)}, expected ${JSON.stringify(vector.checked)}`];
  });
  assert.deepEqual(differences, []);
});

// A line or a key cell is read in time proportional to its length, as Python reads it (OV-4722: a search for the
// trailing spaces started at each space of an inner run).
test('a table line with a long inner run of spaces is read in linear time', () => {
  const line = `\uFEFF a${' '.repeat(100_000)}b \uFEFF`;
  const start = performance.now();
  assert.equal(stripTableCell(line), line.slice(2, -2));
  assert.deepEqual(pythonTableLines(line), [{ line: 1, text: line.slice(1) }]);
  assert.ok(performance.now() - start < 1000, `${performance.now() - start} ms`);
});
