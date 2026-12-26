// The input summary Python sends beside each Result is admitted as sent, or the Result is refused.
import assert from 'node:assert/strict';
import test from 'node:test';

import { drawnInputSummaries, inputSummaryOf, oneCircleOmittedText, validateInputSummaries } from '../../gbdraw/web/js/services/input-summary.js';
import { visibilityPaintState } from '../../gbdraw/web/js/app/result-paint-record.js';
import { SOURCE_LOCALE, setUiLocale } from '../../gbdraw/web/js/utils/i18n.js';

const results = [{ name: 'a.svg' }, { name: 'b.svg' }];
const summary = (overrides = {}) => ({
  resultIndex: 1,
  resultName: 'b.svg',
  lines: ['Record EMPTY001.1 (empty.gb), record 1 of 1, 1,000 bp: drew 0 features.'],
  warnings: [{ code: 'no_drawable_features', message: 'Record EMPTY001.1 (empty.gb) has no feature to draw: it has no features.' }],
  records: [{ sourceLength: 1000, region: null }],
  linearWrap: null,
  oneCircleOmitted: [],
  ...overrides
});
// gbdraw/api/input_summary.py `LinearWrapPayload` of phage lambda at Auto (tests/test_web_wrap_diagnostics.py).
// Its records ride the summary (`records`), as they do for a Result that cut nothing.
const wrap = (overrides = {}) => ({
  rowLength: 10000, rowCount: 5, requested: 'auto', recordRows: [5], drawnAxisLength: 10000,
  ...overrides
});

test('a reply without input summaries has none, and a valid one is kept as sent', () => {
  assert.deepEqual(validateInputSummaries(undefined, results), []);
  const admitted = validateInputSummaries([summary()], results);
  assert.deepEqual(admitted, [summary()]);
  assert.ok(Object.isFrozen(admitted));
  assert.equal(inputSummaryOf(admitted, 1, 'b.svg'), admitted[0]);
  assert.equal(inputSummaryOf(admitted, 0, 'a.svg'), null);
  assert.equal(inputSummaryOf(admitted, 1, 'a.svg'), null, 'a Result is found by index and name');
});

// Each drawn record: its source record's bases and the region of the source the request asked for (review 3 F2):
// a cropped record says which, so the Web compares it with the card. Its drawn bases are Python's to derive (D-71).
test('a summary keeps each record a cropped Result drew, as Python sent it', () => {
  const records = [{ sourceLength: 5000000, region: { start: 1, end: 200000 } }];
  assert.deepEqual(validateInputSummaries([summary({ records })], results)[0].records, records);
});

test('a summary keeps the rows its wrapped Result drew, as Python sent them', () => {
  for (const linearWrap of [wrap(), wrap({ requested: 20000, rowLength: 20000, rowCount: 3, recordRows: [3], drawnAxisLength: 20000 })]) {
    assert.deepEqual(validateInputSummaries([summary({ linearWrap })], results)[0].linearWrap, linearWrap);
  }
});

// gbdraw/api/input_summary.py `OneCircleOmissionPayload`: what records on one circle do not draw, by kind (OV-4086).
test('a summary keeps the inputs its Result on one circle did not draw, as Python sent them', () => {
  const oneCircleOmitted = [{ kind: 'regions', name: 'islands' }, { kind: 'depth', name: 'cover.depth.tsv' },
    { kind: 'conservation', name: 'conservation table 1' }];
  assert.deepEqual(validateInputSummaries([summary({ oneCircleOmitted })], results)[0].oneCircleOmitted, oneCircleOmitted);
});

test('a summary that does not name its Result, or has another shape, refuses the reply', () => {
  for (const bad of [
    null,
    {},
    [summary({ resultName: 'a.svg' })],
    [summary({ resultIndex: 2, resultName: undefined })],
    [summary({ resultIndex: -1 })],
    [summary({ lines: [''] })],
    [summary({ warnings: [{ code: 'No Features', message: 'x' }] })],
    [summary({ warnings: [{ code: 'no_drawable_features', message: 'x', extra: 1 }] })],
    [{ ...summary(), extra: true }],
    [(({ linearWrap, ...rest }) => rest)(summary())],
    [(({ records, ...rest }) => rest)(summary())],
    [(({ oneCircleOmitted, ...rest }) => rest)(summary())],
    [summary({ oneCircleOmitted: [{ kind: 'features', name: 'a.gb' }] })],
    [summary({ oneCircleOmitted: [{ kind: 'depth', name: '' }] })],
    [summary({ oneCircleOmitted: [{ kind: 'depth', name: 'a.tsv', extra: 1 }] })],
    [{ ...summary(), recordLengths: [1000] }],
    [summary({ records: [] })],
    [summary({ records: [{ sourceLength: 0, region: null }] })],
    [summary({ records: [{ sourceLength: 1000.5, region: null }] })],
    [summary({ records: [{ region: null }] })],
    [summary({ records: [{ sourceLength: 1000 }] })],
    [summary({ records: [{ sourceLength: 1000, region: null, extra: 1 }] })],
    [summary({ records: [{ drawnLength: 1000, sourceLength: 1000, region: null }] })],
    [summary({ records: [{ sourceLength: 1000, region: { start: 1 } }] })],
    [summary({ records: [{ sourceLength: 1000, region: { start: 0, end: 1000 } }] })],
    [summary({ records: [{ sourceLength: 1000, region: [1, 1000] }] })],
    [summary({ linearWrap: {} })],
    [summary({ linearWrap: wrap({ requested: 'none' }) })],
    [summary({ linearWrap: wrap({ requested: '10kb' }) })],
    [summary({ linearWrap: wrap({ rowLength: 0 }) })],
    [summary({ linearWrap: wrap({ rowCount: 2.5 }) })],
    [summary({ linearWrap: wrap({ recordRows: [] }) })],
    [summary({ linearWrap: wrap({ recordRows: [5, 1] }) })],
    [summary({ linearWrap: wrap({ records: [] }) })],
    [summary({ linearWrap: wrap({ drawnAxisLength: undefined }) })],
    [summary({ linearWrap: { ...wrap(), extra: 1 } })]
  ]) {
    assert.throws(() => validateInputSummaries(bad, results), (error) => (
      error.code === 'RESULT_INVALID' && error.context.field === 'inputSummaries'
    ), JSON.stringify(bad));
  }
});

// A live hide changes what the Result draws without Python: the page compares
// the Feature visibility the Result's paint record says it was drawn with
// (read as its request was built) with the drawing's (`visibilityPaintState`); the summary itself
// holds what Python sent and its warning groups.
test('each summary holds what Python sent and its warning groups', () => {
  const drawing = { featureOverrides: {}, featureVisibilityManualRules: [] };
  const drawn = drawnInputSummaries(validateInputSummaries([summary()], results));
  assert.ok(Object.isFrozen(drawn) && Object.isFrozen(drawn[0]));
  assert.deepEqual(drawn[0], { ...summary(), warningGroups: [{ kind: 'left-out', warnings: summary().warnings }] });
  assert.equal(inputSummaryOf(drawn, 1, 'b.svg'), drawn[0]);
  const hidden = { ...drawing, featureOverrides: { k: { recordKey: 'r', biologicalFeatureId: 'f1', featureVisibility: 'off' } } };
  assert.notEqual(visibilityPaintState(drawing), visibilityPaintState(hidden), 'a hide changes the drawn visibility');
  const labelOnly = { ...drawing, featureOverrides: { k: { recordKey: 'r', biologicalFeatureId: 'f1', featureVisibility: null, labelVisibility: 'off' } } };
  assert.equal(visibilityPaintState(labelOnly), visibilityPaintState(drawing), 'a label-only row sets no visibility');
});

// OV-2954 (Owner 2026-11-09 「Q2=C」): a comparison file whose record IDs repeat is drawn in full, so its warning
// alone does not say part of the input was not drawn (Python's INPUT_WARNINGS_OF_DRAWN_INPUT).
test('a warning of an input drawn in full does not say part of the input was not drawn', () => {
  const repeated = { code: 'comparison_record_id_repeated', message: 'Comparison sequence file a.fna: record ID X names more than one record.' };
  const [alone, both] = drawnInputSummaries(validateInputSummaries([
    summary({ resultIndex: 0, resultName: 'a.svg', warnings: [repeated] }),
    summary({ warnings: [repeated, ...summary().warnings] })
  ], results));
  assert.deepEqual(alone.warningGroups, [{ kind: 'drawn-in', warnings: [repeated] }]);
  // #1777 review 2, LOW 3: the "not drawn" heading sits over the warnings that leave input out only.
  assert.deepEqual(both.warningGroups, [
    { kind: 'left-out', warnings: summary().warnings }, { kind: 'drawn-in', warnings: [repeated] }
  ]);
});

test('a Result on one circle names what it did not draw in one notice, and each section names its own kind (OV-4086)', () => {
  const oneCircleOmitted = [{ kind: 'regions', name: 'islands' }, { kind: 'depth', name: 'cover.depth.tsv' },
    { kind: 'conservation', name: 'ring.fasta' }, { kind: 'regions', name: 'genes' }];
  const warnings = oneCircleOmitted.map(({ name }) => ({ code: 'one_circle_input_not_drawn', message: `${name}: not drawn` }));
  const [drawn] = drawnInputSummaries([summary({ oneCircleOmitted, warnings })]);
  // The one-circle notice names these inputs: the warnings that left part of the input out do not repeat them.
  assert.deepEqual(drawn.warningGroups, []);
  assert.equal(oneCircleOmittedText(drawn),
    'Not drawn on one circle: region annotation set "islands", numeric series "cover.depth.tsv", comparison "ring.fasta", '
    + 'region annotation set "genes". They stay in this drawing and are drawn again when One circle is off.');
  assert.equal(oneCircleOmittedText(drawn, 'regions'),
    'Not drawn on one circle: region annotation set "islands", region annotation set "genes". They stay in this drawing '
    + 'and are drawn again when One circle is off.');
  assert.equal(oneCircleOmittedText(drawn, 'depth'),
    'Not drawn on one circle: numeric series "cover.depth.tsv". They stay in this drawing and are drawn again when One circle is off.');
  assert.equal(oneCircleOmittedText(summary(), 'depth'), '');
  assert.equal(oneCircleOmittedText(null), '');
});

// OV-4221: the names are one list of shown items (`itemListText`), each worded by the UI language, so a language lists
// them its own way (a right-to-left language reads them right to left) instead of an English ', ' join of English names.
test('the one-circle notice lists the inputs it names as the UI language lists items (OV-4221)', async () => {
  const oneCircleOmitted = [{ kind: 'regions', name: 'islands' }, { kind: 'depth', name: 'cover.depth.tsv' }];
  const [drawn] = drawnInputSummaries([summary({ oneCircleOmitted })]);
  const names = ['Regionsatz „islands“', 'numerische Reihe „cover.depth.tsv“'];
  try {
    await setUiLocale('de', async () => ({ default: {
      'Not drawn on one circle: {names}. They stay in this drawing and are drawn again when One circle is off.': '{names}',
      'region annotation set "{name}"': 'Regionsatz „{name}“', 'numeric series "{name}"': 'numerische Reihe „{name}“'
    } }));
    assert.equal(oneCircleOmittedText(drawn), names.join(', '));
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});
