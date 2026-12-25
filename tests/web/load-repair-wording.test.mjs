// The Load repair dialog's sentences (utils/load-repairs.js, the one wording
// owner): each is one catalog key with placeholders, never a sentence built
// from a translated word (docs/internal/I18N_STYLE.md 1.3), and a list in a
// sentence is shown with the locale's list pattern (`listText`). No line of the
// list shows a place in the file; the places are under Details (OV-4501).
import assert from 'node:assert/strict';
import test from 'node:test';

import { SOURCE_LOCALE, setUiLocale } from '../../gbdraw/web/js/utils/i18n.js';
import { describeLoadRepairs, loadRepair } from '../../gbdraw/web/js/utils/load-repairs.js';
import {
  losatExecutionRepairs, readLinearSeqFields, sessionUiFieldRepairs, sliceFieldRepairs
} from '../../gbdraw/web/js/services/config-field-readers.js';
import { storedLegendPositionRepairs } from '../../gbdraw/web/js/services/layout-preferences.js';

/** @typedef {import('../../gbdraw/web/js/utils/load-repairs.js').LoadRepair} LoadRepair */
/** @param {LoadRepair[]} repairs @param {'session' | 'configuration'} [file] */
const dialogOf = (repairs, file) => describeLoadRepairs(repairs.map(loadRepair), file);
/** @param {LoadRepair[]} repairs @param {'session' | 'configuration'} [file] */
const items = (repairs, file) => dialogOf(repairs, file)?.items ?? [];
/** @param {() => void | Promise<void>} check */
const inJapanese = async (check) => {
  try {
    await setUiLocale('ja');
    await check();
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
};

const PART = 'renderRequest.diagramOptions.colors.defaultColorsFile';
const REFERENCE = 'renderRequest.comparisons[0]';
const OTHER = 'otherModeResult.renderRequest';
const repairsWithoutName = () => [
  { code: 'other-result-set-dropped', path: OTHER, effect: 'dropped' },
  { code: 'request-part-dropped', path: PART, effect: 'defaulted' },
  { code: 'request-part-dropped', path: `${PART}.inner`, effect: 'dropped' },
  { code: 'request-reference-dropped', path: REFERENCE, effect: 'dropped' }
];

test('a repair without a name is one whole sentence that names no place in the file', () => {
  assert.deepEqual(items(repairsWithoutName()), [
    'Saved other diagram: its settings could not be read; that diagram and its Results are left out.',
    'Settings: a part of the saved settings could not be read; its default is used.',
    'Settings: a part of the saved settings could not be read and was left out, with the settings inside it.',
    'Settings: a saved setting names a file or record this Session does not hold; it is left out.'
  ]);
  assert.deepEqual(items([{ code: 'other-result-set-dropped', path: OTHER, effect: 'dropped', mode: 'linear' }]), [
    'Saved Linear diagram: its settings could not be read; that diagram and its Results are left out.'
  ]);
});

test('a drawing left without its request is named, and the row says whether its input files go with it', () => {
  const drawing = 'drawings[1].renderRequest';
  assert.deepEqual([{}, { inputsLeftOut: true }].map((inputs) => items([
    { code: 'request-dropped', path: drawing, effect: 'dropped', label: 'Plot', ...inputs }
  ])), [
    ['Saved diagram of the drawing "Plot": the settings of the saved diagram could not be read. The saved diagram, its Results, the feature list and the run metadata are left out; the drawing keeps its settings and the input files they name.'],
    ['Saved diagram of the drawing "Plot": the settings of the saved diagram could not be read. The saved diagram, its Results, the input files it names, the feature list and the run metadata are left out; the drawing keeps any settings saved for it. Choose its input files again to draw it.']
  ]);
  assert.deepEqual([{}, { inputsLeftOut: true }].map((inputs) => items([
    { code: 'other-result-set-dropped', path: drawing, effect: 'dropped', label: 'Plot', ...inputs }
  ])), [
    ['Saved diagram of the drawing "Plot": its settings could not be read; that diagram and its Results are left out.'],
    ['Saved diagram of the drawing "Plot": its settings could not be read; that diagram, its Results and the input files it names are left out. Choose its input files again to draw it.']
  ]);
  // Two drawings give two rows, also when their sentences are equal (OV-4772).
  assert.deepEqual(items(['drawings[1].renderRequest', 'drawings[2].renderRequest.mode'].map((path) => (
    { code: 'other-result-set-dropped', path, effect: 'dropped', label: 'Plot' }))), [
    'Saved diagram of the drawing "Plot": its settings could not be read; that diagram and its Results are left out.',
    'Saved diagram of the drawing "Plot": its settings could not be read; that diagram and its Results are left out.'
  ]);
});

// A drawing's rename is listed before every row that uses its new name (OV-4772, review r2 L-A).
test('a drawing rename is listed first', () => {
  assert.deepEqual(items([
    { code: 'session-part-dropped', path: 'drawings[1].results', effect: 'dropped', label: 'Plot copy' },
    { code: 'request-part-dropped', path: PART, effect: 'defaulted' },
    { code: 'drawing-name-replaced', path: 'drawings[1].name', effect: 'changed', label: 'Plot', used: 'Plot copy' }
  ]), [
    'Drawing "Plot": another drawing of this Session has the same name; it was loaded as "Plot copy".',
    'Saved diagram of the drawing "Plot copy": its saved Results could not be read or shown and are left out; the drawing keeps its settings.',
    'Settings: a part of the saved settings could not be read; its default is used.'
  ]);
});

test('in Japanese, a repair sentence is translated whole, with no English word or fragment inside', async () => {
  await inJapanese(() => {
    assert.deepEqual(items(repairsWithoutName()), [
      '保存されたもう一方の図：その設定を読み取れなかったため、この図とその結果は除外されました。',
      '設定：保存された設定の一部を読み取れなかったため、既定値が使用されます。',
      '設定：保存された設定の一部を読み取れなかったため、その中の設定とともに除外されました。',
      '設定：保存された設定が、このセッションに存在しないファイルまたはレコードを指しているため、除外されます。'
    ]);
    assert.deepEqual(items([{ code: 'other-result-set-dropped', path: OTHER, effect: 'dropped', mode: 'circular' }]), [
      '保存された環状図：その設定を読み取れなかったため、この図とその結果は除外されました。'
    ]);
  });
});

// The seven sentences that said nothing but the place now say what the place was (the design page's table).
test('the sentences that named only a place say what it was, in English and Japanese', async () => {
  const reworded = [
    { code: 'session-part-dropped', path: 'someSessionPart', effect: 'dropped' },
    { code: 'session-field-dropped', path: 'field1', effect: 'dropped' },
    { code: 'session-field-dropped', path: 'field2', effect: 'dropped' },
    { code: 'file-entry-dropped', path: 'resources.files', effect: 'dropped', count: 2 },
    { code: 'file-entry-dropped', path: 'resources.sequences', effect: 'dropped' },
    { code: 'comparison-series-dropped', path: 'renderRequest.comparisons[1]', effect: 'dropped' },
    { code: 'comparison-series-dropped', path: 'renderRequest.comparisons[2]', effect: 'dropped', label: 'pair 2' }
  ];
  assert.deepEqual(items(reworded), [
    'Session file: a part of the file could not be read and is left out.',
    'Session file: 2 fields could not be read and were left out.',
    'Input files: 3 saved entries could not be read and were dropped.',
    'Comparison series: a series has no BLAST table that could be read; it is left out with its sequence files.',
    'Comparison series: the series "pair 2" has no BLAST table that could be read; it is left out with its sequence files.'
  ]);
  assert.deepEqual(items([{ code: 'session-field-dropped', path: 'field1', effect: 'dropped' }]),
    ['Session file: 1 field could not be read and was left out.']);
  await inJapanese(() => assert.deepEqual(items(reworded), [
    'セッションファイル：ファイルの一部を読み取れなかったため、除外されました。',
    'セッションファイル：2個の欄を読み取れなかったため、除外されました。',
    '入力ファイル：保存された3件の項目を読み取れなかったため、破棄されました。',
    '比較系列：ある系列に読み取れるBLASTの表がないため、配列ファイルとともに除外されました。',
    '比較系列：系列「pair 2」に読み取れるBLASTの表がないため、配列ファイルとともに除外されました。'
  ]));
});

// The legacy `files` of a Session 40+ holds input files that load from no other place: its line names them, one line per
// field, so each field's names stay together (the approved page: 「入力ファイルの名前を持つ欄は、その名前を続けて示す」).
// The other fields are counted.
test('a field that holds input files names them in its line; other fields are counted', async () => {
  const repairs = [
    { code: 'session-field-dropped', path: 'field1', effect: 'dropped' },
    { code: 'session-field-dropped', path: 'files', effect: 'dropped', names: ['phage.gb', 'phage.gff'] },
    { code: 'session-field-dropped', path: 'field2', effect: 'dropped' }
  ];
  assert.deepEqual(items(repairs), [
    'Session file: a field that holds input files (phage.gb and phage.gff) could not be read and was left out with those files.',
    'Session file: 2 fields could not be read and were left out.'
  ]);
  assert.deepEqual(items([repairs[1]]), [
    'Session file: a field that holds input files (phage.gb and phage.gff) could not be read and was left out with those files.'
  ]);
  await inJapanese(() => assert.deepEqual(items(repairs), [
    'セッションファイル：入力ファイル（phage.gb、phage.gff）を持つ欄を読み取れなかったため、それらのファイルとともに除外されました。',
    'セッションファイル：2個の欄を読み取れなかったため、除外されました。'
  ]));
});

test('lines that read the same are listed once; Details keeps each place', () => {
  const dialog = dialogOf([
    { code: 'session-part-dropped', path: 'partA', effect: 'dropped' },
    { code: 'session-part-dropped', path: 'partB', effect: 'dropped' }
  ]);
  assert.deepEqual(dialog.items, ['Session file: a part of the file could not be read and is left out.']);
  assert.deepEqual(dialog.details, ['partA', 'partB']);
});

test('the names in a repair sentence are a list: "a and b" in English, the locale pattern in Japanese', async () => {
  const entries = (count) => Array.from({ length: count }, (_, index) => (
    { code: 'legend-color-dropped', path: 'editorState.legend.entries', effect: 'dropped', label: `row${index + 1}` }
  ));
  assert.deepEqual(items(entries(2)), ['Legend: entries "row1" and "row2" had a color the app does not accept and were dropped.']);
  assert.deepEqual(items(entries(3)), ['Legend: entries "row1", "row2", and "row3" had a color the app does not accept and were dropped.']);
  assert.deepEqual(items(entries(7)), [
    'Legend: entries "row1", "row2", "row3", "row4", "row5", and 2 more had a color the app does not accept and were dropped.'
  ]);
  await inJapanese(() => {
    const [line] = items(entries(7));
    assert.ok(line.includes('「row1」、「row2」、「row3」、「row4」、「row5」、ほか2件'), line);
    assert.doesNotMatch(line, /, |\band\b/);
  });
});

// Every code, with a place of its own: no list line shows it (OV-4501, design A).
const EVERY_CODE = /** @type {LoadRepair[]} */ ([
  ['request-dropped', {}], ['request-dropped', { label: 'P' }], ['session-part-dropped', {}], ['session-part-dropped', {}, 'results'],
  ['session-field-dropped', {}], ['session-field-dropped', { label: 'a.gb' }], ['drawing-name-replaced', { label: 'P', used: 'P copy' }],
  ['drawing-name-replaced', { used: 'Linear 2' }], ['other-result-set-dropped', { mode: 'circular' }], ['other-result-set-dropped', { label: 'P' }], ['request-part-dropped', {}],
  ['request-reference-dropped', {}], ['circular-linear-comparisons-dropped', {}], ['setting-replaced', { stored: 'x' }],
  ['setting-replaced', {}], ['setting-entries-dropped', {}], ['file-entry-dropped', {}], ['comparison-series-dropped', {}],
  ['comparison-series-dropped', { label: 'L' }], ['depth-row-disabled', { label: 'D' }],
  ['legend-position-defaulted', { stored: 's' }], ['legend-position-defaulted', { stored: 's', used: 'u' }],
  ['legend-side-defaulted', { stored: 's', used: 'u' }], ['legend-color-dropped', { label: 'C' }],
  ['legend-entry-duplicate', { label: 'C' }], ['legend-edit-overwritten', { label: 'C', used: 'R' }],
  ['legend-edit-rekey-dropped', { label: 'C', used: 'R' }], ['feature-edit-unmatched', {}], ['feature-visibility-narrowed', {}],
  ['hash-selector-unmapped', {}], ['table-row-joined', { line: 1 }], ['table-row-dropped', { line: 1 }],
  ['table-row-invalid', { line: 1 }], ['saved-comparison-results-unread', {}], ['feature-recovery-failed', {}],
  ['record-id-unresolved', { stored: '1' }]
].map(([code, fields, path], index) => ({ code, path: path ?? `zz.place${index}[0]`, effect: 'dropped', ...fields })));

test('no line of the list names a place in the file; Details lists each place once', () => {
  const placed = EVERY_CODE.filter(({ path }) => path.startsWith('zz.'));
  for (const repair of EVERY_CODE) {
    const [line] = items([repair]);
    assert.ok(line, repair.code);
    assert.doesNotMatch(line, /zz\.place|\(\)|\{path\}/, `${repair.code}: ${line}`);
  }
  const dialog = dialogOf(placed);
  // The disclosure's summary is one text, written where the dialog shows it (index.html), not a field of the dialog.
  assert.equal(Object.hasOwn(dialog, 'detailsLabel'), false);
  assert.equal(dialog.details.length, 12);
  assert.equal(dialog.details[11], `and ${placed.length - 11} more`);
  assert.ok(dialog.items.every((line) => !line.includes('zz.place')), dialog.items.join('\n'));
});

const STROKE = (index, field = 'strokeColor') => ({
  code: 'setting-replaced', path: `modes.linear.editorState.featureStrokes.overrides.seq-${index}.${field}`, effect: 'dropped', stored: 'not-a-color'
});

test('saved values that cannot be used are one line per kind and effect, with the count', async () => {
  const repairs = [
    ...Array.from({ length: 16 }, (_, index) => STROKE(index)),
    STROKE(0, 'strokeWidth'), { ...STROKE(1, 'strokeWidth'), effect: 'defaulted' },
    { code: 'setting-replaced', path: 'modes.linear.ui.canvasPadding', effect: 'defaulted', stored: 'wide', used: '0' },
    { code: 'setting-entries-dropped', path: 'modes.linear.features.featureColorOverrides', effect: 'dropped', count: 1 },
    { code: 'setting-entries-dropped', path: 'editorState.legend.entries', effect: 'dropped', count: 2 },
    { code: 'setting-entries-dropped', path: 'editorState.legend.originalOrder', effect: 'dropped' },
    { code: 'setting-replaced', path: 'modes.circular.config.annotationSets[0].annotations[1].id', effect: 'changed' },
    { code: 'setting-replaced', path: 'drawings[1].config.annotationSets[0].annotations[2].id', effect: 'changed' },
    { code: 'setting-replaced', path: 'ui.featurePanelTab', effect: 'defaulted', stored: 'banana', used: 'colors' },
    { code: 'setting-replaced', path: 'ui.losatExecution.threadsPerJob', effect: 'defaulted', stored: '-2', used: 'auto', setting: 'ui.losatExecution.threadsPerJob' },
    { code: 'setting-replaced', path: 'drawings[0].config.losat.threadsPerJob', effect: 'defaulted', stored: '-3', used: 'auto', setting: 'ui.losatExecution.threadsPerJob' }
  ];
  assert.deepEqual(items(repairs), [
    'Feature stroke colors: 16 saved values cannot be used; the defaults are used instead.',
    'Feature stroke widths: 2 saved values cannot be used; the defaults are used instead.',
    'Canvas padding: the saved value "wide" cannot be used; 0 is used instead.',
    'Settings: 2 saved values cannot be used; they are changed.',
    'Other saved values: the saved value "banana" cannot be used; colors is used instead.',
    'LOSAT threads per run: 2 saved values cannot be used; auto is used instead.',
    'Feature colors: 1 saved entry could not be read; it is left out.',
    'Legend: 3 saved entries could not be read; they are left out.'
  ]);
  await inJapanese(() => assert.deepEqual(items(repairs).slice(0, 4), [
    'フィーチャーの線の色：保存された16件の値は使えないため、代わりに既定値を使います。',
    'フィーチャーの線の太さ：保存された2件の値は使えないため、代わりに既定値を使います。',
    'キャンバスの余白：保存された値「wide」は使えないため、代わりに0を使います。',
    '設定：保存された2件の値は使えないため、変えて使います。'
  ]));
});

test('a config setting is named by the words the Settings panel shows, in a Session and in a configuration file', async () => {
  const placement = { code: 'setting-replaced', path: 'modes.circular.config.adv.label_placement', effect: 'defaulted', stored: 'sideways', used: 'auto' };
  const repairs = [
    placement,
    { code: 'setting-replaced', path: 'drawings[0].config.adv.circular_track_slots[1].width', effect: 'dropped', stored: 'wide' },
    { code: 'setting-replaced', path: 'config.adv', effect: 'defaulted', stored: '5' }
  ];
  assert.deepEqual(items(repairs), [
    'Label Placement: the saved value "sideways" cannot be used; auto is used instead.',
    'Custom Track Slots: the saved value "wide" cannot be used; the default is used instead.',
    'Settings: the saved value "5" cannot be used; the default is used instead.'
  ]);
  await inJapanese(() => assert.deepEqual(items([placement]), ['ラベルの配置：保存された値「sideways」は使えないため、代わりにautoを使います。']));
  // A configuration file is the settings themselves: its places start at `form`, `adv` or a list such as `rules`.
  assert.deepEqual(items([
    { code: 'setting-replaced', path: 'adv.feature_shapes', effect: 'kept', stored: '["arrow"]' },
    { code: 'setting-replaced', path: 'form', effect: 'kept', stored: '5' },
    { code: 'setting-entries-dropped', path: 'rules', effect: 'dropped', count: 2 }
  ], 'configuration'), [
    'Feature rendering: the saved value "["arrow"]" cannot be used; the current value stays.',
    'Settings: the saved value "5" cannot be used; the current value stays.',
    'Settings: 2 saved entries could not be read; they are left out.'
  ]);
});

// A control that names its setting with a word that means something else elsewhere on the page reads it in a context of
// its own (`tx`): the record selector is 「環状図のレコード」, not the region crop's 「環状レコード」 (a circular record).
test('a setting whose control names it in a context of its own is named in that context', async () => {
  const selector = { code: 'setting-replaced', path: 'modes.circular.config.form.circular_record_selector', effect: 'dropped', stored: '#9' };
  const intent = { code: 'setting-replaced', path: 'modes.circular.config.adv.circular_grouping_intent', effect: 'dropped', stored: 'x' };
  assert.deepEqual(items([selector]), ['Circular record: the saved value "#9" cannot be used; the default is used instead.']);
  await inJapanese(() => {
    assert.deepEqual(items([selector]), ['環状図のレコード：保存された値「#9」は使えないため、代わりに既定値を使います。']);
    // Both settings have the one name, so their values share one line (D-09).
    assert.deepEqual(items([selector, intent]), ['環状図のレコード：保存された2件の値は使えないため、代わりに既定値を使います。']);
  });
});

// The Linear drawing's saved comparisons are not a setting: they are named by the Comparison section that shows them.
test('a saved Linear comparison that cannot be read is named as a comparison', async () => {
  const comparison = { code: 'setting-entries-dropped', path: 'modes.linear.files.linearCanonicalComparisons', effect: 'dropped', count: 1 };
  const session2744 = { code: 'setting-entries-dropped', path: 'files.linearCanonicalComparisons', effect: 'dropped', count: 2 };
  assert.deepEqual(items([comparison]), ['Comparison: 1 saved entry could not be read; it is left out.']);
  assert.deepEqual(items([session2744]), ['Comparison: 2 saved entries could not be read; they are left out.']);
  await inJapanese(() => assert.deepEqual(items([comparison]), ['比較：保存された1件の項目を読み取れないため、読み込みません。']));
});

test('a saved diagram\'s settings are settings: named when the producer names the setting, else Settings', async () => {
  const comparisonHeight = /** @type {const} */ ('config.adv.comparison_height');
  const repairs = [
    // A Session 31-33 request's override, and a schema 1-2 request's full config (legacy-render-request.js).
    { code: 'setting-replaced', path: 'renderRequest.diagramOptions.configOverrides.comparison_height', effect: 'dropped', stored: '-2', setting: comparisonHeight },
    { code: 'setting-replaced', path: 'otherModeResult.renderRequest.diagramOptions.config.canvas.linear.comparison_height', effect: 'defaulted', stored: '0', setting: comparisonHeight },
    // A wrap length and a figure width the request projection cannot read (session-request.js).
    { code: 'setting-replaced', path: 'drawings[1].config.unmanagedConfigOverrides.canvas.linear.wrap_length', effect: 'dropped', stored: 'abc', setting: 'config.form.linear_wrap_length' },
    { code: 'setting-replaced', path: 'canvas.figure_width', effect: 'dropped', stored: '180 parsecs', setting: 'config.form.figure_width' },
    // Request values no producer names a setting for.
    { code: 'setting-replaced', path: 'drawings[0].renderRequest.diagramOptions.tracks.circularTrackSlots[1].innerGapPx', effect: 'changed', stored: '4', used: '4 px' },
    { code: 'setting-entries-dropped', path: 'otherModeResult.renderRequest.records', effect: 'dropped', count: 1 },
    // The app's own state is not a setting of the saved diagram.
    { code: 'setting-replaced', path: 'ui.featurePanelTab', effect: 'defaulted', stored: 'banana', used: 'colors' }
  ];
  assert.deepEqual(items(repairs), [
    'Match height: 2 saved values cannot be used; the defaults are used instead.',
    'Wrap Rows: the saved value "abc" cannot be used; the default is used instead.',
    'Figure width: the saved value "180 parsecs" cannot be used; the default is used instead.',
    'Settings: the saved value "4" cannot be used; 4 px is used instead.',
    'Other saved values: the saved value "banana" cannot be used; colors is used instead.',
    // A code's lines follow the lines of the codes before it in the dialog's order.
    'Settings: 1 saved entry could not be read; it is left out.'
  ]);
  await inJapanese(() => assert.deepEqual(items(repairs.slice(4, 5)), ['設定：保存された値「4」は使えないため、代わりに4 pxを使います。']));
});

// OV-4501, D-22: a setting stored outside `config` (the app's `ui`, a drawing's `ui`, a Linear record card) is a
// setting. Its reader names it (`setting`), and the line shows its on-screen name, or "Settings" when the page names
// it by no word of its own; only saved state that is not a setting is "Other saved values".
test('a setting stored outside config is named as the page names it, else Settings; other saved state is not a setting', async () => {
  /** @param {readonly LoadRepair[]} repairs */
  const lines = (repairs) => describeLoadRepairs(repairs)?.items ?? [];
  assert.deepEqual(lines(storedLegendPositionRepairs({ layoutPreferences: { circular: { single: { legend: 'right', plotTitlePosition: 'sideways' } } } }, 'ui')),
    ['Plot Title Position: the saved value "sideways" cannot be used; none is used instead.']);
  assert.deepEqual(lines(storedLegendPositionRepairs({ layoutPreferences: 5 }, 'drawings[0].ui', { slotOf: 'linear' })),
    ['Settings: the saved value "5" cannot be used; the default is used instead.']);
  assert.deepEqual(lines(sliceFieldRepairs({ ui: { linearTypographyLinked: 'yes' } }, 'drawings[0]', 'linear')),
    ['Link Scale and Ruler Label Font Sizes: the saved value "yes" cannot be used; false is used instead.']);
  assert.deepEqual(lines(sessionUiFieldRepairs({
    mode: 'spiral', featurePanelTab: 'x', autoLabelReflow: 'q', paletteInstantPreviewEnabled: 'q', generatedMultiRecordCanvas: 'q',
    cInputType: 'zip', downloadDpi: 7, circularPlotTitlePosition: 'sideways', appliedPaletteColors: 3
  }, 'ui')), [
    // The drawing the app shows and the Feature panel's tab are views, not settings.
    'Other saved values: the saved value "spiral" cannot be used; circular is used instead.',
    'Other saved values: the saved value "x" cannot be used; colors is used instead.',
    'Auto Reflow: the saved value "q" cannot be used; true is used instead.',
    'Palette instant preview: the saved value "q" cannot be used; true is used instead.',
    // What the Result was drawn with is not a setting.
    'Other saved values: the saved value "q" cannot be used; true is used instead.',
    // The input type and the PNG DPI are settings the page names by no word of their own.
    'Settings: the saved value "zip" cannot be used; gb is used instead.',
    'Settings: the saved value "7" cannot be used; 300 is used instead.',
    'Plot Title Position: the saved value "sideways" cannot be used; none is used instead.',
    'Other saved values: the saved value "3" cannot be used; the default is used instead.'
  ]);
  assert.deepEqual(lines(losatExecutionRepairs({ executionMode: 'fast', threadsPerJob: '-2', totalThreadBudget: 'all', parallelWorkers: 'x', jobs: 3 }, 'ui.losatExecution', { own: true })), [
    'Settings: the saved value "3" cannot be used; the default is used instead.',
    'LOSAT parallel runs: the saved value "x" cannot be used; the default is used instead.',
    'LOSAT execution: the saved value "fast" cannot be used; auto is used instead.',
    'LOSAT threads per run: the saved value "-2" cannot be used; auto is used instead.',
    'LOSAT total threads: the saved value "all" cannot be used; safe is used instead.'
  ]);
  assert.deepEqual(lines(losatExecutionRepairs(5, 'ui.losatExecution', { own: true })),
    ['Settings: the saved value "5" cannot be used; the default is used instead.']);
  // A Session 44 or older draft keeps them in `config.losat`: the same names.
  assert.deepEqual(lines(losatExecutionRepairs({ threadsPerJob: '-2' }, 'drawings[0].config.losat')),
    ['LOSAT threads per run: the saved value "-2" cannot be used; auto is used instead.']);
  assert.deepEqual(lines(readLinearSeqFields({
    losat_gencode: 'x', region_start: 'a', region_end: -3, region_reverse: 'y', windows: 4, definition: {}, record_subtitle: [],
    file_definition: 3, file_subtitle: {}, inferred_definition: 2, region_record_id: 4
  }, 'webFiles.bindings.linearSeqs[0]').repairs), [
    'LOSAT Gencode: the saved value "x" cannot be used; 1 is used instead.',
    'Region: 3 saved values cannot be used; the defaults are used instead.',
    'Region: the saved value "y" cannot be used; false is used instead.',
    'Windows: the saved value "4" cannot be used; the default is used instead.',
    'Organism / strain: the saved value "{}" cannot be used; the default is used instead.',
    'Subtitle / title: the saved value "[]" cannot be used; the default is used instead.',
    // The file's own texts, kept to show its default.
    'Other saved values: 3 saved values cannot be used; the defaults are used instead.'
  ]);
  await inJapanese(() => assert.deepEqual(lines(sliceFieldRepairs({ ui: { linearTypographyLinked: 'yes' } }, 'drawings[0]', 'linear')),
    ['スケールとルーラーラベルのフォントサイズを連動：保存された値「yes」は使えないため、代わりにfalseを使います。']));
});

test('Details lists one compact line per record: place, line, label, stored value, count', () => {
  const dialog = dialogOf([
    { code: 'setting-replaced', path: 'modes.linear.ui.canvasPadding', effect: 'defaulted', stored: 'wide', used: '0' },
    { code: 'setting-entries-dropped', path: 'modes.linear.features.featureColorOverrides', effect: 'dropped', count: 3 },
    { code: 'legend-color-dropped', path: 'editorState.legend.entries', effect: 'dropped', label: 'CDS' },
    { code: 'table-row-dropped', path: 'label-whitelist', effect: 'dropped', line: 4 }
  ]);
  assert.deepEqual(dialog.details, [
    'modes.linear.ui.canvasPadding = "wide"',
    'modes.linear.features.featureColorOverrides (3)',
    'editorState.legend.entries ("CDS")',
    'label-whitelist:4'
  ]);
  assert.deepEqual(dialog.breakPaths, ['modes.linear.ui.canvasPadding', 'modes.linear.features.featureColorOverrides',
    'editorState.legend.entries', 'label-whitelist']);
});

// OV-4226: the inputs a dropped field held are one list of the UI language after the field, each name whole: the
// first five, then how many more (`listWithMoreText`), never an English ', ' join cut at 60 characters.
test('the inputs a dropped field held are listed whole, as the UI language lists items', async () => {
  const long = `${'n'.repeat(70)}.gb`;
  const names = ['phage.gb', long, 'c.gb', 'd.gb', 'e.gb', 'f.gb', 'g.gb'];
  const held = (list) => [{ code: 'session-field-dropped', path: 'files', effect: 'dropped', names: list }];
  assert.deepEqual(items(held(['phage.gb', 'phage.gff'])),
    ['Session file: a field that holds input files (phage.gb and phage.gff) could not be read and was left out with those files.']);
  assert.deepEqual(items(held(names)),
    [`Session file: a field that holds input files (phage.gb, ${long}, c.gb, d.gb, e.gb, and 2 more) could not be read and was left out with those files.`]);
  try {
    await setUiLocale('ja', async () => ({ default: {
      '{count} more': 'ほか{count}件',
      'Session file: a field that holds input files ({label}) could not be read and was left out with those files.': 'Session ファイル: 入力ファイル（{label}）を持つ欄は読めませんでした。'
    } }));
    const [line] = items(held(names));
    assert.ok(line.includes(`（phage.gb、${long}、c.gb、d.gb、e.gb、ほか2件）`), line);
    assert.doesNotMatch(line, /, |…/);
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

// A Session is untrusted input, so each name is bounded at the path limit (200
// characters, as `path`) like every text field of a record. A name is not a
// place the dialog breaks (`breakPaths` holds only the paths, OV-3761): a name
// that fits a line moves to the next line whole, never split at its dot; a name
// wider than its line breaks as any long token does (`long-word-wrap`).
test('each input name is bounded at the path limit, and the dialog breaks only the path, never a file name at its dot', () => {
  const long = `${'n'.repeat(246)}.gb`;
  const names = [long, 'plasmid.gb', 'b.gb', 'c.gb', 'd.gb', 'hidden.gb'];
  const [repair] = [{ code: 'session-field-dropped', path: 'files', effect: 'dropped', names }].map(loadRepair);
  assert.equal(long.length, 249);
  assert.equal(repair.names[0], `${'n'.repeat(199)}…`);
  assert.deepEqual(repair.names.slice(1), names.slice(1));
  const dialog = describeLoadRepairs([repair]);
  assert.deepEqual(dialog.breakPaths, ['files']);
  assert.ok(dialog.items[0].includes('plasmid.gb'), dialog.items[0]);
});
