// The label fit report Python sends, the draft fields a row writes, and the
// dialog that shows the rows (LP-D43, LP-D45, LP-D48, OD-F14).
import assert from 'node:assert/strict';
import test from 'node:test';
import { modeDrawing } from './helpers/drawing-state.mjs';

import { t } from '../../gbdraw/web/js/utils/i18n.js';

globalThis.window = {
  Vue: {
    ref: (value) => ({ value }),
    reactive: (value) => value,
    computed: (getter) => ({ get value() { return getter(); } }),
    nextTick: async () => {}
  },
  DOMPurify: { sanitize: (value) => value }
};
globalThis.document = {};

const { state } = await import('../../gbdraw/web/js/state.js');
await (await import('./helpers/drawing-state.mjs')).addStartLinearDrawing();
const { draftFieldsForConfigValues } = await import('../../gbdraw/web/js/services/session-request.js');
const {
  labelCapacityNoticeText, labelCapacityText, labelFitRowNoteText, labelFitRowReasonText, normalizeLabelCapacityNotice,
  normalizeLabelFitFailure, normalizeLabelFitRow, normalizeResultLabelFits
} = await import('../../gbdraw/web/js/services/label-fit.js');
const { SOURCE_LOCALE, setUiLocale, uiLocale } = await import('../../gbdraw/web/js/utils/i18n.js');
const { createLabelFitDialog } = await import('../../gbdraw/web/js/app/label-fit-dialog.js');

const drawing = modeDrawing(state, 'circular');
const Y_OFFSET = 'labels.unified_adjustment.outer_labels.y_radius_offset';
const row = (kind, status, extra = {}) => ({
  kind, title: kind.replace(/_/g, ' '), status, values: null, trackOptions: {}, settings: [], canvasSize: null,
  reason: null, remaining: [], ...extra
});
const foundRow = (kind, value) => row(kind, 'found', {
  values: { [Y_OFFSET]: value }, settings: [{ name: 'Outer Y Offset', unit: '', value }],
  canvasSize: { width: 1708, height: 1130 }
});
const report = (rows, { drawn = false } = {}) => ({
  schema: 1, drawn, overlapPairs: drawn ? 0 : 3, crossingPairs: 5, definitionOverlaps: 0, regionOverlaps: 0,
  notice: drawn ? [{ field: 'crossing_pairs', count: 5 }] : [],
  records: [{ recordId: 'NC_1', recordIndex: 0, labelKind: 'circular_outer',
    labelCount: 80, fontSize: 18, overlapPairs: drawn ? 0 : 3, crossingPairs: 5, definitionOverlaps: 0,
    regionOverlaps: 0, refused: false, capacityRatio: null,
    counts: [{ field: 'overlap_pairs', count: drawn ? 0 : 3 }, { field: 'crossing_pairs', count: 5 }] }],
  rows,
  remedies: []
});
const SPACING_LIMIT = { kind: 'spacing_limit', limit: 0.1 };
const failure = (value, rowToken = null) => JSON.stringify({ report: value, rowToken });
const normalizeReport = (value) => normalizeLabelFitFailure(failure(value)).report;

// At a requested size Python sends its estimate of each requested side with the figure_size remedy (issue #1427).
test('a report reads Python\'s larger-figure estimate only with the figure_size remedy', () => {
  const sized = (largerFigure, remedies = ['filter', 'figure_size']) => ({
    ...report([]), remedies, ...(largerFigure === undefined ? {} : { largerFigure })
  });
  assert.equal(normalizeReport(sized(undefined)).largerFigure, null);
  assert.equal(normalizeReport(report([])).largerFigure, null);
  assert.deepEqual(normalizeReport(sized({ width: '240.3 mm', height: null })).largerFigure, { width: '240.3 mm', height: null });
  assert.deepEqual(normalizeReport(sized({ width: null, height: '9.5 in' })).largerFigure, { width: null, height: '9.5 in' });
  for (const bad of [{ width: null, height: null }, { width: '240.3mm', height: null }, { width: '240.3 mm' },
    { width: '240.3 millimetres', height: null }, { width: null, height: '9.5' },
    // A unit Python does not list.
    { width: '240.3 ft', height: null }, { width: null, height: '5 pt' },
    { width: '240.3 mm', height: null, depth: null }, null]) {
    assert.throws(() => normalizeReport(sized(bad)), undefined, JSON.stringify(bad));
  }
  assert.throws(() => normalizeReport(sized({ width: '240.3 mm', height: null }, ['filter'])), undefined, 'no estimate without the remedy');
});

// After the row search finds no row that fits (NO-ROW-WAYS), Python names the requested sides without an estimate
// (true), since the room the labels need is not known (PD-OI-114 r3).
test('a report reads the requested sides of a larger figure that Python cannot estimate', () => {
  const sized = (largerFigure) => ({ ...report([]), remedies: ['filter', 'figure_size', 'linear'], largerFigure });
  assert.deepEqual(normalizeReport(sized({ width: true, height: null })).largerFigure, { width: true, height: null });
  assert.deepEqual(normalizeReport(sized({ width: null, height: true })).largerFigure, { width: null, height: true });
  assert.deepEqual(normalizeReport(sized({ width: true, height: true })).largerFigure, { width: true, height: true });
  // A side is an estimate, true, or null: never false, and never an estimate on one side and none on the other.
  for (const bad of [{ width: false, height: null }, { width: true, height: false }, { width: true, height: '9.5 in' },
    { width: '240.3 mm', height: true }, { width: 'true', height: null }, { width: 1, height: null }]) {
    assert.throws(() => normalizeReport(sized(bad)), undefined, JSON.stringify(bad));
  }
});

test('the failure reader keeps Python\'s rows in order, the record counts, and the row token', () => {
  const rows = [foundRow('outward_vertical', 1.15), row('tighter_rows', 'not_found', { reason: SPACING_LIMIT }),
    row('combination', 'not_computed'),
    row('labels_out', 'found', { values: { 'labels.circular.scope': 'outer' },
      settings: [{ name: 'Label Mode', unit: '', value: 'Out' }], canvasSize: { width: 900, height: 900 } })];
  const { report: parsed, rowToken } = normalizeLabelFitFailure(failure(report(rows), 'circular:2:0'));
  assert.equal(rowToken, 'circular:2:0');
  assert.deepEqual(parsed.records[0].counts, [{ field: 'overlap_pairs', count: 3 }, { field: 'crossing_pairs', count: 5 }]);
  assert.deepEqual(parsed.rows[3].values, { 'labels.circular.scope': 'outer' });
  assert.equal(parsed.rows[3].settings[0].value, 'Out');
  assert.deepEqual(parsed.rows.map((item) => [item.kind, item.status]),
    [['outward_vertical', 'found'], ['tighter_rows', 'not_found'], ['combination', 'not_computed'], ['labels_out', 'found']]);
  assert.deepEqual(parsed.rows[0].values, { [Y_OFFSET]: 1.15 });
  const separate = normalizeLabelFitRow(row('separate_features', 'found', { values: { 'canvas.resolve_overlaps': true },
    settings: [{ name: 'Resolve Overlaps', unit: '', value: 'On' }], canvasSize: { width: 700, height: 700 } }));
  assert.deepEqual(separate.values, { 'canvas.resolve_overlaps': true });
  assert.equal(separate.settings[0].value, 'On');
  assert.deepEqual(parsed.rows[0].canvasSize, { width: 1708, height: 1130 });
  assert.deepEqual(parsed.rows[1].reason, SPACING_LIMIT);
  assert.equal(normalizeLabelFitFailure(undefined), null);
  assert.ok(Object.isFrozen(parsed.rows[0].values));
});

test('the notice bar words the counts Python names, read by field name, when it is shown (OV-3515)', async () => {
  const { readFile } = await import('node:fs/promises');
  const { labelFitNoticeText } = await import('../../gbdraw/web/js/services/label-fit.js');
  const parsed = normalizeReport(report([], { drawn: true }));
  assert.deepEqual(parsed.notice, [{ field: 'crossing_pairs', count: 5 }]);
  assert.ok(Object.isFrozen(parsed.notice));
  assert.deepEqual(labelFitNoticeText([{ field: 'crossing_pairs', count: 1 }, { field: 'definition_overlaps', count: 3 },
    { field: 'region_overlaps', count: 1 }, { field: 'region_cuts', count: 2 }, { field: 'region_track_overlaps', count: 4 },
    { field: 'region_rooms_past_centre', count: 1 }, { field: 'region_rooms_clipped', count: 2 },
    { field: 'region_cuts_left_out', count: 1 }, { field: 'definition_track_overlaps', count: 2 }]), [
    'Leader lines cross (1 pair).',
    'Labels cover the definition text (3).',
    'Region labels overlap other labels or lines (1).',
    'Region labels are cut to fit their circle (2).',
    'Region labels lie on other tracks: the set track radii leave them no room (4).',
    'Region labels are left out: there is no room for them before the centre (1).',
    'Region labels are left out: their clipped slots have no room for them, would cut their letters, or hide their marks (2).',
    'Region labels are left out: no letter of them fits their circle (1).',
    'The definition text overlaps a track (2 lines).'
  ]);
  const invalid = (error) => error.code === 'RESULT_INVALID';
  // Python's former sentences, a field the notice never names (overlapping labels), an unknown field, a bad count.
  for (const notice of [['Leader lines cross (5 pairs).'], [5], undefined, [{ field: 'overlap_pairs', count: 1 }],
    [{ field: 'crossings', count: 1 }], [{ field: 'crossing_pairs', count: -1 }], [{ field: 'crossing_pairs' }]]) {
    assert.throws(() => normalizeReport({ ...report([]), notice }), invalid, JSON.stringify(notice));
  }
  const html = await readFile(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  const bar = html.slice(html.indexOf('data-testid="label-fit-notice"'), html.indexOf("{{ t('Choose a fix') }}</button>"));
  // The template words the counts on each render, so the bar follows a change of language.
  assert.match(bar, /v-for="\(sentence, index\) in labelFitNoticeText\(labelFitNotice\.report\.notice\)"/);
  assert.doesNotMatch(bar, /Leader lines cross|definition text|'pairs'/);
});

const noticeRow = () => row('separate_features', 'found_with_notice', { values: { 'canvas.resolve_overlaps': true },
  settings: [{ name: 'Resolve Overlaps', unit: '', value: 'On' }], canvasSize: { width: 1045, height: 873 },
  remaining: [{ field: 'crossing_pairs', count: 14 }] });

test('a row that leaves crossing leaders carries its settings and what it leaves (LP-D57)', () => {
  const parsed = normalizeLabelFitRow(noticeRow());
  assert.equal(parsed.status, 'found_with_notice');
  assert.deepEqual(parsed.values, { 'canvas.resolve_overlaps': true });
  assert.deepEqual(parsed.canvasSize, { width: 1045, height: 873 });
  assert.deepEqual(parsed.remaining, [{ field: 'crossing_pairs', count: 14 }]);
  assert.deepEqual(normalizeLabelFitRow(row('x', 'not_found')).remaining, []);
  const invalid = (error) => error.code === 'RESULT_INVALID';
  // Offered like a found row: it has values and a canvas size.
  assert.throws(() => normalizeLabelFitRow(row('x', 'found_with_notice')), invalid);
  assert.throws(() => normalizeLabelFitRow({ ...noticeRow(), remaining: 14 }), invalid);
  assert.throws(() => normalizeLabelFitRow({ ...noticeRow(), remaining: [{ field: 'crossings', count: 14 }] }), invalid);
  // A count Python's note never names (neither a note field nor a region label warning) is no row (OV-3109 L1).
  assert.throws(() => normalizeLabelFitRow({ ...noticeRow(), remaining: [{ field: 'overlap_pairs', count: 1 }] }), invalid);
  assert.throws(() => normalizeLabelFitRow({ ...noticeRow(), remaining: [{ field: 'crossing_pairs', count: -1 }] }), invalid);
  assert.throws(() => normalizeLabelFitRow({ ...noticeRow(), remaining: undefined }), invalid);
});

test('a malformed report or row is RESULT_INVALID', () => {
  const invalid = (error) => error.code === 'RESULT_INVALID';
  assert.throws(() => normalizeLabelFitFailure('{'), invalid);
  assert.throws(() => normalizeLabelFitFailure(failure({ ...report([]), schema: 2 })), invalid);
  assert.throws(() => normalizeLabelFitFailure(failure(report([]), '')), invalid);
  const [record] = report([]).records;
  assert.throws(() => normalizeLabelFitFailure(failure({ ...report([]), records: [{ ...record, counts: 3 }] })), invalid);
  assert.throws(() => normalizeLabelFitRow(row('x', 'maybe')), invalid);
  // A found row has values and a canvas size.
  assert.throws(() => normalizeLabelFitRow(row('x', 'found')), invalid);
  assert.throws(() => normalizeLabelFitRow({ ...foundRow('x', 1), values: { [Y_OFFSET]: { wide: true } } }), invalid);
  // A setting shows a number or the option word, never a raw switch.
  assert.throws(() => normalizeLabelFitRow({ ...foundRow('x', 1), settings: [{ name: 'Resolve Overlaps', unit: '', value: true }] }),
    invalid);
});

// LP-D68, LP-D82: a Linear figure drawn with region labels over other labels or
// lines warns with its count and offers no fix.
const regionReport = () => ({
  ...report([], { drawn: true }), crossingPairs: 0, regionOverlaps: 1,
  notice: [{ field: 'region_overlaps', count: 1 }],
  records: [{ recordId: 'adjacent', recordIndex: null, labelKind: 'linear_region', labelCount: 1,
    fontSize: 10, overlapPairs: 0, crossingPairs: 0, definitionOverlaps: 0, regionOverlaps: 1, refused: false,
    capacityRatio: null, counts: [{ field: 'region_overlaps', count: 1 }] }]
});

test('a region label report carries its count, and its notice offers no fix without rows (LP-D82)', async () => {
  const { readFile } = await import('node:fs/promises');
  const [entry] = normalizeResultLabelFits([{ resultIndex: 0, resultName: 'fit.svg', rowToken: null,
    report: regionReport() }], [{ name: 'fit.svg' }]);
  assert.equal(entry.report.regionOverlaps, 1);
  assert.equal(entry.report.records[0].regionOverlaps, 1);
  assert.deepEqual(entry.report.rows, []);
  assert.deepEqual(entry.report.notice, [{ field: 'region_overlaps', count: 1 }]);
  const invalid = (error) => error.code === 'RESULT_INVALID';
  assert.throws(() => normalizeReport({ ...regionReport(), regionOverlaps: -1 }), invalid);
  const html = await readFile(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  assert.match(html, /<button v-if="labelFitNotice\.report\.rows\.length" [^>]*@click="openLabelFitNotice">\{\{ t\('Choose a fix'\) \}\}<\/button>/);
});

test('a Result\'s report names that Result by index and name', () => {
  const entry = { resultIndex: 0, resultName: 'fit.svg', report: report([], { drawn: true }), rowToken: 'circular:1:0' };
  const [parsed] = normalizeResultLabelFits([entry], [{ name: 'fit.svg' }]);
  assert.equal(parsed.rowToken, 'circular:1:0');
  assert.deepEqual(normalizeResultLabelFits(undefined, []), []);
  assert.throws(() => normalizeResultLabelFits([entry], [{ name: 'other.svg' }]), (error) => error.code === 'RESULT_INVALID');
});

test('a row\'s config paths become the draft fields the request mapping projects back', () => {
  const { adv } = modeDrawing(state, 'circular');
  const draft = (values) => draftFieldsForConfigValues(values, 'circular', adv);
  assert.deepEqual(draft({ [Y_OFFSET]: 1.15 }), { form: {}, adv: { outer_label_y_offset: 1.15 } });
  assert.deepEqual(draft({ 'labels.font_size.short': 12, 'labels.font_size.long': 12 }),
    { form: {}, adv: { label_font_size: 12 } });
  assert.deepEqual(draft({ 'labels.spacing.circular': 0.5 }), { form: {}, adv: { circular_label_spacing: 0.5 } });
  // Word rows: every label outside, radial labels.
  assert.deepEqual(draft({ 'labels.circular.scope': 'outer' }), { form: { labels_mode: 'out' }, adv: {} });
  assert.deepEqual(draft({ 'labels.circular.placement': 'radial' }),
    { form: {}, adv: { circular_label_placement: 'radial' } });
  // "Separate overlapping features" (LP-D52) switches the mode's Resolve Overlaps control on.
  assert.deepEqual(draft({ 'canvas.resolve_overlaps': true }), { form: {}, adv: { resolve_overlaps: true } });
  // "Smaller definition font" (D-12) sets Record Labels > Default font size.
  assert.deepEqual(draft({ 'objects.definition.circular.font_size': 16.5 }), { form: {}, adv: { def_font_size: 16.5 } });
  assert.deepEqual(draftFieldsForConfigValues({ 'canvas.resolve_overlaps': true }, 'linear', modeDrawing(state, 'linear').adv),
    { form: {}, adv: { resolve_overlaps: true } });
  // "Narrow the inside tracks" (PD-OI-097, N-a) sets the Circular Center Reserved Radius, a track option of the
  // request (by its request name, not a config path) that the request reads from the same draft field; no new
  // Session field.
  assert.deepEqual(draftFieldsForConfigValues({}, 'circular', adv, { centerReservedRadius: 231.99 }),
    { form: {}, adv: { center_reserved_radius: 231.99 } });
  const unknown = (error) => error.code === 'INPUT_INVALID' && error.context.reason === 'UNKNOWN_CONFIG_PATH';
  assert.throws(() => draftFieldsForConfigValues({}, 'circular', adv, { centerReservedRadius: '231.99' }), unknown);
  assert.throws(() => draftFieldsForConfigValues({}, 'linear', modeDrawing(state, 'linear').adv,
    { centerReservedRadius: 231.99 }), unknown);
  assert.throws(() => draftFieldsForConfigValues({}, 'circular', adv, { circularTrackAxisIndex: 1 }), unknown);
  // The old config-path spelling is no row value.
  assert.throws(() => draft({ 'tracks.center_reserved_radius': 231.99 }), unknown);
  assert.throws(() => draftFieldsForConfigValues({ 'labels.unknown': 1 }, 'circular', adv), unknown);
  assert.throws(() => draftFieldsForConfigValues({}, 'circular', adv), unknown);
});

test('a row may write exactly the config paths Python\'s rows send, in the mode that sends them', async () => {
  const { readFile } = await import('node:fs/promises');
  const { applyLabelFitValues } = await import('../../gbdraw/web/js/services/config.js');
  const fit = await readFile(new URL('../../gbdraw/labels/fit.py', import.meta.url), 'utf8');
  const constants = new Map([...fit.matchAll(/^([A-Z_]+_PATHS?) = (.+)$/gm)]
    .map(([, name, value]) => [name, [...value.matchAll(/"([^"]+)"/g)].map(([, path]) => path)]));
  const {
    SEPARATE_FEATURES_PATH: [separate], FONT_SIZE_PATHS: fontSizes, CENTER_RESERVED_RADIUS_PATH: [trackOption], ...single
  } = Object.fromEntries(constants);
  assert.equal(fontSizes.length, 2);
  const sample = { [separate]: true, 'labels.circular.scope': 'outer', 'labels.circular.placement': 'radial' };
  const unknown = (error) => error.code === 'INPUT_INVALID' && error.context.reason === 'UNKNOWN_CONFIG_PATH';
  // Python's row keeps the track option's own key; the Web payload sends it as a request track option instead.
  assert.throws(() => applyLabelFitValues(modeDrawing(state, 'circular'), { [trackOption]: 1.1 }, 'circular'), unknown);
  // Circular rows: every path Python names; Linear rows: separate overlapping features only.
  applyLabelFitValues(modeDrawing(state, 'circular'), Object.fromEntries(fontSizes.map((path) => [path, 12])), 'circular');
  for (const [path] of Object.values(single)) {
    applyLabelFitValues(modeDrawing(state, 'circular'), { [path]: sample[path] ?? 1.1 }, 'circular');
  }
  applyLabelFitValues(modeDrawing(state, 'linear'), { [separate]: true }, 'linear');
  // Label settings no row sends are not row writes.
  for (const [values, mode] of [
    [{ 'labels.unified_adjustment.inner_labels.x_radius_offset': 1.1 }, 'circular'],
    [{ 'labels.unified_adjustment.inner_labels.y_radius_offset': 1.1 }, 'circular'],
    [{ 'labels.spacing.linear': 0.5 }, 'linear'],
    [{ 'labels.linear.scope': 'out' }, 'linear']
  ]) {
    assert.throws(() => applyLabelFitValues(modeDrawing(state, mode), values, mode), unknown, JSON.stringify(values));
  }
});

const dialogHarness = ({
  computeRow = async () => ({}), onWrite = () => {}, alignmentWork = () => null,
  errorSummary = () => 'The row could not be computed.'
} = {}) => {
  const steps = [];
  const writes = [];
  const generates = [];
  const shown = [];
  const pending = { value: false };
  const closes = [];
  const dialog = createLabelFitDialog({
    showRecordText: (recordId) => { shown.push(recordId); return true; },
    reactive: (value) => value,
    computeRow,
    writeRowSettings: (settings, written) => { writes.push({ ...settings, drawing: written }); onWrite(); },
    withHistory: (label, handler, cancel) => async (choice) => {
      if (choice === 'cancel') return cancel();
      steps.push(label());
      pending.value = true;
      try { return handler(choice); } finally { pending.value = false; closes.splice(0).forEach((close) => close()); }
    },
    closeAfterChoice: (close) => closes.push(close),
    choicePending: () => pending.value,
    runAnalysis: async () => { generates.push(true); },
    errorSummary,
    alignment: { busy: alignmentWork }
  });
  return { dialog, steps, writes, generates, shown, pending };
};

// OV-3109: Python sends why a row has no value and what a row leaves as kinds, numbers and counts by field name;
// the dialog words them in the shown language, a count in its plural form.
const reasonRows = () => [
  row('outward_both', 'not_found', { reason: { kind: 'xy_offset_limit', limit: 2 } }),
  row('outward_vertical', 'not_found', { reason: { kind: 'y_offset_limit', limit: 2 } }),
  row('outward_horizontal', 'not_found', { reason: { kind: 'x_offset_limit', limit: 2 } }),
  row('smaller_font', 'not_found', { reason: { kind: 'font_limit', limit: 6 } }),
  row('tighter_rows', 'not_found', { reason: SPACING_LIMIT }),
  row('combination', 'not_found', { reason: { kind: 'combination_limit', fontSize: 13.5, limit: 2 } }),
  row('labels_out', 'not_found', { reason: { kind: 'labels_do_not_fit', counts: [
    { field: 'overlap_pairs', count: 0 }, { field: 'crossing_pairs', count: 1 }] } }),
  row('radial', 'not_found', { reason: { kind: 'labels_not_placed' } }),
  row('separate_features', 'found_with_notice', { values: { 'canvas.resolve_overlaps': true },
    canvasSize: { width: 900, height: 900 }, remaining: [{ field: 'crossing_pairs', count: 1 },
      { field: 'definition_overlaps', count: 2 }, { field: 'region_overlaps', count: 1 }, { field: 'region_cuts', count: 3 }] }),
  row('narrow_tracks', 'found_with_notice', { values: {}, trackOptions: { centerReservedRadius: 247.31 },
    canvasSize: { width: 900, height: 900 }, remaining: [{ field: 'definition_track_overlaps', count: 2 }] }),
  row('smaller_definition_font', 'not_computed', { reason: { kind: 'search_bound', limit: 30 } })
];

// A row's settings are one list in the shown language (itemListText), each number written as every number of the UI
// (numberText): "Outer Y Offset 1,500 px, Label Mode Out" in English, joined with "، " in Persian.
test('the dialog lists a row\'s settings as the shown language lists items, with grouped numbers', async () => {
  const settingsRow = () => row('outward_vertical', 'found', { values: { [Y_OFFSET]: 1500 }, canvasSize: { width: 12000, height: 900 },
    settings: [{ name: 'Outer Y Offset', unit: 'px', value: 1500 }, { name: 'Label Mode', unit: '', value: 'Out' }] });
  const { dialog } = dialogHarness();
  await dialog.openLabelFitDialog(normalizeReport(report([settingsRow()])), { drawing });
  assert.equal(dialog.labelFitDialog.rows[0].settingsText(), 'Outer Y Offset 1,500 px, Label Mode Out');
  await setUiLocale('fa', async () => ({ default: {} }));
  try {
    const { dialog: persian } = dialogHarness();
    await persian.openLabelFitDialog(normalizeReport(report([settingsRow()])), { drawing });
    assert.match(persian.labelFitDialog.rows[0].settingsText(), /1,500 px\u2069\u060C \u2068Label Mode Out/u);
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

// A language chosen in the header before the dialog opens can reach it while it is open: the header menu waits for
// its catalog (utils/i18n.js setUiLocale), and a Generate that finishes meanwhile opens the dialog. So the dialog words
// a row's settings, reason and note and a record's line when it shows them, from Python's data, never at its opening.
test('a language that arrives while the dialog is open words its rows and record lines', async () => {
  const japanese = {
    'Does not fit down to {size} {unit}': '{size} {unit} まで小さくしても収まりません',
    '{count} leader pair still crosses.': '引き出し線 {count} 組がまだ交差しています。',
    '{count} leader pairs still cross.': '引き出し線 {count} 組がまだ交差しています。',
    '{record}: {count} outer label at {size} {unit} ({counts})': '{record}：外側ラベル {count} 個（{size} {unit}、{counts}）',
    '{record}: {count} outer labels at {size} {unit} ({counts})': '{record}：外側ラベル {count} 個（{size} {unit}、{counts}）',
    '{count} label pair overlaps': 'ラベル {count} 組が重なっています',
    '{count} label pairs overlap': 'ラベル {count} 組が重なっています',
    '{count} leader pair crosses': '引き出し線 {count} 組が交差しています',
    '{count} leader pairs cross': '引き出し線 {count} 組が交差しています'
  };
  const { dialog } = dialogHarness({
    computeRow: async () => { throw new Error('worker stopped'); },
    errorSummary: () => `failed (${uiLocale.value})`
  });
  const rows = [
    row('outward_vertical', 'found', { values: { [Y_OFFSET]: 1500 }, canvasSize: { width: 1200, height: 900 },
      settings: [{ name: 'Outer Y Offset', unit: 'px', value: 1500 }, { name: 'Label Mode', unit: '', value: 'Out' }] }),
    row('smaller_font', 'not_found', { reason: { kind: 'font_limit', limit: 6 } }),
    row('separate_features', 'found_with_notice', { values: { 'canvas.resolve_overlaps': true },
      canvasSize: { width: 900, height: 900 }, remaining: [{ field: 'crossing_pairs', count: 3 }] }),
    row('radial', 'not_computed')
  ];
  const page = globalThis.document;
  globalThis.document = undefined;
  try {
    await dialog.openLabelFitDialog(normalizeReport(report(rows)), { rowToken: 'token', drawing });
    const texts = () => {
      const [settings, font, notice, failed] = dialog.labelFitDialog.rows;
      return [settings.settingsText(), font.reason?.(), notice.note?.(), failed.reason?.(),
        dialog.labelFitDialog.records[0].line()];
    };
    assert.deepEqual(texts(), ['Outer Y Offset 1,500 px, Label Mode Out', 'Does not fit down to 6 px',
      '3 leader pairs still cross.', 'failed (en)', '{record}: 80 outer labels at 18 px (3 label pairs overlap and 5 leader pairs cross)']);
    await setUiLocale('fa', async () => ({ default: {} }));
    assert.match(texts()[0], /1,500 px\u2069\u060C \u2068Label Mode Out/u);
    assert.equal(texts()[3], 'failed (fa)');
    await setUiLocale('ja', async () => ({ default: japanese }));
    assert.deepEqual(texts().slice(1), ['6 px まで小さくしても収まりません', '引き出し線 3 組がまだ交差しています。', 'failed (ja)',
      '{record}：外側ラベル 80 個（18 px、ラベル 3 組が重なっています、引き出し線 5 組が交差しています）']);
  } finally {
    await setUiLocale(SOURCE_LOCALE);
    globalThis.document = page;
  }
});

test('the dialog words each row reason and note from Python\'s kinds and counts (OV-3109)', async () => {
  const { dialog } = dialogHarness();
  await dialog.openLabelFitDialog(normalizeReport(report(reasonRows())), { drawing });
  assert.deepEqual(dialog.labelFitDialog.rows.map(({ reason, note }) => (reason ?? note)?.()), [
    'Does not fit up to X and Y offset 2',
    'Does not fit up to Y offset 2',
    'Does not fit up to X offset 2',
    'Does not fit down to 6 px',
    'Does not fit down to 0.1 px label spacing',
    'Does not fit at 13.5 px up to Y offset 2',
    'Labels still do not fit (0 label pairs overlap and 1 leader pair crosses)',
    'The labels cannot be placed with this setting',
    '1 leader pair still crosses. 2 labels still cover the definition text. The figure is drawn with 1 region '
      + 'label overlap and 3 region labels cut.',
    '2 definition lines still overlap a track.',
    'No value found within 30 seconds.'
  ]);
  const words = (reason) => {
    const parsed = normalizeLabelFitRow(row('radial', 'not_found', { reason }));
    return labelFitRowReasonText(/** @type {NonNullable<typeof parsed.reason>} */ (parsed.reason));
  };
  assert.equal(words({ kind: 'labels_do_not_fit', counts: [] }), 'Labels still do not fit');
  assert.equal(words({ kind: 'search_bound', limit: 1 }), 'No value found within 1 second.');
  assert.equal(words({ kind: 'outer_labels_only' }), 'Does not move inner, embedded, or radial labels');
  assert.equal(words({ kind: 'tracks_do_not_fit' }), 'The tracks do not fit with this setting');
  assert.equal(words({ kind: 'stale' }), 'Generate again to compute this choice.');
  assert.equal(labelFitRowNoteText([]), null);
  const invalid = (error) => error.code === 'RESULT_INVALID';
  for (const reason of ['Does not fit down to 6 px', { kind: 'font_limit' }, { kind: 'font_limit', limit: '6' },
    { kind: 'combination_limit', limit: 2 }, { kind: 'labels_do_not_fit' }, { kind: 'sideways' }, undefined]) {
    assert.throws(() => normalizeLabelFitRow(row('radial', 'not_found', { reason })), invalid, JSON.stringify(reason));
  }
});

test('the row reasons and notes follow the shown language and its plural forms (OV-3109)', async () => {
  const japanese = {
    'Does not fit down to {size} {unit}': '{size} {unit} まで小さくしても収まりません',
    '{count} leader pair still crosses.': '引き出し線 {count} 組がまだ交差しています。',
    '{count} leader pairs still cross.': '引き出し線 {count} 組がまだ交差しています。',
    '{count} region label overlap': '領域ラベルの重なり {count} 件',
    '{count} region label overlaps': '領域ラベルの重なり {count} 件',
    'The figure is drawn with {warnings}.': '図は{warnings}のまま描かれます。'
  };
  const french = {
    '{count} leader pair still crosses.': '{count} paire de lignes de rappel se croise encore.',
    '{count} leader pairs still cross.': '{count} paires de lignes de rappel se croisent encore.'
  };
  const page = globalThis.document;
  globalThis.document = undefined;
  const shown = async (locale, catalog, rows) => {
    await setUiLocale(locale, async () => ({ default: catalog }));
    const { dialog } = dialogHarness();
    await dialog.openLabelFitDialog(normalizeReport(report(rows)), { drawing });
    return dialog.labelFitDialog.rows.map(({ reason, note }) => (reason ?? note)?.());
  };
  const crossing = (count) => row('separate_features', 'found_with_notice', { values: { 'canvas.resolve_overlaps': true },
    canvasSize: { width: 900, height: 900 }, remaining: [{ field: 'crossing_pairs', count }] });
  try {
    assert.deepEqual(await shown('ja', japanese, [
      row('smaller_font', 'not_found', { reason: { kind: 'font_limit', limit: 6 } }),
      row('radial', 'found_with_notice', { values: { 'labels.circular.placement': 'radial' },
        canvasSize: { width: 900, height: 900 },
        remaining: [{ field: 'crossing_pairs', count: 3 }, { field: 'region_overlaps', count: 1 }] })
    ]), ['6 px まで小さくしても収まりません', '引き出し線 3 組がまだ交差しています。図は領域ラベルの重なり 1 件のまま描かれます。']);
    // French takes the singular for 0 and 1, the plural from 2.
    assert.deepEqual(await shown('fr', french, [crossing(0), crossing(1), crossing(2)]), [
      '0 paire de lignes de rappel se croise encore.', '1 paire de lignes de rappel se croise encore.',
      '2 paires de lignes de rappel se croisent encore.'
    ]);
  } finally {
    await setUiLocale(SOURCE_LOCALE);
    globalThis.document = page;
  }
});

test('the Web\'s English for each count and note equals the CLI\'s words in gbdraw/labels/fit.py (OV-3109)', async () => {
  const { readFile } = await import('node:fs/promises');
  const fit = await readFile(new URL('../../gbdraw/labels/fit.py', import.meta.url), 'utf8');
  /** @param {string} name */
  const pythonWords = (name) => {
    const block = fit.match(new RegExp(`^${name}: Mapping\\[.*\\] = \\{\\n([\\s\\S]*?)^\\}`, 'm'))?.[1] || '';
    return [...block.matchAll(/"([a-z_]+)": \(\s*"([^"]+)",\s*"([^"]+)",?\s*\)/g)]
      .map(([, field, one, other]) => ({ field, one, other }));
  };
  const counts = pythonWords('_FIT_COUNT_WORDS');
  assert.equal(counts.length, 10);
  for (const { field, one, other } of counts) {
    for (const [count, words] of [[1, one], [2, other]]) {
      const reason = normalizeLabelFitRow(row('radial', 'not_found',
        { reason: { kind: 'labels_do_not_fit', counts: [{ field, count }] } })).reason;
      assert.equal(labelFitRowReasonText(/** @type {NonNullable<typeof reason>} */ (reason)),
        `Labels still do not fit (${count} ${words})`, field);
    }
  }
  const notes = pythonWords('_NOTE_WORDS');
  assert.deepEqual(notes.map(({ field }) => field), ['crossing_pairs', 'definition_overlaps', 'definition_track_overlaps']);
  // The CLI joins the clauses with "and"; the Web writes each as a sentence.
  for (const { field, one, other } of notes) {
    assert.equal(labelFitRowNoteText([{ field, count: 1 }]), `1 ${one}.`, field);
    assert.equal(labelFitRowNoteText([{ field, count: 2 }]), `2 ${other}.`, field);
  }
});

// OV-3515: Python sends each record's counts by field name and the counts the notice bar names; the Web words the
// dialog's record lines and the notice sentences in the shown language, never with Python's words.
const wordedRecord = (labelKind, labelCount, fontSize, counts, extra = {}) => ({
  recordId: 'NC_1', recordIndex: 0, labelKind, labelCount, fontSize, overlapPairs: 0, crossingPairs: 0,
  definitionOverlaps: 0, regionOverlaps: 0, refused: false, capacityRatio: null, counts, ...extra
});
const wordedReport = () => ({
  ...report([], { drawn: true }), crossingPairs: 5,
  notice: [{ field: 'crossing_pairs', count: 5 }, { field: 'definition_track_overlaps', count: 1 }],
  records: [
    wordedRecord('circular_embedded', 3, 14, [{ field: 'overlap_pairs', count: 1 }, { field: 'crossing_pairs', count: 0 }]),
    wordedRecord('circular_definition', 1, 18, [{ field: 'definition_track_overlaps', count: 1 }]),
    wordedRecord('circular_inner', 2, 10.5, [{ field: 'overlap_pairs', count: 0 }, { field: 'crossing_pairs', count: 0 }],
      { refused: true })
  ]
});

test('the record lines and the notice sentences are worded from Python\'s counts in the shown language (OV-3515)', async () => {
  const { labelFitNoticeText } = await import('../../gbdraw/web/js/services/label-fit.js');
  const japanese = {
    '{record}: {count} embedded label at {size} {unit} ({counts})': '{record}：埋め込みラベル {count} 個（{size} {unit}、{counts}）',
    '{record}: {count} embedded labels at {size} {unit} ({counts})': '{record}：埋め込みラベル {count} 個（{size} {unit}、{counts}）',
    '{record}: {count} definition line at {size} {unit} ({counts})': '{record}：定義の行 {count} 行（{size} {unit}、{counts}）',
    '{record}: {count} definition lines at {size} {unit} ({counts})': '{record}：定義の行 {count} 行（{size} {unit}、{counts}）',
    '{record}: {count} radial inner label at {size} {unit} (it needs more room than the circular tracks leave)':
      '{record}：放射状の内側ラベル {count} 個（{size} {unit}）は円形トラックの残す余白に収まりません',
    '{record}: {count} radial inner labels at {size} {unit} (they need more room than the circular tracks leave)':
      '{record}：放射状の内側ラベル {count} 個（{size} {unit}）は円形トラックの残す余白に収まりません',
    '{count} label pair overlaps': 'ラベル {count} 組が重なっています',
    '{count} label pairs overlap': 'ラベル {count} 組が重なっています',
    '{count} leader pair crosses': '引き出し線 {count} 組が交差しています',
    '{count} leader pairs cross': '引き出し線 {count} 組が交差しています',
    '{count} line overlaps a track': '{count} 行がトラックに重なっています',
    '{count} lines overlap a track': '{count} 行がトラックに重なっています',
    'Leader lines cross ({count} pair).': '引き出し線が交差しています（{count} 組）。',
    'Leader lines cross ({count} pairs).': '引き出し線が交差しています（{count} 組）。',
    'The definition text overlaps a track ({count} line).': '定義のテキストがトラックに重なっています（{count} 行）。',
    'The definition text overlaps a track ({count} lines).': '定義のテキストがトラックに重なっています（{count} 行）。'
  };
  const shown = async () => {
    const parsed = normalizeReport(wordedReport());
    const { dialog } = dialogHarness();
    await dialog.openLabelFitDialog(parsed, { drawing });
    return { lines: dialog.labelFitDialog.records.map(({ line }) => line()), notice: labelFitNoticeText(parsed.notice) };
  };
  assert.deepEqual(await shown(), {
    lines: [
      '{record}: 3 embedded labels at 14 px (1 label pair overlaps and 0 leader pairs cross)',
      '{record}: 1 definition line at 18 px (1 line overlaps a track)',
      '{record}: 2 radial inner labels at 10.5 px (they need more room than the circular tracks leave)'
    ],
    notice: ['Leader lines cross (5 pairs).', 'The definition text overlaps a track (1 line).']
  });
  const page = globalThis.document;
  globalThis.document = undefined;
  try {
    await setUiLocale('ja', async () => ({ default: japanese }));
    assert.deepEqual(await shown(), {
      lines: [
        '{record}：埋め込みラベル 3 個（14 px、ラベル 1 組が重なっています、引き出し線 0 組が交差しています）',
        '{record}：定義の行 1 行（18 px、1 行がトラックに重なっています）',
        '{record}：放射状の内側ラベル 2 個（10.5 px）は円形トラックの残す余白に収まりません'
      ],
      notice: ['引き出し線が交差しています（5 組）。', '定義のテキストがトラックに重なっています（1 行）。']
    });
  } finally {
    await setUiLocale(SOURCE_LOCALE);
    globalThis.document = page;
  }
});

test('each record line names its label kind as the CLI does, and a record of another shape is RESULT_INVALID (OV-3515)', async () => {
  const { readFile } = await import('node:fs/promises');
  const { labelFitRecordText } = await import('../../gbdraw/web/js/services/label-fit.js');
  const fit = await readFile(new URL('../../gbdraw/labels/fit.py', import.meta.url), 'utf8');
  const block = fit.match(/^_KIND_WORDS: Mapping\[LabelKind, str\] = \{\n([\s\S]*?)^\}/m)?.[1] || '';
  const kindWords = [...block.matchAll(/"([a-z_]+)": "([^"]+)"/g)].map(([, kind, words]) => ({ kind, words }));
  assert.equal(kindWords.length, 7);
  const counts = [{ field: 'overlap_pairs', count: 1 }];
  for (const { kind, words } of kindWords) {
    const noun = kind === 'circular_definition' ? 'line' : 'label';
    const [parsed] = normalizeReport({ ...wordedReport(), records: [wordedRecord(kind, 2, 8, counts)] }).records;
    assert.equal(labelFitRecordText(parsed), `{record}: 2 ${words} ${noun}s at 8 px (1 label pair overlaps)`, kind);
    assert.equal(labelFitRecordText({ ...parsed, labelCount: 1 }), `{record}: 1 ${words} ${noun} at 8 px (1 label pair overlaps)`, kind);
  }
  const invalid = (error) => error.code === 'RESULT_INVALID';
  for (const record of [wordedRecord('circular_side', 1, 8, counts), wordedRecord('circular_outer', 1, 8, '1 label pair overlaps'),
    wordedRecord('circular_outer', 1, 8, [{ field: 'overlaps', count: 1 }]),
    // Python refuses only the radial labels a label row moves.
    wordedRecord('circular_definition', 1, 8, counts, { refused: true }), wordedRecord('linear', 1, 8, counts, { refused: true })]) {
    assert.throws(() => normalizeReport({ ...wordedReport(), records: [record] }), invalid, JSON.stringify(record));
  }
});

const definitionRecord = (recordId, recordIndex) => ({
  recordId, recordIndex, labelKind: 'circular_definition', labelCount: 1, fontSize: 18,
  overlapPairs: 0, crossingPairs: 0, definitionOverlaps: 0, regionOverlaps: 0, refused: false, capacityRatio: null,
  counts: [{ field: 'definition_track_overlaps', count: 1 }]
});

test('Edit Species / Strain closes the dialog, applies nothing, and shows that record\'s field by its index (E-b)', async () => {
  const { dialog, steps, writes, generates, shown } = dialogHarness();
  const drawn = report([foundRow('smaller_definition_font', 16.5)], { drawn: true });
  // Two records of a Multi-Record Canvas may share a record ID: each has its own button, by its drawn index.
  drawn.records = [...drawn.records, definitionRecord('NC_2', 1), definitionRecord('NC_2', 2)];
  await dialog.openLabelFitDialog(normalizeReport(drawn), { mode: 'circular' });
  // One button per record whose definition is over a track (not the outer-label record).
  assert.deepEqual(dialog.labelFitDialog.definitionRecords, [{ recordIndex: 1, recordId: 'NC_2' }, { recordIndex: 2, recordId: 'NC_2' }]);
  assert.equal(await dialog.editLabelFitRecordText(2), true);
  assert.deepEqual(shown, [2]);
  assert.equal(dialog.labelFitDialog.show, false);
  assert.deepEqual([steps, writes, generates], [[], [], []]);
  // A report without a definition record offers no such button.
  await dialog.openLabelFitDialog(normalizeReport(report([foundRow('smaller_font', 1.2)])), { mode: 'circular' });
  assert.deepEqual(dialog.labelFitDialog.definitionRecords, []);
  // Nor does a Generate that drew nothing: no drawn definition to edit (the preview may show an older figure).
  const failed = report([foundRow('smaller_font', 1.2)]);
  failed.records = [...failed.records, definitionRecord('NC_2', 1)];
  await dialog.openLabelFitDialog(normalizeReport(failed), { mode: 'circular' });
  assert.deepEqual(dialog.labelFitDialog.definitionRecords, []);
});

test('the dialog shows each report record\'s display fields in order, and one definition button per drawn index', async () => {
  const { dialog } = dialogHarness();
  const drawn = report([foundRow('smaller_definition_font', 16.5)], { drawn: true });
  // A record not placed for lack of room carries its capacity; the definition records share drawn index 1.
  drawn.records = [{ ...drawn.records[0], capacityRatio: 2.5 }, definitionRecord('NC_2', 1), definitionRecord('NC_3', 1)];
  const parsed = normalizeReport(drawn);
  assert.notEqual(parsed.records[0].capacity, null);
  await dialog.openLabelFitDialog(parsed, { mode: 'circular' });
  assert.deepEqual(dialog.labelFitDialog.records.map((record) => ({ ...record, line: record.line() })), [
    { recordId: 'NC_1', recordIndex: 0, labelKind: 'circular_outer',
      line: '{record}: 80 outer labels at 18 px need about 2.5 times the room around the map' },
    { recordId: 'NC_2', recordIndex: 1, labelKind: 'circular_definition',
      line: '{record}: 1 definition line at 18 px (1 line overlaps a track)' },
    { recordId: 'NC_3', recordIndex: 1, labelKind: 'circular_definition',
      line: '{record}: 1 definition line at 18 px (1 line overlaps a track)' }
  ]);
  // The first record drawn at an index keeps its button.
  assert.deepEqual(dialog.labelFitDialog.definitionRecords, [{ recordIndex: 1, recordId: 'NC_2' }]);
});

test('a report record\'s index is a drawn record index or null, never missing', () => {
  for (const recordIndex of [undefined, -1, 1.5, '0']) {
    const value = report([], { drawn: true });
    value.records = [{ ...value.records[0], recordIndex }];
    assert.throws(() => normalizeReport(value), (error) => error.code === 'RESULT_INVALID', String(recordIndex));
  }
  const linear = report([], { drawn: true });
  linear.records = [{ ...linear.records[0], recordIndex: null }];
  assert.equal(normalizeReport(linear).records[0].recordIndex, null);
});

test('over a drawn figure the dialog\'s Cancel reads Keep as drawn (K-a), and Edit Species / Strain is a button per record', async () => {
  const { readFile } = await import('node:fs/promises');
  const html = await readFile(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  const start = html.indexOf('<choice-dialog v-if="labelFitDialog.show"');
  const markup = html.slice(start, html.indexOf('</choice-dialog>', start));
  assert.match(markup, /data-label-fit-keep @click="resolveLabelFitChoice\('cancel'\)"[^>]*>\{\{ labelFitDialog\.capacity \? t\('Close'\) : labelFitDialog\.drawn \? t\('Keep as drawn'\) : t\('Cancel'\) \}\}<\/button>/);
  assert.match(markup, /v-for="record in labelFitDialog\.definitionRecords" :key="record\.recordIndex"[^>]*:data-label-fit-edit-record="record\.recordIndex" @click="editLabelFitRecordText\(record\.recordIndex\)"/);
  const setup = await readFile(new URL('../../gbdraw/web/js/app/app-setup.js', import.meta.url), 'utf8');
  assert.match(setup, /showRecordText: \(recordIndex\) => previewItemPopup\.showRecordTextSettings\(recordIndex\)/);
});

test('while Apply writes, the dialog is busy and Escape (its Cancel) does nothing (PD-OI-088)', async () => {
  const { readFile } = await import('node:fs/promises');
  const escapes = [];
  let harness;
  harness = dialogHarness({ onWrite: () => {
    escapes.push(harness.dialog.resolveLabelFitChoice('cancel'));
    escapes.push(harness.dialog.labelFitDialog.show);
  } });
  const { dialog, steps, writes, generates } = harness;
  await dialog.openLabelFitDialog(normalizeReport(report([foundRow('smaller_font', 1.2)])), { drawing });
  await dialog.resolveLabelFitChoice('apply');
  assert.equal(escapes.length, 2);
  assert.equal(await escapes[0], undefined);
  assert.equal(escapes[1], true, 'the Escape during Apply left the dialog open');
  // One step, the row's settings, one Generate: the Escape during Apply wrote and closed nothing.
  assert.deepEqual(steps, ['Fit labels']);
  assert.equal(writes.length, 1);
  assert.equal(generates.length, 1);
  // The dialog is the shared choice dialog bound to the choice in progress: aria-busy,
  // its controls disabled, and Escape emits the Cancel that waits.
  const html = await readFile(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  const open = html.match(/<choice-dialog v-if="labelFitDialog\.show"[^>]*>/s)?.[0] || '';
  assert.match(open, /:busy="dialogChoicePending \|\| labelFitDialog\.finishing"/);
  assert.match(open, /@cancel="resolveLabelFitChoice\('cancel'\)"/);
  const template = html.slice(html.indexOf('id="choice-dialog-template"'), html.indexOf('</script>', html.indexOf('id="choice-dialog-template"')));
  assert.match(template, /@keydown\.esc\.prevent\.stop="\$emit\('cancel'\)"/);
  assert.match(template, /:aria-busy="busy \? 'true' : null"/);
  assert.match(template, /<fieldset :disabled="busy"/);
  const setup = await readFile(new URL('../../gbdraw/web/js/app/app-setup.js', import.meta.url), 'utf8');
  assert.match(setup, /const dialogChoicePending = dialogChoice\.pending;/);
  assert.match(setup, /choicePending: \(\) => dialogChoice\.pending\.value,/);
});

test('only a Generate that drew nothing or the notice bar opens the dialog; a rerender failure does not', async () => {
  const { readFile, readdir } = await import('node:fs/promises');
  const root = new URL('../../gbdraw/web/js/', import.meta.url);
  const files = (await readdir(root, { recursive: true })).filter((name) => name.endsWith('.js'));
  const calls = [];
  for (const name of files) {
    const text = await readFile(new URL(name, root), 'utf8');
    for (const match of text.matchAll(/openLabelFitDialog\(/g)) calls.push(`${name}:${text.slice(0, match.index).split('\n').length}`);
  }
  assert.equal(calls.length, 2, calls.join(', '));
  const setup = await readFile(new URL('app/app-setup.js', root), 'utf8');
  // Generate's own outcome (afterGenerate), and the notice bar's "Choose a fix".
  assert.match(setup, /if \(result\?\.status === 'error' && result\.labelFit\) \{\n\s*void openLabelFitDialog\(result\.labelFit\.report/);
  assert.match(setup, /const openLabelFitNotice = \(\) => \{[^}]*return openLabelFitDialog\(entry\.report/s);
  // A label reflow (the rerender of an edit) that fails reports a live-edit failure, not a label fit.
  const run = await readFile(new URL('app/run-analysis.js', root), 'utf8');
  const reflowStart = run.indexOf('const runLabelReflowCandidate = async');
  const reflow = run.slice(reflowStart, run.indexOf('\n  };\n', reflowStart));
  // Both failures of a rerender report it: the engine's error and a live
  // setting value Generate would refuse (its projection).
  const reported = /\{\n\s*(?:logPostGbdrawTimings\(timingEntries\);\n\s*)?const error = formatError\([^;]*\);\n\s*labelReflowLastError\.value = liveEditFailure\(error\);\n\s*return \{ status: 'error', error \};/;
  assert.match(reflow, new RegExp(`if \\(execution\\.status === 'engine-error'\\) ${reported.source}`));
  assert.match(reflow, new RegExp(`projectLiveSettingWrites\\([^;]*;\\n\\s*\\} catch \\(e\\) ${reported.source}`));
  assert.doesNotMatch(reflow, /labelFit:/);
});

test('Apply writes the chosen row as one History step, closes, and Generates; Cancel writes nothing', async () => {
  const rows = [row('outward_vertical', 'not_found', { reason: SPACING_LIMIT }), foundRow('smaller_font', 1.2)];
  const { dialog, steps, writes, generates } = dialogHarness();
  await dialog.openLabelFitDialog(normalizeReport(report(rows)), { drawing });
  assert.equal(dialog.labelFitDialog.show, true);
  assert.equal(dialog.labelFitDialog.selectedKind, 'smaller_font');
  await dialog.resolveLabelFitChoice('apply');
  assert.deepEqual(steps, ['Fit labels']);
  assert.deepEqual(writes, [{ values: { [Y_OFFSET]: 1.2 }, trackOptions: {}, drawing }]);
  assert.equal(generates.length, 1);
  assert.equal(dialog.labelFitDialog.show, false);

  await dialog.openLabelFitDialog(normalizeReport(report(rows)), { drawing });
  await dialog.resolveLabelFitChoice('cancel');
  assert.equal(steps.length, 1);
  assert.equal(writes.length, 1);
  assert.equal(generates.length, 1);
  assert.equal(dialog.labelFitDialog.show, false);
});

// D-44 (S-2): Apply and Generate waits for the Similarity alignment work in flight, as Generate does: while it runs,
// Apply writes nothing, keeps the dialog open and returns the work's reason; once it ends, Apply goes on.
test('Apply changes nothing and returns the reason while alignment work runs', async () => {
  const rows = [foundRow('smaller_font', 1.2)];
  let work = { status: 'busy', reason: 'Applying the alignment plan.' };
  const { dialog, steps, writes, generates } = dialogHarness({ alignmentWork: () => work });
  await dialog.openLabelFitDialog(normalizeReport(report(rows)), { drawing });
  assert.deepEqual(await dialog.resolveLabelFitChoice('apply'), work);
  assert.deepEqual({ steps, writes: writes.length, generates: generates.length, show: dialog.labelFitDialog.show },
    { steps: [], writes: 0, generates: 0, show: true });
  work = null;
  await dialog.resolveLabelFitChoice('apply');
  assert.deepEqual({ steps, writes: writes.length, generates: generates.length, show: dialog.labelFitDialog.show },
    { steps: ['Fit labels'], writes: 1, generates: 1, show: false });
});

test('a row that leaves crossing leaders is offered after the rows that fit, and Apply writes it', async () => {
  const { dialog, steps, writes, generates } = dialogHarness();
  await dialog.openLabelFitDialog(normalizeReport(report([row('radial', 'not_found', { reason: SPACING_LIMIT }), noticeRow()])),
    { drawing });
  const rows = dialog.labelFitDialog.rows;
  assert.deepEqual(rows.map((item) => [item.kind, item.offered]), [['radial', false], ['separate_features', true]]);
  assert.equal(rows[1].note?.(), '14 leader pairs still cross.');
  // The only offered row is preselected.
  assert.equal(dialog.labelFitDialog.selectedKind, 'separate_features');
  await dialog.resolveLabelFitChoice('apply');
  assert.deepEqual(steps, ['Fit labels']);
  assert.deepEqual(writes, [{ values: { 'canvas.resolve_overlaps': true }, trackOptions: {}, drawing }]);
  assert.equal(generates.length, 1);

  // A row that fits comes first in Python's order and is preselected.
  await dialog.openLabelFitDialog(normalizeReport(report([foundRow('smaller_font', 1.2), noticeRow()])),
    { drawing });
  assert.equal(dialog.labelFitDialog.selectedKind, 'smaller_font');
});

test('rows Generate did not search are computed one after another when the dialog opens', async () => {
  const asked = [];
  const computeRow = async (token, kind) => {
    asked.push([token, kind]);
    if (kind === 'tighter_rows') throw new Error('worker');
    return { row: kind === 'outward_vertical' ? foundRow(kind, 1.3) : row(kind, 'not_found', { reason: SPACING_LIMIT }) };
  };
  const rows = [row('outward_vertical', 'not_computed'), row('tighter_rows', 'not_computed'),
    row('combination', 'not_computed')];
  const { dialog } = dialogHarness({ computeRow });
  await dialog.openLabelFitDialog(normalizeReport(report(rows, { drawn: true })),
    { rowToken: 'circular:1:0', drawing });
  assert.deepEqual(asked, [['circular:1:0', 'outward_vertical'], ['circular:1:0', 'tighter_rows'],
    ['circular:1:0', 'combination']]);
  assert.deepEqual(dialog.labelFitDialog.rows.map((item) => item.status), ['found', 'failed', 'not_found']);
  assert.equal(dialog.labelFitDialog.rows[1].reason?.(), 'The row could not be computed.');
  assert.equal(dialog.labelFitDialog.selectedKind, 'outward_vertical');
});

// OV-3105 (D-108): the dialog computes rows in the report's order, so a row that fits may arrive after a row that
// draws with the notice. The first row that fits is selected until the user chooses a row; a choice stays for
// that opening of the dialog.
test('a row that fits is selected over a row with the notice, until the user chooses a row', async () => {
  const regionNote = 'The figure is drawn with 1 region label overlap.';
  const notice = (kind) => row(kind, 'found_with_notice', { values: { [Y_OFFSET]: 1.025 },
    remaining: [{ field: 'region_overlaps', count: 1 }],
    canvasSize: { width: 1693, height: 939 } });
  const arrived = { outward_both: notice('outward_both'), outward_vertical: notice('outward_vertical'),
    smaller_font: foundRow('smaller_font', 14) };
  /** @type {Map<string, () => void>} */
  const releases = new Map();
  const computeRow = (token, kind) => new Promise((resolve) => {
    releases.set(kind, () => resolve({ row: arrived[kind] }));
  });
  const pending = () => [row('outward_both', 'not_computed'), row('outward_vertical', 'not_computed'),
    row('smaller_font', 'not_computed')];
  const settle = async () => { for (let turn = 0; turn < 5; turn += 1) await Promise.resolve(); };

  // Rows arrive in the report's order: the notice row is selected first, then the row that fits replaces it.
  const auto = dialogHarness({ computeRow });
  const opened = auto.dialog.openLabelFitDialog(normalizeReport(report(pending(), { drawn: true })),
    { rowToken: 'circular:1:0', drawing });
  releases.get('outward_both')();
  await settle();
  assert.equal(auto.dialog.labelFitDialog.selectedKind, 'outward_both');
  releases.get('outward_vertical')();
  await settle();
  assert.equal(auto.dialog.labelFitDialog.selectedKind, 'outward_both');
  releases.get('smaller_font')();
  await opened;
  assert.equal(auto.dialog.labelFitDialog.selectedKind, 'smaller_font');
  assert.equal(auto.dialog.labelFitDialog.rows[0].note?.(), regionNote);

  // A row the user chose stays chosen when a row that fits arrives.
  releases.clear();
  const chosen = dialogHarness({ computeRow });
  const reopened = chosen.dialog.openLabelFitDialog(normalizeReport(report(pending(), { drawn: true })),
    { rowToken: 'circular:1:0', drawing });
  releases.get('outward_both')();
  await settle();
  releases.get('outward_vertical')();
  await settle();
  chosen.dialog.chooseLabelFitRow('outward_vertical');
  releases.get('smaller_font')();
  await reopened;
  assert.equal(chosen.dialog.labelFitDialog.selectedKind, 'outward_vertical');
  await chosen.dialog.resolveLabelFitChoice('apply');
  assert.deepEqual(chosen.writes.map(({ values }) => values), [{ [Y_OFFSET]: 1.025 }]);

  // The choice holds for that opening only: opened again, the row that fits takes the selection when it arrives.
  releases.clear();
  const again = chosen.dialog.openLabelFitDialog(normalizeReport(report(pending(), { drawn: true })),
    { rowToken: 'circular:1:0', drawing });
  releases.get('outward_both')();
  await settle();
  releases.get('outward_vertical')();
  await settle();
  releases.get('smaller_font')();
  await again;
  assert.equal(chosen.dialog.labelFitDialog.selectedKind, 'smaller_font');

  // Apply while the row that fits is computed applies the row shown selected when Apply was pressed.
  releases.clear();
  const applied = dialogHarness({ computeRow });
  void applied.dialog.openLabelFitDialog(normalizeReport(report(pending(), { drawn: true })),
    { rowToken: 'circular:1:0', drawing });
  releases.get('outward_both')();
  await settle();
  releases.get('outward_vertical')();
  await settle();
  const applying = applied.dialog.resolveLabelFitChoice('apply');
  releases.get('smaller_font')();
  await applying;
  assert.deepEqual(applied.writes.map(({ values }) => values), [{ [Y_OFFSET]: 1.025 }]);
  assert.equal(applied.generates.length, 1);

  // The radio buttons choose through the dialog, so it knows the user's choice: on a click, which a radio already
  // selected also fires (it fires no change event; the Playwright crossing-leaders case clicks it).
  const { readFile } = await import('node:fs/promises');
  const html = await readFile(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  assert.match(html, /@click="chooseLabelFitRow\(row\.kind\)"/);
  assert.doesNotMatch(html, /@change="chooseLabelFitRow/);
  assert.doesNotMatch(html, /labelFitDialog\.selectedKind = /);
});

// CAPACITY-STOP (PD-OI-097): labels that need much more room than the map has
// were not placed, so there are no rows. Python names the ways to make room; the
// Web words each with its own controls, and the dialog offers only Close.
const CAPACITY_REMEDIES = ['filter', 'label_text', 'font', 'figure_size', 'linear'];
const capacityReport = (remedies = CAPACITY_REMEDIES, capacityRatio = 2.5) => {
  const value = report([]);
  return { ...value, overlapPairs: 0, crossingPairs: 0, remedies,
    records: [{ ...value.records[0], recordId: 'AP027078.1', labelCount: 562, fontSize: 8, overlapPairs: 0,
      crossingPairs: 0, capacityRatio, counts: [{ field: 'overlap_pairs', count: 0 }, { field: 'crossing_pairs', count: 0 }] }] };
};

test('a capacity stop carries each record\'s ratio and Python\'s remedies; an unknown remedy is RESULT_INVALID', () => {
  const parsed = normalizeReport(capacityReport());
  assert.deepEqual(parsed.records[0].capacity,
    { labelKind: 'circular_outer', labelCount: 562, fontSize: 8, capacityRatio: 2.5 });
  assert.ok(Object.isFrozen(parsed.records[0].capacity));
  assert.equal('capacityRatio' in parsed.records[0], false);
  assert.deepEqual(parsed.remedies, CAPACITY_REMEDIES);
  assert.ok(Object.isFrozen(parsed.remedies));
  assert.deepEqual(parsed.rows, []);
  assert.equal(normalizeReport(report([])).records[0].capacity, null);
  assert.deepEqual(normalizeReport(report([])).remedies, []);
  const invalid = (error) => error.code === 'RESULT_INVALID';
  for (const remedies of [['shrink'], ['Filter'], 'filter', [3], undefined, null]) {
    assert.throws(() => normalizeReport({ ...capacityReport(), remedies }), invalid, JSON.stringify(remedies));
  }
  for (const ratio of [undefined, '2.5', -1, 0, true]) {
    const value = capacityReport();
    value.records = [{ ...value.records[0], capacityRatio: ratio }];
    assert.throws(() => normalizeReport(value), invalid, String(ratio));
  }
  // Only the kinds whose room Python reads carry a ratio (the Web words them, OV-2179).
  assert.equal(normalizeReport({ ...capacityReport(), records: [{ ...capacityReport().records[0], labelKind: 'circular_inner' }] })
    .records[0].capacity.labelKind, 'circular_inner');
  for (const labelKind of ['circular_embedded', 'linear', 'outer']) {
    const value = capacityReport();
    value.records = [{ ...value.records[0], labelKind }];
    assert.throws(() => normalizeReport(value), invalid, labelKind);
  }
});

// OV-2179: the room labels need is worded by the Web from Python's values, in the UI language; the record line of
// the dialog and the overlay's notice are whole sentences per side and count.
test('the room labels need reads in the UI language, from Python\'s values', async () => {
  const outer = { labelKind: 'circular_outer', labelCount: 562, fontSize: 8, capacityRatio: 2.5 };
  // `{record}` is the dialog's slot for the record ID in bold.
  assert.equal(labelCapacityText(outer), '{record}: 562 outer labels at 8 px need about 2.5 times the room around the map');
  assert.equal(labelCapacityText({ ...outer, labelKind: 'circular_inner', labelCount: 1, fontSize: 7.5 }),
    '{record}: 1 inner label at 7.5 px needs about 2.5 times the room around the map');
  const notice = normalizeLabelCapacityNotice(JSON.stringify({ recordId: 'AP027078.1', ...outer, fontSize: 6,
    capacityRatio: 1.8 }));
  assert.ok(Object.isFrozen(notice));
  assert.equal(labelCapacityNoticeText(/** @type {NonNullable<typeof notice>} */ (notice)), 'AP027078.1: 562 outer labels'
    + ' at 6 px need about 1.8 times the room around the map, so they may not fit. Placing them can take minutes.');
  const { default: ja } = await import('../../gbdraw/web/js/utils/i18n-catalogs/ja.js');
  // This file's stand-in document has no element to take the page language.
  const page = globalThis.document;
  globalThis.document = undefined;
  try {
    await setUiLocale('ja', async () => ({ default: ja }));
    for (const text of [labelCapacityText(outer), labelCapacityNoticeText(/** @type {NonNullable<typeof notice>} */ (notice))]) {
      assert.match(text, /562/);
      assert.match(text, /^(\{record\}|AP027078\.1)：/, 'Japanese puts a full-width colon after the record');
      assert.doesNotMatch(text, /room around the map|outer labels|may not fit/, text);
    }
  } finally {
    await setUiLocale(SOURCE_LOCALE);
    globalThis.document = page;
  }
  // Text of another shape is no notice: Python's sentence, a missing value, another label kind.
  for (const value of ['AP027078.1: 562 outer labels', JSON.stringify({ ...outer, recordId: 7 }), JSON.stringify(outer),
    JSON.stringify({ recordId: 'r', ...outer, labelKind: 'circular_embedded' }),
    JSON.stringify({ recordId: 'r', ...outer, capacityRatio: 0 }), undefined, 3]) {
    assert.equal(normalizeLabelCapacityNotice(value), null, String(value));
  }
});

test('the Web words exactly the remedies Python can name, in Python\'s order', async () => {
  const { readFile } = await import('node:fs/promises');
  const { LABEL_CAPACITY_REMEDY_WORDS } = await import('../../gbdraw/web/js/services/label-fit.js');
  const fit = await readFile(new URL('../../gbdraw/labels/fit.py', import.meta.url), 'utf8');
  const literal = fit.match(/^LabelCapacityRemedy: TypeAlias = Literal\[([^\]]+)\]$/m)?.[1] || '';
  const ids = [...literal.matchAll(/"([a-z_]+)"/g)].map(([, id]) => id);
  assert.deepEqual(ids, CAPACITY_REMEDIES);
  assert.deepEqual(Object.keys(LABEL_CAPACITY_REMEDY_WORDS), ids);
  assert.ok(Object.isFrozen(LABEL_CAPACITY_REMEDY_WORDS));
});

test('the Web words exactly the label kinds whose room Python reads, in Python\'s order', async () => {
  const { readFile } = await import('node:fs/promises');
  const { LABEL_CAPACITY_KINDS } = await import('../../gbdraw/web/js/services/label-fit.js');
  const fit = await readFile(new URL('../../gbdraw/labels/fit.py', import.meta.url), 'utf8');
  const literal = fit.match(/^HorizontalLabelKind: TypeAlias = Literal\[([^\]]+)\]$/m)?.[1] || '';
  const kinds = [...literal.matchAll(/"([a-z_]+)"/g)].map(([, kind]) => kind);
  assert.deepEqual(kinds, ['circular_outer', 'circular_inner']);
  assert.deepEqual(LABEL_CAPACITY_KINDS, kinds);
  assert.ok(Object.isFrozen(LABEL_CAPACITY_KINDS));
});

test('the Web words exactly the label kinds Python can refuse, in Python\'s order', async () => {
  const { readFile } = await import('node:fs/promises');
  const { LABEL_FIT_REFUSED_LABEL_KINDS } = await import('../../gbdraw/web/js/contracts/schema.generated.js');
  const { labelFitRecordText } = await import('../../gbdraw/web/js/services/label-fit.js');
  const fit = await readFile(new URL('../../gbdraw/labels/fit.py', import.meta.url), 'utf8');
  const literal = fit.match(/^RefusedLabelKind: TypeAlias = Literal\[([^\]]+)\]$/m)?.[1] || '';
  const kinds = [...literal.matchAll(/"([a-z_]+)"/g)].map(([, kind]) => kind);
  assert.deepEqual(kinds, ['circular_outer', 'circular_inner', 'circular_embedded']);
  assert.deepEqual([...LABEL_FIT_REFUSED_LABEL_KINDS], kinds);
  for (const labelKind of kinds) {
    const line = labelFitRecordText({ labelKind, labelCount: 1, fontSize: 8, refused: true, capacity: null, counts: [] });
    assert.match(line, /needs more room than the circular tracks leave/, labelKind);
  }
});

test('the dialog over a capacity stop lists the remedies in Python\'s order, no rows, and only Close', async () => {
  const { readFile } = await import('node:fs/promises');
  const { dialog, steps, writes, generates } = dialogHarness();
  await dialog.openLabelFitDialog(normalizeReport(capacityReport(['filter', 'label_text', 'linear'])), { mode: 'circular' });
  const state = dialog.labelFitDialog;
  assert.equal(state.show, true);
  assert.equal(state.capacity, true);
  assert.deepEqual(state.remedies.map(({ text, params }) => [text, params]), [
    ['Label fewer features: Blacklist or Whitelist under LABEL FILTERING.', {}],
    ['Shorten the label text: a priority rule, for example gene before product.', {}],
    ['Draw a Linear map.', {}]
  ]);
  assert.deepEqual(state.rows, []);
  assert.deepEqual(state.records.map((record) => [record.recordId, record.line()]),
    [['AP027078.1', '{record}: 562 outer labels at 8 px need about 2.5 times the room around the map']]);
  assert.equal(state.selectedKind, '');
  await dialog.resolveLabelFitChoice('cancel');
  assert.equal(state.show, false);
  assert.deepEqual([steps, writes, generates], [[], [], []]);
  // A report with rows has no remedies.
  await dialog.openLabelFitDialog(normalizeReport(report([foundRow('smaller_font', 1.2)])), { mode: 'circular' });
  assert.equal(state.capacity, false);
  assert.deepEqual(state.remedies, []);
  assert.deepEqual(state.records.map((record) => record.line()),
    ['{record}: 80 outer labels at 18 px (3 label pairs overlap and 5 leader pairs cross)']);

  const html = await readFile(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  const start = html.indexOf('<choice-dialog v-if="labelFitDialog.show"');
  const markup = html.slice(start, html.indexOf('</choice-dialog>', start));
  assert.match(markup, /\{\{ labelFitDialog\.capacity\s+\? t\('Nothing was drawn\. These labels need much more room than the map has, so placing them was not tried\.'\)/);
  assert.match(markup, /<div v-if="labelFitDialog\.remedies\.length"[^>]*data-label-fit-remedies>\s*<p[^>]*>\{\{ t\('To make room:'\) \}\}<\/p>\s*<ul[^>]*>\s*<li v-for="remedy in labelFitDialog\.remedies" :key="remedy\.text">\{\{ tm\(remedy\.text, remedy\.params\) \}\}<\/li>/);
  // No rows section and no Apply over a capacity stop; the one button reads Close.
  assert.match(markup, /<fieldset v-if="labelFitDialog\.rows\.length"/);
  assert.match(markup, /<p v-else-if="!labelFitDialog\.capacity"[^>]*>\{\{ t\('No setting in this dialog makes these labels fit\.'\) \}\}<\/p>/);
  assert.match(markup, /<button v-if="!labelFitDialog\.capacity" [^>]*@click="resolveLabelFitChoice\('apply'\)"/);
  assert.match(markup, />\{\{ labelFitDialog\.capacity \? t\('Close'\) : labelFitDialog\.drawn \? t\('Keep as drawn'\) : t\('Cancel'\) \}\}<\/button>/);
  // Every record line reads in the Web's words (OV-2179, OV-3515), the record ID in bold at its slot; an item is keyed
  // by the record's identity and label kind, not by its words.
  assert.match(markup, /<li v-for="\(record, position\) in labelFitDialog\.records" :key="`\$\{position\}:\$\{record\.recordIndex\}:\$\{record\.recordId\}:\$\{record\.labelKind\}`">\s*<i18n-text :text="record\.line\(\)"><template #record><span[^>]*>\{\{ record\.recordId \}\}<\/span><\/template><\/i18n-text>\s*<\/li>/);
});

// At a requested size the figure_size remedy names Python's estimate and the control (issue #1427, D-14).
test('the dialog over a sized capacity stop names the larger figure Python estimates', async () => {
  const { dialog } = dialogHarness();
  await dialog.openLabelFitDialog(normalizeReport({ ...capacityReport(['filter', 'figure_size', 'linear']),
    largerFigure: { width: '240.3 mm', height: null } }), { mode: 'circular' });
  assert.deepEqual(dialog.labelFitDialog.remedies[1], {
    text: 'Make the figure larger: Figure width about {width} (Figure size in Layout).', params: { width: '240.3 mm' }
  });
  await dialog.openLabelFitDialog(normalizeReport(capacityReport(['filter', 'figure_size', 'linear'])), { mode: 'circular' });
  assert.deepEqual(dialog.labelFitDialog.remedies[1], { text: 'Make the figure larger (Figure size in Layout).', params: {} });
});

test('when every row does not fit, the dialog also lists Python\'s ways to make room (NO-ROW-WAYS, OV-2180)', async () => {
  const notFound = (kind) => row(kind, 'not_found', { reason: { kind: 'font_limit', limit: 6 } });
  const ways = ['filter', 'label_text', 'linear'];
  const words = [
    'Label fewer features: Blacklist or Whitelist under LABEL FILTERING.',
    'Shorten the label text: a priority rule, for example gene before product.',
    'Draw a Linear map.'
  ];
  const { dialog, steps, writes, generates } = dialogHarness();
  const state = dialog.labelFitDialog;
  await dialog.openLabelFitDialog(normalizeReport({ ...report([notFound('outward_both'), notFound('smaller_font')]),
    remedies: ways }), { mode: 'circular' });
  assert.equal(state.capacity, false);
  assert.deepEqual(state.rows.map((item) => [item.kind, item.status, item.offered]),
    [['outward_both', 'not_found', false], ['smaller_font', 'not_found', false]]);
  assert.deepEqual(state.remedies.map(({ text }) => text), words);
  assert.equal(state.selectedKind, '');
  await dialog.resolveLabelFitChoice('cancel');
  assert.equal(state.show, false);
  assert.deepEqual([steps, writes, generates], [[], [], []]);

  // Rows still to compute may fit: the ways show only once every row is known not to fit.
  const later = [];
  const computeRow = (token, kind) => new Promise((resolve) => later.push(() => resolve({ row: notFound(kind) })));
  const lazy = dialogHarness({ computeRow });
  const opened = lazy.dialog.openLabelFitDialog(normalizeReport({
    ...report([notFound('outward_both'), row('combination', 'not_computed')], { drawn: true }), remedies: ways
  }), { rowToken: 'circular:1:0', mode: 'circular' });
  assert.deepEqual(lazy.dialog.labelFitDialog.remedies, []);
  await Promise.resolve();
  later.splice(0).forEach((resolve) => resolve());
  await opened;
  assert.deepEqual(lazy.dialog.labelFitDialog.rows.map((item) => item.status), ['not_found', 'not_found']);
  assert.deepEqual(lazy.dialog.labelFitDialog.remedies.map(({ text }) => text), words);

  // A row that fits: no ways, even when the report names them.
  await dialog.openLabelFitDialog(normalizeReport({ ...report([notFound('outward_both'), foundRow('outward_vertical', 1.5)]),
    remedies: ways }), { mode: 'circular' });
  assert.deepEqual(state.remedies, []);
});

// The status line the shared choice dialog shows, from the label fit dialog's
// bindings and the choice dialog's template, for the harness's state.
const choiceDialogStatus = async () => {
  const { readFile } = await import('node:fs/promises');
  const html = await readFile(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  const open = html.match(/<choice-dialog v-if="labelFitDialog\.show"[^>]*>/s)?.[0] || '';
  const busy = open.match(/ :busy="([^"]*)"/)?.[1] || 'false';
  const busyStatus = open.match(/ :busy-status="([^"]*)"/)?.[1] || 'null';
  const start = html.indexOf('id="choice-dialog-template"');
  const template = html.slice(start, html.indexOf('</script>', start));
  const lines = [...template.matchAll(/<p v-if="busy" role="status"[^>]*>\{\{ (.+?) \}\}<\/p>/g)].map((match) => match[1]);
  assert.equal(lines.length, 1, 'the choice dialog has one busy status line');
  const bindings = new Function('dialogChoicePending', 'labelFitDialog', 't', `return [${busy}, ${busyStatus}];`);
  const text = new Function('busyStatus', 't', `return ${lines[0]};`);
  return (/** @type {boolean} */ pending, /** @type {object} */ dialog) => {
    const [isBusy, status] = bindings(pending, dialog, t);
    return isBusy ? [text(status, t)] : [];
  };
};

test('Apply or Cancel during a row waits for that row, says so, and starts no further row (LP-D60)', async () => {
  const { readFile } = await import('node:fs/promises');
  const statusShown = await choiceDialogStatus();
  for (const choice of /** @type {const} */ (['cancel', 'apply'])) {
    const asked = [];
    let release;
    const computeRow = (token, kind) => {
      asked.push(kind);
      return new Promise((resolve) => { release = () => resolve({ row: row(kind, 'not_found', { reason: { kind: 'search_bound', limit: 30 } }) }); });
    };
    const rows = [row('outward_vertical', 'not_computed'), row('combination', 'not_computed'), foundRow('smaller_font', 1.2)];
    const applying = [];
    let harness;
    harness = dialogHarness({ computeRow, onWrite: () => {
      applying.push(statusShown(harness.pending.value, harness.dialog.labelFitDialog));
    } });
    const { dialog, steps, writes, generates, pending } = harness;
    const computing = dialog.openLabelFitDialog(normalizeReport(report(rows, { drawn: true })),
      { rowToken: 'circular:1:0', drawing });
    assert.equal(dialog.labelFitDialog.rows[0].status, 'computing');
    assert.deepEqual(statusShown(pending.value, dialog.labelFitDialog), []);
    const chosen = dialog.resolveLabelFitChoice(choice);
    // The dialog stays open and busy, says only that it is finishing the row, and takes no second choice.
    assert.equal(dialog.labelFitDialog.finishing, true);
    assert.equal(dialog.labelFitDialog.show, true);
    assert.deepEqual(statusShown(pending.value, dialog.labelFitDialog), ['Finishing the choice being computed…'], choice);
    assert.equal(await dialog.resolveLabelFitChoice('apply'), undefined);
    assert.deepEqual([steps.length, writes.length, generates.length], [0, 0, 0]);
    release();
    await chosen;
    await computing;
    assert.deepEqual(asked, ['outward_vertical'], choice);
    assert.equal(dialog.labelFitDialog.finishing, false);
    assert.equal(dialog.labelFitDialog.show, false);
    // Apply: one History step and one Generate, "Applying an edit…" while it writes; Cancel: none (PD-OI-088).
    assert.deepEqual([steps.length, writes.length, generates.length], choice === 'apply' ? [1, 1, 1] : [0, 0, 0]);
    assert.deepEqual(applying, choice === 'apply' ? [['Applying an edit…']] : []);
  }
  // The label fit dialog's words; no status line of its own beside the shared one.
  const html = await readFile(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  const body = html.slice(html.indexOf('<choice-dialog v-if="labelFitDialog.show"'), html.indexOf('</choice-dialog>', html.indexOf('data-label-fit-dialog')));
  assert.equal(body.match(/Finishing the choice being computed…/g)?.length, 1);
  assert.doesNotMatch(body.slice(body.indexOf('>') + 1), /Finishing/);
  const source = await readFile(new URL('../../gbdraw/web/js/app/label-fit-dialog.js', import.meta.url), 'utf8');
  assert.doesNotMatch(source, /Finishing/);
});

test('an exported interactive SVG opens the annotation of a region label drawn in front of the leader lines (OV-1289)', async () => {
  const { STANDALONE_INTERACTIVE_SCRIPT: script } = await import(
    '../../gbdraw/web/js/services/standalone-interactivity-assets.js'
  );
  const start = script.indexOf('function closestAnnotation(');
  const end = script.indexOf('\n  }\n', start);
  assert.ok(start >= 0 && end > start);
  const selector = '[data-gbdraw-interactive-annotation="true"][data-gbdraw-annotation-id]';
  const element = (attributes, parentNode, annotation = false) => ({
    parentNode,
    getAttribute: (name) => attributes[name] ?? null,
    matches: (query) => annotation && query === selector
  });
  const byId = new Map();
  const svg = {
    ownerDocument: { getElementById: (id) => byId.get(id) ?? null },
    contains: (node) => [...byId.values()].includes(node)
  };
  const record = element({}, svg);
  const annotationGroup = element({ id: 'annotation-r0' }, record, true);
  byId.set('annotation-r0', annotationGroup);
  const frontLayer = element({}, record);
  const frontItem = element({ 'data-gbdraw-region-label-for': 'annotation-r0' }, frontLayer);
  const frontText = element({}, frontItem);
  const stray = element({ 'data-gbdraw-region-label-for': 'missing' }, frontLayer);
  const closestAnnotation = new Function('svg', 'ANNOTATION_SELECTOR',
    `${script.slice(start, end + 4)}\nreturn closestAnnotation;`)(svg, selector);

  assert.equal(closestAnnotation(frontText), annotationGroup);
  assert.equal(closestAnnotation(element({}, annotationGroup)), annotationGroup);
  assert.equal(closestAnnotation(element({}, stray)), null);
});

test('every label fit string that shows a size takes the unit word from Python', async () => {
  // The unit word is SVG_SIZE_UNIT (gbdraw/core/figure_length.py), which tools/generate_mode_profiles.py carries into
  // MODE_PROFILE_DATA.figureLength.svgSizeUnit; the strings hold a `{unit}` placeholder for it and write no unit word
  // themselves, so no catalog key or translation copies it (OV-4125).
  const { readFile } = await import('node:fs/promises');
  const { MODE_PROFILE_DATA } = await import('../../gbdraw/web/js/mode-profiles.generated.js');
  const source = await readFile(new URL('../../gbdraw/web/js/services/label-fit.js', import.meta.url), 'utf8');
  const after = [...source.matchAll(/\{(size|spacing)\}(\s*)([^\s'(),.]*)/g)].map((match) => `${match[2]}${match[3]}`);
  assert.equal(after.length, 31);
  assert.deepEqual([...new Set(after)], [' {unit}']);
  assert.doesNotMatch(source, /\bpt\b/);
  assert.equal(MODE_PROFILE_DATA.figureLength.svgSizeUnit, 'px');
  assert.equal(labelFitRowReasonText({ kind: 'spacing_limit', limit: 2 }), 'Does not fit down to 2 px label spacing');
});
