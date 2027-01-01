import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import test from 'node:test';

import { createAutoValueDisplay, formatBp } from '../../gbdraw/web/js/app/auto-value-display.js';
import { createCircularTrackSlotEditor } from '../../gbdraw/web/js/app/circular-track-slots.js';
import {
  circularDrawingRegionNote, circularDrawingWindowRows, circularEstimateLengths, circularFormCrop, circularRequestDiagrams, linearCardRegion,
  redrawsShownCircularResults, regionClampNote, requestLabelsKeepLongSize, shownCircularRecordKeys
} from '../../gbdraw/web/js/services/record-options.js';

import { createDefaultAdv, createDefaultForm } from '../../gbdraw/web/js/services/session-active-config-contract.js';
import { oneCircleLengths } from '../../gbdraw/web/js/services/one-circle-layout.js';
import { drawnAutoFontPx, sizeClassForRecordLengths } from '../../gbdraw/web/js/services/track-slot-display.js';
import { MODE_PROFILE_DATA } from '../../gbdraw/web/js/mode-profiles.generated.js';
import { withDrawings as withFixtureDrawings } from './helpers/drawing-state.mjs';

// Every drawing holds the settings its Session preserved (state.js); a case
// that keeps a boundary passes its own.
const withDrawings = (/** @type {Record<string, unknown>} */ fixture) => (
  withFixtureDrawings({ unmanagedConfigOverrides: {}, ...fixture })
);

/** @typedef {{ gapDegrees: number, minLength: number }} OneCircleVector */
/**
 * One Circular diagram of records of `lengths`, drawn on one circle when a vector names its settings (`oneCircle`).
 * @param {number[]} lengths @param {OneCircleVector} [oneCircle]
 */
const diagramOf = (lengths, oneCircle) => ({ lengths, circle: oneCircle ? oneCircleLengths(lengths, oneCircle) : null });

test('the Web size class uses the packaged short/long boundary of each mode', () => {
  // The boundaries reach the Web through mode-profiles.generated.js (labels.length_threshold).
  for (const [mode, boundary] of /** @type {const} */ ([['circular', 75_000], ['linear', 100_000]])) {
    const drawing = { unmanagedConfigOverrides: {} };
    assert.equal(sizeClassForRecordLengths(mode, [3000, boundary - 1], drawing), 'short', mode);
    assert.equal(sizeClassForRecordLengths(mode, [3000, boundary], drawing), 'long', mode);
    assert.equal(sizeClassForRecordLengths(mode, [], drawing), null, mode);
  }
});

test('the Circular label font note follows the shared Auto size vectors, mixed size classes included', () => {
  const vectors = JSON.parse(readFileSync(new URL('../fixtures/auto_size_vectors.json', import.meta.url), 'utf8'));
  const cases = vectors.autoValues.filter((entry) => entry.mode === 'circular' && 'labels.font_size' in entry.expected);
  assert.ok(cases.some((entry) => entry.recordLengths.length > 1), 'a vector with records of both size classes');
  for (const entry of cases) {
    // The records of a vector share one canvas: one diagram.
    const display = createAutoValueDisplay(withDrawings({
      mode: { value: 'circular' },
      form: {},
      adv: {}
    }), { circularDiagrams: () => [diagramOf(entry.recordLengths, entry.oneCircle)] });
    // Python's vector holds the size of labels without room; the note of a long diagram names the size with room beside it.
    const size = entry.expected['labels.font_size'];
    assert.equal(display.autoValueText('labelFontSize'), size === 14 ? '14 px (auto)' : `${size} / 14 px (auto)`, entry.name);
  }
});

// OV-2873: the GC "Tick Font Size" note shows the font Generate draws the GC axis in. A Percent axis takes the font
// of the depth axis drawn with ticks beside it (Python's gc_axis_tick_font_size_of_depth); the shared vectors pin it.
test('the Circular GC tick font note follows the depth axis beside it, as the shared Auto size vectors say', () => {
  const vectors = JSON.parse(readFileSync(new URL('../fixtures/auto_size_vectors.json', import.meta.url), 'utf8'));
  assert.ok(vectors.gcAxisTickFonts.length >= 6, 'vectors exist');
  for (const entry of vectors.gcAxisTickFonts) {
    const thickness = entry.trackThicknessPx;
    const display = createAutoValueDisplay(withDrawings({
      mode: { value: entry.mode },
      form: { show_depth: entry.showDepth },
      adv: {
        gc_content_mode: entry.config['objects.gc_content.mode'],
        depth_show_axis: entry.config['objects.depth.show_axis'],
        depth_show_ticks: entry.config['objects.depth.show_ticks'],
        depth_tick_font_size: entry.config['objects.depth.tick_font_size'] ?? null,
        depth_width_circular: thickness.depth ?? null,
        gc_content_width_circular: thickness.gc_content ?? null,
        // A series' own font, by series index; a custom stack's Depth rows, in stack order (OV-2875, OV-2876).
        depth_tracks: (entry.depthTracks ?? []).map((/** @type {{ tickFontSize: number | null }} */ track) => ({
          tick_font_size: track.tickFontSize
        })),
        circular_track_slots_enabled: Boolean(entry.circularDepthSlots),
        circular_track_slots: (entry.circularDepthSlots ?? []).map(
          (/** @type {{ trackIndex: number, widthPx: number }} */ slot, /** @type {number} */ index) => ({
            id: `depth_${index + 1}`, renderer: 'depth', enabled: true,
            width: { value: slot.widthPx, unit: 'px' }, params: { track_index: slot.trackIndex }
          })
        )
      }
    }), { circularDiagrams: () => [diagramOf(entry.recordLengths, entry.oneCircle)] });
    const px = (/** @type {number} */ value) => `${Number(value.toFixed(1))} px (auto)`;
    assert.equal(display.autoValueText('gcTickFont'), px(entry.expected['objects.gc_content.tick_font_size']), entry.name);
    // Series 0's Tick Font Size field: the font a series without its own draws in (OV-3496), as Python computes it.
    assert.equal(display.autoValueText('depthTickFont'), px(entry.seriesAutoTickFontSize), entry.name);
  }
});

// A Session that stores its whole configuration keeps the boundary it was saved
// with (labels.length_threshold.<mode> among the drawing's preserved settings),
// and Generate draws with it. The Auto notes and the track preview read the same
// boundary: 60,000 bp is short by both packaged boundaries and long by a kept 50 kb.
test('a drawing that keeps a stored boundary shows the Auto values Generate draws', () => {
  const lengths = [60_000];
  const drawing = (/** @type {Record<string, unknown>} */ unmanagedConfigOverrides) => ({
    form: {}, adv: {}, unmanagedConfigOverrides
  });
  const display = (/** @type {'circular' | 'linear'} */ mode, /** @type {Record<string, unknown>} */ overrides) => (
    createAutoValueDisplay(withDrawings({
      mode: { value: mode },
      ...drawing(overrides)
    }), { circularDiagrams: () => [diagramOf(lengths)], linearRecordLengths: () => lengths })
  );

  for (const mode of /** @type {const} */ (['circular', 'linear'])) {
    const kept = { [`labels.length_threshold.${mode}`]: 50_000 };
    assert.equal(sizeClassForRecordLengths(mode, lengths, drawing({})), 'short', mode);
    assert.equal(sizeClassForRecordLengths(mode, lengths, drawing(kept)), 'long', mode);
    // The other mode's boundary is not this drawing's.
    const other = mode === 'circular' ? 'linear' : 'circular';
    assert.equal(
      sizeClassForRecordLengths(mode, lengths, drawing({ [`labels.length_threshold.${other}`]: 50_000 })),
      'short',
      mode
    );
  }

  const circular = { packaged: display('circular', {}), kept: display('circular', { 'labels.length_threshold.circular': 50_000 }) };
  assert.equal(circular.packaged.autoValueText('labelFontSize'), '14 px (auto)');
  assert.equal(circular.kept.autoValueText('labelFontSize'), '8 / 14 px (auto)');
  assert.equal(circular.kept.autoValueText('axisStrokeWidth'), '1 px (auto)');
  assert.equal(circular.kept.autoValueText('circularFeatureWidth'), '18.5 px (auto)');
  assert.equal(circular.packaged.autoValueText('circularFeatureWidth'), '37 px (auto)');

  const linear = { packaged: display('linear', {}), kept: display('linear', { 'labels.length_threshold.linear': 50_000 }) };
  assert.equal(linear.packaged.autoValueText('labelFontSize'), '24 px (auto)');
  assert.equal(linear.kept.autoValueText('labelFontSize'), '5 px (auto)');
  assert.equal(linear.kept.autoValueText('linearFeatureHeight'), '20 px (auto)');
  assert.equal(linear.kept.autoValueText('legendFontSize'), '16 px (auto)');
});

// OV-494: a file with a 30,000 bp and a 300,000 bp record. The request draws
// the ON records of a Multi-Record Canvas as one diagram, separate diagrams one
// record each, and a single choice its record; the notes read those records,
// not every record discovered in the file.
const SHORT_AND_LONG = Object.freeze([
  { identity: 'file:1', selector: '#1', record_id: 'short', record_length: 30_000 },
  { identity: 'file:2', selector: '#2', record_id: 'long', record_length: 300_000 }
]);
const circularDrawing = (/** @type {Record<string, unknown>} */ form = {}, /** @type {string[]} */ recordsOff = []) => ({
  form: {
    circular_record_selector: '', multi_record_canvas: false,
    circular_region_start: null, circular_region_end: null, circular_windows: [], circular_record_ranges: [], circular_range_fields_record: '', ...form
  },
  adv: { circular_grouping_intent: 'auto' },
  recordsOff,
  unmanagedConfigOverrides: {}
});
/** @typedef {Parameters<typeof circularRequestDiagrams>[0]} DiscoveredRecords */
/** @param {DiscoveredRecords} records @param {ReturnType<typeof circularDrawing>} drawing */
const circularDiagramRecordLengths = (records, drawing) => circularRequestDiagrams(records, drawing).map(({ lengths }) => lengths);
const circularNotes = (/** @type {ReturnType<typeof circularDrawing>} */ drawing, records = SHORT_AND_LONG) => createAutoValueDisplay(
  withDrawings({ mode: { value: 'circular' }, ...drawing }),
  { circularDiagrams: () => circularRequestDiagrams(records, drawing) }
);

test('OV-494: the drawn Circular records are those of the request, one list per diagram', () => {
  const lengths = (/** @type {Record<string, unknown>} */ form, /** @type {string[]} */ recordsOff = []) => (
    circularDiagramRecordLengths(SHORT_AND_LONG, circularDrawing(form, recordsOff))
  );
  assert.deepEqual(lengths({ multi_record_canvas: true }), [[30_000, 300_000]]);
  assert.deepEqual(lengths({ multi_record_canvas: true }, ['file:2']), [[30_000]]);
  assert.deepEqual(lengths({}), [[30_000], [300_000]], 'separate diagrams');
  assert.deepEqual(lengths({}, ['file:2']), [[30_000]]);
  assert.deepEqual(lengths({ circular_record_selector: 'short' }), [[30_000]], 'a single choice');
  assert.deepEqual(lengths({ circular_record_selector: 'long' }, ['file:2']), [[300_000]], 'a single choice draws its record ON or OFF');
  // A selector that matches no record, or every record OFF: the records the drawing offers, as before a choice.
  assert.deepEqual(lengths({ circular_record_selector: 'missing' }), [[30_000], [300_000]]);
  assert.deepEqual(lengths({ multi_record_canvas: true }, ['file:1', 'file:2']), [[30_000, 300_000]]);
  // Not known: nothing read, or no length read.
  assert.deepEqual(circularDiagramRecordLengths([], circularDrawing()), []);
  assert.deepEqual(circularDiagramRecordLengths([{ identity: 'file', selector: '#1' }], circularDrawing()), []);
});

test('OV-494: the Circular Auto notes show the sizes of the records Generate draws', () => {
  const canvas = circularNotes(circularDrawing({ multi_record_canvas: true }));
  assert.equal(canvas.autoValueText('labelFontSize'), '8 / 14 px (auto)', 'a canvas of both size classes is long');
  assert.equal(canvas.autoValueText('circularFeatureWidth'), '18.5 px (auto)');
  // Each record of a canvas keeps the scale interval and the window of its own length.
  assert.equal(canvas.autoValueText('scaleInterval'), 'by record length (auto)');
  assert.equal(canvas.autoValueText('dinucleotideWindow'), '1 kbp (auto)');

  for (const longOff of [circularNotes(circularDrawing({ multi_record_canvas: true }, ['file:2'])), circularNotes(circularDrawing({}, ['file:2']))]) {
    assert.equal(longOff.autoValueText('labelFontSize'), '14 px (auto)');
    assert.equal(longOff.autoValueText('axisStrokeWidth'), '3 px (auto)');
    assert.equal(longOff.autoValueText('circularFeatureWidth'), '37 px (auto)');
    assert.equal(longOff.autoValueText('scaleInterval'), '1 kbp (auto)');
  }

  // Separate diagrams: the 30 kb record is drawn short and the 300 kb record long.
  const separate = circularNotes(circularDrawing());
  assert.equal(separate.autoValueText('labelFontSize'), 'by length (auto)');
  assert.equal(separate.autoValueText('circularFeatureWidth'), 'by length (auto)');
  assert.equal(separate.autoValueText('scaleInterval'), 'by record length (auto)');

  assert.equal(circularNotes(circularDrawing({ circular_record_selector: 'short' })).autoValueText('labelFontSize'), '14 px (auto)');
  assert.equal(circularNotes(circularDrawing({ circular_record_selector: 'long' })).autoValueText('labelFontSize'), '8 / 14 px (auto)');
});

// OV-493: Linear, File 1 = 40,579 bp, File 2 = 306,008 bp. Generate sizes the
// labels by the records in the label scope (Show Labels) and every other size
// by the longest record; which records a scope names comes from Python
// (mode-profiles.generated.js).
test('OV-493: the Linear Label Font Size note follows the records in the label scope', () => {
  const notes = (/** @type {string} */ show_labels_linear, /** @type {number[]} */ lengths = [40_579, 306_008]) => (
    createAutoValueDisplay(
      withDrawings({ mode: { value: 'linear' }, form: { show_labels_linear }, adv: {} }),
      { linearRecordLengths: () => lengths }
    )
  );
  assert.equal(notes('first').autoValueText('labelFontSize'), '24 px (auto)');
  assert.equal(notes('first').autoValueText('linearFeatureHeight'), '20 px (auto)', 'the other sizes stay long');
  assert.equal(notes('first', [306_008, 40_579]).autoValueText('labelFontSize'), '5 px (auto)');
  for (const scope of ['all', 'orthogroup_top', 'none']) {
    assert.equal(notes(scope).autoValueText('labelFontSize'), '5 px (auto)', scope);
  }
  assert.equal(notes('first', []).autoValueText('labelFontSize'), 'by length (auto)');
});

// OV-518: Generate crops the one record of a single choice to its region
// before it sizes the diagram, and the notes and the track preview estimate
// the diagram at the lengths they know. One 16,569 bp record, Region 1..5000.
const MITOGENOME = Object.freeze([{ identity: 'mito', selector: '#1', record_id: 'mito', record_length: 16_569 }]);
/**
 * The width estimate of the first row of `renderer` that the track editor shows before Generate.
 * @param {DiscoveredRecords} records @param {ReturnType<typeof circularDrawing>} drawing @param {string} renderer
 */
const slotWidthEstimate = (records, drawing, renderer, shownRequest = null, resultIndex = 0, geometry = null) => {
  const state = withDrawings({
    mode: 'circular', ...drawing,
    form: { ...createDefaultForm(), ...drawing.form }, adv: { ...createDefaultAdv('circular'), ...drawing.adv }
  });
  const editor = createCircularTrackSlotEditor({
    state,
    estimateRecordLengths: () => circularEstimateLengths(
      circularRequestDiagrams(records, drawing), shownCircularRecordKeys(shownRequest, geometry), resultIndex
    )
  });
  editor.normalizeCircularTrackSlots(state);
  const row = state.adv.circular_track_slots.findIndex((/** @type {{ renderer: string }} */ slot) => slot.renderer === renderer);
  assert.ok(row >= 0, `a ${renderer} row`);
  return editor.circularTrackSlotGeometryAutoText(state.adv.circular_track_slots[row], row, 'width');
};
/** @param {DiscoveredRecords} records @param {ReturnType<typeof circularDrawing>} drawing */
const featureWidthEstimate = (records, drawing, shownRequest = null, resultIndex = 0, geometry = null) => (
  slotWidthEstimate(records, drawing, 'features', shownRequest, resultIndex, geometry)
);

test('OV-518: a record cropped to a region is drawn at the length of the region', () => {
  const cropped = circularDrawing({ circular_region_start: 1, circular_region_end: 5000 });
  assert.deepEqual(circularDiagramRecordLengths(MITOGENOME, cropped), [[5000]]);
  assert.equal(featureWidthEstimate(MITOGENOME, cropped), '≈ 37 px (estimate)');
  const notes = circularNotes(cropped, MITOGENOME);
  assert.equal(notes.autoValueText('labelFontSize'), '14 px (auto)');
  assert.equal(notes.autoValueText('scaleInterval'), '1 kbp (auto)');
  // A tenth of the 5,000 bp region (OV-2864).
  assert.equal(notes.autoValueText('dinucleotideWindow'), '500 bp (auto)');

  // A long record cropped to a short region is drawn short.
  const longCropped = circularDrawing({ circular_record_selector: 'long', circular_region_start: 1, circular_region_end: 30_000 });
  assert.deepEqual(circularDiagramRecordLengths(SHORT_AND_LONG, longCropped), [[30_000]]);
  assert.equal(circularNotes(longCropped).autoValueText('labelFontSize'), '14 px (auto)');
  // A region Generate cannot draw yet (End not typed) leaves the record whole.
  assert.deepEqual(circularDiagramRecordLengths(MITOGENOME, circularDrawing({ circular_region_start: 1 })), [[16_569]]);
  // Only a record offered alone is cropped: separate diagrams draw whole records.
  assert.deepEqual(
    circularDiagramRecordLengths(SHORT_AND_LONG, circularDrawing({ circular_region_start: 1, circular_region_end: 5000 })),
    [[30_000], [300_000]]
  );
});

// OV-1097 (Owner decision 2026-10-18): Python draws a region whose End is past
// the record end to the record end; the Web predicts it once, and the lengths,
// the note beside the Region fields, and the request read that one prediction.
test('OV-1097: an End past the record end is drawn to the record end, and the note says so', () => {
  const past = circularDrawing({ circular_region_start: 10_000, circular_region_end: 20_000 });
  assert.deepEqual(circularDiagramRecordLengths(MITOGENOME, past), [[6_570]]);
  assert.equal(
    circularDrawingRegionNote(MITOGENOME, past),
    'Region reaches 20,000, past the record end (16,569 bp); Generate draws to 16,569.'
  );
  assert.deepEqual(circularFormCrop(past.form, MITOGENOME[0])?.region, { start: 10_000, end: 20_000, drawnEnd: 16_569, recordLength: 16_569 });
  // A region within the record, or a record of unknown length, has no note.
  assert.equal(circularDrawingRegionNote(MITOGENOME, circularDrawing({ circular_region_start: 1, circular_region_end: 16_569 })), '');
  assert.equal(circularDrawingRegionNote([{ identity: 'file', selector: '#1', record_id: 'unread' }], past), '');
  // Separate diagrams draw whole records, so no region and no note.
  assert.equal(circularDrawingRegionNote(SHORT_AND_LONG, circularDrawing({ circular_region_start: 1, circular_region_end: 400_000 })), '');
  // A Start past the record end stays an error, as Python refuses it.
  const late = circularFormCrop(circularDrawing({ circular_region_start: 16_570, circular_region_end: 20_000 }).form, MITOGENOME[0]);
  assert.ok(late && 'error' in late);
  assert.equal(/** @type {{ code?: string }} */ (late.error).code, 'REGION_INVALID');
  assert.deepEqual(/** @type {{ context?: unknown }} */ (late.error).context, { field: 'region', reason: 'RECORD_BOUNDS' });
  assert.deepEqual(circularDiagramRecordLengths(MITOGENOME, circularDrawing({ circular_region_start: 16_570, circular_region_end: 20_000 })), [[16_569]]);
});

// Review S3 (PD-OI-122): the window across the origin a CLI or Python Session gave the record (16,000-100 of a
// 16,569 bp record) draws 670 bp; the lengths, the note and the read-only list read the one crop owner.
test('a Circular window across the origin draws from its start through the origin to its end', () => {
  const across = circularDrawing({ circular_windows: [{ start: 16_000, end: 100, reverseComplement: false, column: null }] });
  assert.deepEqual(circularDiagramRecordLengths(MITOGENOME, across), [[670]]);
  assert.equal(circularDrawingRegionNote(MITOGENOME, across), '');
  assert.deepEqual(circularDrawingWindowRows(MITOGENOME, across), [
    { number: 1, span: '16,000\u2013100', length: '670 bp', reverseComplement: false }
  ]);
  assert.deepEqual(circularFormCrop(across.form, MITOGENOME[0]), {
    start: 16_000, end: 100, reverseComplement: false, bases: 670, region: null
  });
  // The list wins over the Start/End fields, as a Linear card's list does.
  assert.deepEqual(
    circularDiagramRecordLengths(MITOGENOME, circularDrawing({ ...across.form, circular_region_start: 1, circular_region_end: 10 })),
    [[670]]
  );
});

test('a Region Generate cannot draw is a typed REGION_INVALID diagnostic, named by its reason', () => {
  const reasonOf = (start, end) => {
    const region = circularFormCrop(circularDrawing({ circular_region_start: start, circular_region_end: end }).form, MITOGENOME[0]);
    assert.ok(region && 'error' in region);
    const { code, context } = /** @type {{ code?: string, context?: unknown }} */ (region.error);
    return [code, context];
  };
  assert.deepEqual(reasonOf(5, null), ['REGION_INVALID', { field: 'region', reason: 'BOTH_ENDPOINTS' }]);
  assert.deepEqual(reasonOf(0, 9), ['REGION_INVALID', { field: 'region', reason: 'POSITIVE_INTEGER' }]);
  assert.deepEqual(reasonOf(9, 5), ['REGION_INVALID', { field: 'region', reason: 'ORDER' }]);
});

// The Linear Region fields have one reader: Generate's request, the sequences a
// match reads, and the note beside the fields all take its result.
test('OV-1097: a Linear card region is read once, with the span Generate draws', () => {
  assert.equal(linearCardRegion({ region_start: '', region_end: null }, 2, 48_502), null);
  const reasonOf = (start, end) => {
    const region = linearCardRegion({ region_start: start, region_end: end }, 2, 48_502);
    assert.ok(region && 'error' in region);
    return /** @type {{ context?: unknown }} */ (region.error).context;
  };
  assert.deepEqual(reasonOf(5, ''), { inputOrdinal: 2, reason: 'BOTH_ENDPOINTS' });
  assert.deepEqual(reasonOf('x', 9), { inputOrdinal: 2, reason: 'FINITE' });
  assert.deepEqual(reasonOf(1.5, 9), { inputOrdinal: 2, reason: 'INTEGER' });
  assert.deepEqual(reasonOf(0, 9), { inputOrdinal: 2, reason: 'POSITIVE_INTEGER' });
  const past = linearCardRegion({ region_start: 60_000, region_end: 40_000 }, 2, 48_502);
  assert.deepEqual(past, { start: 60_000, end: 40_000, drawn: { start: 40_000, end: 60_000, drawnEnd: 48_502, recordLength: 48_502 } });
  assert.equal(regionClampNote(past && 'drawn' in past ? past.drawn : null),
    'Region reaches 60,000, past the record end (48,502 bp); Generate draws to 48,502.');
  assert.deepEqual(linearCardRegion({ region_start: 50_000, region_end: 60_000 }, 2, 48_502), { start: 50_000, end: 60_000, drawn: null });
  // Without a known length the region is drawn as typed.
  assert.deepEqual(linearCardRegion({ region_start: '3', region_end: '9' }, 1), { start: 3, end: 9, drawn: { start: 3, end: 9, drawnEnd: 9 } });
});

test('OV-518: a record of unknown length leaves the lengths that are known', () => {
  const partlyRead = [{ identity: 'file:1', selector: '#1', record_id: 'short', record_length: 30_000 }, { identity: 'file:2', selector: '#2', record_id: 'unread' }];
  assert.deepEqual(circularDiagramRecordLengths(partlyRead, circularDrawing()), [[30_000]]);
  assert.deepEqual(circularDiagramRecordLengths(partlyRead, circularDrawing({ multi_record_canvas: true })), [[30_000]]);
  assert.equal(featureWidthEstimate(partlyRead, circularDrawing()), '≈ 37 px (estimate)');
  assert.equal(circularNotes(circularDrawing(), partlyRead).autoValueText('labelFontSize'), '14 px (auto)');
  // Long only while no length is known at all.
  assert.equal(featureWidthEstimate([{ identity: 'file', selector: '#1', record_id: 'unread' }], circularDrawing()), '≈ 18.5 px (estimate)');
});

// OV-519: three separate records of 30 kb, 300 kb and 30 kb, drawn as a batch;
// Result 2 is shown and record 1 is turned off. The next Generate draws records
// 2 and 3, so the estimate is that of record 2 (the shown Result's record), not
// that of the second diagram of the next Generate (record 3).
test('OV-519: the track preview estimates the shown Result by its record, not its position', () => {
  const three = [
    { identity: 'record-1', selector: '#1', record_id: 'a', record_length: 30_000 },
    { identity: 'record-2', selector: '#2', record_id: 'b', record_length: 300_000 },
    { identity: 'record-3', selector: '#3', record_id: 'c', record_length: 30_000 }
  ];
  const batch = { mode: 'circular', grouping: 'batch', records: [{ recordKey: 'record-1' }, { recordKey: 'record-2' }, { recordKey: 'record-3' }] };
  const firstOff = circularDrawing({}, ['record-1']);
  assert.equal(featureWidthEstimate(three, firstOff, batch, 1), '≈ 18.5 px (estimate)');
  assert.equal(featureWidthEstimate(three, firstOff, batch, 2), '≈ 37 px (estimate)');
  // The shown Result's record is OFF now: the first diagram of the next Generate.
  assert.equal(featureWidthEstimate(three, circularDrawing({}, ['record-2']), batch, 1), '≈ 37 px (estimate)');
  // A Result of one record chosen alone has the key of a record drawn alone;
  // the next Generate draws the same record among the others of a batch.
  const single = { mode: 'circular', grouping: 'single', records: [{ recordKey: 'record-2' }] };
  assert.equal(featureWidthEstimate(three, circularDrawing(), single, 0), '≈ 18.5 px (estimate)');
  // A request record of cardinality `all` draws its whole file: the Results' geometry names the record each one draws.
  const file = three.map((record, index) => ({ ...record, identity: `record-1:${index + 1}` }));
  const wholeFile = { mode: 'circular', grouping: 'batch', records: [{ recordKey: 'record-1', cardinality: 'all' }] };
  const geometry = { records: file.map(({ identity }, resultIndex) => ({ resultIndex, recordIndex: 0, recordKey: identity })) };
  assert.equal(featureWidthEstimate(file, circularDrawing(), wholeFile, 1, geometry), '≈ 18.5 px (estimate)');
  assert.equal(featureWidthEstimate(file, circularDrawing(), wholeFile, 2, geometry), '≈ 37 px (estimate)');
  // A Linear Result names no Circular record.
  assert.equal(featureWidthEstimate(three, firstOff, { ...batch, mode: 'linear' }, 1), '≈ 18.5 px (estimate)');
});

// A length of an Auto text is a number of the UI: numberText writes it, grouped like every other number.
test('an Auto length writes its number through numberText', () => {
  assert.equal(formatBp(1500), '1,500 bp');
  assert.equal(formatBp(2_500_000), '2,500 kbp');
  assert.equal(formatBp(1_500_000_000), '1,500 Mbp');
  assert.equal(formatBp(10_000), '10 kbp');
  assert.equal(formatBp(Number.NaN), '');
});

/** @param {string} text "500 kbp (auto)" -> 500000, "1,500 bp (auto)" -> 1500 */
const shownBp = (text) => {
  const match = /^([\d.,]+) (Mbp|kbp|bp)/.exec(text);
  assert.ok(match, text);
  return Number(match[1].replaceAll(',', '')) * { Mbp: 1_000_000, kbp: 1000, bp: 1 }[/** @type {'Mbp' | 'kbp' | 'bp'} */ (match[2])];
};

// Python's tiers reach the Web hints through mode-profiles.generated.js; every
// tier edge (the bound and its neighbours) is pinned to Python's value.
test('the scale interval and sliding window hints follow Python at every length-tier edge', () => {
  const vectors = JSON.parse(readFileSync(new URL('../fixtures/auto_size_vectors.json', import.meta.url), 'utf8'));
  assert.ok(vectors.autoHints.length > 40, 'edge vectors exist');
  for (const entry of vectors.autoHints) {
    const display = createAutoValueDisplay(withDrawings({
      mode: { value: entry.mode },
      form: {},
      adv: {}
    }), { circularDiagrams: () => [diagramOf([entry.length])], linearRecordLengths: () => [entry.length] });
    const name = `${entry.mode} ${entry.length}`;
    assert.equal(shownBp(display.autoValueText('scaleInterval')), entry.scaleInterval, name);
    assert.equal(shownBp(display.autoValueText('dinucleotideWindow')), entry.window, name);
    assert.equal(shownBp(display.autoValueText('dinucleotideStep')), entry.step, name);
    assert.equal(shownBp(display.autoValueText('depthWindow')), entry.depthWindow, name);
    assert.equal(shownBp(display.autoValueText('depthStep')), entry.depthStep, name);
  }
});

// Each record of a Circular drawing draws its windows and ticks at its own length (Python's record_auto_values): the
// hint names a value only when every record takes it, and each record alone shows its own.
test('the Circular window and scale interval hints follow each record\'s own Auto values', () => {
  const vectors = JSON.parse(readFileSync(new URL('../fixtures/auto_size_vectors.json', import.meta.url), 'utf8'));
  const cases = vectors.autoValues.filter((/** @type {{ recordValues?: unknown }} */ entry) => entry.recordValues);
  assert.ok(cases.some((/** @type {{ mode: string }} */ entry) => entry.mode === 'circular'), 'a Circular vector exists');
  const hints = /** @type {const} */ ([
    ['window', 'dinucleotideWindow', 'by length (auto)'],
    ['step', 'dinucleotideStep', 'by length (auto)'],
    ['depth_window', 'depthWindow', 'by length (auto)'],
    ['depth_step', 'depthStep', 'by length (auto)'],
    ['objects.scale.interval', 'scaleInterval', 'by record length (auto)']
  ]);
  for (const entry of cases) {
    /** @type {Record<string, number>[]} */
    const records = entry.recordValues;
    /** @param {number[]} lengths */
    const display = (lengths, oneCircle = undefined) => createAutoValueDisplay(withDrawings({
      mode: { value: entry.mode }, form: {}, adv: {}
    }), { circularDiagrams: () => [diagramOf(lengths, oneCircle)], linearRecordLengths: () => lengths });
    const whole = display(entry.recordLengths, entry.oneCircle);
    for (const [setting, field, mixed] of hints) {
      const values = new Set(records.map((record) => record[setting]));
      const text = whole.autoValueText(field);
      if (values.size === 1) assert.equal(shownBp(text), [...values][0], `${entry.name} ${setting}`);
      else assert.equal(text, mixed, `${entry.name} ${setting}`);
    }
    // A record of one circle is not drawn alone.
    if (entry.mode !== 'circular' || entry.oneCircle) continue;
    entry.recordLengths.forEach((/** @type {number} */ length, /** @type {number} */ index) => {
      for (const [setting, field] of hints) {
        assert.equal(shownBp(display([length]).autoValueText(field)), records[index][setting], `${entry.name} ${length} ${setting}`);
      }
    });
  }
});

// The Depth hint of a set GC window and step is the Depth window and step Python derives from them
// (whole base pairs: a 25 bp step gives a 2 bp Depth step, not 2.5).
test('the Depth hints of a set GC window and step are Python\'s whole base pairs', () => {
  const display = createAutoValueDisplay(withDrawings({
    mode: { value: 'circular' },
    form: {},
    adv: { window_size: '1010', step_size: '25' }
  }), { circularDiagrams: () => [diagramOf([50_000])], linearRecordLengths: () => [50_000] });
  assert.equal(shownBp(display.autoValueText('depthWindow')), 101);
  assert.equal(shownBp(display.autoValueText('depthStep')), 2);
});

// OV-3496: a Depth series without its own tick draws the drawing's (adv.depth_*; Python's DepthConfigurator reads
// a series' null tick as the drawing's), so each series field's Auto text shows the drawing's tick when the drawing
// has one, and the field's own Auto rule otherwise. The small tick shows it as the field's placeholder.
test('a Depth series field without its own tick shows the drawing\'s tick as its Auto value (OV-3496)', () => {
  for (const mode of /** @type {const} */ (['circular', 'linear'])) {
    const display = (/** @type {Record<string, unknown>} */ adv) => createAutoValueDisplay(withDrawings({
      mode: { value: mode }, form: {}, adv
    }), { circularDiagrams: () => [diagramOf([16_569])], linearRecordLengths: () => [16_569] });
    const series = { index: 1, config: { height: null } };
    const own = display({ depth_large_tick_interval: 5000, depth_small_tick_interval: 1000, depth_tick_font_size: 9 });
    assert.equal(own.autoValueText('depthLargeTick'), '5,000 (auto)', mode);
    assert.equal(own.autoValueText('depthSmallTick'), '1,000 (auto)', mode);
    assert.equal(own.autoValueText('depthTickFont', series), '9 px (auto)', mode);
    const none = display({});
    assert.equal(none.autoValueText('depthLargeTick'), 'ends (auto)', mode);
    assert.equal(none.autoValueText('depthSmallTick'), 'None', mode);
    assert.match(none.autoValueText('depthTickFont', series), /^\d+(\.\d)? px \(auto\)$/, mode);
    assert.notEqual(none.autoValueText('depthTickFont', series), '9 px (auto)', mode);
  }
  // Every series' Small Tick field shows that text as its placeholder.
  const html = readFileSync(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  const smallTicks = html.match(/<input [^>]*v-model\.number="track\.config\.small_tick_interval"[^>]*>/g) ?? [];
  assert.equal(smallTicks.length, 2);
  for (const field of smallTicks) assert.match(field, /:placeholder="autoValueText\('depthSmallTick'\)"/);
});

// OV-3294: one circle (`gbdraw circular --one_circle`) lays its records out as Python's circle_lengths does; the
// shared vectors pin the drawn bases, the display length (records and gaps) and the longest drawn record.
test('one circle\'s lengths follow Python\'s circle_lengths, as the shared Auto size vectors say', () => {
  const vectors = JSON.parse(readFileSync(new URL('../fixtures/auto_size_vectors.json', import.meta.url), 'utf8'));
  assert.ok(vectors.oneCircleLengths.length >= 5, 'vectors exist');
  assert.ok(vectors.oneCircleLengths.some((/** @type {{ expected: unknown }} */ entry) => entry.expected === null), 'a refused circle');
  for (const entry of vectors.oneCircleLengths) {
    const name = `${entry.lengths} gap ${entry.gapDegrees} min ${entry.minLength}`;
    assert.deepEqual(oneCircleLengths(entry.lengths, { gapDegrees: entry.gapDegrees, minLength: entry.minLength }), entry.expected, name);
  }
});

// OV-3298: a feature density track that sets no window draws the drawing's window and step, else those of the
// longest record of its diagram (one circle: the circle's GC content window); a Circular canvas of records of
// different windows still gives its tracks one window.
test('the Feature density Window and Step notes follow the shared Auto size vectors', () => {
  const vectors = JSON.parse(readFileSync(new URL('../fixtures/auto_size_vectors.json', import.meta.url), 'utf8'));
  const cases = vectors.autoValues.filter((/** @type {{ featureDensity?: unknown }} */ entry) => entry.featureDensity);
  assert.ok(cases.some((/** @type {{ mode: string, oneCircle?: unknown }} */ entry) => entry.mode === 'circular' && !entry.oneCircle), 'a Circular canvas');
  assert.ok(cases.some((/** @type {{ oneCircle?: unknown }} */ entry) => entry.oneCircle), 'one circle');
  assert.ok(cases.some((/** @type {{ mode: string }} */ entry) => entry.mode === 'linear'), 'a Linear drawing');
  for (const entry of cases) {
    /** @param {Record<string, unknown>} adv */
    const display = (adv) => createAutoValueDisplay(withDrawings({ mode: { value: entry.mode }, form: {}, adv }), {
      circularDiagrams: () => [diagramOf(entry.recordLengths, entry.oneCircle)], linearRecordLengths: () => entry.recordLengths
    });
    /** @type {{ window: number, step: number }[]} */
    const tracks = entry.featureDensity;
    for (const field of /** @type {const} */ (['window', 'step'])) {
      const values = new Set(tracks.map((track) => track[field]));
      assert.equal(values.size, 1, `${entry.name}: the records of one diagram share one ${field}`);
      const key = field === 'window' ? 'featureDensityWindow' : 'featureDensityStep';
      assert.equal(shownBp(display({}).autoValueText(key)), [...values][0], `${entry.name} ${field}`);
    }
    // The drawing's own window, as Python's feature_density_windows(window=...); the step stays Auto.
    const own = display({ window_size: '700' });
    assert.equal(own.autoValueText('featureDensityWindow'), '700 bp (auto)', entry.name);
    assert.equal(shownBp(own.autoValueText('featureDensityStep')), tracks[0].step, entry.name);
  }
  // Separate Circular diagrams: each record's track draws its own record's window.
  const separate = createAutoValueDisplay(withDrawings({ mode: { value: 'circular' }, form: {}, adv: {} }), {
    circularDiagrams: () => [diagramOf([50_000]), diagramOf([5000])]
  });
  assert.equal(separate.autoValueText('featureDensityWindow'), 'by length (auto)');
  // The Feature density fields of index.html show these notes.
  const html = readFileSync(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  for (const [field, key] of [['window', 'featureDensityWindow'], ['step', 'featureDensityStep']]) {
    assert.match(html, new RegExp(`v-committed-value="track\\.${field} \\?\\? ''"[^>]* :placeholder="autoValueText\\('${key}'\\)"`), field);
  }
});

// OV-4080: one circle draws its GC content track, and the plot rows sized from it, half as wide; the Width notes,
// the GC and Depth tick font notes and a custom stack row's estimate show the widths Generate draws, as the shared
// vectors say (Python's `auto_setting_values` of a drawing on one circle).
test('the Width notes of a drawing on one circle show the narrower rows its circle draws', () => {
  const vectors = JSON.parse(readFileSync(new URL('../fixtures/auto_size_vectors.json', import.meta.url), 'utf8'));
  const cases = vectors.autoValues.filter((/** @type {{ oneCircle?: unknown, expected: Record<string, number> }} */ entry) => (
    entry.oneCircle && 'circularSlot.gc_content.width' in entry.expected
  ));
  assert.ok(cases.length >= 2, 'a short and a long circle');
  const px = (/** @type {number} */ value) => `${Number(value.toFixed(1))} px (auto)`;
  const notes = /** @type {const} */ ([
    ['features', 'circularFeatureWidth'], ['gc_content', 'circularGcWidth'], ['gc_skew', 'circularSkewWidth'],
    ['depth', 'circularDepthWidth']
  ]);
  for (const entry of cases) {
    const drawing = {
      ...circularDrawing({ multi_record_canvas: true }),
      adv: { circular_grouping_intent: 'auto', circular_record_layout: 'one_circle', ...entry.oneCircle }
    };
    const display = createAutoValueDisplay(withDrawings({ mode: { value: 'circular' }, ...drawing }), {
      circularDiagrams: () => [diagramOf(entry.recordLengths, entry.oneCircle)]
    });
    for (const [slot, key] of notes) {
      assert.equal(display.autoValueText(key), px(entry.expected[`circularSlot.${slot}.width`]), `${entry.name}: ${key}`);
    }
    for (const [setting, key] of /** @type {const} */ ([['objects.gc_content.tick_font_size', 'gcTickFont'], ['objects.depth.tick_font_size', 'depthTickFont']])) {
      if (setting in entry.expected) assert.equal(display.autoValueText(key), px(entry.expected[setting]), `${entry.name}: ${key}`);
    }
  }
  // A custom stack's GC content row asks for the width one circle draws it at; on the grid, the usual width.
  const records = [
    { identity: 'file:1', selector: '#1', record_id: 'a', record_length: 600_000 },
    { identity: 'file:2', selector: '#2', record_id: 'b', record_length: 500_000 }
  ];
  const oneCircle = {
    ...circularDrawing({ multi_record_canvas: true }),
    adv: { circular_grouping_intent: 'auto', circular_record_layout: 'one_circle' }
  };
  assert.equal(slotWidthEstimate(records, oneCircle, 'dinucleotide_content'), '≈ 37 px (estimate)');
  assert.equal(slotWidthEstimate(records, circularDrawing({ multi_record_canvas: true }), 'dinucleotide_content'), '≈ 74.1 px (estimate)');
});

// OV-3294: the next Generate of a drawing on one circle draws one diagram with the circle's lengths; its Auto notes
// and the track slot estimate read them, and a circle Generate cannot draw (a gap that is not a number) gives none.
test('the Auto notes of a drawing on one circle show the values its circle draws', () => {
  const oneCircle = (/** @type {Record<string, unknown>} */ adv = {}) => ({
    ...circularDrawing({ multi_record_canvas: true }),
    adv: { circular_grouping_intent: 'auto', circular_record_layout: 'one_circle', one_circle_gap_degrees: 1, one_circle_min_length: 1000, ...adv }
  });
  const records = [
    { identity: 'file:1', selector: '#1', record_id: 'a', record_length: 600_000 },
    { identity: 'file:2', selector: '#2', record_id: 'b', record_length: 500_000 }
  ];
  const [diagram] = circularRequestDiagrams(records, oneCircle());
  // 1,100,000 drawn bases and two gaps of ceil(1,100,000 / 358) = 3,073 bp.
  assert.deepEqual(diagram.circle, { drawnBases: 1_100_000, displayLength: 1_106_146, scaleLength: 600_000 });
  const notes = circularNotes(oneCircle(), records);
  assert.equal(notes.autoValueText('dinucleotideWindow'), '10 kbp (auto)');
  assert.equal(notes.autoValueText('depthWindow'), '1 kbp (auto)');
  assert.equal(notes.autoValueText('featureDensityWindow'), '10 kbp (auto)');
  assert.equal(notes.autoValueText('scaleInterval'), '50 kbp (auto)');
  // The same records on the grid keep each record's own window.
  const grid = circularNotes(circularDrawing({ multi_record_canvas: true }), records);
  assert.equal(grid.autoValueText('dinucleotideWindow'), '1 kbp (auto)');
  assert.equal(grid.autoValueText('featureDensityWindow'), '1 kbp (auto)');
  // A blank setting is its default; one that is not a number leaves the lengths unknown.
  assert.deepEqual(circularRequestDiagrams(records, oneCircle({ one_circle_gap_degrees: '' }))[0].circle, diagram.circle);
  assert.deepEqual(circularRequestDiagrams(records, oneCircle({ one_circle_gap_degrees: 'x' })), []);
  assert.equal(circularNotes(oneCircle({ one_circle_gap_degrees: 'x' }), records).autoValueText('dinucleotideWindow'), 'by length (auto)');
  // Two short records whose gaps take the circle's axis past the Circular boundary (75,000 bp) are drawn long.
  const nearBoundary = [
    { identity: 'file:1', selector: '#1', record_id: 'a', record_length: 40_000 },
    { identity: 'file:2', selector: '#2', record_id: 'b', record_length: 34_900 }
  ];
  assert.equal(featureWidthEstimate(nearBoundary, oneCircle()), '≈ 18.5 px (estimate)');
  assert.equal(featureWidthEstimate(nearBoundary, circularDrawing({ multi_record_canvas: true })), '≈ 37 px (estimate)');
});

// OV-3323 (PD-OI-078 AUTO-DEFINITION-FONT-SHRINK): an Auto Circular definition starts at the packaged size and is
// drawn smaller when a line would touch a track. The note shows the size the shown Result drew it at, which Python
// writes into the Result's track-slot geometry (`definitionFontSizePx`), and the start size before such a Result;
// both come from Python (the start size through mode-profiles.generated.js).
test('the Circular definition font note shows the size the shown Result drew an Auto definition at (OV-3323)', () => {
  const start = MODE_PROFILE_DATA.autoSizes.circularDefinitionStartPx;
  assert.equal(start, 18);
  const note = (/** @type {() => number | null} */ circularDefinitionDrawnPx) => createAutoValueDisplay(
    withDrawings({ mode: { value: 'circular' }, form: {}, adv: {} }),
    { circularDefinitionDrawnPx }
  ).autoValueText('definitionFontSize');
  assert.equal(note(() => null), '18 px (auto)', 'no Result that drew it smaller: the start size');
  assert.equal(note(() => 9.5), '9.5 px (auto)', 'the drawn size');
  assert.equal(createAutoValueDisplay(withDrawings({ mode: { value: 'circular' }, form: {}, adv: {} }))
    .autoValueText('definitionFontSize'), '18 px (auto)', 'no reader registered');

  // Python writes the drawn size on every record of a Result that drew it smaller, and nothing otherwise.
  const geometry = {
    mode: 'circular',
    records: [
      { resultIndex: 0, recordIndex: 0, definitionFontSizePx: 9.5 },
      { resultIndex: 0, recordIndex: 1, definitionFontSizePx: 9.5 },
      { resultIndex: 1, recordIndex: 0 }
    ]
  };
  const drawn = (/** @type {number} */ resultIndex, shown = geometry) => (
    drawnAutoFontPx({ geometry: shown, resultIndex, field: 'definitionFontSizePx' })
  );
  assert.equal(drawn(0), 9.5);
  assert.equal(drawn(1), null, 'drawn at the start size');
  assert.equal(drawn(2), null, 'no such Result');
  assert.equal(drawn(0, { ...geometry, mode: 'linear' }), null, 'Linear');
  assert.equal(drawnAutoFontPx({ geometry: null, resultIndex: 0, field: 'definitionFontSizePx' }), null, 'no geometry');
});

// Labels nobody sized on a Circular record of 75 kb and more are drawn at the short records' size where they have room,
// else at the long records' size. Only Python knows which (`labelFontSizePx` of the Result's track-slot geometry), so
// the note names both sizes until a Result of these records says the one it drew.
test('the Circular label font note names both sizes of a long record, then the size the shown Result drew', () => {
  const note = (/** @type {string} */ selector, /** @type {() => number | null} */ circularLabelDrawnPx, records = SHORT_AND_LONG) => {
    const drawing = circularDrawing(selector ? { circular_record_selector: selector } : {});
    return createAutoValueDisplay(withDrawings({ mode: { value: 'circular' }, ...drawing }), {
      circularDiagrams: () => circularRequestDiagrams(records, drawing), circularLabelDrawnPx
    }).autoValueText('labelFontSize');
  };
  assert.equal(note('long', () => null), '8 / 14 px (auto)', 'no Result of this record');
  assert.equal(note('long', () => 14), '14 px (auto)', 'drawn with room');
  assert.equal(note('long', () => 8), '8 px (auto)', 'drawn without room');
  // A short record has one size, so a record cropped to a short region shows it over the size its whole length drew.
  assert.equal(note('short', () => null), '14 px (auto)');
  assert.equal(note('short', () => 8), '14 px (auto)');
  // Separate diagrams of both classes: the shown Result says its own size.
  assert.equal(note('', () => null), 'by length (auto)');
  assert.equal(note('', () => 8), '8 px (auto)');
  assert.equal(note('', () => 8, []), '8 px (auto)', 'a loaded Session: its records are not read yet');

  const geometry = {
    mode: 'circular',
    records: [{ resultIndex: 0, recordIndex: 0, labelFontSizePx: 14 }, { resultIndex: 1, recordIndex: 0, labelFontSizePx: 8 }, { resultIndex: 2 }]
  };
  assert.deepEqual([0, 1, 2].map((resultIndex) => drawnAutoFontPx({ geometry, resultIndex, field: 'labelFontSizePx' })), [14, 8, null]);
});

test('the Circular label font note names one size where the room does not count, as the shared Auto size vectors say', () => {
  const vectors = JSON.parse(readFileSync(new URL('../fixtures/auto_size_vectors.json', import.meta.url), 'utf8'));
  /** @type {{ name: string, recordLength: number, config: Record<string, string>, expected: number[] }[]} */
  const cases = vectors.circularLabelSizes;
  assert.ok(cases.some(({ expected }) => expected.length === 2) && cases.some(({ expected }) => expected.length === 1));
  for (const { name, recordLength, config, expected } of cases) {
    const form = { figure_width: config['canvas.figure_width'] ?? null, figure_height: config['canvas.figure_height'] ?? null };
    const adv = { label_rendering: config['labels.rendering'] ?? 'auto' };
    const drawing = withDrawings({ mode: { value: 'circular' }, form, adv });
    const display = createAutoValueDisplay(drawing, { circularDiagrams: () => [diagramOf([recordLength])] });
    assert.equal(display.autoValueText('labelFontSize'), `${expected.join(' / ')} px (auto)`, name);
    // The request of such a figure, by override leaves (the Web's) and by its full config (the CLI's).
    const keepsLong = config['labels.rendering'] === 'embedded_only' || form.figure_width !== null || form.figure_height !== null;
    const full = { canvas: { figure_width: form.figure_width, figure_height: form.figure_height }, labels: { rendering: adv.label_rendering } };
    for (const diagramOptions of [{ configOverrides: config }, { config: full }, { config: full, configOverrides: {} }]) {
      assert.equal(requestLabelsKeepLongSize(/** @type {any} */ ({ diagramOptions })), keepsLong, name);
    }
  }
});

test('a drawn size speaks for the next Generate only while it draws the records of the shown Result', () => {
  const canvas = circularRequestDiagrams(SHORT_AND_LONG, circularDrawing({ multi_record_canvas: true }));
  const separate = circularRequestDiagrams(SHORT_AND_LONG, circularDrawing());
  const [both] = canvas.map(({ recordKeys }) => recordKeys);
  const request = (/** @type {string} */ grouping, /** @type {string[]} */ keys, mode = 'circular') => shownCircularRecordKeys(
    { mode, grouping, records: keys.map((recordKey) => ({ recordKey, cardinality: 'exactly_one' })) }, null
  );
  assert.equal(redrawsShownCircularResults(canvas, request('grid', both)), true);
  assert.equal(redrawsShownCircularResults(canvas, request('grid', [...both].reverse())), true, 'another order');
  assert.equal(redrawsShownCircularResults(canvas, request('grid', both.slice(0, 1))), false, 'a record more');
  assert.equal(redrawsShownCircularResults(separate, request('grid', both)), false, 'the canvas is now two diagrams');
  assert.equal(redrawsShownCircularResults(separate, request('grid', both.slice(0, 1))), false, 'a diagram more');
  assert.equal(redrawsShownCircularResults(separate, request('batch', both)), true, 'one Result per record');
  assert.equal(redrawsShownCircularResults(canvas, shownCircularRecordKeys(null, null)), false, 'no Result');
  assert.equal(redrawsShownCircularResults(canvas, request('grid', both, 'linear')), false, 'a Linear Result');
  assert.equal(redrawsShownCircularResults([], request('grid', both)), true, 'a loaded Session: its records are not read yet');
});

// OV-3323: the Linear definition font note reads Python's packaged sizes (config.toml
// `objects.definition.linear.font_size`) through the generated mode profiles, not a copy.
test('the Linear definition font note shows Python\'s packaged size for short and long records', () => {
  assert.deepEqual({ ...MODE_PROFILE_DATA.autoSizes.linearDefinitionFontPx }, { short: 24, long: 10 });
  const note = (/** @type {number} */ length) => createAutoValueDisplay(
    withDrawings({ mode: { value: 'linear' }, form: {}, adv: {} }),
    { linearRecordLengths: () => [length] }
  ).autoValueText('definitionFontSize');
  assert.equal(note(20_000), '24 px (auto)');
  assert.equal(note(500_000), '10 px (auto)');
});
