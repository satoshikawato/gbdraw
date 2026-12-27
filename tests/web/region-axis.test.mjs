// Select region's converter (gbdraw/web/js/services/region-axis.js) reads the
// axis Python writes and the same vectors as tests/test_region_axis_geometry.py:
// each probe is a point in a record's frame with the display index and source
// base Python says it shows.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import test from 'node:test';

import {
  axisPosition, circularDragSpan, displayIndexOfRecordOffset, featureMidpoint, featureParts, linearDragSpan,
  linearRowPosition, onTheWay, partsInsideSpan, readRegionAxisRecords, regionBandPath, sourceBaseAt,
  sourceSpanOf
} from '../../gbdraw/web/js/services/region-axis.js';

const VECTORS = JSON.parse(readFileSync(new URL('../fixtures/region_axis_geometry_vectors.json', import.meta.url), 'utf8')).cases;
const caseRecords = (name) => VECTORS.find((entry) => entry.name === name).records;
const geometryOf = (name, resultIndex = 0) => ({
  schema: 1, mode: caseRecords(name)[0].axis.kind, source: 'resolved',
  records: caseRecords(name).map((record) => ({ ...record, resultIndex, recordId: `id-${record.recordKey}`, slots: [] }))
});
/** The axes of a vector case as the range selection reads them, by record key. */
const readAxes = (name) => new Map(readRegionAxisRecords(geometryOf(name), 0).map((record) => [record.recordKey, record.axis]));

test('a point Python names shows the display index and source base Python names', () => {
  for (const { name, records } of VECTORS) {
    for (const record of records) {
      for (const probe of record.probes) {
        const [x, y] = probe.point;
        const { position, offTrack } = axisPosition(record.axis, { x, y });
        assert.equal(Math.floor(position), probe.displayIndex, `${name} ${record.recordKey} display ${probe.displayIndex}`);
        assert.equal(sourceBaseAt(record.axis.source, probe.displayIndex), probe.sourceBase, `${name} source base`);
        assert.equal(displayIndexOfRecordOffset(record.axis.source, probe.recordOffset), probe.displayIndex, `${name} record offset`);
        if (record.axis.kind === 'circular') assert.equal(offTrack, 0, `${name}: a probe lies on the feature tracks`);
      }
    }
  }
});

test('on one circle a point lies on the tracks of the record whose sector holds it, and of no other (OV-4085)', () => {
  const records = caseRecords('circular-one-circle');
  assert.equal(new Set(records.map(({ axis }) => axis.bandInnerPx)).size, 1, 'the records share one band');
  for (const record of records) {
    for (const probe of record.probes) {
      const [x, y] = probe.point;
      const holders = records.filter((other) => axisPosition(other.axis, { x, y }).offTrack === 0).map((other) => other.recordKey);
      assert.deepEqual(holders, [record.recordKey], `${record.recordKey} display ${probe.displayIndex}`);
    }
  }
});

test('on one circle a point in the gap after a record reads as its nearer end', () => {
  const [mito, lambda] = caseRecords('circular-one-circle');
  const { axis } = mito;
  const { drawnLength } = axis.source;
  const gapBases = (lambda.axis.startAngleDeg - axis.startAngleDeg) / axis.degreesPerBp - drawnLength;
  assert.ok(gapBases > 4, 'the records are drawn apart');
  const at = (/** @type {number} */ bases) => {
    const radius = (axis.bandInnerPx + axis.bandOuterPx) / 2;
    const angle = (axis.startAngleDeg + axis.degreesPerBp * bases) * Math.PI / 180;
    return axisPosition(axis, { x: radius * Math.cos(angle), y: radius * Math.sin(angle) });
  };
  // A quarter into the gap after the last base: the last base, off the tracks.
  const late = at(drawnLength + gapBases / 4);
  assert.equal(Math.floor(late.position), drawnLength - 1);
  assert.ok(late.offTrack > 0);
  // A quarter of the gap before the first base: the first base, off the tracks.
  const early = at(-gapBases / 4);
  assert.equal(Math.floor(early.position), 0);
  assert.ok(early.offTrack > 0);
});

test('the reader takes the records of one Result and drops a record without an axis', () => {
  const geometry = geometryOf('circular-multi-record-canvas');
  assert.deepEqual(readRegionAxisRecords(geometry, 0).map((record) => record.recordKey), ['mito', 'lambda']);
  assert.deepEqual(readRegionAxisRecords(geometry, 1), []);
  // A Result generated before Python wrote the axis has none: Select region is unavailable.
  const old = { ...geometry, records: geometry.records.map(({ axis: _axis, ...rest }) => rest) };
  assert.deepEqual(readRegionAxisRecords(old, 0), []);
  assert.deepEqual(readRegionAxisRecords(null, 0), []);
  const broken = { ...geometry, records: [{ ...geometry.records[0], axis: { ...geometry.records[0].axis, source: { step: 2 } } }] };
  assert.deepEqual(readRegionAxisRecords(broken, 0), []);
  // The record's circularity is required: without it a drag could not tell whether it may cross the origin.
  const { isCircular: _circular, ...withoutCircularity } = geometry.records[0].axis.source;
  const unknownTopology = { ...geometry, records: [{ ...geometry.records[0], axis: { ...geometry.records[0].axis, source: withoutCircularity } }] };
  assert.deepEqual(readRegionAxisRecords(unknownTopology, 0), []);
});

test('a Circular drag across the display origin gives a span that wraps the source origin', () => {
  const [mito] = caseRecords('circular-display-start');
  const { axis } = mito;
  // Display start 16,000: display index 569 shows base 16,569 and 570 base 1. A drag from 560 to 580.
  const span = circularDragSpan(axis, 560.5, 20);
  assert.deepEqual(span, { start: 560, length: 21 });
  assert.deepEqual(sourceSpanOf(axis.source, span), { start: 16_560, end: 11, length: 21, wrapsOrigin: true });
  // The same arc dragged the other way gives the same span.
  assert.deepEqual(circularDragSpan(axis, 580.5, -20), span);
  // Across display index 0 (12 o'clock) on a whole record.
  assert.deepEqual(circularDragSpan(axis, 16_560.5, 20), { start: 16_560, length: 21 });
  assert.deepEqual(sourceSpanOf(axis.source, { start: 16_560, length: 21 }), { start: 15_991, end: 16_011, length: 21, wrapsOrigin: false });
});

// The origin-crossing twin (tools/twins.json): the Web says a span crosses the origin from wrapsOrigin; Python draws
// the same source span as one window across the origin (tests/test_region_drawing.py reads the same vectors).
const ORIGIN_CROSSING = JSON.parse(readFileSync(new URL('../fixtures/region_origin_crossing_vectors.json', import.meta.url), 'utf8')).cases;

test('a span crosses the origin on the Web exactly when Python draws it as one window across the origin', () => {
  assert.ok(ORIGIN_CROSSING.some(({ pythonOutcome }) => pythonOutcome === 'acrossOrigin'));
  assert.ok(ORIGIN_CROSSING.some(({ pythonOutcome }) => pythonOutcome === 'withinRecord'));
  for (const { name, axisSource, displaySpan, sourceSpan, pythonOutcome } of ORIGIN_CROSSING) {
    const source = sourceSpanOf(axisSource, displaySpan);
    assert.deepEqual(source, sourceSpan, name);
    assert.equal(source.wrapsOrigin, pythonOutcome === 'acrossOrigin', name);
  }
});

test('a whole turn selects the whole record, 1 to its length, not a span across the origin', () => {
  const [mito] = caseRecords('circular-display-start');
  const { axis } = mito;
  const whole = { start: 0, length: 16_569 };
  for (const [start, sweep] of [[10, -20_000], [4_142.5, 16_569], [100.5, -16_570]]) {
    assert.deepEqual(circularDragSpan(axis, start, sweep), whole, `from ${start}, sweep ${sweep}`);
  }
  // Display start 16,000 draws base 16,000 first; the whole record is still 1-16,569.
  assert.deepEqual(sourceSpanOf(axis.source, whole), { start: 1, end: 16_569, length: 16_569, wrapsOrigin: false });
  // Every feature lies inside it, also one that crosses the display origin or the source origin.
  assert.ok(partsInsideSpan(axis.source, whole, [{ start: 15_990, end: 16_010 }]));
  assert.ok(partsInsideSpan(axis.source, whole, [{ start: 16_560, end: 16_569 }, { start: 0, end: 9 }]));
});

test('a Circular drag on a record that is not circular, or on a crop of every base of one, stops at its ends', () => {
  for (const name of ['circular-linear-topology', 'circular-fasta-only', 'circular-whole-crop']) {
    const [record] = caseRecords(name);
    const { axis } = record;
    const length = axis.source.drawnLength;
    assert.equal(axis.source.isCircular, false, name);
    assert.equal(length, axis.source.sourceLength, `${name} draws the whole record`);
    // Clockwise through 12 o'clock: the span ends at the last base.
    const late = circularDragSpan(axis, length - 999.5, 2_000);
    assert.deepEqual(late, { start: length - 1_000, length: 1_000 }, name);
    assert.deepEqual(sourceSpanOf(axis.source, late), { start: length - 999, end: length, length: 1_000, wrapsOrigin: false }, name);
    // Counter-clockwise through 12 o'clock: the span starts at the first base.
    assert.deepEqual(circularDragSpan(axis, 500.5, -1_000), { start: 0, length: 501 }, name);
    // A whole turn is the whole record.
    assert.deepEqual(sourceSpanOf(axis.source, circularDragSpan(axis, 0.5, length + 10)), { start: 1, end: length, length, wrapsOrigin: false }, name);
  }
});

test('a Linear drag stays on its row, and a reversed crop gives its span on the source strand', () => {
  const [wrapped] = caseRecords('linear-wrap-reverse');
  // The second row shows display 20,000..39,999; a drag past its end stops at its last base.
  const start = linearRowPosition(wrapped.axis, 1, 100).position;
  const end = linearRowPosition(wrapped.axis, 1, 99_999).position;
  const span = linearDragSpan(start, end);
  assert.equal(span.start + span.length, 40_000);
  const source = sourceSpanOf(wrapped.axis.source, span);
  assert.equal(source.end, 48_502 - Math.floor(start));
  assert.equal(source.start, 48_502 - 39_999);
  assert.equal(source.wrapsOrigin, false);

  const [crop] = caseRecords('linear-two-records-crop-reverse');
  // The crop 1001-9000:rc draws 9,000 first: its first 100 drawn bases are 8,901..9,000.
  assert.deepEqual(sourceSpanOf(crop.axis.source, { start: 0, length: 100 }), { start: 8_901, end: 9_000, length: 100, wrapsOrigin: false });
});

test('a feature counts only when every part lies inside the span', () => {
  const [mito] = caseRecords('circular-display-start');
  const { source } = mito.axis;
  const span = { start: 560, length: 21 }; // source 16,560..11
  // Record bases are 0-based, end excluded: base 16,561..16,569 is [16_560, 16_569).
  assert.ok(partsInsideSpan(source, span, [{ start: 16_560, end: 16_569 }]));
  assert.ok(partsInsideSpan(source, span, [{ start: 16_565, end: 16_569 }, { start: 0, end: 5 }]));
  assert.ok(!partsInsideSpan(source, span, [{ start: 16_565, end: 16_569 }, { start: 0, end: 20 }]));
  assert.ok(!partsInsideSpan(source, span, []));
});

// OV-2718: the catalog gives a feature's parts in the input file's coordinates; on a cropped or reverse-complemented
// record they are not the drawn record's own bases.
test('a feature of a cropped, reverse-complemented record counts where its source bases are drawn', () => {
  const [crop] = caseRecords('linear-two-records-crop-reverse');
  const { source } = crop.axis;
  // The crop 1001-9000:rc draws 9,000 first: bases 8,901..9,000, [8_900, 9_000), are display 0..99.
  assert.ok(partsInsideSpan(source, { start: 0, length: 100 }, [{ start: 8_900, end: 9_000 }]));
  assert.ok(!partsInsideSpan(source, { start: 0, length: 100 }, [{ start: 8_899, end: 9_000 }]));
  assert.ok(partsInsideSpan(source, { start: 7_900, length: 100 }, [{ start: 1_000, end: 1_100 }]));
  assert.equal(featureMidpoint(readAxes('linear-two-records-crop-reverse').get(crop.recordKey), { start: 8_900, end: 9_000 }), 50);
});

test('the band covers the span on the feature tracks', () => {
  const [lambda] = caseRecords('linear-single');
  const row = lambda.axis.rows[0];
  const path = regionBandPath(lambda.axis, { start: 0, length: 48_502 });
  assert.equal(path, `M ${row.xStartPx} ${row.bandTopPx} h ${row.xEndPx - row.xStartPx} V ${row.bandBottomPx} H ${row.xStartPx} Z`);
  const [wrapped] = caseRecords('linear-wrap-reverse');
  // A span on the second row draws only there.
  assert.equal(regionBandPath(wrapped.axis, { start: 20_100, length: 50 }).split('M').length - 1, 1);
  const [mito] = caseRecords('circular-display-start');
  assert.match(regionBandPath(mito.axis, { start: 0, length: 100 }), /^M .* A .* L .* A .* Z$/);
});

test('a Shift+click range runs clockwise on a Circular record that may cross its origin and between the two features elsewhere (OV-2481, OV-4228)', () => {
  const [axis] = readAxes('circular-display-start').values();
  const middle = (feature) => featureMidpoint(axis, feature);
  // Four features on one arc, the second on the other strand: the range from the first to the third holds the second.
  const [f1, f2, f3, f4] = [[100, 300], [400, 600], [700, 900], [1_000, 1_200]].map(([start, end]) => middle({ start, end }));
  assert.deepEqual([f1, f2, f3, f4].map((position) => onTheWay(axis, f1, f3, position)), [true, true, true, false]);
  // Clockwise past the display origin, and the way back the other way round.
  const late = middle({ start: 16_400, end: 16_500 });
  assert.equal(onTheWay(axis, late, f2, f1), true);
  assert.equal(onTheWay(axis, late, f2, f4), false);
  assert.equal(onTheWay(axis, f2, late, f4), true);
  assert.equal(onTheWay(axis, f2, late, f1), false);
  const [lambda] = caseRecords('linear-single');
  assert.deepEqual([10, 50, 90].map((position) => onTheWay(lambda.axis, 80, 20, position)), [false, true, false]);
  // On a Circular record whose spans may not cross its origin, the range runs between the two features, as a drag
  // stops at the record's ends (OV-4228).
  for (const name of ['circular-linear-topology', 'circular-fasta-only', 'circular-whole-crop']) {
    const [{ axis: ends }] = caseRecords(name);
    const length = ends.source.drawnLength;
    const picked = [100, length / 2, length - 100].map((position) => onTheWay(ends, length - 200, 200, position));
    assert.deepEqual(picked, [false, true, false], name);
  }
});

// OV-4229, OV-4230: Python owns where a drawing draws a feature of several parts (its blocks and connector lines),
// and writes the middle into the axis of each drawn unit (`drawnMiddles`, by stable feature id). The shared vectors
// give every feature of a 3,000 bp circular record in whole, reverse-complemented, started, windowed and cropped
// views of both modes, with the middle Python draws it at (`expectedMidpoint`).
const FEATURE_CASES = VECTORS.filter(({ records }) => records.some((record) => Array.isArray(record.features)));

test('every feature of the shared vectors has its middle where Python draws it (OV-4229, OV-4230)', () => {
  assert.ok(FEATURE_CASES.length >= 14);
  for (const { name, records } of FEATURE_CASES) {
    const axes = readAxes(name);
    for (const record of records.filter(({ features }) => Array.isArray(features))) {
      const axis = axes.get(record.recordKey);
      assert.ok(axis, `${name}: the reader reads the axis`);
      for (const feature of record.features) {
        assert.equal(featureMidpoint(axis, feature), feature.expectedMidpoint, `${name} ${feature.tag}`);
      }
    }
  }
});

/**
 * The tags of the features a Shift+click range from `from` to `to` selects, as the range selection orders them
 * (`gbdraw/web/js/app/feature-selection.js`: each feature at its middle, those on the way between the two).
 * @param {string} name
 * @param {string} from
 * @param {string} to
 */
const rangeTags = (name, from, to) => {
  const [record] = caseRecords(name);
  const axis = readAxes(name).get(record.recordKey);
  const placed = record.features.flatMap((feature) => {
    const position = featureMidpoint(axis, feature);
    return position === null ? [] : [{ tag: feature.tag, position }];
  });
  const at = (tag) => placed.find((entry) => entry.tag === tag)?.position;
  return placed.filter(({ position }) => onTheWay(axis, at(from), at(to), position)).map(({ tag }) => tag).sort();
};

test('a Shift+click range on a reverse-complemented window over the origin holds the features drawn between (OV-4229)', () => {
  // rec:2601-400:origin:rc draws base 400 first: early (201..300) at display 150, the joins over the source origin at
  // 400 (Python draws join(2901..3000,1..100) as one block there), late (2701..2800) at 650.
  const between = ['early', 'ends', 'late', 'overOrigin', 'overOriginMinus'];
  for (const name of ['features-circular-window-rc', 'features-linear-window-rc']) {
    assert.deepEqual(rangeTags(name, 'early', 'late'), between, `${name} early to late`);
    assert.deepEqual(rangeTags(name, 'late', 'early'), between, `${name} late to early`);
  }
});

test('a Shift+click range on a whole circular record holds a minus-strand spliced feature where a drag over it does (OV-4230)', () => {
  // complement(join(1501..1600,1701..1800)) draws 1,501..1,800 with its line: middle 1,650, between splicedPlus
  // (1,001..1,300) and threePartMinus (1,851..1,980), not round the record from its first written part.
  const name = 'features-circular-whole';
  const [record] = caseRecords(name);
  const axis = readAxes(name).get(record.recordKey);
  const row = (tag) => record.features.find((feature) => feature.tag === tag);
  const from = featureMidpoint(axis, row('splicedPlus'));
  const to = featureMidpoint(axis, row('threePartMinus'));
  assert.ok(partsInsideSpan(axis.source, { start: from, length: to - from }, featureParts(row('splicedMinus'))));
  assert.ok(rangeTags(name, 'splicedPlus', 'threePartMinus').includes('splicedMinus'));
  // Clockwise the other way round, from 1,915 past the origin to 1,150, the range leaves it out, as a drag does.
  assert.ok(!partsInsideSpan(axis.source, { start: to, length: 3_000 - (to - from) }, featureParts(row('splicedMinus'))));
  assert.ok(!rangeTags(name, 'threePartMinus', 'splicedPlus').includes('splicedMinus'));
});

// A 3,000 bp circular record drawn on its own circle, its axis read by the reader the range selection uses.
/**
 * @param {{ anchorBase?: number, recordBase?: number, step?: 1 | -1, drawnMiddles?: unknown, kind?: 'circular' | 'linear' }} [options]
 */
const joinAxis = ({ anchorBase = 1, recordBase = 1, step = 1, drawnMiddles, kind = 'circular' } = {}) => {
  const source = { anchorBase, recordBase, step, sourceLength: 3_000, drawnLength: 3_000, isCircular: true };
  const drawn = kind === 'circular'
    ? { kind, radiusPx: 100, bandInnerPx: 90, bandOuterPx: 110, startAngleDeg: -90, degreesPerBp: 0.12, source }
    : { kind, rows: [{ xStartPx: 0, xEndPx: 300, yPx: 0, bandTopPx: -10, bandBottomPx: 10, displayStart: 0, displayEnd: 3_000 }], source };
  const axis = { ...drawn, ...(drawnMiddles === undefined ? {} : { drawnMiddles }) };
  const records = readRegionAxisRecords({ records: [{ resultIndex: 0, recordIndex: 0, recordKey: 'rec', axis }] }, 0);
  return records.length ? records[0].axis : null;
};
/** @param {string} id @param {[number, number][]} parts */
const joinRow = (id, parts) => ({ stable_feature_id: id, location_parts: parts.map(([start, end]) => ({ start, end })) });
const ENDS = joinRow('ends', [[0, 300], [2_700, 3_000]]);

test('a feature of several parts has the middle its drawn unit lists, in either mode (OV-3865, OV-4230)', () => {
  for (const kind of /** @type {const} */ (['circular', 'linear'])) {
    const axis = joinAxis({ kind, drawnMiddles: { ends: 0, spliced: 1_650.5 } });
    assert.equal(featureMidpoint(axis, ENDS), 0, kind);
    assert.equal(featureMidpoint(axis, joinRow('spliced', [[1_700, 1_800], [1_500, 1_600]])), 1_650.5, kind);
    // The identity is the stable feature id: a row of several parts without one, or one the unit does not list (a
    // Result a development build wrote before Python wrote the middles), has no middle and no place in a range.
    assert.equal(featureMidpoint(axis, { location_parts: ENDS.location_parts }), null, kind);
    assert.equal(featureMidpoint(axis, joinRow('other', [[0, 10], [100, 110]])), null, kind);
    // A feature of one part has its middle at the middle of that part, listed or not.
    assert.equal(featureMidpoint(axis, joinRow('one', [[1_400, 1_600]])), 1_500, kind);
    assert.equal(featureMidpoint(axis, { start: 2_950, end: 3_050 }), 0, kind);
  }
  // A unit with no feature of several parts writes no middles.
  const none = joinAxis();
  assert.deepEqual(none?.drawnMiddles, new Map());
  assert.equal(featureMidpoint(none, ENDS), null);
});

test('middles that are not stable feature ids at positions on the record are no axis Python wrote (OV-4230)', () => {
  for (const drawnMiddles of [[0], 'ends', null, { '': 0 }, { ends: '0' }, { ends: Number.NaN }, { ends: -0.5 }, { ends: 3_000 }]) {
    assert.equal(joinAxis({ drawnMiddles }), null, JSON.stringify(drawnMiddles));
    assert.equal(joinAxis({ drawnMiddles, kind: 'linear' }), null, `linear ${JSON.stringify(drawnMiddles)}`);
  }
  assert.ok(joinAxis({ drawnMiddles: { ends: 2_999.5 } }));
});

test('a Shift+click range across the origin holds a join drawn there and leaves one drawn round the record (OV-3865)', () => {
  const axis = joinAxis({ drawnMiddles: { ends: 0 } });
  const before = featureMidpoint(axis, { start: 2_500, end: 2_600 });
  const after = featureMidpoint(axis, { start: 400, end: 500 });
  const middle = featureMidpoint(axis, { start: 1_400, end: 1_600 });
  // From base 2,501 clockwise to base 401: the join over the origin lies on the way, the feature at 1,401 does not.
  assert.equal(onTheWay(axis, before, after, featureMidpoint(axis, ENDS)), true);
  assert.equal(onTheWay(axis, before, after, middle), false);
  // The other way round, from base 401 to base 2,501, holds the middle feature and not the join.
  assert.equal(onTheWay(axis, after, before, featureMidpoint(axis, ENDS)), false);
  assert.equal(onTheWay(axis, after, before, middle), true);
  // A join drawn round the record (on a circle it shares, its line along the whole arc) lies at its line's middle.
  const round = joinAxis({ drawnMiddles: { ends: 1_500 } });
  assert.equal(onTheWay(round, before, after, featureMidpoint(round, ENDS)), false);
});
