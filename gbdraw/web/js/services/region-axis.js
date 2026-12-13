// @ts-check
// Select region: from a point on a drawn record to the bases it shows. Python
// writes each record's axis into its track-slot geometry
// (`gbdraw/render/track_slot_metadata.py`, `axis`); this module only reads it.
// Points are in the frame of the record's drawn group (`regionAxisFrame`):
// the Circular centre is (0, 0), a Linear row starts at x 0 on its axis line.
import { ANNOTATION_SELECTOR } from './drawn-groups.js';
import { numberText, t } from '../utils/i18n.js';

/**
 * Which source base a drawn base shows. Display index `i` (0 to `drawnLength - 1` along the axis) shows source base
 * `(anchorBase - 1 + step * i) mod sourceLength + 1`; the record's own base `k` (its feature coordinates, 0-based)
 * is source base `(recordBase - 1 + step * k) mod sourceLength + 1`. `isCircular` says whether a span may cross the
 * record's origin (Python's `spans_may_cross_origin`: a circular record with no region applied, the annotation
 * resolver's rule; such a record draws every base); a drag crosses display index 0 only there.
 * @typedef {object} AxisSourceMap
 * @property {number} anchorBase
 * @property {number} recordBase
 * @property {1 | -1} step
 * @property {number} sourceLength
 * @property {number} drawnLength
 * @property {boolean} isCircular
 */

/**
 * @typedef {object} CircularAxisGeometry
 * @property {'circular'} kind
 * @property {number} radiusPx
 * @property {number} bandInnerPx
 * @property {number} bandOuterPx
 * @property {number} startAngleDeg The angle of display index 0, in SVG degrees (clockwise from +x).
 * @property {number} degreesPerBp
 * @property {AxisSourceMap} source
 * @property {readonly string[]} originJoins The stable feature ids (the catalog's `stable_feature_id`) of the features
 *   this drawn unit draws as one block over the record's origin: Python's decision for the unit (`origin_join_order`,
 *   where its drawing meets at the origin). Empty for a Result saved before Python wrote the list (OV-3865).
 */

/**
 * @typedef {object} LinearAxisRow
 * @property {number} xStartPx
 * @property {number} xEndPx
 * @property {number} yPx
 * @property {number} bandTopPx
 * @property {number} bandBottomPx
 * @property {number} displayStart
 * @property {number} displayEnd Exclusive.
 */

/**
 * @typedef {object} LinearAxisGeometry
 * @property {'linear'} kind
 * @property {LinearAxisRow[]} rows
 * @property {AxisSourceMap} source
 */

/** @typedef {CircularAxisGeometry | LinearAxisGeometry} RegionAxis */

/**
 * One drawn record that a region can be selected on: a record drawn whole or in one window, or one window of a record
 * drawn in several. Each window of such a record names the record's key and its window index (D-01), so a drawn unit
 * is found by `recordKey` and `windowIndex`, never by its place in the Result.
 * @typedef {object} RegionAxisRecord
 * @property {number} resultIndex
 * @property {number} recordIndex The drawn unit's index in the Result.
 * @property {string} recordKey The key of the request record the unit draws.
 * @property {number | null} windowIndex The unit's window of a record drawn in several; null for any other unit.
 * @property {string} recordId
 * @property {RegionAxis} axis
 */

/**
 * A run of drawn bases: `length` bases from display index `start`, forward along the axis (clockwise on a circle,
 * where it may pass display index 0 on a whole record).
 * @typedef {{ start: number, length: number }} DisplaySpan
 */

/**
 * A span in the input file's coordinates, 1-based with both ends included; `start > end` when it crosses the origin.
 * @typedef {{ start: number, end: number, length: number, wrapsOrigin: boolean }} SourceSpan
 */

/**
 * A selected span, as the Region popup holds it: which record of which Result (its window, of a record drawn in
 * several), the drawn bases, and their source coordinates.
 * @typedef {object} RegionSelection
 * @property {'region'} kind
 * @property {number} resultIndex
 * @property {number} recordIndex
 * @property {string} recordKey
 * @property {number | null} windowIndex
 * @property {string} recordId
 * @property {DisplaySpan} span
 * @property {SourceSpan} source
 */

/** @typedef {{ x: number, y: number }} FramePoint */
/**
 * Where a point lies on a record's axis: `position` in bases from display index 0, `row` the Linear row, and `offTrack`
 * how far the point lies from the record's feature tracks, in frame units (0 on them).
 * @typedef {{ position: number, row: number, offTrack: number }} AxisPosition
 */
/** @typedef {{ start: number, end: number }} RecordPart A feature part in the input file's coordinates (the catalog's `location_parts`), 0-based, end excluded. */

/**
 * A drawn feature of the feature catalog as the converter reads it: its record key, the drawn unit it lies in, and its
 * parts in the input file's coordinates (fields of a row of `extractedFeatures`, an `ExtractedFeature`, read by name).
 * @typedef {object} RegionFeatureRow
 * @property {unknown} [svg_id]
 * @property {unknown} [stable_feature_id] The feature's identity in its record's axis (`originJoins`).
 * @property {unknown} [record_key]
 * @property {unknown} [drawn_record_index] The unit's index in the Result, as `RegionAxisRecord.recordIndex`.
 * @property {unknown} [start]
 * @property {unknown} [end]
 * @property {unknown} [location_parts]
 */

/** @param {unknown} value @returns {value is Record<string, unknown>} */
const isObject = (value) => Boolean(value) && typeof value === 'object' && !Array.isArray(value);
/** @param {unknown} value @returns {value is number} */
const finite = (value) => typeof value === 'number' && Number.isFinite(value);
/** @param {unknown} value @returns {value is number} */
const whole = (value) => Number.isSafeInteger(value);
/** @param {number} value @param {number} modulus */
const mod = (value, modulus) => ((value % modulus) + modulus) % modulus;

/** @param {unknown} value @returns {AxisSourceMap | null} */
const readSource = (value) => {
  if (!isObject(value)) return null;
  const { anchorBase, recordBase, step, sourceLength, drawnLength, isCircular } = value;
  if (!whole(sourceLength) || sourceLength < 1 || !whole(drawnLength) || drawnLength < 1 || drawnLength > sourceLength) {
    return null;
  }
  if (!whole(anchorBase) || !whole(recordBase) || anchorBase < 1 || recordBase < 1) return null;
  if (anchorBase > sourceLength || recordBase > sourceLength || (step !== 1 && step !== -1)) return null;
  if (typeof isCircular !== 'boolean') return null;
  return { anchorBase, recordBase, step, sourceLength, drawnLength, isCircular };
};

/** @param {unknown} value @returns {LinearAxisRow | null} */
const readRow = (value) => {
  if (!isObject(value)) return null;
  const { xStartPx, xEndPx, yPx, bandTopPx, bandBottomPx, displayStart, displayEnd } = value;
  if (![xStartPx, xEndPx, yPx, bandTopPx, bandBottomPx].every(finite)) return null;
  if (!whole(displayStart) || !whole(displayEnd) || displayStart < 0 || displayEnd <= displayStart) return null;
  return /** @type {LinearAxisRow} */ ({ xStartPx, xEndPx, yPx, bandTopPx, bandBottomPx, displayStart, displayEnd });
};

/**
 * The stable feature ids of the features a drawn unit joins over its origin; none when Python did not write the
 * list (a Result saved before it did reads every join as written until its next Generate), null when the list is not
 * one of ids.
 * @param {unknown} value
 * @returns {string[] | null}
 */
const readOriginJoins = (value) => {
  if (value === undefined) return [];
  if (!Array.isArray(value) || !value.every((id) => typeof id === 'string' && id)) return null;
  return [...value];
};

/** @param {unknown} value @returns {RegionAxis | null} */
const readAxis = (value) => {
  if (!isObject(value)) return null;
  const source = readSource(value.source);
  if (!source) return null;
  if (value.kind === 'circular') {
    const { radiusPx, bandInnerPx, bandOuterPx, startAngleDeg, degreesPerBp } = value;
    if (![radiusPx, bandInnerPx, bandOuterPx, startAngleDeg, degreesPerBp].every(finite)) return null;
    const originJoins = readOriginJoins(value.originJoins);
    if (!originJoins) return null;
    return /** @type {CircularAxisGeometry} */ ({
      kind: 'circular', radiusPx, bandInnerPx, bandOuterPx, startAngleDeg, degreesPerBp, source, originJoins
    });
  }
  if (value.kind !== 'linear' || !Array.isArray(value.rows) || value.rows.length === 0) return null;
  const rows = value.rows.map(readRow);
  if (rows.some((row) => row === null)) return null;
  return { kind: 'linear', rows: /** @type {LinearAxisRow[]} */ (rows), source };
};

/**
 * The records of one Result whose axis Python wrote; empty for a Result generated before it did (then Select region
 * cannot be used until the next Generate).
 * @param {unknown} trackSlotGeometry The run metadata `trackSlotGeometry` of the shown drawing.
 * @param {number} resultIndex
 * @returns {RegionAxisRecord[]}
 */
export const readRegionAxisRecords = (trackSlotGeometry, resultIndex) => {
  if (!isObject(trackSlotGeometry) || !Array.isArray(trackSlotGeometry.records)) return [];
  /** @type {RegionAxisRecord[]} */
  const records = [];
  for (const record of trackSlotGeometry.records) {
    if (!isObject(record) || record.resultIndex !== resultIndex) continue;
    const axis = readAxis(record.axis);
    const { recordIndex, recordKey, recordId, windowIndex } = record;
    if (!axis || !whole(recordIndex) || typeof recordKey !== 'string' || !recordKey) continue;
    // Python writes `windowIndex` only on the windows of a record drawn in several.
    if (windowIndex !== undefined && !(whole(windowIndex) && windowIndex >= 0)) continue;
    records.push({
      resultIndex, recordIndex, recordKey, windowIndex: windowIndex ?? null,
      recordId: typeof recordId === 'string' ? recordId : '', axis
    });
  }
  return records;
};

/**
 * The records of the shown Result whose axis Python wrote: the Result the preview shows of the shown drawing.
 * @param {{ trackSlotResolvedGeometry: { value: unknown }, selectedResultIndex: { value: unknown } }} shown
 * @returns {RegionAxisRecord[]}
 */
export const shownAxisRecords = ({ trackSlotResolvedGeometry, selectedResultIndex }) => (
  readRegionAxisRecords(trackSlotResolvedGeometry.value, Number(selectedResultIndex.value) || 0)
);

/**
 * The drawn group whose frame a record's axis is in: the innermost group of the record that is not one of its parts
 * (a definition, or a drawn annotation, OV-2482). Null when the Result does not draw the record.
 * @param {ParentNode} root The Result's SVG root.
 * @param {number} recordIndex
 * @returns {SVGGraphicsElement | null}
 */
export const regionAxisFrame = (root, recordIndex) => {
  const groups = Array.from(root.querySelectorAll(
    `g[data-gbdraw-record-index="${recordIndex}"]:not([data-gbdraw-role]):not(${ANNOTATION_SELECTOR})`
  ));
  const innermost = groups.filter((group) => !groups.some((other) => other !== group && group.contains(other)));
  return innermost.length === 1 ? /** @type {SVGGraphicsElement} */ (innermost[0]) : null;
};

/**
 * A screen point in a record frame's coordinates, and the frame's screen scale.
 * @param {SVGGraphicsElement} frame @param {number} clientX @param {number} clientY
 * @returns {{ point: FramePoint, scale: number } | null}
 */
export const framePoint = (frame, clientX, clientY) => {
  const matrix = frame.getScreenCTM();
  if (!matrix) return null;
  const point = new DOMPoint(clientX, clientY).matrixTransform(matrix.inverse());
  return { point: { x: point.x, y: point.y }, scale: Math.hypot(matrix.a, matrix.b) || 1 };
};

/** The SVG angle of a Circular display position (bases from display index 0). @param {CircularAxisGeometry} axis @param {number} position */
const circularAngleDeg = (axis, position) => axis.startAngleDeg + axis.degreesPerBp * position;

/**
 * Where a point lies on a Circular record's circle: `along` is the bases turned from display index 0 to the point
 * (modulo the circle's `turn`, the bases of a whole turn); `position` is the record's base there. A record that shares
 * its circle with other records holds only the sector its bases span (`startAngleDeg` plus `degreesPerBp` per base);
 * a point outside the sector reads as the sector's nearer end. `offTrack` is how far the point lies from the record's
 * feature tracks, in frame units (0 on them).
 * @param {CircularAxisGeometry} axis
 * @param {FramePoint} point
 */
const circularPlace = (axis, point) => {
  const { drawnLength } = axis.source;
  const radius = Math.hypot(point.x, point.y);
  const angle = Math.atan2(point.y, point.x) * 180 / Math.PI;
  const turn = 360 / Math.abs(axis.degreesPerBp);
  const along = mod((angle - axis.startAngleDeg) / axis.degreesPerBp, turn);
  // Bases of the circle past the record's last base (and before its first): none on a record drawn whole.
  const past = Math.max(along - drawnLength, 0);
  const before = along > drawnLength ? turn - along : 0;
  const arcPerBp = Math.abs(axis.degreesPerBp) * Math.PI / 180 * radius;
  return {
    turn,
    along,
    position: before < past ? 0 : Math.min(along, drawnLength - 1e-9),
    offTrack: Math.max(axis.bandInnerPx - radius, radius - axis.bandOuterPx, Math.min(past, before) * arcPerBp, 0)
  };
};

/**
 * Where a point lies along the axis (a fraction inside a base). A Circular record that shares its circle holds only
 * its own sector (`circularPlace`).
 * @param {RegionAxis} axis
 * @param {FramePoint} point
 * @returns {AxisPosition}
 */
export const axisPosition = (axis, point) => {
  if (axis.kind === 'circular') {
    const { position, offTrack } = circularPlace(axis, point);
    return { position, row: 0, offTrack };
  }
  const nearest = axis.rows.reduce((best, row, index) => {
    const distance = Math.max(row.bandTopPx - point.y, point.y - row.bandBottomPx, 0);
    return distance < best.distance ? { index, distance } : best;
  }, { index: 0, distance: Infinity });
  return { ...linearRowPosition(axis, nearest.index, point.x), offTrack: Math.max(nearest.distance, linearOffRow(axis, nearest.index, point.x)) };
};

/**
 * The bases a Circular drag turns when the pointer moves from `from` to `to`: its direction is the way the pointer
 * turned around the circle (the shorter way round the whole turn), its size the record's bases passed that way. A
 * pass through the circle outside a shared record's sector passes no bases, so a circular record crosses its origin
 * there.
 * @param {CircularAxisGeometry} axis
 * @param {FramePoint} from
 * @param {FramePoint} to
 */
export const circularDragStep = (axis, from, to) => {
  const { drawnLength } = axis.source;
  const start = circularPlace(axis, from);
  const end = circularPlace(axis, to);
  const turned = mod(end.along - start.along + start.turn / 2, start.turn) - start.turn / 2;
  return turned >= 0 ? mod(end.position - start.position, drawnLength) : -mod(start.position - end.position, drawnLength);
};

/** How far `x` lies beyond a Linear row's ends, in frame units (0 on the row). @param {LinearAxisGeometry} axis @param {number} row @param {number} x */
const linearOffRow = (axis, row, x) => {
  const { xStartPx, xEndPx } = axis.rows[row];
  return Math.max(Math.min(xStartPx, xEndPx) - x, x - Math.max(xStartPx, xEndPx), 0);
};

/**
 * A Linear position on one row, clamped to the row's bases (a drag stays on the row it started on).
 * @param {LinearAxisGeometry} axis
 * @param {number} row
 * @param {number} x
 * @returns {{ position: number, row: number }}
 */
export const linearRowPosition = (axis, row, x) => {
  const { xStartPx, xEndPx, displayStart, displayEnd } = axis.rows[row];
  const fraction = xEndPx === xStartPx ? 0 : (x - xStartPx) / (xEndPx - xStartPx);
  const position = displayStart + fraction * (displayEnd - displayStart);
  return { position: Math.min(Math.max(position, displayStart), displayEnd - 1e-9), row };
};

/**
 * The span of a Circular drag that started at `start` and has turned `sweep` bases (negative counter-clockwise).
 * It crosses display index 0 only where Python says a span may cross the origin (`isCircular`); on any other record
 * it stops at the record's ends. A whole turn or more is the whole record.
 * @param {CircularAxisGeometry} axis
 * @param {number} start
 * @param {number} sweep
 * @returns {DisplaySpan}
 */
export const circularDragSpan = (axis, start, sweep) => {
  const { drawnLength } = axis.source;
  const from = Math.floor(start);
  if (Math.abs(sweep) >= drawnLength) return { start: 0, length: drawnLength };
  const to = Math.floor(start + sweep);
  if (!axis.source.isCircular) {
    const low = Math.max(0, Math.min(from, to));
    const high = Math.min(drawnLength - 1, Math.max(from, to));
    return { start: low, length: high - low + 1 };
  }
  return sweep >= 0
    ? { start: from, length: mod(to - from, drawnLength) + 1 }
    : { start: mod(to, drawnLength), length: mod(from - to, drawnLength) + 1 };
};

/**
 * The span between two positions on one Linear row.
 * @param {number} start
 * @param {number} end
 * @returns {DisplaySpan}
 */
export const linearDragSpan = (start, end) => {
  const low = Math.floor(Math.min(start, end));
  return { start: low, length: Math.floor(Math.max(start, end)) - low + 1 };
};

/** @param {AxisSourceMap} source @param {number} index */
const displaySourceBase = (source, index) => mod(source.anchorBase - 1 + source.step * index, source.sourceLength) + 1;

/**
 * The source base a display index shows.
 * @param {AxisSourceMap} source
 * @param {number} index
 */
export const sourceBaseAt = (source, index) => displaySourceBase(source, mod(index, source.sourceLength));

/**
 * A display span in the input file's coordinates: on the source strand, so a reverse-complemented record gives the
 * same span as the forward one.
 * @param {AxisSourceMap} source
 * @param {DisplaySpan} span
 * @returns {SourceSpan}
 */
export const sourceSpanOf = (source, span) => {
  if (span.length >= source.sourceLength) return { start: 1, end: source.sourceLength, length: source.sourceLength, wrapsOrigin: false };
  const first = sourceBaseAt(source, span.start);
  const last = sourceBaseAt(source, span.start + span.length - 1);
  const [start, end] = source.step === 1 ? [first, last] : [last, first];
  return { start, end, length: span.length, wrapsOrigin: start > end };
};

/**
 * The display index of the record's own base `offset` (0-based, as its feature coordinates count).
 * @param {AxisSourceMap} source
 * @param {number} offset
 */
export const displayIndexOfRecordOffset = (source, offset) => mod(
  offset + source.step * (source.recordBase - source.anchorBase),
  source.sourceLength
);

/**
 * The display index of the first drawn base of a feature part given in the input file's coordinates (OV-2718): the
 * part's first base, or its last on a reverse-complemented record, as the drawn record's own base.
 * @param {AxisSourceMap} source
 * @param {RecordPart} part
 */
const displayIndexOfPart = (source, { start, end }) => displayIndexOfRecordOffset(
  source, source.step === 1 ? mod(start - (source.recordBase - 1), source.sourceLength) : mod(source.recordBase - end, source.sourceLength)
);

/**
 * Whether every part of a feature lies inside a display span.
 * @param {AxisSourceMap} source
 * @param {DisplaySpan} span
 * @param {readonly RecordPart[]} parts
 */
export const partsInsideSpan = (source, span, parts) => parts.length > 0 && parts.every(({ start, end }) => {
  const length = end - start;
  if (!(length > 0)) return false;
  if (span.length >= source.sourceLength) return true;
  const offset = mod(displayIndexOfPart(source, { start, end }) - span.start, source.sourceLength);
  return offset + length <= span.length;
});

/**
 * The display position of the middle of a feature's parts as the record is drawn, in bases. On an axis whose spans
 * may not cross display index 0 (`isCircular` false) every part lies in the drawn record and each connector line
 * runs between two parts, so the drawing runs from the parts' smallest drawn position to their largest, whatever
 * order the parts are written in (a reverse-complemented record draws them in the other order, and the catalog
 * splits a part over the source origin into its two pieces in source order, OV-4229). On an axis whose spans may
 * cross it, the middle runs from the first part as written to the last along the axis, or, for parts drawn as one
 * block (`oneBlock`), lies at the middle of that block.
 * @param {AxisSourceMap} source
 * @param {readonly RecordPart[]} parts
 * @param {boolean} [oneBlock] Whether the drawing joins the parts into one block (the axis's `originJoins`).
 * @returns {number | null}
 */
export const partsMidpoint = (source, parts, oneBlock = false) => {
  if (parts.length === 0) return null;
  const starts = parts.map((part) => displayIndexOfPart(source, part));
  if (!source.isCircular) {
    const ends = parts.map(({ start, end }, index) => starts[index] + (end - start));
    return (Math.min(...starts) + Math.max(...ends)) / 2;
  }
  // Each part's extent along the axis measured from the start `first`.
  /** @param {number} first */
  const reachFrom = (first) => Math.max(
    ...parts.map(({ start, end }, index) => mod(starts[index] - first, source.sourceLength) + (end - start))
  );
  // One drawn block is the shortest run along the axis that holds every part: it starts where one part does.
  const first = oneBlock ? starts.reduce((best, start) => (reachFrom(start) < reachFrom(best) ? start : best)) : starts[0];
  return mod(first + reachFrom(first) / 2, source.sourceLength);
};

/**
 * The display position of the middle of a feature as its record's drawn unit draws it, in bases (OV-3865): a feature
 * the unit lists as joined over its origin (`originJoins`, by its stable feature id) has its middle at the middle of
 * that block. A Linear axis lists none.
 * @param {RegionAxis} axis
 * @param {RegionFeatureRow} feature
 * @returns {number | null}
 */
export const featureMidpoint = (axis, feature) => {
  const id = feature.stable_feature_id;
  const joined = axis.kind === 'circular' && typeof id === 'string' && axis.originJoins.includes(id);
  return partsMidpoint(axis.source, featureParts(feature), joined);
};

/**
 * The parts of a feature in the input file's coordinates.
 * @param {RegionFeatureRow} feature
 * @returns {RecordPart[]}
 */
export const featureParts = (feature) => {
  const listed = Array.isArray(feature.location_parts) && feature.location_parts.length ? feature.location_parts : [feature];
  return listed.flatMap((/** @type {{ start?: unknown, end?: unknown }} */ part) => {
    const start = Number(part?.start);
    const end = Number(part?.end);
    return Number.isSafeInteger(start) && Number.isSafeInteger(end) && end > start ? [{ start, end }] : [];
  });
};

/**
 * Whether display position `position` lies on the way from `from` to `to`: clockwise, as its bases are drawn, on a
 * Circular record whose spans may cross its origin (`isCircular`), and between the two on any other record, as a
 * drag stops at its ends (`circularDragSpan`).
 * @param {RegionAxis} axis
 * @param {number} from
 * @param {number} to
 * @param {number} position
 */
export const onTheWay = (axis, from, to, position) => (axis.kind === 'circular' && axis.source.isCircular
  ? mod(position - from, axis.source.sourceLength) <= mod(to - from, axis.source.sourceLength)
  : position >= Math.min(from, to) && position <= Math.max(from, to));

/** @param {number} value */
const fixed = (value) => Number(value.toFixed(3));

/**
 * The path of a selected span on the record's feature tracks, in the record's frame.
 * @param {RegionAxis} axis
 * @param {DisplaySpan} span
 * @returns {string}
 */
export const regionBandPath = (axis, span) => {
  if (axis.kind === 'circular') {
    const inner = axis.bandInnerPx;
    const outer = axis.bandOuterPx;
    if (span.length >= axis.source.drawnLength) {
      const ring = (/** @type {number} */ radius, /** @type {0 | 1} */ sweep) => (
        `M ${fixed(radius)} 0 A ${fixed(radius)} ${fixed(radius)} 0 1 ${sweep} ${fixed(-radius)} 0 `
        + `A ${fixed(radius)} ${fixed(radius)} 0 1 ${sweep} ${fixed(radius)} 0 Z`
      );
      return `${ring(outer, 1)} ${ring(inner, 0)}`;
    }
    const from = circularAngleDeg(axis, span.start) * Math.PI / 180;
    const to = circularAngleDeg(axis, span.start + span.length) * Math.PI / 180;
    const large = Math.abs(axis.degreesPerBp * span.length) > 180 ? 1 : 0;
    const sweep = axis.degreesPerBp > 0 ? 1 : 0;
    const point = (/** @type {number} */ radius, /** @type {number} */ angle) => `${fixed(radius * Math.cos(angle))} ${fixed(radius * Math.sin(angle))}`;
    return `M ${point(outer, from)} A ${fixed(outer)} ${fixed(outer)} 0 ${large} ${sweep} ${point(outer, to)} `
      + `L ${point(inner, to)} A ${fixed(inner)} ${fixed(inner)} 0 ${large} ${1 - sweep} ${point(inner, from)} Z`;
  }
  return axis.rows.flatMap((row) => {
    const start = Math.max(span.start, row.displayStart);
    const end = Math.min(span.start + span.length, row.displayEnd);
    if (end <= start) return [];
    const perBase = (row.xEndPx - row.xStartPx) / (row.displayEnd - row.displayStart);
    const x0 = row.xStartPx + perBase * (start - row.displayStart);
    const x1 = row.xStartPx + perBase * (end - row.displayStart);
    const left = Math.min(x0, x1);
    return [`M ${fixed(left)} ${fixed(row.bandTopPx)} h ${fixed(Math.abs(x1 - x0))} V ${fixed(row.bandBottomPx)} H ${fixed(left)} Z`];
  }).join(' ');
};

/**
 * The numbers of a source span as the UI shows them.
 * @param {SourceSpan} source
 */
export const regionSpanText = (source) => ({
  start: numberText(source.start), end: numberText(source.end), length: numberText(source.length)
});

/**
 * The Region popup's heading, from the selection alone: "Region", the record, and "start-end (N bp)".
 * @param {RegionSelection} selection
 */
export const regionSelectionHeading = (selection) => ({
  title: t('Region'),
  subtitle: selection.recordId || selection.recordKey,
  span: t('{start}-{end} ({length} bp)', regionSpanText(selection.source))
});
