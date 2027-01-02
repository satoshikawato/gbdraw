// @ts-check
import { CANONICAL_REQUEST_DESCRIPTION } from '../contracts/request-shape.generated.js';
import { MODE_PROFILE_DATA } from '../mode-profiles.generated.js';
import { numberText, t, thenText, tx } from '../utils/i18n.js';
/** @import { CanonicalRegionAnnotation } from '../contracts/request.generated.js' */
/** @import { LiteralShape, ObjectShape } from '../utils/contract-shape.js' */

/**
 * A mark an annotation region is drawn with: Python's annotation `mark`, as
 * the generated request contract types it.
 * @typedef {CanonicalRegionAnnotation['mark']} AnnotationMark
 */
const ANNOTATION_SHAPE = /** @type {ObjectShape} */ (CANONICAL_REQUEST_DESCRIPTION.types.CanonicalRegionAnnotation);
/**
 * The marks, in Python's order, which a track slot's Marks row, the Mark menu
 * and the validators read: the values of the generated request description
 * (the same Literal as `AnnotationMark`), never a copy.
 * @type {readonly AnnotationMark[]}
 */
export const ANNOTATION_MARKS = /** @type {readonly AnnotationMark[]} */ ((/** @type {LiteralShape} */ (ANNOTATION_SHAPE.fields.mark)).values);

/** @param {unknown} value @returns {value is AnnotationMark} */
export const isAnnotationMark = (value) => ANNOTATION_MARKS.some((mark) => mark === value);

/**
 * The name the UI shows for a mark: the one owner of that word, in the Marks
 * row and inside the sentences that name a mark (never its identifier).
 * @param {AnnotationMark} mark
 * @returns {string}
 */
export const annotationMarkName = (mark) => {
  switch (mark) {
    case 'line': return t('Line');
    case 'bracket': return t('Bracket');
    case 'band': return tx('annotation mark', 'Band');
    case 'highlight': return tx('annotation mark', 'Highlight');
  }
};

/**
 * A mark as an annotation's Mark menu offers it: the one owner of that caption.
 * The two marks drawn apart from the lane rows say where they are drawn, each
 * as one whole catalog text (never a word glued into a pattern); the others
 * by their name (`annotationMarkName`).
 * @param {AnnotationMark} mark
 * @returns {string}
 */
export const annotationMarkChoice = (mark) => {
  if (mark === 'band') return t('Band (annotation lane)');
  if (mark === 'highlight') return t('Highlight (behind features)');
  return annotationMarkName(mark);
};

/**
 * @param {unknown} value
 * @returns {string | null}
 */
export const normalizeOptionalText = (value) => {
  const text = String(value ?? '').trim();
  return text.length > 0 ? text : null;
};

/**
 * A number as the Auto texts show it: rounded to at most `digits` decimals, without trailing zeros, written by
 * numberText (`1,500.3`); empty for no number.
 * @param {unknown} value
 * @param {number} [digits]
 * @returns {string}
 */
export const roundDisplayNumber = (value, digits = 1) => {
  // Number(null) and Number('') are 0, which is a number the drawing never gave.
  if (value === null || value === undefined || String(value).trim() === '') return '';
  const numeric = Number(value);
  return Number.isFinite(numeric) ? numberText(Number(numeric.toFixed(digits))) : '';
};

/** @param {string} text @param {string} unit */
const withUnit = (text, unit) => (text ? `${text} ${unit}` : '');

/** A size in px as the Auto texts show it (`12.5 px`); empty for no number. @param {unknown} value */
export const formatPx = (value) => withUnit(roundDisplayNumber(value, 1), 'px');

/** A radius factor as the Auto texts show it (`0.85 R`); empty for no number. @param {unknown} value */
export const formatFactor = (value) => withUnit(roundDisplayNumber(value, 2), 'R');

/** @param {unknown} value */
export const isManualSlotValue = (value) => normalizeOptionalText(value) !== null;

/**
 * The packaged labels.length_threshold of gbdraw/data/config.toml, by diagram mode.
 * @type {Readonly<Record<'circular' | 'linear', number>>}
 */
const SIZE_CLASS_THRESHOLD_BP = MODE_PROFILE_DATA.autoSizes.sizeClassThresholdBp;

/**
 * The Auto width (px) of a Circular row of each renderer in size class `sizeClass`, as Generate asks for it
 * (Python's `circular_auto_slot_sizes`): a drawing of records on one circle (`oneCircle`) draws the GC content
 * track and the plot rows sized from it narrower (`oneCircleWidthPx`). The one reader of these widths: the Auto
 * notes and the track editor's estimates.
 * @param {'short' | 'long'} sizeClass
 * @param {boolean} oneCircle
 */
export const circularAutoWidthsPx = (sizeClass, oneCircle) => {
  const { widthPx, oneCircleWidthPx } = MODE_PROFILE_DATA.autoSizes.circularSlots;
  return (oneCircle ? oneCircleWidthPx : widthPx)[sizeClass];
};

/**
 * What the size class reads from a drawing: the configuration values its
 * Session stored that the Web does not manage, by dotted config path.
 * @typedef {object} SizeClassDrawing
 * @property {Readonly<Record<string, unknown>>} unmanagedConfigOverrides
 */

/**
 * The short/long boundary the next Generate of a drawing uses: the
 * labels.length_threshold its Session stored, otherwise the packaged one.
 * @param {'circular' | 'linear'} mode
 * @param {SizeClassDrawing} drawing the drawing of that mode
 * @returns {number}
 */
const sizeClassThresholdBp = (mode, drawing) => {
  const stored = drawing.unmanagedConfigOverrides[`labels.length_threshold.${mode}`];
  return typeof stored === 'number' ? stored : SIZE_CLASS_THRESHOLD_BP[mode];
};

/**
 * The size class that picks the short or long Auto sizes of a drawing: that
 * of the longest record.
 * @param {'circular' | 'linear'} mode
 * @param {number[]} recordLengths
 * @param {SizeClassDrawing} drawing the drawing of that mode
 * @returns {'short' | 'long' | null} null when no length is known
 */
export const sizeClassForRecordLengths = (mode, recordLengths, drawing) => {
  if (recordLengths.length === 0) return null;
  return Math.max(...recordLengths) < sizeClassThresholdBp(mode, drawing) ? 'short' : 'long';
};

/**
 * The size class every diagram of a Generate takes, by the record lengths of
 * each diagram.
 * @param {'circular' | 'linear'} mode
 * @param {number[][]} diagramRecordLengths
 * @param {SizeClassDrawing} drawing the drawing of that mode
 * @returns {'short' | 'long' | null} null when no length is known or the diagrams differ
 */
export const sharedSizeClass = (mode, diagramRecordLengths, drawing) => {
  const sizeClasses = new Set(diagramRecordLengths.map((lengths) => sizeClassForRecordLengths(mode, lengths, drawing)));
  return sizeClasses.size === 1 ? [...sizeClasses][0] : null;
};

/**
 * Which records set the Auto Linear label font size, by label display scope
 * (linear_label_size_records in gbdraw/auto_sizes.py).
 * @type {Readonly<Record<string, string>>}
 */
const LINEAR_LABEL_SIZE_RECORDS = MODE_PROFILE_DATA.autoSizes.linearLabelSizeRecords;

/**
 * The lengths of the records that set the Auto Linear label font size.
 * @param {number[]} recordLengths the drawn records, in drawing order
 * @param {string} labelScope the label display scope of the drawing (Show Labels)
 * @returns {number[]}
 */
export const linearLabelSizeLengths = (recordLengths, labelScope) => (
  LINEAR_LABEL_SIZE_RECORDS[labelScope] === 'first' ? recordLengths.slice(0, 1) : recordLengths
);

/**
 * The note an Auto field shows: a value with its unit (`12.5 px`) measured in
 * the last render, or, before one, an estimate marked as such (TK-15).
 * `variesByRecord` says the measured value differs between records (a Linear
 * features row). The value and its unit are one placeholder, so a
 * right-to-left language shows them in one left-to-right isolate.
 * @param {string} text
 * @param {boolean} estimate
 * @param {boolean} [variesByRecord]
 */
const autoNote = (text, estimate, variesByRecord = false) => {
  if (!text) return '';
  const params = { value: text };
  if (estimate) return t('≈ {value} (estimate)', params);
  return variesByRecord ? t('{value} (auto; varies by record)', params) : t('{value} (auto)', params);
};

/**
 * The size note of an Overlay annotation row that no Generate has drawn yet:
 * the rows it follows, by slot id (`follows features → gc_content`), because
 * its size comes from those rows' resolved bands (OV-1300, LP-D99). Empty for
 * any other row. Circular Width/Radius and Linear height read it.
 * @param {{ renderer?: unknown, side?: unknown, params?: unknown } | null | undefined} slot
 * @returns {string}
 */
export const overlayFollowsNote = (slot) => {
  if (!slot || slot.renderer !== 'annotations' || slot.side !== 'overlay') return '';
  const params = slot.params && typeof slot.params === 'object'
    ? /** @type {{ anchor_slot?: unknown, to_slot?: unknown }} */ (slot.params)
    : {};
  const anchor = normalizeOptionalText(params.anchor_slot);
  if (!anchor) return '';
  const target = normalizeOptionalText(params.to_slot);
  return t('follows {rows}', { rows: target ? thenText(anchor, target) : anchor });
};

/** @param {unknown} value @param {{ estimate?: boolean, variesByRecord?: boolean }} [options] */
export const formatPxAuto = (value, { estimate = false, variesByRecord = false } = {}) => (
  autoNote(formatPx(value), estimate, variesByRecord)
);

/**
 * `awayFromAxis` rounds a ticks row's anchor to two decimals away from the
 * Axis (down inside it, up outside it), so that typing the shown value back
 * does not move the ticks into the neighbouring row (GX-18).
 * @param {unknown} value
 * @param {{ estimate?: boolean, awayFromAxis?: boolean }} [options]
 */
export const formatRadiusFactorAuto = (value, { estimate = false, awayFromAxis = false } = {}) => {
  const numeric = Number(value);
  const rounded = awayFromAxis && Number.isFinite(numeric)
    ? (numeric < 1 ? Math.floor((numeric * 100) + 1e-9) : Math.ceil((numeric * 100) - 1e-9)) / 100
    : numeric;
  return autoNote(formatFactor(rounded), estimate);
};

/**
 * The unit of a Circular row's Auto Width and Radius: the layout resolves a
 * width in px and a radius as a factor of R (`widthPx` and `radiusFactor` of
 * the resolved geometry). Each field's Auto hint is in it
 * (`formatCircularMeasureAuto`), and the field's unit selector starts at it
 * while the field is Auto, so a number typed over the hint means what the hint
 * says (OV-2314, D-03). A stored bare number stays a factor.
 * @type {Readonly<Record<'width' | 'radius', 'px' | 'factor'>>}
 */
export const CIRCULAR_MEASURE_AUTO_UNITS = Object.freeze({ width: 'px', radius: 'factor' });

/**
 * The Auto hint of a Circular row's Width or Radius, in the unit of its field's Auto (`CIRCULAR_MEASURE_AUTO_UNITS`).
 * @param {'width' | 'radius'} field
 * @param {unknown} value px for a Width, a factor of R for a Radius
 * @param {{ estimate?: boolean, awayFromAxis?: boolean }} [options] `awayFromAxis`: a Radius only (`formatRadiusFactorAuto`)
 */
export const formatCircularMeasureAuto = (field, value, { estimate = false, awayFromAxis = false } = {}) => (
  CIRCULAR_MEASURE_AUTO_UNITS[field] === 'px'
    ? formatPxAuto(value, { estimate })
    : formatRadiusFactorAuto(value, { estimate, awayFromAxis })
);

// tick_sides_for_tick_label_layout (gbdraw/tracks/circular.py): the side of
// the anchor the tick marks grow to. tick_only follows the row's side;
// label_only draws no marks.
/** @type {Readonly<Partial<Record<string, 'inside' | 'outside'>>>} */
const TICK_SIDE_BY_LAYOUT = Object.freeze({ label_out_tick_in: 'inside', label_in_tick_out: 'outside' });

/**
 * The anchor of a rendered ticks row, as a factor of the Axis radius. The
 * payload's radiusFactor is the centre of the tick band (its persisted
 * meaning); `r` pins the anchor the marks grow from (GX-18). An explicit
 * width is the tick length; an Auto row uses the default length
 * max(6 px, 0.025 R) (_default_tick_length_px, gbdraw/svg/circular_ticks.py).
 * @param {{ radiusFactor?: unknown, widthPx?: unknown, side?: unknown } | null | undefined} slotGeometry
 * @param {unknown} axisRadiusPx
 * @param {unknown} tickLabelLayout
 * @returns {number | null}
 */
export const tickAnchorRadiusFactor = (slotGeometry, axisRadiusPx, tickLabelLayout) => {
  const centre = Number(slotGeometry?.radiusFactor);
  const axis = Number(axisRadiusPx);
  if (!Number.isFinite(centre) || !Number.isFinite(axis) || axis <= 0) return null;
  const width = Number(slotGeometry?.widthPx);
  const lengthPx = Number.isFinite(width) && width > 0 ? width : Math.max(6, 0.025 * axis);
  const layout = String(tickLabelLayout || 'label_out_tick_in').trim().toLowerCase();
  const tickSide = layout === 'tick_only'
    ? (slotGeometry?.side === 'outside' ? 'outside' : 'inside')
    : TICK_SIDE_BY_LAYOUT[layout];
  const sign = tickSide === 'outside' ? 1 : (tickSide === 'inside' ? -1 : 0);
  return centre - ((sign * lengthPx) / (2 * axis));
};

/**
 * One rendered slot of the Python track geometry.
 * @typedef {object} TrackSlotGeometry
 * @property {unknown} [slotId]
 * @property {unknown} [radiusFactor]
 * @property {unknown} [widthPx]
 * @property {unknown} [side]
 * @property {unknown} [innerGapPx]
 * @property {unknown} [outerGapPx]
 * @property {unknown} [heightPx]
 * @property {unknown} [spacingAfterPx]
 * @property {{ topPx?: unknown, bottomPx?: unknown } | null} [reserveBand] A Linear slot's reserved band on the record.
 */

/**
 * A Linear features slot's reserved height. Its h is a minimum: Python's heightPx is that configured minimum (0 when
 * blank), and the drawing reserves the record's measured band, at least that tall (`_feature_reserve_band`), as
 * reserveBand. Without a drawn band the reservation is not known (OV-4266).
 * @param {TrackSlotGeometry | null} resolved
 * @returns {number | null}
 */
export const featuresReservedHeightPx = (resolved) => {
  const band = resolved?.reserveBand;
  if (!band) return null;
  const height = Number(band.bottomPx) - Number(band.topPx);
  return Number.isFinite(height) ? height : null;
};

/**
 * One rendered record of the Python track geometry.
 * @typedef {object} TrackSlotGeometryRecord
 * @property {unknown} [resultIndex]
 * @property {unknown} [recordIndex]
 * @property {unknown} [axisRadiusPx]
 * @property {TrackSlotGeometry[]} [slots]
 * @property {unknown} [definitionFontSizePx] The size an Auto Circular definition was drawn at, written only when it
 *   is smaller than the start size (`_note_drawn_definition_font` in gbdraw/diagrams/circular/assemble.py).
 * @property {unknown} [labelFontSizePx] The size the Circular feature labels were drawn at, written only when nobody
 *   set it (`CircularTrackSlotRecord` in gbdraw/render/track_slot_metadata.py).
 */

/** @typedef {'definitionFontSizePx' | 'labelFontSizePx'} DrawnAutoFontField */

/**
 * @typedef {object} FindTrackSlotGeometryOptions
 * @property {{ records?: TrackSlotGeometryRecord[] } | null} [geometry] The Python track geometry.
 * @property {number} [resultIndex]
 * @property {number} [recordIndex]
 * @property {string | null} [slotId]
 */

// Python emits geometry only for rendered rows, so geometry belongs to a row
// by slot ID alone; a row without rendered geometry has none.
/**
 * The geometry record of the shown Result and record, which also carries the
 * record's `axisRadiusPx`.
 * @param {FindTrackSlotGeometryOptions} [options]
 */
export const findTrackSlotGeometryRecord = ({ geometry, resultIndex = 0, recordIndex = 0 } = {}) => {
  if (!geometry || typeof geometry !== 'object' || !Array.isArray(geometry.records)) return null;
  const wantedResult = Number(resultIndex) || 0;
  const wantedRecord = Number(recordIndex) || 0;
  return geometry.records.find((record) => (
    Number(record?.resultIndex ?? 0) === wantedResult &&
    Number(record?.recordIndex ?? 0) === wantedRecord
  )) || geometry.records.find((record) => Number(record?.resultIndex ?? 0) === wantedResult) || null;
};

/**
 * A size Python drew a Circular Result's Auto text at, one for every record of the Result: the definition when it is
 * drawn smaller than the start size (PD-OI-078 AUTO-DEFINITION-FONT-SHRINK), the feature labels when nobody set their
 * size. Null otherwise.
 * @param {{ geometry: { mode?: unknown, records?: TrackSlotGeometryRecord[] } | null, resultIndex: number, field: DrawnAutoFontField }} shown
 *   The shown Result's track-slot geometry and index, and the member that holds the size.
 * @returns {number | null}
 */
export const drawnAutoFontPx = ({ geometry, resultIndex, field }) => {
  if (geometry?.mode !== 'circular' || !Array.isArray(geometry.records)) return null;
  const record = geometry.records.find((entry) => (
    Number(entry?.resultIndex ?? 0) === resultIndex && entry[field] !== undefined
  ));
  const size = Number(record?.[field]);
  return record && Number.isFinite(size) && size > 0 ? size : null;
};

/** @param {FindTrackSlotGeometryOptions} [options] */
export const findTrackSlotGeometry = (options = {}) => {
  const wantedSlotId = normalizeOptionalText(options.slotId);
  if (!wantedSlotId) return null;
  const matchingRecord = findTrackSlotGeometryRecord(options);
  if (!matchingRecord || !Array.isArray(matchingRecord.slots)) return null;
  return matchingRecord.slots.find(
    (slot) => normalizeOptionalText(slot?.slotId) === wantedSlotId
  ) || null;
};
