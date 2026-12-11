// @ts-check
/**
 * @import { AnnotationHatch, AnnotationSet, AnnotationStyle, AnnotationTarget } from '../../services/annotation-state.js'
 * @import { AnnotationSetRow } from '../../services/drawing/annotation-sets.js'
 * @import { Wording } from '../../utils/i18n.js'
 */
import { createAnnotationSet, createDefaultAnnotationStyle, normalizeAnnotationSets } from '../../services/annotation-state.js';
import { validateAnnotationCoordinates } from './validation.js';
import { CANONICAL_REQUEST_DESCRIPTION } from '../../contracts/request-shape.generated.js';
import { ANNOTATION_MARKS } from '../../services/track-slot-display.js';
import { itemListText, t } from '../../utils/i18n.js';
import { featureSelector, hashSelector } from '../../utils/selector-syntax.js';
import {
  annotationRecordSelectorValue,
  coordinateTarget,
  featureTarget,
  parseAnnotationRecordSelectorValue
} from './target-actions.js';
import { COLOR_FORMS, renderErrorText } from '../../utils/error-normalization.js';
import { msg } from '../../utils/i18n.js';
/** @import { ErrorTextPart } from '../../utils/error-normalization.js' */
/** @import { LiteralShape, ObjectShape } from '../../utils/contract-shape.js' */

/**
 * An annotation TSV that the import refuses: a table this codec refuses, or a read that the diagnostic model refuses
 * (a gzip file past the expanded cap, PD-OI-116; a file the browser refuses). Its words are kept as error text parts,
 * which name the row, the column and the cell's value as values (OV-2948), for the panel notice to word where it shows
 * (OV-3674, OV-3683); `message` is their English text.
 */
export class AnnotationTableRefusal extends Error {
  /** @param {ErrorTextPart[]} parts */
  constructor(parts) {
    super(renderErrorText(parts));
    this.parts = parts;
  }
}
/** @param {number} row @param {ErrorTextPart} reason */
const rowRefusal = (row, reason) => new AnnotationTableRefusal([
  { text: msg('Annotation table row {row}: {reason}'), params: { row, reason } }]);
/** @param {number} row @param {string} column @param {ErrorTextPart} reason */
const cellRefusal = (row, column, reason) => new AnnotationTableRefusal([
  { text: msg("Annotation table row {row}, column '{column}': {reason}"), params: { row, column, reason } }]);

/** @typedef {NonNullable<AnnotationTarget['selectors']>} FeatureSelectors */
/**
 * One table row by column name; a column the header lacks is absent.
 * @typedef {Record<string, string | undefined>} AnnotationTableRow
 */

const REQUIRED = ['set_id', 'id', 'mark'];
const COLUMNS = [
  'set_id', 'id', 'mark', 'record', 'start', 'end', 'coordinate_space', 'wraps_origin', 'out_of_bounds',
  'feature_selector', 'envelope', 'circular_path', 'label', 'lane', 'legend_label', 'stroke', 'stroke_width',
  'stroke_dasharray', 'line_cap', 'fill', 'fill_opacity', 'hatch_angle', 'hatch_spacing', 'hatch_color',
  'hatch_width', 'hatch_cross', 'label_color', 'label_font_size', 'label_orientation', 'label_position', 'label_offset'
];
/**
 * The values of a literal field of the generated request description (Python's Literal).
 * @param {string} type @param {string} field
 * @returns {readonly string[]}
 */
const requestLiteral = (type, field) => /** @type {readonly string[]} */ (
  (/** @type {LiteralShape} */ ((/** @type {ObjectShape} */ (CANONICAL_REQUEST_DESCRIPTION.types[type])).fields[field])).values);
/**
 * The columns whose value is one of a Python Literal: the request's own values, never a copy.
 * @type {Readonly<Record<string, readonly string[]>>}
 */
const ENUM_COLUMNS = {
  mark: ANNOTATION_MARKS,
  coordinate_space: requestLiteral('CanonicalCoordinateSpan', 'coordinateSpace'),
  out_of_bounds: requestLiteral('CanonicalCoordinateSpan', 'outOfBounds'),
  envelope: requestLiteral('CanonicalFeatureSpan', 'envelope'),
  circular_path: requestLiteral('CanonicalFeatureSpan', 'circularPath'),
  line_cap: requestLiteral('CanonicalRegionAnnotationStyle', 'lineCap'),
  label_orientation: requestLiteral('CanonicalRegionAnnotationStyle', 'labelOrientation'),
  label_position: requestLiteral('CanonicalRegionAnnotationStyle', 'labelPosition')
};
const SVG_COLOR_NAMES = new Set(`
  aliceblue antiquewhite aqua aquamarine azure beige bisque black blanchedalmond blue
  blueviolet brown burlywood cadetblue chartreuse chocolate coral cornflowerblue cornsilk crimson
  cyan darkblue darkcyan darkgoldenrod darkgray darkgreen darkgrey darkkhaki darkmagenta darkolivegreen
  darkorange darkorchid darkred darksalmon darkseagreen darkslateblue darkslategray darkslategrey darkturquoise darkviolet
  deeppink deepskyblue dimgray dimgrey dodgerblue firebrick floralwhite forestgreen fuchsia gainsboro
  ghostwhite gold goldenrod gray grey green greenyellow honeydew hotpink indianred
  indigo ivory khaki lavender lavenderblush lawngreen lemonchiffon lightblue lightcoral lightcyan
  lightgoldenrodyellow lightgray lightgreen lightgrey lightpink lightsalmon lightseagreen lightskyblue lightslategray lightslategrey
  lightsteelblue lightyellow lime limegreen linen magenta maroon mediumaquamarine mediumblue mediumorchid
  mediumpurple mediumseagreen mediumslateblue mediumspringgreen mediumturquoise mediumvioletred midnightblue mintcream mistyrose moccasin
  navajowhite navy oldlace olive olivedrab orange orangered orchid palegoldenrod palegreen
  paleturquoise palevioletred papayawhip peachpuff peru pink plum powderblue purple rebeccapurple red
  rosybrown royalblue saddlebrown salmon sandybrown seagreen seashell sienna silver skyblue
  slateblue slategray slategrey snow springgreen steelblue tan teal thistle tomato
  turquoise violet wheat white whitesmoke yellow yellowgreen
`.trim().split(/\s+/));
/** @param {AnnotationTableRow} row @param {number} rowNumber */
const validateStyle = (row, rowNumber) => {
  /** @param {string} column @param {string} reason A `msg`-marked English sentence. @returns {never} */
  const fail = (column, reason) => { throw cellRefusal(rowNumber, column, { text: reason }); };
  for (const column of ['stroke', 'fill', 'hatch_color', 'label_color']) {
    if (row[column] && !/^#(?:[0-9a-f]{3}|[0-9a-f]{6})$/i.test(row[column]) && !SVG_COLOR_NAMES.has(row[column].toLowerCase())) {
      throw cellRefusal(rowNumber, column, { text: msg('expected an SVG color name, {shortHexForm} or {longHexForm}.'),
        params: { shortHexForm: COLOR_FORMS.shortHexForm, longHexForm: COLOR_FORMS.longHexForm } });
    }
  }
  for (const column of ['stroke_width', 'fill_opacity', 'hatch_angle', 'hatch_spacing', 'hatch_width', 'label_font_size', 'label_offset', 'stroke_dasharray']) {
    if (!row[column]) continue;
    const values = column === 'stroke_dasharray' ? row[column].split(/[ ,]+/).filter(Boolean) : [row[column]];
    for (const value of values) {
      const number = Number(value);
      if (!/^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i.test(value) || !Number.isFinite(number)) fail(column, msg('expected a finite number.'));
      if (['stroke_width', 'hatch_spacing', 'hatch_width', 'label_font_size', 'stroke_dasharray'].includes(column) && number <= 0) fail(column, msg('expected a positive number.'));
      if (column === 'label_offset' && number < 0) fail(column, msg('expected a non-negative number.'));
      if (column === 'fill_opacity' && (number < 0 || number > 1)) fail(column, msg('expected a number between 0 and 1.'));
    }
  }
};
/** @param {string} line */
const splitTsv = (line) => line.split('\t').map((value) => value.trim());
/** @param {string | undefined} value A cell of the table. @param {boolean} [fallback] */
const boolValue = (value, fallback = false) => {
  if (value == null || value === '') return fallback;
  const text = value.toLowerCase();
  if (['true', '1', 'yes', 'on'].includes(text)) return true;
  if (['false', '0', 'no', 'off'].includes(text)) return false;
  throw new AnnotationTableRefusal([{ text: msg('Invalid boolean value: {value}'), params: { value } }]);
};
/** @param {AnnotationTableRow} row */
const styleFromRow = (row) => {
  const hasStyle = COLUMNS.slice(15).some((name) => row[name] !== '');
  if (!hasStyle) return null;
  const style = createDefaultAnnotationStyle();
  if (row.stroke) style.stroke = row.stroke;
  if (row.stroke_width) style.strokeWidth = Number(row.stroke_width);
  if (row.stroke_dasharray) style.strokeDasharray = row.stroke_dasharray.split(/[ ,]+/).filter(Boolean).map(Number);
  if (row.line_cap) style.lineCap = row.line_cap;
  // The encoder writes explicit no-fill as a blank cell; an omitted column keeps the default.
  if (row.fill != null) style.fill = row.fill || null;
  if (row.fill_opacity) style.fillOpacity = Number(row.fill_opacity);
  if (row.label_color) style.labelColor = row.label_color;
  if (row.label_font_size) style.labelFontSize = Number(row.label_font_size);
  if (row.label_orientation) style.labelOrientation = row.label_orientation;
  if (row.label_position) style.labelPosition = row.label_position;
  if (row.label_offset) style.labelOffset = Number(row.label_offset);
  if (['hatch_angle', 'hatch_spacing', 'hatch_color', 'hatch_width', 'hatch_cross'].some((name) => row[name])) {
    style.hatch = {
      angle: Number(row.hatch_angle || 45), spacing: Number(row.hatch_spacing || 5), color: row.hatch_color || '#666666',
      width: Number(row.hatch_width || 1), cross: boolValue(row.hatch_cross)
    };
  }
  return style;
};

/**
 * The sets of an annotation table, and the panel notice of the columns it ignored (null when none), worded where the
 * panel shows it.
 * @param {unknown} text
 * @returns {{ sets: AnnotationSet[], notice: Wording | null }}
 */
export const parseAnnotationTableWithNotice = (text) => {
  const lines = String(text || '').split(/\r?\n/).filter((line) => line.trim() && !line.trimStart().startsWith('#'));
  if (lines.length === 0) return { sets: [], notice: null };
  const header = splitTsv(lines[0]).map((name) => name.replace(/^\uFEFF/, '').trim());
  REQUIRED.forEach((name) => {
    if (!header.includes(name)) throw new AnnotationTableRefusal([{ text: msg('Annotation table is missing required column: {name}'), params: { name } }]);
  });
  if (new Set(header).size !== header.length) throw new AnnotationTableRefusal([{ text: msg('Annotation table has duplicate columns.') }]);
  const unknown = header.filter((name) => !COLUMNS.includes(name));
  const known = header.map((name, index) => ({ name, index })).filter(({ name }) => COLUMNS.includes(name));
  /** @type {Map<string, AnnotationSet>} */
  const sets = new Map();
  lines.slice(1).forEach((line, index) => {
    const values = splitTsv(line);
    const rowNumber = index + 2;
    if (values.length !== header.length) {
      throw rowRefusal(rowNumber, { text: msg('expected {expected} columns, got {count}.'), params: { expected: header.length, count: values.length } });
    }
    /** @type {AnnotationTableRow} */
    const row = Object.fromEntries(known.map(({ name, index }) => [name, values[index]]));
    if (!row.set_id || !row.id || !row.mark) throw rowRefusal(rowNumber, { text: msg('set_id, id, and mark are required.') });
    for (const [column, choices] of Object.entries(ENUM_COLUMNS)) {
      if (!row[column]) continue;
      row[column] = row[column].toLowerCase();
      if (!choices.includes(row[column])) throw cellRefusal(rowNumber, column, { text: msg('expected {choices}.'), params: { choices: { items: choices } } });
    }
    validateStyle(row, rowNumber);
    if (row.hatch_cross) boolValue(row.hatch_cross);
    const parsedRecord = parseAnnotationRecordSelectorValue(row.record);
    if (parsedRecord.error) throw cellRefusal(rowNumber, 'record', parsedRecord.error);
    const recordSelector = parsedRecord.selector;
    const record = recordSelector?.kind === 'recordIndex'
      ? { recordId: null, recordIndex: recordSelector.index }
      : { recordId: recordSelector?.value || null, recordIndex: null };
    const hasCoordinates = Boolean(row.start || row.end);
    const hasFeature = Boolean(row.feature_selector);
    if (hasCoordinates === hasFeature) throw rowRefusal(rowNumber, { text: msg('provide exactly one coordinate or feature target.') });
    if (hasCoordinates) {
      const error = validateAnnotationCoordinates(row);
      if (error) throw rowRefusal(rowNumber, error);
    }
    if (row.lane && (!Number.isSafeInteger(Number(row.lane)) || Number(row.lane) < 0)) {
      throw rowRefusal(rowNumber, { text: msg('lane must be a non-negative integer.') });
    }
    /** @type {AnnotationTarget} */
    const target = hasCoordinates
      ? coordinateTarget({ ...record, start: row.start, end: row.end, coordinateSpace: row.coordinate_space })
      : featureTarget({ ...record, selector: row.feature_selector, extent: row.envelope, circularPath: row.circular_path });
    // `featureTarget` always sets `selectors`, and `hasFeature` selected it.
    if (hasFeature && (!/** @type {FeatureSelectors} */ (target.selectors).length
      || /** @type {FeatureSelectors} */ (target.selectors).some((selector) => !selector.value))) {
      throw rowRefusal(rowNumber, { text: msg('feature_selector requires a nonempty feature value.') });
    }
    if (hasCoordinates) {
      target.wrapsOrigin = boolValue(row.wraps_origin, Number(row.start) > Number(row.end));
      target.outOfBounds = row.out_of_bounds || 'clip';
    }
    if (!sets.has(row.set_id)) sets.set(row.set_id, createAnnotationSet({ id: row.set_id }));
    // Set just above when absent.
    if (/** @type {AnnotationSet} */ (sets.get(row.set_id)).annotations.some((item) => item.id === row.id)) {
      throw rowRefusal(rowNumber, { text: msg("duplicate annotation id in set '{set}'."), params: { set: row.set_id } });
    }
    /** @type {AnnotationSet} */ (sets.get(row.set_id)).annotations.push({
      id: row.id, target, label: row.label || '', mark: row.mark || 'bracket',
      lane: row.lane === '' || row.lane == null ? null : Number(row.lane), style: styleFromRow(row),
      legendLabel: row.legend_label || null, metadata: {}
    });
  });
  return {
    sets: normalizeAnnotationSets(Array.from(sets.values())),
    notice: unknown.length ? () => t('Ignored annotation table columns: {columns}. These columns are not saved in Sessions or TSV re-export.', { columns: itemListText(unknown) }) : null
  };
};

/** @param {unknown} text */
export const parseAnnotationTable = (text) => parseAnnotationTableWithNotice(text).sets;

/**
 * @typedef {{ recordIndex: number, hash: string }} AnnotationDrawnPlacement The drawn position of a selected feature.
 * @typedef {object} AnnotationTableEncodeOptions
 * @property {(target: AnnotationTarget) => AnnotationDrawnPlacement | null} [drawnPlacement]
 *   Places a `featureIdentity` target in the current diagram; null when it is not drawn.
 */

// The table has no source-identity selector. A selected-feature target is
// written in its current placement (design Q4 6.4): `drawnPlacement(target)`
// gives its drawn record position and feature hash, written as `record=#<n>` and
// `feature_selector=hash=<hash>`; a target it does not place is not written.
/**
 * @param {readonly AnnotationSetRow[]} sets
 * @param {AnnotationTableEncodeOptions} [options]
 */
export const encodeAnnotationTableWithNotice = (sets, { drawnPlacement = () => null } = {}) => {
  const rows = [COLUMNS.join('\t')];
  let placedFeatureIdentityCount = 0;
  let skippedFeatureIdentityCount = 0;
  normalizeAnnotationSets(sets).forEach((set) => set.annotations.forEach((annotation) => {
    /** @type {AnnotationTarget} */
    let target = /** @type {AnnotationTarget} */ (annotation.target || {});
    if (target.kind === 'featureIdentity') {
      const placement = drawnPlacement(target);
      if (!placement) {
        skippedFeatureIdentityCount += 1;
        return;
      }
      placedFeatureIdentityCount += 1;
      target = featureTarget({
        selector: hashSelector(placement.hash), recordIndex: placement.recordIndex,
        extent: target.envelope, circularPath: target.circularPath
      });
    }
    const coordinate = target.kind === 'coordinateSpan';
    const selectors = Array.isArray(target.selectors) ? target.selectors.map((item) => item.key ? featureSelector(item.key, item.value) : item.value).join(';') : '';
    const style = /** @type {Partial<AnnotationStyle>} */ (annotation.style || set.defaultStyle || {});
    const hatch = style.hatch || /** @type {Partial<AnnotationHatch>} */ ({});
    /** @type {Record<string, unknown>} */
    const row = {
      set_id: set.id, id: annotation.id, mark: annotation.mark, record: annotationRecordSelectorValue(target.record),
      start: coordinate ? target.start : '', end: coordinate ? target.end : '', coordinate_space: coordinate ? target.coordinateSpace : '',
      wraps_origin: coordinate && (target.wrapsOrigin || Number(target.start) > Number(target.end)) ? 'true' : '', out_of_bounds: coordinate ? target.outOfBounds : '',
      feature_selector: coordinate ? '' : selectors, envelope: coordinate ? '' : target.envelope, circular_path: coordinate ? '' : target.circularPath,
      label: annotation.label, lane: annotation.lane ?? '', legend_label: annotation.legendLabel ?? set.legendLabel ?? '', stroke: style.stroke ?? '',
      stroke_width: style.strokeWidth ?? '', stroke_dasharray: (style.strokeDasharray || []).join(','), line_cap: style.lineCap ?? '',
      // A gradient row is written as a plain row in its end colour (receipt `web.sequence-search`; PD-OI-040 columns).
      fill: style.gradient ? style.gradient.endColor : (style.fill ?? ''), fill_opacity: style.fillOpacity ?? '', hatch_angle: hatch.angle ?? '', hatch_spacing: hatch.spacing ?? '',
      hatch_color: hatch.color ?? '', hatch_width: hatch.width ?? '', hatch_cross: hatch.cross ? 'true' : '', label_color: style.labelColor ?? '',
      label_font_size: style.labelFontSize ?? '', label_orientation: style.labelOrientation ?? '', label_position: style.labelPosition ?? '', label_offset: style.labelOffset ?? ''
    };
    rows.push(COLUMNS.map((name) => String(row[name] ?? '').replace(/[\t\r\n]/g, ' ')).join('\t'));
  }));
  return { text: `${rows.join('\n')}\n`, placedFeatureIdentityCount, skippedFeatureIdentityCount };
};

/** @param {readonly AnnotationSetRow[]} sets */
export const encodeAnnotationTable = (sets) => encodeAnnotationTableWithNotice(sets).text;
