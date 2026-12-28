// @ts-check
// The ribbons between the records of one circle of a drawing's draft (`adv.ribbons`) and their tables
// (`files.c_ribbon_tables`): the ribbons a Session's request gave the drawing (`diagramOptions.ribbons`). Load reads
// them into the draft (`projectCircularRibbonDraft`), and Generate and Save write them back into the request
// (`requestCircularRibbons`), so a Session the CLI or the Python API wrote keeps its ribbons. Python owns the option
// (gbdraw/api/options.py `CircularRibbonOptions`) and its request shape (`CanonicalCircularRibbonOptions`, carried by
// tools/generate_web_contracts.py); the Web never reads a table.
//
// The request names a record by its index, each window of a record one index (`_require_ribbon_records` in
// gbdraw/session_request_codec.py). The draft names it by its place, the record's key and window, so a ribbon stays
// on its records when the record order changes. A row whose two records the request does not place (a record turned
// OFF, a card not read yet) is left out of the request and stays in the draft: turning the record ON again, or Undo,
// sends it again, as the draft rows of other records do (featureOverrides).
/** @import { CanonicalAnnotationColor, CanonicalCircularRibbonOptions, CanonicalComparisonThresholds, CanonicalNucleotideBlastComparison, CanonicalRecord } from '../contracts/request.generated.js' */
/** @import { FieldReading } from '../utils/field-reading.js' */
import { CANONICAL_REQUEST_DESCRIPTION } from '../contracts/request-shape.generated.js';
import { shapeViolations } from '../utils/contract-shape.js';
import { isUnsetValue } from '../utils/field-reading.js';
import { cloneJsonData } from './json-clone.js';

/**
 * A record of a request by its key and the window of it (0 for a record drawn whole).
 * @typedef {object} RibbonRecordPlace
 * @property {string} recordKey
 * @property {number} window
 */
/**
 * One comparison of the draft: its table by its place in `files.c_ribbon_tables`, its two records by their places,
 * and the name the request stores for the table.
 * @typedef {object} CircularRibbonDraftComparison
 * @property {number} table
 * @property {RibbonRecordPlace} query
 * @property {RibbonRecordPlace} subject
 * @property {string | null} sourceName
 */
/**
 * The draft of the ribbons: the option's settings, with records by place. `coloredRecords` is the planner's answer
 * to `colorGenome`, null before planning.
 * @typedef {object} CircularRibbonDraft
 * @property {CircularRibbonDraftComparison[]} comparisons
 * @property {CanonicalComparisonThresholds} thresholds
 * @property {CanonicalAnnotationColor | null} color
 * @property {number} colorGenome
 * @property {RibbonRecordPlace[] | null} coloredRecords
 * @property {number} opacity
 * @property {number} minLength
 * @property {number} maxCount
 */
/**
 * The record fields that place a record of a request.
 * @typedef {Pick<CanonicalRecord, 'recordKey' | 'cardinality'> & { windows: readonly unknown[] }} RibbonPlacedRecord
 */

const THRESHOLDS_SHAPE = Object.freeze({ kind: /** @type {const} */ ('ref'), name: 'CanonicalComparisonThresholds' });

/**
 * The places of a request's records, by request index: each window of a record one place. A record of every record
 * of its file (`all`, a card not read yet) holds an unknown number, so it and the records after it have no place.
 * @param {readonly RibbonPlacedRecord[]} records
 * @returns {RibbonRecordPlace[]}
 */
const recordPlaces = (records) => {
  const unknownFrom = records.findIndex(({ cardinality }) => cardinality === 'all');
  return (unknownFrom < 0 ? records : records.slice(0, unknownFrom)).flatMap(({ recordKey, windows }) => (
    Array.from({ length: Math.max(1, windows.length) }, (_, window) => ({ recordKey, window }))
  ));
};

/** @param {RibbonRecordPlace} place */
const placeKey = ({ recordKey, window }) => `${window}\u0000${recordKey}`;

/** @param {unknown} value @returns {value is Record<string, unknown>} */
const isObject = (value) => value !== null && typeof value === 'object' && !Array.isArray(value);
/** @param {unknown} value @param {number} least */
const isIntegerFrom = (value, least) => Number.isInteger(value) && /** @type {number} */ (value) >= least;
/** @param {unknown} value @returns {value is RibbonRecordPlace} */
const isPlace = (value) => isObject(value) && typeof value.recordKey === 'string' && isIntegerFrom(value.window, 0);
/** @param {unknown} value @returns {value is CircularRibbonDraftComparison} */
const isDraftComparison = (value) => isObject(value) && isIntegerFrom(value.table, 0)
  && isPlace(value.query) && isPlace(value.subject) && (value.sourceName === null || typeof value.sourceName === 'string');

/**
 * Whether a value is a draft of the ribbons as Save writes it (every field). Python checks the values when the
 * request is drawn.
 * @param {unknown} value
 * @returns {value is CircularRibbonDraft}
 */
const isCircularRibbonDraft = (value) => isObject(value)
  && Array.isArray(value.comparisons) && value.comparisons.every(isDraftComparison)
  && shapeViolations(value.thresholds, THRESHOLDS_SHAPE, CANONICAL_REQUEST_DESCRIPTION.types, '').length === 0
  && (value.color === null || typeof value.color === 'string')
  && isIntegerFrom(value.colorGenome, 1)
  && (value.coloredRecords === null || (Array.isArray(value.coloredRecords) && value.coloredRecords.every(isPlace)))
  && typeof value.opacity === 'number' && isIntegerFrom(value.minLength, 0) && isIntegerFrom(value.maxCount, 1);

/**
 * A stored `adv.ribbons` read into the draft. Anything but a draft reads as none and is lost.
 * @param {unknown} value
 * @returns {FieldReading<CircularRibbonDraft | null>}
 */
export const readCircularRibbonDraft = (value) => (isCircularRibbonDraft(value)
  ? { value: cloneJsonData(value), lost: false }
  : { value: null, lost: !isUnsetValue(value) });

/**
 * The draft of a loaded request's `diagramOptions.ribbons`, which Load has checked against the request shape, with
 * the resource of each table place in order (`files.c_ribbon_tables`). A stored index that names no place (one past
 * a record of a card's every record) leaves its row or colored record out.
 * @param {CanonicalCircularRibbonOptions | null | undefined} requested
 * @param {readonly RibbonPlacedRecord[]} records The request's records, in its order.
 * @returns {{ draft: CircularRibbonDraft | null, tableResourceIds: string[] }}
 */
export const projectCircularRibbonDraft = (requested, records) => {
  if (!requested) return { draft: null, tableResourceIds: [] };
  const places = recordPlaces(records);
  /** @type {string[]} */
  const tableResourceIds = [];
  /** @param {string} resourceId */
  const tableOf = (resourceId) => {
    if (!tableResourceIds.includes(resourceId)) tableResourceIds.push(resourceId);
    return tableResourceIds.indexOf(resourceId);
  };
  /** @type {CircularRibbonDraftComparison[]} */
  const comparisons = requested.comparisons.flatMap((item) => {
    const query = places[item.queryRecordIndex];
    const subject = places[item.subjectRecordIndex];
    return query && subject
      ? [{ table: tableOf(item.resourceId), query: { ...query }, subject: { ...subject }, sourceName: item.sourceName ?? null }]
      : [];
  });
  const { comparisons: _stored, coloredRecords, ...settings } = requested;
  return {
    draft: {
      ...cloneJsonData(settings),
      comparisons,
      coloredRecords: coloredRecords === null ? null
        : coloredRecords.flatMap((index) => (places[index] ? [{ ...places[index] }] : []))
    },
    tableResourceIds
  };
};

/**
 * The request's `ribbons` of a draft, with its records placed in the request's `records`: the key only when the
 * drawing has ribbons, so the request of a drawing without them is the request it was before ribbons existed. A row
 * whose records or table the request does not hold is left out; colored records are null (the planner's answer)
 * while a record has no place.
 * @param {{ ribbons: CircularRibbonDraft | null }} adv
 * @param {readonly RibbonPlacedRecord[]} records The request's records, in its order.
 * @param {(table: number) => string | null} tableResource The resource ID of the table at a place, null without a file.
 * @returns {{ ribbons?: CanonicalCircularRibbonOptions }}
 */
export const requestCircularRibbons = ({ ribbons: draft }, records, tableResource) => {
  // Every drawing's draft holds the key (`createDefaultAdv`); `== null` reads a draft built without it as none too.
  if (draft == null) return {};
  const places = recordPlaces(records);
  const indexOf = new Map(places.map((place, index) => [placeKey(place), index]));
  /** @type {CanonicalNucleotideBlastComparison[]} */
  const comparisons = draft.comparisons.flatMap(({ table, query, subject, sourceName }) => {
    const queryRecordIndex = indexOf.get(placeKey(query));
    const subjectRecordIndex = indexOf.get(placeKey(subject));
    if (queryRecordIndex === undefined || subjectRecordIndex === undefined) return [];
    const resourceId = tableResource(table);
    return resourceId === null ? [] : [{ kind: 'nucleotideBlast', resourceId, queryRecordIndex, subjectRecordIndex, sourceName }];
  });
  const placed = places.length === records.reduce((count, { windows }) => count + Math.max(1, windows.length), 0);
  const { comparisons: _draft, coloredRecords, ...settings } = draft;
  return {
    ribbons: {
      ...cloneJsonData(settings),
      comparisons,
      coloredRecords: coloredRecords === null || !placed ? null
        : coloredRecords.flatMap((place) => {
          const index = indexOf.get(placeKey(place));
          return index === undefined ? [] : [index];
        })
    }
  };
};
