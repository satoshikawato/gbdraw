// @ts-check
import {
  annotationRecordSelectorFromValue,
  parseAnnotationRecordSelectorValue
} from './target-actions.js';
import { buildDisambiguatedRecordEntries, formatRecordLength } from '../../services/record-options.js';
import { normalizeUserFacingError } from '../../utils/error-normalization.js';
import { numberText } from '../../utils/i18n.js';
import { cardFileCount } from '../../services/linear-card-windows.js';

/**
 * @import { AnnotationRecordSelector } from '../../services/annotation-state.js'
 * @import { UserFacingError } from '../../utils/error-normalization.js'
 */

/**
 * @typedef {{
 *   key: string, value: string, label: string, recordId: string, recordLength: number | null,
 *   index: number, localIndex: number, sourceIndex?: number, sourceRecordCount?: number, sourceKey: string,
 *   backendSelector: AnnotationRecordSelector
 * }} AnnotationCatalogRecord A record a target may name; `key` survives reorders, `value` is the record ID or `#<n>`;
 *   a Linear record has its card's place among the drawn cards (`sourceIndex`) and the records of its card's file
 *   (`sourceRecordCount`), which Generate's request reads (`catalogCardRecord`).
 * @typedef {{ code: string, context: Record<string, any> }} AnnotationCatalogIssue A producer diagnostic.
 * @typedef {{
 *   mode?: string, status: string, records: AnnotationCatalogRecord[],
 *   issues: AnnotationCatalogIssue[], requiresSelection: boolean, signature?: string,
 *   omittedRecordKeys?: string[]
 * }} AnnotationRecordCatalog `status` is 'ready', 'loading', or 'error'. `records` are the
 *   drawn records; `omittedRecordKeys` are the keys of the OFF records (record selection), whose
 *   annotations stay in the draft and leave the request.
 * @typedef {{
 *   sourceKey?: string, hasInput: boolean, status: string, error?: UserFacingError | '', selector?: string,
 *   records?: Record<string, any>[], drawn?: boolean, omittedRecords?: Record<string, unknown>[]
 * }} AnnotationCatalogSource A discovered input: the Circular discovery state or a Linear source.
 *   Each record carries `recordId` or `record_id`, `recordLength` or `record_length`, and `selector`.
 *   A Linear source with `drawn: false` is an OFF card; the Circular source lists its OFF records
 *   in `omittedRecords`.
 * @typedef {{ name?: unknown, size?: unknown }} FileFingerprintInput The name and size of a chosen input file.
 * @typedef {{
 *   sourceKey: string, localIndex: number, key: string, recordId: string, recordLength: number | null
 * }} SourceRecord A record of one source before the catalog numbers it.
 * @typedef {object} AnnotationRecordCatalogOptions
 * @property {string} [mode] 'linear' selects `linearSources`; anything else `circularSource`.
 * @property {AnnotationCatalogSource | null} [circularSource]
 * @property {AnnotationCatalogSource[]} [linearSources]
 */

/** @param {unknown} value */
const cleanText = (value) => String(value ?? '').trim();
// Catalog issues are producer diagnostics ({ code, context }); wording stays
// with the error normalizer.
/**
 * @param {string} code
 * @param {AnnotationCatalogIssue['context']} [context]
 * @returns {AnnotationCatalogIssue}
 */
const catalogIssue = (code, context = {}) => ({ code, context });
// The catalog says what the normalizer says (a refused file read is INPUT_UNREADABLE at
// its read owner); a missing error is a falsy thrown value, unknown as Circular discovery
// records it.
/**
 * @param {unknown} error
 * @param {AnnotationCatalogIssue['context']} [context]
 */
const discoveryIssue = (error, context = {}) => {
  // The argument is truthy, so the model is not null.
  const model = /** @type {UserFacingError} */ (normalizeUserFacingError(error || { code: 'UNKNOWN' }));
  return catalogIssue(model.code, { ...model.context, ...context });
};
/** @param {FileFingerprintInput | null | undefined} file */
const fileFingerprint = (file) => file
  ? [String(file.name || ''), Number(file.size || 0)]
  : null;

/**
 * @param {{
 *   scope: unknown, uid?: unknown, inputType?: unknown,
 *   primaryFile?: FileFingerprintInput | null, pairedFile?: FileFingerprintInput | null
 * }} input
 * @returns {string}
 */
export const annotationSourceKey = ({
  scope,
  uid = '',
  inputType = 'gb',
  primaryFile = null,
  pairedFile = null
}) => JSON.stringify([
  cleanText(scope),
  cleanText(uid),
  cleanText(inputType),
  fileFingerprint(primaryFile),
  fileFingerprint(pairedFile)
]);

/**
 * @param {NonNullable<AnnotationCatalogSource['records']>[number] | null | undefined} record
 * @param {number} fallbackIndex
 * @param {string} sourceKey
 * @returns {SourceRecord}
 */
const normalizeRecord = (record, fallbackIndex, sourceKey) => {
  const length = Number(record?.recordLength ?? record?.record_length);
  const selector = cleanText(record?.selector) || `#${fallbackIndex + 1}`;
  const parsedSelector = parseAnnotationRecordSelectorValue(selector).selector;
  const localIndex = parsedSelector?.kind === 'recordIndex' ? parsedSelector.index : fallbackIndex;
  const recordId = cleanText(record?.recordId ?? record?.record_id) || `Record_${fallbackIndex + 1}`;
  const recordLength = Number.isInteger(length) && length > 0 ? length : null;
  return {
    sourceKey,
    localIndex,
    key: `${sourceKey}::${JSON.stringify([localIndex, recordId, recordLength])}`,
    recordId,
    recordLength
  };
};

/**
 * @param {Pick<AnnotationCatalogSource, 'sourceKey' | 'records'> | null | undefined} source
 * @param {string} fallbackSourceKey
 * @returns {SourceRecord[]}
 */
const sourceRecords = (source, fallbackSourceKey) => (
  (Array.isArray(source?.records) ? source.records : [])
    .map((record, index) => normalizeRecord(
      record,
      index,
      cleanText(source?.sourceKey) || fallbackSourceKey
    ))
);

/**
 * @param {SourceRecord[]} records
 * @param {unknown} selectorValue
 */
const selectSourceRecords = (records, selectorValue) => {
  const parsed = parseAnnotationRecordSelectorValue(selectorValue);
  if (parsed.error) return { records: [], error: 'SELECTOR_FORMAT', explicit: true };
  const selector = parsed.selector;
  if (!selector) return { records, error: '', explicit: false };
  if (selector.kind === 'recordIndex') {
    const selected = records.find((record) => record.localIndex === selector.index);
    return {
      records: selected ? [selected] : [],
      error: selected ? '' : 'OUT_OF_RANGE',
      explicit: true
    };
  }
  const matches = records.filter((record) => record.recordId === selector.value);
  if (matches.length !== 1) {
    return {
      records: [],
      error: matches.length > 1 ? 'AMBIGUOUS' : 'NO_MATCH',
      explicit: true
    };
  }
  return { records: matches, error: '', explicit: true };
};

/**
 * The catalog keys of the records a source selects (all its records without a
 * selector), as an annotation binds them; also those of an OFF record, which
 * the catalog leaves out (record selection).
 * @param {AnnotationCatalogSource} source
 * @param {string} fallbackSourceKey
 * @returns {string[]}
 */
export const annotationRecordKeysOf = (source, fallbackSourceKey) => (
  selectSourceRecords(sourceRecords(source, fallbackSourceKey), source?.selector).records
    .map((record) => record.key)
);

/**
 * The selector an annotation names each of a request's drawn records by (`selector` is its `#<n>`): its record ID when
 * no other drawn record has it, else its `#<n>`. The catalog names the draft's records so, and Sequence search the
 * records of the shown Result (`resultRecordBindings`).
 * @template {{ recordId: string, selector: string }} T
 * @param {readonly T[]} records
 */
export const withRecordSelectors = (records) => buildDisambiguatedRecordEntries(records).map((record) => ({
  ...record,
  // `value` is a safe record ID or `#<n>`, never an unspecified token, so it parses to a selector.
  backendSelector: /** @type {AnnotationRecordSelector} */ (annotationRecordSelectorFromValue(record.value))
}));

/**
 * @param {(SourceRecord & { sourceIndex?: number, sourceRecordCount?: number })[]} records
 * @returns {AnnotationCatalogRecord[]}
 */
const finalizeRecords = (records) => withRecordSelectors(records.map((record, index) => ({ ...record, selector: `#${index + 1}` })))
  .map((record, index) => ({
    ...record,
    index,
    label: `#${numberText(index + 1)} · ${record.recordId}${record.recordLength ? ` · ${formatRecordLength(record.recordLength)}` : ''}`
  }));

/**
 * @param {AnnotationCatalogIssue[]} issues
 * @param {(AnnotationCatalogSource | null | undefined)[]} sources
 */
const catalogStatus = (issues, sources) => {
  if (issues.length === 0) return 'ready';
  if (sources.some((source) => source?.status === 'error')) return 'error';
  return sources.some((source) => source?.status === 'loading') ? 'loading' : 'error';
};

// `inputOrdinal` is the card number; `sourceIndex` counts the drawn cards, as
// the request's record files do (materializeLinearRecordFiles).
/**
 * @param {AnnotationCatalogSource[] | null | undefined} sources
 * @returns {AnnotationRecordCatalog}
 */
const buildLinearCatalog = (sources) => {
  const normalizedSources = Array.isArray(sources) ? sources : [];
  /** @type {(SourceRecord & { sourceIndex: number, sourceRecordCount: number })[]} */
  const records = [];
  /** @type {AnnotationCatalogIssue[]} */
  const issues = [];
  /** @type {string[]} */
  const omittedRecordKeys = [];
  let sourceIndex = -1;
  normalizedSources.forEach((source, cardIndex) => {
    const inputOrdinal = cardIndex + 1;
    if (source?.drawn === false) {
      if (source.status !== 'ready') return;
      omittedRecordKeys.push(...annotationRecordKeysOf(source, `linear-source-${inputOrdinal}`));
      return;
    }
    sourceIndex += 1;
    if (!source?.hasInput) {
      issues.push(catalogIssue('INPUT_REQUIRED', { inputOrdinal }));
      return;
    }
    if (source?.status !== 'ready') {
      issues.push(source?.status === 'error'
        ? discoveryIssue(source?.error, { inputOrdinal })
        : catalogIssue('RECORD_SELECTION', { inputOrdinal, reason: 'DISCOVERY_PENDING' }));
      return;
    }
    const availableRecords = sourceRecords(source, `linear-source-${inputOrdinal}`);
    if (availableRecords.length === 0) {
      issues.push(catalogIssue('NO_RECORDS', { inputOrdinal }));
      return;
    }
    const selected = selectSourceRecords(availableRecords, source?.selector);
    if (selected.error) {
      issues.push(catalogIssue('RECORD_SELECTION', { inputOrdinal, reason: selected.error }));
      return;
    }
    // Null only when nothing is selected, which adds no record.
    const sourceRecordCount = cardFileCount(availableRecords, selected.records);
    if (sourceRecordCount === null) return;
    records.push(...selected.records.map((record) => ({ ...record, sourceIndex, sourceRecordCount })));
  });
  const finalized = finalizeRecords(records);
  return {
    mode: 'linear',
    status: catalogStatus(issues, normalizedSources),
    records: finalized,
    issues,
    requiresSelection: finalized.length > 1,
    signature: finalized.map((record) => record.key).join('|'),
    omittedRecordKeys
  };
};

// circularSource.records are the records the Circular request draws
// (resolveCircularRequestRecordSet); several records need an explicit target.
/**
 * @param {AnnotationCatalogSource | null | undefined} source
 * @returns {AnnotationRecordCatalog}
 */
const buildCircularCatalog = (source) => {
  /** @type {AnnotationCatalogIssue[]} */
  const issues = [];
  if (!source?.hasInput) {
    issues.push(catalogIssue('INPUT_REQUIRED'));
  } else if (source?.status !== 'ready') {
    issues.push(source?.status === 'error'
      ? discoveryIssue(source?.error)
      : catalogIssue('RECORD_SELECTION', { reason: 'DISCOVERY_PENDING' }));
  }
  const records = issues.length === 0 ? finalizeRecords(sourceRecords(source, 'circular-source')) : [];
  return {
    mode: 'circular',
    status: issues.length === 0 ? 'ready' : (source?.status === 'loading' ? 'loading' : 'error'),
    records,
    issues,
    requiresSelection: records.length > 1,
    signature: records.map((record) => record.key).join('|'),
    omittedRecordKeys: issues.length === 0
      ? sourceRecords({ ...source, records: source?.omittedRecords }, 'circular-source')
        .map((record) => record.key)
      : []
  };
};

/**
 * @param {AnnotationRecordCatalogOptions} [options]
 * @returns {AnnotationRecordCatalog}
 */
export const buildAnnotationRecordCatalog = ({
  mode,
  circularSource = null,
  linearSources = []
} = {}) => (
  cleanText(mode) === 'linear'
    ? buildLinearCatalog(linearSources)
    : buildCircularCatalog(circularSource)
);
