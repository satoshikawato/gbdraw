// @ts-check
import { numberText } from '../utils/i18n.js';
import { classifyOptionalNumber } from '../utils/optional-positive-number.js';

/** @import { FeatureLabelFields } from './feature-metadata-extraction.js' */

/**
 * A feature or Orthogroup member row: Python and JSON fields read by name.
 * @typedef {{
 *   [field: string]: unknown,
 *   selector?: FeatureSelector | null,
 *   qualifiers?: unknown,
 *   location_parts?: unknown
 * }} FeatureLike
 */
/**
 * The selector a Python feature row carries beside its fields.
 * @typedef {{
 *   [field: string]: unknown,
 *   hash?: unknown,
 *   location?: unknown,
 *   record_location?: unknown,
 *   qualifiers?: unknown
 * }} FeatureSelector
 */
/**
 * A feature row of the Features list, as the feature color actions read it: its label fields
 * (`FeatureLabelFields`, its type among them) and its rendered id (null for the row-less placeholder
 * of the Legend popup's count), beside the Python fields that rule matching reads by name.
 * @typedef {Readonly<Record<string, unknown> & FeatureLabelFields> & { svg_id?: string | null }} ColorFeature
 */
/**
 * What a feature search matched in one feature: the field's label, its value, and the matched text
 * (`runFeatureSearch` of app/feature-search/search-core.js writes it; the Web state keeps it per match).
 * @typedef {object} SearchMatchDetail
 * @property {string} label The field's label; never empty (each search item is written with its field's label).
 * @property {string} value The field's value; never blank (a search item skips an empty or blank value).
 * @property {string} match
 */

/**
 * @param {unknown} value
 * @returns {string[]}
 */
export const normalizeStringArray = (value) => {
  if (Array.isArray(value)) {
    return value
      .filter((item) => item !== null && item !== undefined)
      .map((item) => String(item));
  }
  if (value === null || value === undefined || value === '') return [];
  return [String(value)];
};

/** @param {unknown} value The first text of a value or of a list of values, trimmed ('' when none). */
const firstValueText = (value) => {
  /** @param {unknown} entry */
  const text = (entry) => String(entry === null || entry === undefined ? '' : entry).trim();
  if (!Array.isArray(value)) return text(value);
  for (const entry of value) {
    if (text(entry)) return text(entry);
  }
  return '';
};

/**
 * The raw value of a feature's qualifier `normalizedKey` (a lower-case name): the qualifier of that name when it holds
 * a value, else of a name that differs only in case, as Python's selectors match a qualifier
 * (`gbdraw/features/selector_values.py`). The Web's feature rows carry their qualifiers under lower-case names
 * (`gbdraw/web_support/feature_metadata.py`), so for them the second lookup finds nothing.
 * @param {FeatureLike} feature
 * @param {string} normalizedKey
 * @returns {unknown} undefined when no qualifier holds a value
 */
const qualifierValueOf = (feature, normalizedKey) => {
  const qualifiers = feature.qualifiers && typeof feature.qualifiers === 'object' && !Array.isArray(feature.qualifiers)
    ? /** @type {{ [name: string]: unknown }} */ (feature.qualifiers) // an object of qualifier values, checked just above
    : {};
  /** @param {string} name */
  const held = (name) => Object.prototype.hasOwnProperty.call(qualifiers, name)
    && qualifiers[name] !== null && qualifiers[name] !== undefined;
  if (held(normalizedKey)) return qualifiers[normalizedKey];
  const matchingKey = Object.keys(qualifiers).find((candidate) => candidate.toLowerCase() === normalizedKey && held(candidate));
  return matchingKey === undefined ? undefined : qualifiers[matchingKey];
};

/**
 * The first value of a feature's field `key`, else of its qualifier `key` (`qualifierValueOf`).
 * @param {FeatureLike | null | undefined} feature
 * @param {unknown} key
 * @returns {string}
 */
export const getQualifierFirstValue = (feature, key) => {
  const normalizedKey = String(key ?? '').trim().toLowerCase();
  if (!feature || !normalizedKey) return '';
  const direct = Object.prototype.hasOwnProperty.call(feature, normalizedKey) ? feature[normalizedKey] : undefined;
  if (direct !== null && direct !== undefined && direct !== '') return firstValueText(direct);
  return firstValueText(qualifierValueOf(feature, normalizedKey));
};

/**
 * The caption of a feature with no name: its type and location ("CDS at
 * 1..300"). It is data, not UI text: a Legend row and a default label take it
 * into the figure and the Session, which read alike in every UI language
 * (PD-OI-106), so it is not translated.
 * @param {FeatureLike | null | undefined} feature
 */
export const unnamedFeatureCaption = (feature) => `${feature?.type} at ${formatFeatureRange(feature)}`;

/** @param {FeatureLike | null | undefined} feature */
export const getFeatureCaption = (feature) => {
  const caption = firstNonInternalProteinDisplayText(
    feature?.label,
    feature?.display_label,
    feature?.displayLabel,
    feature?.product,
    feature?.gene,
    feature?.locus_tag,
    feature?.note
  );
  return caption || unnamedFeatureCaption(feature);
};

// Python owns `location_parts[].display` (1-based INSDC). A feature without
// parts is one part spanning its own interval.
/**
 * @param {FeatureLike | null | undefined} feature
 * @returns {(FeatureLike | null | undefined)[]}
 */
const featureLocationParts = (feature) => (
  Array.isArray(feature?.location_parts) && feature.location_parts.length
    ? feature.location_parts
    : [feature]
);

const NON_ASCII = /[^\x00-\x7F]/;

/**
 * The one reader of a start or end coordinate (PT-OD14, PT-OD23): a number or
 * ASCII number text, truncated toward zero. Anything else is missing (null):
 * a missing, null or blank value, a boolean, other text (other digits,
 * underscores, hex, any non-ASCII character), a non-finite number, and a
 * truncation beyond the safe integers. A reader must not take a missing bound
 * as 0 (OV-968, OV-1010). The twin of `_location_part_number` in
 * gbdraw/render/interactive_svg.py (tests/fixtures/location-parts-vectors.json);
 * the Interactive SVG runtime cannot import it and keeps one copy
 * (`locationPartBound` in standalone-interactivity-assets.js).
 * @param {unknown} value
 * @returns {number | null}
 */
export const locationPartNumber = (value) => {
  // Any non-ASCII text is missing, spaces included: Python and JavaScript strip different Unicode spaces.
  if (typeof value === 'string' && NON_ASCII.test(value)) return null;
  const number = classifyOptionalNumber(value).value ?? null;
  if (number === null) return null;
  // `|| 0` turns the -0 of a negative fraction into 0, as Python's int() does.
  const truncated = Math.trunc(number) || 0;
  return Number.isSafeInteger(truncated) ? truncated : null;
};

/**
 * `locationPartNumber` of a part's field, NaN when missing.
 * @param {unknown} part A location part, a feature read as its one part, or a
 *   Similarity Group member row.
 * @param {'start' | 'end'} field
 * @returns {number}
 */
export const locationPartBound = (part, field) => (
  locationPartNumber(part && typeof part === 'object' ? /** @type {Record<string, unknown>} */ (part)[field] : undefined)
  ?? NaN
);

/**
 * A member's strand as a FASTA header and a location text write it: `+` or `-`, else the text it holds.
 * @param {unknown} strand
 */
export const normalizeMemberStrand = (strand) => {
  if (strand === -1 || String(strand).trim() === '-1') return '-';
  if (strand === 1 || String(strand).trim() === '1') return '+';
  return String(strand ?? '').trim();
};

/**
 * The 1-based `start..end` text of a Similarity group member (or any part),
 * read with `locationPartNumber`. A bound that does not read shows its stored
 * text, and when one side is empty the other shows alone, so a missing start
 * never reads as position 1 (OV-1015). The member popup, the feature popup's
 * member table and the Similarity drawer show this text.
 * @param {unknown} part
 * @param {boolean} [grouped] Group the digits by thousands (`numberText`);
 *   plain digits when omitted.
 * @returns {string}
 */
export const locationRangeText = (part, grouped = false) => {
  if (!part || typeof part !== 'object') return '';
  const fields = /** @type {Record<string, unknown>} */ (part);
  /** @param {unknown} value @param {number} shift */
  const boundText = (value, shift) => {
    const bound = locationPartNumber(value);
    if (bound === null) return String(value === null || value === undefined ? '' : value).trim();
    return grouped ? numberText(bound + shift) : String(bound + shift);
  };
  const startText = boundText(fields.start, 1);
  const endText = boundText(fields.end, 0);
  return startText && endText ? `${startText}..${endText}` : startText || endText;
};

// The 1-based coordinates of every part, without the strand. Also the location
// of an unnamed feature's caption (`unnamedFeatureCaption`). Coordinates, not a
// shown list: they keep this order and these bytes in every UI language (PD-OI-106).
/** @param {FeatureLike | null | undefined} feature */
export const formatFeatureRange = (feature) => featureLocationParts(feature).map((part) => {
  const display = String(part?.display || '').trim();
  if (display) return display;
  const start = locationPartBound(part, 'start');
  const end = locationPartBound(part, 'end');
  return Number.isFinite(start) && Number.isFinite(end) ? `${start + 1}..${end}` : '';
}).filter(Boolean).join(', ');

/** @param {FeatureLike | null | undefined} feature */
export const formatFeatureLocation = (feature) => {
  const range = formatFeatureRange(feature);
  const strand = String(feature?.strand || '').trim();
  return range && strand ? `${range} (${strand})` : range;
};

/** @param {FeatureLike | null | undefined} feature */
export const formatFeatureLength = (feature) => {
  let length = 0;
  for (const part of featureLocationParts(feature)) {
    const start = locationPartBound(part, 'start');
    const end = locationPartBound(part, 'end');
    if (!Number.isFinite(start) || !Number.isFinite(end) || end < start) return '';
    length += end - start;
  }
  return `${numberText(Math.round(length))} bp`;
};

/**
 * @param {...unknown} values
 * @returns {string}
 */
const firstFeatureText = (...values) => {
  for (const value of values) {
    if (Array.isArray(value)) {
      const nested = firstFeatureText(...value);
      if (nested) return nested;
      continue;
    }
    const text = String(value === null || value === undefined ? '' : value).trim();
    if (text) return text;
  }
  return '';
};

const LINEAR_RENDERED_RECORD_SUFFIX = /_record_\d+$/i;
// Python `instance_svg_id` appends `__instance_<instance>_<digest>` to a
// duplicated record's or feature's rendered id.
const RENDERED_INSTANCE_SUFFIX = /__instance_.*$/;

/** @param {FeatureLike} feature */
const renderedFeatureId = (feature) => firstFeatureText(
  feature.rendered_svg_id,
  feature.renderedSvgId,
  feature.rendered_feature_svg_id,
  feature.renderedFeatureSvgId,
  feature.svg_id,
  feature.svgId
);

/** @param {FeatureLike | null | undefined} feature */
export const getFeatureHashCandidates = (feature) => {
  if (!feature || typeof feature !== 'object') return [];

  const renderedId = renderedFeatureId(feature);
  const generationId = renderedId.replace(LINEAR_RENDERED_RECORD_SUFFIX, '');

  return [...new Set([generationId, renderedId].filter(Boolean))];
};

// The hash in a feature's rendered ID: no record or instance suffix. A feature
// catalog before the one feature-hash builder (OV-401) drew a cropped or
// reverse-complemented record with its drawn location's hash here.
/** @param {FeatureLike | null | undefined} feature */
export const getRenderedFeatureHash = (feature) => (
  !feature || typeof feature !== 'object'
    ? ''
    : renderedFeatureId(feature)
      .replace(RENDERED_INSTANCE_SUFFIX, '')
      .replace(LINEAR_RENDERED_RECORD_SUFFIX, '')
);

// The hash Python's `hash` rule qualifier matches (`get_feature_hash`): the
// feature's source-record hash, which duplicates of one record share
// (PD-OI-069), whatever crop or orientation its record is drawn with.
/** @param {FeatureLike | null | undefined} feature */
export const getFeatureColorRuleHash = (feature) => (
  !feature || typeof feature !== 'object'
    ? ''
    : firstFeatureText(feature.selector?.hash) || getRenderedFeatureHash(feature)
);

/**
 * @param {FeatureLike | null | undefined} feature
 * @param {...string} keys
 * @returns {string}
 */
const directFeatureValue = (feature, ...keys) => {
  if (!feature || typeof feature !== 'object') return '';
  for (const key of keys) {
    const value = firstFeatureText(feature[key]);
    if (value) return value;
  }
  return '';
};

const RUNTIME_PROTEIN_HANDLE_RE = /^h_[a-z2-7]{26}$/;
const FEATURE_ANALYSIS_ID_RE = /^f_[0-9a-f]{64}$/;
// Keep unsupported historical shapes from leaking through display-only fallbacks.
const UNSUPPORTED_HISTORICAL_PROTEIN_ID_RE =
  /@[^|]+\|.+~f_[0-9a-f]{64}$/;
const GENERATED_PROTEIN_ID_RE =
  /^(?:gbd_r\d+_(?:cds\d+|unit\d+)|p_.+_\d+_\d+_-?\d+_[0-9a-f]{12}(?:_\d+)?)$/i;

/** @param {unknown} value */
export const isInternalProteinDisplayId = (value) => {
  const text = firstFeatureText(value);
  return Boolean(
    text &&
    (
      RUNTIME_PROTEIN_HANDLE_RE.test(text) ||
      FEATURE_ANALYSIS_ID_RE.test(text) ||
      text.startsWith('p_r_') ||
      UNSUPPORTED_HISTORICAL_PROTEIN_ID_RE.test(text) ||
      GENERATED_PROTEIN_ID_RE.test(text)
    )
  );
};

/**
 * @param {...unknown} values
 * @returns {string}
 */
const firstNonInternalProteinDisplayText = (...values) => {
  for (const value of values) {
    if (Array.isArray(value)) {
      const nested = firstNonInternalProteinDisplayText(...value);
      if (nested) return nested;
      continue;
    }
    const text = firstFeatureText(value);
    if (text && !isInternalProteinDisplayId(text)) return text;
  }
  return '';
};

/**
 * @param {FeatureLike | null | undefined} feature
 * @param {...string} keys
 * @returns {string}
 */
const directFeatureDisplayValue = (feature, ...keys) => {
  if (!feature || typeof feature !== 'object') return '';
  for (const key of keys) {
    const value = firstNonInternalProteinDisplayText(feature[key]);
    if (value) return value;
  }
  return '';
};

/**
 * @param {FeatureLike | null | undefined} feature
 * @param {unknown} key
 * @returns {string}
 */
const getFeatureQualifierDisplayValue = (feature, key) => {
  const normalizedKey = String(key || '').trim().toLowerCase();
  if (!feature || !normalizedKey) return '';
  return firstNonInternalProteinDisplayText(qualifierValueOf(feature, normalizedKey));
};

/**
 * @param {FeatureLike | null | undefined} feature
 * @param {FeatureLike | null} [member]
 * @param {string} [fallback]
 * @returns {string}
 */
export const resolveDisplayProteinId = (feature, member = null, fallback = '') =>
  firstNonInternalProteinDisplayText(
    directFeatureDisplayValue(feature, 'displayProteinId', 'display_protein_id'),
    directFeatureDisplayValue(member, 'displayProteinId', 'display_protein_id'),
    directFeatureDisplayValue(feature, 'sourceProteinId', 'source_protein_id'),
    directFeatureDisplayValue(member, 'sourceProteinId', 'source_protein_id'),
    getFeatureQualifierDisplayValue(feature, 'protein_id'),
    directFeatureDisplayValue(feature, 'locusTag', 'locus_tag'),
    getFeatureQualifierDisplayValue(feature, 'locus_tag'),
    directFeatureDisplayValue(member, 'locusTag', 'locus_tag'),
    directFeatureDisplayValue(feature, 'geneId', 'gene_id'),
    getFeatureQualifierDisplayValue(feature, 'gene_id'),
    directFeatureDisplayValue(member, 'geneId', 'gene_id'),
    directFeatureDisplayValue(feature, 'oldLocusTag', 'old_locus_tag'),
    getFeatureQualifierDisplayValue(feature, 'old_locus_tag'),
    directFeatureDisplayValue(member, 'oldLocusTag', 'old_locus_tag'),
    directFeatureDisplayValue(feature, 'ID'),
    getFeatureQualifierDisplayValue(feature, 'ID'),
    directFeatureDisplayValue(feature, 'Name', 'name'),
    getFeatureQualifierDisplayValue(feature, 'Name'),
    directFeatureDisplayValue(feature, 'Parent', 'parent'),
    getFeatureQualifierDisplayValue(feature, 'Parent'),
    directFeatureDisplayValue(feature, 'gene'),
    getFeatureQualifierDisplayValue(feature, 'gene'),
    directFeatureDisplayValue(member, 'gene'),
    directFeatureDisplayValue(member, 'label'),
    directFeatureDisplayValue(feature, 'proteinId', 'protein_id'),
    directFeatureDisplayValue(member, 'proteinId', 'protein_id'),
    fallback
  );

// A feature's own protein ID, for a row labeled Protein ID: unlike
// resolveDisplayProteinId, never its locus tag, gene, or other identifier.
// The Interactive SVG mirrors it (featureProteinId).
/**
 * @param {Record<string, any> | null | undefined} feature
 * @param {Record<string, any> | null} [member]
 * @returns {string}
 */
export const resolveFeatureProteinId = (feature, member = null) =>
  firstNonInternalProteinDisplayText(
    directFeatureDisplayValue(feature, 'displayProteinId', 'display_protein_id'),
    directFeatureDisplayValue(member, 'displayProteinId', 'display_protein_id'),
    directFeatureDisplayValue(feature, 'sourceProteinId', 'source_protein_id'),
    directFeatureDisplayValue(member, 'sourceProteinId', 'source_protein_id'),
    getFeatureQualifierDisplayValue(feature, 'protein_id'),
    directFeatureDisplayValue(feature, 'proteinId', 'protein_id'),
    directFeatureDisplayValue(member, 'proteinId', 'protein_id')
  );

/**
 * @param {FeatureLike | null | undefined} feature
 * @param {FeatureLike | null} [member]
 * @param {string} [fallback]
 * @returns {string}
 */
export const resolveInternalProteinId = (feature, member = null, fallback = '') => firstFeatureText(
  directFeatureValue(feature, 'proteinId', 'protein_id'),
  directFeatureValue(member, 'proteinId', 'protein_id'),
  fallback
);
