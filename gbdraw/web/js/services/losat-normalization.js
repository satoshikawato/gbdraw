// @ts-check
import { CANONICAL_REQUEST_DESCRIPTION } from '../contracts/request-shape.generated.js';
import { readSpelling } from '../utils/contract-shape.js';
import { diagnosticError } from '../utils/error-normalization.js';
import { msg } from '../utils/i18n.js';
/** @import { CanonicalCollinearityParameters, CanonicalLosslessCollinearityParameters, CanonicalProteinComparisonSettings } from '../contracts/request.generated.js' */
/** @import { FieldReader } from '../utils/field-reading.js' */
/** @import { LiteralShape, ObjectShape } from '../utils/contract-shape.js' */

/**
 * The five comparison settings whose other spellings Python reads
 * (`read_spelling`); the Web reads them from the generated description, so it
 * reads exactly what Python reads (OV-776).
 * @typedef {'collinearityUnitMode' | 'collinearityAnchorMode' | 'collinearitySearchScope'
 *   | 'collinearityColorMode' | 'orthogroupMembershipMode'} ComparisonSettingName
 */
const COMPARISON_SETTINGS_SHAPE = /** @type {ObjectShape} */ (CANONICAL_REQUEST_DESCRIPTION.types.CanonicalProteinComparisonSettings);
const COMPARISON_SETTINGS = COMPARISON_SETTINGS_SHAPE.fields;
/**
 * What a stored comparison without the inference flag held (its description
 * default): it inferred its Collinear groups. A fresh draft reads
 * `FRESH_PROTEIN_COMPARISON_DEFAULTS` instead.
 */
export const ABSENT_COLLINEAR_INFER_ORTHOGROUPS = /** @type {boolean} */ (
  /** @type {NonNullable<ObjectShape['defaults']>} */ (COMPARISON_SETTINGS_SHAPE.defaults).collinearInferOrthogroups
);
/**
 * What unset collinearity parameters read as: the defaults Python's encoder
 * writes for them (their description default), as every Python reader reads
 * None. Requests main's Python writer saved hold null (OV-3382).
 */
const UNSET_COLLINEARITY_PARAMS = /** @type {CanonicalCollinearityParameters} */ (
  /** @type {NonNullable<ObjectShape['defaults']>} */ (COMPARISON_SETTINGS_SHAPE.defaults).collinearityParams
);
/**
 * A stored comparison's collinearity parameters, null read as the defaults.
 * @template T
 * @param {T} value
 * @returns {Exclude<T, null> | CanonicalCollinearityParameters}
 */
export const readStoredCollinearityParams = (value) => (
  value === null ? UNSET_COLLINEARITY_PARAMS : /** @type {Exclude<T, null>} */ (value)
);
/**
 * The value of setting `key` in a stored comparison's `settings`: the one they hold, else the description default of
 * an optional setting, as Python's `stored_protein_setting` reads it (a request without the match extent draws whole
 * CDSs); undefined for a required setting they do not hold.
 * @param {Readonly<Record<string, unknown>>} settings
 * @param {string} key
 * @returns {unknown}
 */
export const storedComparisonSetting = (settings, key) => {
  if (Object.hasOwn(settings, key)) return settings[key];
  return COMPARISON_SETTINGS_SHAPE.optional.includes(key) ? COMPARISON_SETTINGS_SHAPE.defaults?.[key] : undefined;
};
/** @typedef {NonNullable<CanonicalProteinComparisonSettings['proteinBlastpMatchExtent']>} ProteinBlastpMatchExtent */
/** The LOSATP Pairwise match extents, in the request description's order (issue #2166). */
export const PROTEIN_BLASTP_MATCH_EXTENTS = /** @type {readonly ProteinBlastpMatchExtent[]} */ (
  /** @type {LiteralShape} */ (COMPARISON_SETTINGS.proteinBlastpMatchExtent).values
);
/** The match extent of a comparison without the setting: whole CDSs. */
export const DEFAULT_PROTEIN_BLASTP_MATCH_EXTENT = /** @type {ProteinBlastpMatchExtent} */ (
  storedComparisonSetting({}, 'proteinBlastpMatchExtent')
);
/**
 * A LOSATP Pairwise match extent; an absent one (undefined) reads as whole CDSs, as a stored setting without it does,
 * and any other value is refused as Python refuses `--losatp_match_extent`.
 * @param {unknown} value
 * @returns {ProteinBlastpMatchExtent}
 */
export const requireProteinBlastpMatchExtent = (value) => {
  if (value === undefined) return DEFAULT_PROTEIN_BLASTP_MATCH_EXTENT;
  const extent = PROTEIN_BLASTP_MATCH_EXTENTS.find((item) => item === value);
  if (extent === undefined) {
    throw diagnosticError('COMPARISON_INPUT', { field: 'losatp_match_extent', reason: 'CHOICE' });
  }
  return extent;
};
/**
 * Each of the five is a literal with spellings (tests/web/current-option-values.test.mjs).
 * @param {ComparisonSettingName} name
 */
const settingShape = (name) => /** @type {LiteralShape} */ (COMPARISON_SETTINGS[name]);

/**
 * The name of setting `name` that `value` spells, or null.
 * @template {ComparisonSettingName} K
 * @param {K} name
 * @param {unknown} value
 * @returns {CanonicalProteinComparisonSettings[K] | null}
 */
export const readComparisonSetting = (name, value) => (
  // `readSpelling` returns one of the setting's values, which its typedef lists.
  /** @type {CanonicalProteinComparisonSettings[K] | null} */ (readSpelling(value, settingShape(name)))
);

/**
 * The name of setting `name` that `value` spells; a value Python does not read
 * is refused with the diagnostic of its input `field`.
 * @template {ComparisonSettingName} K
 * @param {K} name
 * @param {unknown} value
 * @param {string} field
 * @returns {CanonicalProteinComparisonSettings[K]}
 */
export const requireComparisonSetting = (name, value, field) => {
  const read = readComparisonSetting(name, value);
  if (read === null) throw diagnosticError('INPUT_INVALID', { field, reason: field.toUpperCase() });
  return read;
};

/**
 * Each reader also says whether the stored value was lost (BA-D25): a value
 * Python does not read is the setting's default (its blank spelling).
 * @template {ComparisonSettingName} K
 * @param {K} name
 * @returns {FieldReader<CanonicalProteinComparisonSettings[K]>}
 */
const comparisonSettingReader = (name) => {
  // Each of the five has a blank spelling, so an unset value reads as a name.
  const unset = /** @type {CanonicalProteinComparisonSettings[K]} */ (readComparisonSetting(name, null));
  return (value) => {
    const read = readComparisonSetting(name, value);
    return read === null ? { value: unset, lost: true } : { value: read, lost: false };
  };
};

export const readCollinearUnitMode = comparisonSettingReader('collinearityUnitMode');
export const readCollinearAnchorMode = comparisonSettingReader('collinearityAnchorMode');
export const readCollinearSearchScope = comparisonSettingReader('collinearitySearchScope');
export const readCollinearColorMode = comparisonSettingReader('collinearityColorMode');
export const readOrthogroupMembershipMode = comparisonSettingReader('orthogroupMembershipMode');
// The default anchor mode: the setting's blank spelling.
export const DEFAULT_COLLINEAR_ANCHOR_MODE = readCollinearAnchorMode(null).value;

/** @typedef {CanonicalLosslessCollinearityParameters['mergeOrientation']} CollinearMergeOrientation */
// The merge orientation of the Collinear parameters, a literal with spellings
// ("either" reads as "strand", OV-2301).
const MERGE_ORIENTATION = /** @type {LiteralShape} */ (
  /** @type {ObjectShape} */ (CANONICAL_REQUEST_DESCRIPTION.types.CanonicalLosslessCollinearityParameters).fields.mergeOrientation
);
/**
 * The merge orientation `value` spells, or null.
 * @param {unknown} value
 * @returns {CollinearMergeOrientation | null}
 */
const readMergeOrientationSpelling = (value) => (
  // `readSpelling` returns one of the literal's values, which the typedef lists.
  /** @type {CollinearMergeOrientation | null} */ (readSpelling(value, MERGE_ORIENTATION))
);
// The default merge orientation: the literal's blank spelling.
export const DEFAULT_MERGE_ORIENTATION = /** @type {CollinearMergeOrientation} */ (readMergeOrientationSpelling(null));
/** @type {FieldReader<CollinearMergeOrientation>} */
export const readCollinearMergeOrientation = (value) => {
  const read = readMergeOrientationSpelling(value);
  return read === null ? { value: DEFAULT_MERGE_ORIENTATION, lost: true } : { value: read, lost: false };
};
/**
 * The merge orientation `value` spells; a value Python does not read is refused.
 * @param {unknown} value
 * @returns {CollinearMergeOrientation}
 */
export const requireCollinearMergeOrientation = (value) => {
  const read = readMergeOrientationSpelling(value);
  if (read === null) throw diagnosticError('INPUT_INVALID', { field: 'collinear_merge_orientation', reason: 'COLLINEAR_MERGE_ORIENTATION' });
  return read;
};

/** @param {unknown} value */
export const collinearGroupScopeForEvidenceScope = (value) =>
  readCollinearSearchScope(value).value === 'all' ? 'global_collinear' : 'adjacent_local';

/** @param {unknown} value */
export const normalizeGroupMetadataScope = (value) => {
  const normalized = String(value || '').trim().toLowerCase().replace(/-/g, '_');
  if (normalized === 'global_collinear' || normalized === 'all_records') return 'global_collinear';
  if (normalized === 'adjacent_local' || normalized === 'local_collinear') return 'adjacent_local';
  if (normalized === 'record_local') return 'record_local';
  return 'global';
};

/**
 * The English key of a group scope's name; the place that shows it words it with `tm`.
 * @param {unknown} value
 * @returns {string}
 */
export const groupMetadataScopeLabel = (value) => {
  const scope = normalizeGroupMetadataScope(value);
  if (scope === 'global_collinear') return msg('Collinearity-backed global evidence');
  if (scope === 'adjacent_local') return msg('Local collinear group');
  if (scope === 'record_local') return msg('Record-specific similarity group');
  return msg('Cross-record similarity group');
};
