// @ts-check
import { MODE_PROFILE_DATA } from './mode-profiles.generated.js';
import { diagnosticError } from './utils/error-normalization.js';
import { DECIMAL_NUMBER_PATTERN } from './utils/optional-positive-number.js';
import { textChoice } from './utils/field-reading.js';
/** @import { CanonicalFeatureDensityTrack } from './contracts/request.generated.js' */

/**
 * The shape of the generated `MODE_PROFILE_DATA` (tools/generate_mode_profiles.py)
 * that this module reads.
 * @typedef {'circular' | 'linear'} ModeProfileName
 * @typedef {{ integer: boolean, maximum: number | null, minimum: number, reason: string }} ComparisonDomain
 * @typedef {'none' | 'under'} LabelLine
 * @typedef {'none' | 'halo' | 'box' | 'auto'} LabelProtection
 * @typedef {'deviation' | 'percent'} GcContentMode
 * @typedef {'depth' | 'conservation' | 'regions'} OneCircleRefusedInput
 * @typedef {{ value: number, unit: 'factor' | 'px' }} GcSize A GC content track size: a factor of the radius
 *   (Circular) or px (Linear).
 * @typedef {{
 *   configOverrides: Record<string, string | boolean>,
 *   featureDensityTracks: CanonicalFeatureDensityTrack[],
 *   gcSizeShare: number,
 *   usualGcSize: GcSize
 * }} OverviewPresetData The Overview preset of one mode (Python's `OVERVIEW_PRESETS`, gbdraw/api/overview.py):
 *   its config values, its feature density tracks as a Session writes them, and the share of the GC content
 *   track's usual size (packaged config) that it draws the track at.
 * @typedef {{
 *   comparison: { alignmentLength: number, bitscore: number, evalue: number, identity: number },
 *   labelStyle: { line: LabelLine, protection: LabelProtection, italicGeneLabels: boolean },
 *   identityScalePath: string,
 *   linearAxisColor: string | null,
 *   linearRulerAxisColor: string | null,
 *   tracks: { gc: boolean, skew: boolean }
 * }} ModeProfile
 * @typedef {{
 *   comparisonDomains: Record<string, ComparisonDomain>,
 *   defaultFontFamily: string,
 *   featureTypes: string[],
 *   gcContentModes: GcContentMode[],
 *   labelStyleChoices: { line: LabelLine[], protection: Record<ModeProfileName, LabelProtection[]> },
 *   modes: Record<ModeProfileName, ModeProfile>,
 *   oneCircleConfigOverrides: { 'canvas.show_skew': boolean, 'objects.gc_content.mode': GcContentMode },
 *   oneCircleRefusals: Record<OneCircleRefusedInput, string>,
 *   overviewPresets: Record<ModeProfileName, OverviewPresetData>,
 *   version: number
 * }} ModeProfileData
 * @typedef {{ bitscore: number, evalue: string, identity: number, alignment_length: number }} ComparisonFilters
 * @typedef {{ min_bitscore: number, evalue: string, identity: number, alignment_length: number }} ComparisonState
 */

/** @type {readonly string[]} */
const MODE_NAMES = Object.freeze(['circular', 'linear']);
/**
 * @param {unknown} mode
 * @returns {ModeProfileName}
 */
const normalizeMode = (mode) => {
  const normalized = String(mode || '').trim().toLowerCase();
  if (!MODE_NAMES.includes(normalized)) {
    throw new TypeError(`Unsupported diagram mode: ${String(mode)}`);
  }
  return /** @type {ModeProfileName} */ (normalized); // checked against MODE_NAMES above
};

/** @param {unknown} value */
const formatEvalue = (value) => {
  const numeric = Number(value);
  if (!Number.isFinite(numeric)) return String(value);
  if (numeric === 0) return '0';
  return numeric
    .toExponential()
    .replace(/\.?0+e/, 'e')
    .replace(/e\+?(-?)0+(\d+)/, 'e$1$2');
};

/**
 * @param {unknown} left
 * @param {unknown} right
 */
const valuesEquivalent = (left, right) => {
  const leftBlank = left === null || left === undefined ||
    (typeof left === 'string' && left.trim() === '');
  const rightBlank = right === null || right === undefined ||
    (typeof right === 'string' && right.trim() === '');
  if (leftBlank || rightBlank) return leftBlank && rightBlank;

  const leftNumber = Number(left);
  const rightNumber = Number(right);
  if (Number.isFinite(leftNumber) && Number.isFinite(rightNumber)) {
    const tolerance = Number.EPSILON *
      Math.max(1, Math.abs(leftNumber), Math.abs(rightNumber)) * 8;
    return Math.abs(leftNumber - rightNumber) <= tolerance;
  }
  return String(left ?? '').trim() === String(right ?? '').trim();
};

export const MODE_PROFILE_VERSION = /** @type {ModeProfileData} */ (MODE_PROFILE_DATA).version;
/** What one circle draws where the user left it unset (Python's `ONE_CIRCLE_CONFIG_OVERRIDES`). */
export const ONE_CIRCLE_PROFILE = Object.freeze({
  showSkew: /** @type {ModeProfileData} */ (MODE_PROFILE_DATA).oneCircleConfigOverrides['canvas.show_skew'],
  gcContentMode: /** @type {ModeProfileData} */ (MODE_PROFILE_DATA).oneCircleConfigOverrides['objects.gc_content.mode']
});
/**
 * The inputs one circle does not draw, by kind, and the sentence of the warning Python writes for one it leaves out
 * (`ONE_CIRCLE_REFUSALS` in gbdraw/mode_profiles.py). @type {Readonly<Record<OneCircleRefusedInput, string>>}
 */
export const ONE_CIRCLE_REFUSALS = Object.freeze({ .../** @type {ModeProfileData} */ (MODE_PROFILE_DATA).oneCircleRefusals });
/** The values of `objects.gc_content.mode` (Python's `GcContentMode`). @type {readonly GcContentMode[]} */
export const GC_CONTENT_MODES = Object.freeze([.../** @type {ModeProfileData} */ (MODE_PROFILE_DATA).gcContentModes]);
/**
 * The one reader of a stored GC content mode: the Advanced setting and the mode one circle left
 * (`readOneCircleLeft`). Another value reads as deviation, the packaged mode, and is reported lost.
 */
export const readGcContentMode = textChoice(GC_CONTENT_MODES, /** @type {GcContentMode} */ ('deviation'));
export const MODE_DEFAULT_FEATURE_TYPES = Object.freeze([.../** @type {ModeProfileData} */ (MODE_PROFILE_DATA).featureTypes]);
/** The packaged text font list (config.toml `objects.text.font_family`). */
export const PACKAGED_FONT_FAMILY = /** @type {ModeProfileData} */ (MODE_PROFILE_DATA).defaultFontFamily;
/** The packaged Circular definition font size (config.toml), where an Auto definition starts. */
export const CIRCULAR_DEFINITION_AUTO_START_PX = MODE_PROFILE_DATA.autoSizes.circularDefinitionStartPx;
/** The Circular definition line interval that follows the Auto start size (`circular_definition_interval_for_font`). */
export const CIRCULAR_DEFINITION_AUTO_START_INTERVAL = MODE_PROFILE_DATA.autoSizes.circularDefinitionStartInterval;

/**
 * The Overview preset of a mode: what the Web's Overview action writes.
 * @param {unknown} mode
 * @returns {Readonly<OverviewPresetData>}
 */
export const overviewPreset = (mode) => /** @type {ModeProfileData} */ (MODE_PROFILE_DATA).overviewPresets[normalizeMode(mode)];

/**
 * The size the Overview preset gives the GC content track: `given` (Linear: the GC height the drawing's field holds,
 * in px), which wins as a value the user wrote does, else its share of the packaged usual size. Python's Overview
 * request draws the same (gbdraw/api/overview.py `overview_tracks`; tests/web/overview-preset-data.test.mjs compares
 * them).
 * @param {unknown} mode
 * @param {number | null} [given]
 * @returns {GcSize}
 */
export const overviewGcSize = (mode, given = null) => {
  const { gcSizeShare, usualGcSize } = overviewPreset(mode);
  return { value: given ?? usualGcSize.value * gcSizeShare, unit: usualGcSize.unit };
};

/** @param {unknown} mode */
export const modeProfile = (mode) => /** @type {ModeProfileData} */ (MODE_PROFILE_DATA).modes[normalizeMode(mode)];

/** The values of `labels.<mode>.line`, and of `.protection` by mode (`auto` is Circular's). */
export const LABEL_STYLE_CHOICES = /** @type {ModeProfileData} */ (MODE_PROFILE_DATA).labelStyleChoices;

// The packaged feature label style of a mode (`labels.<mode>.line`, `.protection` and
// `.italic_gene_labels`), as `adv` fields.
/**
 * @param {unknown} mode
 * @returns {{ label_line: LabelLine, label_protection: LabelProtection, italic_gene_labels: boolean }}
 */
export const labelStyleForMode = (mode) => {
  const { line, protection, italicGeneLabels } = modeProfile(mode).labelStyle;
  return { label_line: line, label_protection: protection, italic_gene_labels: italicGeneLabels };
};

/**
 * The config leaf of a mode's fixed identity colour scale (`[MIN, MAX]`, or
 * unset for the threshold to 100%); Python names it (gbdraw/comparisons/identity_scale.py).
 * @param {unknown} mode
 * @returns {string}
 */
export const identityScalePathForMode = (mode) => modeProfile(mode).identityScalePath;

/** The top of the percent identity domain (100), the maximum of a scale without a fixed one. */
export const IDENTITY_PERCENT_MAXIMUM = Number(
  /** @type {ModeProfileData} */ (MODE_PROFILE_DATA).comparisonDomains.identity.maximum
);

/**
 * The `adv.identity_scale` after one end of the scale was typed in the form.
 * The minimum fixes the scale: blank, there is none (null, the threshold to
 * 100%). A blank maximum is the top of the identity domain (100%); without a
 * minimum the maximum changes nothing. Python checks the range.
 * @param {[number, number] | null} scale
 * @param {0 | 1} end
 * @param {string} text
 * @returns {[number, number] | null}
 */
export const identityScaleWithEnd = (scale, end, text) => {
  const value = String(text).trim() === '' ? null : Number(text);
  if (end === 0) return value === null ? null : [value, scale ? scale[1] : IDENTITY_PERCENT_MAXIMUM];
  return scale ? [scale[0], value ?? IDENTITY_PERCENT_MAXIMUM] : null;
};

/** @param {unknown} mode */
export const trackDefaultsForMode = (mode) => {
  const tracks = modeProfile(mode).tracks;
  return {
    gc: Boolean(tracks.gc),
    skew: Boolean(tracks.skew)
  };
};

/**
 * @param {unknown} mode
 * @returns {ComparisonFilters}
 */
export const comparisonFiltersForMode = (mode) => {
  const comparison = modeProfile(mode).comparison;
  return {
    bitscore: comparison.bitscore,
    evalue: formatEvalue(comparison.evalue),
    identity: comparison.identity,
    alignment_length: comparison.alignmentLength
  };
};

/**
 * @param {unknown} mode
 * @returns {ComparisonState}
 */
export const comparisonStateForMode = (mode) => {
  const filters = comparisonFiltersForMode(mode);
  return {
    min_bitscore: filters.bitscore,
    evalue: filters.evalue,
    identity: filters.identity,
    alignment_length: filters.alignment_length
  };
};

// [draft key, generated domain key, diagnostic field]
/** @type {ReadonlyArray<readonly [string, string, keyof ComparisonFilters]>} */
const COMPARISON_THRESHOLDS = Object.freeze([
  ['min_bitscore', 'bitscore', 'bitscore'],
  ['evalue', 'evalue', 'evalue'],
  ['identity', 'identity', 'identity'],
  ['alignment_length', 'alignmentLength', 'alignment_length']
]);

/** The generated domain keys of the comparison thresholds, as a request's diagram options name them. */
export const COMPARISON_THRESHOLD_KEYS = Object.freeze(COMPARISON_THRESHOLDS.map(([, domainKey]) => domainKey));

/**
 * The comparison thresholds a saved request sets (its diagram options, by generated domain key), resolved as
 * `resolveComparisonThresholds` resolves the draft's: a field the request leaves out takes the mode default.
 * @param {Readonly<Record<string, unknown>>} thresholds
 * @param {unknown} mode
 */
export const savedComparisonThresholds = (thresholds, mode) => resolveComparisonThresholds(Object.fromEntries(
  COMPARISON_THRESHOLDS.map(([draftKey, domainKey]) => [draftKey, thresholds[domainKey] ?? null])), mode);

/**
 * The comparison thresholds of one Generate: a blank field takes the mode
 * default, and every value is evaluated on the Python-owned domains in
 * mode-profiles.generated.js. A violation is a typed INPUT_INVALID with the
 * same field and reason Python reports; the draft is never rewritten. The
 * e-value keeps its trimmed text so derived cache keys keep their shape.
 * @param {Record<string, unknown> | null | undefined} adv
 * @param {unknown} mode
 * @returns {Record<string, string | number>} by generated domain key
 */
export const resolveComparisonThresholds = (adv, mode) => {
  const defaults = comparisonFiltersForMode(mode);
  /** @type {Record<string, string | number>} */
  const resolved = {};
  for (const [draftKey, domainKey, field] of COMPARISON_THRESHOLDS) {
    const domain = /** @type {ModeProfileData} */ (MODE_PROFILE_DATA).comparisonDomains[domainKey];
    const raw = adv?.[draftKey];
    const blank = raw === null || raw === undefined || (typeof raw === 'string' && raw.trim() === '');
    const value = blank ? defaults[field] : raw;
    const text = typeof value === 'string' ? value.trim() : '';
    const numeric = typeof value === 'number' ? value
      : DECIMAL_NUMBER_PATTERN.test(text) ? Number(text) : NaN;
    if (
      !Number.isFinite(numeric)
      || numeric < domain.minimum
      || (domain.maximum !== null && numeric > domain.maximum)
      || (domain.integer && !Number.isInteger(numeric))
    ) {
      throw diagnosticError('INPUT_INVALID', { field, reason: domain.reason });
    }
    resolved[domainKey] = field === 'evalue' ? (text || String(numeric)) : numeric;
  }
  return resolved;
};

/**
 * @param {unknown} mode
 * @param {string} field
 */
export const comparisonProfileDefault = (mode, field) => {
  const defaults = comparisonStateForMode(mode);
  if (!Object.prototype.hasOwnProperty.call(defaults, field)) {
    throw new TypeError(`Unsupported comparison field: ${String(field)}`);
  }
  return defaults[/** @type {keyof ComparisonState} */ (field)]; // an own key, checked above
};

/** @param {unknown} mode */
export const managedAdvStateForMode = (mode) => ({
  ...comparisonStateForMode(mode),
  axis_stroke_color: modeProfile(mode).linearAxisColor,
  pairwise_match_style: normalizeMode(mode) === 'linear' ? 'curve' : 'ribbon',
  plot_title_font_size: null,
  def_font_size: null
});

/** @param {unknown} mode */
const managedStateForMode = (mode) => ({ ...managedAdvStateForMode(mode), plot_title: '' });

// Whether Ruler on Axis can draw; otherwise the flag is ignored, as in
// `linear_axis_ruler_applies` (gbdraw/config/models/canvas.py).
/** @param {{ show_scale?: boolean, scale_style: string, linear_track_layout: string }} form */
export const linearAxisRulerApplies = (form) => (
  form.show_scale !== false &&
  form.scale_style === 'ruler' &&
  ['above', 'below'].includes(form.linear_track_layout)
);

/**
 * @param {{ axisColor?: unknown, rulerOnAxis?: boolean, managed?: boolean }} [options]
 * @returns {string | null}
 */
export const effectiveLinearAxisColor = ({
  axisColor = null,
  rulerOnAxis = false,
  managed = false
} = {}) => {
  const profile = modeProfile('linear');
  const normalized = axisColor === null || axisColor === undefined
    ? ''
    : String(axisColor).trim();
  if (!managed && normalized) return normalized;
  return (
    rulerOnAxis
      ? profile.linearRulerAxisColor
      : profile.linearAxisColor
  ) || normalized || null;
};

// Whether a drawing's profile field still holds its mode's default: the
// Linear axis color then follows the ruler (`effectiveLinearAxisColor`).
/**
 * @param {string} mode
 * @param {string} field
 * @param {unknown} value
 */
export const isModeProfileDefault = (mode, field, value) => {
  /** @type {Record<string, unknown>} */
  const defaults = managedStateForMode(mode);
  return Object.prototype.hasOwnProperty.call(defaults, field) && valuesEquivalent(value, defaults[field]);
};

export { MODE_PROFILE_DATA };
