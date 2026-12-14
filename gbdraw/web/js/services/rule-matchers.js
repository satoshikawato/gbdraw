// @ts-check
import { toRaw } from '../utils/vue-raw.js';
import { namedFeatureInstance } from './feature-selector.js';

// Ephemeral Python results belong to feature objects, never a session or a SVG.
// An absent result is pending, not a non-match; a declined one is settled but
// unknown until the next Generate. A result is a fact of one feature and one
// rule's content, so a later edit cannot make it stale. A reactive copy of a
// feature reads the results of its raw catalog object.
//
// A feature holds only its color matches (rule key -> priority) and the keys
// it declines; a key it was evaluated for and does not hold is a non-match.
// The features of one evaluation share one set of evaluated keys (OV-193), so
// no entry is written per feature and rule.
/**
 * @typedef {object} FeatureRuleResults
 * @property {Map<string, number>} matches Matched color rule key -> priority.
 * @property {Set<string>} declined Color rule keys settled as unknown.
 * @property {Set<string>} evaluated Color rule keys with a result (shared).
 * @property {Map<string, { matches: boolean | null, declined?: boolean }>} visibility
 */
/**
 * What these helpers read of a catalog feature (a reactive copy is accepted).
 * @typedef {{ type?: unknown }} RuleFeature
 */
/**
 * What a color rule's key and its type test read.
 * @typedef {{ feat?: string, qual?: unknown, val?: unknown }} ColorRule
 */
/**
 * What a Feature Visibility rule's key reads.
 * @typedef {{ recordId?: unknown, featureType?: unknown, qualifier?: unknown, value?: unknown }} VisibilityRule
 */
/** @type {WeakMap<WeakKey, FeatureRuleResults>} */
const resultsByFeature = new WeakMap();
/** @type {Set<string>} */
const NOTHING_EVALUATED = new Set();
/** @param {RuleFeature} feature */
const resultsOf = (feature) => resultsByFeature.get(toRaw(feature));
/** @param {RuleFeature} feature */
const resultsFor = (feature) => {
  const key = toRaw(feature);
  let results = resultsByFeature.get(key);
  if (!results) {
    results = { matches: new Map(), declined: new Set(), evaluated: NOTHING_EVALUATED, visibility: new Map() };
    resultsByFeature.set(key, results);
  }
  return results;
};

// A rule's key is built once per content: a rule edited in place
// (`Object.assign`) gets a new key on its next read.
/**
 * @template {WeakKey} Rule
 * @param {WeakMap<WeakKey, { fields: unknown[], key: string }>} memo
 * @param {(rule: Rule) => unknown[]} fieldsOf
 */
const memoizedKey = (memo, fieldsOf) => (/** @type {Rule} */ rule) => {
  const fields = fieldsOf(rule);
  const source = toRaw(rule);
  const known = memo.get(source);
  if (known && known.fields.every((field, index) => field === fields[index])) return known.key;
  const key = JSON.stringify(fields);
  memo.set(source, { fields, key });
  return key;
};
export const ruleKey = memoizedKey(new WeakMap(), (/** @type {ColorRule} */ rule) => [rule.feat, rule.qual, rule.val]);
// `Boolean(rule)` guards the casts.
/**
 * @param {ColorRule | null | undefined} rule
 * @param {RuleFeature} feature
 */
const applies = (rule, feature) => Boolean(rule)
  && (/** @type {ColorRule} */ (rule).feat === '*' || /** @type {ColorRule} */ (rule).feat === feature?.type);
/**
 * @param {RuleFeature} feature
 * @param {ColorRule | null | undefined} rule
 * @returns {boolean | null} Null while no result is known.
 */
export const ruleMatchesFeature = (feature, rule) => {
  if (!applies(rule, feature)) return false;
  const results = resultsOf(feature);
  // `applies` returned true, so the rule is set.
  const key = ruleKey(/** @type {ColorRule} */ (rule));
  if (!results || results.declined.has(key)) return null;
  if (results.matches.has(key)) return true;
  return results.evaluated.has(key) ? false : null;
};

/**
 * Records one color rule evaluation. `keys` are the distinct keys evaluated;
 * `resultOf(index)` gives, for `features[index]`, the indexes of the keys it
 * matches with their priorities, and the indexes of the keys it declines.
 * @param {Record<string, any>[]} features
 * @param {string[]} keys
 * @param {(index: number) => { matched: number[], priorities: number[], declined: number[] }} resultOf
 */
export const recordRuleMatches = (features, keys, resultOf) => {
  const evaluated = new Set(keys);
  /** @type {Map<Set<string>, Set<string>>} */
  const merged = new Map();
  features.forEach((feature, index) => {
    const results = resultsFor(feature);
    for (const key of results.matches.keys()) if (evaluated.has(key)) results.matches.delete(key);
    for (const key of results.declined) if (evaluated.has(key)) results.declined.delete(key);
    const { matched, priorities, declined } = resultOf(index);
    declined.forEach((keyIndex) => results.declined.add(keys[keyIndex]));
    matched.forEach((keyIndex, position) => {
      if (!results.declined.has(keys[keyIndex])) results.matches.set(keys[keyIndex], priorities[position]);
    });
    let union = merged.get(results.evaluated);
    if (!union) {
      union = new Set([...results.evaluated, ...evaluated]);
      merged.set(results.evaluated, union);
    }
    results.evaluated = union;
  });
};
// The keys of `keys` without a result for some feature of `features`.
/** @param {Record<string, any>[]} features @param {string[]} keys */
export const ruleKeysPending = (features, keys) => {
  const sets = [...new Set(features.map((feature) => resultsOf(feature)?.evaluated || NOTHING_EVALUATED))];
  return keys.filter((key) => sets.some((set) => !set.has(key)));
};

/**
 * The color rule matches of one rule list, read for many features (one pass):
 * the rule keys are built once, and each feature is read in its own matches.
 * Ties of priority go to the earliest rule.
 * @param {readonly Record<string, any>[]} rules
 */
export const ruleMatcher = (rules) => {
  /** @type {Map<string, { rule: Record<string, any>, index: number }>} */
  const firstByKey = new Map();
  // The two maps key on a feature type as it is read (a Map compares any value).
  /** @type {Map<unknown, Set<string>>} */
  const keysByFeat = new Map();
  (rules || []).forEach((rule, index) => {
    if (!rule) return;
    const key = ruleKey(rule);
    if (!firstByKey.has(key)) firstByKey.set(key, { rule, index });
    if (!keysByFeat.has(rule.feat)) keysByFeat.set(rule.feat, new Set());
    keysByFeat.get(rule.feat)?.add(key);
  });
  /** @type {Map<Set<string>, Map<unknown, boolean>>} */
  const readiness = new Map();
  const ready = (/** @type {RuleFeature} */ feature) => {
    const evaluated = resultsOf(feature)?.evaluated || NOTHING_EVALUATED;
    const type = feature?.type;
    let byType = readiness.get(evaluated);
    if (!byType) readiness.set(evaluated, byType = new Map());
    if (!byType.has(type)) {
      const keys = [...(keysByFeat.get('*') || []), ...(keysByFeat.get(type) || [])];
      byType.set(type, keys.every((key) => evaluated.has(key)));
    }
    return byType.get(type);
  };
  const declinesApplying = (/** @type {RuleFeature} */ feature) => [...(resultsOf(feature)?.declined || [])]
    .some((key) => applies(firstByKey.get(key)?.rule, feature));
  const first = (/** @type {RuleFeature} */ feature) => {
    /** @type {{ rule: Record<string, any>, index: number } | null} */
    let winner = null;
    let priority = Infinity;
    for (const [key, rank] of resultsOf(feature)?.matches || []) {
      const entry = firstByKey.get(key);
      if (entry && (rank < priority || (rank === priority && winner && entry.index < winner.index))) {
        winner = entry;
        priority = rank;
      }
    }
    return winner?.rule ?? null;
  };
  return {
    // Every rule of the feature's type has a result (a match, a non-match, or declined).
    ready: (/** @type {RuleFeature[]} */ features) => features.every(ready),
    // The rule that colors the feature, or null.
    first,
    // `first`, for a reader that must not take an unknown match for a miss:
    // undefined while a match of a rule of the feature's type is pending or declined.
    firstIfKnown: (/** @type {RuleFeature} */ feature) => (ready(feature) && !declinesApplying(feature) ? first(feature) : undefined),
    // Whether some rule matches the feature: true, false, or null while unknown.
    matchesAny: (/** @type {RuleFeature} */ feature) => {
      for (const key of resultsOf(feature)?.matches.keys() || []) {
        if (applies(firstByKey.get(key)?.rule, feature)) return true;
      }
      return ready(feature) && !declinesApplying(feature) ? false : null;
    }
  };
};
/** @typedef {ReturnType<typeof ruleMatcher>} RuleMatcher */

/** @param {ColorRule | null | undefined} rule */
export const isHashSpecificRule = (rule) => String(rule?.qual || '').toLowerCase() === 'hash';

/**
 * A color rule and the table it is read in.
 * @template {ColorRule} Rule
 * @typedef {{ rules: readonly Rule[], rule: Rule }} RuleInTable
 */
/**
 * Why a color rule colors no drawn feature (OV-4245).
 * @template {ColorRule} Rule
 * @typedef {object} UnseenRule
 * @property {number} matched The drawn features the rule matches.
 * @property {number} ownColored Of them, those whose own color wins over the rule, which the rule colors once
 *   `ownColorRows` go.
 * @property {Rule[]} ownColorRows Every `hash` row that names one of those features' instances (their own color), in
 *   table order; a duplicate would win next, so every one is listed.
 * @property {{ rule: Rule, count: number }[]} otherRules The rules that color the other matched features first, in
 *   table order, each with how many it colors; a `hash` row naming a stable hash (it can color several features) is one.
 * @property {boolean} noMatch Whether the rule matches no drawn feature.
 */
// Whether a color rule write is seen: null when `after.rule` colors one of
// `features` (or `before.rule` colored one before the write), and null when a
// match is unknown (pending or declined), so it never answers on a guess; else
// why it colors none. Python's ranks decide every winner (`ruleMatcher`). A
// feature's own color is a `hash` row naming its instance ("This feature
// only"); a matched feature counts under it when the rule colors it once its
// own color rows go, else under the rule that colors it first then.
/**
 * @template {ColorRule} Rule
 * @param {RuleInTable<Rule>} after The rule as written, in the table after the write.
 * @param {RuleInTable<Rule> | null} before The rule before the write in the table before it; null for an added rule.
 * @param {Iterable<RuleFeature>} features The drawn features.
 * @returns {UnseenRule<Rule> | null}
 */
export const unseenRule = (after, before, features) => {
  const colors = ruleMatcher(after.rules);
  const colorsBefore = before && ruleMatcher(before.rules);
  const ownColorRows = after.rules.filter((row) => row !== after.rule && namedFeatureInstance(row));
  const withoutOwnColors = ruleMatcher(after.rules.filter((row) => !ownColorRows.includes(row)));
  /** @type {Set<Rule>} */
  const own = new Set();
  /** @type {Map<unknown, number>} */
  const others = new Map();
  let matched = 0;
  let ownColored = 0;
  for (const feature of features) {
    const was = colorsBefore?.firstIfKnown(feature);
    if (colorsBefore && (was === undefined || was === before?.rule)) return null;
    const matches = ruleMatchesFeature(feature, after.rule);
    if (!matches) {
      if (matches === null) return null;
      continue;
    }
    const winner = colors.firstIfKnown(feature);
    if (winner === undefined || winner === after.rule) return null;
    matched += 1;
    const next = withoutOwnColors.first(feature);
    if (next === after.rule) {
      ownColored += 1;
      ownColorRows.forEach((row) => { if (ruleMatchesFeature(feature, row)) own.add(row); });
    } else {
      others.set(next, (others.get(next) ?? 0) + 1);
    }
  }
  return {
    matched,
    ownColored,
    ownColorRows: ownColorRows.filter((row) => own.has(row)),
    otherRules: after.rules.filter((row) => others.has(row)).map((rule) => ({ rule, count: others.get(rule) ?? 0 })),
    noMatch: matched === 0
  };
};

// Feature visibility rules (gbdraw/features/visibility.py) are matched by the
// same Python helper on the same feature payloads; `resolveFeatureDrawn` in
// services/feature-visibility.js reads the results (R4).
export const visibilityRuleKey = memoizedKey(new WeakMap(), (/** @type {VisibilityRule} */ rule) => [
  'visibility', rule.recordId, rule.featureType, rule.qualifier, rule.value
]);
/** @param {Record<string, any>} feature @param {Record<string, any>} rule */
export const visibilityRuleKnown = (feature, rule) => Boolean(resultsOf(feature)?.visibility.has(visibilityRuleKey(rule)));
/**
 * @param {RuleFeature} feature
 * @param {VisibilityRule} rule
 * @returns {boolean | null}
 */
export const visibilityRuleMatchesFeature = (feature, rule) => (
  resultsOf(feature)?.visibility.get(visibilityRuleKey(rule))?.matches ?? null
);
/**
 * @param {Record<string, any>} feature
 * @param {Record<string, any>} rule
 * @param {{ matches: boolean | null, declined?: boolean }} result
 */
export const recordVisibilityMatch = (feature, rule, result) => {
  resultsFor(feature).visibility.set(visibilityRuleKey(rule), result);
};
// The keys of the color rules a feature matches.
/** @param {Record<string, any>} feature @returns {Iterable<string>} */
export const matchedRuleKeys = (feature) => resultsOf(feature)?.matches.keys() || [];
