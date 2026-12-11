// @ts-check
import { toRaw } from '../utils/vue-raw.js';
import { stableFeatureOverrideKey } from './feature-catalog.js';
/** @import { CatalogRuleMatches } from '../contracts/rule-synthesis.generated.js' */

// Ephemeral Python results belong to the committed request they were matched
// over, never a session or a SVG. Python matches a rule over every row of the
// request (gbdraw/web_support/catalog_sequences.py `evaluate_catalog_rules`)
// and names the rows it matches by identity (record key, biological feature
// ID): the results of one request are kept by that identity, so a row the page
// reads later finds them too. A catalog feature reads the results of the
// request its rows were read from (`adoptRuleRows`); a feature no request
// adopted is pending. An absent result is pending, not a non-match; a declined
// one (a Result without its request) is settled but unknown until the next
// Generate. A result is a fact of one row and one rule's content, so a later
// edit cannot make it stale.
/**
 * The rule results of one committed request.
 * @typedef {object} RequestRuleResults
 * @property {Set<string>} evaluated Color rule keys with a result for every row.
 * @property {Set<string>} declined Color rule keys settled as unknown.
 * @property {Map<string, Map<string, number>>} matches Row identity -> matched color rule key -> priority.
 * @property {Map<string, ReadonlySet<string> | null>} visibility Visibility rule key -> the identities of the rows
 *   it matches; null once declined.
 */
/**
 * What these helpers read of a catalog feature (a reactive copy is accepted):
 * its type and its identity.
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
/** @returns {RequestRuleResults} */
const freshResults = () => ({ evaluated: new Set(), declined: new Set(), matches: new Map(), visibility: new Map() });
/** @type {WeakMap<object, RequestRuleResults>} The results of each request, by the request object. */
const resultsByRequest = new WeakMap();
// A Result without its request: every rule is declined, once.
const WITHOUT_REQUEST = freshResults();
/** @type {WeakMap<WeakKey, RequestRuleResults>} The results each adopted feature reads. */
const requestOfFeature = new WeakMap();
/**
 * The rule results of `request` (a committed request object), or those of a Result without one (null).
 * @param {object | null} request
 * @returns {RequestRuleResults}
 */
const resultsOfRequest = (request) => {
  if (!request) return WITHOUT_REQUEST;
  let results = resultsByRequest.get(request);
  if (!results) resultsByRequest.set(request, results = freshResults());
  return results;
};
/** @type {{ features: readonly RuleFeature[] | null, results: RequestRuleResults | null }} The last adoption. */
const adopted = { features: null, results: null };
/**
 * The rule results of `request` (as `resultsOfRequest`), which `features`, rows of the request, read from now on.
 * The last adoption is kept, so a preparation that finds its matches known walks no feature.
 * @param {object | null} request
 * @param {readonly RuleFeature[]} features
 * @returns {RequestRuleResults}
 */
export const requestRuleResults = (request, features) => {
  const results = resultsOfRequest(request);
  if (adopted.features !== features || adopted.results !== results) {
    features.forEach((feature) => requestOfFeature.set(toRaw(feature), results));
    Object.assign(adopted, { features, results });
  }
  return results;
};
/** @param {RuleFeature} feature */
const resultsOf = (feature) => requestOfFeature.get(toRaw(feature));
/** @param {RuleFeature} feature */
const identityOf = (feature) => stableFeatureOverrideKey(/** @type {Record<string, unknown>} */ (toRaw(feature)));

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
  if (!results || results.declined.has(key) || !results.evaluated.has(key)) return null;
  return Boolean(results.matches.get(identityOf(feature))?.has(key));
};

/**
 * Records one color rule evaluation over every row of a request: `keys` are the rule keys asked, in the order
 * Python answered them; `reply` names, per record and per rule, the rows each matches with their priorities. A
 * declined evaluation (`reply` null) settles the keys as unknown.
 * @param {RequestRuleResults} results
 * @param {readonly string[]} keys
 * @param {CatalogRuleMatches | null} reply
 */
export const recordRuleMatches = (results, keys, reply) => {
  keys.forEach((key) => {
    results.evaluated.add(key);
    if (!reply) results.declined.add(key);
  });
  reply?.records.forEach(({ recordKey, matches, priorities }) => matches.forEach((ids, rule) => ids.forEach((id, at) => {
    const identity = stableFeatureOverrideKey({ recordKey, biologicalFeatureId: id });
    let matched = results.matches.get(identity);
    if (!matched) results.matches.set(identity, matched = new Map());
    matched.set(keys[rule], priorities[rule][at]);
  })));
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
  /** @type {Map<unknown, string[]>} The keys of the rules a feature type reads. */
  const keysOfType = new Map();
  const ready = (/** @type {RuleFeature} */ feature) => {
    const type = feature?.type;
    let keys = keysOfType.get(type);
    if (!keys) keysOfType.set(type, keys = [...(keysByFeat.get('*') || []), ...(keysByFeat.get(type) || [])]);
    // A feature no rule applies to is known to match none, with or without results.
    const evaluated = resultsOf(feature)?.evaluated;
    return keys.every((key) => Boolean(evaluated?.has(key)));
  };
  const declinesApplying = (/** @type {RuleFeature} */ feature) => [...(resultsOf(feature)?.declined || [])]
    .some((key) => applies(firstByKey.get(key)?.rule, feature));
  /** @param {RuleFeature} feature @returns {Iterable<[string, number]>} */
  const matchesOf = (feature) => resultsOf(feature)?.matches.get(identityOf(feature)) || [];
  const first = (/** @type {RuleFeature} */ feature) => {
    /** @type {{ rule: Record<string, any>, index: number } | null} */
    let winner = null;
    let priority = Infinity;
    for (const [key, rank] of matchesOf(feature)) {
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
      for (const [key] of matchesOf(feature)) {
        if (applies(firstByKey.get(key)?.rule, feature)) return true;
      }
      return ready(feature) && !declinesApplying(feature) ? false : null;
    }
  };
};
/** @typedef {ReturnType<typeof ruleMatcher>} RuleMatcher */

// Feature visibility rules (gbdraw/features/visibility.py) are matched by the
// same Python helper over the same rows; `resolveFeatureDrawn` in
// services/feature-visibility.js reads the results (R4).
export const visibilityRuleKey = memoizedKey(new WeakMap(), (/** @type {VisibilityRule} */ rule) => [
  'visibility', rule.recordId, rule.featureType, rule.qualifier, rule.value
]);
/** @param {RuleFeature} feature @param {VisibilityRule} rule */
export const visibilityRuleKnown = (feature, rule) => Boolean(resultsOf(feature)?.visibility.has(visibilityRuleKey(rule)));
/**
 * @param {RuleFeature} feature
 * @param {VisibilityRule} rule
 * @returns {boolean | null}
 */
export const visibilityRuleMatchesFeature = (feature, rule) => {
  const matched = resultsOf(feature)?.visibility.get(visibilityRuleKey(rule));
  return matched ? matched.has(identityOf(feature)) : null;
};
/**
 * Records the visibility rules `rules`, evaluated in table order over every row of a request: `reply` names, per
 * record and per rule, the rows each matches; null declines them all (a Result without its request).
 * @param {RequestRuleResults} results
 * @param {readonly VisibilityRule[]} rules
 * @param {CatalogRuleMatches | null} reply
 */
export const recordVisibilityMatches = (results, rules, reply) => {
  rules.forEach((rule, index) => results.visibility.set(visibilityRuleKey(rule), reply ? new Set(reply.records.flatMap(
    ({ recordKey, matches }) => matches[index].map((id) => stableFeatureOverrideKey({ recordKey, biologicalFeatureId: id }))
  )) : null));
};
