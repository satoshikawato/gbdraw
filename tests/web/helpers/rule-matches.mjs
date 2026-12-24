// Rule matches a test records by hand, as Python's `CatalogRuleMatches` over the rows of one request
// (services/rule-matchers.js): for a test that states which feature a rule matches instead of asking Python.
import {
  recordRuleMatches, recordVisibilityMatches, requestRuleResults
} from '../../../gbdraw/web/js/services/rule-matchers.js';

const recordKeyOf = (/** @type {any} */ feature) => feature.record_key ?? feature.recordKey;
const idOf = (/** @type {any} */ feature) => feature.biological_feature_id ?? feature.biologicalFeatureId;

/**
 * A committed request with no resources, for a test whose features no Load staged: every field rule matching reads
 * of a request (`RuleRowsRequest` in services/rule-matchers.js). Each call is a new request, with results of its own.
 * @returns {{ renderRequest: object, resources: Record<string, never>, webFiles: Record<string, never> }}
 */
export const requestWithoutResources = () => ({ renderRequest: {}, resources: {}, webFiles: {} });

/**
 * Records the color rules `keys` over the rows `features` of `request`: `answer(index)` gives the indexes of the
 * rules (`matched`) the feature at `index` matches, with their `priorities`. Every feature has its identity.
 * @param {object} request the committed request object the rule preparation reads
 * @param {readonly object[]} features
 * @param {readonly string[]} keys
 * @param {(index: number) => { matched: number[], priorities: number[] }} answer
 */
export const recordColorMatches = (request, features, keys, answer) => {
  const results = requestRuleResults(request, features);
  /** @type {Map<string, { recordKey: string, matches: string[][], priorities: number[][], winners: string[][] }>} */
  const records = new Map();
  features.forEach((feature, index) => {
    const recordKey = recordKeyOf(feature);
    if (!records.has(recordKey)) {
      records.set(recordKey, { recordKey, matches: keys.map(() => []), priorities: keys.map(() => []), winners: keys.map(() => []) });
    }
    const record = /** @type {NonNullable<ReturnType<typeof records.get>>} */ (records.get(recordKey));
    const { matched, priorities } = answer(index);
    matched.forEach((rule, at) => {
      record.matches[rule].push(idOf(feature));
      record.priorities[rule].push(priorities[at]);
    });
  });
  recordRuleMatches(results, keys, { records: [...records.values()] });
};

/**
 * Records the visibility rule `rule` over the rows `features` of `request`: the features in `matching` match it.
 * @param {object} request
 * @param {readonly object[]} features
 * @param {object} rule
 * @param {readonly object[]} matching
 */
export const recordVisibilityMatchesOf = (request, features, rule, matching) => {
  const results = requestRuleResults(request, features);
  recordVisibilityMatches(results, [rule], { records: [...new Set(features.map(recordKeyOf))].map((recordKey) => ({
    recordKey, matches: [matching.filter((feature) => recordKeyOf(feature) === recordKey).map(idOf)], priorities: [], winners: []
  })) });
};

/**
 * Records the color rules `keys` over the rows `features` of `request` as declined: their matches stay unknown.
 * @param {object} request
 * @param {readonly object[]} features
 * @param {readonly string[]} keys
 */
export const recordDeclinedColorRules = (request, features, keys) => {
  recordRuleMatches(requestRuleResults(request, features), keys, null);
};
