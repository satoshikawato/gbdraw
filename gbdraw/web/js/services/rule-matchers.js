// @ts-check
import { toRaw } from '../utils/vue-raw.js';
import { namedFeatureInstance } from './feature-selector.js';
import { stableFeatureOverrideKey } from './feature-catalog.js';
import { committedResourceReadNameMap } from './loaded-resource-names.js';
/** @import { CatalogRuleMatches, FeatureSequenceInput, StoredRuleRow } from '../contracts/rule-synthesis.generated.js' */
/** @import { CatalogRuleRows } from './diagram-worker-protocol.js' */
/** @import { CommittedCanonicalSession } from './session-request.js' */

// Ephemeral Python results belong to the committed request they were matched
// over, never a session or a SVG. Python matches a rule over every row of the
// request (gbdraw/web_support/catalog_sequences.py `evaluate_catalog_rules`)
// and names the rows it matches by identity (record key, biological feature
// ID): the results of one request are kept by that identity, so a row the page
// reads later finds them too. A catalog feature reads the results of the one
// request it is a row of: a render ties the rows of the catalog it admits to the
// request it rendered (`admitRuleRows`), before its commit makes them the page's
// and the committed request; the page ties the other rows (a Session Load's
// catalog) to the committed request (`requestRuleResults`). A render's results
// are kept by the revision Python names its rows by (`ruleRowsRevision`,
// gbdraw/web_support/catalog_sequences.py `rule_rows_revision`): the next render
// over equal rows (a label text edit, a Worker that reuses its catalog) reads
// them, whatever its request or row objects. A feature no request adopted is
// pending. A Result without its request (a Result-only Session) has
// no request: its catalog rows are matched as stored (Python reads them as the
// page read them before E6), under the synthetic identities ('stored-row',
// index) of one stored-rows array, whose results are its own. With neither a
// request nor rows a rule is declined: settled but unknown until the next
// Generate. An absent result is pending, not a non-match. A result is a fact of
// one row and one rule's content, so a later edit cannot make it stale.
/**
 * The rule results of one committed request.
 * @typedef {object} RequestRuleResults
 * @property {CatalogRuleRows | null} rows The rows Python matches: those of a request, or the stored rows of a Result
 *   without its request; null for neither, whose rules are declined.
 * @property {WeakMap<WeakKey, FeatureSequenceInput> | null} stored The synthetic identity of each stored row, by its
 *   feature; null for the rows of a request, named by their catalog identity.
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
/**
 * What rule matching reads of a request: the request whose rows Python matches, its resources, and the Web file
 * bindings that name them (the committed request, or the one a render commits).
 * @typedef {Pick<CommittedCanonicalSession, 'renderRequest' | 'resources' | 'webFiles'>} RuleRowsRequest
 */
/**
 * The rows of `request` Python matches: its request and resources, staged under the names Load gave their files
 * (`committedResourceReadNameMap`, OV-4149), as every helper run stages them.
 * @param {RuleRowsRequest} request
 * @returns {CatalogRuleRows}
 */
const requestRows = (request) => ({
  canonicalRequest: request.renderRequest, resources: request.resources, resourceNames: committedResourceReadNameMap(request)
});
/**
 * @param {CatalogRuleRows | null} rows
 * @param {RequestRuleResults['stored']} [stored]
 * @returns {RequestRuleResults}
 */
const freshResults = (rows, stored = null) => ({
  rows, stored, evaluated: new Set(), declined: new Set(), matches: new Map(), visibility: new Map()
});
/** @type {WeakMap<object, RequestRuleResults>} The results of each request, by the request object, and of each
 * stored-rows array, by the array. */
const resultsByRequest = new WeakMap();
/** @type {WeakMap<RequestRuleResults, RuleRowsRequest>} The request whose rows `rows` stages, for results of requests. */
const rowsRequest = new WeakMap();
/**
 * The results of the rows the last render admitted, with the revision Python named them by. The next admission
 * replaces them, so a render over equal rows reads them whatever its request or row objects, and an earlier revision
 * is matched again; garbage collection never decides it, and only one results object is kept beyond those the
 * requests and rows of the page still read.
 * @type {{ revision: string | null, results: RequestRuleResults | null }}
 */
const lastAdmitted = { revision: null, results: null };
// Neither a request nor stored rows: every rule Python accepts over no rows is declined, once.
const WITHOUT_ROWS = freshResults(null);
/**
 * The results of the stored rows `features` of a Result without its request: each row goes to Python as stored
 * (`StoredRuleRow`) under the synthetic identity ('stored-row', its index), so no two rows share one, even two copies
 * of one catalog identity, which the page matched each by itself before E6.
 * @param {readonly RuleFeature[]} features
 * @returns {RequestRuleResults}
 */
const storedResults = (features) => {
  /** @type {WeakMap<WeakKey, FeatureSequenceInput>} */
  const stored = new WeakMap();
  const storedRows = features.map((feature, index) => {
    const raw = /** @type {Record<string, unknown>} */ (toRaw(feature));
    /** @type {StoredRuleRow} */
    const row = { recordKey: 'stored-row', biologicalFeatureId: String(index), feature: raw };
    stored.set(raw, { recordKey: row.recordKey, biologicalFeatureId: row.biologicalFeatureId });
    return row;
  });
  return freshResults({ canonicalRequest: null, storedRows }, stored);
};
/** @type {WeakMap<WeakKey, RequestRuleResults>} The results each adopted feature reads. */
const requestOfFeature = new WeakMap();
/** @type {WeakSet<WeakKey>} The rows a render admitted: each keeps the request it was admitted with. */
const admittedRows = new WeakSet();
/**
 * The rule results of `request` (a request object), or for a Result without one (null) those of its stored rows
 * `features`, kept per stored-rows array.
 * @param {RuleRowsRequest | null} request
 * @param {readonly RuleFeature[]} [features]
 * @returns {RequestRuleResults}
 */
const resultsOfRequest = (request, features = []) => {
  const key = request || (features.length > 0 ? toRaw(features) : null);
  if (!key) return WITHOUT_ROWS;
  let results = resultsByRequest.get(key);
  if (!results) {
    results = request ? freshResults(requestRows(request)) : storedResults(features);
    if (request) rowsRequest.set(results, request);
    resultsByRequest.set(key, results);
  }
  return results;
};
/**
 * The last adoption of the page's rows.
 * @type {{ features: readonly RuleFeature[] | null, request: RuleRowsRequest | null, results: RequestRuleResults | null }}
 */
const adopted = { features: null, request: null, results: null };
/**
 * Ties the rows `features` of the catalog a render admits to `request`, the request it rendered (the object its
 * commit installs as the committed request): they read its results from the admission on, also while the page still
 * commits the previous request, and the page never ties them to another request. The results are those of
 * `rowsRevision`, the revision Python named the render's rows by: rows the last render admitted under the same
 * revision are the same rows, so they keep their results and no rule is matched again (`lastAdmitted`). The results
 * hold each rule's result by the rule's content (`ruleKey`, `visibilityRuleKey`), so a rule added or changed over
 * equal rows has none yet and is matched.
 * @param {RuleRowsRequest} request
 * @param {readonly RuleFeature[]} features
 * @param {string} rowsRevision
 */
export const admitRuleRows = (request, features, rowsRevision) => {
  const reused = lastAdmitted.revision === rowsRevision ? lastAdmitted.results : null;
  const results = reused ?? freshResults(requestRows(request));
  if (!reused) rowsRequest.set(results, request);
  Object.assign(lastAdmitted, { revision: rowsRevision, results });
  resultsByRequest.set(request, results);
  features.forEach((feature) => {
    const raw = toRaw(feature);
    requestOfFeature.set(raw, results);
    admittedRows.add(raw);
  });
  adopted.features = null;
};
/**
 * The rule results the page's rows `features` read, those of the request they are rows of: a render's rows keep the
 * request it admitted them with (`admitRuleRows`); the others (a Session Load's catalog) are rows of `request`, the
 * committed request (null: a Result without one), and read its results from now on. The last adoption is kept, so a
 * preparation that finds its matches known walks no feature.
 * Python matches the rows over the request the caller names when the results are that request's too: renders under
 * one rows revision share their results, and the Worker keeps the resources of the committed request and of the
 * render it stages, not those of the first request admitted under that revision, which a later render releases.
 * @param {RuleRowsRequest | null} request
 * @param {readonly RuleFeature[]} features
 * @returns {RequestRuleResults}
 */
export const requestRuleResults = (request, features) => {
  if (adopted.results && adopted.features === features && adopted.request === request) return adopted.results;
  const committed = resultsOfRequest(request, features);
  features.forEach((feature) => {
    const raw = toRaw(feature);
    if (!admittedRows.has(raw)) requestOfFeature.set(raw, committed);
  });
  // The rows of one catalog are rows of one request.
  const admitted = features.find((feature) => admittedRows.has(toRaw(feature)));
  const results = (admitted && resultsOf(admitted)) || committed;
  if (request && resultsByRequest.get(request) === results && rowsRequest.get(results) !== request) {
    results.rows = requestRows(request);
    rowsRequest.set(results, request);
  }
  Object.assign(adopted, { features, request, results });
  return results;
};
/** @param {RuleFeature} feature */
const resultsOf = (feature) => requestOfFeature.get(toRaw(feature));
/**
 * The synthetic identity Python names `feature` by as a stored row of a Result without its request; null for a row of
 * a request, which Python names by its catalog identity.
 * @param {RuleFeature} feature
 * @returns {FeatureSequenceInput | null}
 */
export const storedRowIdentity = (feature) => resultsOf(feature)?.stored?.get(toRaw(feature)) ?? null;
/** @param {RuleFeature} feature */
const identityOf = (feature) => stableFeatureOverrideKey(
  storedRowIdentity(feature) ?? /** @type {Record<string, unknown>} */ (toRaw(feature)));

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
 * @property {number} ownColored Of the drawn features the rule matches, those whose own color wins over the rule,
 *   which the rule, or a rule that draws them alike, colors once `ownColorRows` go.
 * @property {Rule[]} ownColorRows Every `hash` row that names one of those features' instances (their own color), in
 *   table order; a duplicate would win next, so every one is listed.
 * @property {{ rule: Rule, count: number }[]} otherRules The rules that color the other matched features first, in
 *   table order, each with how many it colors; a `hash` row naming a stable hash (it can color several features) is one.
 * @property {boolean} noMatch Whether the rule matches no drawn feature.
 */
// Whether a color rule write is seen: null when `after.rule` colors one of
// `features`, or `before.rule` colored one before the write, or every matched
// feature is drawn as `after.rule` draws it by a rule that colors it first and
// draws alike (`drawsAlike`; OV-4609); and null when a match is unknown
// (pending or declined), so it never answers on a guess; else why it colors
// the features not drawn alike, which give the only reasons. Python's ranks
// decide every winner (`ruleMatcher`). A feature's own color is a `hash` row
// naming its instance ("This feature only"); a matched feature counts under it
// when the rule, or a rule that draws alike, colors it once its own color rows
// go, else under the rule that colors it first then.
/**
 * @template {ColorRule} Rule
 * @param {RuleInTable<Rule>} after The rule as written, in the table after the write.
 * @param {RuleInTable<Rule> | null} before The rule before the write in the table before it; null for an added rule.
 * @param {Iterable<RuleFeature>} features The drawn features.
 * @param {(type: string, winner: Rule, rule: Rule) => boolean} drawsAlike Whether a feature of the type that `winner`
 *   colors is drawn as `rule` would draw it (`rulesDrawAlike` of services/specific-color-rules.js, the Legend owner).
 * @returns {UnseenRule<Rule> | null}
 */
export const unseenRule = (after, before, features, drawsAlike) => {
  const colors = ruleMatcher(after.rules);
  const colorsBefore = before && ruleMatcher(before.rules);
  const ownColorRows = after.rules.filter((row) => row !== after.rule && namedFeatureInstance(row));
  const withoutOwnColors = ruleMatcher(after.rules.filter((row) => !ownColorRows.includes(row)));
  /** @type {Set<Rule>} */
  const own = new Set();
  /** @type {Map<unknown, number>} */
  const others = new Map();
  let noMatch = true;
  let ownColored = 0;
  // Whether `winner`, a rule that colors a matched feature, draws it as `after.rule` would; `after.rule` matches the
  // feature, so its recorded matches hold a rule and one colors it.
  /** @param {RuleFeature} feature @param {unknown} winner */
  const alike = (feature, winner) => drawsAlike(String(feature.type ?? ''), /** @type {Rule} */ (winner), after.rule);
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
    noMatch = false;
    if (alike(feature, winner)) continue;
    const next = withoutOwnColors.first(feature);
    if (next === after.rule || alike(feature, next)) {
      ownColored += 1;
      ownColorRows.forEach((row) => { if (ruleMatchesFeature(feature, row)) own.add(row); });
    } else {
      others.set(next, (others.get(next) ?? 0) + 1);
    }
  }
  if (!noMatch && !ownColored && !others.size) return null;
  return {
    ownColored,
    ownColorRows: ownColorRows.filter((row) => own.has(row)),
    otherRules: after.rules.filter((row) => others.has(row)).map((rule) => ({ rule, count: others.get(rule) ?? 0 })),
    noMatch
  };
};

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
