// @ts-check
import { normalizeSpecificRule } from '../services/specific-color-rules.js';
import { normalizeFeatureSelectorMetadata } from '../services/feature-selector.js';
import { getFeatureColorRuleHash, getRenderedFeatureHash } from '../services/feature-utils.js';
import { normalizeUserFacingError } from '../utils/error-normalization.js';
import { toRaw } from '../utils/vue-raw.js';
import { appliedFeatureColors } from '../utils/color-utils.js';
import { featureVisibilityRows } from '../services/feature-visibility.js';
import {
  recordRuleMatches, recordVisibilityMatch, ruleKey, ruleKeysPending, ruleMatcher, visibilityRuleKnown
} from '../services/rule-matchers.js';
/** @import { FeatureLike } from '../services/feature-utils.js' */
/** @import { ColorRule, RuleFeature, VisibilityRule } from '../services/rule-matchers.js' */
/** @import { SpecificColorRule } from '../services/specific-color-rules.js' */
/** @import { DrawingState, LinearSeq, WebState } from '../state.js' */
/** @import { RequestProgress } from '../services/diagram-generation.js' */
/** @import { FeatureVisibilityRule } from '../services/feature-visibility.js' */
/** @import { ColorRuleCondition, JoinedLegendRow, LabelRuleRow, RuleEvaluationResult, RuleFeaturePayload, SynthesisQualifiers, SynthesisQualifiersRequest, SynthesizeColorRulesRequest, SynthesizedColorRules, VisibilityRuleRow } from '../contracts/rule-synthesis.generated.js' */

// A feature of a catalog before schema 5 has no drawn selector values. Where
// its rendered ID carries its source hash, its record was drawn with the
// source's coordinates and the source values are the drawn ones; otherwise (a
// cropped, reverse-complemented, or rotated record) a `location` or
// `record_location` rule is not matched live (R4: the fast path declines what
// it cannot read exactly).
export const DRAWN_SELECTOR_QUALIFIERS = new Set(['location', 'record_location']);
/**
 * The values a feature of feature catalog 5 was drawn with (`null` once unknown).
 * @typedef {{ hash: string | null, location: string | null, recordLocation: string | null }} DrawnSelector
 */
/**
 * A feature the rule helpers read: its catalog row, with the drawn selector
 * when it has one (owned by `services/feature-catalog.js`).
 * @typedef {FeatureLike & { drawnSelector?: DrawnSelector | null }} RuleMatchedFeature
 */
/** @param {RuleMatchedFeature | null | undefined} feature */
export const drawnSelectorUnknown = (feature) => !feature?.drawnSelector
  && Object.prototype.hasOwnProperty.call(feature || {}, 'drawnSelector')
  && getRenderedFeatureHash(feature) !== String(feature?.selector?.hash || '');
// The indexes of the `rules` a feature declines (`drawnSelectorUnknown`).
/** @param {readonly ColorRule[]} rules */
const liveMatchDeclines = (rules) => {
  const drawnRules = rules.flatMap((rule, index) => (
    DRAWN_SELECTOR_QUALIFIERS.has(String(rule?.qual || '').toLowerCase()) ? [index] : []
  ));
  /** @param {RuleMatchedFeature} feature */
  return (feature) => (drawnSelectorUnknown(feature) ? drawnRules : []);
};
// A catalog feature that Python did not render carries no drawn values (feature
// catalog 5 has them on rendered features only), so a `location` or
// `record_location` rule is not matched live for it.
/**
 * @param {RuleMatchedFeature} feature
 * @param {VisibilityRule} rule
 */
const declinesVisibilityMatch = (feature, rule) => {
  const qualifier = String(rule?.qualifier || '').toLowerCase();
  return Object.prototype.hasOwnProperty.call(feature || {}, 'drawnSelector')
    ? drawnSelectorUnknown(feature) && DRAWN_SELECTOR_QUALIFIERS.has(qualifier)
    : DRAWN_SELECTOR_QUALIFIERS.has(qualifier);
};
// Generate matches `location` and `record_location` rules against the drawn
// feature (D-14): a cropped or reverse-complemented record draws other
// coordinates than its source. The catalog gives those drawn values
// (`drawnSelector`, feature catalog 5, OV-02); a feature of an older catalog
// sends its source values only where they are the drawn ones. A `hash` rule
// matches the feature's source-record hash on every record (OV-401), and its
// feature instance, which names one feature of one record (PD-OI-069 revision
// 2): Python composes it from the catalog identity every catalog feature
// carries (`record_key`, `biological_feature_id`), so a catalog saved before
// rules named instances matches the same way; the payload composes none.
// The payload of a feature without a label is built once per feature object;
// its type is Python's (gbdraw/web_support/rule_matching.py, R7).
/** @type {WeakMap<object, RuleFeaturePayload>} */
const payloads = new WeakMap();
/**
 * @param {RuleMatchedFeature} feature
 * @param {string} [label]
 * @returns {RuleFeaturePayload}
 */
export const ruleFeaturePayload = (feature, label = '') => {
  const source = toRaw(feature);
  const known = label === '' ? payloads.get(source) : undefined;
  if (known) return known;
  const payload = buildRuleFeaturePayload(feature, label);
  if (label === '') payloads.set(source, payload);
  return payload;
};
/**
 * The qualifier keys `rules` read, trimmed and lowercased: each rule's `field`
 * (`qual` for a color rule, `qualifier` for a visibility or label rule).
 * @param {readonly object[]} rules
 * @param {'qual' | 'qualifier'} field
 * @returns {ReadonlySet<string>}
 */
export const qualifiersRead = (rules, field) => new Set(rules.map((rule) => (
  String(/** @type {Record<string, unknown>} */ (rule)[field] ?? '').trim().toLowerCase()
)));
/**
 * The payload of `feature` for rules that read the qualifiers `read`
 * (`qualifiersRead`): only those keep their names and values (D5-16), so a
 * long `/translation` goes to Python only for a rule that reads it. Generate
 * ranks a color rule by its key's place among the feature's keys, so every
 * other key keeps its place under a short name of its own with no values:
 * `-0`, `-1`, ... (not an array index, which an object would move first),
 * skipping a name in `read`. Such a name equals its trimmed lowercase, so no
 * rule reads it and it never stands before a key a rule reads; Python matches
 * and ranks as on the whole payload. Keys compare trimmed and lowercased:
 * Python reads a visibility or label rule's key in any case and a color
 * rule's as written, and both are covered.
 * @param {RuleMatchedFeature} feature
 * @param {ReadonlySet<string>} read
 * @param {string} [label]
 * @returns {RuleFeaturePayload}
 */
export const ruleFeaturePayloadReading = (feature, read, label = '') => {
  const payload = ruleFeaturePayload(feature, label);
  const entries = Object.entries(payload.qualifiers);
  const reads = (/** @type {string} */ key) => read.has(key.trim().toLowerCase());
  if (entries.every(([key]) => reads(key))) return payload;
  let unread = 0;
  const placeholder = () => {
    while (read.has(`-${unread}`)) unread += 1;
    return `-${unread++}`;
  };
  return { ...payload, qualifiers: Object.fromEntries(entries.map(([key, values]) => (reads(key) ? [key, values] : [placeholder(), []]))) };
};
/**
 * The payloads of `features` for `rules`, which read the key `field` names.
 * @param {readonly RuleMatchedFeature[]} features
 * @param {readonly object[]} rules
 * @param {'qual' | 'qualifier'} field
 */
const payloadsReading = (features, rules, field) => {
  const read = qualifiersRead(rules, field);
  return features.map((feature) => ruleFeaturePayloadReading(feature, read));
};
/**
 * The payloads of the features a label rule table is imported over, each with the label text it shows.
 * @param {readonly object[]} rules
 * @param {readonly { feature?: RuleMatchedFeature | null, featureId: string, sourceText: string }[]} targets
 */
export const labelRulePayloads = (rules, targets) => {
  const read = qualifiersRead(rules, 'qualifier');
  return targets.map((target) => ruleFeaturePayloadReading(
    target.feature || /** @type {RuleMatchedFeature} */ ({ type: '', svg_id: target.featureId }), read, target.sourceText));
};
/** @param {unknown} value @returns {string | null} A catalog identity field, null where the feature has none. */
const identityText = (value) => (typeof value === 'string' && value ? value : null);
/**
 * @param {RuleMatchedFeature} feature
 * @param {string} label
 * @returns {RuleFeaturePayload}
 */
const buildRuleFeaturePayload = (feature, label) => {
  const metadata = normalizeFeatureSelectorMetadata(feature);
  const qualifiers = Object.fromEntries(Object.entries(feature.selector?.qualifiers || feature.qualifiers || metadata.qualifiers)
    .map(([key, values]) => [key, (Array.isArray(values) ? values : [values]).filter(value => value != null).map(String)]));
  const drawn = feature?.drawnSelector;
  const identity = {
    record_key: identityText(feature.record_key),
    feature_id: identityText(feature.biological_feature_id)
  };
  const selector = drawn
    ? { hash: getFeatureColorRuleHash(feature) || null, ...identity, location: drawn.location, record_location: drawn.recordLocation }
    : drawnSelectorUnknown(feature)
      ? { hash: getFeatureColorRuleHash(feature) || null, ...identity, location: null, record_location: null }
      : {
          hash: getFeatureColorRuleHash(feature) || metadata.stableFeatureId,
          ...identity,
          location: metadata.location,
          record_location: metadata.recordLocation || `${metadata.record}:${metadata.position}`
        };
  return { type: metadata.featureType, record: metadata.record, qualifiers, selector, label };
};

/**
 * The rule table a synthesis answer gives over the table `current` it was
 * asked about: a number keeps that row, a row with `row` copies that row under
 * the pattern `val` (a reset keeps a shared rule for the other copies), any
 * other row is new.
 * @param {SynthesizedColorRules['table']} table
 * @param {readonly Partial<SpecificColorRule>[]} current
 * @returns {Partial<SpecificColorRule>[]}
 */
export const synthesizedRuleTable = (table, current) => table.map((row) => (
  typeof row === 'number' ? current[row] : 'row' in row ? { ...current[row.row], val: row.val } : row
));

/**
 * The listed Legend row an edit joins, as a synthesis request names it
 * (OV-2193): the place in `current` of the first of the rules `drawn` that the
 * row draws, and the places of the `rows` that join it; null for a row that
 * no rule of `current` draws, which has no place in the table.
 * @param {readonly unknown[]} drawn
 * @param {readonly Partial<SpecificColorRule>[]} current
 * @param {readonly Partial<SpecificColorRule>[]} rows
 * @returns {JoinedLegendRow | null}
 */
export const joinedLegendRow = (drawn, current, rows) => {
  const own = new Set(drawn);
  const at = current.findIndex((rule) => own.has(rule));
  return at < 0 ? null : { at, rows: rows.map((rule) => current.indexOf(rule)).filter((index) => index >= 0) };
};

// A run (`runWhenPrepared`) that fails, in its preparation or its commit,
// shows its error as the caller's `operation`, unless another error replaced
// the one shown when it started. Every owner that runs through the rule
// preparation reports a failure this way.
/**
 * @param {Partial<Pick<WebState, 'errorLog'>>} state The error log (optional while svg-actions.js passes an untyped state).
 * @param {string} operation
 * @param {() => unknown} run
 * @returns {unknown} What `run` returned; a promise it returned, with the failure reported.
 */
export const reportRuleRunFailure = (state, operation, run) => {
  const previousAlert = state.errorLog?.value;
  // Every value but null and undefined reads `catch` (a promise's method, or undefined), and `?.` covers those two.
  const result = /** @type {{ catch?: Promise<unknown>['catch'] } | null | undefined} */ (run());
  return result?.catch ? result.catch((error) => {
    if (state.errorLog && state.errorLog.value === previousAlert) {
      state.errorLog.value = normalizeUserFacingError(error, { operation, stage: 'helper' });
    }
  }) : result;
};

// Runs `commit` once the matches it reads are prepared (`preparations`, the
// color rule matches first): at once when they are, after them when the color
// matches are still current (else `stale` answers), and not while a session
// operation runs. A failed color preparation rejects (`reportRuleRunFailure`).
/**
 * @param {Partial<Pick<WebState, 'sessionOperationAvailability'>>} state Optional while svg-actions.js passes an untyped state.
 * @param {() => (boolean | Promise<unknown>)[]} preparations
 * @param {() => unknown} commit
 * @param {() => unknown} [stale]
 */
export const runWhenPrepared = (state, preparations, commit, stale = () => undefined) => {
  if (state.sessionOperationAvailability?.()) return state.sessionOperationAvailability();
  const prepared = preparations();
  if (prepared.every((value) => value === true)) return commit();
  return Promise.all(prepared).then(([current]) =>
    state.sessionOperationAvailability?.() || (current ? commit() : stale()));
};

/**
 * What the diagram helper `evaluateRules` matches (R7): the feature payloads,
 * and the rules of one kind in table order. Python's `evaluate_rules_json`
 * (gbdraw/web_support/rule_matching.py) takes the three as separate
 * arguments; their types, and its answer `RuleEvaluationResult`, are Python's.
 * The color rows are `Partial` as the rule table's rows are typed
 * (`Partial<SpecificColorRule>`); Python reads all three fields.
 * @typedef {{ features: RuleFeaturePayload[] } & (
 *   { kind: 'color', rules: readonly Partial<ColorRuleCondition>[] }
 *   | { kind: 'visibility', rules: readonly VisibilityRuleRow[] }
 *   | { kind: 'label', rules: readonly LabelRuleRow[] }
 * )} RuleEvaluationRequest
 */
/**
 * The options of one evaluation: the progress observer of a run.
 * @typedef {{ onProgress?: ((progress: RequestProgress) => void) | null }} RuleEvaluationOptions
 */
/**
 * What `prepareDrawn` resolves to when Generate rejects the visibility rule
 * table: the evaluation's error.
 * @typedef {{ error: unknown }} RuleTableRejection
 */
/**
 * The error of a visibility rule table Generate rejects, read from what
 * `prepareDrawn` resolved to; undefined for any other outcome.
 * @param {boolean | RuleTableRejection} outcome
 */
export const visibilityTableError = (outcome) => (typeof outcome === 'object' ? outcome.error : undefined);

// A visibility rule table as Python reads it, in table order.
/** @param {readonly FeatureVisibilityRule[]} rules */
const visibilityDraft = (rules) => rules.map((rule) => ({
  recordId: rule.recordId, featureType: rule.featureType, qualifier: rule.qualifier,
  value: rule.value, action: rule.action
}));

/** @typedef {boolean | RuleTableRejection} VisibilityOutcome */
// The verdict of the newest evaluation of a visibility rule table: the table
// (its rows as JSON) and what the evaluation resolved to, or its promise
// while it runs. `record` keeps an evaluation of the table `prepareDrawn`
// sends; `rejected` says whether Python rejects the table the drawing holds
// now (`rules`), as that newest evaluation answers: a promise while it runs,
// false for a table no evaluation read. It evaluates nothing. `draft` is the
// table the drawing holds now, as Python reads it.
/** @param {{ visibilityRules: () => readonly FeatureVisibilityRule[] }} drawing */
const createVisibilityVerdict = ({ visibilityRules: rules }) => {
  /** @type {{ table: string, outcome: VisibilityOutcome | Promise<VisibilityOutcome> }} */
  let newest = { table: '[]', outcome: true };
  const draft = () => visibilityDraft(rules());
  return {
    draft,
    /** @param {ReturnType<typeof visibilityDraft>} draft @param {Promise<VisibilityOutcome>} outcome */
    record: (draft, outcome) => {
      const table = JSON.stringify(draft);
      newest = { table, outcome };
      void outcome.then((settled) => {
        if (newest.outcome === outcome) newest = { table, outcome: settled };
      });
      return outcome;
    },
    /** @returns {boolean | Promise<boolean>} */
    rejected: () => {
      const { table, outcome } = newest;
      if (table !== JSON.stringify(draft())) return false;
      return outcome instanceof Promise
        ? outcome.then((settled) => Boolean(visibilityTableError(settled)))
        : Boolean(visibilityTableError(outcome));
    }
  };
};

/**
 * @typedef {object} RulePreparationOptions
 * @property {Pick<WebState, 'activeDrawing' | 'biologicalFeatures' | 'extractedFeatures' | 'mode' | 'results'
 *   | 'selectedResultIndex' | 'sessionOperationAvailability' | 'svgResultIdentity' | 'paletteDefinitions'
 *   | 'appliedPaletteName' | 'appliedPaletteColors'>} state The applied palette gives the type colors the Legend
 *   order Python answers reads (`synthesizeGroup`).
 * @property {(payload: RuleEvaluationRequest, options?: RuleEvaluationOptions) => Promise<RuleEvaluationResult>} evaluate
 *   The diagram helper that matches rules against feature payloads (R7).
 * @property {(request: SynthesizeColorRulesRequest) => Promise<SynthesizedColorRules>} synthesize
 *   The diagram helper that writes the rules of a group color edit (OV-244, Owner R-07).
 * @property {(request: SynthesisQualifiersRequest) => Promise<SynthesisQualifiers>} synthesisQualifiers
 *   The diagram helper that names the qualifiers the candidate conditions of a color edit read (D5).
 * @property {{ value: boolean }} [pending] Receives whether a preparation is running.
 * @property {{ value: boolean }} [blocking] Receives whether an edit's preparation is running: one
 *   that is not a `view` preparation (OV-377). Save and Load wait for it.
 * @property {() => readonly FeatureVisibilityRule[]} [visibilityRules] The Feature visibility rule rows, in table order.
 */

/**
 * The inputs the matches depend on (`snapshot`): the file lists keep their identity;
 * the other members compare with `===`.
 * @typedef {{ linearFiles: unknown[], inputFiles: unknown[] } & Record<string, unknown>} RuleInputsSnapshot
 */

/**
 * The candidate rules a commit or a run admits (`prepareCandidate`).
 * @typedef {object} RuleCandidate
 * @property {readonly Partial<SpecificColorRule>[]} rules The rule rows, as `normalizeSpecificRule` writes them
 *   (as given with `options.asGiven`); a caption stays as written.
 * @property {RuleInputsSnapshot} snapshot The inputs the candidate was prepared from.
 */

/**
 * The features a preparation matches: the page's (`ruleTargets` of its catalog and biological features) unless
 * given, as a render gives those of the catalog it admits before its commit makes them the page's.
 * @typedef {{ targets?: RuleFeature[] }} RulePreparationTargets
 */

// The features the rule matches are read for: the catalog features and the
// biological ones, each once. The page's (`createRulePreparation`) and those
// a render admits (app/run-analysis.js) are read as one union, so matches a
// render records before its commit are the matches the page reads after it.
/**
 * @param {{ extractedFeatures: readonly RuleFeature[], biologicalFeatures: readonly RuleFeature[] }} features
 * @returns {RuleFeature[]}
 */
export const ruleTargets = ({ extractedFeatures, biologicalFeatures }) => [...new Set([...extractedFeatures, ...biologicalFeatures])];

// Whether Python has accepted a rule's key (`validated`): a key's syntax is a fact of its content.
/** @param {ReadonlySet<string>} validated */
const acceptedIn = (validated) => (/** @type {ColorRule | Partial<SpecificColorRule>} */ rule) => validated.has(ruleKey(rule));

/**
 * The rule preparation: every owner that reads rule matches runs through it
 * (R13), as the whole-object `rulePreparation` or as one function of it.
 * @typedef {object} RulePreparation
 * @property {(rules?: readonly Partial<SpecificColorRule>[], options?: RulePreparationTargets & { blocked?: () => boolean, view?: boolean } & RuleEvaluationOptions) => boolean | Promise<boolean>} prepare
 *   True at once when the matches of `rules` are prepared, else a promise of whether they are now.
 *   `options.blocked` says whether a Session operation discards the matches (default: any Session operation);
 *   the other options are the evaluation's.
 * @property {(rules?: readonly Partial<SpecificColorRule>[]) => void} retain
 *   Keeps the rules a History restore replaces, so the next preparation matches them with the restored ones.
 * @property {(options?: { strict?: boolean, view?: boolean }) => boolean | Promise<boolean | RuleTableRejection>} prepareDrawn
 *   Prepares what `resolveFeatureDrawn` reads; resolves to `{ error }` when Generate rejects the visibility rule table.
 *   `strict` rejects when the color preparation fails and resolves to false when it is stale, as a run does.
 *   `view` marks a preparation that only reads the matches (a popup opening): it does not raise `blocking`.
 * @property {(rules?: readonly Partial<SpecificColorRule>[]) => boolean} isPrepared
 * @property {(rules?: readonly Partial<SpecificColorRule>[], options?: RulePreparationTargets & { asGiven?: boolean, alsoMatch?: readonly Partial<SpecificColorRule>[] } & RuleEvaluationOptions) => Promise<RuleCandidate | null>} prepareCandidate
 *   `options.asGiven` prepares the rules as they are, without writing them as `normalizeSpecificRule` does.
 *   `options.alsoMatch` are rows the same request also matches, not rows of the candidate: those whose keys Python
 *   has accepted (a row it never accepted is left out, so it cannot refuse the request).
 * @property {(group: GroupColorEdit, rules: readonly SpecificColorRule[]) => Promise<SynthesizedColorRules>} synthesizeGroup
 *   Python's rules for coloring `group.features` as one group over the rule table `rules` and the whole catalog.
 * @property {() => RuleInputsSnapshot} snapshot The inputs the matches depend on.
 * @property {(before: RuleInputsSnapshot) => boolean} isCurrent Whether `before` is still the current inputs.
 * @property {() => boolean | Promise<boolean>} visibilityTableRejected Whether Generate rejects the visibility rule
 *   table the drawing holds now, as the newest evaluation of that table answered; a promise while it runs, and false
 *   for a table no evaluation read.
 * @property {{ value: boolean }} pending
 */

/**
 * One group color edit: the selected features, found in the catalog by their
 * rendered id (`svg_id`; a feature without one is not drawn and takes no rule),
 * the label texts each shows (aligned with `features`), and the color and
 * caption they take; `scope` "features" colors each feature by itself, and "row"
 * colors them as a group that takes their Legend row whole, in its place.
 * `joins` is the listed Legend row the edit joins, which keeps its place (OV-2193), else null.
 * `drawn` are the features the displayed Result draws, in the order it draws them, found by
 * identity among the catalog features: Python answers the Legend order of the next table for them.
 * @typedef {object} GroupColorEdit
 * @property {SynthesizeColorRulesRequest['scope']} scope
 * @property {readonly (RuleMatchedFeature & { svg_id?: string | null })[]} features
 * @property {readonly string[][]} labels
 * @property {string} color
 * @property {string} caption
 * @property {SynthesizeColorRulesRequest['joins']} joins
 * @property {Iterable<object>} drawn
 */

/**
 * An input, and for a list its members at every depth (a Depth matrix, a ring's genome files).
 * @param {unknown} input
 * @returns {unknown[]}
 */
const inputAndMembers = (input) => (Array.isArray(input) ? [input, ...input.flatMap(inputAndMembers)] : [input]);

/**
 * Python's rules for one group color edit over the catalog features `targets`. Every catalog feature goes to
 * Python, which refuses a condition that matches an unselected one, with the qualifiers the edit reads only (D5):
 * its rules' keys and the keys Python names for its candidate conditions (`synthesisQualifiers`).
 * @param {readonly RuleFeature[]} targets
 * @param {GroupColorEdit} edit
 * @param {readonly SpecificColorRule[]} rules
 * @param {SynthesizeColorRulesRequest['palette']} palette The type colors of the displayed Result.
 * @param {RulePreparationOptions['synthesize']} synthesize
 * @param {RulePreparationOptions['synthesisQualifiers']} synthesisQualifiers
 * @returns {Promise<SynthesizedColorRules>}
 */
const synthesizeGroupOver = async (targets, { scope, features: selected, labels, color, caption, joins, drawn }, rules,
  palette, synthesize, synthesisQualifiers) => {
  /** @type {Map<object, number>} */
  const indexOf = new Map(targets.map((feature, index) => [feature, index]));
  /** @type {Map<string, string[]>} */
  const labelsById = new Map();
  selected.forEach((feature, index) => { if (feature.svg_id) labelsById.set(feature.svg_id, [...labels[index]]); });
  const picked = targets.flatMap((feature, index) => {
    const id = /** @type {{ svg_id?: unknown }} */ (feature).svg_id;
    return typeof id === 'string' && labelsById.has(id) ? [index] : [];
  });
  const pickedLabels = picked.map((index) => labelsById.get(/** @type {{ svg_id: string }} */ (targets[index]).svg_id) || []);
  const candidates = await synthesisQualifiers({
    scope, features: picked.map((index) => ruleFeaturePayload(targets[index])), labels: pickedLabels
  });
  const read = new Set([...qualifiersRead(rules, 'qual'), ...candidates.qualifiers]);
  return synthesize({
    scope,
    features: targets.map((feature) => ruleFeaturePayloadReading(feature, read)),
    selected: picked,
    labels: pickedLabels,
    rules: rules.map(({ feat, qual, val, color, cap }) => ({ feat, qual, val, color, cap })),
    color,
    caption,
    joins,
    drawn: [...drawn].flatMap((feature) => {
      const index = indexOf.get(feature);
      return index === undefined ? [] : [index];
    }),
    palette
  });
};

/**
 * @param {RulePreparationOptions} options
 * @returns {RulePreparation}
 */
export const createRulePreparation = ({
  state, evaluate, synthesize, synthesisQualifiers, pending = { value: false }, blocking = { value: false },
  visibilityRules = () => []
}) => {
  // The rule keys Python accepted: a key's syntax is a fact of its content.
  /** @type {Set<string>} */
  const validated = new Set();
  let pendingCount = 0;
  let blockingCount = 0;
  // Raises `pending` (and `blocking`, unless `view`) until the returned release runs.
  /** @param {boolean} view */
  const track = (view) => {
    pending.value = ++pendingCount > 0;
    if (!view) blocking.value = ++blockingCount > 0;
    return () => {
      pending.value = --pendingCount > 0;
      if (!view) blocking.value = --blockingCount > 0;
    };
  };
  // The catalog and biological features, each once, built again only when
  // either array is replaced (CW-06 row M1). Both arrays are replaced
  // wholesale, never changed in place after adoption, so their raw identities
  // key the union; callers read it and do not change it.
  /** @type {{ catalog: unknown, biology: unknown, union: RuleFeature[] } | null} */
  let union = null;
  /** @returns {RuleFeature[]} */
  const features = () => {
    const catalog = toRaw(state.extractedFeatures.value);
    const biology = toRaw(state.biologicalFeatures.value);
    if (!union || union.catalog !== catalog || union.biology !== biology) {
      union = { catalog, biology, union: ruleTargets({
        extractedFeatures: state.extractedFeatures.value, biologicalFeatures: state.biologicalFeatures.value
      }) };
    }
    return union.union;
  };
  // The drawing inputs the matches depend on, as JSON. Each is a computed of
  // the active drawing: it is stringified again only after one of the reactive
  // values it read changed, not on each currency check (a rule commit runs
  // about ten), so the N-sized feature color overrides are stringified at most
  // once per change.
  const computed = globalThis.window?.Vue?.computed ?? ((/** @type {() => string} */ getter) => ({ get value() { return getter(); } }));
  /** @type {Record<string, (drawing: DrawingState) => unknown>} */
  const drawingInputReaders = {
    rules: (drawing) => drawing.manualSpecificRules,
    legend: (drawing) => drawing.legendEntries?.value || [],
    legendColors: (drawing) => drawing.legendColorOverrides || {},
    legendStrokes: (drawing) => drawing.legendStrokeOverrides || {},
    featureColors: (drawing) => drawing.featureColorOverrides || {},
    featureVisibility: (drawing) => featureVisibilityRows(Object.values(drawing.featureOverrides || {}))
  };
  const drawingInputs = Object.entries(drawingInputReaders).map(([key, read]) => (
    /** @type {[string, { value: string }]} */ ([key, computed(() => JSON.stringify(read(state.activeDrawing())))])
  ));
  // The shown drawing's inputs only: its rows match on its own input type,
  // records, and cards, never another drawing's (R16-4).
  /** @returns {RuleInputsSnapshot} */
  const snapshot = () => {
    /** @type {DrawingState} */
    const drawing = state.activeDrawing();
    const { files } = drawing;
    return {
      catalog: state.extractedFeatures.value,
      biology: state.biologicalFeatures.value,
      result: state.svgResultIdentity.value,
      mode: state.mode.value,
      inputKind: drawing.inputType.value,
      // The Specific rules file (R16-4).
      file: files.t_color,
      linearFiles: drawing.linearSeqs
        .flatMap((/** @type {LinearSeq} */ sequence) => [sequence.gb, sequence.gff, sequence.fasta]),
      resultNames: JSON.stringify(state.results.value.map((/** @type {{ name?: unknown }} */ result) => result.name)),
      selectedResult: state.selectedResultIndex.value,
      ...Object.fromEntries(drawingInputs.map(([key, input]) => [key, input.value])),
      // Physical source, palette, and selector inputs retain their identity while
      // request-owned comparison artifacts are published independently.
      inputFiles: /** @type {unknown[]} */ ([
        ...drawing.circularSources.flatMap((source) => [source.gb, source.gff, source.fasta]), files.c_depth,
        files.c_conservation_blasts, files.c_conservation_blasts_source,
        files.c_conservation_fastas, files.c_conservation_sequence_sources,
        files.d_color, files.blacklist, files.whitelist, files.qualifier_priority
      ]).flatMap(inputAndMembers)
    };
  };
  /** @type {RulePreparation['isCurrent']} */
  const isCurrent = (before) => {
    const after = snapshot();
    return Object.keys(before).every((key) => key === 'linearFiles' || key === 'inputFiles'
      ? before[key].length === after[key].length && before[key].every((file, index) => file === after[key][index])
      : before[key] === after[key]);
  };
  /**
   * @param {RuleFeature[]} targets
   * @param {ColorRule[]} draft
   */
  const matchesPrepared = (targets, draft) => !draft.length || (
    draft.every(acceptedIn(validated)) && ruleMatcher(draft).ready(targets)
  );
  /** @type {RulePreparation['isPrepared']} */
  const isPrepared = (rules = state.activeDrawing().manualSpecificRules) => {
    const draft = [...new Map(rules.map((rule) => [ruleKey(rule), rule])).values()];
    return matchesPrepared(features(), draft);
  };
  // Rules a restore replaces: the next preparation matches them with the
  // restored ones, in one evaluation, so the Legend change of the restore is
  // read from known matches (`retain`).
  /** @type {readonly Partial<SpecificColorRule>[]} */
  let retained = [];
  /** @type {RulePreparation['retain']} */
  const retain = (rules = []) => { retained = rules; };
  /** @type {RulePreparation['prepare']} */
  const prepare = (rules = state.activeDrawing().manualSpecificRules, {
    blocked = () => Boolean(state.sessionOperationAvailability()), view = false, targets = features(), ...options
  } = {}) => {
    const draft = [...new Map([...rules, ...retained].map((rule) => [ruleKey(rule), { feat: rule.feat, qual: rule.qual, val: rule.val }])).values()];
    // Empty catalogs still require syntax validation at input boundaries.
    if (matchesPrepared(targets, draft)) return true;
    // Only the rules without a result for every target, or not yet validated,
    // go to Python; the others' results are already known.
    const pendingKeys = new Set(ruleKeysPending(targets, draft.map(ruleKey)));
    const sent = draft.filter((rule) => pendingKeys.has(ruleKey(rule)) || !validated.has(ruleKey(rule)));
    const before = snapshot();
    const release = track(view);
    return evaluate({ features: payloadsReading(targets, sent, 'qual'), rules: sent, kind: 'color' }, options)
      .then((result) => {
        if (!isCurrent(before) || blocked()) return false;
        const keys = sent.map(ruleKey);
        keys.forEach((key) => validated.add(key));
        const declines = liveMatchDeclines(sent);
        recordRuleMatches(targets, keys, (index) => ({
          matched: result.matches[index], priorities: result.priorities[index], declined: declines(targets[index])
        }));
        return true;
      }).finally(release);
  };
  // The verdict of the newest evaluation of the visibility rule table (`visibilityTableRejected`).
  const visibilityVerdict = createVisibilityVerdict({ visibilityRules });
  // The visibility rule matches of every catalog feature. The rules go to
  // Python in table order, so a table Generate rejects (an invalid regex)
  // fails with Generate's error and row: its matches stay unknown, and the
  // preparation resolves to `{ error }`.
  /** @returns {boolean | Promise<boolean | RuleTableRejection>} */
  const prepareVisibility = (view = false) => {
    const draft = visibilityVerdict.draft();
    if (draft.length === 0) return true;
    const targets = features().filter((feature) => draft.some((rule) => !visibilityRuleKnown(feature, rule)));
    if (targets.length === 0) return true;
    const release = track(view);
    return visibilityVerdict.record(draft, Promise.resolve()
      .then(() => evaluate({ features: payloadsReading(targets, draft, 'qualifier'), rules: draft, kind: 'visibility' }))
      .then((result) => {
        targets.forEach((feature, index) => {
          const matches = new Set(result.matches[index]);
          draft.forEach((rule, ruleIndex) => recordVisibilityMatch(feature, rule, declinesVisibilityMatch(feature, rule)
            ? { matches: null, declined: true }
            : { matches: matches.has(ruleIndex) }));
        });
        return true;
      }, (error) => ({ error }))
      .finally(release));
  };
  // Everything `resolveFeatureDrawn` reads: the visibility rule matches and,
  // for a feature of a type the request does not select, the color rule
  // matches. Never rejects; what stays unknown is resolved as unknown. Resolves
  // to `{ error }` when Generate would reject the visibility rule table. A
  // `strict` preparation is a run's: a failed color preparation rejects and a
  // stale one resolves to false (`runWhenPrepared`).
  /** @type {RulePreparation['prepareDrawn']} */
  const prepareDrawn = ({ strict = false, view = false } = {}) => {
    const drawing = state.activeDrawing();
    const colors = prepare(drawing.manualSpecificRules || [], { view });
    const visibility = prepareVisibility(view);
    if (colors === true && visibility === true) return true;
    return Promise.all([strict ? colors : Promise.resolve(colors).catch(() => false), visibility])
      .then(([current, outcome]) => strict && !current ? false : visibilityTableError(outcome) ? outcome : true);
  };
  // The rules a commit or a run admits, with their matches prepared: the rows
  // as `normalizeSpecificRule` writes them, each caption as written (gbdraw
  // never rewrites one; the Legend numbers the names it draws). `options` are
  // the caller's evaluation options (a run's progress observer). A run that
  // only reads the matches of rules it keeps as they are asks for `asGiven`.
  // A write that replaces the shown rows asks for them as `alsoMatch`, so the
  // one request also prepares the drawn features those rows decide (OV-4249).
  /** @type {RulePreparation['prepareCandidate']} */
  const prepareCandidate = async (rules = state.activeDrawing().manualSpecificRules, { asGiven = false, alsoMatch = [], ...options } = {}) => {
    const before = snapshot();
    const candidate = asGiven ? rules : rules.map(rule => normalizeSpecificRule(rule));
    return await prepare([...candidate, ...alsoMatch.filter(acceptedIn(validated))], options) && isCurrent(before)
      ? { rules: candidate, snapshot: before } : null;
  };
  /** @type {RulePreparation['synthesizeGroup']} */
  const synthesizeGroup = (edit, rules) => synthesizeGroupOver(features(), edit, rules, appliedFeatureColors(state), synthesize,
    synthesisQualifiers);
  return {
    prepare, retain, prepareDrawn, isPrepared, prepareCandidate, synthesizeGroup, snapshot,
    isCurrent, visibilityTableRejected: visibilityVerdict.rejected, pending
  };
};
