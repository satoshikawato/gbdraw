// @ts-check
import { normalizeSpecificRule } from '../services/specific-color-rules.js';
import { featureIdentityKey, featureIdentityKeyOf, parseFeatureIdentityKey } from '../services/feature-placement.js';
import { diagnosticError, normalizeUserFacingError } from '../utils/error-normalization.js';
import { toRaw } from '../utils/vue-raw.js';
import { writtenSpecificRuleCells } from '../services/file-imports.js';
import { appliedFeatureColors } from '../utils/color-utils.js';
import { featureVisibilityRows, numberedFeatureVisibilityRules } from '../services/feature-visibility.js';
import {
  recordRuleMatches, recordVisibilityMatches, requestRuleResults, ruleKey, storedRowIdentity, visibilityRuleKey
} from '../services/rule-matchers.js';
/** @import { FeatureLike } from '../services/feature-utils.js' */
/** @import { RequestRuleResults, RuleFeature, RuleRowsRequest } from '../services/rule-matchers.js' */
/** @import { CommittedCanonicalSession } from '../services/session-request.js' */
/** @import { SpecificColorRule } from '../services/specific-color-rules.js' */
/** @import { DrawingState, LinearSeq, WebState } from '../state.js' */
/** @import { RequestProgress } from '../services/diagram-generation.js' */
/** @import { FeatureVisibilityRuleDraft } from '../services/feature-visibility.js' */
/** @import { CatalogRuleRows, CatalogRulesPayload, ColorSynthesisPayload } from '../services/diagram-worker-protocol.js' */
/** @import { CatalogColorEdit, CatalogRuleLabel, CatalogRuleMatches, ColorRuleCondition, ColorRuleInput, FeatureSequenceInput, JoinedLegendRow, LabelRuleRow, SynthesizedColorRules, VisibilityRuleRow } from '../contracts/rule-synthesis.generated.js' */

/**
 * The values a feature of feature catalog 5 was drawn with (`null` once unknown).
 * @typedef {{ hash: string | null, location: string | null, recordLocation: string | null }} DrawnSelector
 */
/**
 * A feature the rule helpers read: its catalog row, with the drawn selector
 * when it has one (owned by `services/feature-catalog.js`).
 * @typedef {FeatureLike & { drawnSelector?: DrawnSelector | null }} RuleMatchedFeature
 */
/**
 * The identity key of the row Python names `feature` by: its stored-row identity for a Result without its request,
 * else its catalog identity ('' for none).
 * @param {object | null | undefined} feature
 */
const rowKeyOf = (feature) => {
  const stored = feature ? storedRowIdentity(feature) : null;
  return stored ? featureIdentityKey(stored.recordKey, stored.biologicalFeatureId)
    : featureIdentityKeyOf(feature ? toRaw(feature) : null);
};

/**
 * The row identity of each of `features` that has one, each once, in order, by its identity key: Python finds a row
 * of the committed request, or a stored row of a Result without its request, by it (E6), never by the row's position
 * or caption.
 * @param {Iterable<object | null | undefined>} features
 * @returns {Map<string, FeatureSequenceInput>}
 */
const rowIdentities = (features) => {
  /** @type {Map<string, FeatureSequenceInput>} */
  const identities = new Map();
  for (const feature of features) {
    const key = rowKeyOf(feature);
    const identity = key && !identities.has(key) ? parseFeatureIdentityKey(key) : null;
    if (identity) identities.set(key, identity);
  }
  return identities;
};

/**
 * The rows a rule evaluation is matched over (`RequestRuleResults.rows`), or none, whose rules Python still checks (an
 * invalid rule is refused as Generate refuses it) and whose matches stay unknown until the next Generate.
 * @param {RequestRuleResults} results
 * @returns {CatalogRuleRows | { canonicalRequest: null }}
 */
const rowsOf = (results) => results.rows ?? { canonicalRequest: null };

/**
 * Python's label rule winners for the labels a Label TSV import is applied over: the rule `rules` gives each label,
 * matched over the row (`results.rows`: of the committed request, or the stored rows of a Result without one) that
 * draws its feature, with the text the label shows (`evaluateCatalogRules`, kind `label`). A feature that shows two
 * labels is matched with the text of its first; a label without a row identity belongs to no row and takes no rule.
 * Null with neither a request nor stored rows.
 * @param {RulePreparationOptions['evaluate']} evaluate
 * @param {RequestRuleResults} results
 * @param {readonly LabelRuleRow[]} rules
 * @param {readonly { feature?: object | null, sourceText: string }[]} targets
 * @returns {Promise<number[] | null>} The index of the rule that wins each target, by target (-1 for none).
 */
const labelRuleWinners = async (evaluate, { rows }, rules, targets) => {
  if (!rows) return null;
  /** @type {Map<string, CatalogRuleLabel>} */
  const labels = new Map();
  const identities = rowIdentities(targets.map(({ feature }) => feature));
  targets.forEach(({ feature, sourceText }) => {
    const key = rowKeyOf(feature);
    const identity = identities.get(key);
    if (identity && !labels.has(key)) labels.set(key, { ...identity, text: sourceText });
  });
  const reply = await evaluate({ ...rows, kind: 'label', rules, labels: [...labels.values()] });
  /** @type {Map<string, number>} */
  const winner = new Map();
  reply.records.forEach(({ recordKey, winners }) => winners.forEach((ids, rule) => ids.forEach((id) => {
    const key = featureIdentityKey(recordKey, id);
    if (!winner.has(key)) winner.set(key, rule);
  })));
  return targets.map(({ feature }) => winner.get(rowKeyOf(feature)) ?? -1);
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
 * The options of one evaluation: the progress observer of a run.
 * @typedef {{ onProgress?: ((progress: RequestProgress) => void) | null }} RuleEvaluationOptions
 */
/**
 * The file line of each pattern a Specific colors file brings, by rule key
 * (`ruleKey`): a color row sent with its key's line carries it, and Python
 * names that line when it refuses the row (OV-4624); a row without one, such
 * as an editor row, is refused without a line.
 * @typedef {{ lines?: ReadonlyMap<string, number> }} RuleFileLines
 */
/**
 * The color rows of keyed conditions (`colorRuleConditions`), each with the file line `lines` holds for its key,
 * which Python names when it refuses the row (OV-4624).
 * @param {readonly (readonly [string, ColorRuleCondition])[]} conditions @param {RuleFileLines['lines']} lines
 * @returns {ColorRuleInput[]}
 */
const withFileLines = (conditions, lines) => conditions.map(([key, rule]) => {
  const line = lines?.get(key);
  return line === undefined ? rule : { ...rule, line };
});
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

// A visibility rule table as Python reads it: the rules a request carries, in
// table order, each with its table row, which Python names when it refuses one
// (the file line Generate's writer gives it, OV-4646).
/**
 * @param {readonly FeatureVisibilityRuleDraft[]} rules
 * @returns {VisibilityRuleRow[]}
 */
const visibilityDraft = (rules) => numberedFeatureVisibilityRules(rules).map(({ rule, line }) => ({
  recordId: rule.recordId, featureType: rule.featureType, qualifier: rule.qualifier,
  value: rule.value, action: rule.action, line
}));

/** @typedef {boolean | RuleTableRejection} VisibilityOutcome */
// The verdict of the newest evaluation of a visibility rule table: the table
// (its rows as JSON) and what the evaluation resolved to, or its promise
// while it runs. `record` keeps an evaluation of the table `prepareDrawn`
// sends; `rejected` says whether Python rejects the table the drawing holds
// now (`rules`), as that newest evaluation answers: a promise while it runs,
// false for a table no evaluation read. It evaluates nothing. `draft` is the
// table the drawing holds now, as Python reads it.
/** @param {{ visibilityRules: () => readonly FeatureVisibilityRuleDraft[] }} drawing */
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

// Each rule by its key, with the cells Generate's writer writes (`writtenSpecificRuleCells`), so Python judges the line
// Generate reads (OV-4720). The key is the rule's own, so the matches stay found by the rule as the editor holds it.
/**
 * @param {readonly Partial<SpecificColorRule>[]} rules
 * @returns {Map<string, ColorRuleCondition>}
 */
const colorRuleConditions = (rules) => new Map(rules.map((rule) => {
  const { feat, qual, val } = writtenSpecificRuleCells(rule);
  return [ruleKey(rule), { feat, qual, val }];
}));

/**
 * @typedef {object} RulePreparationOptions
 * @property {Pick<WebState, 'activeDrawing' | 'biologicalFeatures' | 'extractedFeatures' | 'mode' | 'results'
 *   | 'selectedResultIndex' | 'sessionOperationAvailability' | 'svgResultIdentity' | 'paletteDefinitions'
 *   | 'appliedPaletteName' | 'appliedPaletteColors'>} state The applied palette gives the type colors the Legend
 *   order Python answers reads (`synthesizeGroup`).
 * @property {(payload: CatalogRulesPayload, options?: RuleEvaluationOptions) => Promise<CatalogRuleMatches>} evaluate
 *   The diagram helper that matches color or visibility rules over every row of a committed request, by identity
 *   (`evaluateCatalogRules`, R7); also the label rules of a Label TSV import (`labelRuleWinners`).
 * @property {() => CommittedCanonicalSession | null} committedRequest The request the shown Result was made from;
 *   null for a Result without one, whose rules are matched over its stored rows (unknown until the next Generate when
 *   it has none).
 * @property {(payload: ColorSynthesisPayload) => Promise<SynthesizedColorRules>} synthesize
 *   The diagram helper that writes the rules of a color edit over the rows of a committed request, by identity
 *   (`synthesizeColorRules`, OV-244, Owner R-07).
 * @property {{ value: boolean }} [pending] Receives whether a preparation is running.
 * @property {{ value: boolean }} [blocking] Receives whether an edit's preparation is running: one
 *   that is not a `view` preparation (OV-377). Save and Load wait for it.
 * @property {() => readonly FeatureVisibilityRuleDraft[]} [visibilityRules] The Feature visibility table, every row in
 *   table order (a row a request leaves out too: the rows Python reads keep their table row).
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
 * The features a preparation reads the matches for, and the request they are rows of: the page's (`ruleTargets` of
 * its catalog and biological features, and the committed request) unless given, as a render gives those of the
 * catalog it admits, with its request, before its commit makes them the page's.
 * @typedef {{ targets?: RuleFeature[], request?: RuleRowsRequest | null }} RulePreparationTargets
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
const acceptedIn = (validated) => (/** @type {Partial<SpecificColorRule>} */ rule) => validated.has(ruleKey(rule));

/**
 * The rule preparation: every owner that reads rule matches runs through it
 * (R13), as the whole-object `rulePreparation` or as one function of it.
 * @typedef {object} RulePreparation
 * @property {(rules?: readonly Partial<SpecificColorRule>[], options?: RulePreparationTargets & { blocked?: () => boolean, view?: boolean } & RuleFileLines & RuleEvaluationOptions) => boolean | Promise<boolean>} prepare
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
 * @property {(rules?: readonly Partial<SpecificColorRule>[], options?: RulePreparationTargets & { asGiven?: boolean, alsoMatch?: readonly Partial<SpecificColorRule>[] } & RuleFileLines & RuleEvaluationOptions) => Promise<RuleCandidate | null>} prepareCandidate
 *   `options.asGiven` prepares the rules as they are, without writing them as `normalizeSpecificRule` does.
 *   `options.alsoMatch` are rows the same request also matches, not rows of the candidate: those whose keys Python
 *   has accepted (a row it never accepted is left out, so it cannot refuse the request).
 * @property {(rules: readonly LabelRuleRow[], targets: readonly { feature?: object | null, sourceText: string }[]) => Promise<number[] | null>} labelWinners
 *   The label rule that wins each label a Label TSV import is applied over, matched over the rows of the committed
 *   request or the stored rows of a Result without one (`labelRuleWinners`); null with neither.
 * @property {(group: GroupColorEdit, rules: readonly SpecificColorRule[]) => Promise<SynthesizedColorRules>} synthesizeGroup
 *   Python's rules for coloring `group.features` as one group over the rule table `rules` and the whole catalog.
 * @property {(text: string) => Promise<CatalogRuleMatches>} checkWhitelist
 *   Python's check of a Label whitelist's table text (the text `serializeLabelWhitelistRules` writes, or an imported
 *   file's), read with Generate's reader and compiled as Generate compiles it, over no rows (kind `whitelist`): it
 *   matches nothing, and a refusal names the file line, which is the table row of an editor row. The editor and the
 *   file import ask it (OV-4622, OV-4645).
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
 * @property {CatalogColorEdit['scope']} scope
 * @property {readonly (RuleMatchedFeature & { svg_id?: string | null })[]} features
 * @property {readonly string[][]} labels
 * @property {string} color
 * @property {string} caption
 * @property {CatalogColorEdit['joins']} joins
 * @property {Iterable<object>} drawn
 */

/**
 * An input, and for a list its members at every depth (a Depth matrix, a ring's genome files).
 * @param {unknown} input
 * @returns {unknown[]}
 */
const inputAndMembers = (input) => (Array.isArray(input) ? [input, ...input.flatMap(inputAndMembers)] : [input]);

/**
 * Python's rules for one group color edit over the rows `results.rows` (of the committed request, or the stored rows
 * of a Result without one), by identity: Python refuses a condition that matches a row the edit does not select, drawn
 * or not. The selected features go in the
 * order of the catalog features `targets` (found there by their rendered id, as Generate draws them), each identity
 * once with the labels of its first; the drawn ones in the order the Result draws them.
 * @param {readonly RuleFeature[]} targets
 * @param {GroupColorEdit} edit
 * @param {readonly SpecificColorRule[]} rules
 * @param {CatalogColorEdit['palette']} palette The type colors of the displayed Result.
 * @param {RequestRuleResults} results
 * @param {RulePreparationOptions['synthesize']} synthesize
 * @returns {Promise<SynthesizedColorRules>}
 */
const synthesizeGroupOver = async (targets, { scope, features: selected, labels, color, caption, joins, drawn }, rules,
  palette, { rows }, synthesize) => {
  // Neither a request nor stored rows: no rows to write the rules over (their matches stay unknown, `prepare`).
  if (!rows) throw diagnosticError('HELPER_PROTOCOL', {}, { operation: 'evaluateRules', stage: 'rule-validation' });
  /** @type {Map<string, string[]>} */
  const labelsById = new Map();
  selected.forEach((feature, index) => { if (feature.svg_id) labelsById.set(feature.svg_id, [...labels[index]]); });
  const picked = targets.filter((feature) => {
    const id = /** @type {{ svg_id?: unknown }} */ (feature).svg_id;
    return typeof id === 'string' && labelsById.has(id);
  });
  const identities = rowIdentities(picked);
  /** @type {Map<string, string[]>} */
  const labelsByKey = new Map();
  picked.forEach((feature) => {
    const key = rowKeyOf(feature);
    if (identities.has(key) && !labelsByKey.has(key)) {
      labelsByKey.set(key, labelsById.get(/** @type {{ svg_id: string }} */ (feature).svg_id) || []);
    }
  });
  return synthesize({
    ...rows,
    edit: {
      scope,
      selected: [...identities.values()],
      labels: [...identities.keys()].map((key) => labelsByKey.get(key) || []),
      // The cells Generate's writer writes (OV-4721); Python answers the rules by index, so the editor keeps its own.
      rules: rules.map(writtenSpecificRuleCells),
      color,
      caption,
      joins,
      drawn: [...rowIdentities(drawn).values()],
      palette
    }
  });
};

/**
 * @param {RulePreparationOptions} options
 * @returns {RulePreparation}
 */
export const createRulePreparation = ({
  state, evaluate, committedRequest, synthesize, pending = { value: false }, blocking = { value: false },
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
  // A key is known once Python matched it over the rows (and so accepted its syntax), or declined it.
  /** @param {RequestRuleResults} results @param {string} key */
  const known = (results, key) => results.evaluated.has(key) && (validated.has(key) || results.declined.has(key));
  // The results of the page's rows: those of the committed request, of the one a render admitted them with before its
  // commit installs it, or of their stored rows for a Result without its request.
  const rowsResults = () => requestRuleResults(committedRequest(), features());
  /** @type {RulePreparation['isPrepared']} */
  const isPrepared = (rules = state.activeDrawing().manualSpecificRules) => {
    const results = requestRuleResults(committedRequest(), features());
    return rules.every((rule) => known(results, ruleKey(rule)));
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
    blocked = () => Boolean(state.sessionOperationAvailability()), view = false, targets = features(),
    request = committedRequest(), lines, ...options
  } = {}) => {
    const draft = colorRuleConditions([...rules, ...retained]);
    // The rows are matched over the request they are rows of (`requestRuleResults`).
    const results = requestRuleResults(request, targets);
    // Only the rules without a known result for the rows go to Python.
    const sent = [...draft].filter(([key]) => !known(results, key));
    const keys = sent.map(([key]) => key);
    if (keys.length === 0) return true;
    const before = snapshot();
    const release = track(view);
    return evaluate({ ...rowsOf(results), kind: 'color', rules: withFileLines(sent, lines) }, options)
      .then((reply) => {
        if (!isCurrent(before) || blocked()) return false;
        keys.forEach((key) => validated.add(key));
        recordRuleMatches(results, keys, results.rows ? reply : null);
        return true;
      }).finally(release);
  };
  // The verdict of the newest evaluation of the visibility rule table (`visibilityTableRejected`).
  const visibilityVerdict = createVisibilityVerdict({ visibilityRules });
  // The visibility rule matches of every row. The rules go to Python in table
  // order, so a table Generate rejects (an invalid regex) fails with
  // Generate's error and row: its matches stay unknown, and the preparation
  // resolves to `{ error }`.
  /** @returns {boolean | Promise<boolean | RuleTableRejection>} */
  const prepareVisibility = (view = false) => {
    const draft = visibilityVerdict.draft();
    const results = requestRuleResults(committedRequest(), features());
    if (draft.every((rule) => results.visibility.has(visibilityRuleKey(rule)))) return true;
    const release = track(view);
    return visibilityVerdict.record(draft, Promise.resolve()
      .then(() => evaluate({ ...rowsOf(results), rules: draft, kind: 'visibility' }))
      .then((reply) => {
        recordVisibilityMatches(results, draft, results.rows ? reply : null);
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
  const synthesizeGroup = (edit, rules) => synthesizeGroupOver(features(), edit, rules, appliedFeatureColors(state),
    rowsResults(), synthesize);
  return {
    prepare, retain, prepareDrawn, isPrepared, prepareCandidate, synthesizeGroup, snapshot,
    labelWinners: (rules, targets) => labelRuleWinners(evaluate, rowsResults(), rules, targets),
    checkWhitelist: (text) => evaluate({ canonicalRequest: null, kind: 'whitelist', rules: text }),
    isCurrent, visibilityTableRejected: visibilityVerdict.rejected, pending
  };
};
