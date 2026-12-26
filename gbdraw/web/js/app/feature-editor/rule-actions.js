// @ts-check
/** @import { DrawingState, WebState } from '../../state.js' */
/** @import { LegendRow } from '../../services/drawing/paint.js' */
/** @import { PythonLegendKey } from '../../services/legend-svg.js' */
/** @import { FeatureTypeColors, RuleLegendIntent, RuleRowColor, SpecificColorRule, SpecificRuleBuild } from '../../services/specific-color-rules.js' */
/** @import { AskChoice, ChoiceRequest, NoticeRequest, ShowNotice } from '../app-messages.js' */
/** @import { UnseenRule } from '../../services/rule-matchers.js' */
/** @import { FeatureDrawnContext } from '../../services/feature-visibility.js' */
/** @import { RuleFileLines } from '../rule-matching.js' */
/** @import { Wording } from '../../utils/i18n.js' */
import { createSpecificRulePatternDrafts } from './pattern-drafts.js';
import { untilIdle } from './label-actions.js';
import { joinSentences, msg, t, tm, tn } from '../../utils/i18n.js';
import { normalizeUserFacingError } from '../../utils/error-normalization.js';
import { joinedLegendRow, runWhenPrepared, synthesizedRuleTable } from '../rule-matching.js';
import { settleCommittedField } from '../committed-value.js';
import { editLegendRow } from '../candidate-render.js';
import { isHashSpecificRule, ruleMatcher, ruleMatchesFeature, unseenRule } from '../../services/rule-matchers.js';
import { appliedFeatureColorOf, appliedFeatureColors, isTypeColorValue, resolveColorToHex, ruleFill } from '../../utils/color-utils.js';
import { legendColorIdentity } from '../../services/legend-row-names.js';
import { isCardRow, serializeLabelWhitelistRules, serializeSpecificRules, withoutImportedRows } from '../../services/file-imports.js';
import { getFeatureColorRuleHash, unnamedFeatureCaption } from '../../services/feature-utils.js';
import {
  drawnFeatureRowKeys, drawnRuleMatches, legendColorCopies, legendRowRules,
  retiredRuleRows, prepareSpecificColorImport, reviseLegendRowRules, revisesWholeRuleRows, ruleCommitLegendRows, ruleFillsOf, ruleRowColors,
  ruleRowFills, ruleRowId, ruleSelectorRowId, rulesDrawAlike, specificRuleHasQualifier, writtenLegendCaption
} from '../../services/specific-color-rules.js';
import { downloadTextFile } from '../../services/text-download.js';
import {
  featureOverrideKey,
  getFeatureOverride,
  migrateLegacyFeatureOverrides
} from '../../services/feature-override-identity.js';
import {
  defaultFeatureRendering,
  normalizeFeatureRendering
} from '../../utils/feature-rendering.js';
import { featureOverrideValue } from '../../services/feature-placement.js';
import { replaceColorRules } from '../../services/drawing/color-rules.js';
import {
  addWhitelistRules, removePriorityRule as removeDrawingPriorityRule, removeWhitelistRule as removeDrawingWhitelistRule,
  setBlacklistText as setDrawingBlacklistText, setLabelFilterMode as setDrawingLabelFilterMode, setPriorityRules, setWhitelistRuleField as setDrawingWhitelistRuleField
} from '../../services/drawing/label-tables.js';
/** @import { StoredWhitelistRule } from '../../services/config-field-readers.js' */
import { hasOwnEntry, ownEntry } from '../../utils/own-entry.js';
import {
  displayedDrawnFeatures, displayedLegendRowContext, displayedRuleFills, featureDrawnContext, legendRowsShowable, legendRuleOrder,
  resultLegendRowKeys, ruleWriteDrawsFeature
} from '../../services/feature-visibility.js';
import { legendRowTakesPlace, rekeyLegendRecords, shownLegendKeys, shownPythonLegendRow } from '../../services/legend-svg.js';
import {
  legendEntryKey,
  replaceAddedLegendCaptions,
  replaceFeatureFills,
  replaceLegendRowEdits,
  retireRuleRowRecords,
  setFeatureFill,
  setLegendColor
} from '../../services/drawing/paint.js';
/** @import { LegendRowEdits } from '../../services/drawing/paint.js' */
/** @import { PatternDraft } from './pattern-drafts.js' */
/** @import { SpecificRulePreset } from '../../state.js' */
/** @import { ColorFeature, LegendPlacement } from './color-actions.js' */

// R13: `projectPaletteAndRules` is the composition root's projection of the
// palette and the specific-color rules (R3); this owner calls it after a rule
// commit, whose candidate rules it has prepared. The composition root
// registers the label owner's `requestAutomaticRerender` in `ports` once that
// owner exists; this owner only calls it.
/**
 * The label owner's reaction the composition root registers once that owner exists.
 * @typedef {object} RuleActionsPorts
 * @property {() => boolean} requestAutomaticRerender
 *   Asks for the automatic rerender of an edit Python must draw again (OV-43).
 */

/**
 * The Results owner's default color edit (app/results.js): it sets the
 * drawing's colors and, in the shown drawing, syncs the palette draft.
 * @typedef {(drawing: DrawingState, colors: Record<string, string>) => void} EditDefaultColorsPort
 */

/**
 * The root's way to bring a setting of the settings pane into view and focus
 * it: the pattern field a failed rule write offers for editing.
 * @typedef {(setting: HTMLElement) => unknown} RevealSetting
 */

/**
 * The Legend rows a rule commit draws, prepared and not yet applied.
 * @typedef {object} PreparedFileLegend
 * @property {ReturnType<typeof import('../../services/specific-color-rules.js').diffLegendIntents>} diff
 * @property {boolean} reorders Whether Python's answer moves a listed row the commit keeps (the default order).
 * @property {() => boolean} isCurrent
 * @property {() => import('../candidate-render.js').RuleLegendRows | null} apply Writes the rows into the
 *   intent; returns the rows the displayed Result shows at once.
 */

/**
 * The Legend owner's move of a drawing's Legend records to the re-keyed keys
 * (`moveLegendRecords` in app/legend/entry-actions.js); with `takenBack`, the
 * `removed` rule rows leave the drawing's Legend list, and their records retire
 * as a rule commit retires them (`retireRuleRowRecords`).
 * @typedef {(drawing: DrawingState, entries: readonly LegendRow[], moves: ReadonlyMap<PythonLegendKey, PythonLegendKey>,
 *   takenBack?: { removed: ReadonlySet<PythonLegendKey> } | null) => unknown} MoveLegendRecordsPort
 */

/**
 * The Legend owner's preparation of the rows a rule commit draws (`prepareFileLegendEntries` in
 * app/legend/entry-actions.js): `intents` are the rows the candidate rules draw, and `ownedKeys` the keys of
 * the listed rows the current rules own, which the commit may change or remove.
 * @typedef {(intents: RuleLegendIntent[], options?: { drawing?: DrawingState, ownedKeys?: ReadonlySet<PythonLegendKey>,
 *   isCurrent?: () => boolean, placement?: import('../legend/entry-actions.js').LegendRowPlacement | null,
 *   rekeyed?: ReadonlyMap<PythonLegendKey, PythonLegendKey>, legendOrder?: readonly PythonLegendKey[] | null,
 *   defaultRowOf?: import('../legend/entry-actions.js').DefaultRowOf, rowTypeOf?: import('../legend/entry-actions.js').RowTypeOf
 * }) => Promise<PreparedFileLegend | false>} PrepareFileLegendEntriesPort
 */

/**
 * History's step a rule commit runs in (services/history.js): `runUndoable`, or `runUndoableCheckpoint`
 * when the commit adds, removes, or reorders a Legend row.
 * @typedef {(label: string, fn: () => unknown,
 *   options?: Pick<import('../../services/history.js').HistoryStepBase, 'joinsOpenStep' | 'drawn'>) => unknown} RuleWriteStep
 */

/**
 * @typedef {object} FeatureRuleActionsOptions
 * @property {Pick<WebState, 'activeDrawing' | 'appliedPaletteColors' | 'appliedPaletteName' | 'biologicalFeatures'
 *   | 'displayedResultMetadata' | 'editableLabels' | 'errorLog' | 'extractedFeatures' | 'labelReflowProcessing' | 'newColorFeat' | 'newColorVal'
 *   | 'newFeatureToAdd' | 'newPriorityRule' | 'newSpecRule' | 'originalLegendOrder' | 'paletteDefinitions' | 'results'
 *   | 'selectedResultIndex' | 'selectedSpecificPreset' | 'sessionOperationAvailability' | 'specificRulePresetLoading'
 *   | 'specificRulePresets' | 'svgContainer'>} state
 *   The members of the app state (state.js) this owner and the helpers it passes `state` to read.
 * @property {PrepareFileLegendEntriesPort} prepareFileLegendEntries
 *   The Legend owner's preparation of the rows the rules draw.
 * @property {MoveLegendRecordsPort} moveLegendRecords
 *   The Legend owner's move of a drawing's Legend records; this owner calls it only for Delete settings' take-back.
 * @property {import('../rule-matching.js').RulePreparation['isCurrent']} isRuleInputCurrent
 *   Whether a snapshot of the rule inputs is still the current inputs.
 * @property {import('../rule-matching.js').RulePreparation['snapshot']} snapshotRuleInputs
 *   The inputs the rule matches depend on.
 * @property {import('../rule-matching.js').RulePreparation['isPrepared']} isRulePrepared
 *   Whether the matches of the rules are prepared.
 * @property {import('../rule-matching.js').RulePreparation['prepareCandidate']} prepareRuleCandidate
 *   The rule preparation's preparation of the candidate rules a commit admits.
 * @property {import('../rule-matching.js').RulePreparation['synthesizeGroup']} synthesizeGroupRules
 *   Python's rules for coloring a group edit's features as one group.
 * @property {import('../rule-matching.js').RulePreparation['checkWhitelist']} checkWhitelist
 *   Python's check of the Label whitelist (R7): an edit of the table asks it to read the table.
 * @property {RuleWriteStep} runUndoable History's undoable step.
 * @property {RuleWriteStep} runUndoableCheckpoint
 *   History's undoable step that stores a checkpoint of the Result.
 * @property {(options?: { prepareRules?: boolean, legendRows?: import('../candidate-render.js').RuleLegendRows | null }) => boolean | Promise<boolean>} projectPaletteAndRules
 *   The root's projection of the palette and the rules (R3).
 * @property {RuleActionsPorts} ports
 * @property {EditDefaultColorsPort} editDefaultColors
 * @property {() => ({ diagramOptions?: NonNullable<Parameters<typeof featureDrawnContext>[1]>['diagramOptions'] } | null)} [getCommittedRequest]
 *   The committed canonical request (Python owns the option fields, R7).
 * @property {(value?: any) => { value: any }} ref Vue `ref`
 * @property {<T>(getter: () => T) => { value: T }} computed Vue `computed`
 * @property {(source: { readonly value: boolean }, callback: (value: boolean) => void) => () => void} watch
 *   Vue `watch`; a rule commit waits on it for an automatic rerender in flight.
 * @property {() => boolean} [isPatternEditAvailable] False while a Session import is pending.
 * @property {AskChoice} [askChoice] The root's choice dialog: a pattern that may match slowly asks first.
 * @property {ShowNotice} [showNotice] The root's notice banner.
 * @property {RevealSetting} [revealSetting] Without a settings pane, the field takes the focus where it is.
 */

/** @type {NoticeRequest} */
const NO_COLOR_RULES_NOTICE = Object.freeze({ text: () => t('There are no color rules to export.') });
/** @type {NoticeRequest} */
const PRESET_UNAVAILABLE_NOTICE = Object.freeze({ text: () => t('That rule preset is not available.'), tone: 'warning' });
// A rule write's build (`runSpecificRuleWrite`) whose reads of the drawn features or the Legend rows, which
// depend on the rule matches of its table, found those matches not prepared: it stops at that read, and the
// write prepares the table and builds again.
const UNKNOWN_RULE_MATCHES = Symbol('unknown rule matches');
/** @type {ReadonlyMap<PythonLegendKey, PythonLegendKey>} A take-back moves no row: a rule row's key is its selector. */
const NO_ROW_MOVES = Object.freeze(new Map());
/**
 * @param {() => boolean} prepared Whether the rule matches of the table `build` reads are prepared.
 * @param {(drawnFeatures: Parameters<SpecificRuleBuild>[2], legendRows: Parameters<SpecificRuleBuild>[3]) => ReturnType<SpecificRuleBuild>} build
 * @param {Parameters<SpecificRuleBuild>[2]} drawnFeatures
 * @param {Parameters<SpecificRuleBuild>[3]} legendRows
 * @returns {Promise<Awaited<ReturnType<SpecificRuleBuild>> | typeof UNKNOWN_RULE_MATCHES>}
 */
const buildOnPreparedMatches = async (prepared, build, drawnFeatures, legendRows) => {
  /** @type {boolean | undefined} */
  let known;
  /** @type {<T>(read: () => T) => () => T} */
  const reading = (read) => () => {
    if (!(known ??= prepared())) throw UNKNOWN_RULE_MATCHES;
    return read();
  };
  try {
    return await build(reading(drawnFeatures), reading(legendRows));
  } catch (error) {
    if (error === UNKNOWN_RULE_MATCHES) return error;
    throw error;
  }
};

/**
 * A rule table write that asks when its rule colors no drawn feature (OV-4245).
 * @typedef {'add' | 'edit' | 'move'} UnseenRuleWrite
 */
/** @type {Readonly<Record<UnseenRuleWrite, string>>} The choice that writes anyway, per write. */
const UNSEEN_RULE_ANYWAY = Object.freeze({
  add: msg('Add the rule anyway'), edit: msg('Apply the edit anyway'), move: msg('Move the rule anyway')
});
/** @param {Partial<SpecificColorRule>} rule A rule's name: its Legend name as the Result writes it, else its pattern. */
const ruleName = (rule) => writtenLegendCaption(rule.cap) || String(rule.val || '');
/**
 * A rule of the next table that colors no drawn feature, why, the table as the commit prepares it, and the type
 * colors the rules table's swatches fill a Palette color rule in (the drawing's colors).
 * @typedef {{ unseen: UnseenRule<Partial<SpecificColorRule>>, rule: Partial<SpecificColorRule>, rules: readonly Partial<SpecificColorRule>[], palette: FeatureTypeColors }} UnseenRow
 */
/** The fields of a rule row in the rules table's order, by which a rule is told from another of its name. */
const RULE_ROW_FIELDS = /** @type {const} */ (['feat', 'qual', 'val', 'color']);
/**
 * What tells a rule from the other rows of its name: the values of the fields in which it differs from them, or,
 * when one of them differs in none, its row number in the rules table.
 * @typedef {{ values: string } | { row: number }} RuleDetail
 */
// A rule's name as a question, a notice line or a reason line reads it (OV-4609): its name and, when another row of
// the table `rules` has that name, what tells it from those rows (`detail`; null when no other row has it). `leftOut`
// are rows it need not be told from: the rows the same notice line counts with it. A field reads
// as the rules table shows it: the color as the row's swatch fills (`ruleFill`, in the type colors `palette`), compared
// as the Legend compares swatches (`legendColorIdentity`). The rows are found by identity; the number is only shown.
/**
 * @param {Partial<SpecificColorRule>} rule
 * @param {Pick<UnseenRow, 'rules' | 'palette'>} table
 * @param {ReadonlySet<Partial<SpecificColorRule>>} [leftOut]
 * @returns {{ name: string, detail: RuleDetail | null }}
 */
const ruleNaming = (rule, { rules, palette }, leftOut = new Set()) => {
  const name = ruleName(rule);
  /** @param {Partial<SpecificColorRule>} row @param {typeof RULE_ROW_FIELDS[number]} field */
  const shown = (row, field) => (field === 'color' ? ruleFill(row.color, String(row.feat ?? ''), palette) : String(row[field] ?? ''));
  /** @param {Partial<SpecificColorRule>} row @param {typeof RULE_ROW_FIELDS[number]} field */
  const compared = (row, field) => (field === 'color' ? legendColorIdentity(shown(row, field)) : shown(row, field));
  const differing = rules.filter((row) => row !== rule && !leftOut.has(row) && ruleName(row) === name)
    .map((row) => RULE_ROW_FIELDS.filter((field) => compared(rule, field) !== compared(row, field)));
  if (!differing.length) return { name, detail: null };
  if (differing.some((fields) => !fields.length)) return { name, detail: { row: rules.indexOf(rule) + 1 } };
  const values = RULE_ROW_FIELDS.filter((field) => differing.some((fields) => fields.includes(field)))
    .map((field) => shown(rule, field)).join(', ');
  return { name, detail: { values } };
};
// Color Rule Not Shown (OV-4245, Owner D-429 2026-12-14): why the rule colors no drawn feature, one line per reason.
// The one rule that colors its features first is named apart from the rows of its name (`ruleNaming`).
/**
 * @param {UnseenRow} found
 * @returns {Wording[]}
 */
const unseenRuleReasons = (found) => {
  const { ownColored, otherRules, noMatch } = found.unseen;
  const colored = otherRules.reduce((sum, { count }) => sum + count, 0);
  /** @type {Wording} */
  const otherLine = () => {
    if (otherRules.length !== 1) return t('{count} features are colored first by other rules.', { count: colored });
    const { name: other, detail } = ruleNaming(otherRules[0].rule, found);
    if (!detail) {
      return tn(colored, '{count} feature is colored first by the rule "{other}".', '{count} features are colored first by the rule "{other}".',
        { other });
    }
    return 'row' in detail
      ? tn(colored, '{count} feature is colored first by the rule "{other}" (row {n}).',
        '{count} features are colored first by the rule "{other}" (row {n}).', { other, n: detail.row })
      : tn(colored, '{count} feature is colored first by the rule "{other}" ({detail}).',
        '{count} features are colored first by the rule "{other}" ({detail}).', { other, detail: detail.values });
  };
  return [
    ...(ownColored ? [() => tn(ownColored, '{count} feature has its own color, which wins over every color rule.',
      '{count} features have their own colors, which win over every color rule.')] : []),
    ...(colored ? [otherLine] : []),
    ...(noMatch ? [() => t('No drawn feature matches it.')] : [])
  ];
};
// The question of a write whose rule colors no drawn feature: its reasons, and the choices. Reset is offered for
// the features whose own color wins over the rule.
/**
 * @param {UnseenRow} found
 * @param {UnseenRuleWrite} write
 * @returns {ChoiceRequest}
 */
const unseenRuleQuestion = (found, write) => {
  const { ownColored } = found.unseen;
  const { name, detail } = ruleNaming(found.rule, found);
  return {
    title: t('Color Rule Not Shown'),
    description: !detail ? t('The rule "{name}" colors no drawn feature:', { name })
      : 'row' in detail ? t('The rule "{name}" (row {n}) colors no drawn feature:', { name, n: detail.row })
        : t('The rule "{name}" ({detail}) colors no drawn feature:', { name, detail: detail.values }),
    items: unseenRuleReasons(found).map((reason) => reason()),
    actions: [
      ...(ownColored ? [{ id: 'reset', tone: /** @type {const} */ ('primary'),
        label: tn(ownColored, 'Reset its own color ({count})', 'Reset their own colors ({count})'),
        detail: tn(ownColored, 'It is then drawn as this rule draws it.', 'They are then drawn as this rule draws them.') }] : []),
      { id: 'anyway', label: tm(UNSEEN_RULE_ANYWAY[write]), detail: t('Nothing changes now.') }
    ]
  };
};
// The notice after a rules TSV import or a preset (Owner D-429 Q1 = C): each rule it brought that colors no drawn
// feature, with its reasons. Rules whose lines would read the same, one name and the same reasons, are one line with
// their count (OV-4421: COG writes a db_xref, a Dbxref and a note row per category), as the Legend draws one row per
// name; the heading counts every rule. A line's rules are told from every row of their name that is not on the line
// (`ruleNaming`, OV-4609); rows of one name and reasons that those rows tell apart differently are told from each
// other too, each then on a line of its own.
/**
 * @param {readonly UnseenRow[]} found
 * @returns {NoticeRequest}
 */
const unseenRulesNotice = (found) => {
  /** @type {Map<string, { name: string, reasons: Wording, rows: UnseenRow[] }>} The rows by name and reasons, in order. */
  const groups = new Map();
  for (const row of found) {
    const name = ruleName(row.rule);
    /** @type {Wording} */
    const reasons = () => joinSentences(...unseenRuleReasons(row).map((reason) => reason()));
    const key = JSON.stringify([name, reasons()]);
    const group = groups.get(key);
    if (group) group.rows.push(row);
    else groups.set(key, { name, reasons, rows: [row] });
  }
  const lines = [...groups.values()].flatMap(({ name, reasons, rows }) => {
    /** @param {ReadonlySet<Partial<SpecificColorRule>>} [leftOut] */
    const details = (leftOut) => rows.map((row) => ruleNaming(row.rule, row, leftOut).detail);
    const shared = details(new Set(rows.map(({ rule }) => rule)));
    if (new Set(shared.map((detail) => JSON.stringify(detail))).size === 1) return [{ name, reasons, detail: shared[0], count: rows.length }];
    return details().map((detail) => ({ name, reasons, detail, count: 1 }));
  });
  return {
    text: () => tn(found.length, '{count} new color rule colors no drawn feature:', '{count} new color rules color no drawn feature:'),
    items: lines.map(({ name, detail, reasons, count }) => () => {
      if (!detail) return tn(count, 'The rule "{name}": {reasons}', 'Each of the {count} rules "{name}": {reasons}', { name, reasons: reasons() });
      // A row number names one row, so its line is never one of several rows.
      return 'row' in detail ? t('The rule "{name}" (row {n}): {reasons}', { name, n: detail.row, reasons: reasons() })
        : tn(count, 'The rule "{name}" ({detail}): {reasons}', 'Each of the {count} rules "{name}" ({detail}): {reasons}',
          { name, detail: detail.values, reasons: reasons() });
    }),
    tone: 'warning'
  };
};
/**
 * What a write that asks or tells when its rule is not shown reads (`unseenRowReader`).
 * @typedef {object} UnseenRulePorts
 * @property {AskChoice} askChoice The root's choice dialog.
 * @property {(rules: readonly Partial<SpecificColorRule>[], options: { alsoMatch: readonly Partial<SpecificColorRule>[] } & RuleFileLines) => Promise<import('../rule-matching.js').RuleCandidate | null>} prepareRules
 *   The rule table as the commit prepares it: its rows as `normalizeSpecificRule` writes them, with their matches;
 *   `options.alsoMatch` (the shown rows) are matched in the same request but are not rows of the candidate;
 *   `options.lines`, the file lines of the rows a file brings.
 * @property {() => number} shownResults How many Results the drawing shows.
 * @property {() => Iterable<import('../../services/feature-visibility.js').VisibilityFeature>} catalogFeatures
 *   The catalog features, drawn or not (the biological features), which a rule may make drawn.
 * @property {(drawing: DrawingState, rules: readonly Partial<SpecificColorRule>[]) => FeatureDrawnContext & { palette: FeatureTypeColors }} drawnContext
 *   What decides whether the drawing's features are drawn under `rules`: its edits, and the feature types of the
 *   committed request, which the shown Result and its rerender are drawn with (`legendSourceContext`); and the applied
 *   type colors they are drawn in, in which two rules draw a feature alike or not.
 */
// The drawn features, or null while the rule matches of the table they depend on are not prepared (a Session just
// loaded, a row the write replaces that Python never accepted): reading them would prepare the table the write replaces, a second
// request that a pattern Python rejects refuses, so the table could not be repaired. Unknown matches ask nothing
// (design section 2).
/** @param {Parameters<SpecificRuleBuild>[2]} drawnFeatures */
const drawnIfKnown = (drawnFeatures) => {
  try {
    return drawnFeatures();
  } catch (error) {
    if (error === UNKNOWN_RULE_MATCHES) return null;
    throw error;
  }
};
// The one reader of both the question and the notice: the next table prepared (the request its commit sends anyway,
// so the commit finds it prepared), then the drawn features, which that request has prepared: it matches the shown rows
// with the next table's, those the next table keeps (an Add, a Move, an import; OV-4248) and those Python has accepted
// that it replaces (a preset after a rerender; OV-4249), then for the row at `at` of it (and the row it revises in the current table,
// null for a new one) whether it colors no drawn feature, as Generate draws the next table (`unseenRule`), and draws
// no feature that is not drawn now (`ruleWriteDrawsFeature`, with the feature types the shown Result was drawn with,
// `drawnContext`). Null when that cannot be known: not one Result shown
// (with none nothing is drawn, and a batch's other Results are not read), the drawn features unknown, or a failed
// preparation.
/**
 * The reader `unseenRowReader` makes.
 * @typedef {(drawing: DrawingState, current: readonly SpecificColorRule[], next: readonly Partial<SpecificColorRule>[],
 *   drawnFeatures: Parameters<SpecificRuleBuild>[2], lines?: RuleFileLines['lines']) => Promise<((at: number, before: SpecificColorRule | null) => UnseenRow | null) | null>} UnseenRowRead
 */
/** @param {UnseenRulePorts} ports @returns {UnseenRowRead} */
const unseenRowReader = ({ prepareRules, shownResults, catalogFeatures, drawnContext }) => async (drawing, current, next, drawnFeatures, lines) => {
  if (shownResults() !== 1) return null;
  const candidate = await prepareRules(next, { alsoMatch: current, lines });
  const drawn = candidate && drawnIfKnown(drawnFeatures);
  if (!candidate || !drawn) return null;
  const { rules } = candidate;
  const contexts = { now: drawnContext(drawing, current), next: drawnContext(drawing, rules) };
  return (at, before) => {
    const rule = rules[at];
    // Two palettes: whether another rule draws the features alike is read in the applied type colors, which the
    // figure is drawn in (`contexts.next.palette`); a row's color in the question and the notice reads as its swatch in
    // the rules table fills, in the drawing's colors (`drawing.currentColors`).
    const unseen = unseenRule({ rules, rule }, before ? { rules: current, rule: before } : null, drawn, rulesDrawAlike(contexts.next.palette));
    return unseen && ruleWriteDrawsFeature({ ...contexts, rule }, catalogFeatures()) === false ? { unseen, rule, rules, palette: drawing.currentColors.value } : null;
  };
};
// OV-4245 (Owner D-429, 2026-12-14): a rule write's `build`, asking first when the rule it names (`row`: added or
// moved, in the next table; edited, the row of the current table it revises) colors no drawn feature
// (`unseenRowReader`). Reset writes the table without the own color rows of the features the rule would color;
// Cancel writes nothing (and calls `onCancel`). The answer is kept, so a build again (a stale write, Retry) does not
// ask again.
/** @param {UnseenRowRead} readUnseen @param {AskChoice} askChoice */
const askingWhenUnseen = (readUnseen, askChoice) => (
  /**
   * @type {(drawing: DrawingState, build: SpecificRuleBuild, row: SpecificColorRule, write: UnseenRuleWrite,
   *   onCancel?: () => void) => SpecificRuleBuild}
   */
  (drawing, build, row, write, onCancel = () => {}) => {
    /** @type {string | null} */
    let answer = null;
    return async (current, revise, drawnFeatures, legendRows) => {
      const next = await build(current, revise, drawnFeatures, legendRows);
      if (!Array.isArray(next) || answer === 'anyway') return next;
      const read = await readUnseen(drawing, current, next, drawnFeatures);
      const found = read && read(next.includes(row) ? next.indexOf(row) : current.indexOf(row), current.includes(row) ? row : null);
      if (!found) return next;
      answer ??= await askChoice(unseenRuleQuestion(found, write));
      const reset = new Set(answer === 'reset' ? found.unseen.ownColorRows.map((own) => found.rules.indexOf(own)) : []);
      if (answer !== 'cancel') return next.filter((_, index) => !reset.has(index));
      onCancel();
      return null;
    };
  });
// Owner D-429 Q1 = C (OV-4245): a rules TSV import or a preset writes without asking; once `write` has applied
// `build`, one warning notice lists the rows it brought that color no drawn feature, as the last build found them:
// the rows a file of `card` marks (`fromFile`), or every row when `card` is null (a preset replaces the table). The drawn features are read once for all of them.
/** @param {UnseenRowRead} readUnseen @param {ShowNotice} showNotice */
const noticingUnseen = (readUnseen, showNotice) => (
  /**
   * @template T
   * @param {DrawingState} drawing
   * @param {SpecificRuleBuild} build
   * @param {'t_color' | null} card
   * @param {(build: SpecificRuleBuild) => Promise<T>} write
   * @param {RuleFileLines['lines']} [lines] The file lines of the rows the file brings.
   * @returns {Promise<T>} What `write` returns.
   */
  async (drawing, build, card, write, lines) => {
    /** @type {NoticeRequest | null} */
    let notice = null;
    const applied = await write(async (current, revise, drawnFeatures, legendRows) => {
      notice = null;
      const next = await build(current, revise, drawnFeatures, legendRows);
      if (!Array.isArray(next)) return next;
      const read = await readUnseen(drawing, current, next, () => [...drawnFeatures()], lines);
      const found = read ? next.flatMap((row, at) => (!card || isCardRow(row, card) ? [read(at, null)] : [])).filter((row) => row !== null) : [];
      notice = found.length ? unseenRulesNotice(found) : null;
      return next;
    });
    if (applied === true && notice) showNotice(notice);
    return applied;
  });
// The question and the notice, over one reader.
/** @param {UnseenRulePorts & { showNotice: ShowNotice }} ports */
const unseenRuleWrites = (ports) => {
  const readUnseen = unseenRowReader(ports);
  return { ask: askingWhenUnseen(readUnseen, ports.askChoice), notice: noticingUnseen(readUnseen, ports.showNotice) };
};

// A <select> shows the option chosen until its model changes. A write that ends unwritten (Cancel on Color Rule Not
// Shown, a failure) leaves the model, so the select shows the stored value again.
/**
 * @template T
 * @param {HTMLInputElement | HTMLSelectElement} select
 * @param {Promise<T>} commit Resolves to true when the write is applied.
 * @param {unknown} stored The value the row keeps.
 * @returns {Promise<T>}
 */
const settleSelect = async (select, commit, stored) => {
  const applied = await commit;
  if (applied !== true && select.isConnected) select.value = String(stored ?? '');
  return applied;
};

// A row whose key is its caption: the key as the Result writes it (`writtenLegendCaption`, OV-4616).
const captionKey = writtenLegendCaption;
// A label's text as the label tables key it (`labelTextBulkOverrides` by the source text): a caption made of it is
// read with `writtenLegendCaption`.
/** @param {unknown} value */
const labelText = (value) => String(value || '').trim();

// The next rule table's rows (`featureLegendRows` over the displayed Result's
// features), matched once and only when read: `defaultRowOf`, the key of a
// type's default row (its own row, its "other" row while a captioned rule
// takes some of its features, or null when its features all take captioned
// rules, a whole-row Merge), read when a rule commit stops drawing a renamed
// type row (V-OD27); `defaultRows`, the rows Generate draws from that table in
// its order (the twin of Python's rows), or null while a match is not known.
/** @param {Parameters<typeof drawnRuleMatches>[0]} next */
const nextRuleTableRows = (next) => {
  /** @type {ReturnType<typeof drawnRuleMatches> | null} */
  let matches = null;
  const read = () => (matches ||= drawnRuleMatches(next));
  return {
    /** @type {(type: string) => PythonLegendKey | null} */
    defaultRowOf: (type) => read().rows.typeRow(type),
    defaultRows: () => (read().known ? read().rows.rows() : null)
  };
};

// The rows of the rules a write writes (a new or a revised rule: `rules[index]` is not its `sourceRows[index]`) that
// the candidate table draws (`intents`): each row's id (`ruleRowId`) and the caption its rule is written with, in
// table order.
/**
 * @param {readonly Partial<SpecificColorRule>[]} candidateRules The rules as the preparation wrote them.
 * @param {readonly Partial<SpecificColorRule>[]} rules The rules the write gave, index for index.
 * @param {readonly (Readonly<SpecificColorRule> | null)[]} sourceRows
 * @param {Parameters<typeof ruleRowFills>[1]} fills
 * @param {readonly RuleLegendIntent[]} intents
 * @returns {{ key: PythonLegendKey, cap: string | undefined }[]}
 */
const writtenRuleRows = (candidateRules, rules, sourceRows, fills, intents) => {
  const drawnKeys = new Set(intents.map((intent) => intent.caption));
  return candidateRules.flatMap((rule, index) => (sourceRows[index] !== rules[index]
    ? ruleRowFills(rule, fills).map((row) => ({ key: ruleRowId(row), cap: rules[index].cap })) : []))
    .filter((row) => drawnKeys.has(row.key));
};

// Where a write's rows go in the Legend: the row of the first rule it writes under the placement's name (`placedKey`),
// found by its id; the rows the Legend owner keeps in their place under a new key (OV-645, OV-1235) and the row a
// rename replaces whole (`inPlace`); the row Keep both places right after its target row (`placement`, D-29).
/**
 * @param {readonly { key: PythonLegendKey, cap: string | undefined }[]} written The rows the write writes (`writtenRuleRows`).
 * @param {ReadonlyMap<PythonLegendKey, PythonLegendKey>} rekeyed
 * @param {LegendPlacement | null} legendPlacement
 */
const placedRuleRows = (written, rekeyed, legendPlacement) => {
  const placedKey = legendPlacement ? written.find((row) => row.cap === legendPlacement.name)?.key : undefined;
  /** @type {Map<PythonLegendKey, PythonLegendKey>} */
  const inPlace = new Map(placedKey && legendPlacement?.replaces && placedKey !== legendPlacement.at
    ? [...rekeyed, [legendPlacement.at, placedKey]] : rekeyed);
  const placement = !placedKey || !legendPlacement || legendPlacement.replaces ? null
    : { caption: placedKey, after: legendPlacement.at };
  return { inPlace, placement };
};

// The caption each rule row is written with, by its rule's selector (`ruleSelectorRowId`, which also keys every row of
// a rule for every type, `<selector>@<type>`): the first rule of a selector, as Python's first matching rule draws it.
/** @param {readonly Partial<SpecificColorRule>[]} rules @returns {Map<string, string>} */
const captionsBySelector = (rules) => {
  /** @type {Map<string, string>} */
  const captions = new Map();
  rules.forEach((rule) => {
    const id = ruleSelectorRowId(rule);
    if (!captions.has(id)) captions.set(id, writtenLegendCaption(rule.cap));
  });
  return captions;
};
// D-106 addendum 5: whether a write revises a rule under another caption (a whole-row rename, a caption typed in the
// table, a Legend name typed in the popup on a row's only feature). A rule row's name has one carrier, its rule's
// caption, so such a commit shows the Legend structure though it adds and retires no row, and the shared compile names
// the row by the caption (`unwrittenCaptions`). The rule is found by its identity, its selector, in the table before
// the step and the candidate table (OV-4870: a build Python answers returns new rule objects, so no row the build
// revised names it). The rows an earlier commit showed before Python draws them stay, as at every Legend show: they
// are the rules' rows, which the show removes none of (`restoreLegendStructure` removes the editor's rows only), and a
// retired row stays hidden.
/**
 * @param {readonly Partial<SpecificColorRule>[]} before The rule table before the step.
 * @param {readonly Partial<SpecificColorRule>[]} after The candidate table.
 */
const recaptionsRule = (before, after) => {
  const was = captionsBySelector(before);
  return [...captionsBySelector(after)].some(([id, caption]) => was.has(id) && was.get(id) !== caption);
};

// D-105, D-110 (PD-OI-061 revisions 2 and 4, a join the user chooses puts the features into that item): the rows a
// join writes take the Legend-only records of the row it joins, its Legend color and its stroke, each kept per key
// (D-35), copied from the row's key by the one record mover (`rekeyLegendRecords`, copy form), so one name in one
// swatch draws one row. They replace a written row's own records, also those a row taken whole moved onto it, and a
// joined row with none leaves none: the records are read before the Legend owner moves the re-keyed rows' records
// (the joined row's among them), and the rule commit writes them after it (`replaceLegendRowEdits`). A rule added in
// the Color rules table (no `joined`) copies nothing.
/**
 * @param {DrawingState} drawing
 * @param {PythonLegendKey | undefined} joined
 * @param {readonly { key: PythonLegendKey }[]} written
 * @returns {LegendRowEdits}
 */
const joinedRowRecords = (drawing, joined, written) => {
  const keys = joined ? written.map((row) => row.key) : [];
  const copied = keys.reduce((records, key) => rekeyLegendRecords(records, new Map([[/** @type {PythonLegendKey} */ (joined), key]]), { copy: true }),
    { colorOverrides: { ...drawing.legendColorOverrides }, strokeOverrides: { ...drawing.legendStrokeOverrides } });
  return { keys, ...copied };
};

// The places a rule commit gives the rows it adds (OV-2194, OV-2247, OV-2248,
// Owner 2026-10-29): Python's answer when there is one (`legendOrder`, its rule
// rows by rule index and drawn type), each keyed by its rule's row id
// (`ruleRowId`). With none, in the default order, the rows Generate draws from
// the next rule table (`defaultRows`), so an added row takes the place Generate
// draws it in (OV-4134, OV-4137); in the user's own order (`orderEdited`) it
// goes last (PD-OI-063). Null for none.
/**
 * @param {import('../../services/specific-color-rules.js').AnsweredRuleTable['legend'] | null} legendOrder
 * @param {readonly Partial<SpecificColorRule>[]} rules
 * @param {boolean} orderEdited
 * @param {() => ReturnType<ReturnType<typeof drawnRuleMatches>['rows']['rows']> | null} defaultRows
 * @returns {PythonLegendKey[] | null}
 */
const ruleCommitLegendOrder = (legendOrder, rules, orderEdited, defaultRows) => {
  if (legendOrder) {
    return legendOrder.map((row) => (typeof row === 'string' ? /** @type {PythonLegendKey} */ (row) : ruleRowId(rules[row.rule], row.type)));
  }
  return orderEdited ? null : (defaultRows()?.map((row) => (typeof row === 'string' ? /** @type {PythonLegendKey} */ (row) : ruleRowId(row))) ?? null);
};

// The type whose row a listed row is under the current rule table (`matches`, of the displayed features): K for K's
// "other" row, else the row's key (K's own row).
/** @param {ReturnType<typeof drawnRuleMatches>} matches @returns {import('../legend/entry-actions.js').RowTypeOf} */
const currentRowTypeOf = (matches) => (key) => matches.rows.otherRowType(key) ?? key;

// The drawn type whose "other" row a key is in the displayed Result
// (`featureLegendRows`), else null: a row the drawing names (D-23).
/** @param {FeatureRuleActionsOptions['state']} state */
const otherLegendRowTypeOf = (state) => (/** @type {PythonLegendKey} */ key) => (
  drawnRuleMatches(displayedLegendRowContext(state, state.activeDrawing())).rows.otherRowType(key)
);

// OV-4622: Python reads the keyword regexes of the Label whitelist as Generate
// compiles them. An edit sends the table as Generate's writer writes it, whose
// file line N is table row N (OV-4645);
// a refusal shows Python's error and the row stays (Generate refuses it too); a
// table Python takes clears that refusal. The editor's actions ask, not a
// watcher, so a Session Load sends no request (D-97).
/**
 * @param {FeatureRuleActionsOptions['state']} state
 * @param {FeatureRuleActionsOptions['checkWhitelist']} checkWhitelist
 */
const createWhitelistEdit = (state, checkWhitelist) => {
  let run = 0;
  /** @type {unknown} */
  let shownRefusal = null;
  /** @param {DrawingState} drawing */
  const check = async (drawing) => {
    const turn = ++run;
    const text = serializeLabelWhitelistRules(drawing.manualWhitelist);
    /** @type {{ cause: unknown } | null} */
    let refusal = null;
    try {
      await checkWhitelist(text);
    } catch (cause) {
      refusal = { cause };
    }
    if (turn !== run || state.activeDrawing() !== drawing) return;
    if (refusal) {
      // The error log holds a reactive copy; the check compares with it.
      state.errorLog.value = normalizeUserFacingError(/** @type {Error} */ (refusal.cause), { operation: 'evaluateRules', stage: 'rule-validation' });
      shownRefusal = state.errorLog.value;
    } else {
      if (shownRefusal && state.errorLog.value === shownRefusal) state.errorLog.value = null;
      shownRefusal = null;
    }
  };
  // An edit of the active drawing's whitelist through its slice writer; a
  // Session operation in progress blocks it (its notice is returned).
  /** @param {(tables: DrawingState['slices']['labelTables']) => void} write */
  return (write) => {
    const drawing = state.activeDrawing();
    const busy = state.sessionOperationAvailability();
    if (busy) return busy;
    write(drawing.slices.labelTables);
    return check(drawing);
  };
};

/** @param {FeatureRuleActionsOptions} options */
export const createFeatureRuleActions = ({ state, prepareFileLegendEntries, moveLegendRecords, isRuleInputCurrent, snapshotRuleInputs, isRulePrepared, prepareRuleCandidate, synthesizeGroupRules, checkWhitelist, runUndoable, runUndoableCheckpoint, projectPaletteAndRules, ports, editDefaultColors, getCommittedRequest = () => null, ref, computed, watch, isPatternEditAvailable = () => true, askChoice = async () => 'cancel', showNotice = () => {}, revealSetting = (setting) => setting.focus() }) => {
  const {
    newColorFeat,
    newColorVal,
    newSpecRule,
    specificRulePresets,
    selectedSpecificPreset,
    specificRulePresetLoading,
    newPriorityRule,
    newFeatureToAdd,
    extractedFeatures,
    editableLabels
  } = state;

  // A caption as the Result writes it, '' when blank (`writtenLegendCaption`): the editor's checks and matches of a
  // caption read it as the Legend does (OV-4616).
  const normalizeCaption = writtenLegendCaption;
  /** @param {unknown} value */
  const normalizeCaptionKey = (value) => normalizeCaption(value).toLowerCase();
  /** @param {unknown} value */
  const normalizeFeatureIdKey = (value) => String(value || '').trim().toLowerCase();
  /** @param {unknown} value @param {unknown} target */
  const captionMatches = (value, target) => normalizeCaptionKey(value) === normalizeCaptionKey(target);
  const specificRuleFields = new Set(['feat', 'qual', 'val', 'color', 'cap']);

  const patternDrafts = createSpecificRulePatternDrafts({
    rules: () => state.activeDrawing().manualSpecificRules, ref, changed: () => releaseCancelledWrites()
  });
  const ruleFailure = ref(null);
  const canRetrySpecificRuleFailure = computed(() => Boolean(ruleFailure.value
    && state.errorLog.value === ruleFailure.value.error
    && isRuleInputCurrent(ruleFailure.value.snapshot)
    && (!ruleFailure.value.presetId || selectedSpecificPreset.value === ruleFailure.value.presetId)));
  const canEditSpecificRuleFailure = computed(() => canRetrySpecificRuleFailure.value
    && Boolean(ruleFailure.value.input?.isConnected));
  const retrySpecificRuleFailure = () => {
    const busy = state.sessionOperationAvailability();
    return busy || (canRetrySpecificRuleFailure.value ? ruleFailure.value.retry() : false);
  };
  const editSpecificRuleFailure = () => {
    if (canEditSpecificRuleFailure.value) revealSetting(ruleFailure.value.input);
  };
  // The legend rows the candidate rules draw on the features the displayed
  // Result draws (OV-344: not on another batch Result's features or a hidden
  // feature, where Generate draws no row), and the rows
  // the commit owns, by key (`ownedKeys`): the rows the current rules draw on
  // the displayed Result, under the key the displayed Result draws them in
  // (`ruleLegendCaptions`, as the Legend panel keys them; so it retires the
  // row Generate drew; a rule that colors no feature there draws no row, and a
  // palette row of its name and color is not its own, OV-2187; while a match
  // is not known, every current rule's row), the listed rows of the Python
  // rows the rules take (`takenKeys`, OV-310), and the keys of
  // `retiredLegendIntents`, listed rows this commit replaces. `ownedCaptions` are those keys with
  // the caption of every current rule's row, drawn or not: the
  // rows the rules leave in the Legend editor's record of added rows
  // (`addedLegendCaptions`). `rekeyed` are the rule rows whose selector the
  // commit changes (old id to new id), `movedRuleRows` those rows as the
  // current captioned rules draw them, drawn or not, and `retired` the rule
  // rows the commit removes.
  /**
   * @param {DrawingState} drawing
   * @param {readonly Partial<SpecificColorRule>[]} candidateRules
   * @param {readonly { caption: PythonLegendKey }[]} retiredLegendIntents The listed rows the commit replaces, by key.
   */
  const candidateLegendIntents = (drawing, candidateRules, retiredLegendIntents) => {
    const displayed = displayedLegendRowContext(state, drawing);
    const { takenKeys, intents, rekeyed, retired } = ruleCommitLegendRows({
      ...displayed,
      rules: [...drawing.manualSpecificRules, ...candidateRules]
    }, drawing.manualSpecificRules, candidateRules);
    // A rule of the type color value draws its rows in its type's color (`ruleRowFills`).
    const fills = ruleFillsOf(displayed);
    const currentMatches = drawnRuleMatches({ rules: drawing.manualSpecificRules, features: displayed.features, palette: displayed.palette });
    /** @type {SpecificColorRule[]} */
    const captioned = drawing.manualSpecificRules.filter((/** @type {SpecificColorRule} */ rule) => rule.cap);
    const ruleRows = ruleRowColors(captioned, fills);
    // OV-2265 (OV-61): a rule row with a Legend color of its own shows that
    // color, as Generate draws it, until a commit recolors the row's rule:
    // that commit retires the Legend color (`supersededLegendColors`).
    const overrides = drawing.legendColorOverrides;
    /** @template {{ caption: PythonLegendKey, color: string }} Row @param {Row} row @returns {Row} */
    const shownRow = (row) => {
      const current = ruleRows.find(({ caption }) => caption === row.caption);
      return Object.hasOwn(overrides, row.caption) && current && resolveColorToHex(current.color) === resolveColorToHex(row.color)
        ? { ...row, color: overrides[row.caption] } : row;
    };
    // Each drawn rule row by its id (`ruleRowColors`): a rule for every type of the type color value once per type.
    const drawnRuleKeys = ruleRowColors(currentMatches.known ? captioned.filter(currentMatches.rows.drawsRow) : captioned, fills)
      .map(row => row.caption);
    /** @type {readonly LegendRow[]} */
    const listed = drawing.legendEntries.value;
    const takenRowKeys = listed.map(entry => legendEntryKey(entry)).filter(key => takenKeys.has(key));
    const retiredKeys = retiredLegendIntents.map(intent => intent.caption);
    /** @type {ReadonlySet<string>} The Legend editor's record of added rows holds captions. */
    const ownedCaptions = new Set([...ruleRows.map(row => row.caption), ...takenRowKeys, ...retiredKeys]);
    return {
      intents: intents.map(shownRow),
      ownedKeys: new Set([...drawnRuleKeys, ...takenRowKeys, ...retiredKeys]),
      ownedCaptions,
      movedRuleRows: ruleRows.filter(row => rekeyed.has(row.caption)),
      rekeyed,
      retired,
      fills,
      ...nextRuleTableRows({ rules: candidateRules, features: displayed.features, palette: displayed.palette }),
      rowTypeOf: currentRowTypeOf(currentMatches)
    };
  };
  // OV-43 (Owner decision 2026-10-06, option A), narrowed by R14-8 (U3a 1d):
  // a rule table change asks for the automatic rerender when the displayed
  // Result cannot show the Legend rows it regroups (`legendRowsShowable`): a
  // row that loses part of its features, a row built from parts of others, a
  // merge into a new row, an unknown match, or a row of another batch Result.
  // Python then redraws the rows, their order, and the "other <type>s" rows.
  // The rows are read with the current Feature visibility before and after.
  /** @param {DrawingState} drawing @param {readonly Partial<SpecificColorRule>[]} rules */
  const legendSourceContext = (drawing, rules) => ({
    ...featureDrawnContext(drawing, { diagramOptions: getCommittedRequest()?.diagramOptions }),
    colorRules: rules,
    palette: appliedFeatureColors(state)
  });
  // OV-152: rules that recolor a whole type keep its caption, so their Legend
  // row is that of the type's default row and the live Legend follows them.
  // A change that removes the last such rule of a type makes Python draw the
  // default row again, which the live removal of the rule row does not; the
  // automatic rerender draws it.
  /** @param {readonly Record<string, any>[]} rules */
  const typeRowCaptions = (rules) => new Set(rules
    .filter(rule => normalizeCaption(rule?.cap) && rule.cap === rule.feat)
    .map(rule => rule.cap));
  /**
   * @param {DrawingState} drawing
   * @param {readonly Partial<SpecificColorRule>[]} before
   * @param {readonly Partial<SpecificColorRule>[]} after
   * @param {{ rows?: import('../candidate-render.js').RuleLegendRows | null, replaced?: ReadonlyMap<string, string>, holdsRow?: (caption: string) => boolean }} [options]
   *   `rows`: the rows the commit's own show adds and retires on the displayed
   *   Result (else the Result shows what History restored); `replaced`: the
   *   rows the commit's show draws in the place of the rows they replace (old
   *   key to new key); `holdsRow`: whether the Legend already holds the default
   *   row of a type.
   */
  const redrawsLegendFor = (drawing, before, after, { rows = null, replaced = new Map(), holdsRow = () => false } = {}) => {
    const kept = typeRowCaptions(after);
    const svg = state.svgContainer.value?.querySelector('svg');
    const drawnKeys = shownLegendKeys(svg);
    const added = new Set((rows?.add || []).map(({ caption }) => caption));
    const retired = new Set(rows?.retire || []);
    const shows = (/** @type {string} */ key) => added.has(key) || (!retired.has(key) && drawnKeys.has(key));
    // The commit's show appends a new row unless it takes the place of the row
    // it relabels (OV-158), where Python keeps it. A restore shows the bytes
    // History kept, which may be a commit's before its rerender (M1): its new
    // row takes the old row's place only as the commit's placement left it.
    // The rows a restore splits are exact when they are Python's (L1).
    const placed = rows
      ? (/** @type {string} */ key, /** @type {string} */ nextKey) => replaced.get(key) === nextKey
      : (/** @type {string} */ key, /** @type {string} */ nextKey) => legendRowTakesPlace(svg, key, nextKey);
    // A commit and a restore key rule rows as Python does: by their rule's selector (`ruleRowId`).
    return !legendRowsShowable(
      resultLegendRowKeys(state, drawing.mode, legendSourceContext(drawing, before)),
      resultLegendRowKeys(state, drawing.mode, legendSourceContext(drawing, after)),
      {
        displayed: state.selectedResultIndex.value,
        shows,
        placed,
        firstRule: legendRuleOrder(before, displayedRuleFills(state, drawing)),
        restored: rows ? null : (/** @type {string} */ key) => shownPythonLegendRow(svg, key)
      }
    ) || [...typeRowCaptions(before)].some(caption => !kept.has(caption) && !holdsRow(caption));
  };
  // The Legend rows a History restore returned, shown or deleted in the editor.
  /** @param {DrawingState} drawing @param {string} caption */
  const legendHoldsRow = (drawing, caption) => [
    ...drawing.legendEntries.value, ...drawing.deletedLegendEntries.value
  ].some((entry) => captionMatches(entry?.caption, caption) || captionMatches(entry?.originalCaption, caption));
  // Undo and Redo of a rule edit restore the rules and, for a step that changed
  // Legend rows, the Result the step left; the composition root passes the
  // rules they replaced, and rows the restored Result cannot show ask for the
  // rerender, as the edit did. A removed whole-type rule asks for it only
  // when the restored Legend lacks the type's default row (OV-169): Undo of
  // an Apply to all returns the row it recolored, so it needs no Python run.
  // The composition root does not call this for a figure History recorded as
  // drawn (D-24 (OV-731)), nor for one recorded as not drawn: History asks for
  // that one redraw itself (D-174).
  /** @param {Partial<SpecificColorRule>[]} previousRules */
  const followRestoredRules = (previousRules) => {
    const drawing = state.activeDrawing();
    return (
      JSON.stringify(previousRules) !== JSON.stringify(drawing.manualSpecificRules)
      && redrawsLegendFor(drawing, previousRules, drawing.manualSpecificRules,
        { holdsRow: (caption) => legendHoldsRow(drawing, caption) })
      && ports.requestAutomaticRerender()
    );
  };
  // The automatic rerender replaces the Results the candidate was prepared
  // against, which makes the candidate stale (#857). An edit made while one runs
  // waits for it and, when it replaced the Results under an unchanged rule
  // table, prepares again instead of dropping the edit. The rerender is idle
  // before the binder has read the Result it wrote, so a preparation can also
  // go stale on that binding with the Results unchanged (OV-166): any change
  // of the inputs the candidate was prepared from counts, unless the rule
  // table changed, or the caller or a Session operation superseded this one.
  const rerenderIdle = () => untilIdle(watch, state.labelReflowProcessing);
  // OV-61: the rule table is the latest explicit color of the rows its rules
  // draw. A Legend-only color an earlier popup edit left on such a row (the
  // popup stores the caption's color when it recolors a whole group) would
  // win at Generate over the recolored rule, so a commit that recolors the row
  // retires it; `afterCommit` may store a new one.
  // OV-152: a commit that moves a rule row (a selector edit) retires that copy
  // too, under the row's old key before the Legend owner moves the row's
  // records (`legendColorCopies`): moved, a copy would paint the new row in
  // the old rule color. The rows the commit removes retire all their records
  // through `retireRuleRowRecords` (V7), the copy with them.
  /**
   * @param {DrawingState} drawing
   * @param {{ caption: string, color: string }[]} intents
   * @param {readonly RuleRowColor[]} movedRuleRows
   * @returns {PythonLegendKey[]} The keys of the Legend colors the commit retires.
   */
  const supersededLegendColors = (drawing, intents, movedRuleRows) => {
    const overrides = drawing.legendColorOverrides;
    /** @param {string} caption @param {string} color */
    const recolors = (caption, color) => Object.hasOwn(overrides, caption)
      && resolveColorToHex(overrides[caption]) !== resolveColorToHex(color);
    // An intent's `caption` is its row's key.
    return [
      .../** @type {PythonLegendKey[]} */ (intents.filter(({ caption, color }) => recolors(caption, color)).map(({ caption }) => caption)),
      ...legendColorCopies(overrides, movedRuleRows)
    ];
  };
  // OV-444 (OV-443, OV-445): this owner is the one writer of the rule table,
  // and every write goes through one line (`queueRuleWrite`), in the order it
  // was made. A write builds its next table from the table at its turn
  // (`SpecificRuleBuild`), so no write is lost to another. Only a pending
  // pattern edit can be cancelled: by any newer write, a keystroke, or a
  // drawer close. Its draft stays, and it leaves the line at once
  // (`releaseCancelledWrites`), so no write waits for a cancelled one (OV-448).
  /** @type {Promise<unknown>} */
  let writeLine = Promise.resolve();
  // The rule writes applied so far: a run whose preparation one of them made
  // stale prepares again (`runWithRuleMatches`).
  let appliedWrites = 0;
  /** @type {Set<{ cancelled: () => boolean, leave: () => void }>} */
  const cancellableWrites = new Set();
  // OV-1100 (R15-19 B, OIC-030): the writes on the line that have not left
  // it. A drawing switch waits while one is matched (`ruleWritePending`).
  const writesOnLine = ref(0);
  /**
   * @template T
   * @param {() => Promise<T>} write Runs at the write's turn.
   * @param {() => boolean} [cancelled] Of a pattern edit: whether it was cancelled before it ended.
   * @returns {Promise<T>}
   */
  const queueRuleWrite = (write, cancelled) => {
    if (!cancelled) patternDrafts.suspend();
    const turn = writeLine.then(write);
    const entry = { cancelled: cancelled || (() => false), leave: () => {} };
    writesOnLine.value += 1;
    writeLine = Promise.all([writeLine, new Promise((resolve) => {
      let left = false;
      entry.leave = () => {
        if (!left) writesOnLine.value -= 1;
        left = true;
        resolve(undefined);
      };
    })]);
    cancellableWrites.add(entry);
    const settle = () => { cancellableWrites.delete(entry); entry.leave(); };
    turn.then(settle, settle);
    return turn;
  };
  const releaseCancelledWrites = () => cancellableWrites.forEach(entry => entry.cancelled() && entry.leave());
  /**
   * `drawing` is the drawing of the action (default: the shown mode's at the
   * call); `isCurrent` is read from the write's turn on. `joinsOpenStep`: the
   * write is part of its caller's open History step and keeps that step's name. `lines`: the file lines of the rows a
   * file brings, which a refusal of their patterns names.
   * `joinedRow`: the key of the Legend row a join the user chose joins (D-105, D-110); each row the write writes
   * takes that row's Legend-only records (`joinedRowRecords`).
   * @typedef {{ drawing?: DrawingState, isCurrent?: () => boolean, afterCommit?: (intents: RuleLegendIntent[]) => void, previousLegendIntents?: Parameters<typeof candidateLegendIntents>[2], legendPlacement?: LegendPlacement | null, joinsOpenStep?: boolean, joinedRow?: PythonLegendKey } & RuleFileLines} CommitSpecificRulesOptions
   */
  /**
   * The write port of the rule table (R13): other owners pass how the next
   * table follows from the current one, never a table.
   * @param {SpecificRuleBuild} build
   * @param {string} [label]
   * @param {CommitSpecificRulesOptions} [options]
   */
  const commitSpecificRules = (build, label = msg('Change specific color rules'), options = {}) => {
    const drawing = options.drawing || state.activeDrawing();
    return queueRuleWrite(() => runSpecificRuleWrite(drawing, build, label, options));
  };
  /**
   * One write at its turn: its table, built from the current one, then its commit.
   * @param {DrawingState} drawing
   * @param {SpecificRuleBuild} build
   * @param {string} label
   * @param {CommitSpecificRulesOptions} commitOptions
   */
  const runSpecificRuleWrite = async (drawing, build, label, commitOptions) => {
    const busy = state.sessionOperationAvailability();
    if (busy) return busy;
    if (commitOptions.isCurrent?.() === false) return false;
    await rerenderIdle();
    let readUnknownMatches = false;
    let lastAttempt = 2;
    for (let attempt = 0; ; attempt += 1) {
      // The table and the inputs the build reads. A build Python answers
      // (`groupColorRules`) spans an await, and the table is one array that a
      // History restore or a Load fills in place: a table whose content changed
      // meanwhile writes nothing. Equal content in other rows (a Generate's
      // activation reinstalls cloned rows) and changed inputs (it replaced the
      // catalog) build again from the current rows, so the edit is not dropped
      // and no rule is verified against a catalog it does not color.
      const current = [...drawing.manualSpecificRules];
      const table = JSON.stringify(current);
      const contentChanged = () => JSON.stringify(drawing.manualSpecificRules) !== table;
      const sameRows = () => drawing.manualSpecificRules.length === current.length
        && current.every((row, index) => drawing.manualSpecificRules[index] === row);
      const results = state.results.value;
      const inputs = snapshotRuleInputs();
      // The drawn features and the Legend rows a build reads depend on the
      // rule matches of its table, which live on the displayed features and
      // are unknown until prepared (a Session or Gallery example just
      // loaded). A build that reads them unknown stops at that read: this
      // owner prepares the table and builds again (one more attempt), so no
      // build runs on unknown matches, and a build that reads none (a
      // pattern fix, Remove, Clear) prepares nothing of the table it
      // replaces. A pattern Python rejects ends the write with its error.
      if (readUnknownMatches) await prepareRules(current, { asGiven: true });
      /** @type {Map<Partial<SpecificColorRule>, SpecificColorRule>} */
      const revised = new Map();
      const builtOrUnknown = await buildOnPreparedMatches(() => isRulePrepared(current), (drawnFeatures, legendRows) => (
        build(current, (row, patch) => {
          const next = { ...row, ...patch };
          revised.set(next, row);
          return next;
        }, drawnFeatures, legendRows)
      ), () => displayedDrawnFeatures(state, drawing), () => displayedLegendRowContext(state, drawing));
      readUnknownMatches = builtOrUnknown === UNKNOWN_RULE_MATCHES;
      if (readUnknownMatches) lastAttempt = 3;
      const built = builtOrUnknown === UNKNOWN_RULE_MATCHES ? null : builtOrUnknown;
      const answered = built && !Array.isArray(built) ? built : null;
      const rules = Array.isArray(built) ? built : answered ? answered.rules : null;
      if ((!rules && !readUnknownMatches) || contentChanged()) return false;
      // The row each rule is written into, so a kept or revised row keeps its identity.
      const sourceRows = (rules || []).map(rule => revised.get(rule) || (current.find(row => row === rule) ?? null));
      const reinstalled = !sameRows();
      const outcome = rules !== null && !reinstalled && isRuleInputCurrent(inputs)
        && await commitOnce(drawing, rules, sourceRows, label, commitOptions, answered ? answered.legend : null);
      const stale = readUnknownMatches || reinstalled || state.results.value !== results || !isRuleInputCurrent(inputs);
      if (outcome || attempt === lastAttempt || !stale || contentChanged()
        || commitOptions.isCurrent?.() === false
        || state.sessionOperationAvailability()) return outcome;
      await rerenderIdle();
    }
  };
  // R13: this owner builds the candidate rules, so it is the one place that asks
  // the rule preparation for their matches: a write prepares the table its
  // build reads, a commit the candidate rows, and a color action the rules it
  // reads before it writes, as they are.
  /**
   * @param {readonly Partial<SpecificColorRule>[]} rules
   * @param {Parameters<import('../rule-matching.js').RulePreparation['prepareCandidate']>[1]} [options]
   */
  const prepareRules = (rules, options) => prepareRuleCandidate(rules, options);
  const { ask: askWhenUnseen, notice: noticeWhenUnseen } = unseenRuleWrites({ askChoice, prepareRules, showNotice,
    shownResults: () => state.results.value.length, catalogFeatures: () => state.biologicalFeatures.value, drawnContext: legendSourceContext });
  // Runs `commit` once the color rule matches of `rules` are prepared; a
  // prepared table answers at once, so the commit runs in the caller's tick.
  // Rules Python must still match wait for the automatic rerender in flight:
  // it replaces the Result, the catalog, and the Legend rows the preparation
  // must stay current with, so a preparation that spanned it went stale and
  // the run did nothing (OV-280). A rule write that commits meanwhile makes it
  // stale the same way: the run prepares again, so it is not dropped (OV-444).
  /**
   * @param {readonly Partial<SpecificColorRule>[]} rules
   * @param {() => unknown} commit
   * @returns {unknown}
   */
  const runWithRuleMatches = (rules, commit) => {
    const writes = appliedWrites;
    return runWhenPrepared(state, () => {
      const prepare = () => prepareRules(rules, { asGiven: true });
      return [isRulePrepared(rules)
        || (state.labelReflowProcessing.value ? rerenderIdle().then(prepare) : prepare())];
    }, commit, () => (appliedWrites !== writes ? runWithRuleMatches(rules, commit) : undefined));
  };
  /**
   * @param {DrawingState} drawing
   * @param {Partial<SpecificColorRule>[]} rules
   * @param {readonly (Readonly<SpecificColorRule> | null)[]} sourceRows The row each rule is written into, or null for a new row.
   * @param {string} label
   * @param {CommitSpecificRulesOptions} [options]
   * @param {import('../../services/specific-color-rules.js').AnsweredRuleTable['legend']} [legendOrder] Python's
   *   Legend order of `rules` on the displayed Result.
   */
  const commitOnce = async (drawing, rules, sourceRows, label, { isCurrent = () => true, afterCommit = () => {}, previousLegendIntents = [], legendPlacement = null, joinsOpenStep = false, joinedRow, lines } = {}, legendOrder = null) => {
    const candidate = await prepareRules(rules, { lines });
    if (!candidate) return false;
    const current = () => !state.sessionOperationAvailability() && isCurrent()
      && isRuleInputCurrent(candidate.snapshot);
    if (!current()) return false;
    const { intents, ownedKeys, ownedCaptions, movedRuleRows, rekeyed, retired, fills, defaultRowOf, defaultRows, rowTypeOf } = candidateLegendIntents(drawing, candidate.rules, previousLegendIntents);
    // OV-2194, OV-2247, OV-2248 (Owner 2026-10-29): Python's answer is where
    // Generate draws each row from the next table; its rule rows are keyed by
    // their rule's selector (`ruleRowId`), each for the type Python names (a
    // rule for every type of the type color value draws a row per type). A row
    // Keep both places stays where it goes (D-29).
    // The placed row is the row of the first rule this write writes (`writtenRuleRows`) under the placement's name:
    // its id (`ruleRowId`), never a row found by the name or color it shows.
    const written = writtenRuleRows(candidate.rules, rules, sourceRows, fills, intents);
    const { inPlace, placement } = placedRuleRows(written, rekeyed, legendPlacement);
    const order = placement ? null
      : ruleCommitLegendOrder(legendOrder, candidate.rules, drawing.legendOrderEdited.value, defaultRows);
    // The Legend owner leaves out the rows deleted after the commit (OV-4130).
    const legend = await prepareFileLegendEntries(intents, {
      drawing,
      ownedKeys,
      isCurrent: current,
      placement,
      rekeyed: inPlace,
      legendOrder: order,
      defaultRowOf,
      rowTypeOf
    });
    if (!legend) return false;
    // A commit whose answer moves a listed row asks for the rerender, so Python draws that order.
    const redrawsLegend = legend.reorders || redrawsLegendFor(drawing, [...drawing.manualSpecificRules], candidate.rules, {
      rows: { add: legend.diff.add, retire: legend.diff.remove.map(({ caption }) => caption) },
      replaced: inPlace
    });
    // Read before the step writes the rules over the rows they revise.
    const recaptions = recaptionsRule(drawing.manualSpecificRules, candidate.rules);
    let applied = false;
    // One History step: the rule transition first, then the legend rows it
    // draws (R13); a checkpoint when the legend gains or loses a row, or when
    // Python's answer moves a listed row: the Legend owner then writes the
    // displayed Result's inventory, which only a checkpoint records.
    const transact = legend.diff.add.length || legend.diff.remove.length || legend.reorders
      ? runUndoableCheckpoint : runUndoable;
    // D-24 (OV-731): a checkpoint step records whether the figure of each
    // side is the one its state draws, so Undo and Redo of a drawn side ask
    // for no Python run; History reads the drawing's figure as it captures
    // each side (`setFigurePort`). The commit's own figure is drawn
    // when it also shows every row; otherwise History keeps the figure of the
    // rerender the commit asks for once that is shown, while the step is the
    // last one (`keepRedrawnResult`).
    await transact(label, () => {
      if (!current() || !legend.isCurrent()) return false;
      // `prepareRules` without `asGiven` wrote each rule as `normalizeSpecificRule` does.
      replaceColorRules(drawing.slices.colorRules, /** @type {readonly SpecificColorRule[]} */ (candidate.rules), sourceRows);
      patternDrafts.reconcile();
      replaceAddedLegendCaptions(drawing.slices.paint, [
        ...[...drawing.addedLegendCaptions.value].filter(caption => !ownedCaptions.has(caption)),
        ...intents.map(intent => intent.caption)
      ]);
      refreshFeatureOverrides(drawing, extractedFeatures.value);
      supersededLegendColors(drawing, intents, movedRuleRows).forEach((key) => setLegendColor(drawing.slices.paint, key, null));
      retireRuleRowRecords(drawing.slices.paint, retired);
      const joinedRecords = joinedRowRecords(drawing, joinedRow, written);
      afterCommit(intents);
      applied = true;
      const legendRows = legend.apply() ?? (recaptions ? { add: [], retire: [] } : null);
      replaceLegendRowEdits(drawing.slices.paint, joinedRecords);
      // The step shows its fills and Legend rows once its rules, feature
      // fills, Legend colors, and rows are written: every feature and row fill
      // is an operation of the one compile (OV-146).
      projectPaletteAndRules({ prepareRules: false, legendRows });
      return legend.diff;
    }, { joinsOpenStep, drawn: { change: !redrawsLegend } });
    if (applied) appliedWrites += 1;
    if (applied && redrawsLegend) ports.requestAutomaticRerender();
    return applied;
  };
  /**
   * A write of the rule table's own controls, whose failure the table shows
   * with Retry and Edit.
   * @param {DrawingState} drawing
   * @param {SpecificRuleBuild} build
   * @param {string} label
   * @param {Element | null} [input] The input a failed commit offers for editing.
   */
  const commitPrepared = (drawing, build, label, afterCommit = () => {}, input = null) => queueRuleWrite(async () => {
    const snapshot = snapshotRuleInputs();
    const previousError = state.errorLog.value;
    try {
      const applied = await runSpecificRuleWrite(drawing, build, label, { afterCommit });
      if (applied && state.errorLog.value === ruleFailure.value?.error) state.errorLog.value = null;
      if (applied) ruleFailure.value = null;
      return applied;
    } catch (cause) {
      if (!isRuleInputCurrent(snapshot) || state.errorLog.value !== previousError) return false;
      const error = normalizeUserFacingError(cause, { operation: 'evaluateRules', stage: 'resource-staging' });
      state.errorLog.value = error;
      ruleFailure.value = { error, snapshot, input, retry: () => commitPrepared(drawing, build, label, afterCommit, input) };
      return false;
    }
  });
  /** @type {(row: SpecificColorRule, patch: Partial<SpecificColorRule>) => SpecificRuleBuild} The table with `row` revised, or null when it is gone. */
  const reviseRow = (row, patch) => (current, revise) => (current.includes(row)
    ? current.map(rule => (rule === row ? revise(rule, patch) : rule)) : null);
  /** @param {SpecificColorRule} row @param {string} value */
  const editSpecificRulePattern = (row, value) => {
    const busy = state.sessionOperationAvailability();
    return busy || patternDrafts.edit(row, value);
  };
  /** @param {SpecificColorRule} row @param {HTMLInputElement | null} [input] */
  const revertSpecificRulePattern = (row, input = null) => {
    const busy = state.sessionOperationAvailability();
    if (busy) return busy;
    // The field shows the stored pattern again once its draft is gone (`v-committed-value`).
    patternDrafts.revert(row);
    if (input?.isConnected) input.focus();
  };
  /** @param {DrawingState} drawing @param {SpecificColorRule} row @param {string} value */
  const applySpecificRulePattern = async (drawing, row, value) => {
    const busy = state.sessionOperationAvailability();
    if (busy) return busy;
    if (!drawing.manualSpecificRules.includes(row) || !isPatternEditAvailable()) return false;
    patternDrafts.suspend();
    const token = patternDrafts.begin(row, value);
    // OV-1133 (S4-Q5): the edit stays current while its draft does. A Result
    // or catalog that an automatic rerender replaces meanwhile makes its
    // preparation stale, and the write prepares again (`runSpecificRuleWrite`).
    return queueRuleWrite(async () => {
      const current = () => patternDrafts.isCurrent(row, token) && isPatternEditAvailable();
      // Cancel on Color Rule Not Shown (OV-4245) takes the draft back, so the field shows the stored pattern.
      let canceled = false;
      try {
        const applied = await runSpecificRuleWrite(drawing, askWhenUnseen(drawing, reviseRow(row, { val: String(value ?? ''), fromFile: false }),
          row, 'edit', () => { canceled = true; }), msg('Edit specific color rule'), { isCurrent: current });
        if ((applied || canceled) && patternDrafts.isCurrent(row, token)) patternDrafts.revert(row);
        return applied;
      } catch (cause) {
        if (!current() || cause?.canceled || cause?.name === 'AbortError' || ['canceled', 'stale', 'superseded'].includes(cause?.status)) return false;
        // `current()` above holds, so the row has a draft of this token.
        /** @type {PatternDraft} */ (patternDrafts.get(row)).error = normalizeUserFacingError(cause, { operation: 'evaluateRules', stage: 'resource-staging' });
        return false;
      } finally {
        // `isCurrent` holds, so the row has a draft of this token.
        if (patternDrafts.isCurrent(row, token)) /** @type {PatternDraft} */ (patternDrafts.get(row)).pending = false;
      }
    }, () => !patternDrafts.isCurrent(row, token));
  };
  /** @param {SpecificColorRule} row */
  const retrySpecificRulePattern = (row) => {
    const drawing = state.activeDrawing();
    const draft = patternDrafts.get(row);
    return draft && !draft.pending ? applySpecificRulePattern(drawing, row, draft.text) : false;
  };
  /**
   * @param {number} index
   * @param {'feat' | 'qual' | 'val' | 'color' | 'cap'} field
   * @param {string} value
   * @param {HTMLInputElement | HTMLSelectElement | null} [input]
   */
  const setSpecificRuleField = (index, field, value, input = null) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    if (!specificRuleFields.has(field)) return;
    const current = drawing.manualSpecificRules[index];
    if (!current) return;
    if (field === 'val') return applySpecificRulePattern(drawing, current, value);
    // OV-2435: a rule keeps its qualifier; the field shows it again, as after a refused write (`v-committed-value`).
    if (field === 'qual' && !specificRuleHasQualifier({ qual: value })) return false;
    const nextValue = field === 'color' ? resolveColorToHex(String(value || '#000000')) : String(value ?? '');
    const commit = commitPrepared(drawing, askWhenUnseen(drawing, reviseRow(current, { [field]: nextValue, fromFile: false }), current, 'edit'),
      msg('Edit specific color rule'), () => {}, input);
    // The feature type is a <select> (`settleSelect`). The other fields are
    // `v-committed-value` fields: they show the stored value once this commit has settled.
    return !input ? commit : field === 'feat' ? settleSelect(input, commit, current.feat) : settleCommittedField(input, commit);
  };

  /** @param {DrawingState} drawing @param {number} index @param {number} offset */
  const moveSpecificRule = (drawing, index, offset) => {
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    const row = drawing.manualSpecificRules[index];
    return commitPrepared(drawing, askWhenUnseen(drawing, (current) => {
      const rows = [...current];
      const from = rows.indexOf(row);
      const target = from + offset;
      if (from < 0 || target < 0 || target >= rows.length) return null;
      rows.splice(from, 1);
      rows.splice(target, 0, row);
      return rows;
    }, row, 'move'), msg('Move specific color rule'));
  };

  const downloadSpecificRulesTsv = () => {
    const drawing = state.activeDrawing();
    const text = serializeSpecificRules(drawing.manualSpecificRules);
    if (!text.trim()) {
      showNotice(NO_COLOR_RULES_NOTICE);
      return;
    }
    downloadTextFile('gbdraw_specific_rules.tsv', text);
  };

  /** @param {ColorFeature} feat */
  const getIndividualFeatureLabel = (feat) => {
    return feat.product || feat.gene || feat.locus_tag || unnamedFeatureCaption(feat);
  };

  // First entry per normalized feature ID (the first-match rule of a linear scan).
  // Entries are edited in place, so callers build it per operation, not once.
  const indexEditableLabels = () => {
    const index = new Map();
    for (const entry of editableLabels.value) {
      const key = normalizeFeatureIdKey(entry?.featureId);
      if (key && !index.has(key)) index.set(key, entry);
    }
    return index;
  };

  /** @param {ColorFeature | null | undefined} feat @param {Map<string, any>} [entryIndex] */
  const getDisplayedFeatureLabel = (feat, entryIndex = indexEditableLabels()) => {
    const drawing = state.activeDrawing();
    if (!feat) return '';

    const featureIdKey = normalizeFeatureIdKey(feat.svg_id || feat.id);
    const editableEntry = featureIdKey ? entryIndex.get(featureIdKey) || null : null;
    const editableText = labelText(editableEntry?.text);
    if (editableText) return editableText;

    const normalizedOverride = labelText(featureOverrideValue(drawing.featureOverrides, feat, 'labelText'));
    if (normalizedOverride) return normalizedOverride;

    const sourceText = labelText(editableEntry?.sourceText);
    if (sourceText) {
      // The source text is label text: only an own key of the table is an override.
      const normalizedBulk = labelText(ownEntry(drawing.labelTextBulkOverrides, sourceText));
      if (normalizedBulk) return normalizedBulk;
    }

    return labelText(getIndividualFeatureLabel(feat));
  };

  // The rules a legend row of `drawing` draws, by its Python key
  // (`legendEntryKey`); editing the row edits them (N-06). The drawing is the
  // one the action resolved (R15).
  /** @param {DrawingState} drawing @param {PythonLegendKey} key */
  const getLegendRowRules = (drawing, key) => legendRowRules(key, displayedLegendRowContext(state, drawing));

  // The row Generate draws a feature in, by the row's key: the compile's one
  // decision (`drawnFeatureRowKeys().keyOf`) over the displayed Result's
  // features, with the row each feature's color edit puts it in
  // (`editLegendRow`), so the editor (its row counts, the popup's Legend name,
  // the scope dialog) and Generate agree (OV-4521). A feature in no row, or
  // whose row is not known yet, reads as no row (''). One reader serves a pass
  // over many features (OV-193). A caption written from it is the row's name
  // (the Legend owner's `legendRowName`, OV-640).
  /** @returns {(feat: ColorFeature | null | undefined) => PythonLegendKey} */
  const effectiveLegendCaptions = () => {
    const drawing = state.activeDrawing();
    const { keyOf } = drawnFeatureRowKeys(displayedLegendRowContext(state, drawing), {
      editRowOf: (feat) => editLegendRow(getFeatureOverride(drawing.featureColorOverrides, feat), drawing.manualSpecificRules)
    });
    return (feat) => captionKey(feat ? keyOf(feat) : '');
  };
  /** @param {ColorFeature | null | undefined} feat */
  const getEffectiveLegendCaption = (feat) => effectiveLegendCaptions()(feat);

  const addCustomColor = () => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    if (!newColorFeat.value) return;
    editDefaultColors(drawing, { [newColorFeat.value]: newColorVal.value });
  };

  /** @param {string} value */
  const setLabelFilterMode = (value) => {
    const drawing = state.activeDrawing();
    const busy = state.sessionOperationAvailability();
    if (busy) return busy;
    setDrawingLabelFilterMode(drawing.slices.labelTables, value);
  };
  /** @param {string} text */
  const setBlacklistText = (text) => {
    const busy = state.sessionOperationAvailability();
    if (busy) return busy;
    setDrawingBlacklistText(state.activeDrawing().slices.labelTables, text);
  };
  const addWhitelistRule = () => {
    const drawing = state.activeDrawing();
    const busy = state.sessionOperationAvailability();
    if (busy) return busy;
    addWhitelistRules(drawing.slices.labelTables, [{ feat: 'CDS', qual: 'product', key: '' }]);
  };
  const editWhitelist = createWhitelistEdit(state, checkWhitelist);
  /**
   * @param {Readonly<StoredWhitelistRule>} rule A row of the drawing's whitelist.
   * @param {'feat' | 'qual' | 'key'} field
   * @param {string} value
   */
  const setWhitelistRuleField = (rule, field, value) => editWhitelist((tables) => setDrawingWhitelistRuleField(tables, rule, field, value));
  /** @param {number} index */
  const removeWhitelistRule = (index) => editWhitelist((tables) => removeDrawingWhitelistRule(tables, index));
  /** @param {number} index */
  const removePriorityRule = (index) => {
    const drawing = state.activeDrawing();
    const busy = state.sessionOperationAvailability();
    if (busy) return busy;
    removeDrawingPriorityRule(drawing.slices.labelTables, index);
  };

  const addPriorityRule = () => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    if (!newPriorityRule.order) return;
    setPriorityRules(drawing.slices.labelTables, [{ feat: newPriorityRule.feat, order: newPriorityRule.order }]);
  };

  const addSpecificRule = async () => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    // OV-2435: the Add button is disabled without a qualifier, by this same check.
    if (!newSpecRule.val || !specificRuleHasQualifier(newSpecRule)) return;

    // One question names every reason the pattern may match slowly.
    const pattern = String(newSpecRule.val);
    const risks = [
      pattern.length > 50 ? t('It is longer than 50 characters.') : '',
      /\(.+[\+\*]\)[\+\*]/.test(pattern) || /\(.*\)\+/.test(pattern)
        ? t('It repeats a group, as in {example}, which can make the page stop responding.', { example: '(a+)+' })
        : ''
    ].filter(Boolean);
    if (risks.length > 0) {
      const choice = await askChoice({
        title: t('Add this color rule?'),
        description: t('This pattern may make color matching slow:'),
        items: risks,
        actions: [{ id: 'add', label: t('Add rule'), tone: 'primary' }],
        cancelLabel: t('Edit pattern')
      });
      if (choice !== 'add' || newSpecRule.val !== pattern || !specificRuleHasQualifier(newSpecRule)) return;
      const busy = state.sessionOperationAvailability();
      if (busy) return busy;
    }

    const rule = {
      feat: String(newSpecRule.feat || ''),
      qual: String(newSpecRule.qual || ''),
      val: String(newSpecRule.val),
      color: String(newSpecRule.color || '#000000'),
      cap: String(newSpecRule.cap || '')
    };
    return commitPrepared(drawing, askWhenUnseen(drawing, (current) => [...current, rule], rule, 'add'), msg('Add specific color rule'), () => {
      if (newSpecRule.val === rule.val) newSpecRule.val = '';
    }, document.querySelector?.('[data-new-specific-rule-pattern]'));
  };

  // A rules TSV replaces the rules an earlier file added and keeps the others.
  // The file is read at once, so a bad file fails before the write waits.
  /**
   * @param {string} text
   * @param {{ drawing?: DrawingState, isCurrent?: () => boolean }} [options]
   * @returns {Promise<number | false>} The count of imported rules, or false.
   */
  const importSpecificRules = async (text, { drawing = state.activeDrawing(), isCurrent = () => true } = {}) => {
    const { importedCount, fileLines: lines } = prepareSpecificColorImport(text);
    // The rows the file brought are those it marks, never the rows the table kept. Their
    // file lines go with them, so Python names the line of a pattern it refuses (OV-4624).
    return await noticeWhenUnseen(drawing, (current) => prepareSpecificColorImport(text, [...current]).nextRules, 't_color',
      (build) => commitSpecificRules(build, msg('Import specific color rules'), { drawing, isCurrent, lines }), lines) === true ? importedCount : false;
  };
  // OV-1280 (D-19), R16-4: Remove on the Specific rules card takes back the
  // rows its file added to the shown drawing (`fromFile`, D-ORIGIN-1), which
  // commits as any rule write does; true when there were none.
  /** @param {DrawingState} drawing The shown drawing, whose card was cleared. */
  const removeImportedSpecificRules = (drawing) => {
    if (!drawing.manualSpecificRules.some((/** @type {SpecificColorRule} */ rule) => isCardRow(rule, 't_color'))) return Promise.resolve(true);
    return commitSpecificRules((current) => withoutImportedRows(current, 't_color'), msg('Remove specific rules file'), { drawing });
  };
  // Delete settings takes back, inside its History step, the rows that name a
  // feature instance of a record whose drawing is turned off (R2): no Result
  // draws what they color. They are written at once, as History restores
  // them, from nothing the shown figure holds (REVIEW-1 B1): the rows, and
  // the Legend records of the rows only the removed rules drew, by their ids
  // (`retiredRuleRows`, as a rule commit finds them; a rule row's id is its
  // selector, so no kept row moves). The Legend owner retires them as a rule
  // commit does (`moveLegendRecords`, V7). So a Save, an Undo or a Redo finds
  // the whole change.
  /**
   * @param {DrawingState} drawing The drawing of the turned-off records.
   * @param {(rules: SpecificColorRule[]) => SpecificColorRule[]} keep The rows that stay.
   */
  const takeBackRuleRows = (drawing, keep) => {
    /** @type {SpecificColorRule[]} */
    const before = [...drawing.manualSpecificRules];
    const kept = keep(before);
    const entries = drawing.legendEntries.value;
    const gone = retiredRuleRows(before, kept, displayedRuleFills(state, drawing), NO_ROW_MOVES);
    replaceColorRules(drawing.slices.colorRules, kept);
    moveLegendRecords(drawing, entries, NO_ROW_MOVES, { removed: gone });
  };

  const applySpecificRulePreset = async () => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    if (specificRulePresetLoading.value) return;
    const presetId = selectedSpecificPreset.value;
    if (!presetId) return;
    const preset = specificRulePresets.find((/** @type {SpecificRulePreset} */ entry) => entry.id === presetId);
    if (!preset) {
      showNotice(PRESET_UNAVAILABLE_NOTICE);
      return;
    }

    specificRulePresetLoading.value = true;
    // The preset takes its place in the write line when it is chosen.
    return queueRuleWrite(async () => {
      const presetContext = snapshotRuleInputs();
      const previousError = state.errorLog.value;
      try {
        const rules = preset.rules.map((/** @type {SpecificRulePreset['rules'][number]} */ rule) => ({ ...rule }));
        return await noticeWhenUnseen(drawing, () => rules, null, (build) => runSpecificRuleWrite(drawing, build, msg('Apply specific color preset'), {
          isCurrent: () => selectedSpecificPreset.value === presetId,
          afterCommit: () => {
            if (presetId === 'cog') {
              editDefaultColors(drawing, { CDS: '#cccccc' });
              drawing.adv.legend_box_size = 12;
              drawing.adv.legend_font_size = 12;
            }
          }
        }));
      } catch (e) {
        if (selectedSpecificPreset.value !== presetId || !isRuleInputCurrent(presetContext)
          || state.errorLog.value !== previousError) return;
        const error = normalizeUserFacingError(e, { operation: 'evaluateRules', stage: 'resource-staging' });
        state.errorLog.value = error;
        ruleFailure.value = { error, snapshot: presetContext, presetId, retry: applySpecificRulePreset };
      } finally {
        specificRulePresetLoading.value = false;
      }
    });
  };

  const addFeature = () => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    if (newFeatureToAdd.value && !drawing.adv.features.includes(newFeatureToAdd.value)) {
      drawing.adv.features.push(newFeatureToAdd.value);
      if (!drawing.adv.feature_shapes || typeof drawing.adv.feature_shapes !== 'object') {
        drawing.adv.feature_shapes = {};
      }
      if (!Object.prototype.hasOwnProperty.call(drawing.adv.feature_shapes, newFeatureToAdd.value)) {
        drawing.adv.feature_shapes[newFeatureToAdd.value] = defaultFeatureRendering(newFeatureToAdd.value);
      }
    }
  };

  /** @param {string} featureType */
  const removeFeature = (featureType) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    const idx = drawing.adv.features.indexOf(featureType);
    if (idx >= 0) {
      drawing.adv.features.splice(idx, 1);
    }
  };

  /** @param {string} featureType */
  const getFeatureShape = (featureType) => {
    const drawing = state.activeDrawing();
    if (!drawing.adv.feature_shapes || typeof drawing.adv.feature_shapes !== 'object') {
      return defaultFeatureRendering(featureType);
    }
    return hasOwnEntry(drawing.adv.feature_shapes, featureType)
      ? normalizeFeatureRendering(drawing.adv.feature_shapes[featureType])
      : defaultFeatureRendering(featureType);
  };

  /** @param {string} featureType @param {string} shape */
  const setFeatureShape = (featureType, shape) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    if (!drawing.adv.feature_shapes || typeof drawing.adv.feature_shapes !== 'object') {
      drawing.adv.feature_shapes = {};
    }
    drawing.adv.feature_shapes[featureType] = normalizeFeatureRendering(shape);
  };

  /** @param {ColorFeature} feat */
  const getFeatureColor = (feat) => {
    const drawing = state.activeDrawing();
    const override = getFeatureOverride(drawing.featureColorOverrides, feat);
    if (override) {
      return resolveColorToHex(typeof override === 'string' ? override : override.color);
    }
    return resolveColorToHex(appliedFeatureColorOf(state, feat.type)) || '#cccccc';
  };

  /** @param {ColorFeature} feat */
  const getFeatureColorValue = (feat) => {
    const drawing = state.activeDrawing();
    const override = getFeatureOverride(drawing.featureColorOverrides, feat);
    if (!override) return null;
    return typeof override === 'string' ? override : override.color;
  };

  // A feature that has a stable hash can take a single-feature color rule. The
  // rule a color edit writes is Python's (`groupColorRules`): it names the
  // feature instance, which Python composes from the catalog identity
  // (PD-OI-069 revision 2). This stable-hash condition only prepares the rule
  // matches a color action reads before it commits.
  /** @param {ColorFeature} feat */
  const getFeatureQualifier = (feat) => {
    const colorRuleHash = getFeatureColorRuleHash(feat);
    return colorRuleHash ? { qual: 'hash', val: colorRuleHash } : null;
  };

  // The label texts Python's rule synthesis may name for each feature: the shown label and the feature's own.
  /** @param {readonly ColorFeature[]} features */
  const labelsOf = (features) => features.map((feature) => [getDisplayedFeatureLabel(feature), getIndividualFeatureLabel(feature)]);

  // OV-244: the next table of a color edit is Python's. A group takes exact
  // rules on the feature type and its product, gene, or a label text the
  // features show, matching no unselected feature, and `hash` rules for the
  // rest (Owner R-07); `scope` "features" gives each feature its `hash` rule,
  // and "reset" takes back the `hash` rules that name the features, each
  // feature that another rule still colors taking `color` unless it is empty.
  // An edit that joins the listed row of key `joins` puts its rules before
  // that row's first rule, so the row keeps its place (OV-2193).
  /**
   * @param {readonly ColorFeature[]} features
   * @param {string} color
   * @param {string} caption
   * @param {import('../rule-matching.js').GroupColorEdit['scope']} scope
   * @param {PythonLegendKey | null} [joins]
   * @returns {SpecificRuleBuild}
   */
  const groupColorRules = (features, color, caption, scope, joins = null) => async (current, _revise, drawnFeatures, legendRows) => {
    const joined = joins === null ? null : joinedLegendRow(legendRowRules(joins, legendRows()), current, []);
    const { table, legend } = await synthesizeGroupRules({
      scope, features, labels: labelsOf(features), color, caption, joins: joined, drawn: drawnFeatures()
    }, current);
    return { rules: synthesizedRuleTable(table, current), legend };
  };

  // The revision of rules in their rows (the Legend editor's rename, "All" in
  // the popup, the popup's "rule" scope): `rows` take `patch`, each in its row.
  // When they join the listed row of key `joins`, Python moves the rules the
  // revision writes (the revised rows, and a type's copy of a `*` rule) that
  // stand before that row's first rule just before it, so the joined row keeps
  // its place, unless that changes the rule that colors a feature (OV-2193). Python
  // answers every join, also one that moves no rule, and every revision that
  // does not keep its rows whole (`revisesWholeRuleRows`), so a row it splits or
  // re-keys goes where Generate draws it (OV-2264). `features` (D-66): the features of the rows the edit is for that
  // no rule draws (a type's palette row merged into the row); Python writes their rules in the same answer, in
  // `patch`, so a recolored merged row stays one row.
  /**
   * @param {readonly Partial<SpecificColorRule>[]} rows
   * @param {{ cap: string, color: string }} patch
   * @param {PythonLegendKey | null} joins
   * @param {boolean} [keepsColors] The edit keeps the row's color (a rename): each rule takes only the caption and
   *   keeps its own color, so a rule of the type color value stays one (OV-3806). Rules Python writes for a revision
   *   that splits rows take `patch.color`.
   * @param {readonly PythonLegendKey[]} [keys] The Legend rows `rows` draw that the edit is for: a named rule for every
   *   type of the type color value keeps its other types' rows, and a copy for the types of these rows takes `patch`
   *   (`reviseLegendRowRules`, Q5 (i)); a join too (D-23). The rule scope has none.
   * @param {readonly ColorFeature[]} [features]
   * @returns {SpecificRuleBuild}
   */
  const reviseColorRules = (rows, patch, joins, keepsColors = false, keys = [], features = []) => async (current, revise, drawnFeatures, legendRows) => {
    const own = keepsColors ? { cap: patch.cap } : patch;
    const next = reviseLegendRowRules(current, rows, keys, legendRows, own, revise);
    const joined = joins === null ? null
      : joinedLegendRow(legendRowRules(joins, legendRows()), next, next.filter((rule) => !current.includes(rule)));
    if (!joined && !features.length && revisesWholeRuleRows(current, next, rows, ruleFillsOf(legendRows()))) return next;
    const { table, legend } = await synthesizeGroupRules({
      scope: 'group', features, labels: labelsOf(features), color: patch.color, caption: patch.cap, joins: joined, drawn: drawnFeatures()
    }, next);
    return { rules: synthesizedRuleTable(table, next), legend };
  };

  /** @param {DrawingState} drawing @param {ColorFeature[] | null | undefined} features */
  const refreshFeatureOverrides = (drawing, features) => {
    const ruleMatches = ruleMatcher(drawing.manualSpecificRules);
    if (!features || features.length === 0 || !ruleMatches.ready(features)) return;
    // Edits stored under a legacy feature key move to the feature's key first.
    const fills = { ...drawing.featureColorOverrides };
    if (migrateLegacyFeatureOverrides(fills, features).migrated > 0) replaceFeatureFills(drawing.slices.paint, fills);

    // A rule of the type color value keeps no fill record: its feature's fill
    // is its type's at each draw, which the rule gives (a record holds a paint).
    for (const feat of features) {
      const rule = ruleMatches.first(feat);
      const key = featureOverrideKey(feat);
      if (key) setFeatureFill(drawing.slices.paint, key, rule && !isTypeColorValue(rule.color) ? { color: rule.color, caption: rule.cap } : null);
    }
  };

  /** @param {ColorFeature} feat */
  const findMatchingRegexRule = (feat) => {
    const drawing = state.activeDrawing();
    return ruleMatcher(drawing.manualSpecificRules.filter((/** @type {SpecificColorRule} */ rule) => !isHashSpecificRule(rule))).first(feat);
  };

  /** @param {Partial<SpecificColorRule> | null | undefined} rule */
  const countFeaturesMatchingRule = (rule) => {
    if (!rule || isHashSpecificRule(rule)) return 0;

    let count = 0;
    for (const feat of extractedFeatures.value) {
      if (rule.feat !== '*' && feat.type !== rule.feat) continue;

      if (ruleMatchesFeature(feat, rule)) count++;
    }
    return count;
  };

  /** @param {ColorFeature} currentFeat @param {string | null} [label] */
  const findFeaturesWithSameIndividualLabel = (currentFeat, label = null) => {
    const targetLabel = normalizeCaption(label || getIndividualFeatureLabel(currentFeat));
    if (!targetLabel) return [];

    return /** @type {ColorFeature[]} */ (extractedFeatures.value).filter((f) => {
      if (f.svg_id === currentFeat.svg_id) return false;
      return captionMatches(getIndividualFeatureLabel(f), targetLabel);
    });
  };

  /** @param {ColorFeature} currentFeat @param {string | null} [label] */
  const findFeaturesWithSameDisplayedLabel = (currentFeat, label = null) => {
    const entryIndex = indexEditableLabels();
    const targetLabel = normalizeCaption(label || getDisplayedFeatureLabel(currentFeat, entryIndex));
    if (!targetLabel) return [];

    return /** @type {ColorFeature[]} */ (extractedFeatures.value).filter((f) => {
      if (f.svg_id === currentFeat.svg_id) return false;
      return captionMatches(getDisplayedFeatureLabel(f, entryIndex), targetLabel);
    });
  };

  /** @param {ColorFeature} _currentFeat @param {string} caption */
  const findExistingColorForCaption = (_currentFeat, caption) => {
    const drawing = state.activeDrawing();
    const targetCaption = normalizeCaption(caption);
    if (!targetCaption) return null;

    for (const rule of drawing.manualSpecificRules) {
      if (captionMatches(rule.cap, targetCaption) && isHashSpecificRule(rule)) {
        return { rule, color: rule.color };
      }
    }

    for (const rule of drawing.manualSpecificRules) {
      if (captionMatches(rule.cap, targetCaption) && String(rule.qual || '').toLowerCase() !== 'hash') {
        return { rule, color: rule.color };
      }
    }

    return null;
  };

  return {
    specificRulePattern: patternDrafts.text,
    specificRulePatternDraft: patternDrafts.get,
    specificRulePatternFieldId: patternDrafts.fieldId,
    editSpecificRulePattern, retrySpecificRulePattern, revertSpecificRulePattern,
    suspendSpecificRulePatternDrafts: patternDrafts.suspend,
    clearSpecificRulePatternDrafts: patternDrafts.clear,
    captureSpecificRulePatternDrafts: patternDrafts.capture,
    restoreSpecificRulePatternDrafts: patternDrafts.restore,
    canRetrySpecificRuleFailure, canEditSpecificRuleFailure, retrySpecificRuleFailure, editSpecificRuleFailure,
    addCustomColor,
    addFeature,
    removeFeature,
    getFeatureShape,
    setFeatureShape,
    addPriorityRule,
    setLabelFilterMode,
    setBlacklistText,
    addWhitelistRule,
    setWhitelistRuleField,
    removeWhitelistRule,
    removePriorityRule,
    addSpecificRule,
    applySpecificRulePreset,
    clearAllSpecificRules: () => {
      const drawing = state.activeDrawing();
      return commitPrepared(drawing, () => [], msg('Clear specific color rules'));
    },
    commitSpecificRules,
    /** Whether a rule table write is waiting or being matched (OIC-030). */
    ruleWritePending: () => writesOnLine.value > 0,
    importSpecificRules,
    removeImportedSpecificRules,
    takeBackRuleRows,
    followRestoredRules,
    countFeaturesMatchingRule,
    downloadSpecificRulesTsv,
    findExistingColorForCaption,
    findFeaturesWithSameDisplayedLabel,
    findFeaturesWithSameIndividualLabel,
    findMatchingRegexRule,
    getFeatureColor,
    getFeatureColorValue,
    getDisplayedFeatureLabel,
    effectiveLegendCaptions,
    getEffectiveLegendCaption,
    getIndividualFeatureLabel,
    getFeatureQualifier,
    getLegendRowRules,
    otherLegendRowType: otherLegendRowTypeOf(state),
    groupColorRules,
    reviseColorRules,
    /** @param {number} index */
    moveSpecificRuleDown: (index) => {
      const drawing = state.activeDrawing();
      return moveSpecificRule(drawing, index, 1);
    },
    /** @param {number} index */
    moveSpecificRuleUp: (index) => {
      const drawing = state.activeDrawing();
      return moveSpecificRule(drawing, index, -1);
    },
    runWithRuleMatches,
    /** @param {number} index */
    removeSpecificRule: (index) => {
      const drawing = state.activeDrawing();
      const row = drawing.manualSpecificRules[index];
      return commitPrepared(drawing, (current) => (current.includes(row) ? current.filter(rule => rule !== row) : null),
        msg('Remove specific color rule'));
    },
    setSpecificRuleField
  };
};
