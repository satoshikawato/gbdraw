// @ts-check
/** @import { DefaultColorChange, DrawingState, LegendRenameRequest, WebState } from '../../state.js' */
/** @import { KeptLegendRow, LegendCaption, LegendRow } from '../../services/drawing/paint.js' */
/** @import { PythonLegendKey, PythonLegendRow, RenderedFeatureId, RowStroke, StrokeFieldsSet } from '../../services/legend-svg.js' */
/** @import { LegendRowName } from '../../services/legend-row-names.js' */
/** @import { ColorRuleGroupIdentity, FeatureTypeColors, LegendGroupPick, RuleLegendIntent, SpecificColorRule, SpecificRuleBuild } from '../../services/specific-color-rules.js' */
/** @import { DrawnTrack } from '../../services/track-legend-rows.js' */
/** @typedef {import('../rule-matching.js').GroupColorEdit['scope']} RuleSynthesisScope */
import { displayedLegendRowColors, editLegendRow, LIVE_EDIT_DOMAINS, namedLegendCaption } from '../candidate-render.js';
import { draftLegendRows } from '../../services/legend-draft-rows.js';
import { reportRuleRunFailure } from '../rule-matching.js';
import { isHashSpecificRule, ruleMatcher, ruleMatchesFeature } from '../../services/rule-matchers.js';
import { appliedFeatureColorOf, appliedFeatureColors, appliedRuleFill, isTypeColorValue, resolveColorToHex } from '../../utils/color-utils.js';
import { TYPE_COLOR_VALUE } from '../../contracts/schema.generated.js';
import { getFeatureColorRuleHash, getFeatureHashCandidates } from '../../services/feature-utils.js';
import { exactRegexValue, literalPatternText, namedFeatureInstance } from '../../services/feature-selector.js';
import {
  drawnLegendRowStroke,
  featuresOfLegendRows,
  drawnLegendRowKey,
  legendRowKeys,
  legendRowsFeatureStrokes,
  legendStrokeRowKey,
  savedRowStroke,
  strokeFieldsSet,
  styledLegendCaptions
} from '../../services/legend-svg.js';
import {
  fillRecordOf,
  legendEntryKey,
  renameListedLegendRow,
  replaceDormantLegendRows,
  replaceLegendRows,
  setFeatureStroke,
  setLegendColor,
  setLegendStroke
} from '../../services/drawing/paint.js';
import { displayedLegendRowContext, featureTypeJoinableGroups, featureTypeLegendGroups } from '../../services/feature-visibility.js';
import {
  colorRuleGroupTakes, drawnFeatureRowKeys, drawsAsTypeColor, joinedGroupColor, joinedRuleColor,
  legendEditRows, legendGroupOf, otherFeatureRowKey, reviseLegendRowRules, writtenLegendCaption
} from '../../services/specific-color-rules.js';
import { drawnBlockStrokeElement, featureStrokeElements } from '../../services/feature-dom.js';
import { pythonDrawnAttribute } from '../../services/result-paint-bases.js';
import {
  featureOverrideKey,
  getFeatureOverride
} from '../../services/feature-override-identity.js';
import { normalizeStrokeWidth, storedOriginalStroke } from '../../services/style-overrides.js';
import { msg } from '../../utils/i18n.js';
import { normalizeCaughtError, retryCanSucceed } from '../../utils/error-normalization.js';

// R13: the rule owner's lookups and commit of specific-color rules, each a
// function port this owner declares.
/**
 * A Legend row a rule commit draws, named by the name its write gives the rules
 * it writes (the row is the first of them the commit draws, by its rule's row
 * id), and where it goes: with `replaces`, in the place of the
 * row of key `at`, which it replaces with every record stored under that key
 * (a whole row renamed, OV-158); else right after the row of key `at` (a row
 * split off by Keep both, D-29). Without one, a row goes where Python's
 * answer puts it (`legendRowsInOrder`), else where the commit adds it.
 * @typedef {{ name: string, at: PythonLegendKey, replaces?: boolean }} LegendPlacement
 */
/**
 * What a rule write of this owner passes: the drawing of the action, the Legend
 * rows it replaces, where its new row goes, what runs once it commits, and that
 * it joins its caller's open History step.
 * @typedef {object} CommitRuleOptions
 * @property {DrawingState} [drawing]
 * @property {{ caption: PythonLegendKey }[]} [previousLegendIntents]
 * @property {LegendPlacement | null} [legendPlacement]
 * @property {(intents: RuleLegendIntent[]) => void} [afterCommit]
 * @property {boolean} [joinsOpenStep]
 * @property {PythonLegendKey} [joinedRow] The key of the Legend row a join the user chose joins (D-105, D-110): the
 *   rows the write writes take its Legend-only records.
 */
/**
 * The rule owner's one write of the rule table: how the next table follows from the table at the write's turn.
 * @typedef {(build: SpecificRuleBuild, label?: string, options?: CommitRuleOptions) => Promise<unknown>} CommitSpecificRulesPort
 */
/**
 * The number of features a rule matches (none for a `hash` rule).
 * @typedef {(rule: ColorRule) => number} CountFeaturesMatchingRulePort
 */
/**
 * The rule that gives a caption its color, a `hash` rule first, else null.
 * @typedef {(feature: ColorFeature, caption: string) => { rule: SpecificColorRule, color: string } | null} FindExistingColorForCaptionPort
 */
/**
 * The other features that show the displayed label `label` (default: the feature's own).
 * @typedef {(feature: ColorFeature, label?: string | null) => ColorFeature[]} FindFeaturesWithSameDisplayedLabelPort
 */
/**
 * The other features whose annotation label is `label` (default: the feature's own).
 * @typedef {(feature: ColorFeature, label?: string | null) => ColorFeature[]} FindFeaturesWithSameIndividualLabelPort
 */
/**
 * The other features drawn in the Legend rows of `rows`: a key, or the keys a merged Legend row stands for
 * (`legendRowKeys`), read in one pass; default (or an empty key): the feature's row.
 */
/**
 * The first rule other than a `hash` rule that matches the feature, or null.
 * @typedef {(feature: ColorFeature) => ColorRule | null} FindMatchingRegexRulePort
 */
/**
 * The label the feature shows: its edited label text, else its annotation label.
 * @typedef {(feature: ColorFeature) => string} GetDisplayedFeatureLabelPort
 */
/**
 * The rule owner's reader of a feature's Legend row, by the row's key (never a name to write),
 * read for a pass over many features.
 * @typedef {() => (feature: ColorFeature) => PythonLegendKey} EffectiveLegendCaptionsPort
 */
/**
 * The feature's annotation label: its product, gene or locus tag, else its type and range.
 * @typedef {(feature: ColorFeature) => string} GetIndividualFeatureLabelPort
 */
/**
 * The `hash` qualifier a single-feature rule names the feature by, or null without a stable hash.
 * @typedef {(feature: ColorFeature) => { qual: string, val: string } | null} GetFeatureQualifierPort
 */
/**
 * The rules the Legend row of key `key` draws.
 * @typedef {(drawing: DrawingState, key: PythonLegendKey) => ColorRule[]} GetLegendRowRulesPort
 */
/**
 * The drawn type whose "other" row `key` is: the row the drawing names for the type's features of no rule
 * beside a used captioned rule of the type (`featureLegendRows`); null for any other row.
 * @typedef {(key: PythonLegendKey) => string | null} OtherLegendRowTypePort
 */
/**
 * The next rule table of a color edit: Python's rules for coloring exactly `features` (OV-244), before the
 * first rule of the listed row of key `joins` that the edit joins (OV-2193).
 * @typedef {(features: readonly ColorFeature[], color: string, caption: string, scope: RuleSynthesisScope, joins?: PythonLegendKey | null) => SpecificRuleBuild} GroupColorRulesPort
 */
/**
 * The next rule table of a rename of a row's rules: `rows` take `patch`, each in its row, unless they join the
 * listed row of key `joins`, which keeps its place (OV-2193). `keepsColors`: the rename keeps the row's color, so each
 * rule keeps its own color (OV-3806). `keys`: the rows the edit is for, whose types a named rule for every type of the
 * type color value gives a rule of their own (Q5 (i)). `features`: the features of rows of the edit no rule draws, which
 * take rules in `patch` in the same answer (D-66).
 * @typedef {(rows: readonly ColorRule[], patch: { cap: string, color: string }, joins: PythonLegendKey | null,
 *   keepsColors?: boolean, keys?: readonly PythonLegendKey[], features?: readonly ColorFeature[]) => SpecificRuleBuild} ReviseColorRulesPort
 */
/**
 * Runs an action once the color rule matches of `rules` are prepared: the rule owner prepares the rules it builds.
 * @typedef {(rules: readonly ColorRule[], commit: () => unknown) => unknown} RunWithRuleMatchesPort
 */

/**
 * The palette owner's user default color of a key (D-15): its Default colors
 * value when it differs from the selected palette's color, else null.
 * @typedef {(drawing: DrawingState, key: string) => string | null} ReadUserDefaultColorPort
 */
/**
 * The palette owner's write of a key's default color, applied as an edit in
 * the Default colors list is (D-15).
 * @typedef {(drawing: DrawingState, key: string, color: string) => void} SetDefaultColorPort
 */

/** @typedef {import('../../services/feature-utils.js').ColorFeature} ColorFeature */
/**
 * A feature, or the feature popup's state that holds it as `feat`.
 * @typedef {ColorFeature & { feat?: ColorFeature | null }} ColorFeatureOrPopup
 */
/**
 * A color rule as the editor reads it (a draft rule may lack fields).
 * @typedef {Partial<SpecificColorRule>} ColorRule
 */

/**
 * What a rename collides with: a listed or deleted Legend row, or a color-rule
 * group that draws no row. `caption` and `color` are what a Merge adopts.
 * @typedef {object} RenameTarget
 * @property {PythonLegendKey | null} key The target row's key; null for a color rule's name that no row shows.
 * @property {string} caption The name a Merge adopts.
 * @property {string} color
 * @property {ReadonlySet<string | undefined>} types The feature types it draws.
 * @property {boolean} ruleOnly A color rule's name that no Legend row shows.
 */

/**
 * @typedef {object} FeatureColorActionsOptions
 * @property {Pick<WebState, 'activeDrawing' | 'appliedPaletteColors' | 'appliedPaletteName' | 'clickedFeature'
 *   | 'displayedResultMetadata' | 'errorLog' | 'extractedFeatures' | 'featureStyleScopeDialog' | 'legendRenameDialog'
 *   | 'originalLegendColors' | 'originalLegendOrder' | 'paletteDefinitions' | 'resetColorDialog' | 'sessionOperationAvailability' | 'svgContainer'
 *   | 'svgContent'>} state The app state members this owner and the helpers it passes `state` to read.
 * @property {((options: { domains: readonly string[] }) => unknown) | null} [showEditorIntent]
 *   The root's port of the editor intent onto the displayed Result (R1).
 * @property {CommitSpecificRulesPort} commitSpecificRules
 * @property {CountFeaturesMatchingRulePort} countFeaturesMatchingRule
 * @property {FindExistingColorForCaptionPort} findExistingColorForCaption
 * @property {FindFeaturesWithSameDisplayedLabelPort} findFeaturesWithSameDisplayedLabel
 * @property {FindFeaturesWithSameIndividualLabelPort} findFeaturesWithSameIndividualLabel
 * @property {FindMatchingRegexRulePort} findMatchingRegexRule
 * @property {GetDisplayedFeatureLabelPort} getDisplayedFeatureLabel
 * @property {EffectiveLegendCaptionsPort} effectiveLegendCaptions
 * @property {GetIndividualFeatureLabelPort} getIndividualFeatureLabel
 * @property {GetFeatureQualifierPort} getFeatureQualifier
 * @property {GetLegendRowRulesPort} getLegendRowRules
 * @property {OtherLegendRowTypePort} otherLegendRowType
 * @property {GroupColorRulesPort} groupColorRules
 * @property {ReviseColorRulesPort} reviseColorRules
 * @property {RunWithRuleMatchesPort} runWithRuleMatches
 * @property {(svg: Element, featureId: string) => Element[]} getFeatureElements The mounted elements of a feature.
 * @property {(svg: Element, featureId: string) => Element[]} getFeatureFillElements The mounted fill elements of a feature.
 * @property {(close: () => unknown) => void} [closeAfterDialogChoice]
 *   Runs a dialog's close at once, or once the History step of the dialog's
 *   choice in flight ends (D-12, OIC-028).
 * @property {(label: string, fn: () => unknown) => unknown} [runUndoableCheckpoint]
 *   History's checkpoint step (services/history.js): a step of its own, after the open step of a control settles.
 * @property {ReadUserDefaultColorPort} readUserDefaultColor
 * @property {SetDefaultColorPort} setDefaultColor
 * @property {ReadDrawnTracksPort} readDrawnTracks
 * @property {LegendRowIsNamedPort} [legendRowIsNamed]
 * @property {LegendRowNamePort} [legendRowName]
 * @property {FindLegendRowNamedPort} findLegendRowNamed
 * @property {KeepBothNamesPort} [keepBothNamesOf]
 * @property {LegendEntryNamePort} [legendEntryName]
 * @property {WriteLegendRowColorPort} writeLegendRowColor The Legend owner's writer of a row's own color: a type's
 *   default color releases the row's own color through it.
 */

/**
 * The Legend color of the rows of some keys (the Legend owner's `writeLegendRowColor`, D-35).
 * @typedef {(drawing: DrawingState, keys: readonly PythonLegendKey[], color: string, options?: { inherit?: readonly PythonLegendKey[] }) => void} WriteLegendRowColorPort
 */
/**
 * Whether `typed` names the Legend row that shows the key `caption`: its key, its name, or the name
 * the Legend draws for it (the Legend owner's reading of the displayed Result). Typing one of them
 * into the row's name field is no rename.
 * @typedef {(caption: string, typed: string) => boolean} LegendRowIsNamedPort
 */
/**
 * The name a caption stands for (the Legend owner's `legendRowName`): the name of the row it is the
 * key of, else the caption itself. A caption read as a row is written as this name (OV-640).
 * @typedef {(caption: string | null) => LegendRowName} LegendRowNamePort
 */

/**
 * The name of a row of the drawing's Legend lists (the Legend owner's `legendEntryName`).
 * @typedef {(entry: KeptLegendRow) => LegendRowName} LegendEntryNamePort
 */
/**
 * The key of the Legend row a typed name names (the Legend owner's `findLegendRowNamed`, PD-OI-061
 * scenario revision 5): by the name the Legend draws for it, else by its name, the row in `color`
 * first; null when no listed or deleted row has the name.
 * @typedef {(typed: string, color: string) => PythonLegendKey | null} FindLegendRowNamedPort
 */
/**
 * The names "Keep both" gives (the Legend owner's `keepBothNamesOf`, PD-OI-061 scenario revision 5):
 * the name the renamed row is drawn with, and the target row's drawn name after the rename when the
 * target is drawn and that name changes, else null. `renamedKey` is the row renamed in place; null
 * for features split off their row, which are placed right after `targetKey` (D-29) in `color`.
 * `restores`: Keep both restores the deleted target `deletedKey` first, as the two rows have one
 * swatch and so are one row (D-28). `rule`: the color rule whose name the rename takes when no row
 * has the name. `joinsTarget` (PD-OI-061 scenario revision 6): after Keep both the renamed row and
 * the target are one Legend item, as they have one name and one swatch.
 * @typedef {(rename: { name: string, renamedKey: PythonLegendKey | null, targetKey: PythonLegendKey | null, color: string,
 *   deletedKey?: PythonLegendKey | null, rule?: { name: string, color: string } | null }) => KeepBothNames} KeepBothNamesPort
 */
/**
 * @typedef {{ keepBothName: string, targetNameAfter: string | null, restores: boolean, joinsTarget: boolean }} KeepBothNames
 */
/**
 * The tracks of the request that drew the displayed Result (`drawnTracks`), which give a track's
 * Legend row its color (OV-484).
 * @typedef {() => readonly DrawnTrack[]} ReadDrawnTracksPort
 */

// Why the Legend Name Conflict dialog asks; a rule's name in the row's own color: its type (OV-649).
/** @param {{ name: string, ruleOnly: boolean, deleted: boolean, mergeAvailable: boolean, sameColor: boolean }} conflict */
const legendNameConflictReason = ({ name, ruleOnly, deleted, mergeAvailable, sameColor }) => {
  const named = `"${name}"`;
  if (ruleOnly) return `${named} is the name of a color rule ${sameColor ? 'for another feature type' : 'with another color'}.`;
  const row = deleted ? 'is a deleted Legend item' : 'already exists';
  if (!mergeAvailable) return `${named} ${row} and draws a different feature type, so the two cannot be merged.`;
  return deleted ? `${named} ${row}.` : `${named} ${row} with another color.`;
};

// Whether the user edited the popup's Legend name field since it last showed its row (its input handler marks it);
// a commit reads the mark once and clears it.
/** @param {import('../../services/feature-popup.js').FeaturePopup} popup @returns {boolean} */
const takeLegendNameEdit = (popup) => {
  const edited = popup.legendNameEdited === true;
  popup.legendNameEdited = false;
  return edited;
};

// V-OD27: a type's default row has one name, on the type's key. While no row
// of the type is listed (a captioned rule draws some of its features), the
// type's "other" row (`type`: the type whose "other" row `row` is, which the
// rule owner finds by the row's key) is that row: Python names it by the
// type's name (`apply_legend_row_edits`), so a rename of it names the type, a
// dormant entry until its row is drawn again, and the "other" row keeps no
// name of its own. The row's own key, its default caption, names neither. A
// rename of the type's own row drops the "other" row's own name (an older
// Session's) the same way. `keepDormant` takes the dormant renames when they
// change; returns the caption the listed row takes.
/**
 * @param {{ listed: readonly LegendRow[], dormant: readonly KeptLegendRow[] }} lists The drawing's rows.
 * @param {LegendRow} row @param {PythonLegendKey | null} type @param {string} name The typed name.
 * @param {(rows: readonly KeptLegendRow[]) => void} keepDormant
 * @returns {LegendCaption}
 */
const typeDefaultRowRename = ({ listed, dormant }, row, type, name, keepDormant) => {
  const key = legendEntryKey(row);
  const namesType = type !== null && !listed.some((entry) => legendEntryKey(entry) === type);
  const typeKey = namesType ? type : key;
  const unnamed = new Set([typeKey, otherFeatureRowKey(typeKey)]);
  const kept = dormant.filter((entry) => !unnamed.has(legendEntryKey(entry)));
  /** @type {KeptLegendRow[]} */
  const typeName = namesType && name !== key
    ? [{ caption: /** @type {LegendCaption} */ (name), originalCaption: typeKey, color: row.color, featureIds: [] }] : [];
  if (namesType || kept.length !== dormant.length) keepDormant([...kept, ...typeName]);
  return /** @type {LegendCaption} */ (namesType ? key : name);
};

// The choices of the dialogs whose answers this owner handles, as their buttons send them (`index.html`).
/**
 * The choices of the Legend rename dialog, titled Legend Name Conflict or Legend Name Scope (`chooseLegendRename`).
 * @typedef {'cancel' | 'single' | 'group' | 'merge' | 'keep-both' | 'rename'} LegendRenameChoice
 */
/**
 * The Color/Stroke Change Scope dialog's choices (`handleColorScopeChoice`, `handleStrokeScopeChoice`).
 * @typedef {'cancel' | 'single' | 'rule' | 'caption' | 'displayLabel' | 'annotationLabel' | 'useExisting'}
 *   FeatureStyleScopeChoice
 */
/**
 * The Reset Fill Color dialog's choices (`handleResetColorChoice`).
 * @typedef {'cancel' | 'all' | 'this_with_legend' | 'this'} ResetColorChoice
 */

// A rename "for all its features" of a row with rules revises those rules in their rows (`reviseColorRules`).
/** @param {Pick<LegendRenameRequest, 'sourceScope'>} request @param {readonly unknown[]} sourceRules */
const revisesRowRules = (request, sourceRules) => request.sourceScope === 'group' && sourceRules.length > 0;

// The keys of the rows a merged row stands for that no rule draws, by each row's rules, wherever it is: the shown row
// too, when it is a type's row that a rule row of its name and swatch merged into (a Legend order edit lists it first)
// (D-43, D-66, OV-4520).
/**
 * @param {ReadonlyArray<{ key: PythonLegendKey, rules: readonly unknown[] }>} rows The shown row and the rows merged
 *   into it (`legendRowDrawers`). @returns {PythonLegendKey[]}
 */
const ruleLessMembers = (rows) => rows.filter((row) => row.rules.length === 0).map((row) => row.key);

// The features a Legend-tab rename of a row takes: those of every row it stands for (`legendRowDrawers`, D-43). A type's
// "other" row, which the drawing names, takes none (D-23: its rename is a name change only and writes no rule), unless
// it stands for a row a rule draws: a Legend order edit that lists it first makes it the shown row of a rule row of its
// name and swatch, and that merged row's rename writes every member, as with the rule row shown (OV-4600, OV-4601).
/**
 * @template F
 * @param {ReadonlyArray<{ key: PythonLegendKey, rules: readonly unknown[] }>} rows The row's drawers (`legendRowDrawers`).
 * @param {boolean} otherRow Whether the shown row is a type's "other" row (`otherLegendRowType`).
 * @param {(keys: readonly PythonLegendKey[]) => F[]} featuresOf The features of rows (`legendRowFeatures`). @returns {F[]}
 */
const renamedRowFeatures = (rows, otherRow, featuresOf) => (
  otherRow && rows.every((row) => row.rules.length === 0) ? [] : featuresOf(rows.map((row) => row.key)));

// OV-4520 (D-43): a merged row's rename for all its features names every row the shown row stands for
// (`legendRowDrawers`), not only those its rules draw: the edit of a merged row writes every member (receipt), also a
// rename that joins another row. Each row no rule draws (a type's palette row, `ruleLessMembers`) takes `name` as its
// row name in the rule commit's step, so the rows of one name and one swatch stay one row. A listed member (the shown
// row) is renamed in its place, as its own rename does (`renameLegendRow`): it keeps its key and takes the name, and a
// type's default row is named on the type's key (`typeDefaultRowRename`, V-OD27). Another member is not listed (the
// shown row stands for it): its name waits on its key as a dormant row, which Python's row names and the live rename
// draw (OV-120). It holds no Legend color of its own: the row's color records stay on its key. Returns the writes, which
// its caller makes: each listed row's new record, and the drawing's dormant rows when they change (else null).
/**
 * @param {DrawingState} drawing @param {readonly PythonLegendKey[]} keys The rows to name. @param {string} name
 * @param {OtherLegendRowTypePort} typeOf The type an "other" row names (`otherLegendRowType`).
 * @returns {{ listed: Array<{ row: LegendRow, record: { caption: LegendCaption, originalCaption: PythonLegendKey } }>,
 *   dormant: KeptLegendRow[] | null }}
 */
const legendRowNaming = (drawing, keys, name, typeOf) => {
  const listedRows = drawing.legendEntries.value;
  /** @type {KeptLegendRow[] | null} */
  let dormant = null;
  const keep = (/** @type {readonly KeptLegendRow[]} */ rows) => { dormant = [...rows]; };
  const listed = keys.flatMap((key) => listedRows.filter((row) => legendEntryKey(row) === key).map((row) => ({ row, record: {
    caption: typeDefaultRowRename({ listed: listedRows, dormant: dormant ?? drawing.dormantLegendEntries.value }, row,
      /** @type {PythonLegendKey | null} */ (typeOf(key)), name, keep), originalCaption: key } })));
  const unlisted = new Set(keys.filter((key) => !listed.some((each) => each.record.originalCaption === key)));
  if (!unlisted.size) return { listed, dormant };
  /** @type {KeptLegendRow[]} */
  const named = [...unlisted].map((key) => ({ caption: /** @type {LegendCaption} */ (name), originalCaption: key, featureIds: [] }));
  return { listed, dormant: [...(dormant ?? drawing.dormantLegendEntries.value).filter((row) => !unlisted.has(legendEntryKey(row))), ...named] };
};

// Whether a drawn element's stroke attribute is the given one (null: none set).
/** @param {Element | null | undefined} element @param {string | null} color */
const strokeColorAttributeMatches = (element, color) => {
  const current = element?.getAttribute?.('stroke');
  return color === null ? current === null : colorsMatch(current, color);
};

/** @param {Element | null | undefined} element @param {number | null} width */
const strokeWidthAttributeMatches = (element, width) => {
  const current = element?.getAttribute?.('stroke-width');
  if (width === null) return current === null;
  const currentNumeric = Number(current);
  return Number.isFinite(currentNumeric) && currentNumeric === Number(width);
};

// OV-4133: a Legend Name Conflict choice whose rule commit is refused closes the dialog, as
// Cancel does (`closeDialog` restores the name field), and the refusal goes on to the caller,
// whose `colorAction` shows it in the Rule error banner; a refused commit changed nothing. A
// failure the same choice can get past on a retry (`retryCanSucceed`: the runtime failed, not
// the request) leaves the dialog open and ready, so the user can choose again or cancel.
/**
 * @template T
 * @template {string} C The dialog's choices.
 * @param {(drawing: DrawingState, choice: C) => Promise<T>} choose
 * @param {(drawing: DrawingState, options: { restoreInput: boolean }) => unknown} closeDialog
 * @returns {(drawing: DrawingState, choice: C) => Promise<T>}
 */
const closingDialogOnRefusal = (choose, closeDialog) => async (drawing, choice) => {
  try {
    return await choose(drawing, choice);
  } catch (error) {
    if (!retryCanSucceed(normalizeCaughtError(error))) closeDialog(drawing, { restoreInput: true });
    throw error;
  }
};

// The colors of a Legend rename: `color`, the row's color after it (its live row's and the Legend's); whether it
// keeps the row's color; and `written`, the color the rules it writes take. A rename that keeps the row's color keeps
// each feature's own color (OV-3806), in every branch of the rename: the row's rules take the new name only
// (`keepsColor`), and rules written for its features (a feature alone in its row, "This feature only", a split) take
// the type color value where each of those features follows it now: the rule that colors it is of that value, or no
// rule and no fill record colors it and it draws its type's color (a type's default row). Otherwise they take the
// hex the row shows. A rename without features reads its row's rules. A Merge into a row of another color recolors,
// in the color a join into that row writes (`joinedGroupColor`, OV-3808): the type color value where a rule of that
// value draws the row for the features' type, else the row's hex. Reads prepared rule matches (the rename runs once
// they are).
/**
 * @param {Pick<LegendRenameRequest, 'finalCaption' | 'finalColor' | 'currentColor'>} request
 * @param {{ drawing: Pick<DrawingState, 'manualSpecificRules' | 'featureColorOverrides'>, features: readonly ColorFeature[],
 *   sourceRules: readonly Partial<SpecificColorRule>[], palette: FeatureTypeColors, typeColorOf: (type: string | undefined) => string | undefined }} written
 *   The features the rename writes rules for, the rules that draw the renamed row, the applied palette and type colors.
 * @returns {{ color: string, keepsColor: boolean, written: string }}
 */
const legendRenameColors = (request, { drawing, features, sourceRules, palette, typeColorOf }) => {
  const color = resolveColorToHex(request.finalColor || request.currentColor) || '#cccccc';
  const keepsColor = color.toLowerCase() === (resolveColorToHex(request.currentColor) || '#cccccc').toLowerCase();
  const matches = ruleMatcher(drawing.manualSpecificRules);
  const followed = features.length === 0 ? sourceRules.map((rule) => rule.color)
    : features.map((feature) => matches.first(feature)?.color
      ?? fillRecordOf(getFeatureOverride(drawing.featureColorOverrides, feature))?.color
      ?? (resolveColorToHex(typeColorOf(feature.type) ?? '')?.toLowerCase() === color.toLowerCase() ? TYPE_COLOR_VALUE : color));
  const followsType = keepsColor && followed.length > 0 && followed.every(isTypeColorValue);
  const types = new Set(features.map((feature) => feature.type));
  return { color, keepsColor, written: followsType ? TYPE_COLOR_VALUE : keepsColor ? color
    : joinedGroupColor(drawing.manualSpecificRules, { name: request.finalCaption ?? '', color }, types.size === 1 ? [...types][0] : undefined, palette) };
};

// What the Legend row the row of `key` is drawn in holds: `read` of each row it stands for (D-35, `legendRowKeys`),
// so an edit of a merged row (its features, its rules) reaches every row it merges (D-43).
/**
 * @template T
 * @param {SVGSVGElement | null | undefined} svg @param {PythonLegendKey} key @param {(key: PythonLegendKey) => readonly T[]} read
 * @returns {T[]}
 */
const ofLegendRow = (svg, key, read) => [...new Set(legendRowKeys(svg, key).flatMap((each) => read(each)))];

// The `hash` rule values that name a feature by its rendered ID, as rules
// older than source hashes did; Python matches none of them.
/** @param {ColorFeature} feature */
const renderedIdValues = (feature) => {
  const candidates = getFeatureHashCandidates(feature);
  const renderedId = candidates[candidates.length - 1] || '';
  return renderedId && renderedId !== getFeatureColorRuleHash(feature) ? [renderedId, exactRegexValue(renderedId)] : [];
};
// A `hash` rule targets a feature exactly when its value is one literal
// text (as written or as an exact pattern) that names the feature: its
// feature instance, which Python composes and matches whole (PD-OI-069
// revision 2; the rule's prepared match says whether it is this feature's),
// or its stable hash, which older rules name it by and which the other
// copies of the feature share.
// The rule is read once; the test runs per feature.
/** @param {ColorRule} rule @returns {(feature: ColorFeature) => boolean} */
const hashRuleExactTarget = (rule) => {
  if (!isHashSpecificRule(rule)) return () => false;
  const value = String(rule?.val || '').trim();
  const literal = literalPatternText(value);
  const ofType = (/** @type {ColorFeature} */ feature) => rule?.feat === feature?.type;
  if (namedFeatureInstance(rule)) return (feature) => ofType(feature) && ruleMatchesFeature(feature, rule) === true;
  return (feature) => {
    if (!ofType(feature)) return false;
    const hash = getFeatureColorRuleHash(feature);
    return (Boolean(hash) && literal === hash) || renderedIdValues(feature).includes(value);
  };
};
/** @param {ColorRule} rule @param {ColorFeature} feature */
const hashRuleTargetsFeatureExactly = (rule, feature) => hashRuleExactTarget(rule)(feature);
// Whether a rule targets one of `features` exactly.
/**
 * @param {readonly ColorFeature[]} features
 * @returns {(rule: ColorRule) => boolean}
 */
const targetsSomeFeatureExactly = (features) => (rule) => features.some(hashRuleExactTarget(rule));

// Without History (a test of this owner, a rename in its caller's step), a step's function runs alone.
/** @param {string} _label @param {() => unknown} fn */
const WITHOUT_HISTORY = (_label, fn) => fn();

/** @param {unknown} value */
const normalizeColor = (value) => String(value || '').trim().toLowerCase();
/** @param {unknown} left @param {unknown} right */
const colorsMatch = (left, right) => normalizeColor(left) === normalizeColor(right);
// A caption as the Result writes it, '' when blank (`writtenLegendCaption`): a typed name, a rename and the
// rows it names are checked and committed in that one reading (OV-4616, OV-4626).
const normalizeCaption = writtenLegendCaption;
/** @param {unknown} value */
const normalizeCaptionKey = (value) => normalizeCaption(value).toLowerCase();
/** @param {unknown} left @param {unknown} right */
const captionsMatch = (left, right) => normalizeCaptionKey(left) === normalizeCaptionKey(right);
// The listed row `row` when its name is `caption`, else null. Its name is the one the Legend owner reads for it
// (`nameOf`, `legendEntryName`: the displayed Result's name of its key first), never the name its entry stores, which
// differs on an "other" row that shows a type key's name.
/**
 * @param {LegendRow | null} row @param {string} caption @param {LegendEntryNamePort} nameOf
 * @returns {LegendRow | null}
 */
const rowNamed = (row, caption, nameOf) => (row && captionsMatch(nameOf(row), caption) ? row : null);
/** @param {Readonly<Record<string, unknown>> | null | undefined} object @param {string} key */
const hasOwn = (object, key) => Object.prototype.hasOwnProperty.call(object || {}, key);

// D-15: the features of `features` that a default color draws, none of them drawn by a per-feature edit: those no
// Specific color rule draws and those the rule that takes them draws in their type's color as features of no rule
// (`drawsAsTypeColor`).
/**
 * @template {{ type?: unknown }} Feature @param {DrawingState} drawing @param {ReadonlyArray<Feature>} features
 * @returns {{ byTypeColor: Feature[] }}
 */
const drawnByDefault = (drawing, features) => {
  const matches = ruleMatcher(drawing.manualSpecificRules);
  const unedited = features.filter((feature) => !getFeatureOverride(drawing.featureColorOverrides, feature));
  return { byTypeColor: unedited.filter((feature) => matches.matchesAny(feature) === false || drawsAsTypeColor(matches.firstIfKnown(feature))) };
};

// Whether `typed` names the renamed row itself other than by its key: its name or the name the Legend draws for it
// (`isNamed`, the Legend owner's `legendRowIsNamed`). Such a name is no rename; the row's key, typed, names a renamed
// row back (OV-1216).
/**
 * @param {LegendRowIsNamedPort} isNamed
 * @param {string} key The row's key. @param {string} name The row's name. @param {string} typed
 */
const namesRowItself = (isNamed, key, name, typed) => typed === name || (typed !== key && isNamed(key, typed));

// The types whose default colors draw a Legend row's drawers (`legendRowDrawers`), once each: the default colors its
// color edit sets.
/** @param {ReadonlyArray<{ type: string | null }>} rows @returns {string[]} */
const drawersDefaultColorTypes = (rows) => [...new Set(rows.flatMap((row) => (row.type === null ? [] : [row.type])))];

// A Legend row's stroke on `key` on each row it draws on in the displayed Result, as the executor lands it
// (`legendEditRows` with the key of every row the compile strokes, `strokedLegendRows`, and of every deleted row,
// D-73, D-77, OV-4670), with the row's key where the Result shows it (`legendStrokeRowKey`).
/**
 * @template {object} T
 * @param {ReadonlyMap<PythonLegendKey, PythonLegendRow>} pythonRows
 * @param {string} key
 * @param {{ strokeKeys: readonly string[], deletedKeys: readonly string[] }} landing
 * @param {T} stroke
 * @returns {(T & { rowKey: PythonLegendKey | null })[]}
 */
const landedRowStrokes = (pythonRows, key, { strokeKeys, deletedKeys }, stroke) => legendEditRows(pythonRows, [key, ...strokeKeys], deletedKeys)[0]
  .map((rowKey) => ({ ...stroke, rowKey: legendStrokeRowKey(pythonRows, rowKey) }));

// The rows the compile strokes, in its order (`styledLegendCaptions`): each key with a Legend stroke whose row is not
// deleted (`styledRow`), as candidate-render.js lists the strokes the executor lands together.
/**
 * @param {Pick<DrawingState, 'legendColorOverrides' | 'legendStrokeOverrides'>} drawing
 * @param {ReturnType<typeof draftLegendRows>} rows
 */
const strokedLegendRows = (drawing, rows) => [...styledLegendCaptions(Object.keys(drawing.legendColorOverrides), Object.keys(drawing.legendStrokeOverrides))]
  .flatMap((caption) => {
    const row = hasOwn(drawing.legendStrokeOverrides, caption) ? rows.styledRow(caption) : null;
    return row ? [{ caption, row }] : [];
  });

/** @param {FeatureColorActionsOptions} options */
export const createFeatureColorActions = ({
  state,
  showEditorIntent = null,
  // R13: the rule owner's lookups and commit of specific-color rules.
  commitSpecificRules, countFeaturesMatchingRule, findExistingColorForCaption, findFeaturesWithSameDisplayedLabel, findFeaturesWithSameIndividualLabel,
  findMatchingRegexRule, getDisplayedFeatureLabel, effectiveLegendCaptions, getIndividualFeatureLabel, getFeatureQualifier, getLegendRowRules, otherLegendRowType, groupColorRules, reviseColorRules, runWithRuleMatches,
  // R13: the mounted feature element lookups.
  getFeatureElements,
  getFeatureFillElements,
  closeAfterDialogChoice = (close) => { close(); },
  runUndoableCheckpoint = WITHOUT_HISTORY,
  // R13, D-15: the palette owner's user default colors.
  readUserDefaultColor,
  setDefaultColor,
  readDrawnTracks,
  legendRowIsNamed = (caption, typed) => caption === typed,
  legendRowName = (caption) => /** @type {LegendRowName} */ (String(caption ?? '')),
  legendEntryName = (entry) => legendRowName(entry.caption),
  findLegendRowNamed,
  keepBothNamesOf = ({ name }) => ({ keepBothName: name, targetNameAfter: null, restores: false, joinsTarget: false }),
  writeLegendRowColor
}) => {
  const {
    extractedFeatures,
    svgContainer,
    clickedFeature,
    featureStyleScopeDialog,
    resetColorDialog,
    legendRenameDialog,
    originalLegendOrder
  } = state;

  // This owner's rule writes are part of its caller's History step (a popup,
  // Features panel, or dialog action): they join it and keep its name.
  /** @type {CommitSpecificRulesPort} */
  const commitRuleWrite = (build, label, options) => commitSpecificRules(build, label, { ...options, joinsOpenStep: true });
  /** @param {ColorFeature} feature */
  const getEffectiveLegendCaption = (feature) => effectiveLegendCaptions()(feature);
  // The domains a Legend row rename shows: the row's structure, and the fill
  // and stroke an editor row takes under its new caption.
  const RENAMED_ROW_DOMAINS = [...LIVE_EDIT_DOMAINS.legendStructure, ...LIVE_EDIT_DOMAINS.legendFills, ...LIVE_EDIT_DOMAINS.strokes];

  // Runs `run` once the rules a color edit may add for the features in `args`,
  // the clicked feature and the scope dialog's feature (their hash and label
  // rules) are prepared with the saved ones.
  /**
   * @param {DrawingState} drawing
   * @param {readonly unknown[]} args
   * @param {() => unknown} run
   */
  const withTargetRules = (drawing, args, run) => {
    /** @type {Set<ColorFeature>} */
    const targets = new Set();
    // An argument that is not a feature (a color, a caption) has no `type`: it reads as undefined and adds nothing.
    /** @param {ColorFeature | null | undefined} feature */
    const add = (feature) => { if (feature?.type && feature?.svg_id) targets.add(feature); };
    args.forEach((arg) => Array.isArray(arg) ? arg.forEach(add) : add(/** @type {ColorFeature | null | undefined} */ (arg)));
    add(clickedFeature.value?.feat);
    add(featureStyleScopeDialog.feat);
    /** @type {ColorRule[]} */
    const candidates = [...drawing.manualSpecificRules];
    targets.forEach((feature) => {
      const hash = getFeatureQualifier(feature);
      if (hash) candidates.push({ feat: feature.type, ...hash });
    });
    return runWithRuleMatches(candidates, run);
  };

  // A color action also prepares the rules it may add (`withTargetRules`); a
  // stroke action reads only the saved rules (OV-198). A color request, a
  // popup Legend rename, and a fill reset prepare them only when they commit,
  // not to open their dialog, which reads the saved rules only (OV-225).
  /**
   * @template {unknown[]} Args
   * @param {(drawing: DrawingState, ...args: Args) => unknown} action
   * @param {{ targetRules?: boolean }} [options]
   * @returns {(...args: Args) => unknown}
   */
  const colorAction = (action, { targetRules = true } = {}) => (...args) => {
    const drawing = state.activeDrawing();
    const run = async () => action(drawing, ...args);
    const prepareTargets = () => (targetRules ? withTargetRules(drawing, args, run) : run());
    return reportRuleRunFailure(state, 'evaluateRules', () => runWithRuleMatches(drawing.manualSpecificRules, prepareTargets));
  };
  /**
   * @template {unknown[]} Args
   * @param {(drawing: DrawingState, ...args: Args) => unknown} action
   */
  const strokeAction = (action) => colorAction(action, { targetRules: false });


  // A stroke width as an override holds it, read as Load reads it.
  const normalizeStrokeWidthValue = normalizeStrokeWidth;

  /**
   * @param {ColorFeatureOrPopup | null | undefined} featureLike
   * @param {unknown} [fallbackSvgId]
   */
  const featureStrokeKey = (featureLike, fallbackSvgId = '') => {
    const feature = featureLike?.feat || featureLike;
    return featureOverrideKey(feature) || String(fallbackSvgId || '').trim();
  };

  /**
   * @param {DrawingState} drawing
   * @param {ColorFeatureOrPopup} featureLike
   * @param {{ strokeColor?: string | null, strokeWidth?: number | null, originalStrokeColor?: string | null, originalStrokeWidth?: string | number | null }} [overrides]
   */
  const recordFeatureStrokeOverride = (
    drawing, featureLike,
    { strokeColor = null, strokeWidth = null, originalStrokeColor = null, originalStrokeWidth = null } = {}
  ) => {
    const key = featureStrokeKey(featureLike, featureLike?.svg_id);
    if (!key) return;

    const existing = drawing.featureStrokeOverrides[key] || {};
    const next = { ...existing };
    // The stroke Python drew, in the form Load reads it (OV-3702).
    const drawn = storedOriginalStroke({ originalStrokeColor, originalStrokeWidth });
    if (!hasOwn(next, 'originalStrokeColor')) {
      next.originalStrokeColor = drawn.originalStrokeColor;
    }
    if (!hasOwn(next, 'originalStrokeWidth')) {
      next.originalStrokeWidth = drawn.originalStrokeWidth;
    }
    if (strokeColor !== null && strokeColor !== undefined && strokeColor !== '') {
      next.strokeColor = strokeColor;
    }
    const widthVal = normalizeStrokeWidthValue(strokeWidth);
    if (widthVal !== null) {
      next.strokeWidth = widthVal;
    }
    if (hasOwn(next, 'strokeColor') || hasOwn(next, 'strokeWidth')) {
      setFeatureStroke(drawing.slices.paint, key, next);
    }
  };

  /**
   * @param {DrawingState} drawing
   * @param {ColorFeatureOrPopup | null | undefined} featureLike
   * @param {unknown} [fallbackSvgId]
   */
  const clearFeatureStrokeOverride = (drawing, featureLike, fallbackSvgId = '') => {
    const key = featureStrokeKey(featureLike, fallbackSvgId);
    if (key) setFeatureStroke(drawing.slices.paint, key, null);
  };

  // The stroke Python drew on a feature's block (`drawnBlockStrokeElement`),
  // which a Session 46 stroke edit keeps.
  /** @param {Element[]} elements */
  const drawnFeatureStroke = (elements) => {
    const block = drawnBlockStrokeElement(elements) || elements[0] || null;
    return {
      originalStrokeColor: pythonDrawnAttribute(block, 'stroke'),
      originalStrokeWidth: pythonDrawnAttribute(block, 'stroke-width')
    };
  };

  // The part of its Legend rows' stroke a feature shows beside the fields its
  // own stroke edit `own` sets, by the executor's rule
  // (`legendRowsFeatureStrokes`, D-62): a row reaches the features in it, by
  // the row each feature is in (`legendStrokeRowKey` of the row the stroke
  // lands on, `legendEditRows`, D-73, D-77; `drawnFeatureRowKeys`; OV-123, OV-288),
  // the rows in the compile's order (`styledLegendCaptions`).
  // The stroked rows are the compile's (`draftLegendRows`): a deleted row
  // strokes nothing. Null when no row's stroke reaches it, also while the
  // feature's row is not known (opening the popup prepares its matches).
  /**
   * @param {DrawingState} drawing
   * @param {ColorFeature} feature
   * @param {string} svgId
   * @param {StrokeFieldsSet} own
   * @returns {RowStroke | null}
   */
  const legendRowStrokeOf = (drawing, feature, svgId, own) => {
    const id = /** @type {RenderedFeatureId} */ (svgId);
    const edit = getFeatureOverride(drawing.featureColorOverrides, feature);
    const namedCaption = normalizeCaption(namedLegendCaption(edit, drawing.manualSpecificRules));
    const context = displayedLegendRowContext(state, drawing);
    const { pythonRows } = context;
    const rows = draftLegendRows({
      legendEntries: drawing.legendEntries.value, deletedLegendEntries: drawing.deletedLegendEntries.value,
      dormantLegendEntries: drawing.dormantLegendEntries.value, originalLegendOrder: originalLegendOrder.value, pythonRows
    });
    const featureRows = [/** @type {const} */ ([id, drawnFeatureRowKeys(context, {
      editRowOf: () => editLegendRow(edit, drawing.manualSpecificRules)
    }).keyOf(feature)])];
    const ownStrokes = new Map([[id, own]]);
    const { reached } = legendRowsFeatureStrokes(strokedLegendRows(drawing, rows).flatMap(({ caption, row }, _at, stroked) => {
      return landedRowStrokes(pythonRows, row.targetCaption, { strokeKeys: stroked.map((each) => each.row.targetCaption), deletedKeys: rows.deletedKeys }, {
        reach: { listedIds: /** @type {RenderedFeatureId[]} */ (row.entry ? row.entry.featureIds : []), namedIds: caption === namedCaption ? [id] : [], ownStrokes },
        stroke: savedRowStroke(drawing.legendStrokeOverrides[caption]),
        featureRows
      });
    }));
    return reached.find(({ renderedId }) => renderedId === id) ?? null;
  };

  // The listed row of a key (a feature's Legend item is its row's key).
  /** @param {DrawingState} drawing @param {unknown} key @returns {LegendRow | null} */
  const findLegendRow = (drawing, key) => {
    const text = normalizeCaption(key);
    if (!text) return null;
    const entries = drawing.legendEntries.value;
    return entries.find((entry) => legendEntryKey(entry) === text) || null;
  };
  // The listed row a name names, by the key the Legend owner finds for it (its
  // drawn name, else its name, the row in `color` first; review L-3).
  /** @param {DrawingState} drawing @param {LegendRowName} name @param {string} color @returns {LegendRow | null} */
  const findLegendRowOfName = (drawing, name, color) => findLegendRow(drawing, findLegendRowNamed(String(name), color));
  // The row of a style scope's Legend name, which is the feature's row (a key)
  // or a name typed in the popup (`popupLegendCaption`): that row, else the
  // first row of that name.
  /** @param {DrawingState} drawing @param {string} legendName @returns {LegendRow | null} */
  const findScopeLegendRow = (drawing, legendName) => findLegendRow(drawing, legendName)
    || findLegendRowOfName(drawing, legendRowName(legendName), '');
  // OV-282 (D-26): the color a listed row shows, the palette's for a row the
  // palette colors; never the color the row recorded at the last Generate.
  // Without a row, nothing is derived (review L4).
  /** @param {DrawingState} drawing @param {LegendRow | null} entry */
  const listedRowColor = (drawing, entry) => (entry ? displayedLegendRowColors(state, drawing, readDrawnTracks()).listed(entry) : undefined);
  /**
   * @param {DrawingState} drawing @param {ColorFeature} feat @param {string} caption
   * @returns {string | null}
   */
  const findExistingCaptionColor = (drawing, feat, caption) => {
    // A rule of the type color value gives the color it draws the feature's row in (`joinedRuleColor`).
    const joined = joinedRuleColor(findExistingColorForCaption(feat, caption)?.rule, feat.type, appliedFeatureColors(state));
    if (joined) return joined.shown;

    const legendEntry = findScopeLegendRow(drawing, caption);
    const legendColor = listedRowColor(drawing, legendEntry);
    return legendEntry && legendColor ? legendColor : null;
  };

  // A dialog's choice closes it once the choice's History step ends.
  const clearFeatureStyleScopeDialog = () => closeAfterDialogChoice(() => {
    featureStyleScopeDialog.show = false;
    featureStyleScopeDialog.kind = 'fill';
    featureStyleScopeDialog.feat = null;
    featureStyleScopeDialog.color = null;
    featureStyleScopeDialog.strokeColor = null;
    featureStyleScopeDialog.strokeWidth = null;
    featureStyleScopeDialog.matchingRule = null;
    featureStyleScopeDialog.ruleMatchCount = 0;
    featureStyleScopeDialog.legendName = null;
    featureStyleScopeDialog.siblingCount = 0;
    featureStyleScopeDialog.displayLabel = null;
    featureStyleScopeDialog.displayLabelSiblingCount = 0;
    featureStyleScopeDialog.annotationLabel = null;
    featureStyleScopeDialog.annotationLabelSiblingCount = 0;
    featureStyleScopeDialog.displayLabelOffered = false;
    featureStyleScopeDialog.annotationLabelOffered = false;
    featureStyleScopeDialog.existingCaptionColor = null;
    featureStyleScopeDialog.defaultColorChanges = [];
  });

  // The Legend item of `feat` in the row of `key`: the row it is drawn in (OV-3817; a row merged into another, D-28,
  // is drawn in that row) and the other features of every row that row stands for (D-35, D-43). The Color Change
  // Scope dialog and the Reset color dialog count them; "Reset all" resets that row.
  /** @param {PythonLegendKey} key @param {ColorFeature} feat */
  const drawnLegendItem = (key, feat) => {
    const drawn = drawnLegendRowKey(getCurrentSvg(), key);
    return { key: drawn, siblings: legendRowFeatures(legendRowKeys(getCurrentSvg(), drawn), feat) };
  };

  /**
   * @param {ColorFeature} feat
   * @param {string | null} [requestedLegendName]
   */
  const getFeatureStyleScope = (feat, requestedLegendName = null) => {
    const requestedCaption = normalizeCaption(requestedLegendName);
    // D-26: a feature that no Legend row draws has no Legend name (''), so no Legend item to share.
    const { key: legendName, siblings } = drawnLegendItem(
      /** @type {PythonLegendKey} */ (requestedCaption || normalizeCaption(getEffectiveLegendCaption(feat))), feat);

    const matchingRule = findMatchingRegexRule(feat);
    const ruleMatchCount = matchingRule ? countFeaturesMatchingRule(matchingRule) : 0;
    const siblingCount = siblings.length;
    const displayLabel = normalizeCaption(getDisplayedFeatureLabel(feat));
    const displayLabelSiblings = displayLabel ? findFeaturesWithSameDisplayedLabel(feat, displayLabel) : [];
    const displayLabelSiblingCount = displayLabelSiblings.length;
    const annotationLabel = normalizeCaption(getIndividualFeatureLabel(feat));
    const annotationLabelSiblings = annotationLabel ? findFeaturesWithSameIndividualLabel(feat, annotationLabel) : [];
    const annotationLabelSiblingCount = annotationLabelSiblings.length;
    // OV-648: a label scope is offered only when it selects other features
    // than the Legend item scope (and, for the annotation label, than the
    // display label scope); names are not compared, as a row key is no label
    // and a label that repeats a row's name may select other features.
    /** @param {readonly ColorFeature[]} features */
    const selection = (features) => [...new Set(features.map((feature) => feature?.svg_id))].sort().join('\u0000');
    const legendSelection = selection(siblings);
    const displayLabelOffered = displayLabelSiblingCount > 0 && selection(displayLabelSiblings) !== legendSelection;
    const annotationSelection = selection(annotationLabelSiblings);
    const annotationLabelOffered = annotationLabelSiblingCount > 0 && annotationSelection !== legendSelection
      && annotationSelection !== selection(displayLabelSiblings);

    return {
      requestedCaption,
      legendName,
      siblings,
      matchingRule,
      ruleMatchCount,
      siblingCount,
      displayLabel,
      displayLabelSiblingCount,
      annotationLabel,
      annotationLabelSiblingCount,
      displayLabelOffered,
      annotationLabelOffered,
      needsDialog: Boolean(
        matchingRule || siblingCount > 0 || displayLabelSiblingCount > 0 || annotationLabelSiblingCount > 0
      )
    };
  };

  /**
   * @param {{
   *   kind: 'fill' | 'stroke',
   *   feat: ColorFeature,
   *   scope: NonNullable<ReturnType<typeof getFeatureStyleScope>>,
   *   color?: string | null,
   *   strokeColor?: string | null,
   *   strokeWidth?: number | null,
   *   existingCaptionColor?: string | null,
   *   defaultColorChanges?: DefaultColorChange[]
   * }} options
   */
  const openFeatureStyleScopeDialog = ({
    kind,
    feat,
    scope,
    color = null,
    strokeColor = null,
    strokeWidth = null,
    existingCaptionColor = null,
    defaultColorChanges = []
  }) => {
    featureStyleScopeDialog.show = true;
    featureStyleScopeDialog.kind = kind;
    featureStyleScopeDialog.feat = feat;
    featureStyleScopeDialog.color = color;
    featureStyleScopeDialog.strokeColor = strokeColor;
    featureStyleScopeDialog.strokeWidth = strokeWidth;
    featureStyleScopeDialog.matchingRule = scope.matchingRule;
    featureStyleScopeDialog.ruleMatchCount = scope.ruleMatchCount;
    featureStyleScopeDialog.legendName = scope.legendName;
    featureStyleScopeDialog.siblingCount = scope.siblingCount;
    featureStyleScopeDialog.displayLabel = scope.displayLabel;
    featureStyleScopeDialog.displayLabelSiblingCount = scope.displayLabelSiblingCount;
    featureStyleScopeDialog.annotationLabel = scope.annotationLabel;
    featureStyleScopeDialog.annotationLabelSiblingCount = scope.annotationLabelSiblingCount;
    featureStyleScopeDialog.displayLabelOffered = scope.displayLabelOffered;
    featureStyleScopeDialog.annotationLabelOffered = scope.annotationLabelOffered;
    featureStyleScopeDialog.existingCaptionColor = existingCaptionColor || null;
    featureStyleScopeDialog.defaultColorChanges = defaultColorChanges;
  };

  const getCurrentSvg = () => svgContainer.value?.querySelector('svg') || null;

  /** @param {DrawingState} drawing @param {ColorFeature} feature @returns {ColorRule[]} */
  const exactHashRulesForFeature = (drawing, feature) => drawing.manualSpecificRules.filter(
    (/** @type {ColorRule} */ rule) => hashRuleTargetsFeatureExactly(rule, feature)
  );

  /** @param {ColorFeature} feature @param {unknown} color */
  const liveFeatureColorMatches = (feature, color) => {
    const svg = getCurrentSvg();
    if (!svg) return true;
    const featureId = String(
      feature?.rendered_svg_id
      || feature?.renderedSvgId
      || feature?.rendered_feature_svg_id
      || feature?.renderedFeatureSvgId
      || feature?.svg_id
      || ''
    ).trim();
    if (!featureId) return false;
    const fillElements = getFeatureFillElements(svg, featureId);
    return fillElements.length > 0 && fillElements.every(
      (element) => colorsMatch(element.getAttribute('fill'), color)
    );
  };

  /** @param {DrawingState} drawing @param {ColorFeature} feature @param {string} color @param {string} caption */
  const featureColorAssignmentMatches = (
    drawing, feature,
    color,
    caption,
    { requireLegend = true } = {}
  ) => {
    const override = fillRecordOf(getFeatureOverride(drawing.featureColorOverrides, feature));
    if (!override || !colorsMatch(override.color, color) || !captionsMatch(override.caption, caption)) {
      return false;
    }
    const matchingRules = exactHashRulesForFeature(drawing, feature);
    if (!matchingRules.some(
      (rule) => colorsMatch(rule.color, color) && captionsMatch(rule.cap, caption)
    )) {
      return false;
    }
    // The figure and the Legend show the fill the color draws (the type color value: the type's color).
    const fill = appliedRuleFill(state, color, feature.type);
    const legendEntry = requireLegend ? findLegendRowOfName(drawing, /** @type {LegendRowName} */ (caption), fill) : null;
    return liveFeatureColorMatches(feature, fill)
      && (!requireLegend || Boolean(legendEntry && colorsMatch(listedRowColor(drawing, legendEntry), fill)));
  };

  // The popup shows the fill an edit gave its feature; scope dialogs leave it open (OV-1278).
  /** @param {ColorFeature | null | undefined} feat @param {string} color */
  const showClickedFeatureColor = (feat, color) => {
    if (feat && clickedFeature.value && clickedFeature.value.svg_id === feat.svg_id) clickedFeature.value.color = color;
  };

  // After an edit of the row or the color of `features`, the popup of one of
  // them holds its row's key in its Legend name field, which shows the row's
  // name, and shows the color the edit gave.
  /** @param {readonly ColorFeature[]} features @param {string | null} [color] */
  const updateClickedFeatureLegendState = (features, color = null) => {
    const feat = features.find((feature) => feature.svg_id === clickedFeature.value?.svg_id);
    if (!clickedFeature.value || !feat) return;
    if (color) showClickedFeatureColor(feat, color);
    clickedFeature.value.legendName = clickedFeature.value.appliedLegendName = effectiveLegendCaptions()(feat);
    clickedFeature.value.legendNameEdited = false;
  };

  /** @param {DrawingState} drawing */
  const clearLegendRenameDialog = (drawing, { restoreInput = false } = {}) => closeAfterDialogChoice(() => {
    const pendingRequest = legendRenameDialog.pendingRequest;

    if (restoreInput) {
      if (
        pendingRequest?.source === 'popup' &&
        clickedFeature.value &&
        pendingRequest?.feat &&
        clickedFeature.value.svg_id === pendingRequest.feat.svg_id
      ) {
        const fallbackCaption =
          normalizeCaption(clickedFeature.value.appliedLegendName) ||
          normalizeCaption(pendingRequest.oldCaption) ||
          normalizeCaption(getEffectiveLegendCaption(pendingRequest.feat));
        clickedFeature.value.legendName = fallbackCaption;
      } else if (pendingRequest?.source === 'legend') {
        replaceLegendRows(drawing.slices.paint, drawing.legendEntries.value);
      }
    }

    legendRenameDialog.show = false;
    legendRenameDialog.mode = 'scope';
    legendRenameDialog.sourceKey = '';
    legendRenameDialog.newCaption = '';
    legendRenameDialog.targetKey = '';
    legendRenameDialog.targetCaption = '';
    legendRenameDialog.targetColor = '';
    legendRenameDialog.currentColor = '';
    legendRenameDialog.siblingCount = 0;
    legendRenameDialog.mergeAvailable = true;
    legendRenameDialog.deletedTargetKey = '';
    legendRenameDialog.reason = '';
    Object.assign(legendRenameDialog, { keepBothName: '', targetNameAfter: '', keepBothRestores: false, joinsTarget: false, renameTo: '' });
    legendRenameDialog.pendingRequest = null;
  });

  /** @param {DrawingState} drawing @param {ColorFeature | null | undefined} feat */
  const getCurrentFeatureFillColor = (drawing, feat) => {
    if (!feat) return '#cccccc';

    if (clickedFeature.value && clickedFeature.value.svg_id === feat.svg_id && clickedFeature.value.color) {
      return resolveColorToHex(clickedFeature.value.color) || clickedFeature.value.color;
    }

    const svg = getCurrentSvg();
    if (svg && feat.svg_id) {
      const element = getFeatureFillElements(svg, feat.svg_id)[0] || null;
      const fill = element?.getAttribute('fill');
      if (fill) {
        return resolveColorToHex(fill) || fill;
      }
    }

    const overrideColor = fillRecordOf(getFeatureOverride(drawing.featureColorOverrides, feat))?.color;
    if (overrideColor) {
      return resolveColorToHex(overrideColor) || overrideColor;
    }

    const fallbackColor = appliedFeatureColorOf(state, feat.type) || '#cccccc';
    return resolveColorToHex(fallbackColor) || fallbackColor;
  };

  // The features drawn in the Legend rows of `rows` (a key, or the keys a merged Legend row stands for,
  // `legendRowKeys`), in the order of `rows`, but `except`; an empty key is `except`'s own row (`featuresOfLegendRows`).
  /** @param {string | readonly string[]} rows @param {ColorFeature | null} [except] */
  const legendRowFeatures = (rows, except = null) => featuresOfLegendRows(
    /** @type {ColorFeature[]} */ (extractedFeatures.value), effectiveLegendCaptions(), rows, except);

  // Whether a rename takes every feature of the row of `sourceKey` (also a
  // row without features, renamed with none selected): the row is renamed
  // whole, in its place; else the features split off into a row of their own.
  /** @param {PythonLegendKey} sourceKey @param {readonly ColorFeature[]} features */
  const takesWholeRow = (sourceKey, features) => {
    const [selected, drawn] = [new Set(features.map(feature => feature.svg_id)), legendRowFeatures(legendRowKeys(getCurrentSvg(), sourceKey))];
    // A feature of no row (D-26, key '') takes no row, and features the row draws none of (hidden, or of a type not
    // selected) take none either (D-107, OV-4831): they split off into a row of their own.
    return Boolean(sourceKey) && (drawn.length > 0 || selected.size === 0) && drawn.every(feature => selected.has(feature.svg_id));
  };

  // The rename of a Legend row without rules, or of a type's palette row
  // whole, writes the intent (U3a gap 3): the row keeps its key, under which
  // its styles stay (D-25), and takes the new name. Python draws the name of a
  // row of its own from the request's row names (`objects.legends.row_names`,
  // PD-OI-114); the live edit shows it (`legendRenames`, PV-02) and names an
  // editor row (`legendAdds`), in its place in the order. The text control's
  // open step holds the edit. A type's default row is named on the type's key
  // (`typeDefaultRowRename`, V-OD27).
  /**
   * @param {DrawingState} drawing @param {PythonLegendKey} sourceKey @param {string} newCaption
   * @param {readonly ColorFeature[]} features The row's features the rename takes, if any.
   */
  const renameLegendRow = (drawing, sourceKey, newCaption, features) => {
    // An entry without a key record (an older editor row) records its key
    // first. The rename's own step holds it.
    const { listed: [renamed], dormant } = legendRowNaming(drawing, [sourceKey], newCaption, otherLegendRowType);
    if (!renamed) return false;
    if (dormant) replaceDormantLegendRows(drawing.slices.paint, dormant);
    renameListedLegendRow(drawing.slices.paint, renamed.row, renamed.record);
    showEditorIntent?.({ domains: RENAMED_ROW_DOMAINS });
    updateClickedFeatureLegendState(features);
    return true;
  };

  // A rename commits once the rules it may add are prepared; its dialogs read
  // only the saved rules (OV-225).
  /** @param {DrawingState} drawing @param {LegendRenameRequest} request */
  const applyLegendRenameRequest = (drawing, request) => withTargetRules(drawing, [], () => applyPreparedLegendRename(drawing, request));
  /** @param {DrawingState} drawing @param {LegendRenameRequest} request */
  const applyPreparedLegendRename = async (drawing, request) => {
    const caption = normalizeCaption(request.finalCaption || request.newCaption);
    if (!caption) return false;
    const features = (request.features || []).filter(Boolean);
    const sourceRules = ofLegendRow(getCurrentSvg(), request.sourceKey, getLegendRowRules.bind(null, drawing));
    const { color, keepsColor, written } = legendRenameColors(request, { drawing, features, sourceRules, palette: appliedFeatureColors(state), typeColorOf: (type) => appliedFeatureColorOf(state, type) });
    // OV-244 (c): a type's palette row renamed whole keeps its features and
    // its color and takes the new name, which Python's row names draw. The
    // test (D-15, `paletteRowType`) decides it: a row no rule or per-feature
    // edit draws at all. A rename that joins a listed
    // row (`joins`) or a color-rule group (its name in its color: a Merge, a
    // pick from the popup's list, a typed name of a group of the row's color)
    // moves the features into that row's rules, and "This feature only" on a
    // row of several features splits a feature off: both write rules. A rename
    // of a row of one feature takes the whole row, whichever scope it has.
    // The groups are all those of the drawn types and the row's type (also when no drawn feature has it, RV10b N1),
    // whichever types their rules are for (RV10c R-1): a pick of a group of the row's color, or a typed name of one
    // after Keep both, joins it.
    const paletteType = request.joins || !takesWholeRow(request.sourceKey, features) ? null : paletteRowType(drawing, request.sourceKey, features);
    const namesRowOnly = paletteType !== null
      && !featureTypeLegendGroups(state, drawing, [String(paletteType)]).some((group) => captionsMatch(group.name, caption) && colorsMatch(group.color, color));
    if ((sourceRules.length || features.length) && !namesRowOnly) {
      const oldEntry = drawing.legendEntries.value.find((entry) => legendEntryKey(entry) === request.sourceKey);
      // OV-158 (Owner decision 2026-10-07): a renamed row keeps its place
      // and every record stored under its key. The one decision that the
      // edit takes the row whole places the live row and, as the "row"
      // scope, Python's new rules (OV-2192, Owner 2026-10-29), unless the
      // rename joins another listed row, which keeps its own place: live,
      // and at Generate, where its rules go before that row's first rule
      // (OV-2193, Owner 2026-10-29).
      // The members of a merged row that no rule draws (`ruleLessMembers`, OV-4520) take the name where the rename
      // keeps the row's color; one that recolors the row (a Merge into a row of another color) writes their features
      // into its rules in the same commit, as a type row's own Merge does, so the name draws one row (D-66). A shown
      // member that keeps its color stays drawn, so it is named in its place and not retired.
      const members = revisesRowRules(request, sourceRules) ? ruleLessMembers(legendRowDrawers(drawing, request.sourceKey)) : [];
      const retireOld = Boolean(oldEntry) && features.length > 0 && takesWholeRow(request.sourceKey, features)
        && !(keepsColor && members.includes(request.sourceKey));
      const rules = revisesRowRules(request, sourceRules)
        ? reviseColorRules(sourceRules, { cap: caption, color: written }, request.joins ?? null, keepsColor, legendRowKeys(getCurrentSvg(), request.sourceKey),
          legendRowFeatures(keepsColor ? [] : members))
        : groupColorRules(features, written, caption, retireOld && !request.joins ? 'row' : 'group', request.joins ?? null);
      return commitRuleWrite(rules, msg('Rename legend item'), {
        drawing,
        previousLegendIntents: retireOld && oldEntry ? [{ caption: request.sourceKey }] : [],
        // Features that Keep both split off go right after the target row
        // (D-29); other rows go where Python's answer puts them: a row split
        // off its row, a joined row, and an old row that moves (OV-2194,
        // OV-2247, OV-2248, Owner 2026-10-29).
        legendPlacement: retireOld && oldEntry ? { name: caption, at: request.sourceKey, replaces: true }
          : request.keepBothAfter ? { name: caption, at: request.keepBothAfter } : null,
        // D-110: every join the user chose (`joins`: a pick from the popup's list, a typed name of a group of the
        // row's color, a Merge into) puts the features into the row it joins (PD-OI-061 revisions 2 and 4), so their
        // rows take that row's Legend color and stroke in place of their own; a table add does not (D-105).
        joinedRow: request.joins,
        afterCommit: () => {
          const { listed, dormant } = legendRowNaming(drawing, keepsColor ? members : [], caption, otherLegendRowType);
          if (dormant) replaceDormantLegendRows(drawing.slices.paint, dormant);
          listed.forEach(({ row, record }) => renameListedLegendRow(drawing.slices.paint, row, record));
          updateClickedFeatureLegendState(features, color);
        }
      });
    }
    // A whole palette row's rename is a History step of its own, as the rule commit it replaces was: a Legend tab
    // rename, its refit on a sized figure, and its Undo come from it. A row without features never wrote rules: its
    // rename stays in its caller's step.
    return (namesRowOnly && features.length > 0 ? runUndoableCheckpoint : WITHOUT_HISTORY)(msg('Rename legend item'),
      renameLegendRow.bind(null, drawing, request.sourceKey, caption, features));
  };

  /** @param {LegendRenameRequest} request @param {number} siblingCount */
  const openLegendRenameScopeDialog = (request, siblingCount) => {
    legendRenameDialog.show = true;
    legendRenameDialog.mode = 'scope';
    legendRenameDialog.sourceKey = request.sourceKey;
    legendRenameDialog.newCaption = request.newCaption;
    legendRenameDialog.targetKey = '';
    legendRenameDialog.targetCaption = '';
    legendRenameDialog.targetColor = '';
    legendRenameDialog.currentColor = request.currentColor || '';
    legendRenameDialog.siblingCount = Math.max(0, siblingCount);
    legendRenameDialog.deletedTargetKey = '';
    legendRenameDialog.reason = '';
    legendRenameDialog.pendingRequest = request;
  };

  /**
   * @param {LegendRenameRequest} request
   * @param {RenameTarget} target
   * @param {boolean} mergeAvailable
   * @param {PythonLegendKey | ''} deletedTargetKey The key of a deleted target row, else ''.
   * @param {KeepBothNames} keepBoth What "Keep both" names the rows, whether it restores the deleted target first,
   *   and whether it makes the two one Legend item, which the dialog says instead of a reason (PD-OI-061 scenario
   *   revision 6).
   */
  const openLegendRenameTargetDialog = (request, target, mergeAvailable, deletedTargetKey, keepBoth) => {
    legendRenameDialog.show = true;
    legendRenameDialog.mode = 'target';
    legendRenameDialog.sourceKey = request.sourceKey;
    legendRenameDialog.newCaption = request.newCaption;
    legendRenameDialog.targetKey = target.key ?? '';
    legendRenameDialog.targetCaption = target.caption;
    legendRenameDialog.targetColor = target.color;
    legendRenameDialog.currentColor = request.currentColor || '';
    legendRenameDialog.siblingCount = request.siblingCount || 0;
    legendRenameDialog.mergeAvailable = mergeAvailable;
    legendRenameDialog.deletedTargetKey = deletedTargetKey;
    legendRenameDialog.reason = keepBoth.joinsTarget ? '' : legendNameConflictReason({ name: request.newCaption, ruleOnly: target.ruleOnly,
      deleted: deletedTargetKey !== '', mergeAvailable, sameColor: colorsMatch(target.color, request.currentColor) });
    // What Keep both gives, and the Another name field of the Rename choice, which starts as the typed name.
    Object.assign(legendRenameDialog, { keepBothName: keepBoth.keepBothName, targetNameAfter: keepBoth.targetNameAfter ?? '',
      keepBothRestores: keepBoth.restores, joinsTarget: keepBoth.joinsTarget, renameTo: request.newCaption });
    legendRenameDialog.pendingRequest = request;
  };

  /** @param {DrawingState} drawing @param {LegendRenameRequest} request */
  const continueLegendRenameRequest = async (drawing, request) => {
    if (!request) return;

    const oldCaption = normalizeCaption(request.oldCaption);
    const newCaption = normalizeCaption(request.newCaption);
    // A popup's feature that no Legend row draws has no old name (D-26).
    if ((!oldCaption && request.source !== 'popup') || !newCaption || newCaption === oldCaption) {
      clearLegendRenameDialog(drawing, { restoreInput: true });
      return;
    }
    // The rename goes on as the Result writes the name (OV-4626): its dialogs show it and its commit writes it.
    request.newCaption = newCaption;

    const currentColor =
      resolveColorToHex(request.currentColor) ||
      (request.feat ? getCurrentFeatureFillColor(drawing, request.feat) : resolveColorToHex(listedRowColor(drawing, findLegendRow(drawing, request.sourceKey)))) ||
      '#cccccc';

    let features = Array.isArray(request.features) ? request.features.filter(Boolean) : [];
    if (!request.sourceScope) {
      const availableFeatures = request.source === 'popup' ? legendRowFeatures(legendRowKeys(getCurrentSvg(), request.sourceKey)) : features;
      const siblingCount = Math.max(0, availableFeatures.length - 1);
      if (request.source === 'popup' && siblingCount > 0) {
        openLegendRenameScopeDialog(
          {
            ...request,
            currentColor,
            features: availableFeatures,
            siblingCount
          },
          siblingCount
        );
        return;
      }
      request.sourceScope = request.source === 'popup' ? 'single' : availableFeatures.length > 0 ? 'group' : 'manual';
      features = availableFeatures;
    }

    if (request.sourceScope === 'single') {
      features = request.feat ? [request.feat] : [];
    } else if (request.sourceScope === 'group') {
      features = features.length > 0 ? features : legendRowFeatures(legendRowKeys(getCurrentSvg(), request.sourceKey));
    } else {
      features = [];
    }

    // D-06 (PD-OI-061): a rename onto another name of a different color asks
    // Merge, Keep both, or Cancel, with or without features.
    // Revision 4 (OV-580 to OV-582): the name of a color rule is such a name,
    // whether its rules draw a row or not, and a pick from the popup's list
    // (`joinGroup`) is its own Merge where Merge is allowed.
    // R15-3 (OV-285): a rename onto a deleted row's caption always asks, as onto
    // a listed row; its Merge is a Restore of that row, then the merge. The
    // caption only detects the conflict: the row is its Python key (an editor
    // row's own caption), which the composition root's Restore acts on.
    // A pick names its group by its identity, its name and color (D-99): the group of that identity in the groups
    // this commit reads, after `runWithRuleMatches` prepared the rule matches, whose row is the row the allocation
    // draws for it now (N-06, the group's `rowKey`), never the row of its name nor a row read when the list was
    // built. A group gone by now is the name the pick wrote, read as a typed name. A
    // typed name's row is the one the Legend owner finds by its drawn name, else by its name (PD-OI-061
    // scenario revision 5: a shown numbered name such as `CDS (2)` names that row).
    const group = request.joinGroup ? legendGroupOf(featureTypeJoinableGroups(state, drawing, request.joinGroup.type), request.joinGroup.group) : null;
    const targetKey = group ? group.rowKey : findLegendRowNamed(newCaption, currentColor);
    /** @template {KeptLegendRow} R @param {readonly R[]} entries @returns {R | null} */
    const rowOf = (entries) => entries.find((entry) => legendEntryKey(entry) === targetKey) || null;
    const listedTarget = rowOf(drawing.legendEntries.value);
    const deletedTarget = listedTarget ? null : rowOf(drawing.deletedLegendEntries.value);
    const targetRow = listedTarget || deletedTarget;
    /** @param {readonly ColorFeature[]} rowFeatures */
    const featureTypes = (rowFeatures) => new Set(rowFeatures.map((feature) => feature?.type));
    const sourceTypes = featureTypes(features);
    const sourceType = [...sourceTypes][0];
    // A typed name that no row shows is a color-rule group's: of the groups
    // of that name, the one in the renamed row's color (one name and one
    // color share a Legend row), else the first. The groups are all those of
    // the drawn types and every type of the renamed features, as the popup's
    // list is derived for each (a hidden feature's type joins them), whichever
    // types their rules are for: a typed name of a rule for another type asks.
    const namedGroups = group || targetRow ? []
      : featureTypeLegendGroups(state, drawing, [...sourceTypes].filter((type) => type !== undefined).map(String))
        .filter((candidate) => captionsMatch(candidate.name, newCaption));
    const targetGroup = group || namedGroups.find((candidate) => colorsMatch(candidate.color, currentColor)) || namedGroups[0] || null;
    // The name and the color a Merge adopts, and the feature types the target
    // draws: a group's own (a picked one also when its row is listed), else
    // the row's name (never its key, OV-640), the color it shows (OV-282: the
    // palette's for a row the palette colors), and the types of the features
    // of its row. The renamed row itself is no target.
    /** @type {RenameTarget | null} */
    const target = targetRow && legendEntryKey(targetRow) === request.sourceKey ? null : targetRow ? {
      key: legendEntryKey(targetRow),
      caption: group ? group.name : legendEntryName(targetRow),
      color: group ? group.color : String((deletedTarget
        ? displayedLegendRowColors(state, drawing, readDrawnTracks()).deleted(deletedTarget) : listedRowColor(drawing, listedTarget)) || ''),
      types: featureTypes(renamedRowFeatures(legendRowDrawers(drawing, legendEntryKey(targetRow)), otherLegendRowType(legendEntryKey(targetRow)) !== null, legendRowFeatures)),
      ruleOnly: false
    } : targetGroup && { key: null, caption: targetGroup.name, color: targetGroup.color, types: new Set(targetGroup.types), ruleOnly: true };
    const featureOrRuleRename = features.length > 0 || ofLegendRow(getCurrentSvg(), request.sourceKey, getLegendRowRules.bind(null, drawing)).length > 0;
    // OV-62 (PD-OI-061 amended): two rows merge only when each draws features of
    // one type and the type is the same. A row without features (GC content,
    // GC skew), rows of different types, and a row that spans several types
    // offer Keep both and Cancel only. The types are those of the features
    // that take each row's caption, as the live editor knows them; a row's are
    // those its rename takes (`renamedRowFeatures`), the source's and the
    // target's alike: a type's "other" row (`other proteins`), which the
    // drawing names, has none and is not merged into, as its rename is a name
    // change only (D-23), unless a rule row merged into it makes it the shown
    // row of a rule row (OV-4600, OV-4601). A
    // color-rule group that draws no row has the types of its rules. A picked
    // group takes each type one of its rules is for, whatever its row draws:
    // the popup lists it for that type, and every listed group can be joined.
    const mergeAllowed = target !== null && sourceTypes.size === 1
      && (group ? colorRuleGroupTakes(group, String(sourceType)) : target.types.size === 1 && target.types.has(sourceType));
    const sameColor = target !== null && colorsMatch(target.color, currentColor);
    // A rename that takes the target's name joins it when the target is a listed row.
    /** @type {Pick<LegendRenameRequest, 'joins'>} */
    const joins = target && listedTarget ? { joins: legendEntryKey(listedTarget) } : {};
    const resolution = request.targetResolution || (group && mergeAllowed && !deletedTarget ? 'merge' : null);

    // A chosen Merge adopts the target's color, also once a Restore made a
    // deleted target a listed one. A row that joins a target of its color
    // without asking takes the target's name, never a typed drawn name such
    // as `Shared (2)` (review M-3).
    if (featureOrRuleRename && resolution !== 'merge' && (!target || (!deletedTarget && mergeAllowed && sameColor))) {
      await applyLegendRenameRequest(drawing, { ...request, currentColor, features,
        finalCaption: target ? target.caption : newCaption, finalColor: currentColor, ...joins });
      clearLegendRenameDialog(drawing);
      return;
    }

    // PD-OI-061 scenario revision 5: Keep both keeps the typed name, and
    // every row of the name is numbered in legend order. A row renamed whole
    // keeps its place; features split off their row go right after the target
    // row (D-29). Rows of one name and one swatch are one row (D-28): onto a
    // deleted target with the renamed row's swatch (the Legend owner's
    // `restores`), Keep both restores the target first (the composition root,
    // as for Merge), so the row shows.
    const splitsRow = !takesWholeRow(request.sourceKey, features);
    const keepBothAfter = splitsRow && listedTarget ? legendEntryKey(listedTarget) : undefined;
    if (target && (deletedTarget || !mergeAllowed || !sameColor)) {
      if (!resolution) {
        openLegendRenameTargetDialog(
          { ...request, currentColor, features },
          target,
          mergeAllowed,
          deletedTarget ? legendEntryKey(deletedTarget) : '',
          keepBothNamesOf({
            name: newCaption, renamedKey: splitsRow ? null : request.sourceKey,
            targetKey: listedTarget ? legendEntryKey(listedTarget) : null, color: currentColor,
            deletedKey: deletedTarget ? legendEntryKey(deletedTarget) : null,
            rule: target.ruleOnly ? { name: target.caption, color: target.color } : null
          })
        );
        return;
      }

      // A deleted row takes the merge only once the Restore returned it.
      if (resolution === 'merge' && (!mergeAllowed || deletedTarget)) {
        clearLegendRenameDialog(drawing, { restoreInput: true });
        return;
      }

      await applyLegendRenameRequest(drawing, {
        ...request,
        currentColor,
        features,
        ...(resolution === 'merge' ? { finalCaption: target.caption, finalColor: target.color, ...joins }
          : { finalCaption: newCaption, finalColor: currentColor, ...(keepBothAfter ? { keepBothAfter } : {}) })
      });
      clearLegendRenameDialog(drawing);
      return;
    }

    await applyLegendRenameRequest(drawing, {
      ...request,
      currentColor,
      features,
      finalCaption: target && sameColor ? target.caption : newCaption,
      finalColor: target && sameColor ? target.color : currentColor,
      ...(target && sameColor ? joins : {})
    });
    clearLegendRenameDialog(drawing);
  };

  /**
   * @param {DrawingState} drawing
   * @param {readonly ColorFeature[]} features
   * @param {LegendRowName} caption The name the features' rules are captioned with (never a row key, OV-640).
   * @param {string} color
   * @param {RuleSynthesisScope} [scope] "group" (default), or "features" for an edit of each feature by itself.
   */
  const applyColorToFeatureGroup = async (drawing, features, caption, color, scope = 'group') => {
    if (!features?.length || !normalizeCaption(caption)) return false;
    // The rules take `color`; the Legend and the popup show the fill it draws (`appliedRuleFill`).
    const fill = appliedRuleFill(state, color, features[0].type);
    // The row the features are drawn in, by their row's key (a merged row's member names the row drawn for it), when
    // `caption` is its name: never the row the name finds, which of two rows of the name in two swatches may be the
    // other. Its features, by its key and the keys it stands for (D-35), never by the name (OV-4389): the commit
    // replaces the row when they are the features colored.
    const existingEntry = rowNamed(findLegendRow(drawing, drawnLegendRowKey(getCurrentSvg(), effectiveLegendCaptions()(features[0]))), caption, legendEntryName);
    const contributors = existingEntry ? legendRowFeatures(legendRowKeys(getCurrentSvg(), legendEntryKey(existingEntry))) : [];
    const [selectedIds, contributorIds] = [features, contributors].map((each) => new Set(each.map(feature => feature.svg_id)));
    const replacesExistingGroup = existingEntry && contributors.length > 0
      && features.every(feature => contributorIds.has(feature.svg_id))
      && contributors.every(feature => selectedIds.has(feature.svg_id));
    return commitRuleWrite(groupColorRules(features, color, normalizeCaption(caption), scope), msg('Change feature color'), {
      drawing,
      previousLegendIntents: replacesExistingGroup
        ? [{ caption: legendEntryKey(existingEntry) }] : [],
      afterCommit: (/** @type {RuleLegendIntent[]} */ intents) => {
        if (replacesExistingGroup) {
          // An intent's `caption` is its row's key; its `name` the rule's caption.
          const intent = intents.find(entry => captionsMatch(entry.name ?? entry.caption, caption)
            && colorsMatch(entry.color, fill));
          if (intent) setLegendColor(drawing.slices.paint, /** @type {PythonLegendKey} */ (intent.caption), intent.color);
        }
        updateClickedFeatureLegendState(features, fill);
      }
    });
  };

  // D-15: the features of a row that no Specific color rule and no per-feature edit draws are drawn by a default
  // color, that of the type the row of `caption` names: its own row, or its "other" row, which its type's default
  // color draws too (PD-OI-089).
  /**
   * @param {DrawingState} drawing @param {string} caption
   * @param {ReadonlyArray<{ type?: unknown }>} features The row's features.
   */
  const defaultColorDraws = (drawing, caption, features) => ({
    type: otherLegendRowType(/** @type {PythonLegendKey} */ (normalizeCaption(caption))) ?? normalizeCaption(caption),
    ...drawnByDefault(drawing, features)
  });
  // A row whose features no rule draws, or a rule draws as features of no rule (`drawsAsTypeColor`: an uncaptioned
  // rule of the type color value, such as an older Session's Reset fill rule), and no per-feature edit draws, is its
  // type's palette row: a rename of it names the row only (D-23, OV-4650). Null for any other row.
  /** @param {DrawingState} drawing @param {string} caption @param {ReadonlyArray<{ type?: unknown }>} features */
  const paletteRowType = (drawing, caption, features) => {
    const { type, byTypeColor } = defaultColorDraws(drawing, caption, features);
    return byTypeColor.length === features.length && features.every((feature) => feature?.type === type)
      && getLegendRowRules(drawing, /** @type {PythonLegendKey} */ (normalizeCaption(caption))).length === 0 ? type : null;
  };
  // The type whose default color draws some of a row's features while the row's own rules (`rowRules`) draw the
  // others (OV-4213); null when no default color draws any, or when another rule or a per-feature edit draws one of
  // them: the row's color edit then writes rules for its features. A feature a rule draws in its type's color as a
  // feature of no rule is drawn by its type's default color (`byTypeColor`), so the edit sets that color and the
  // rule keeps its value.
  /**
   * @param {DrawingState} drawing @param {string} caption @param {ReadonlyArray<{ type?: unknown }>} features
   * @param {readonly ColorRule[]} rowRules
   */
  const defaultColorType = (drawing, caption, features, rowRules) => {
    const { type, byTypeColor: byDefault } = defaultColorDraws(drawing, caption, features);
    const rowRuleMatches = ruleMatcher(rowRules);
    return byDefault.length > 0 && byDefault.every((feature) => feature?.type === type)
      && features.every((feature) => byDefault.includes(feature) || rowRuleMatches.matchesAny(feature) === true) ? type : null;
  };
  // What draws the Legend row of `key`: for its own key and each key merged into it (D-35, `legendRowKeys`), the
  // type whose default color draws the key's features and the rules that draw them.
  /** @param {DrawingState} drawing @param {PythonLegendKey} key */
  const legendRowDrawers = (drawing, key) => legendRowKeys(getCurrentSvg(), key).map((each) => {
    const rules = getLegendRowRules(drawing, each);
    return { key: each, type: defaultColorType(drawing, each, legendRowFeatures(each), rules), rules };
  });
  // OV-1281: the types whose default colors draw the row of `key`, none when no default color does (reads prepared
  // rule matches).
  /** @param {DrawingState} drawing @param {string} key */
  const legendRowDefaultColorTypes = (drawing, key) => (
    drawersDefaultColorTypes(legendRowDrawers(drawing, /** @type {PythonLegendKey} */ (key)))
  );
  // OIC-029 (OV-4211, OV-4213): each default color the row's color edit sets, and the user default color it replaces:
  // what the scope dialog's "Legend item" choice and the Legend item popup's Color say they set.
  /** @param {DrawingState} drawing @param {string} key @returns {DefaultColorChange[]} */
  const legendRowDefaultColorChanges = (drawing, key) => legendRowDefaultColorTypes(drawing, key).map((type) => (
    { type, replacedColor: readUserDefaultColor(drawing, type) }
  ));

  // OIC-029, D-35 (OV-4211, OV-4213): a Legend row's color edit recolors every drawer of the row, so it stays one
  // row in the new color, live and at Generate. Each type whose default color draws a key of the row takes the color as its
  // default color, and that key gives up its own Legend color through the Legend owner; the row's rules are revised,
  // and a key that neither draws takes the color as its Legend color, in the rule commit's step. False, with nothing
  // written, when no default color and no rule but a per-feature one draws the row: its caller colors the features.
  // The one route of the Legend item popup (`setLegendRowColor`), of its Legend color edit of a row with rules, and
  // of the feature popup's "Legend item" scope.
  /** @param {DrawingState} drawing @param {PythonLegendKey} key The row's key. @param {string} color */
  const applyColorToLegendRow = async (drawing, key, color) => {
    const rows = legendRowDrawers(drawing, key);
    const typed = rows.filter((row) => row.type !== null);
    const rules = rows.flatMap((row) => row.rules);
    if (!typed.length && !rules.some((rule) => !isHashSpecificRule(rule))) return false;
    if (typed.length) writeLegendRowColor(drawing, [], color, { inherit: typed.map((row) => row.key) });
    drawersDefaultColorTypes(rows).forEach((type) => setDefaultColor(drawing, type, color));
    const legendOnly = rows.filter((row) => row.type === null && row.rules.length === 0).map((row) => row.key);
    if (rules.length) return applyColorToLegendRules(drawing, rules, rows.map((row) => row.key), legendOnly, color);
    if (legendOnly.length) writeLegendRowColor(drawing, legendOnly, color);
    return true;
  };

  // The rules of a Legend row (`rowRules`) take `color`, and the keys of `legendOnly` take it as their Legend color
  // in the rule commit's step, so a merged row stays one row (D-35). A per-feature rule of a feature another rule of
  // the row draws gives way to that rule.
  /**
   * @param {DrawingState} drawing @param {readonly ColorRule[]} rowRules
   * @param {readonly PythonLegendKey[]} keys The row's keys. @param {readonly PythonLegendKey[]} legendOnly @param {string} color
   */
  const applyColorToLegendRules = (drawing, rowRules, keys, legendOnly, color) => {
    const specificMatches = ruleMatcher(rowRules.filter(rule => !isHashSpecificRule(rule)));
    const coveredExactly = targetsSomeFeatureExactly(
      /** @type {ColorFeature[]} */ (extractedFeatures.value).filter(feature => specificMatches.matchesAny(feature) === true)
    );
    const rowRuleSet = new Set(rowRules);
    return commitRuleWrite((current, revise, _drawn, legendRows) => reviseLegendRowRules(
      current.filter(rule => !(rowRuleSet.has(rule) && coveredExactly(rule))), rowRules, keys, legendRows, { color }, revise), msg('Change legend color'),
    { drawing, afterCommit: () => { if (legendOnly.length) writeLegendRowColor(drawing, legendOnly, color); } });
  };

  /**
   * @param {DrawingState} drawing
   * @param {ColorFeature} feat
   * @param {string} color
   * @param {string | null} [requestedLegendName]
   */
  const requestFeatureColorChange = async (drawing, feat, color, requestedLegendName = null) => {
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    if (!feat) return;
    const scope = getFeatureStyleScope(feat, requestedLegendName);
    if (!scope) return;

    if (scope.needsDialog) {
      openFeatureStyleScopeDialog({
        kind: 'fill',
        feat,
        scope,
        color,
        existingCaptionColor: findExistingCaptionColor(drawing, feat, scope.legendName),
        // The dialog's lines under "Apply to all" (D-15, Q2 B): the default colors the "Legend item" choice sets, as
        // the Legend item popup reads them.
        defaultColorChanges: legendRowDefaultColorChanges(drawing, scope.legendName)
      });
      return;
    }

    return withTargetRules(drawing, [feat], async () => {
      if (clickedFeature.value && clickedFeature.value.svg_id === feat.svg_id) {
        clickedFeature.value.color = color;
        if (scope.requestedCaption) {
          clickedFeature.value.legendName = scope.requestedCaption;
        }
      }
      await setFeatureColor(drawing, feat, color, legendRowName(scope.legendName));
    });
  };

  /** @param {DrawingState} drawing @param {string} color */
  const updateClickedFeatureColor = async (drawing, color) => {
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    if (!clickedFeature.value) return;
    const feat = clickedFeature.value.feat;
    if (!feat) return;
    const customName = popupLegendCaption();
    await requestFeatureColorChange(drawing, feat, color, customName);
  };

  // The caption the popup's Legend name field holds: the key of the feature's
  // row while the field names that row (its key, its name, or its drawn name,
  // which the field shows), else the typed text.
  const popupLegendCaption = () => {
    const typed = normalizeCaption(clickedFeature.value?.legendName);
    const applied = normalizeCaption(clickedFeature.value?.appliedLegendName);
    return applied && legendRowIsNamed(applied, typed) ? applied : typed;
  };

  // The popup's Legend name, typed or picked from the list of color-rule groups.
  /** @param {DrawingState} drawing @param {LegendGroupPick} [joinGroup] The pick from the popup's list. */
  const commitLegendName = async (drawing, joinGroup) => {
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    if (!clickedFeature.value) return;

    // The popup's feature is required (`FeaturePopup.feat`): the pick's type is read from it.
    const feat = clickedFeature.value.feat;

    const requestedCaption = popupLegendCaption();
    const currentCaption =
      normalizeCaption(clickedFeature.value.appliedLegendName) || normalizeCaption(getEffectiveLegendCaption(feat));
    // The name the row is drawn with: typing it, or another name of the row, is no rename; the row's key, typed,
    // names a row drawn by another name back (OV-1216), also a type's "other" row drawn by the type's name (V-OD27).
    // The field as it opens holds that key too: untouched, it commits nothing.
    const currentName = normalizeCaption(legendRowName(currentCaption));
    const edited = takeLegendNameEdit(clickedFeature.value) || Boolean(joinGroup);

    if (!requestedCaption || (requestedCaption === currentCaption
      && (!edited || normalizeCaption(clickedFeature.value.legendName) !== currentCaption || currentName === currentCaption))) {
      clickedFeature.value.legendName = currentCaption;
      return;
    }

    // D-26: a feature that no Legend row draws ('') is named by itself, This feature only; its key names no row.
    await continueLegendRenameRequest(drawing, {
      source: 'popup',
      feat,
      oldCaption: currentName,
      // The Legend row the feature is drawn in, also when its own row is merged into another (D-28).
      sourceKey: drawnLegendRowKey(getCurrentSvg(), /** @type {PythonLegendKey} */ (currentCaption)),
      newCaption: requestedCaption,
      joinGroup,
      currentColor: getCurrentFeatureFillColor(drawing, feat),
      sourceScope: null
    });
  };

  // A pick from the list under the popup's Legend name joins the picked group:
  // the feature takes its name and its color (PD-OI-061 revision 4, OV-580). The pick keeps the group's identity
  // only; the commit finds the group (D-99).
  /** @param {DrawingState} drawing @param {ColorRuleGroupIdentity | null | undefined} group */
  const joinLegendGroup = async (drawing, group) => {
    if (!clickedFeature.value || !group) return;
    clickedFeature.value.legendName = group.name;
    await commitLegendName(drawing, { group: { name: group.name, color: group.color }, type: String(clickedFeature.value.feat.type) });
  };

  /** @param {DrawingState} drawing @param {LegendRenameChoice} choice */
  const chooseLegendRename = async (drawing, choice) => {
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    const pendingRequest = legendRenameDialog.pendingRequest;
    if (!pendingRequest || choice === 'cancel') {
      clearLegendRenameDialog(drawing, { restoreInput: true });
      return;
    }

    if (legendRenameDialog.mode === 'scope') {
      if (choice === 'single') {
        await continueLegendRenameRequest(drawing, {
          ...pendingRequest,
          sourceScope: 'single',
          targetResolution: null
        });
        return;
      }

      if (choice === 'group') {
        await continueLegendRenameRequest(drawing, {
          ...pendingRequest,
          sourceScope: 'group',
          targetResolution: null
        });
        return;
      }
    }

    if (legendRenameDialog.mode === 'target') {
      if (choice === 'merge') {
        await continueLegendRenameRequest(drawing, {
          ...pendingRequest,
          targetResolution: 'merge'
        });
        return;
      }

      if (choice === 'keep-both') {
        await continueLegendRenameRequest(drawing, {
          ...pendingRequest,
          targetResolution: 'keep-both'
        });
        return;
      }

      // PD-OI-061 scenario revision 6: Rename runs the rename again with the dialog's other name, in the scope
      // chosen before; a name that conflicts too asks again, in this dialog. A pick from the popup's list named
      // the group it joins; another name joins none. A name of the renamed row itself, as in its name field, is
      // no rename: it closes the dialog.
      if (choice === 'rename') {
        const renameTo = normalizeCaption(legendRenameDialog.renameTo);
        const oldCaption = normalizeCaption(pendingRequest.oldCaption);
        await continueLegendRenameRequest(drawing, {
          ...pendingRequest,
          newCaption: namesRowItself(legendRowIsNamed, pendingRequest.sourceKey, oldCaption, renameTo) ? oldCaption : renameTo,
          joinGroup: undefined,
          targetResolution: null
        });
        return;
      }
    }

    clearLegendRenameDialog(drawing, { restoreInput: true });
  };

  /** @param {DrawingState} drawing @param {number} idx @param {string} newCaption */
  const renameLegendEntry = async (drawing, idx, newCaption) => {
    const entry = drawing.legendEntries.value[idx];
    if (!entry) return;

    const requestedCaption = normalizeCaption(newCaption);
    const key = legendEntryKey(entry);
    // The row's name or drawn name is no rename; its key names a renamed row back (OV-1216). The name is the one
    // the Legend draws (`legendEntryName`), also a type's name on its "other" row (V-OD27).
    if (!requestedCaption || namesRowItself(legendRowIsNamed, key, normalizeCaption(legendEntryName(entry)), requestedCaption)) {
      return;
    }

    const shownColor = listedRowColor(drawing, entry);
    // The rename takes the row's features ("group"), or the row has none
    // ("manual"): a type's "other" row alone (`renamedRowFeatures`, D-23).
    await continueLegendRenameRequest(drawing, {
      source: 'legend',
      oldCaption: normalizeCaption(legendEntryName(entry)),
      sourceKey: key,
      newCaption: requestedCaption,
      currentColor: resolveColorToHex(shownColor) || shownColor || '#cccccc',
      features: renamedRowFeatures(legendRowDrawers(drawing, key), otherLegendRowType(key) !== null, legendRowFeatures)
    });
  };

  /** @param {DrawingState} drawing @param {FeatureStyleScopeChoice} choice */
  const handleColorScopeChoice = async (drawing, choice) => {
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    const { feat, color, matchingRule, legendName, existingCaptionColor, defaultColorChanges: shown } = featureStyleScopeDialog;
    if (choice === 'cancel' || !feat || !color) {
      clearFeatureStyleScopeDialog();
      return;
    }

    if (choice === 'rule') {
      if (matchingRule) await commitRuleWrite(reviseColorRules([matchingRule], { cap: matchingRule.cap ?? '', color }, null),
        msg('Change specific color rule'), { drawing, afterCommit: () => showClickedFeatureColor(feat, color) });
    } else if (choice === 'caption') {
      const targetLegendName = normalizeCaption(legendName) || normalizeCaption(getEffectiveLegendCaption(feat));
      if (!targetLegendName) {
        clearFeatureStyleScopeDialog();
        return;
      }
      // Every drawer of the row takes the color (OV-4211, OV-4213): the default colors of its dialog lines, and its
      // rules. The choice does what the dialog showed: when the row's default-color types changed since it opened (the
      // rules changed), the choice writes rules for the row's features.
      const shownTypes = shown.map((change) => change.type).join('\u0000');
      if (shownTypes === legendRowDefaultColorTypes(drawing, targetLegendName).join('\u0000')
        && await applyColorToLegendRow(drawing, /** @type {PythonLegendKey} */ (targetLegendName), color)) {
        showClickedFeatureColor(feat, color);
      } else {
        // The rows the Legend row stands for (D-35), so it stays one row.
        const siblings = legendRowFeatures(legendRowKeys(getCurrentSvg(), /** @type {PythonLegendKey} */ (targetLegendName)), feat);
        await applyColorToFeatureGroup(drawing, [feat, ...siblings], legendRowName(targetLegendName), color);
      }
    } else if (choice === 'displayLabel') {
      const displayLabel =
        normalizeCaption(featureStyleScopeDialog.displayLabel) || normalizeCaption(getDisplayedFeatureLabel(feat));
      if (!displayLabel) {
        clearFeatureStyleScopeDialog();
        return;
      }
      const displaySiblings = findFeaturesWithSameDisplayedLabel(feat, displayLabel);
      const allFeatures = [feat, ...displaySiblings];
      await applyColorToFeatureGroup(drawing, allFeatures, legendRowName(displayLabel), color);
    } else if (choice === 'single') {
      // The dialog holds the feature's row (a key) or a typed name: the name
      // is compared and written, so a feature that leaves its rule's row is
      // named by itself, never by the key of the row it leaves (OV-640).
      let singleCaption = legendRowName(legendName);
      if (featureStyleScopeDialog.siblingCount > 0 || (matchingRule && featureStyleScopeDialog.ruleMatchCount > 1)) {
        const ruleCaption = matchingRule ? (matchingRule.cap || matchingRule.val) : singleCaption;
        if (singleCaption === ruleCaption) {
          singleCaption = legendRowName(getIndividualFeatureLabel(feat));
        }
      }
      await setFeatureColor(drawing, feat, color, singleCaption);
    } else if (choice === 'annotationLabel') {
      const annotationLabel =
        normalizeCaption(featureStyleScopeDialog.annotationLabel) || normalizeCaption(getIndividualFeatureLabel(feat));
      if (!annotationLabel) {
        clearFeatureStyleScopeDialog();
        return;
      }
      const annotationSiblings = findFeaturesWithSameIndividualLabel(feat, annotationLabel);
      const allFeatures = [feat, ...annotationSiblings];
      await applyColorToFeatureGroup(drawing, allFeatures, legendRowName(annotationLabel), color);
    } else if (choice === 'useExisting') {
      if (existingCaptionColor) {
        const targetLegendName = normalizeCaption(legendName) || normalizeCaption(getEffectiveLegendCaption(feat));
        // The color a join into the row writes (`joinedGroupColor`, OV-3808): the type color value where a rule of
        // that value draws the row for the feature's type, so the feature stays in it after a palette change; any
        // other row, the color it shows.
        const name = String(findExistingColorForCaption(feat, legendName ?? '')?.rule.cap ?? legendName ?? '');
        const written = joinedGroupColor(drawing.manualSpecificRules, { name, color: existingCaptionColor }, feat.type, appliedFeatureColors(state));
        await setFeatureColor(drawing, feat, written, legendRowName(targetLegendName));
      }
    }

    clearFeatureStyleScopeDialog();
  };

  // The stroke edits write the editor intent only. The editor intent shows
  // them on the Result through the executor as one History step
  // (`editEditorIntent` in app/editor-intent.js), which records Python's strokes.
  /** @param {DrawingState} drawing @param {string | null | undefined} strokeColor @param {unknown} strokeWidth */
  const updateClickedFeatureStroke = (drawing, strokeColor, strokeWidth) => {
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    if (!clickedFeature.value) return false;
    const svg = getCurrentSvg();
    if (!svg) return false;

    const elements = getFeatureElements(svg, clickedFeature.value.svg_id);
    if (elements.length === 0) return false;
    const normalizedStrokeColor = strokeColor === null || strokeColor === undefined
      ? null
      : String(strokeColor).trim();
    const normalizedStrokeWidth = normalizeStrokeWidthValue(strokeWidth);
    if (normalizedStrokeColor === null && normalizedStrokeWidth === null) return false;
    const changed = featureStrokeElements(elements).some((element) => (
      (normalizedStrokeColor !== null && !strokeColorAttributeMatches(element, normalizedStrokeColor))
      || (normalizedStrokeWidth !== null && !strokeWidthAttributeMatches(element, normalizedStrokeWidth))
    ));
    if (!changed) return false;
    recordFeatureStrokeOverride(drawing, clickedFeature.value.feat || clickedFeature.value, {
      strokeColor: normalizedStrokeColor,
      strokeWidth: normalizedStrokeWidth,
      ...drawnFeatureStroke(elements)
    });

    if (normalizedStrokeColor !== null) clickedFeature.value.strokeColor = normalizedStrokeColor;
    if (normalizedStrokeWidth !== null) clickedFeature.value.strokeWidth = normalizedStrokeWidth;
    return true;
  };

  // A popup stroke edit names only the field the user changed; the other is
  // null, so it stays Python's or its Legend row's (OV-4370).
  /** @param {DrawingState} drawing @param {string | null} strokeColor @param {number | null} strokeWidth */
  const requestClickedFeatureStrokeChange = (drawing, strokeColor, strokeWidth) => {
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    if (!clickedFeature.value) return false;
    const feat = clickedFeature.value.feat;
    if (!feat) return false;

    const normalizedStrokeColor = String(strokeColor ?? '').trim() || null;
    if (normalizedStrokeColor === null && strokeWidth === null) return false;

    const scope = getFeatureStyleScope(feat, popupLegendCaption());
    if (!scope) return false;
    if (scope.needsDialog) {
      openFeatureStyleScopeDialog({
        kind: 'stroke',
        feat,
        scope,
        strokeColor: normalizedStrokeColor,
        strokeWidth
      });
      return false;
    }

    return updateClickedFeatureStroke(drawing, normalizedStrokeColor, strokeWidth);
  };

  /** @param {DrawingState} drawing */
  const resetClickedFeatureStroke = (drawing) => {
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    if (!clickedFeature.value) return false;
    const svg = getCurrentSvg();
    if (!svg) return false;

    const svgId = clickedFeature.value.svg_id;
    const feature = clickedFeature.value.feat || clickedFeature.value;
    const overrideKey = featureStrokeKey(feature, svgId);
    if (!overrideKey || !drawing.featureStrokeOverrides[overrideKey]) return false;
    // Without its own stroke edit, the feature shows its Legend row's stroke,
    // else the stroke Python drew.
    const rowStroke = legendRowStrokeOf(drawing, feature, svgId, strokeFieldsSet(null));
    const drawn = drawnFeatureStroke(getFeatureElements(svg, svgId));
    clickedFeature.value.strokeColor = rowStroke?.strokeColor || drawn.originalStrokeColor || '';
    clickedFeature.value.strokeWidth = rowStroke?.strokeWidth ?? normalizeStrokeWidthValue(drawn.originalStrokeWidth) ?? '';
    clearFeatureStrokeOverride(drawing, feature, svgId);
    return true;
  };

  /** @param {ColorFeatureOrPopup | null | undefined} featureLike */
  const getFeatureStrokeColorValue = (featureLike) => {
    const drawing = state.activeDrawing();
    const feature = featureLike?.feat || featureLike;
    const override = getFeatureOverride(drawing.featureStrokeOverrides, feature);
    return override && hasOwn(override, 'strokeColor')
      ? override.strokeColor
      : null;
  };

  /** @param {DrawingState} drawing @param {string | null} value */
  const setClickedFeatureStrokeColorValue = (drawing, value) => {
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    if (!clickedFeature.value) return false;
    const svg = getCurrentSvg();
    if (!svg) return false;
    const feature = clickedFeature.value.feat || clickedFeature.value;
    const elements = getFeatureElements(svg, clickedFeature.value.svg_id);
    if (value !== null) {
      const override = getFeatureOverride(drawing.featureStrokeOverrides, feature);
      if (
        !hasOwn(override, 'strokeColor')
        && colorsMatch(resolveColorToHex(value), resolveColorToHex(clickedFeature.value.strokeColor))
      ) {
        const normalizedValue = String(value || '').trim();
        if (updateClickedFeatureStroke(drawing, normalizedValue, null)) return true;
        if (elements.length === 0) return false;
        recordFeatureStrokeOverride(drawing, feature, { strokeColor: normalizedValue, ...drawnFeatureStroke(elements) });
        return true;
      }
      return requestClickedFeatureStrokeChange(drawing, value, null);
    }
    const key = featureStrokeKey(feature, clickedFeature.value.svg_id);
    const override = key ? drawing.featureStrokeOverrides[key] : null;
    if (!override || !hasOwn(override, 'strokeColor')) return false;
    const { strokeColor: _removed, ...kept } = override;
    setFeatureStroke(drawing.slices.paint, key, hasOwn(kept, 'strokeWidth') ? kept : null);
    // The color is the Legend row's where the row's stroke reaches the feature, whatever width it keeps (D-62).
    const rowStroke = legendRowStrokeOf(drawing, feature, clickedFeature.value.svg_id, strokeFieldsSet(kept));
    clickedFeature.value.strokeColor = rowStroke?.strokeColor || drawnFeatureStroke(elements).originalStrokeColor || '';
    return true;
  };

  /** @param {DrawingState} drawing @param {unknown} value */
  const setClickedFeatureStrokeWidthValue = (drawing, value) => {
    if (clickedFeature.value) clickedFeature.value.strokeWidthDraft = null; // The field shows the stored width again.
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    if (!clickedFeature.value) return false;
    const normalizedStrokeWidth = normalizeStrokeWidthValue(value);
    if (normalizedStrokeWidth === null || normalizedStrokeWidth === normalizeStrokeWidthValue(clickedFeature.value.strokeWidth)) return false;
    return requestClickedFeatureStrokeChange(drawing, null, normalizedStrokeWidth);
  };

  /** @param {DrawingState} drawing */
  const resetClickedFeatureFillColor = (drawing) => {
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    if (!clickedFeature.value || !svgContainer.value) return;

    /** @type {ColorFeature} */
    const feat = clickedFeature.value.feat;
    if (!feat) return;

    const defaultColor = appliedFeatureColorOf(state, feat.type);
    if (!defaultColor) {
      console.warn('No default color found for feature type:', feat.type);
      return;
    }

    // The dialog asks by the feature's Legend item, the row "Reset all" resets
    // (OV-3498): its name, and its other drawn features, as the Color Change
    // Scope dialog counts them (`drawnLegendItem`).
    const { key: caption, siblings } = drawnLegendItem(
      /** @type {PythonLegendKey} */ (normalizeCaption(getEffectiveLegendCaption(feat))), feat);

    if (siblings.length > 0) {
      resetColorDialog.show = true;
      resetColorDialog.caption = caption;
      resetColorDialog.siblingCount = siblings.length;
      return;
    }
    return withTargetRules(drawing, [], () => doResetFillColor(drawing, 'this'));
  };

  const closeResetColorDialog = () => closeAfterDialogChoice(() => { resetColorDialog.show = false; });

  /** @param {DrawingState} drawing @param {ResetColorChoice} choice */
  const handleResetColorChoice = async (drawing, choice) => {
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    await doResetFillColor(drawing, choice);
    closeResetColorDialog();
  };

  /** @param {DrawingState} drawing @param {ResetColorChoice} choice */
  const doResetFillColor = async (drawing, choice) => {
    /** @type {ColorFeature | undefined} */
    const feature = clickedFeature.value?.feat;
    if (!feature || choice === 'cancel') return false;
    const caption = getEffectiveLegendCaption(feature);
    // The reset color is the type color value: the feature follows its type's
    // color (palette and Default colors), also after either changes.
    // A type without a palette color has nothing to reset to.
    const color = appliedFeatureColorOf(state, feature.type) ? TYPE_COLOR_VALUE : '';
    if (choice === 'this_with_legend') return color ? setFeatureColor(drawing, feature, color, legendRowName(caption)) : false;
    // "Reset all" resets the features of the Legend item: the rules that draw
    // each row it stands for, by their keys (`drawnLegendItem`).
    const rowRules = new Set(ofLegendRow(getCurrentSvg(), drawnLegendRowKey(getCurrentSvg(), caption),
      getLegendRowRules.bind(null, drawing)));
    // "This feature only" takes back the `hash` rules that name the feature, in
    // Python: a rule another copy of it shares keeps coloring that copy. A
    // feature that another rule still colors takes the type color value by
    // itself, without a caption: the Legend reads it as a feature of no rule.
    /** @type {SpecificRuleBuild} */
    const reset = choice === 'all'
      ? (current) => current.filter(rule => !rowRules.has(rule))
      : groupColorRules([feature], color, '', 'reset');
    const applied = await commitRuleWrite(reset, msg('Reset feature color'), { drawing });
    if (applied) clickedFeature.value = null;
    return applied;
  };

  /** @param {unknown} features @returns {Array<ColorFeature & { svg_id: string }>} */
  const uniqueFeaturesBySvgId = (features) => {
    const seen = new Set();
    // The filter keeps only features with a non-empty svg_id.
    return /** @type {Array<ColorFeature & { svg_id: string }>} */ ((Array.isArray(features) ? features : []).filter((/** @type {ColorFeature | null | undefined} */ feature) => {
      const svgId = String(feature?.svg_id || '').trim();
      if (!svgId || seen.has(svgId)) return false;
      seen.add(svgId);
      return true;
    }));
  };

  /** @param {DrawingState} drawing @param {unknown} features @param {string} color @param {unknown} caption */
  const applyColorToSelectedFeatures = async (drawing, features, color, caption) => {
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    const targetFeatures = uniqueFeaturesBySvgId(features);
    const targetColor = resolveColorToHex(color) || String(color || '').trim();
    const targetCaption = normalizeCaption(caption);
    if (targetFeatures.length === 0 || !targetColor || !targetCaption) return false;
    await applyColorToFeatureGroup(drawing, targetFeatures, legendRowName(targetCaption), targetColor);
    return true;
  };

  /** @param {DrawingState} drawing @param {unknown} features @param {string | null} strokeColor @param {unknown} strokeWidth */
  const applyStrokeToSelectedFeatures = (drawing, features, strokeColor, strokeWidth) => {
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    const targetFeatures = uniqueFeaturesBySvgId(features);
    const svg = getCurrentSvg();
    if (targetFeatures.length === 0 || !svg) return false;

    const normalizedStrokeColor = String(strokeColor || '').trim();
    const normalizedStrokeWidth = normalizeStrokeWidthValue(strokeWidth);
    if (!normalizedStrokeColor && normalizedStrokeWidth === null) return false;

    let updatedCount = 0;
    targetFeatures.forEach((feature) => {
      const elements = getFeatureElements(svg, feature.svg_id);
      const needsUpdate = featureStrokeElements(elements).some((element) => (
        (normalizedStrokeColor && !strokeColorAttributeMatches(element, normalizedStrokeColor))
        || (normalizedStrokeWidth !== null && !strokeWidthAttributeMatches(element, normalizedStrokeWidth))
      ));
      if (!needsUpdate) return;
      recordFeatureStrokeOverride(drawing, feature, {
        strokeColor: normalizedStrokeColor || null,
        strokeWidth: normalizedStrokeWidth,
        ...drawnFeatureStroke(elements)
      });
      updatedCount += 1;
      if (clickedFeature.value?.svg_id === feature.svg_id) {
        if (normalizedStrokeColor) clickedFeature.value.strokeColor = normalizedStrokeColor;
        if (normalizedStrokeWidth !== null) clickedFeature.value.strokeWidth = normalizedStrokeWidth;
      }
    });
    return updatedCount > 0;
  };

  /** @param {DrawingState} drawing @param {string} caption @param {string | null} strokeColor @param {unknown} strokeWidth */
  const applyStrokeToLegendEntry = (drawing, caption, strokeColor, strokeWidth) => {
    const targetLegendEntry = findScopeLegendRow(drawing, caption);
    const svg = getCurrentSvg();
    if (!targetLegendEntry || !svg) return false;

    const normalizedStrokeColor = String(strokeColor || '').trim();
    const normalizedStrokeWidth = normalizeStrokeWidthValue(strokeWidth);
    if (!normalizedStrokeColor && normalizedStrokeWidth === null) return false;

    // Every row the Legend row stands for (D-35), so it stays one row.
    return legendRowKeys(svg, legendEntryKey(targetLegendEntry)).map((overrideKey) => {
      const previousOverride = drawing.legendStrokeOverrides[overrideKey] || {};
      const nextOverride = { ...previousOverride };
      if (
        !hasOwn(previousOverride, 'strokeColor')
        && !hasOwn(previousOverride, 'strokeWidth')
      ) {
        Object.assign(nextOverride, drawnLegendRowStroke(svg, overrideKey));
      }
      if (normalizedStrokeColor) nextOverride.strokeColor = normalizedStrokeColor;
      if (normalizedStrokeWidth !== null) nextOverride.strokeWidth = normalizedStrokeWidth;
      const stateChanged =
        !colorsMatch(previousOverride.strokeColor, nextOverride.strokeColor)
        || normalizeStrokeWidthValue(previousOverride.strokeWidth)
          !== normalizeStrokeWidthValue(nextOverride.strokeWidth);
      if (stateChanged) setLegendStroke(drawing.slices.paint, overrideKey, nextOverride);
      return stateChanged;
    }).some(Boolean);
  };

  /** @param {DrawingState} drawing @param {FeatureStyleScopeChoice} choice */
  const handleStrokeScopeChoice = (drawing, choice) => {
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    const {
      feat,
      strokeColor,
      strokeWidth,
      matchingRule,
      legendName,
      displayLabel,
      annotationLabel
    } = featureStyleScopeDialog;
    if (choice === 'cancel' || !feat || (!strokeColor && strokeWidth === null)) {
      clearFeatureStyleScopeDialog();
      return false;
    }

    /** @type {ColorFeature[]} */
    let targetFeatures = [];
    let legendCaption = '';
    if (choice === 'rule' && matchingRule) {
      targetFeatures = /** @type {ColorFeature[]} */ (extractedFeatures.value).filter((candidate) => (
        ruleMatchesFeature(candidate, matchingRule)
      ));
      legendCaption = normalizeCaption(matchingRule.cap);
    } else if (choice === 'caption') {
      // An open dialog holds the feature's row (a key) or a typed name (`openFeatureStyleScopeDialog`),
      // read as a key as the fill choice reads it.
      targetFeatures = [feat, ...legendRowFeatures(legendRowKeys(getCurrentSvg(), /** @type {PythonLegendKey} */ (legendName)), feat)];
      legendCaption = normalizeCaption(legendName);
    } else if (choice === 'displayLabel') {
      targetFeatures = [feat, ...findFeaturesWithSameDisplayedLabel(feat, displayLabel)];
    } else if (choice === 'annotationLabel') {
      targetFeatures = [feat, ...findFeaturesWithSameIndividualLabel(feat, annotationLabel)];
    } else if (choice === 'single') {
      targetFeatures = [feat];
    }

    const featureChanged = applyStrokeToSelectedFeatures(drawing, targetFeatures, strokeColor, strokeWidth);
    const legendChanged = legendCaption
      ? applyStrokeToLegendEntry(drawing, legendCaption, strokeColor, strokeWidth)
      : false;
    clearFeatureStyleScopeDialog();
    return featureChanged || legendChanged;
  };

  /**
   * @param {DrawingState} drawing
   * @param {ColorFeature} feature
   * @param {string} color
   * @param {LegendRowName | null} [customCaption] The name to caption the feature's rule with.
   */
  const setFeatureColor = async (drawing, feature, color, customCaption = null) => {
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    if (!feature || !getFeatureQualifier(feature)) return false;
    // The name given, else the feature's own label (a feature of no Legend row, D-26, has no name to give).
    const caption = legendRowName(normalizeCaption(customCaption || getIndividualFeatureLabel(feature)));
    if (!caption || featureColorAssignmentMatches(drawing, feature, color, caption)) return false;
    return applyColorToFeatureGroup(drawing, [feature], caption, resolveColorToHex(color) || color, 'features');
  };

  /** @param {DrawingState} drawing @param {ColorFeature} feature @param {string | null} value @param {LegendRowName | null} [customCaption] */
  const setFeatureColorValue = async (drawing, feature, value, customCaption = null) => {
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    if (!feature) return false;
    if (value === null) {
      return commitRuleWrite(groupColorRules([feature], '', '', 'reset'), msg('Reset feature color'), { drawing });
    }
    if (String(value).trim().toLowerCase() === 'none') {
      // No fill is a color: its rule is named by the row the figure draws the feature in ('' for none).
      return setFeatureColor(drawing, feature, 'none', customCaption || legendRowName(getEffectiveLegendCaption(feature)));
    }
    return setFeatureColor(drawing, feature, value, customCaption);
  };

  // The dialog's kind decides at call time which rules the choice prepares.
  const strokeScopeChoice = strokeAction(handleStrokeScopeChoice);
  const colorScopeChoice = colorAction(handleColorScopeChoice);

  return {
    // OV-161: Cancel of a scope dialog only closes it: no rule matching, no
    // History step (app/history-wrappers.js answers Cancel outside `runUndoable`).
    cancelFeatureStyleScope: clearFeatureStyleScopeDialog,
    cancelLegendRename: () => clearLegendRenameDialog(state.activeDrawing(), { restoreInput: true }),
    cancelResetColor: closeResetColorDialog,
    handleColorScopeChoice: colorScopeChoice,
    /** @param {[choice: FeatureStyleScopeChoice]} args */
    handleFeatureStyleScopeChoice: (...args) => (featureStyleScopeDialog.kind === 'stroke' ? strokeScopeChoice : colorScopeChoice)(...args),
    handleLegendNameCommit: colorAction((drawing) => commitLegendName(drawing), { targetRules: false }),
    handleLegendRenameChoice: colorAction(closingDialogOnRefusal(chooseLegendRename, clearLegendRenameDialog)),
    renameLegendEntry: colorAction(renameLegendEntry),
    requestFeatureColorChange: colorAction(requestFeatureColorChange, { targetRules: false }),
    joinLegendGroup: colorAction(joinLegendGroup, { targetRules: false }),
    handleResetColorChoice: colorAction(handleResetColorChoice),
    // Its rules are Python's synthesis, which Python verified and the commit
    // prepares; a hash rule per selected feature would be matched for nothing.
    applyColorToSelectedFeatures: colorAction(applyColorToSelectedFeatures, { targetRules: false }),
    applyStrokeToSelectedFeatures: strokeAction(applyStrokeToSelectedFeatures),
    resetClickedFeatureFillColor: colorAction(resetClickedFeatureFillColor, { targetRules: false }),
    resetClickedFeatureStroke: strokeAction(resetClickedFeatureStroke),
    getFeatureStrokeColorValue,
    setClickedFeatureStrokeColorValue: strokeAction(setClickedFeatureStrokeColorValue),
    setClickedFeatureStrokeWidthValue: strokeAction(setClickedFeatureStrokeWidthValue),
    setFeatureColor: colorAction(setFeatureColor),
    setFeatureColorValue: colorAction(setFeatureColorValue),
    updateClickedFeatureColor: colorAction(updateClickedFeatureColor, { targetRules: false }),
    updateClickedFeatureStroke: strokeAction(updateClickedFeatureStroke),
    /** @param {string} key */
    legendRowDefaultColorChanges: (key) => legendRowDefaultColorChanges(state.activeDrawing(), key),
    // The features the Legend row of `key` colors: those of every row it stands for (a merged row's too).
    /** @param {PythonLegendKey} key */
    countLegendRowFeatures: (key) => legendRowFeatures(legendRowKeys(getCurrentSvg(), key)).length,
    preparedLegendRowDefaultColorTypes: colorAction(legendRowDefaultColorTypes, { targetRules: false }),
    setLegendRowColor: colorAction(applyColorToLegendRow, { targetRules: false })
  };
};
