// @ts-check
/** @import { FeatureCatalogAdmission } from '../services/feature-catalog.js' */
/** @import { GenerationResponse } from '../services/diagram-generation.js' */
/** @import { LegendStrokeOperation, LegendStrokeReach, SavedFeatureColorEdit, SavedStrokeEdit, SvgAdmissionRuntime, SvgResultEntry, SvgResultTransform } from '../services/svg-result-ingestion.js' */
/** @import { PythonLegendKey, PythonLegendRow, RenderedFeatureId, SwatchColor } from '../services/legend-svg.js' */
/** @import { FeatureLegendRow, FeatureTypeColors, LegendRowContext, LegendRowFeature, SpecificColorRule } from '../services/specific-color-rules.js' */
/** @import { DrawnTrack, TrackLegendRows } from '../services/track-legend-rows.js' */
/** @import { DrawingState, WebState } from '../state.js' */
/** @import { ShownSetLegend } from '../services/artifact-slot.js' */
/** @import { LegendCaption, UserLegendColor } from '../services/drawing/paint.js' */
/** @import { DisplayedLegendState } from '../services/feature-visibility.js' */
/** @import { AddressedFeature } from '../services/feature-override-identity.js' */
import { appliedFeatureColors, paletteFeatureColor, readCommittedPaint, ruleFill, samePaint } from '../utils/color-utils.js';
import { hasOwnEntry } from '../utils/own-entry.js';
import { defaultLegendKeyOrder, ownLegendColor, ownStrokeFieldsOf, styledLegendCaptions } from '../services/legend-svg.js';
import { legendEntryKey } from '../services/drawing/paint.js';
import { cloneJsonValue } from '../services/json-clone.js';
import { featureRowTargets } from '../services/feature-catalog.js';
import { overrideKeyTargets } from '../services/feature-identity.js';
import { labelSourceTextsByResult, recordLabelSourceTexts } from '../services/preview-affordances.js';
import { ruleMatcher } from '../services/rule-matchers.js';
import { drawnFeatureRowKeys, drawnRuleMatches, featureColorEditColor, inRuleGroup, legendRowType, resultLegendRowContexts, resultsRuleRowKeys, ruleLegendCaptions, ruleRowFills } from '../services/specific-color-rules.js';
import { trackLegendRows, trackRowColor } from '../services/track-legend-rows.js';
import { recordStructuralMetric } from '../services/runtime-test-hooks.js';
import { computed } from '../utils/reactivity.js';
import {
  displayedLegendRowContext, displayedPythonLegendRows, displayedRenderedIds, displayedSharedLegendKeys, drawnFeaturesOf, resolveFeatureDrawn
} from '../services/feature-visibility.js';
import {
  admitCurrentGeneratedResults
} from '../services/svg-result-ingestion.js';
/** @import { CanonicalFeatureOverride } from '../contracts/request.generated.js' */

import { draftLegendRows, editedLegendRowOrder, normalizedLegendEntries } from '../services/legend-draft-rows.js';
/** @import { LegendEntryInput, NormalizedLegendEntry } from '../services/legend-draft-rows.js' */

/**
 * The committed editor state a direct mutation plan compiles. Python and the
 * editor owners define the row shapes (R7).
 * @typedef {object} EditorPlanOptions
 * @property {EditorAddressing} catalogAdmission The feature catalog's admission, or the addressing of
 *   a Result without a catalog (`displayedFeatureAddressing`).
 * @property {Record<string, SavedFeatureColorEdit>} [featureColorOverrides]
 * @property {Record<string, SavedStrokeEdit>} [featureStrokeOverrides]
 * @property {Record<string, CanonicalFeatureOverride & { labelSourceText?: string | null }>} [featureOverrides]
 *   The drawing's draft rows: a row's Web-only `labelSourceText` is the source text its labels record.
 * @property {readonly (LegendEntryInput | null | undefined)[]} [legendEntries]
 * @property {readonly (LegendEntryInput | null | undefined)[]} [deletedLegendEntries]
 * @property {string[]} [originalLegendOrder]
 * @property {boolean} [legendOrderEdited] Whether the listed order is the user's own, as the order acts recorded it
 *   (`legendOrderEdited` of the paint slice); an edited order is replayed over the renderer's slots (D-08).
 * @property {readonly string[]} [pythonRowKeys] The keys of the rows Python drew in every Result of the drawing
 *   (`pythonLegendRowKeys`), which the request read: an edited order is replayed as the request sends it
 *   (`editedLegendRowOrder`), so a row only another Result of a batch draws keeps its place there (OV-4482).
 * @property {boolean} [sourceReplaced]
 * @property {Iterable<string>} [addedLegendCaptions] Captions the renderer drew without a manual rule.
 * @property {Iterable<string>} [unrequestedDepthCaptions] Captions of Depth series the request left out (Show Depth off); Python cannot name their rows (OV-81).
 * @property {readonly (LegendEntryInput | null | undefined)[]} [dormantLegendEntries] OV-120: renamed rows an earlier Generate did not draw. Their
 *   renames and styles apply where this Result draws the row again.
 * @property {Record<string, unknown>} [legendColorOverrides]
 * @property {Record<string, SavedStrokeEdit>} [legendStrokeOverrides]
 * @property {readonly Partial<SpecificColorRule>[]} [manualSpecificRules]
 * @property {FeatureTypeColors} paletteColors The type colors the Results were drawn in (Generate's: its request's,
 *   `appliedFeatureColors` of the palette the render draws), in which each Result's rule rows are keyed with the
 *   features it renders (`resultLegendRowContexts`) and the Legend row of each feature is decided (a rule named like
 *   its type's "other" row); a live preview keys them in its own palette and features, read from the same owners.
 * @property {string[] | null} [replayDefaultLegendOrder]
 * @property {SvgResultTransform[]} [resultTransforms] One transform per Result, by index.
 * @property {SvgResultTransform | null} [transformSvg] A transform applied to every Result.
 * @property {LivePreview | null} [livePreview] The draft's palette, specific-color rules, and Feature
 *   visibility as the displayed Result previews them. Generate leaves it out: Python drew them.
 */

/**
 * What Python draws from the draft at Generate, previewed live on the
 * displayed Result for the operation domains it shows (`domains`): the
 * applied palette, the specific-color rules through their prepared matches
 * (Python's, R4), and whether each rendered feature is drawn
 * (`resolveFeatureDrawn`). The compile runs only the stages those domains
 * need (`COMPILE_STAGES`).
 * @typedef {object} LivePreview
 * @property {readonly string[]} domains
 * @property {Record<string, string>} paletteColors
 * @property {ReturnType<typeof import('../services/feature-visibility.js').featureDrawnContext> | null} drawnContext
 *   `featureDrawnContext` of the drawing; read when `domains` has featureVisibility.
 * @property {RuleLegendRows | null} [ruleRows] The Legend rows a rule commit shows at once.
 * @property {ReadonlyMap<PythonLegendKey, PythonLegendRow>} [pythonRows] Python's Legend rows of the
 *   displayed Result (`pythonLegendRows`), by which the draft allocates a rule's row (N-06).
 * @property {LegendRowContext['features']} [features] The features the displayed Result draws
 *   (`displayedLegendRowContext`), whose rule matches decide the rows Python leaves out.
 * @property {readonly DrawnTrack[]} drawnTracks The tracks of the request that drew the displayed Result
 *   (`drawnTracks`), which give a track's row its fill.
 * @property {ReadonlySet<PythonLegendKey>} [sharedLegendKeys] Python's keys of the displayed Result that no
 *   row draws (`displayedLegendRowContext`), by which a track's row is told from a row it shares.
 */

/**
 * The Legend rows of a rule commit until Python draws them (`prepareFileLegendEntries`):
 * the rows its rules add, each before the row it replaces, the rows they retire, and, when
 * Python's answer moves a listed row in the default order, the keys of the rows in that order.
 * @typedef {{ add: Array<{ caption: string, name?: string, color: string, before?: string }>, retire: string[],
 *   order?: string[] }} RuleLegendRows
 */

/**
 * What the compile reads of a feature catalog's admission.
 * @typedef {FeatureCatalogAdmission | ReturnType<typeof import('../services/feature-override-identity.js').displayedFeatureAddressing>} EditorAddressing
 */

/**
 * `replacedResults`: the Results a label rerender draws again; its Results continue their lines (composition offsets).
 * @typedef {EditorPlanOptions & SvgAdmissionRuntime & {
 *   generationResponse: GenerationResponse, catalogAdmission: FeatureCatalogAdmission, replacedResults?: readonly SvgResultEntry[] | null
 * }} CandidateCommitOptions
 */

/** @param {unknown} value */
const text = (value) => String(value ?? '').trim();
/**
 * @param {unknown} object
 * @param {string} key
 */
const hasOwn = (object, key) => Object.prototype.hasOwnProperty.call(object || {}, key);

// A committed paint is read with the Default colors domain (D-41).
/**
 * @param {unknown} value
 * @param {string} label
 */
const normalizePaint = (value, label) => {
  const color = readCommittedPaint(value);
  if (color !== null) return color;
  throw new Error(`Invalid ${label} override in the committed editor state.`);
};

// A feature's fill: the one its rule draws it in (`ruleFill`: a rule of the
// type color value, its type's), else, without a rule, its palette fill
// (`paletteFeatureColor`); null keeps what Python drew, for a palette with
// neither the type nor a `default`.
/** @param {Readonly<Record<string, string>>} palette @param {unknown} type @param {Partial<SpecificColorRule> | null} rule */
const featureFill = (palette, type, rule) => {
  const color = rule ? ruleFill(rule.color, type, palette) : paletteFeatureColor(palette, type);
  return color === undefined ? null : normalizePaint(color, 'feature fill');
};

/** @param {unknown} value */
const normalizeStrokeWidth = (value) => {
  if (value === null || value === undefined || value === '') return null;
  const width = Number(value);
  if (!Number.isFinite(width) || width < 0) {
    throw new Error('Invalid stroke width override in the committed editor state.');
  }
  return width;
};

/**
 * The rows of the planner's operations, one shape per domain. Every row names
 * its feature by `renderedId`, or its Legend row by `caption` (Python's key
 * or an editor row's own key). A live feature fill of `color: null` keeps the
 * fill the Result shows.
 * @typedef {{ renderedId: string, color: string | null }} FeatureFillOperation
 * @typedef {{ renderedId: string, strokeColor: string, strokeWidth: number | null }} FeatureStrokeOperation
 * @typedef {{ renderedId: string, mode: 'on' | 'off' }} FeatureVisibilityOperation
 * @typedef {{ renderedId: string, value: string }} LabelTextOperation
 * @typedef {{ renderedId: string, mode: 'on' | 'off' }} LabelVisibilityOperation
 * @typedef {{ caption: PythonLegendKey, color: string, allowMissing: boolean }} LegendFillOperation
 * @typedef {{ from: string, to: string, allowMissing: boolean }} LegendRenameOperation
 * @typedef {{ caption: string, allowMissing: boolean, retire?: boolean }} LegendDeleteOperation
 * @typedef {{ caption: string, name?: string, color: string, xPos: number | null, yPos: number | null, ifAbsent?: boolean, before?: string }} LegendAddOperation
 *   `caption`: the row's key. `name`: its name where that is not the key (a rule's row: the rule's caption).
 * @typedef {{ captions: readonly string[] }} LegendOrderOperation
 */

/**
 * The planner's mutable form of one Result's operations (the shape
 * services/svg-result-ingestion.js declares as `SvgMutationOperations`).
 * @typedef {{
 *   featureFills: FeatureFillOperation[], featureStrokes: FeatureStrokeOperation[],
 *   featureVisibility: FeatureVisibilityOperation[], labelText: LabelTextOperation[],
 *   labelVisibility: LabelVisibilityOperation[], legendFills: LegendFillOperation[],
 *   legendRenames: LegendRenameOperation[], legendDeletes: LegendDeleteOperation[],
 *   legendAdds: LegendAddOperation[], legendOrder: LegendOrderOperation[],
 *   legendStrokes: LegendStrokeOperation[], callerTransforms: SvgResultTransform[]
 * }} MutableOperations
 */

/** @returns {MutableOperations} */
const emptyOperations = () => ({
  featureFills: [],
  featureStrokes: [],
  featureVisibility: [],
  labelText: [],
  labelVisibility: [],
  legendFills: [],
  legendStrokes: [],
  legendRenames: [],
  legendDeletes: [],
  legendAdds: [],
  legendOrder: [],
  callerTransforms: []
});

/** @param {Readonly<MutableOperations>} operations */
const operationCount = (operations) => Object.values(operations)
  .reduce((total, entries) => total + entries.length, 0);

/** @param {MutableOperations} operations */
const freezeOperations = (operations) => {
  Object.values(operations).forEach((entries) => {
    entries.forEach((entry) => {
      if (entry && typeof entry === 'object') Object.freeze(entry);
    });
    Object.freeze(entries);
  });
  return Object.freeze(operations);
};

/**
 * @template {keyof MutableOperations} D
 * @param {readonly MutableOperations[]} operationsByResult
 * @param {readonly number[]} resultIndexes
 * @param {D} domain
 * @param {MutableOperations[D][number]} operation
 */
const addToResults = (operationsByResult, resultIndexes, domain, operation) => {
  resultIndexes.forEach((resultIndex) => {
    const target = operationsByResult[resultIndex];
    // A domain's array holds the rows of that domain (MutableOperations).
    if (target) /** @type {MutableOperations[D][number][]} */ (target[domain]).push(
      typeof operation === 'function' ? operation : { ...operation }
    );
  });
};

/**
 * @param {unknown} override
 * @param {readonly Partial<SpecificColorRule>[]} manualSpecificRules
 */
const matchingRuleDerivedFill = (override, manualSpecificRules) => {
  if (!override || typeof override !== 'object') return false;
  // A non-null object: a field it lacks reads as undefined.
  const { caption, color } = /** @type {{ caption?: unknown, color?: unknown }} */ (override);
  if (!text(caption) || !text(color)) return false;
  const group = { cap: text(caption), color: text(color) };
  return (Array.isArray(manualSpecificRules) ? manualSpecificRules : []).some((rule) => inRuleGroup(group, rule));
};

// The Legend row caption a feature color edit names its feature into
// (`LegendRowReach.namedIds`): the edit's caption when no rule draws the edit.
// Python draws a rule's feature in the row it draws for the rule (N-06), whose
// key the allocation gives, never the rule's caption (OV-292 A, R15-6).
/**
 * @param {unknown} override A `featureColorOverrides` value.
 * @param {readonly Partial<SpecificColorRule>[]} rules
 * @returns {LegendCaption | ''}
 */
export const namedLegendCaption = (override, rules) => (
  override && typeof override === 'object' && !matchingRuleDerivedFill(override, rules)
    ? /** @type {LegendCaption} */ (text(/** @type {{ caption?: unknown }} */ (override).caption))
    : ''
);

// The Legend row a feature color edit puts its feature in, as Generate draws
// it: the row the edit names (`namedLegendCaption`), else the row of the rule
// the edit's caption and color are (its key: the allocation's); undefined for
// an edit without a caption, which leaves the feature in its rule's row. The
// compile and the feature popup read it.
/**
 * @param {unknown} override A `featureColorOverrides` value.
 * @param {readonly Partial<SpecificColorRule>[]} rules
 * @returns {Exclude<FeatureLegendRow, null> | undefined}
 */
export const editLegendRow = (override, rules) => {
  // A color string has no `caption`: the read is undefined.
  const edit = /** @type {{ caption?: unknown, color?: unknown } | null} */ (override);
  const caption = text(edit?.caption);
  if (!caption) return undefined;
  return namedLegendCaption(override, rules) === caption
    ? /** @type {PythonLegendKey} */ (caption)
    : { cap: caption, color: text(edit?.color) };
};

// What a Legend row stroke reaches in each Result besides the row's own
// lists (`LegendStrokeReach`): the fields each feature's own stroke edits set
// (`ownStrokeFieldsOf`), which the row leaves to the feature (D-62), and the
// row each feature the Result draws is in (`drawnFeatureRowKeys`),
// keyed by the executor against the Result's own Python rows. The features
// and type colors are the Result's Legend state (`compiledRuleRowContexts`:
// the live preview's, else each Result's catalog features, whose matches a
// render prepares before its commit, app/run-analysis.js).
/**
 * @param {{ operationsByResult: readonly MutableOperations[], contexts: readonly LegendRowContext[],
 *   editRows: ReadonlyMap<RenderedFeatureId, FeatureLegendRow> }} source
 *   `contexts`: each Result's Legend state, by index; `editRows`: the row a color edit puts each rendered feature in
 *   (`editLegendRow`).
 * @returns {(resultIndex: number) => Pick<LegendStrokeReach, 'ownStrokes' | 'featureRows'>}
 */
const strokeReachesOf = ({ operationsByResult, contexts, editRows }) => {
  /** @type {Map<number, Pick<LegendStrokeReach, 'ownStrokes' | 'featureRows'>>} */
  const byResult = new Map();
  /** @param {LegendRowFeature} feature */
  const editRowOf = (feature) => editRows.get(/** @type {RenderedFeatureId} */ (text(feature.svg_id)));
  return (resultIndex) => {
    const known = byResult.get(resultIndex);
    if (known) return known;
    const context = contexts[resultIndex];
    /** @type {LegendRowFeature[]} */
    const features = [...(context.features ?? [])];
    const reach = {
      ownStrokes: ownStrokeFieldsOf(operationsByResult[resultIndex].featureStrokes.map((stroke) => (
        /** @type {const} */ ([/** @type {RenderedFeatureId} */ (stroke.renderedId), stroke])
      ))),
      /** @param {ReadonlyMap<PythonLegendKey, PythonLegendRow>} pythonRows */
      featureRows: (pythonRows) => {
        const rows = drawnFeatureRowKeys({ ...context, pythonRows, features }, { editRowOf });
        return features.flatMap((feature) => {
          const id = /** @type {RenderedFeatureId} */ (text(feature.svg_id));
          return id ? [/** @type {const} */ ([id, rows.keyOf(feature)])] : [];
        });
      }
    };
    byResult.set(resultIndex, reach);
    return reach;
  };
};


// The color Python gives a Legend row it draws by itself: a track's row by
// the slot that draws it (`trackRowColor`: the slot's own color, else the
// palette's; OV-484), else the palette color of the feature type the row
// names (`legendRowType`): a drawn type's color is its features'
// (`paletteFeatureColor`, the palette's `default` for an unlisted type;
// OV-3114).
/**
 * @param {PythonLegendKey} key @param {Record<string, string>} palette @param {TrackLegendRows} trackRows
 * @param {ReadonlySet<string>} drawnTypes
 */
const paletteLegendColor = (key, palette, trackRows, drawnTypes) => {
  const track = trackRows.get(key);
  if (track) return trackRowColor(track, palette);
  const type = legendRowType(key, [...drawnTypes, ...Object.keys(palette)]);
  return (drawnTypes.has(type) ? paletteFeatureColor(palette, type) : palette[type]) || '';
};

// The color the draft gives the features of a Legend row (its Python key)
// where a displayed Result predates the draft: its rules' color, else its
// palette color, as Python draws them. A rule's row is the key Python draws
// for it ("<caption> [<fill>]" when the caption is written with several colors
// or names a row of another swatch, so a row has the rules of one color),
// allocated from what Python drew for its rows, never from their swatches
// (R15-4), nor a row its caption only spells. The live
// compile shows it on rows without a Legend color of their own.
/**
 * @param {{ rules: readonly Partial<SpecificColorRule>[], pythonRows?: ReadonlyMap<PythonLegendKey, PythonLegendRow>,
 *   features?: LegendRowContext['features'], originalLegendOrder: readonly string[], paletteColors: Record<string, string>,
 *   drawnTracks: readonly DrawnTrack[], sharedLegendKeys?: ReadonlySet<PythonLegendKey> }} draft
 *   `features`: the features the displayed Result draws, whose rule matches decide the rows Python leaves out (OV-306)
 *   and the rules that draw a row (`drawnRuleMatches`, OV-1988).
 *   `sharedLegendKeys`: `trackLegendRows`'s, of the displayed Result.
 * @returns {{ ruleCaptions: PythonLegendKey[], rowOf: ReturnType<typeof ruleLegendCaptions>,
 *   colorOf: (key: PythonLegendKey) => SwatchColor | null }} `rowOf`: the key of the row a rule is drawn in.
 */
export const draftLegendRowColors = ({ rules, pythonRows = new Map(), features = [], originalLegendOrder, paletteColors, drawnTracks, sharedLegendKeys }) => {
  const trackRows = trackLegendRows(drawnTracks, pythonRows, sharedLegendKeys);
  const drawnTypes = new Set(Array.from(features, (feature) => text(feature?.type)));
  // Read once for both readers: the row keys (`rowsLeftOut`) and the rules that draw a row.
  const ruleMatches = rules.some((rule) => text(rule?.cap)) ? drawnRuleMatches({ rules, features, palette: paletteColors }) : undefined;
  const rowOf = ruleLegendCaptions({
    rules: [...rules], pythonRows, features, palette: paletteColors, originalLegendOrder: [...originalLegendOrder]
  }, ruleMatches);
  /** @type {Map<PythonLegendKey, string>} */
  const ruleColors = new Map();
  // A rule whose group colors no drawn feature draws no row: its caption's
  // row keeps Python's color (OV-1988). While a drawn feature's match is
  // unknown, every captioned rule colors its row, as before: an unknown match
  // is never read as a miss.
  /** @type {(rule: Partial<SpecificColorRule>) => boolean} */
  const draws = ruleMatches ? (rule) => !ruleMatches.known || ruleMatches.rows.drawsRow(rule) : () => false;
  // A rule of the type color value colors its row in its type's color (`ruleRowFills`).
  const fills = { palette: paletteColors, types: [...drawnTypes] };
  rules.forEach((rule) => {
    if (!text(rule?.cap) || !draws(rule)) return;
    ruleRowFills(rule, fills).forEach((row) => {
      const key = rowOf(row);
      if (!ruleColors.has(key)) ruleColors.set(key, text(row.color));
    });
  });
  return {
    ruleCaptions: [...ruleColors.keys()],
    rowOf,
    colorOf: (key) => {
      const color = normalizePaint(ruleColors.get(key) || paletteLegendColor(key, paletteColors, trackRows, drawnTypes), 'legend color');
      return color ? /** @type {SwatchColor} */ (color) : null;
    }
  };
};

// OV-276, OV-282 (D-26): the swatch color of each Legend panel row that the
// palette, the rules or a slot color, listed and deleted by its row key: a row
// of Python's without a Legend color of its own takes the color the live
// compile's `legendFills` stage gives its Python key (`draftLegendRowColors`).
// Nothing writes it into the rows, which are inputs of the rule preparation.
/**
 * @param {Pick<EditorPlanOptions, 'legendEntries' | 'deletedLegendEntries' | 'dormantLegendEntries' | 'originalLegendOrder'>
 *   & { legendColorOverrides: Readonly<Record<string, unknown>>, rules: readonly Partial<SpecificColorRule>[],
 *   pythonRows: ReadonlyMap<PythonLegendKey, PythonLegendRow>, features?: LegendRowContext['features'], paletteColors: Record<string, string>,
 *   drawnTracks: readonly DrawnTrack[], sharedLegendKeys?: ReadonlySet<PythonLegendKey> }} draft
 * @returns {{ listed: Map<PythonLegendKey, SwatchColor>, deleted: Map<PythonLegendKey, SwatchColor> }}
 */
export const draftLegendPanelColors = ({ legendColorOverrides, rules, pythonRows, features, paletteColors, drawnTracks, sharedLegendKeys, ...legend }) => {
  const rows = draftLegendRows(legend);
  const draft = draftLegendRowColors({
    rules, pythonRows, features, originalLegendOrder: [...rows.originalCaptions], paletteColors, drawnTracks, sharedLegendKeys
  });
  /** @param {PythonLegendKey} key */
  const paletteColor = (key) => (
    hasOwnEntry(legendColorOverrides, key) || !rows.originalCaptions.has(key) ? null : draft.colorOf(key)
  );
  /** @type {Map<PythonLegendKey, SwatchColor>} */
  const listed = new Map();
  rows.currentEntries.forEach((entry) => {
    const key = legendEntryKey(entry);
    const color = rows.styledRow(key) ? paletteColor(key) : null;
    if (color) listed.set(key, color);
  });
  /** @type {Map<PythonLegendKey, SwatchColor>} */
  const deleted = new Map();
  normalizedLegendEntries(legend.deletedLegendEntries || []).forEach((entry) => {
    const key = legendEntryKey(entry);
    const color = paletteColor(key);
    if (color) deleted.set(key, color);
  });
  return { listed, deleted };
};

/**
 * The color a Legend row shows (`legendRowColorOf`). The row is read by its key (`legendEntryKey`) and the
 * color it holds (`UserLegendColor`), as every Legend list holds them.
 * @typedef {(entry: { readonly caption?: unknown, readonly originalCaption?: unknown, readonly color?: string } | null | undefined)
 *   => SwatchColor | UserLegendColor | undefined} LegendRowColorOf
 */
/**
 * The colors the rows of a drawing's Legend lists show on the displayed Result (`displayedLegendRowColors`).
 * @typedef {{ listed: LegendRowColorOf, deleted: LegendRowColorOf }} LegendRowColors
 */
/**
 * The composition root's reader of the colors a drawing's Legend rows show: the one reader of the
 * color a Legend row shows for the owners that compare, offer or restore it. Only the shown drawing
 * has a displayed Result, so only its rows can show a derived color (`displayedLegendRowColors`, the
 * cached computed of the Legend panel); the rows of a drawing that is not shown show the colors of
 * the owners its kept Result has (`keptLegendRowColors`).
 * @typedef {(drawing: DrawingState) => LegendRowColors} ReadLegendRowColorsPort
 */

// OV-282 (D-26): the one reader of the color a Legend row of the displayed
// Result shows, listed or deleted (`legendRowColorOf`). The Legend panel, "Use
// existing color", the rename and color requests, the rows a rule commit owns
// and the OV-644 conflict test, and Restore read it. No palette edit writes a
// row's color, and no row holds Python's swatch.
/**
 * @typedef {DisplayedLegendState & Parameters<typeof appliedFeatureColors>[0]
 *   & Pick<WebState, 'svgContent' | 'originalLegendOrder' | 'originalLegendColors'>} LegendRowColorState
 * @typedef {Parameters<typeof displayedLegendRowContext>[1] & Pick<DrawingState,
 *   'legendEntries' | 'deletedLegendEntries' | 'dormantLegendEntries' | 'legendColorOverrides'>} LegendRowColorDrawing
 */
/**
 * What the colors of the displayed Result's Legend rows are derived from, read once
 * (`displayedLegendRowInputs`): the drawing, its rules, the features the displayed Result draws, and the
 * values copied out of the app state, whose JSON `values` holds (`sameLegendRowInputs` compares them).
 * @typedef {object} LegendRowColorInputs
 * @property {LegendRowColorDrawing} drawing
 * @property {readonly Partial<SpecificColorRule>[]} rules
 * @property {readonly LegendRowFeature[]} features The features the displayed Result draws; none without one.
 * @property {Pick<EditorPlanOptions, 'legendEntries' | 'deletedLegendEntries' | 'dormantLegendEntries'> & {
 *   pythonRows: ReadonlyMap<PythonLegendKey, PythonLegendRow>, sharedLegendKeys: ReadonlySet<PythonLegendKey>,
 *   paletteColors: Record<string, string> } | null} result With a displayed Result: its Legend rows, the applied
 *   palette and the drawing's Legend lists; null: none.
 * @property {readonly DrawnTrack[]} drawnTracks
 * @property {readonly PythonLegendKey[]} originalOrder The displayed Result's Legend inventory (`originalLegendOrder`).
 * @property {Readonly<Record<string, string>>} originalColors Python's swatches of its rows.
 * @property {string} values The JSON of `result`, `drawnTracks`, `originalOrder` and `originalColors` when they were read.
 */
/**
 * What the displayed Result gives the Legend row colors, each read by its owner in
 * services/feature-visibility.js: the features it draws (`drawnFeaturesOf`), Python's rows of its mounted
 * Legend (`displayedPythonLegendRows`) and the keys no row draws (`displayedSharedLegendKeys`); null: no
 * Result is shown.
 * @typedef {{ features: readonly LegendRowFeature[], pythonRows: ReadonlyMap<PythonLegendKey, PythonLegendRow>,
 *   sharedLegendKeys: ReadonlySet<PythonLegendKey> } | null} DisplayedLegendRowParts
 */
/**
 * @param {LegendRowColorState} state
 * @param {LegendRowColorDrawing} drawing
 * @param {readonly DrawnTrack[]} drawnTracks The tracks of the request that drew the displayed Result.
 * @param {DisplayedLegendRowParts} shown
 * @returns {LegendRowColorInputs}
 */
const legendRowInputsOf = (state, drawing, drawnTracks, shown) => {
  const result = shown && {
    pythonRows: shown.pythonRows, sharedLegendKeys: shown.sharedLegendKeys, paletteColors: appliedFeatureColors(state),
    legendEntries: drawing.legendEntries.value, deletedLegendEntries: drawing.deletedLegendEntries.value,
    dormantLegendEntries: drawing.dormantLegendEntries.value
  };
  const originalOrder = state.originalLegendOrder.value;
  const originalColors = state.originalLegendColors.value;
  const values = JSON.stringify([
    result && { ...result, pythonRows: [...result.pythonRows], sharedLegendKeys: [...result.sharedLegendKeys] },
    drawnTracks, originalOrder, originalColors
  ]);
  const features = shown ? shown.features : [];
  return { drawing, rules: drawing.manualSpecificRules, features, result, drawnTracks, originalOrder, originalColors, values };
};
/**
 * The inputs read in one call, for the owners that read the colors once (`displayedLegendRowColors`).
 * @param {LegendRowColorState} state
 * @param {LegendRowColorDrawing} drawing
 * @param {readonly DrawnTrack[]} drawnTracks The tracks of the request that drew the displayed Result.
 * @returns {LegendRowColorInputs}
 */
const displayedLegendRowInputs = (state, drawing, drawnTracks) => legendRowInputsOf(state, drawing, drawnTracks, state.svgContent.value ? {
  features: [...drawnFeaturesOf(state.extractedFeatures.value, displayedRenderedIds(state), drawing)],
  pythonRows: displayedPythonLegendRows(state), sharedLegendKeys: displayedSharedLegendKeys(state)
} : null);
/** @param {LegendRowColorInputs} previous @param {LegendRowColorInputs} next */
const sameLegendRowInputs = (previous, next) => previous.drawing === next.drawing && previous.rules === next.rules
  && previous.values === next.values && sameItems(previous.features, next.features);
/** @param {LegendRowColorInputs} inputs @returns {LegendRowColors} */
const legendRowColorsOf = ({ drawing, rules, features, result, drawnTracks, originalOrder, originalColors }) => {
  const colors = result ? draftLegendPanelColors({
    ...result, originalLegendOrder: [...originalOrder], rules, features, legendColorOverrides: drawing.legendColorOverrides, drawnTracks
  }) : { listed: new Map(), deleted: new Map() };
  const sources = { overrides: drawing.legendColorOverrides, ...legendRowResult({ originalOrder, originalColors }) };
  return { listed: legendRowColorOf(colors.listed, sources), deleted: legendRowColorOf(colors.deleted, sources) };
};
/**
 * @param {LegendRowColorState} state
 * @param {LegendRowColorDrawing} drawing
 * @param {readonly DrawnTrack[]} drawnTracks The tracks of the request that drew the displayed Result.
 * @returns {LegendRowColors}
 */
export const displayedLegendRowColors = (state, drawing, drawnTracks) => legendRowColorsOf(displayedLegendRowInputs(state, drawing, drawnTracks));

// OV-3738: the cached colors of the shown drawing's Legend rows (`displayedLegendRowColors`), which the
// Legend panel and `readLegendRowColors` read. A new Result often holds the same Legend: a label edit, its
// Undo and Redo give new Result text, a new mounted root and metadata, and rewrite the Legend lists with
// equal rows. The inputs are read again on each of those, and the colors are derived again only when an
// input's value changed (`sameLegendRowInputs`); what the derivation reads of the rules, the features and
// the user's Legend colors it reads itself, so a change of one derives the colors again.
/**
 * @param {{ state: LegendRowColorState & { activeDrawing: () => LegendRowColorDrawing },
 *   readDrawnTracks: () => readonly DrawnTrack[] }} ports
 * @returns {{ readonly value: LegendRowColors }}
 */
export const createShownLegendRowColors = ({ state, readDrawnTracks }) => {
  const shown = computed(() => Boolean(state.svgContent.value));
  const renderedIds = computed(() => displayedRenderedIds(state));
  const features = computed((/** @type {readonly LegendRowFeature[] | undefined} */ previous) => {
    const next = shown.value ? [...drawnFeaturesOf(state.extractedFeatures.value, renderedIds.value, state.activeDrawing())] : [];
    return previous && sameItems(previous, next) ? previous : next;
  });
  const pythonRows = computed((/** @type {ReadonlyMap<PythonLegendKey, PythonLegendRow> | undefined} */ previous) => {
    const next = shown.value ? displayedPythonLegendRows(state) : NO_PYTHON_ROWS;
    return previous && JSON.stringify([...previous]) === JSON.stringify([...next]) ? previous : next;
  });
  const sharedLegendKeys = computed((/** @type {ReadonlySet<PythonLegendKey> | undefined} */ previous) => {
    const next = displayedSharedLegendKeys(state);
    return previous && sameItems([...previous], [...next]) ? previous : next;
  });
  const inputs = computed((/** @type {LegendRowColorInputs | undefined} */ previous) => {
    const next = legendRowInputsOf(state, state.activeDrawing(), readDrawnTracks(), shown.value
      ? { features: features.value, pythonRows: pythonRows.value, sharedLegendKeys: sharedLegendKeys.value } : null);
    return previous && sameLegendRowInputs(previous, next) ? previous : next;
  });
  return computed(() => legendRowColorsOf(inputs.value));
};
/** @type {ReadonlyMap<PythonLegendKey, PythonLegendRow>} */
const NO_PYTHON_ROWS = new Map();
/** @template T @param {readonly T[]} previous @param {readonly T[]} next */
const sameItems = (previous, next) => previous.length === next.length && previous.every((item, index) => item === next[index]);
/**
 * The Legend inventory of the Result a drawing shows or keeps, and Python's swatch of each of its rows
 * (`ShownSetLegend` of services/artifact-slot.js, as the shown drawing's refs or its kept slot hold it).
 * @typedef {{ inventory: readonly string[], swatches: Readonly<Record<string, SwatchColor>> }} LegendRowResult
 */
/**
 * @param {Readonly<ShownSetLegend> | null} legend The shown or kept Result set's; null: none.
 * @returns {LegendRowResult}
 */
// The cast: the Legend owner writes only the fills of Python's swatches into the colors (`originalLegendColors`).
const legendRowResult = (legend) => ({
  inventory: legend?.originalOrder ?? [], swatches: /** @type {Readonly<Record<string, SwatchColor>>} */ (legend?.originalColors ?? {})
});
// OV-282 (D-26): one precedence, by the row's key: the derived color (the
// palette's, a rule's, a slot's: `draftLegendPanelColors`), else the user's
// Legend color, else an editor row's own color, else Python's swatch of the
// row on its Result. A row of Python's holds no color but the user's
// (`ownLegendColor`, services/legend-svg.js).
/**
 * @param {ReadonlyMap<PythonLegendKey, SwatchColor>} derived
 * @param {LegendRowResult & { overrides: Readonly<Record<string, string>> }} sources The Result's rows and swatches, and
 *   the drawing's `legendColorOverrides`.
 * @returns {LegendRowColorOf}
 */
const legendRowColorOf = (derived, { overrides, inventory, swatches }) => (entry) => {
  if (!entry) return undefined;
  const key = legendEntryKey(entry);
  const own = ownLegendColor(key, { python: inventory.includes(key), overrides, color: entry.color });
  return derived.get(key) || own || (hasOwnEntry(swatches, key) ? swatches[key] : undefined);
};
/**
 * The colors the rows of a drawing that is not shown show: its kept Result has no derived color, so
 * a row shows the user's Legend color, an editor row's own, else Python's swatch of its kept Result.
 * @param {Pick<DrawingState, 'legendColorOverrides'>} drawing
 * @param {Readonly<ShownSetLegend> | null} legend The Legend of the Result set it keeps (`keptSetLegend`); null: none.
 * @returns {LegendRowColors}
 */
export const keptLegendRowColors = (drawing, legend) => {
  const colorOf = legendRowColorOf(new Map(), { overrides: drawing.legendColorOverrides, ...legendRowResult(legend) });
  return { listed: colorOf, deleted: colorOf };
};

// The stages of one compile and the operation domains each one writes. Generate
// runs every stage but `rules`; a live display runs the stages of the domains
// it shows. `rules` matches the specific-color rules for the live feature fills.
const COMPILE_STAGES = Object.freeze({
  fills: Object.freeze(['featureFills']),
  rules: Object.freeze(['featureFills']),
  visibility: Object.freeze(['featureVisibility']),
  labels: Object.freeze(['labelText', 'labelVisibility']),
  legend: Object.freeze(['legendRenames', 'legendDeletes', 'legendAdds', 'legendOrder']),
  legendFills: Object.freeze(['legendFills']),
  strokes: Object.freeze(['featureStrokes', 'legendStrokes'])
});

// The operation domains each kind of live edit shows on the displayed Result
// (app-setup): a Legend row stroke also strokes the row's features; the
// palette and the rules fill features and Legend rows; a Result display shows
// the Legend structure and the paint domains whose intent changed. An edit
// that returns Legend rows (Restore, a History step of the rows) shows their
// structure and fills: a returning row of Python's shows the color Generate
// gives it.
export const LIVE_EDIT_DOMAINS = Object.freeze({
  strokes: COMPILE_STAGES.strokes,
  legendFills: COMPILE_STAGES.legendFills,
  fills: Object.freeze(['featureFills', 'legendFills']),
  visibility: COMPILE_STAGES.visibility,
  legendStructure: COMPILE_STAGES.legend,
  legendRows: Object.freeze([...COMPILE_STAGES.legend, ...COMPILE_STAGES.legendFills]),
  // A deleted row strokes no feature, and a returned row strokes its own
  // again, as Generate draws them (OV-293).
  deletedRows: Object.freeze([...COMPILE_STAGES.legend, ...COMPILE_STAGES.legendFills, ...COMPILE_STAGES.strokes])
});
/** @type {ReadonlyArray<[string[], readonly string[]]>} */
const EDITOR_PAINT_PATHS = Object.freeze([
  [['editorState', 'featureStrokes'], LIVE_EDIT_DOMAINS.strokes],
  [['editorState', 'legend', 'strokeOverrides'], LIVE_EDIT_DOMAINS.strokes],
  [['editorState', 'legend', 'colorOverrides'], LIVE_EDIT_DOMAINS.legendFills],
  ...['entries', 'dormantEntries', 'addedCaptions']
    .map((/** @type {string} */ key) => /** @type {[string[], readonly string[]]} */ ([['editorState', 'legend', key], LIVE_EDIT_DOMAINS.legendRows])),
  [['editorState', 'legend', 'deletedEntries'], LIVE_EDIT_DOMAINS.deletedRows]
]);
// The domains an Undo or Redo shows, by the paths of the step's changes.
/** @param {unknown} changes A History step's change list. @returns {string[]} */
export const editorPaintDomains = (changes) => [...new Set((Array.isArray(changes) ? changes : []).flatMap(({ path } = {}) => (
  Array.isArray(path)
    ? EDITOR_PAINT_PATHS.filter(([paintPath]) => paintPath.every((key, index) => index >= path.length || path[index] === key))
      .flatMap(([, domains]) => domains)
    : []
)))];

/**
 * @param {EditorAddressing} catalogAdmission
 * @param {string} renderedId
 * @returns {ReadonlySet<number>}
 */
const renderedResultIndexes = (catalogAdmission, renderedId) => (
  catalogAdmission.resultIndexesByRenderedId.get(renderedId) || new Set()
);


// The Legend state of each Result a compile keys its rule rows in: the live
// draft's displayed Result (one state for every Result), else (Generate
// compiles before it reads Python's rows) each Result in the features its
// catalog admission renders and the type colors it was drawn in, keyed alone,
// as Python keys each Result of a batch (`resultLegendRowContexts`, which
// reads a Result's features when a key reads them: a compile without a
// captioned rule reads none). Without Python's rows, the key is the one the
// rule table allocates, which is the key of every caption written in several
// fills.
/**
 * @param {readonly Partial<SpecificColorRule>[]} rules
 * @param {Iterable<string>} originalCaptions
 * @param {LivePreview | null | undefined} livePreview
 * @param {EditorAddressing} catalogAdmission
 * @param {FeatureTypeColors} paletteColors
 * @returns {LegendRowContext[]} One per Result, by index.
 */
const compiledRuleRowContexts = (rules, originalCaptions, livePreview, catalogAdmission, paletteColors) => {
  const table = { rules: [...rules], originalLegendOrder: [...originalCaptions] };
  if (livePreview) {
    const features = livePreview.features ?? [];
    const [live] = resultLegendRowContexts(table, {
      renderedFeaturesByResult: [{ values: () => features }], palette: livePreview.paletteColors, pythonRowsByResult: [livePreview.pythonRows ?? new Map()]
    });
    return catalogAdmission.resultNames.map(() => live);
  }
  // One per Result the compile writes, by index, read from the admission when a key reads it; a Result the
  // addressing holds no rendered features of draws none.
  return resultLegendRowContexts(table, {
    renderedFeaturesByResult: catalogAdmission.resultNames.map((_, resultIndex) => ({
      values: () => catalogAdmission.renderedFeaturesByResult[resultIndex]?.values() ?? []
    })),
    palette: paletteColors
  });
};

// The rule rows of a compile in `contexts` (one per Result): a rule's row key
// in a Result (`rowOf`), `known` (the live draft's) else allocated when a
// color edit first names a row in that Result (a compile without one reads no
// feature), and the keys of every row the captioned rules draw in any Result
// (`keys`: a rule draws a row in each fill it draws, one per drawn type for a
// rule for every type of the type color value; `resultsRuleRowKeys`).
/**
 * @param {readonly LegendRowContext[]} contexts
 * @param {ReturnType<typeof ruleLegendCaptions> | null} known
 * @returns {{ rowOf: (resultIndex: number, rule: Partial<SpecificColorRule>) => PythonLegendKey, keys: () => Set<PythonLegendKey> }}
 */
const compiledRuleRows = (contexts, known) => {
  /** @type {Map<LegendRowContext, ReturnType<typeof ruleLegendCaptions>>} */
  const rowOfContext = new Map();
  /** @param {LegendRowContext} context */
  const rowsOf = (context) => {
    let rowOf = rowOfContext.get(context);
    if (!rowOf) rowOfContext.set(context, rowOf = known || ruleLegendCaptions(context));
    return rowOf;
  };
  return {
    rowOf: (resultIndex, rule) => rowsOf(contexts[resultIndex])(rule),
    keys: () => resultsRuleRowKeys([...new Set(contexts)])
  };
};

/** @param {EditorPlanOptions} options */
const compilePlanBundle = ({
  catalogAdmission,
  featureColorOverrides = {},
  featureStrokeOverrides = {},
  featureOverrides = {},
  legendEntries = [],
  deletedLegendEntries = [],
  originalLegendOrder = [],
  legendOrderEdited = false,
  pythonRowKeys = [],
  sourceReplaced = false,
  addedLegendCaptions = [],
  unrequestedDepthCaptions = [],
  dormantLegendEntries = [],
  legendColorOverrides = {},
  legendStrokeOverrides = {},
  manualSpecificRules = [],
  paletteColors,
  replayDefaultLegendOrder = null,
  resultTransforms = [],
  transformSvg = null,
  livePreview = null
}) => {
  if (!catalogAdmission || !Array.isArray(catalogAdmission.resultNames)) {
    throw new Error('Direct editor mutation planning requires an admitted feature catalog.');
  }
  const operationsByResult = catalogAdmission.resultNames.map(() => emptyOperations());
  /** @type {Record<string, SavedFeatureColorEdit>} */
  const normalizedFeatureColorOverrides = {};
  const drawnFillById = 'fillByRenderedId' in catalogAdmission ? catalogAdmission.fillByRenderedId : null;
  // The fill Python drew a rendered feature with: its catalog row's, else the
  // displayed Result's (a Result without a catalog).
  /** @param {string} renderedId @param {AddressedFeature | undefined} feature */
  const pythonFill = (renderedId, feature) => text(feature?.fill_color) || text(drawnFillById?.get(renderedId));
  const shownDomains = new Set(livePreview?.domains || []);
  /** @param {string} domain */
  const shows = (domain) => !livePreview || shownDomains.has(domain);
  // Every stage runs through `runStage`, which records it; one structural
  // metric per compile names the stages that ran (the work guard reads it).
  /** @type {Set<keyof typeof COMPILE_STAGES>} */
  const stagesRun = new Set();
  /**
   * @template T
   * @param {keyof typeof COMPILE_STAGES} name
   * @param {() => T} run
   * @returns {T | undefined}
   */
  const runStage = (name, run) => {
    if (name !== 'rules' && !COMPILE_STAGES[name].some(shows)) return undefined;
    stagesRun.add(name);
    return run();
  };
  const rules = Array.isArray(manualSpecificRules) ? manualSpecificRules : [];

  // Fill precedence, live as at Generate: a feature's fill edit, else its
  // first matching rule, else its palette color, else what Python drew. Python
  // drew the rules and the palette of the request, so only the live preview
  // emits them, where they differ from Python's fill. A feature whose rule
  // match is not known yet keeps the fill the Result shows (`color: null`).
  runStage('fills', () => {
    Object.entries(featureColorOverrides || {}).forEach(([key, rawOverride]) => {
      const color = normalizePaint(featureColorEditColor(rawOverride), 'feature fill');
      const targets = overrideKeyTargets(catalogAdmission, key);
      if (!color || targets.length === 0) return;
      normalizedFeatureColorOverrides[key] = rawOverride && typeof rawOverride === 'object'
        ? { ...cloneJsonValue(rawOverride, {}), color }
        : color;
      if (matchingRuleDerivedFill(rawOverride, manualSpecificRules)) return;
      targets.forEach(({ resultIndex, renderedId }) => {
        operationsByResult[resultIndex].featureFills.push({ renderedId, color });
      });
    });
    if (!livePreview) return;
    const paletteColors = livePreview.paletteColors || {};
    const winnerOf = rules.length > 0 ? ruleMatcher(rules).firstIfKnown : null;
    operationsByResult.forEach((operations, resultIndex) => {
      const edited = new Set(operations.featureFills.map(({ renderedId }) => renderedId));
      /** @type {Map<string, AddressedFeature>} */
      const rendered = catalogAdmission.renderedFeaturesByResult?.[resultIndex] || new Map();
      const unedited = [...rendered].filter(([renderedId]) => !edited.has(renderedId));
      const winners = winnerOf
        ? runStage('rules', () => new Map(unedited.map(([renderedId, feature]) => [renderedId, winnerOf(feature)])))
        : null;
      unedited.forEach(([renderedId, feature]) => {
        const rule = winners ? winners.get(renderedId) : null;
        if (rule === undefined) {
          operations.featureFills.push({ renderedId, color: null });
          return;
        }
        const color = featureFill(paletteColors, feature.type, rule);
        if (color && !samePaint(color, pythonFill(renderedId, feature))) operations.featureFills.push({ renderedId, color });
      });
    });
  });

  // Python draws every rendered feature, so the live preview names the
  // rendered features the resolver hides; Generate replays the On and Off
  // edits of the identity rows.
  const hiddenRenderedIds = new Set();
  runStage('visibility', () => {
    if (livePreview) {
      const { drawnContext } = livePreview;
      if (!drawnContext) return;
      operationsByResult.forEach((operations, resultIndex) => {
        /** @type {Map<string, AddressedFeature>} */
        const rendered = catalogAdmission.renderedFeaturesByResult?.[resultIndex] || new Map();
        rendered.forEach((feature, renderedId) => {
          if (resolveFeatureDrawn(feature, drawnContext) === false) operations.featureVisibility.push({ renderedId, mode: 'off' });
        });
      });
      return;
    }
    // A row names a source identity; each Result draws it with its own rendered ID (design Q4 6.2, R2).
    Object.values(featureOverrides || {}).forEach((row) => {
      const featureMode = text(row?.featureVisibility).toLowerCase();
      if (featureMode !== 'on' && featureMode !== 'off') return;
      featureRowTargets(catalogAdmission, row).forEach(({ resultIndex, renderedId }) => {
        const operations = operationsByResult[resultIndex];
        if (!operations) return;
        operations.featureVisibility.push({ renderedId, mode: featureMode });
        if (featureMode === 'off') hiddenRenderedIds.add(renderedId);
      });
    });
  });
  // The preview binder shows labels live; Generate replays them.
  runStage('labels', () => {
    Object.values(featureOverrides || {}).forEach((row) => {
      const labelMode = text(row?.labelVisibility).toLowerCase();
      featureRowTargets(catalogAdmission, row).forEach(({ resultIndex, renderedId }) => {
        const operations = operationsByResult[resultIndex];
        if (!operations) return;
        if (typeof row?.labelText === 'string') {
          operations.labelText.push({ renderedId, value: row.labelText });
        }
        if (labelMode === 'on' || labelMode === 'off') {
          operations.labelVisibility.push({ renderedId, mode: labelMode });
        }
      });
    });
  });

  const legendRows = draftLegendRows({ legendEntries, deletedLegendEntries, dormantLegendEntries, originalLegendOrder });
  const { currentEntries, originalCaptions, deletedCaptions, dormantEntries } = legendRows;
  const rendererDerivedCaptions = new Set(
    Array.from(addedLegendCaptions || []).map(text).filter(Boolean)
  );
  // A Depth row the draft keeps but Show Depth hides is excused like a switched-off
  // GC row. Python reports the GC rows; it is sent no Depth source, so the draft says.
  // The rule reads the caption an operation addresses in Python's output, so a
  // rename of the row and the styles under its new name are excused too (OV-88).
  const unrequestedDepth = new Set(Array.from(unrequestedDepthCaptions || []).map(text).filter(Boolean));
  const allResultIndexes = operationsByResult.map((_, index) => index);

  // Live only: at Generate Python's row has the color (OV-288).
  const draftRowColors = livePreview && draftLegendRowColors({
    rules,
    pythonRows: livePreview.pythonRows,
    features: livePreview.features,
    originalLegendOrder: [...originalCaptions],
    paletteColors: livePreview.paletteColors,
    drawnTracks: livePreview.drawnTracks,
    sharedLegendKeys: livePreview.sharedLegendKeys
  });
  /** @param {PythonLegendKey} key */
  const draftRowColor = (key) => (draftRowColors ? draftRowColors.colorOf(key) : null);
  // The Legend state of each Result its rule rows are keyed in; a Legend row stroke reads it too.
  const ruleRowContexts = compiledRuleRowContexts(rules, originalCaptions, livePreview, catalogAdmission, paletteColors);
  const tableRows = compiledRuleRows(ruleRowContexts, draftRowColors ? draftRowColors.rowOf : null);

  runStage('legend', () => {
    // A listed row is a rule's row by its key, never by the rule's name: a
    // caption written in several colors is the key of none of its rows
    // (OV-643). A rule draws a row in each fill it draws (OV-3803).
    /** @type {Set<string>} */
    const ruleRowKeys = tableRows.keys();
    /** @param {NormalizedLegendEntry} entry */
    const isRuleRow = (entry) => ruleRowKeys.has(entry.originalCaption);
    // D-08 (PD-OI-063): an edited Legend order is replayed over the renderer's
    // slots. The renderer places generated entries in their generated order and
    // direct additions after them; only a different order emits an operation.
    // A renamed entry keeps its row, and the Legend layout places it (OV-156,
    // zero shift), so a rename carries no position. A displayed batch
    // Result that may still show an earlier edited order also receives its own
    // default order, the generated order of that Result (D-07, B20, OV-47).
    const defaultOrder = Array.isArray(replayDefaultLegendOrder) ? replayDefaultLegendOrder.map(text).filter(Boolean) : [];
    // The order names each row by its key: two rows may show one name.
    const replayedLegendKeys = legendOrderEdited
      ? editedLegendRowOrder(currentEntries.map((entry) => entry.originalCaption), { pythonRowKeys, originalLegendOrder, deletedLegendEntries })
      : (defaultOrder.length > 0 ? defaultLegendKeyOrder(currentEntries, defaultOrder) : null);
    if (replayedLegendKeys) {
      addToResults(operationsByResult, allResultIndexes, 'legendOrder', {
        captions: Object.freeze(replayedLegendKeys)
      });
    }

    currentEntries.forEach((entry) => {
      const isOriginal = originalCaptions.has(entry.originalCaption);
      if (
        isOriginal
        && entry.caption !== entry.originalCaption
      ) {
        // A rename onto the key of a color rule's row is explicit and wins (PV-02). A
        // rule that replaced the source row leaves nothing to rename.
        addToResults(operationsByResult, allResultIndexes, 'legendRenames', {
          from: entry.originalCaption,
          to: entry.caption,
          allowMissing: sourceReplaced || ruleRowKeys.has(entry.caption) || unrequestedDepth.has(entry.originalCaption)
        });
      }
      if (
        originalCaptions.size > 0
        && !isOriginal
        && !isRuleRow(entry)
        && !rendererDerivedCaptions.has(entry.originalCaption)
      ) {
        const color = normalizePaint(entry.color, 'added legend color');
        if (color) {
          // An editor row is added under its key, with its name where a rename gave it another.
          addToResults(operationsByResult, allResultIndexes, 'legendAdds', {
            caption: entry.originalCaption,
            ...(entry.caption !== entry.originalCaption ? { name: entry.caption } : {}),
            color,
            xPos: entry.xPos,
            yPos: entry.yPos
          });
        }
      }
    });

    dormantEntries.forEach((entry) => {
      addToResults(operationsByResult, allResultIndexes, 'legendRenames', {
        from: entry.originalCaption, to: entry.caption, allowMissing: true
      });
    });

    deletedCaptions.forEach((caption) => {
      // Explicit deletions remain valid while their category is absent, including
      // subsequent Generate calls after a source replacement.
      addToResults(operationsByResult, allResultIndexes, 'legendDeletes', { caption, allowMissing: true });
    });
    // The rows of a rule commit, shown at once on the displayed Result until
    // Python draws them (gaps 1 and 2): the rule's row where the Result lacks
    // it, before the row it replaces, and the retired row of a removed or
    // renamed rule. Generate compiles neither: Python draws the rules' rows.
    const ruleRows = livePreview?.ruleRows;
    (ruleRows?.add || []).forEach(({ caption, name, color, before = '' }) => {
      const paint = normalizePaint(color, 'rule legend color');
      if (caption && paint) addToResults(operationsByResult, allResultIndexes, 'legendAdds', {
        caption, ...(name ? { name } : {}), color: paint, xPos: null, yPos: null, ifAbsent: true, before
      });
    });
    (ruleRows?.retire || []).forEach((caption) => {
      addToResults(operationsByResult, allResultIndexes, 'legendDeletes', { caption, allowMissing: true, retire: true });
    });
    if (ruleRows?.order) {
      addToResults(operationsByResult, allResultIndexes, 'legendOrder', { captions: Object.freeze([...ruleRows.order]) });
    }
  });

  // Category style preferences outlive the current generated entry projection.
  // Apply a returning category's preference without synthesizing a manual row.
  // A row's features excuse a Result that draws none of them from drawing the
  // row: those a color edit puts in it, by the row's key (an edit carries a
  // name: the row of the rule that draws it, else the row it names). A row's
  // stroke reaches only those an edit no rule draws names into it
  // (`namedLegendCaption`).
  /** @type {Map<string, Set<RenderedFeatureId>>} */
  const renderedIdsByEditRow = new Map();
  /** @type {Set<RenderedFeatureId>} */
  const ruleDrawnIds = new Set();
  /** @type {Map<RenderedFeatureId, FeatureLegendRow>} The row each edit puts its rendered features in. */
  const editRows = new Map();
  Object.entries(featureColorOverrides || {}).forEach(([key, override]) => {
    const row = editLegendRow(override, rules);
    if (row === undefined) return;
    // Each Result files the features it draws under the edit's row in that Result.
    overrideKeyTargets(catalogAdmission, key).forEach(({ resultIndex, renderedId }) => {
      if (!renderedId) return;
      const rowKey = typeof row === 'string' ? row : tableRows.rowOf(resultIndex, row);
      const renderedIds = renderedIdsByEditRow.get(rowKey) || new Set();
      renderedIds.add(/** @type {RenderedFeatureId} */ (renderedId));
      editRows.set(/** @type {RenderedFeatureId} */ (renderedId), row);
      if (typeof row !== 'string') ruleDrawnIds.add(/** @type {RenderedFeatureId} */ (renderedId));
      renderedIdsByEditRow.set(rowKey, renderedIds);
    });
  });
  // The row a style addresses by its key in Python's output, and where a
  // Result may lack it; null for a deleted category.
  /** @param {string} caption The style's row key. */
  const styledRow = (caption) => {
    const row = legendRows.styledRow(caption);
    if (!row) return null;
    const { entry, dormant, isOriginal, targetCaption } = row;
    const captionIds = [...(renderedIdsByEditRow.get(caption) || [])];
    const namedIds = captionIds.filter((id) => !ruleDrawnIds.has(id));
    const legendRenderedIds = entry && entry.featureIds.length > 0 ? entry.featureIds : captionIds;
    const allowMissing = !entry || (sourceReplaced && isOriginal) || unrequestedDepth.has(targetCaption)
      || dormant || (rendererDerivedCaptions.has(caption)
      && (legendRenderedIds.length === 0 || legendRenderedIds.every(id => hiddenRenderedIds.has(id))));
    // Each Result styles only the category features it renders. A batch Result
    // that renders none of them draws no row for the category (OV-45).
    // A row of unknown features may be absent from a Result that does not draw it
    // or whose draft removed it; admission decides that from Python's Legend row
    // facts (`metadata.legendRows`, OV-46, OV-63), not here.
    /** @param {number} resultIndex */
    const allowMissingIn = (resultIndex) => allowMissing
      || (legendRenderedIds.length > 0
        && legendRenderedIds.every((id) => !renderedResultIndexes(catalogAdmission, id).has(resultIndex)));
    return { entry, targetCaption, namedIds, allowMissingIn };
  };
  const styledCaptions = styledLegendCaptions(Object.keys(legendColorOverrides), Object.keys(legendStrokeOverrides));

  runStage('legendFills', () => {
    /** @type {Set<string>} */
    const filledCaptions = new Set();
    styledCaptions.forEach((caption) => {
      if (!hasOwn(legendColorOverrides, caption)) return;
      const row = styledRow(caption);
      if (!row) return;
      const color = normalizePaint(legendColorOverrides[caption], 'legend color');
      if (!color) return;
      filledCaptions.add(row.targetCaption);
      operationsByResult.forEach((operations, resultIndex) => {
        operations.legendFills.push({ caption: row.targetCaption, color, allowMissing: row.allowMissingIn(resultIndex) });
      });
    });
    // A row without a Legend color of its own shows the color the draft gives
    // its features (OV-146: every swatch fill is an operation, so a reconcile
    // never returns a rule or palette row to an older fill). A Result may not
    // draw the row.
    if (!draftRowColors) return;
    new Set([.../** @type {Set<PythonLegendKey>} */ (originalCaptions), ...draftRowColors.ruleCaptions]).forEach((caption) => {
      if (filledCaptions.has(caption) || deletedCaptions.has(caption)) return;
      const color = draftRowColor(caption);
      if (color) addToResults(operationsByResult, allResultIndexes, 'legendFills', { caption, color, allowMissing: true });
    });
  });

  runStage('strokes', () => {
    Object.entries(featureStrokeOverrides || {}).forEach(([key, rawOverride]) => {
      if (!rawOverride || typeof rawOverride !== 'object') return;
      const strokeColor = hasOwn(rawOverride, 'strokeColor')
        ? normalizePaint(rawOverride.strokeColor, 'feature stroke color')
        : '';
      const strokeWidth = hasOwn(rawOverride, 'strokeWidth')
        ? normalizeStrokeWidth(rawOverride.strokeWidth)
        : null;
      const targets = overrideKeyTargets(catalogAdmission, key);
      if ((!strokeColor && strokeWidth === null) || targets.length === 0) return;
      targets.forEach(({ resultIndex, renderedId }) => {
        operationsByResult[resultIndex].featureStrokes.push({
          renderedId,
          strokeColor,
          strokeWidth
        });
      });
    });
    // A Legend row's stroke reaches the features the executor finds in each
    // Result in the row (`legendRowFeatureIds`, OV-123, OV-288); the compile
    // gives what the editor intent says of the row and each feature's row.
    const reachIn = strokeReachesOf({ operationsByResult, contexts: ruleRowContexts, editRows });
    styledCaptions.forEach((caption) => {
      const stroke = legendStrokeOverrides[caption];
      if (!stroke || typeof stroke !== 'object') return;
      const row = styledRow(caption);
      if (!row) return;
      const strokeColor = hasOwn(stroke, 'strokeColor') ? normalizePaint(stroke.strokeColor, 'legend stroke color') : '';
      const strokeWidth = hasOwn(stroke, 'strokeWidth') ? normalizeStrokeWidth(stroke.strokeWidth) : null;
      if (!strokeColor && strokeWidth === null) return;
      const listedIds = /** @type {RenderedFeatureId[]} */ (row.entry ? row.entry.featureIds : []);
      const { namedIds } = row;
      operationsByResult.forEach((operations, resultIndex) => {
        operations.legendStrokes.push({
          caption: row.targetCaption, strokeColor, strokeWidth,
          allowMissing: row.allowMissingIn(resultIndex),
          reach: { listedIds, namedIds, ...reachIn(resultIndex) }
        });
      });
    });
  });

  resultTransforms.forEach((transform, index) => {
    if (typeof transform === 'function') operationsByResult[index].callerTransforms.push(transform);
  });

  if (typeof transformSvg === 'function') {
    addToResults(operationsByResult, allResultIndexes, 'callerTransforms', transformSvg);
  }

  recordStructuralMetric('editorPlanCompile', 1, {
    stages: [...stagesRun],
    domains: livePreview ? [...shownDomains] : null
  });
  const frozenOperations = Object.freeze(operationsByResult.map(freezeOperations));
  const kind = frozenOperations.some((operations) => operationCount(operations) > 0)
    ? 'MUTATING'
    : 'EMPTY';
  return {
    plan: Object.freeze({ kind, operationsByResult: frozenOperations }),
    normalizedFeatureColorOverrides
  };
};

/**
 * Compile direct live-editor deltas without enumerating admitted Features.
 * @param {EditorPlanOptions} [options]
 */
export const compileDirectEditorMutationPlan = (options = /** @type {EditorPlanOptions} */ ({})) => (
  compilePlanBundle(options).plan
);

/**
 * The per-Result transforms of a Result Python drew, each followed by the
 * writer of the rows' label source-text records on that Result (OV-3848); the
 * live projection keeps them on the displayed Result.
 * @param {SvgResultTransform[] | undefined} resultTransforms
 * @param {EditorPlanOptions['featureOverrides']} featureOverrides
 * @param {EditorAddressing} catalogAdmission
 * @returns {SvgResultTransform[]}
 */
const withLabelSourceRecords = (resultTransforms = [], featureOverrides, catalogAdmission) => {
  const transforms = [...resultTransforms];
  labelSourceTextsByResult(featureOverrides, (row) => featureRowTargets(catalogAdmission, row)).forEach((sources, resultIndex) => {
    const own = transforms[resultIndex];
    /** @type {SvgResultTransform} */
    const records = (svg) => recordLabelSourceTexts(svg, sources);
    transforms[resultIndex] = typeof own === 'function'
      ? (svg, context) => [own(svg, context) !== false, records(svg, context)].includes(true)
      : records;
  });
  return transforms;
};

/** @param {CandidateCommitOptions} options */
export const prepareCandidateRenderCommit = ({
  generationResponse,
  catalogAdmission,
  selectedFeatureTypes = null,
  sanitizer = globalThis.DOMPurify || globalThis.window?.DOMPurify,
  parser = globalThis.DOMParser || globalThis.window?.DOMParser,
  replacedResults = null,
  ...editorState
}) => {
  const bundle = compilePlanBundle({
    catalogAdmission,
    ...editorState,
    resultTransforms: withLabelSourceRecords(editorState.resultTransforms, editorState.featureOverrides, catalogAdmission)
  });
  return {
    results: admitCurrentGeneratedResults(generationResponse, {
      catalogAdmission,
      mutationPlan: bundle.plan,
      sanitizer,
      parser,
      selectedFeatureTypes,
      replacedResults
    }),
    featureState: catalogAdmission.featureState,
    featureColorOverrides: bundle.normalizedFeatureColorOverrides,
    mutationPlan: bundle.plan
  };
};

export const prepareReflowResultCommit = prepareCandidateRenderCommit;
