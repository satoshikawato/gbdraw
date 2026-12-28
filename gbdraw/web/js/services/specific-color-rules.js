// @ts-check
import { currentPaletteName, isTypeColorValue, paletteFeatureColor, resolveColorToHex, ruleFill } from '../utils/color-utils.js';
import { TYPE_COLOR_VALUE } from '../contracts/schema.generated.js';
import { MODE_SLICE_DEFAULTS } from '../mode-slice-defaults.generated.js';
import { markedRows, parseSpecificRules, readRuleCaption, withoutImportedRows } from './file-imports.js';
import { legendColorIdentity as fillIdentity } from './legend-row-names.js';
import { ruleKey, ruleMatcher } from './rule-matchers.js';
import { isPlainObject } from '../utils/contract-shape.js';
import { xmlSafeJson, xmlSafeText } from '../utils/xml-text.js';
/** @import { DrawnLegendRows, PythonLegendKey, PythonLegendRow, SwatchColor } from './legend-svg.js' */
/** @import { LegendRowName } from './legend-row-names.js' */
/** @import { LegendOrderRuleRow } from '../contracts/rule-synthesis.generated.js' */

/**
 * A rule as the normalization reads it: a table row, a stored rule, or a rule built from a Legend row.
 * @typedef {Readonly<{ feat?: unknown, qual?: unknown, val?: unknown, color?: unknown, cap?: unknown, fromFile?: unknown, rowId?: unknown }> | null | undefined} SpecificRuleInput
 */

// THE trim of a rule's fields, its selector's in `ruleRowId` too: String.prototype.trim, the trim of every rule the
// Web sends to Python (normalizeTsvCell), and of a drawn feature's type. Its twin is JS_WHITESPACE in
// gbdraw/core/numeric.py, which `rule_row_id` trims the selector of (OV-3813) and gbdraw's readers trim a feature
// type of (`feature_type_text`, OV-4833).
/** @param {unknown} value */
const normalizeText = (value) => String(value ?? '').trim();
/** @param {unknown} value */
const normalizeColor = (value) => String(resolveColorToHex(normalizeText(value)) || '').toLowerCase();

/**
 * @param {SpecificRuleInput} rule
 * @param {{ fromFile?: boolean }} [options]
 */
export const normalizeSpecificRule = (rule, { fromFile = Boolean(rule?.fromFile) } = {}) => ({
  feat: normalizeText(rule?.feat),
  qual: normalizeText(rule?.qual),
  val: normalizeText(rule?.val),
  color: normalizeColor(rule?.color),
  cap: readRuleCaption(rule?.cap),
  ...(fromFile ? { fromFile: true } : {})
});

/**
 * OV-2435: whether a rule names a qualifier, the one check of the Add form, a row edit, and a row's hint. Python
 * files a rule under its qualifier and reads only the qualifiers a feature has, so a rule without one colors
 * nothing; the CLI color table refuses it (`read_color_table` in `gbdraw/io/colors.py`).
 * @param {SpecificRuleInput} rule
 * @returns {boolean}
 */
export const specificRuleHasQualifier = (rule) => normalizeText(rule?.qual) !== '';

/** @param {SpecificRuleInput} rule */
export const specificRuleIdentity = (rule) => {
  const normalized = normalizeSpecificRule(rule);
  return [
    normalized.feat,
    normalized.qual,
    normalized.val,
    normalized.color,
    normalized.cap
  ];
};

/** @param {SpecificRuleInput} rule */
const identityKey = (rule) => JSON.stringify(specificRuleIdentity(rule));

const RULE_ROW_ID_PREFIX = 'rule:';
// The selector part of a rule's row id (`ruleRowId`): `rule:` and the JSON of its selector, each character XML forbids
// written as its JSON escape (`xmlSafeJson`), as Python's `rule_selector_id` writes it (OV-4752). A rule for every
// type in the type color value keys each of its rows `<this>@<type>`.
/** @param {SpecificRuleInput} rule @returns {string} */
export const ruleSelectorRowId = (rule) => {
  const normalized = normalizeSpecificRule(rule);
  return `${RULE_ROW_ID_PREFIX}${xmlSafeJson(JSON.stringify([normalized.feat, normalized.qual, normalized.val]))}`;
};
// THE rules that draw and name a Legend row: the first rule of each selector (`ruleSelectorRowId`), in table order.
// Python colors a feature by its first matching rule, so a later rule of the same selector draws no feature and
// names no row, whatever its caption or color (RV10f N4). A reader of which rule names a selector's row (the live
// compile's names, the rule rows of a table, a commit's recaption) reads it here.
/**
 * @template {SpecificRuleInput} R
 * @param {readonly R[]} rules
 * @returns {R[]}
 */
export const rowNamingRules = (rules) => {
  /** @type {Set<string>} */
  const selectors = new Set();
  return rules.filter((rule) => {
    const id = ruleSelectorRowId(rule);
    if (selectors.has(id)) return false;
    selectors.add(id);
    return true;
  });
};
// Whether a Legend row key is a rule row's id in the form `ruleSelectorRowId` writes (Python's `rule_selector_id`), read
// where only the key is known: a Result's row without the rules that drew it (D-106).
/** @param {PythonLegendKey} key @returns {boolean} */
export const isRuleRowKey = (key) => key.startsWith(RULE_ROW_ID_PREFIX);
// The rules whose rows Python writes with the name `name` (a Legend edit's key read as a rule's written name,
// `landedLegendRowKeys`): every row of each such rule, in every Result, and of a rule that draws none yet (D-106).
/**
 * @template {Partial<SpecificColorRule>} R
 * @param {readonly R[]} rules @param {string} name
 * @returns {R[]}
 */
export const rulesWrittenAs = (rules, name) => rules.filter((rule) => {
  const { cap } = normalizeSpecificRule(rule);
  return Boolean(cap) && writtenCaption(cap) === name;
});

// THE id of the Legend row a rule draws for features of `type` (Python's `rule_row_id`,
// gbdraw/legend/table.py): `rule:` and the JSON of its selector (feature type, qualifier, pattern), and
// `@<type>` for a rule for every type in the type color value, which draws a row per type, the type
// written as its own row key is (`captionRowKey`, D-99). It never
// depends on the caption, the color or the other rules. A rule row resolved for one type
// (`ruleInFills`) carries its id as `rowId`.
/**
 * @param {SpecificRuleInput} rule
 * @param {unknown} [type]
 * @returns {PythonLegendKey}
 */
export const ruleRowId = (rule, type) => {
  if (typeof rule?.rowId === 'string') return /** @type {PythonLegendKey} */ (rule.rowId);
  const normalized = normalizeSpecificRule(rule);
  const id = ruleSelectorRowId(normalized);
  if (normalized.feat !== '*' || !isTypeColorValue(normalized.color)) return /** @type {PythonLegendKey} */ (id);
  if (!normalizeText(type)) throw new Error('A color rule for every feature type in the type color is keyed per feature type: read its rows with captionedRuleRows.');
  return /** @type {PythonLegendKey} */ (`${id}@${captionRowKey(normalizeText(type))}`);
};

/**
 * @param {unknown} canonicalRules
 * @param {unknown} storedRules
 */
export const applySpecificRuleProvenance = (canonicalRules, storedRules) => {
  const storedFileIdentities = new Set(
    (Array.isArray(storedRules) ? storedRules : [])
      .filter((rule) => rule?.fromFile)
      .map(identityKey)
  );
  return (Array.isArray(canonicalRules) ? canonicalRules : []).map((rule) => {
    const normalized = normalizeSpecificRule(rule, { fromFile: false });
    return storedFileIdentities.has(identityKey(normalized))
      ? { ...normalized, fromFile: true }
      : normalized;
  });
};

// The key of the Legend row a rule draws is its id (`ruleRowId`); Python keeps
// a rule's caption and draws it, numbered by the naming rule
// (legend-row-names.js), and merges rows of one drawn name and one swatch.
/** @param {unknown} value @returns {SwatchColor} */
const fillOf = (value) => /** @type {SwatchColor} */ (fillIdentity(value));
// A caption as the Result writes it, each character XML forbids a space (`xmlSafeText`, Python's writer): a rule
// row's name (`data-legend-name`), and the key below.
/** @param {string} caption @returns {string} */
const writtenCaption = (caption) => xmlSafeText(caption);
// The key of the row Python draws under a caption: the caption itself (a
// feature type's row by the type, a rule's row by the rule's caption), where
// N-06 allocates no "<caption> [<hex>]" key; as the Result writes it (Python's `_key_of_name`).
/** @param {string} caption @returns {PythonLegendKey} */
const captionRowKey = (caption) => /** @type {PythonLegendKey} */ (writtenCaption(caption));
// A rule row's name where it is not the row's key (`data-legend-name`, as Python's `_row_attributes` writes it).
/** @param {string} caption @param {PythonLegendKey} key @returns {{ name?: string }} */
const ruleRowName = (caption, key) => {
  const name = writtenCaption(caption);
  return name === key ? {} : { name };
};
// A Legend caption as the Result writes it, '' for a blank caption: read as gbdraw reads a caption
// (`readRuleCaption`), each character XML forbids a space. The one reading of a caption that the Legend editor and the
// color editors check, commit and write (a rename, an editor row's name, a typed row name), so a caption of only a
// forbidden or ignorable character is blank there as in the Legend (OV-4616), and an edit writes the key and name
// Generate writes (OV-4626).
/** @param {unknown} caption @returns {PythonLegendKey} */
export const writtenLegendCaption = (caption) => captionRowKey(readRuleCaption(caption));
// The key of the row a rule's caption names, '' for a blank caption: the one reading of a rule's caption as a row key
// outside the allocation by fill.
/** @param {{ cap?: unknown } | null | undefined} rule @returns {PythonLegendKey} */
export const legendRuleCaption = (rule) => writtenLegendCaption(rule?.cap);
/** @param {Pick<SpecificColorRule, 'cap' | 'color'>} rule */
const allocatedRowBase = (rule) => `${captionRowKey(rule.cap)} [${fillIdentity(rule.color)}]`;
// The caption of a rule as a saved Session or a color table file is read
// (PD-OI-042 scenario revision 2, accepted residual risk). Builds from
// first-parent `main` fe6861f0 until the naming rule saved the key above as
// the caption of a rule whose caption was written with several colors. A
// caption, read first as gbdraw reads a caption (`readRuleCaption`), that ends
// in the color ID of its own rule is read without it, once; one that would be
// left blank is read as it was. Python's reading is
// gbdraw/legend/table.py::saved_rule_caption; both answer
// tests/fixtures/saved_rule_captions.json.
/** @param {string} caption @param {unknown} color */
export const savedRuleCaption = (caption, color) => {
  const read = readRuleCaption(caption);
  const colorId = allocatedRowBase({ cap: '', color: String(color ?? '') });
  const name = read.endsWith(colorId) ? read.slice(0, -colorId.length) : read;
  return readRuleCaption(name) ? name : read;
};
// Whether a rule of a saved Session is one Reset fill color wrote before it
// wrote the type color value: a `hash` rule named like its type's "other"
// Legend row in the type's color (`ruleFill` of the type color value, so the
// fallback color for a type the colors do not hold) in one of the type colors
// of the Session's drawing (`typeColors()`, called only for a rule so named;
// `savedResetTypeColors`). The Web of first-parent `main` since 17e2c9dee
// (#312, which brought a6aa233f3; Session 39, first released in 0.14.0) wrote
// it for a feature another rule still colored; "This
// feature only" under the scope dialog's default name writes that name in a
// picked color, so the color must match. Python's reading is
// gbdraw/legend/table.py::is_saved_reset_rule; both answer
// tests/fixtures/saved_rule_captions.json (`rules`).
/**
 * @param {{ readonly feat?: unknown, readonly qual?: unknown, readonly color?: unknown }} rule
 * @param {string} caption The caption as `savedRuleCaption` reads it.
 * @param {() => readonly FeatureTypeColors[]} typeColors
 */
export const isSavedResetRule = (rule, caption, typeColors) => {
  const type = normalizeText(rule.feat);
  return normalizeText(rule.qual).toLowerCase() === 'hash' && caption === otherFeatureRowKey(type)
    && typeColors().some((colors) => fillIdentity(ruleFill(TYPE_COLOR_VALUE, type, colors)) === fillIdentity(rule.color));
};
// The type colors a reset rule of a Session drawn in `typeColors` with the
// palette `palette` may have been written in (`isSavedResetRule`):
// `typeColors`, and `typeColors` with the rows the palette held in the release
// that wrote such rules (`earlierPaletteRows`, OV-3259). Python's twin is
// gbdraw/session_drawings.py::saved_reset_type_colors; both answer
// tests/fixtures/saved_rule_captions.json (`rules`).
/**
 * @param {FeatureTypeColors} typeColors
 * @param {unknown} palette
 * @returns {FeatureTypeColors[]}
 */
export const savedResetTypeColors = (typeColors, palette) => {
  const name = currentPaletteName(String(palette || 'default'));
  const earlier = Object.hasOwn(MODE_SLICE_DEFAULTS.earlierPaletteRows.palettes, name)
    ? MODE_SLICE_DEFAULTS.earlierPaletteRows.palettes[name] : null;
  return earlier ? [typeColors, { ...typeColors, ...earlier }] : [typeColors];
};
/**
 * Saved rules with each caption read by `savedRuleCaption`, and, given the
 * type colors of the saved drawing (a Session; an imported file gives none),
 * each rule `isSavedResetRule` names read as the type color value without a
 * caption. An entry that is no object stays (the rules' reader drops it, listed).
 * @template {{ readonly feat?: unknown, readonly qual?: unknown, readonly cap?: unknown, readonly color?: unknown }} Rule
 * @param {readonly Rule[]} rules
 * @param {() => readonly FeatureTypeColors[]} [typeColors] The type colors a reset rule may have been written in
 *   (`savedResetTypeColors`).
 * @returns {Rule[]}
 */
export const savedSpecificRules = (rules, typeColors) => {
  /** @type {readonly FeatureTypeColors[] | null} */
  let colors = null;
  const colorsOnce = () => (colors ||= /** @type {() => readonly FeatureTypeColors[]} */ (typeColors)());
  return rules.map((rule) => {
    if (!rule || typeof rule !== 'object') return rule;
    const caption = String(rule.cap ?? '');
    const read = savedRuleCaption(caption, rule.color);
    if (typeColors && isSavedResetRule(rule, read, colorsOnce)) return { ...rule, cap: '', color: TYPE_COLOR_VALUE };
    return read === caption ? rule : { ...rule, cap: read };
  });
};
/**
 * The color of a per-feature color edit: an edit object's `color`, or an
 * older bare color.
 * @param {unknown} edit
 * @returns {unknown}
 */
export const featureColorEditColor = (edit) => (
  edit && typeof edit === 'object' && Object.hasOwn(edit, 'color') ? /** @type {{ color?: unknown }} */ (edit).color : edit
);
/**
 * The color rules a saved drawing was saved with, unread, and the type colors
 * `savedSpecificRules` reads them in (none for an imported file), by which the
 * drawing's per-feature color edits are read (`savedFeatureColorEdits`).
 * @typedef {{
 *   readonly rules: readonly { readonly feat?: unknown, readonly qual?: unknown, readonly cap?: unknown, readonly color?: unknown }[],
 *   readonly typeColors?: () => readonly FeatureTypeColors[]
 * }} SavedRuleReading
 */
// Per-feature color edits as a saved Session is read, with the rules it was
// saved with: an older build wrote a rule's rewritten caption into the edits of
// the features the rule colored, so an edit's caption is read as its rule's is,
// by the edit's own color. An edit in the Legend group of a saved rule that the
// rules' reading reads away (an older Reset fill color rule, read as the type
// color value: `savedSpecificRules`) is read away with it, as a rule commit
// writes no edit for a type color rule (`refreshFeatureOverrides`, OV-4523).
// Edits of a drawing saved without rules of their group stay.
/**
 * @param {unknown} edits Unvalidated: a map of no object is no edit, as its
 *   reader (`readFeatureColorEdits`) lists it (OV-866).
 * @param {SavedRuleReading} [reading] The saved rules; none: every edit stays.
 * @returns {Record<string, unknown>}
 */
export const savedFeatureColorEdits = (edits, { rules, typeColors } = { rules: [] }) => {
  const saved = rules.filter(isPlainObject);
  const read = savedSpecificRules(saved, typeColors);
  /** @param {Pick<SpecificColorRule, 'cap' | 'color'>} group */
  const readAway = (group) => saved.some((rule) => inRuleGroup({ cap: savedRuleCaption(String(rule.cap ?? ''), rule.color), color: String(rule.color ?? '') }, group))
    && !read.some((rule) => inRuleGroup(group, rule));
  return Object.fromEntries(Object.entries(isPlainObject(edits) ? edits : {}).flatMap(
    /** @param {[string, unknown]} entry @returns {[string, unknown][]} */ ([key, edit]) => {
    if (!edit || typeof edit !== 'object' || typeof (/** @type {{ caption?: unknown }} */ (edit)).caption !== 'string') return [[key, edit]];
    const { caption, color } = /** @type {{ caption: string, color?: unknown }} */ (edit);
    const readCaption = savedRuleCaption(caption, color);
    if (readAway({ cap: readCaption, color: String(color ?? '') })) return [];
    return [[key, readCaption === caption ? edit : { ...edit, caption: readCaption }]];
  }));
};

/**
 * A displayed feature as the allocation reads it: its type and the fill Python
 * drew it with (a catalog row's `fill_color`), with its known rule matches, and
 * its rendered id (`svg_id`), by which a Legend row stroke reaches it.
 * @typedef {{ type?: unknown, fill_color?: unknown, svg_id?: unknown }} LegendRowFeature
 */

/**
 * The Legend state the allocation reads.
 * @typedef {object} LegendRowContext
 * @property {ReadonlyMap<PythonLegendKey, PythonLegendRow>} pythonRows Python's rows of the displayed
 *   Result (`pythonLegendRows`; none before the first Generate); a live reader's name a rule row as the next
 *   Generate writes it (feature-visibility.js `nextGenerateLegendRows`, D-117). A rule is compared with each row's key
 *   and the fill Python drew for it, as Python allocates (`generated_fills`, R15-4), never with the
 *   color a row's swatch shows (OV-294).
 * @property {readonly string[]} originalLegendOrder
 * @property {readonly Partial<SpecificColorRule>[]} rules
 * @property {Iterable<LegendRowFeature>} features The features the displayed Result draws
 *   (feature-visibility.js `displayedDrawnFeatures`), with their known rule matches (`rowsLeftOut`).
 * @property {FeatureTypeColors} palette The color each feature type takes without a rule, as the displayed
 *   Result applies it (`appliedFeatureColors`); the feature rows read it (`featureLegendRows`).
 */

/**
 * The colors of the feature types, by type and `default` (color-utils.js `appliedFeatureColors`).
 * @typedef {Readonly<Record<string, string>>} FeatureTypeColors
 */

/**
 * The color rules the drawn features take, read in one pass of `features`.
 * @typedef {object} DrawnRuleMatches
 * @property {boolean} known Whether every drawn feature's match is known. Each reader says what an
 *   unknown match means to it.
 * @property {ReadonlyMap<Partial<SpecificColorRule>, readonly LegendRowFeature[]>} takenBy Each captioned
 *   rule of `rules` that some drawn feature with a known match takes as its first rule, and those features.
 * @property {FeatureLegendRows} rows The feature rows Generate draws for them, a feature of an unknown
 *   match read as `options.unknownMatch` says.
 * @property {(feature: LegendRowFeature) => SpecificRuleInput | null | undefined} winnerOf The rule a feature
 *   takes as its first rule: null for none, undefined while its match is not known.
 */

/**
 * A drawn feature as the feature rows read it: its type, and the rule it takes (null: no rule; it is drawn
 * in its type's color).
 * @typedef {{ type: string, winner: SpecificRuleInput | null }} LegendRowUse
 */

/**
 * The row a feature is in: a type's own row or its "other" row, by its key; a captioned rule's row, as the
 * caption and color of its rules (its key: `ruleRowId`); null
 * for none.
 * @typedef {PythonLegendKey | Pick<SpecificColorRule, 'cap' | 'color' | 'rowId'> | null} FeatureLegendRow
 */

/**
 * The feature rows of a Legend (`featureLegendRows`).
 * @typedef {object} FeatureLegendRows
 * @property {readonly string[]} present The drawn types, in the order they first appear.
 * @property {(type: string) => boolean} rulesDraw Whether features of the type take a captioned rule of the
 *   type (or of every type): its features of no rule then form its "other" row.
 * @property {(type: string) => PythonLegendKey | null} typeRow The renderer's own row of a drawn type.
 * @property {(type: string, winner: SpecificRuleInput | null) => FeatureLegendRow} rowOf The row a feature of
 *   the type is in, by the rule it takes; a feature that is not drawn gets the row it would join.
 * @property {(rule: SpecificRuleInput) => boolean} drawsRow Whether a captioned rule draws a row: whether drawn
 *   features take it, by its row id (`ruleRowId`; D-44).
 * @property {(key: string) => string | null} otherRowType The drawn type whose "other" row (a row the drawing
 *   names, of its features of no rule) `key` is; null when `key` is no such row.
 * @property {() => FeatureLegendRowEntry[]} rows THE order in which the Legend adds the feature rows: for each
 *   drawn type, in `present` order, the captioned rules of the type that its features take, in table order (a
 *   rule for every type once per type), then its renderer row; each renderer row once. Rows of one name and one
 *   swatch are one row, under the first one's key (Python's `FeatureLegendRows.rows` and `LegendTable`).
 */

/**
 * A feature row in the Legend's order (`FeatureLegendRows.rows`): a rule row as its rule, a renderer row (a type's
 * own or "other" row) as its key.
 * @typedef {SpecificColorRule | PythonLegendKey} FeatureLegendRowEntry
 */

/**
 * What a rule row's key reads of the Results it is drawn in: the features they draw and the type colors they draw
 * them in (`ruleFillsOf`). Every reader of a key passes it; a reader of no Result says so with no features.
 * @typedef {Pick<LegendRowContext, 'features' | 'palette'>} DrawnLegendState
 */

/**
 * What one Result of a drawing gives the keys of its rule rows: the features it draws, the type colors it draws them
 * in, and Python's rows of it (none before its first Generate, nor where a reader has none).
 * @typedef {Pick<LegendRowContext, 'features' | 'palette' | 'pythonRows'>} ResultLegendState
 */

/**
 * The features one Result renders as a holder keeps them, read when a key reads them: a catalog admission's map by
 * rendered ID (`renderedFeaturesByResult`), or what a holder without one reads in its place.
 * @typedef {{ values(): Iterable<LegendRowFeature> }} ResultRenderedFeatures
 */

/**
 * What a reader holds of the Results of one drawing, in which their rule rows are keyed (`resultLegendRowContexts`):
 * each Result's rendered features, by index (`renderedFeaturesByResult`; none for a Result it holds none of), the
 * type colors they are drawn in, Python's rows of each Result where the reader has them (one per Result, by index;
 * none at Generate's compile, which keys before Python draws), and the features still drawn (`drawn`; every
 * rendered feature without it).
 * @typedef {{ renderedFeaturesByResult: readonly (ResultRenderedFeatures | undefined)[], palette: FeatureTypeColors,
 *   pythonRowsByResult?: readonly ReadonlyMap<PythonLegendKey, PythonLegendRow>[],
 *   drawn?: (feature: LegendRowFeature) => boolean }} DrawingResults
 */

/** @type {ReadonlyMap<PythonLegendKey, PythonLegendRow>} */
const NO_PYTHON_ROWS = new Map();

// The key of a feature type's "other" row: Python's `_other_feature_legend_key`.
/** @param {string} type @returns {PythonLegendKey} */
export const otherFeatureRowKey = (type) => captionRowKey(type === 'CDS' ? 'other proteins' : `other ${type}s`);

// THE rows each Legend edit of one kind (the names, the hidden rows, the order, the colors or the strokes) lands on,
// by the edits' keys in their order: Python's `_landed_legend_rows` and `resolve_legend_row_key`, which every reader
// of an edit's key calls (D-73, D-76, D-77). A key reads the row of that id; else the rows drawn with that name
// before the edits (`Hits (2)`); else the rows written with that name (a rule's caption, `Hits`); else, while the
// drawing has no row of the key (a captioned rule draws some of the type's features), the "other" row of the key
// read as a feature type, unless an edit of the same kind lands on that row itself. A key that is no feature type's
// has no "other" row in a drawing, so it lands on none.
/**
 * @param {ReadonlyMap<PythonLegendKey, Pick<PythonLegendRow, 'name' | 'drawnName'>>} rows Every row the drawing
 *   draws, by key (`pythonLegendRows`).
 * @param {readonly string[]} keys The keys the edits of one kind name, in their order.
 * @returns {PythonLegendKey[][]} The rows each edit lands on, in the edits' order.
 */
export const landedLegendRowKeys = (rows, keys) => {
  const resolved = keys.map((key) => legendKeyRows(rows, key));
  const named = new Set(resolved.flat());
  return resolved.map((found, at) => {
    const other = otherFeatureRowKey(keys[at]);
    return found.length > 0 || !rows.has(other) || named.has(other) ? found : [other];
  });
};

// The rows the executor applies each edit of one kind to (`landedLegendRowKeys`), by the edits' keys in their order:
// a key that reads no row stays on itself, so a required row's absence is still found (OV-63). A row a delete of the
// drawing hides (`deletedKeys`, landed by the same rule) takes none of a stroke's: a deleted row strokes nothing,
// also when a type key's stroke lands on its deleted "other" row (OV-293, OV-4670).
/**
 * @param {ReadonlyMap<PythonLegendKey, Pick<PythonLegendRow, 'name' | 'drawnName'>>} rows
 * @param {readonly string[]} keys The keys the edits of one kind name, in their order.
 * @param {readonly string[]} [deletedKeys] The keys the drawing's deletes name (`draftLegendRows`' deleted rows).
 * @returns {PythonLegendKey[][]} The rows each edit is applied to (a key that reads no row names one by its key, the
 *   cast), in the edits' order.
 */
export const legendEditRows = (rows, keys, deletedKeys = []) => {
  /** @param {readonly string[]} edits */
  const landedOrOwn = (edits) => landedLegendRowKeys(rows, edits)
    .map((found, at) => (found.length > 0 ? found : [/** @type {PythonLegendKey} */ (edits[at])]));
  const deleted = new Set(landedOrOwn(deletedKeys).flat());
  return landedOrOwn(keys).map((found) => found.filter((row) => !deleted.has(row)));
};

// The keys of the edits of one kind that land on each row (`legendEditRows`), by the row: the edits a row shows. The
// Legend tab reads a row's hidden state, color and stroke through it, as the executor lands them (D-73, D-76).
/**
 * @param {ReadonlyMap<PythonLegendKey, Pick<PythonLegendRow, 'name' | 'drawnName'>>} rows
 * @param {readonly string[]} keys The keys the edits of one kind name.
 * @returns {Map<PythonLegendKey, PythonLegendKey[]>} Each row an edit lands on, and the keys of the edits on it (each
 *   names a row by its key, the cast), in their order.
 */
export const legendRowEditKeys = (rows, keys) => {
  /** @type {Map<PythonLegendKey, PythonLegendKey[]>} */
  const byRow = new Map();
  legendEditRows(rows, keys).forEach((found, at) => found.forEach((row) => {
    byRow.set(row, [...(byRow.get(row) || []), /** @type {PythonLegendKey} */ (keys[at])]);
  }));
  return byRow;
};

// The rows a key reads by its id, else by a drawn name, else by a written name (`resolve_legend_row_key`).
/**
 * @param {ReadonlyMap<PythonLegendKey, Pick<PythonLegendRow, 'name' | 'drawnName'>>} rows
 * @param {string} key
 * @returns {PythonLegendKey[]}
 */
const legendKeyRows = (rows, key) => {
  if (rows.has(/** @type {PythonLegendKey} */ (key))) return [/** @type {PythonLegendKey} */ (key)];
  /** @param {'drawnName' | 'name'} reading */
  const named = (reading) => [...rows].filter(([, row]) => row[reading] === key).map(([rowKey]) => rowKey);
  const drawn = named('drawnName');
  return drawn.length > 0 ? drawn : named('name');
};

// The type among `types` whose own row or "other" row `key` is.
/** @param {string} key @param {Iterable<string>} types @returns {string | undefined} */
const typeOfRow = (key, types) => [...types].find((type) => key === type || key === otherFeatureRowKey(type));
// The type whose row `key` is, among `types`; else the key itself, a key that
// names a type's row.
/** @param {PythonLegendKey} key @param {Iterable<string>} types @returns {string} */
export const legendRowType = (key, types) => typeOfRow(key, types) ?? key;

// Whether a rule draws the features it takes as features of no rule: in their type's own color and Legend row. An
// uncaptioned rule of the type color value does (Python's `rule_use`).
/** @param {SpecificRuleInput} rule */
export const drawsAsTypeColor = (rule) => {
  const normalized = normalizeSpecificRule(rule);
  return isTypeColorValue(normalized.color) && !normalized.cap;
};
// A normalized rule as the Legend reads a feature of `type` that takes it: its caption and the fill it draws the type
// in, written as the rules are, with the id of the row it draws for the type (`ruleRowId`); null for an uncaptioned
// rule of the type color value (Python's `rule_use`).
/**
 * @param {string} type
 * @param {SpecificColorRule} rule
 * @param {FeatureTypeColors} palette
 * @returns {SpecificColorRule | null}
 */
const ruleUse = (type, rule, palette) => (drawsAsTypeColor(rule)
  ? null : { ...normalizeSpecificRule(rule), cap: rule.cap, color: normalizeColor(ruleFill(rule.color, type, palette)), rowId: ruleRowId(rule, type) });
// Whether, in the type colors `palette`, a feature of `type` that `winner` colors is drawn as `rule` would draw it
// (OV-4609): the same `ruleUse`, so the same fill and Legend row (`legendGroupKey`), or both draw it as no rule does.
/**
 * @param {FeatureTypeColors} palette
 * @returns {(type: string, winner: SpecificRuleInput, rule: SpecificRuleInput) => boolean}
 */
export const rulesDrawAlike = (palette) => (type, winner, rule) => {
  const [one, other] = [winner, rule].map((row) => ruleUse(type, normalizeSpecificRule(row), palette));
  return one === null || other === null ? one === other : legendGroupKey(one) === legendGroupKey(other);
};

// THE feature rows of a Legend and the row each drawn feature is in, the twin
// of Python's `FeatureLegendRows` (gbdraw/legend/table.py), whose rows Generate
// draws: both answer tests/fixtures/legend_generated_rows.json (`feature_rows`).
// A rule for every type (`*`) is read as the same rule written for each type
// (OV-3460). The captioned rules the drawn features take, by the features'
// type and the rule's row id (`ruleRowId`), are used (Python's `legend_rule_use`;
// OV-3465): a rule no feature takes draws no row beside a rule of its caption
// and color that features take (D-44). A
// type whose features take a captioned rule draws its "other" row for its
// features of no rule, and no row for its features of an uncaptioned rule;
// any other type draws its own row (Legend contract 05A4-04 L-C2, L-C3). A
// rule of the type color value (`TYPE_COLOR_VALUE`) draws each type in its
// color (`ruleFill`); one without a caption draws its features as features of
// no rule (Python's `rule_use`).
/**
 * @param {readonly SpecificRuleInput[]} rules The rule table, in table order.
 * @param {Iterable<LegendRowUse>} drawn The drawn features.
 * @param {FeatureTypeColors} palette The type colors.
 * @returns {FeatureLegendRows}
 */
export const featureLegendRows = (rules, drawn, palette) => {
  const table = rules.map((rule) => normalizeSpecificRule(rule));
  /** @param {string} type @param {SpecificColorRule} rule A rule resolved for the type (`ruleUse`), with its row id. */
  const typeUse = (type, rule) => JSON.stringify([type, rule.rowId]);
  /** @type {Set<string>} The captioned rules the drawn features take, by `typeUse`. */
  const used = new Set();
  /** @type {Set<string>} */
  const defaultTypes = new Set();
  /** @type {Set<string>} */
  const present = new Set();
  for (const { type, winner } of drawn) {
    present.add(type);
    const rule = winner && ruleUse(type, normalizeSpecificRule(winner), palette);
    if (!rule) defaultTypes.add(type);
    else if (rule.cap) used.add(typeUse(type, rule));
  }
  /** @param {string} type The captioned rules of a type, its own and those for every type, in the fill each draws it in. */
  const typeRules = (type) => table.filter((rule) => (rule.feat === type || rule.feat === '*') && rule.cap)
    .map((rule) => /** @type {SpecificColorRule} */ ({ ...rule, ...ruleUse(type, rule, palette) }));
  /** @type {Map<string, boolean>} */
  const drawsByType = new Map();
  /** @param {string} type */
  const rulesDraw = (type) => {
    if (!drawsByType.has(type)) drawsByType.set(type, typeRules(type).some((rule) => used.has(typeUse(type, rule))));
    return /** @type {boolean} */ (drawsByType.get(type));
  };
  /** @param {string} type */
  const typeRow = (type) => {
    if (!table.some((rule) => rule.feat === type || rule.feat === '*') || !rulesDraw(type)) return captionRowKey(type);
    return defaultTypes.has(type) ? otherFeatureRowKey(type) : null;
  };
  return {
    present: [...present],
    rulesDraw,
    typeRow,
    rowOf: (type, winner) => {
      const rule = winner && ruleUse(type, normalizeSpecificRule(winner), palette);
      if (rule?.cap) return rule;
      if (!rulesDraw(type)) return captionRowKey(type);
      return rule ? null : otherFeatureRowKey(type);
    },
    drawsRow: (rule) => {
      const normalized = normalizeSpecificRule(rule);
      return Boolean(normalized.cap)
        && [...present].some((type) => used.has(typeUse(type, /** @type {SpecificColorRule} */ (ruleUse(type, normalized, palette)))));
    },
    otherRowType: (key) => [...present].find((type) => key !== type && typeRow(type) === key) ?? null,
    rows: () => {
      const rendererRows = new Set([...present].map(typeRow));
      /** @type {Set<string>} */
      const placed = new Set();
      return [...present].flatMap((type) => [
        ...typeRules(type).filter((rule) => used.has(typeUse(type, rule))),
        ...[captionRowKey(type), otherFeatureRowKey(type)].filter((key) => rendererRows.has(key) && !placed.has(key) && placed.add(key))
      ]);
    }
  };
};

// Whether a key is the row of a default track: "<NT> content" and "<NT> skew",
// each also as "(+)" and "(-)", and "Depth" (gbdraw/legend/table.py::
// _generated_legend_rows; tests/fixtures/legend_generated_rows.json holds
// Python's keys). The track rows of the request that drew the Result give its
// fill (track-legend-rows.js, OV-484).
const TRACK_ROW = /^[ACGTU]{2} (content|skew)(?: \([+-]\))?$/;
/** @param {string} key */
export const isTrackLegendKey = (key) => key === 'Depth' || TRACK_ROW.test(key);

// The one owner of which rules the displayed Result's drawn features take as
// their first rule, whether every match is known (`ruleMatcher().firstIfKnown`),
// and the feature rows Generate draws for them (`featureLegendRows`).
/**
 * @param {Pick<LegendRowContext, 'rules' | 'features' | 'palette'>} context
 * @param {{ unknownMatch?: 'none' | 'bestKnown' }} [options] How `rows` read a feature whose match is not
 *   known: as one no rule colors (`none`), or by its best known match (`bestKnown`, `ruleMatcher().first`).
 * @returns {DrawnRuleMatches}
 */
export const drawnRuleMatches = ({ rules = [], features = [], palette }, { unknownMatch = 'none' } = {}) => {
  const matcher = ruleMatcher([...rules]);
  const winnerOf = matcher.firstIfKnown;
  let known = true;
  /** @type {Map<Partial<SpecificColorRule>, LegendRowFeature[]>} */
  const takenBy = new Map();
  /** @type {LegendRowUse[]} */
  const drawn = [];
  for (const feature of features) {
    const rule = winnerOf(feature);
    if (rule === undefined) known = false;
    const read = rule === undefined && unknownMatch === 'bestKnown' ? matcher.first(feature) : rule;
    drawn.push({ type: normalizeText(feature.type), winner: read ?? null });
    if (!rule || !readRuleCaption(rule.cap)) continue;
    const colored = takenBy.get(rule);
    if (colored) colored.push(feature);
    else takenBy.set(rule, [feature]);
  }
  return { known, takenBy, rows: featureLegendRows(rules, drawn, palette), winnerOf };
};

/**
 * The Legend row each drawn feature is in, by its key (`drawnFeatureRowKeys`).
 * @typedef {object} DrawnFeatureRowKeys
 * @property {boolean} known Whether every drawn feature's match is known.
 * @property {(feature: LegendRowFeature) => PythonLegendKey | null | undefined} keyOf The key of the row the
 *   feature is in; null for none; undefined while it is not known: the feature's own match, or (while some
 *   match is not known) a match that decides whether its type draws its own row or its "other" row.
 */

// THE one owner of the Legend row each drawn feature is in, by the row's key,
// as Generate draws it: a feature with a color edit that names a row is in
// that row (`editRowOf`); a feature a captioned rule takes, in that rule's
// row; a feature of no captioned rule whose color edit a rule draws, in that
// rule's row (`editRowOf`); any other in the row of the rule it takes
// (`featureLegendRows().rowOf`); a rule's row by the rule's id
// (`ruleLegendCaptions`), which does not read Python's rows. It reads no paint:
// two rows of one color keep their own features (a Legend row stroke reaches
// only its row's, Owner 2026-11-14). One pass of the matches.
/**
 * @param {LegendRowContext} context
 * @param {{ editRowOf?: (feature: LegendRowFeature) => FeatureLegendRow | undefined }} [options]
 *   `editRowOf`: the row a feature's color edit puts it in, undefined for none (`editLegendRow`).
 * @returns {DrawnFeatureRowKeys}
 */
export const drawnFeatureRowKeys = (context, { editRowOf = () => undefined } = {}) => {
  const matches = drawnRuleMatches(context);
  const ruleRowKey = ruleLegendCaptions(context);
  const targeted = new Set((context.rules || []).map((rule) => normalizeSpecificRule(rule).feat));
  /** @param {FeatureLegendRow} row @param {string} type */
  const keyOfRow = (row, type) => (row === null || typeof row === 'string' ? row : ruleRowKey(row, type));
  return {
    known: matches.known,
    keyOf: (feature) => {
      const edited = editRowOf(feature);
      if (edited === null || typeof edited === 'string') return edited;
      const type = normalizeText(feature.type);
      const winner = matches.winnerOf(feature);
      if (winner === undefined || (!matches.known && (targeted.has('*') || targeted.has(type)))) return undefined;
      const ruleRow = edited && !(winner && normalizeText(winner.cap)) ? edited : matches.rows.rowOf(type, winner);
      return keyOfRow(ruleRow, type);
    }
  };
};

/**
 * The type colors and the drawn types a rule of the type color value is read with (`ruleRowFills`).
 * @typedef {{ palette: FeatureTypeColors, types: readonly string[] }} RuleFills
 */

// The drawn types of a Legend row context, in the order they first appear, read from its features once, when a
// reader first needs them: only a rule for every type of the type color value draws a row per drawn type
// (`typedRowFills`), so the rows of other rules are keyed without a pass over the features.
/** @param {DrawnLegendState} context @returns {RuleFills} */
export const ruleFillsOf = ({ features = [], palette }) => {
  /** @type {readonly string[] | null} */
  let types = null;
  return { palette, get types() { return (types ??= [...new Set(Array.from(features, (feature) => normalizeText(feature.type)))]); } };
};

// A rule as the row it draws for a feature of `type` reads it, normalized:
// of the type color value, in the color of its own type, or, a rule for every
// type (`*`), of `type`; any other rule as written. A rule that comes resolved
// (a row of `ruleRowFills`) reads as it is. A rule for every type of the type
// color value draws a row per type (`typedRowFills`), so it has no row without
// `type`: reading it without one throws, rather than keying it in a color no
// row has (OV-3803).
/**
 * @param {SpecificRuleInput} rule
 * @param {RuleFills} fills
 * @param {unknown} [type] The type of the feature the row is for; required for a `*` rule of the type color value.
 * @returns {SpecificColorRule}
 */
const ruleInFills = (rule, fills, type) => {
  const normalized = normalizeSpecificRule(rule);
  if (!isTypeColorValue(normalized.color)) return normalized;
  const drawnType = normalized.feat === '*' ? normalizeText(type) : normalized.feat;
  // ruleRowId owns the refusal of a rule for every type without its drawn type.
  const rowId = ruleRowId(normalized, drawnType);
  return { ...normalized, color: normalizeColor(ruleFill(normalized.color, drawnType, fills.palette)), rowId };
};
// The rows a rule can draw, each with the type it is drawn for (`*`: every
// type) and the rule in that row's fill (`ruleInFills`): one, or a rule for
// every type of the type color value once in the color of each drawn type
// (Python's `FeatureLegendRows.rule_fills`).
/**
 * @param {SpecificRuleInput} rule
 * @param {RuleFills} fills
 * @returns {{ type: string, row: SpecificColorRule }[]}
 */
const typedRowFills = (rule, fills) => {
  const normalized = normalizeSpecificRule(rule);
  if (normalized.feat !== '*' || !isTypeColorValue(normalized.color)) return [{ type: normalized.feat, row: ruleInFills(normalized, fills) }];
  return fills.types.map((type) => ({ type, row: ruleInFills(normalized, fills, type) }));
};
// Whether revising `rows` of `current` into `next` keeps each Legend row it
// touches whole: no other rule draws a row with a revised rule, before or
// after. Such a revision moves no row, since its rules keep their places
// (OV-158). One that takes part of a row, or meets another row's rules, can
// move a row: the row's first drawing rule changes (OV-2264). The rows are
// keyed in the type colors and drawn types of the shown drawing (`fills`).
/**
 * @param {readonly Partial<SpecificColorRule>[]} current
 * @param {readonly Partial<SpecificColorRule>[]} next
 * @param {readonly Partial<SpecificColorRule>[]} rows
 * @param {RuleFills} fills
 */
export const revisesWholeRuleRows = (current, next, rows, fills) => /** @type {const} */ ([
  [current, (/** @type {Partial<SpecificColorRule>} */ rule) => rows.includes(rule)],
  [next, (/** @type {Partial<SpecificColorRule>} */ rule) => !current.includes(rule)]
]).every(([table, revised]) => {
  /** @param {Partial<SpecificColorRule>} rule */
  const keysOf = (rule) => ruleRowFills(rule, fills).map((row) => ruleRowId(row));
  const captioned = table.filter((rule) => readRuleCaption(rule.cap));
  const touched = new Set(captioned.filter(revised).flatMap(keysOf));
  return !captioned.some((rule) => !revised(rule) && keysOf(rule).some((key) => touched.has(key)));
});

// The color a feature of `type` takes when it joins the row `rule` draws
// for it ("Use existing"): `shown`, the color of that row; `written`, the
// color its own rule is written in. A rule of the type color value keeps that
// value for a feature of its type (or of any type, a rule for every type), so
// the feature stays in the row after a palette change; a feature of another
// type takes the row's color, which it cannot follow. Null without a rule of a color.
/**
 * @param {SpecificRuleInput | null | undefined} rule
 * @param {unknown} type
 * @param {FeatureTypeColors} palette
 * @returns {{ shown: string, written: string } | null}
 */
export const joinedRuleColor = (rule, type, palette) => {
  const normalized = normalizeSpecificRule(rule ?? {});
  if (!normalized.color) return null;
  const shown = ruleInFills(normalized, { palette, types: [] }, type).color;
  const follows = isTypeColorValue(normalized.color) && (normalized.feat === '*' || normalized.feat === normalizeText(type));
  return { shown, written: follows ? TYPE_COLOR_VALUE : shown };
};
// The color a join of features of `type` into the Legend row of the color-rule group `group` (its name and the
// color it draws that type in) writes (OV-3808): the type color value when one of `rules` in that group is of that
// value for `type` (`joinedRuleColor`), or when the group is the type's own row or its "other" row in the type's
// color and none of `rules` is in that group (its caption and the color it shows for `type`), so the joined features
// stay in the row after a palette change; else the group's color, also when a rule of a hex color is in such a group,
// drawn or not (OV-3810). The Legend Merge, the feature popup's pick of a group and "Use existing" read this one owner.
/**
 * @param {readonly SpecificRuleInput[]} rules
 * @param {{ name: string, color: string }} group
 * @param {unknown} type The one type of the joined features; without one, the group's color.
 * @param {FeatureTypeColors} palette
 * @returns {string}
 */
export const joinedGroupColor = (rules, group, type, palette) => {
  const typeText = normalizeText(type);
  if (!typeText) return group.color;
  const written = rules.flatMap((rule) => {
    const joined = joinedRuleColor(rule, type, palette);
    return joined && inRuleGroup({ cap: group.name, color: group.color }, { cap: normalizeSpecificRule(rule).cap, color: joined.shown }) ? [joined.written] : [];
  });
  const typeRow = typeOfRow(normalizeText(group.name), [typeText]) !== undefined
    && fillIdentity(ruleFill(TYPE_COLOR_VALUE, typeText, palette)) === fillIdentity(group.color);
  return written.includes(TYPE_COLOR_VALUE) || typeRow && written.length === 0 ? TYPE_COLOR_VALUE : group.color;
};
/** @param {SpecificRuleInput} rule @param {RuleFills} fills @returns {SpecificColorRule[]} */
export const ruleRowFills = (rule, fills) => typedRowFills(rule, fills).map(({ row }) => row);
/** @param {readonly SpecificRuleInput[]} rules @param {RuleFills} fills */
export const rulesInFills = (rules, fills) => rules.flatMap((rule) => ruleRowFills(rule, fills));
// The rows of `rules`, each as its id (`ruleRowId` of the rule in that row's
// fill, so a rule for every type of the type color value is keyed per type,
// OV-3816) and the color it draws the row in (`ruleRowFills`).
/**
 * @param {readonly SpecificRuleInput[]} rules
 * @param {RuleFills} fills
 * @returns {RuleRowColor[]}
 */
export const ruleRowColors = (rules, fills) => rulesInFills(rules, fills).map((row) => ({ caption: ruleRowId(row), color: row.color }));

// The Python rows of feature types the rules take, read from the displayed
// features and their known rule matches (`drawnRuleMatches`; a match not
// known yet colors no feature), only when a captioned rule may need them
// (OV-306): Python draws no row under a feature type's name once a captioned
// rule of that type, or of every type, colors a feature (`rulesDraw`). A row
// Python drew for a rule (OV-307) is keyed by its rule's selector
// (`ruleRowId`), never by a type's or a track's key, so no caption tells it
// from a renderer row.
// `ruleMatches` is `drawnRuleMatches` of the same `context.rules` and
// `context.features`, when the caller read it already, so one compile reads
// the features once; it is an argument, not a context field, so a context
// copied with other rules never carries it.
/**
 * @param {LegendRowContext} context
 * @param {DrawnRuleMatches} [ruleMatches]
 * @param {RuleFills} [fills] `ruleFillsOf(context)`, when the caller read it already.
 * @returns {Set<PythonLegendKey>}
 */
const rowsLeftOut = (context, ruleMatches, fills = ruleFillsOf(context)) => {
  const { rules = [], pythonRows, features = [] } = context;
  const captioned = rulesInFills(rules, fills).filter((rule) => rule.cap);
  const typed = new Set(captioned.map((rule) => rule.feat).filter((feat) => feat === '*' || pythonRows.has(captionRowKey(feat))));
  if (typed.size === 0) return new Set();
  const { rows } = ruleMatches ?? drawnRuleMatches({ rules, features, palette: context.palette });
  const types = [...typed].flatMap((feat) => (feat === '*' ? rows.present : [feat]));
  return new Set(types.filter((type) => pythonRows.has(captionRowKey(type)) && rows.rulesDraw(type)).map(captionRowKey));
};

// Python's rows of the displayed Result that the rules take (`rowsLeftOut`), by key.
/**
 * @param {LegendRowContext} context
 * @param {DrawnRuleMatches} [ruleMatches] As for `rowsLeftOut`.
 * @param {RuleFills} [fills] As for `rowsLeftOut`.
 */
const pythonRowsOf = (context, ruleMatches, fills) => {
  const leftOut = rowsLeftOut(context, ruleMatches, fills);
  return { taken: new Set([...context.pythonRows.values()].filter((row) => row.color && leftOut.has(row.key)).map((row) => row.key)) };
};

/**
 * A feature row Generate draws for a rule table: the rows of one name and one swatch joined into one, under the
 * key of the first (Python's `LegendTable._add`).
 * @typedef {object} TableLegendJoinRow
 * @property {PythonLegendKey} key
 * @property {string} name A rule row's caption; a renderer row's key.
 * @property {string} swatch The fill and the line of its swatch.
 * @property {SpecificColorRule | null} rule The rule of the first row joined; null when that is a renderer row.
 * @property {PythonLegendKey[]} rendererKeys The renderer rows joined (a type's own or "other" row), by key.
 */

/**
 * The feature rows Generate draws for one rule table on the displayed features (`tableLegendRows`).
 * @typedef {object} TableLegendRows
 * @property {TableLegendJoinRow[]} rows In Legend order.
 * @property {readonly string[]} types The drawn feature types (`FeatureLegendRows.present`).
 * @property {boolean} known Whether every drawn feature's match is known.
 */

// The swatch of a row: its fill, and whether it has a rule row's line.
/** @param {SwatchColor} color @param {boolean | undefined} ruleLine */
const swatchOf = (color, ruleLine) => `${color}|${ruleLine !== false}`;

// The renderer rows of a rule table's feature types: each drawn type's own or "other" row, in the color the
// palette gives the type (else the fill Python drew the row in), with the line Python drew it with.
/** @param {ResultLegendState} context @param {FeatureLegendRows} rows @returns {RendererLegendRow[]} */
const typeRendererRows = (context, rows) => rows.present.flatMap((type) => {
  const key = rows.typeRow(type);
  // A type row the displayed Result does not draw yet has no Python row.
  const drawn = key === null ? undefined : context.pythonRows.get(key);
  const color = fillOf(paletteFeatureColor(context.palette, type) ?? drawn?.color);
  return key === null || !color ? [] : [{ caption: key, color, ...(drawn?.ruleLine === false ? { ruleLine: false } : {}) }];
});

// THE feature rows Generate draws for `rules` on the displayed features: `FeatureLegendRows.rows()` in order, a
// rule row keyed by the allocation against the table's own renderer rows, a renderer row by its key, the rows of
// one name and one swatch joined under the first one's key (gbdraw/legend/table.py `prepare_legend_table`).
// A feature whose match is not known yet (a rule it declines; the rerender that asks for answers it) is read by
// its best known match, so a row it still draws stays until then.
// `otherRows` are the renderer rows that are no feature type's row (the track rows).
/**
 * @param {ResultLegendState} context
 * @param {readonly Partial<SpecificColorRule>[]} rules
 * @returns {TableLegendRows}
 */
const tableLegendRows = (context, rules) => {
  const matches = drawnRuleMatches({ rules, features: context.features, palette: context.palette }, { unknownMatch: 'bestKnown' });
  const typeRows = typeRendererRows(context, matches.rows);
  const typeRowOf = new Map(typeRows.map((row) => [row.caption, row]));
  /** @type {TableLegendJoinRow[]} */
  const joined = [];
  for (const entry of matches.rows.rows()) {
    const row = typeof entry === 'string' ? typeRowOf.get(entry) : undefined;
    const source = typeof entry === 'string'
      ? { key: entry, name: entry, swatch: row ? swatchOf(row.color, row.ruleLine) : '', rule: null }
      : { key: ruleRowId(entry), name: entry.cap, swatch: swatchOf(fillOf(entry.color), true), rule: entry };
    const into = source.rule ? joined.find((each) => each.key === source.key)
      : source.swatch ? joined.find((each) => !each.rule && each.name === source.name && each.swatch === source.swatch) : undefined;
    if (!into) joined.push({ ...source, rendererKeys: source.rule ? [] : [source.key] });
    else if (!source.rule) into.rendererKeys.push(source.key);
  }
  return { rows: joined, types: matches.rows.present, known: matches.known };
};

/**
 * The Legend rows a rule commit reads (`ruleCommitLegendRows`).
 * @typedef {object} RuleCommitLegendRows
 * @property {Set<PythonLegendKey>} takenKeys The keys of the rows Python drew that the candidate rules take, whose
 *   listed rows the commit replaces.
 * @property {RuleLegendIntent[]} intents The candidate table's rule rows: the rows whose first row joined is a
 *   rule's, never a type's row a rule joins.
 * @property {Map<PythonLegendKey, PythonLegendKey>} rekeyed The rows whose rule's selector the commit changes, old id
 *   to new id (`movedRuleRows`).
 * @property {Set<PythonLegendKey>} retired The rule rows the commit removes, whose records retire (`retiredRuleRows`).
 */

// The rows a commit of the `candidate` rule table reads, from the rows Generate draws for the `current` and the
// `candidate` table (`tableLegendRows`). `context.rules` are every rule the commit reads (current, candidate and
// retired): the rows Python drew that they take (`rowsLeftOut`: the row of a feature type once a captioned rule
// of the type colors a feature the displayed Result draws, OV-306, and a row Python drew for a rule, OV-307) are
// no renderer rows, and are taken, as is a type's row the candidate no longer draws as a row of its own (a rule
// row of its name and swatch joins it, or a rule takes all its features). A type whose row the candidate still
// draws first, under its own key or its "other" row's (a removed rule gives back the type's own row), keeps its
// listed row, so the sorted order stays edited and Generate replays it; the returning row follows the listed rows,
// as Python ignores a listed key it does not draw (PD-OI-063, OV-1486). This reads only the type rows the candidate
// stops drawing (`dropped`): a row Python drew that the rules take (`rowsLeftOut`, OV-306) is taken all the same.
/**
 * @param {LegendRowContext} context
 * @param {readonly Partial<SpecificColorRule>[]} current
 * @param {readonly Partial<SpecificColorRule>[]} candidate
 * @returns {RuleCommitLegendRows}
 */
export const ruleCommitLegendRows = (context, current, candidate) => {
  const fills = ruleFillsOf(context);
  const { taken } = pythonRowsOf(context, undefined, fills);
  const before = tableLegendRows(context, current);
  const after = tableLegendRows(context, candidate);
  const ruleRows = after.rows.filter((row) => row.rule !== null);
  const rekeyed = movedRuleRows(current, candidate, fills);
  const drawnKeys = new Set(after.rows.map((row) => row.key));
  const rowTypes = new Set(after.rows.filter((row) => row.rule === null)
    .flatMap((row) => row.rendererKeys).map((key) => legendRowType(key, after.types)));
  const dropped = before.known && after.known ? before.rows.filter((row) => row.rule === null && !drawnKeys.has(row.key)
    && !rowTypes.has(legendRowType(row.key, before.types))).map((row) => row.key) : [];
  return {
    takenKeys: new Set([...taken, ...dropped]),
    intents: ruleRows.map(({ key, rule }) => {
      const { cap, color } = /** @type {SpecificColorRule} */ (rule);
      return { caption: key, color, ...ruleRowName(cap, key) };
    }),
    rekeyed,
    retired: retiredRuleRows(current, candidate, fills, rekeyed)
  };
};


/**
 * A Legend row of the renderer: Python's key and the fill Python drew it in
 * (`fillIdentity`), never the caption or the swatch a Legend edit shows.
 * @typedef {object} RendererLegendRow
 * @property {PythonLegendKey} caption
 * @property {SwatchColor} color
 * @property {boolean} [ruleLine] False when Python drew its swatch with another line than a rule row's
 *   (`PythonLegendRow.ruleLine`).
 */

/**
 * A specific color rule as `normalizeSpecificRule` returns it.
 * @typedef {object} SpecificColorRule
 * @property {string} feat
 * @property {string} qual
 * @property {string} val
 * @property {string} color
 * @property {string} cap
 * @property {boolean} [fromFile]
 * @property {PythonLegendKey} [rowId] The id of the row a rule resolved for one type draws (`ruleRowId`).
 */

/**
 * A next rule table that Python answered with the Legend order Generate draws from it on the
 * displayed Result (`SynthesizedColorRules.legend`): a rule row, by the index in `rules` of a rule
 * that draws it and the feature type it is drawn for (`LegendOrderRuleRow`); a text is the key of the
 * renderer's own row of a feature type. Null when the build did not ask for it.
 * @typedef {{ rules: Partial<SpecificColorRule>[], legend: readonly (LegendOrderRuleRow | string)[] | null }} AnsweredRuleTable
 */

/**
 * How a rule table write (rule-actions.js) builds the next table from the one at its turn (OV-444);
 * a row returned as it is or as `revise(row, patch)` keeps its identity. Null writes nothing. A build
 * that Python answers (a group color edit) returns a promise; the write waits for it at its turn, and
 * the answer carries the Legend order of the features `drawnFeatures` gives (the features the
 * displayed Result draws, found by identity in the rule preparation's catalog).
 * @callback SpecificRuleBuild
 * @param {readonly SpecificColorRule[]} current
 * @param {(row: SpecificColorRule, patch: Partial<SpecificColorRule>) => SpecificColorRule} revise
 * @param {() => Iterable<object>} drawnFeatures
 * @param {() => LegendRowContext} legendRows The Legend state of the drawing whose table it builds (its displayed
 *   Result's rows, drawn features and type colors), by which it reads a row's rules and keys its rows.
 * @returns {Partial<SpecificColorRule>[] | AnsweredRuleTable | null
 *   | Promise<Partial<SpecificColorRule>[] | AnsweredRuleTable | null>}
 */

// The rules of one caption and one fill draw one Legend row: that pair is the
// identity of their Legend group, for the row allocation, for the groups below and for two rules drawn alike
// (`rulesDrawAlike`).
// Captions drawn alike (`xmlSafeText`, as Python's Legend writes a caption, `xml_safe_text`) are one caption.
/** @param {Pick<SpecificColorRule, 'cap' | 'color'>} rule */
const legendGroupKey = (rule) => JSON.stringify([xmlSafeText(rule.cap), fillIdentity(rule.color)]);

// Whether `rule` is in the Legend group `group` names: the same caption and the
// same fill identity, a color name or spelling that is one fill being one fill.
/**
 * @param {Pick<SpecificColorRule, 'cap' | 'color'>} group
 * @param {SpecificRuleInput} rule
 */
export const inRuleGroup = (group, rule) => (
  legendGroupKey(normalizeSpecificRule(group)) === legendGroupKey(normalizeSpecificRule(rule))
);

/**
 * The name of a color-rule Legend group: the caption its rules carry, never
 * the key of the row Generate draws for them (N-06).
 * @typedef {string & { readonly __brand: 'ColorRuleGroupName' }} ColorRuleGroupName
 */
/**
 * A color-rule Legend group (PD-OI-061 revision 4): the rules of one caption
 * and one color, which share one Legend row whether a feature takes them or
 * not. Its name and its color are its identity.
 * @typedef {object} ColorRuleLegendGroup
 * @property {ColorRuleGroupName} name
 * @property {SwatchColor} color
 * @property {readonly string[]} types The feature types of its rules, in rule order (`*`: every type).
 * @property {PythonLegendKey} rowKey The key of the Legend row that draws its rules' rows in the displayed Result
 *   after the Legend edits: the row its first rule row the Legend shows or merged (in the rows Generate draws,
 *   `tableLegendRows`, Python's order) is drawn in (`drawnLegendRows`); its first drawn rule row's own id when the
 *   Legend hides them all; for a group whose rules draw no row, the id of its first row in rule order
 *   (`ruleRowId`), in the drawn types and the clicked type it is derived over (D-97, D-99).
 */
/**
 * What names a color-rule Legend group across a wait: its name and its color, the pair `legendGroupKey` groups by
 * (`inRuleGroup` compares two). A pick from the feature popup's list carries it, never the group's row key, which the
 * commit reads from the group of this identity in its own context (D-99).
 * @typedef {Pick<ColorRuleLegendGroup, 'name' | 'color'>} ColorRuleGroupIdentity
 */
/**
 * A pick from the feature popup's list of color-rule groups: the picked group's identity and the clicked feature's
 * type, the type the list derived its groups with. The commit derives the groups with the same type, so it finds the
 * group the list offered (RV10b N1).
 * @typedef {object} LegendGroupPick
 * @property {ColorRuleGroupIdentity} group
 * @property {string} type
 */
/**
 * The group of `identity` among `groups`, by the one group-membership rule (`inRuleGroup`: one caption and one fill,
 * `legendGroupKey`), else null: a group gone since the pick (D-99).
 * @param {readonly ColorRuleLegendGroup[]} groups
 * @param {ColorRuleGroupIdentity} identity
 * @returns {ColorRuleLegendGroup | null}
 */
export const legendGroupOf = (groups, identity) => groups.find((group) => (
  inRuleGroup({ cap: identity.name, color: identity.color }, { cap: group.name, color: group.color })
)) ?? null;

// A group takes a feature of a type one of its rules is for; a rule for every
// type (`*`) is for each type. The popup lists the groups that take the clicked
// feature, and a pick joins every group it lists (PD-OI-061 revision 4).
/** @param {ColorRuleLegendGroup} group @param {string} type */
export const colorRuleGroupTakes = (group, type) => group.types.includes(type) || group.types.includes('*');

// The color-rule Legend groups of the drawing's rule table, each once, in rule
// order, for the drawn types plus each of `types` (the renamed or clicked
// features' types, also one no drawn feature has, such as a hidden feature's;
// an empty list gives the drawn types only), all of them: a reader that wants the groups that take a
// feature of a type keeps those (`colorRuleGroupTakes`). The feature popup's list, a pick's
// commit and the target of a typed Legend rename read this one derivation. A
// group's color is the swatch its rows are drawn in: a rule of the type color
// value is in its type's color, and one for every type is in a group of each
// drawn type (`typedRowFills`), which takes features of that type only. Its row
// key is read here once: which of its rule rows Generate draws, by the rule's
// identity, from the one reading of the rows Generate draws (`tableLegendRows`,
// Python's row order), and the row each of them is drawn in after the Legend
// edits from the naming pass's merge record (`drawnLegendRows`; D-28, D-97,
// D-99), never a join by name of its own; rule order only for a group whose
// rules draw no row. The popup's list and a pick's join read it.
/**
 * @param {Pick<LegendRowContext, 'rules'> & ResultLegendState & { drawnRows: DrawnLegendRows }} context The
 *   drawing's rule table and its displayed Result's drawn features, type colors, rows and the rows that draw them
 *   (`displayedLegendRowContext`).
 * @param {readonly string[]} types The types added to the drawn types (every type of the renamed or clicked features).
 * @returns {ColorRuleLegendGroup[]}
 */
export const colorRuleLegendGroups = (context, types) => {
  const fills = ruleFillsOf(context);
  const { rows: drawn } = tableLegendRows(context, context.rules);
  /** @param {SpecificColorRule} row A rule row of the group, in its fill. @returns {PythonLegendKey | null} */
  const drawnRowKey = (row) => {
    const own = drawn.filter((each) => each.rule && legendGroupKey(each.rule) === legendGroupKey(row)).map(({ key }) => key);
    return own.length === 0 ? null : own.map((key) => context.drawnRows.get(key)).find(Boolean) ?? own[0];
  };
  /** @type {Map<string, { name: ColorRuleGroupName, color: SwatchColor, types: string[], rowKey: PythonLegendKey }>} */
  const groups = new Map();
  const typed = { ...fills, types: [...new Set([...fills.types, ...types])] };
  for (const { type: rowType, row } of context.rules.flatMap((rule) => typedRowFills(rule, typed))) {
    if (!row.cap) continue;
    const key = legendGroupKey(row);
    const group = groups.get(key)
      || { name: /** @type {ColorRuleGroupName} */ (row.cap), color: fillOf(row.color), types: [], rowKey: drawnRowKey(row) ?? ruleRowId(row, rowType) };
    if (!group.types.includes(rowType)) group.types.push(rowType);
    groups.set(key, group);
  }
  return [...groups.values()];
};

/**
 * Of those groups, the ones that take a feature of `type` (`colorRuleGroupTakes`; PD-OI-061 revision 4): the groups
 * the feature popup lists for a feature of that type, and the groups among which a pick's commit finds the picked one
 * (D-99), derived with that one type added to the drawn types. A typed name and the palette-row test read all the
 * groups (`colorRuleLegendGroups`).
 * @param {Parameters<typeof colorRuleLegendGroups>[0]} context
 * @param {string} type
 */
export const colorRuleJoinableGroups = (context, type) => colorRuleLegendGroups(context, [type]).filter((group) => colorRuleGroupTakes(group, type));


// THE move of a rule row's records when a commit changes its rule's selector: a rule at the same place of both
// tables (a field or pattern edit keeps the table's length and order) whose row id changes, old id to new id, when
// the old id is gone from the candidate and the new one is not in the current table. Rows of a rule for every type
// of the type color value move per drawn type.
/**
 * @param {readonly Partial<SpecificColorRule>[]} current
 * @param {readonly Partial<SpecificColorRule>[]} candidate
 * @param {RuleFills} fills
 * @returns {Map<PythonLegendKey, PythonLegendKey>}
 */
export const movedRuleRows = (current, candidate, fills) => {
  /** @type {Map<PythonLegendKey, PythonLegendKey>} */
  const moves = new Map();
  if (current.length !== candidate.length) return moves;
  const idsOf = (/** @type {readonly Partial<SpecificColorRule>[]} */ rules) => new Set(rules.flatMap((rule) => ruleRowFills(rule, fills).map((row) => ruleRowId(row))));
  const before = idsOf(current);
  const after = idsOf(candidate);
  current.forEach((rule, index) => {
    const from = ruleRowFills(rule, fills).map((row) => ruleRowId(row));
    const to = ruleRowFills(candidate[index], fills).map((row) => ruleRowId(row));
    from.forEach((key, i) => {
      if (to[i] !== undefined && to[i] !== key && !after.has(key) && !before.has(to[i])) moves.set(key, to[i]);
    });
  });
  return moves;
};

// THE rule rows a commit removes: the ids the current table's rules draw that the candidate's do not and that no
// selector edit moves (`movedRuleRows`). Their records retire (`retireRuleRowRecords`), so a rule added again
// starts without them (V7); History keeps them for Undo. Delete settings, which takes back the rules that name a
// feature instance of a turned-off record (OV-1280), reads its rows here too, with no move.
/**
 * @param {readonly Partial<SpecificColorRule>[]} current
 * @param {readonly Partial<SpecificColorRule>[]} candidate
 * @param {RuleFills} fills
 * @param {ReadonlyMap<PythonLegendKey, PythonLegendKey>} moved
 * @returns {Set<PythonLegendKey>}
 */
export const retiredRuleRows = (current, candidate, fills, moved) => {
  const kept = new Set(candidate.flatMap((rule) => ruleRowFills(rule, fills).map((row) => ruleRowId(row))));
  return new Set(current.flatMap((rule) => ruleRowFills(rule, fills).map((row) => ruleRowId(row)))
    .filter((key) => !kept.has(key) && !moved.has(key)));
};

/**
 * A rule row: its Legend key and the color its rules draw it in.
 * @typedef {{ caption: PythonLegendKey, color: string }} RuleRowColor
 */

// OV-152: the keys of the Legend colors that copy the color of a rule row a
// selector edit moves, which retire under the row's old key: moved with the
// row, a copy would paint the new row in the old rule color. A copy is stored
// under the row's key in the row's color (the popup stores the caption's color
// when it recolors a whole group, OV-61); any other Legend color moves with the
// row. A row a commit removes retires all its records (`retireRuleRowRecords`).
/**
 * @param {Readonly<Record<string, string>>} overrides
 * @param {readonly RuleRowColor[]} movedRows The moved rows, by their old key and color.
 * @returns {PythonLegendKey[]}
 */
export const legendColorCopies = (overrides, movedRows) => {
  /** @type {PythonLegendKey[]} */
  const copies = [];
  for (const { caption, color } of movedRows) {
    if (Object.hasOwn(overrides, caption) && resolveColorToHex(overrides[caption]) === resolveColorToHex(color)) copies.push(caption);
  }
  return copies;
};

// The key of the Legend row Generate draws for a rule, for a feature of `type`: its id (`ruleRowId`), the rule
// resolved in the context's type colors and drawn types (`ruleInFills`). A rule for every type of the type color
// value takes its row's type. A rule that comes resolved for one row (a row of `ruleRowFills`) keeps that row's
// id: resolving it again would read it in its row's color and drop its type (OV-3816).
/**
 * @param {LegendRowContext} context
 * @returns {(rule: Partial<SpecificColorRule> | null | undefined, type?: unknown) => PythonLegendKey}
 */
export const ruleLegendCaptions = (context) => {
  const fills = ruleFillsOf(context);
  return (rule, type) => (typeof rule?.rowId === 'string' ? ruleRowId(rule) : ruleRowId(ruleInFills(rule ?? {}, fills, type), type));
};

// THE rows the captioned rules of `context.rules` can draw: each rule that
// names its selector's row (`rowNamingRules`) once in every fill it draws
// (`typedRowFills`: a rule for every type of the type color value once per
// drawn type), with the key Generate draws the row under
// (`ruleLegendCaptions`) and its name, the rule's caption. A rule keeps its
// row while no feature takes it yet (Python then draws none). A fill has no
// row where an earlier rule of the same qualifier and value takes every
// feature of its type first (Python colors a feature by its first matching
// rule): a rule of that type (a copy a Legend rename writes before a rule for
// every type, `reviseLegendRowRules`) or one for every type. A reader of a
// table's rule rows reads them here, never a rule's key without its type
// (OV-3803). `context.features` is read more than once.
/**
 * @param {LegendRowContext} context
 * @returns {{ key: PythonLegendKey, name: string }[]}
 */
export const captionedRuleRows = (context) => {
  const naming = rowNamingRules(context.rules || []);
  if (!naming.some((rule) => normalizeText(rule?.cap))) return [];
  const fills = ruleFillsOf(context);
  /** @type {Set<string>} The selectors of the rules before the one read. */
  const earlier = new Set();
  return naming.flatMap((rule) => {
    const rows = normalizeText(rule?.cap)
      ? typedRowFills(rule, fills).filter(({ type }) => ![type, '*'].some((feat) => earlier.has(ruleSelectorRowId({ ...rule, feat })))) : [];
    earlier.add(ruleSelectorRowId(rule));
    return rows;
  }).map(({ row }) => ({ key: ruleRowId(row), name: writtenCaption(row.cap) }));
};

// THE names the next Generate writes a Result's rule rows with (D-106, D-117): each rule row of the Result's table
// (`captionedRuleRows`) that Python drew in the Result, by its key, with its rule's caption, which Python wrote
// under the rules of the Result's last Generate as another name where the caption changed since. The live figure
// shows them (the compile's renames that keep the key) and every live landing of an edit's key reads the rows by
// them (feature-visibility.js `nextGenerateLegendRows`, the executor's `keptKeyNames`), as Generate lands the edit.
/**
 * @param {LegendRowContext} context
 * @param {readonly { key: PythonLegendKey, name: string }[]} [rows] `captionedRuleRows(context)`, where the reader
 *   holds them.
 * @returns {Map<PythonLegendKey, LegendRowName>}
 */
export const generatedRuleRowNames = (context, rows = captionedRuleRows(context)) => new Map(rows
  .filter(({ key }) => typeof context.pythonRows.get(key)?.name === 'string')
  .map(({ key, name }) => [key, /** @type {LegendRowName} */ (name)]));

// THE Legend states of the Results of a drawing that its rule rows are keyed
// in: the table (its rules and inventory) over each Result's own drawn state
// (`ResultLegendState`), built here from what the reader holds: each Result's
// rendered features, still drawn, paired by index with Python's rows of that
// Result. Python keys the rule rows of each Result of a batch over the types
// that Result draws (`gbdraw circular` of several records): a `*` rule of the
// type color value in one type's color only where that Result draws no other
// type. A reader of a drawing's Results reads them one by one here, never as
// one state of every Result's features. A Result's features are read when a
// key reads them: a table without a captioned rule reads none.
/**
 * @param {Pick<LegendRowContext, 'rules' | 'originalLegendOrder'>} table
 * @param {DrawingResults} results
 * @returns {LegendRowContext[]} One per Result, by index.
 */
export const resultLegendRowContexts = (table, { renderedFeaturesByResult, palette, pythonRowsByResult, drawn }) => {
  if (pythonRowsByResult && pythonRowsByResult.length !== renderedFeaturesByResult.length) {
    throw new Error(`Python's rows of ${pythonRowsByResult.length} Results do not pair with the features of ${renderedFeaturesByResult.length}.`);
  }
  return renderedFeaturesByResult.map((rendered, index) => {
    /** @type {ResultLegendState} */
    const result = {
      features: { * [Symbol.iterator]() {
        if (!rendered) return;
        for (const feature of rendered.values()) if (!drawn || drawn(feature)) yield feature;
      } },
      palette,
      pythonRows: pythonRowsByResult ? pythonRowsByResult[index] : NO_PYTHON_ROWS
    };
    return { ...table, ...result };
  });
};

// Every rule row the Results of a drawing draw: each Result's
// (`captionedRuleRows`), so a reader names the same rule rows whichever
// Result of a batch is shown; `resultsRuleRowKeys` reads their keys.
/** @param {readonly LegendRowContext[]} contexts @returns {{ key: PythonLegendKey, name: string }[]} */
export const resultsRuleRows = (contexts) => contexts.flatMap((context) => captionedRuleRows(context));

/** @param {readonly LegendRowContext[]} contexts @returns {Set<PythonLegendKey>} */
export const resultsRuleRowKeys = (contexts) => new Set(resultsRuleRows(contexts).map((row) => row.key));

/**
 * A rule's Legend row as a rule commit draws it: its key (`caption`), its name
 * (the rule's caption) where that is not the key, and its color.
 * @typedef {{ caption: PythonLegendKey, name?: string, color: string }} RuleLegendIntent
 */

// The rules each Legend row of the Legend state `context` draws, by the row's
// key, in table order: editing a row edits its rules. A rule's row is its
// selector's row id (`ruleRowId`), never a caption, so a rule's color or name
// never moves it. One reading keys every row: `context.features` is read at
// most once, and only for a rule that draws a row per drawn type (`ruleFillsOf`),
// so a reader of many rows (the Legend tab's names, OV-4201) reads the state
// once.
/**
 * @param {Pick<LegendRowContext, 'rules'> & DrawnLegendState} context The rules and the drawn state they are
 *   keyed in; no row of a Result.
 * @returns {ReadonlyMap<PythonLegendKey, readonly Partial<SpecificColorRule>[]>}
 */
export const legendRowRulesByKey = (context) => {
  const fills = ruleFillsOf(context);
  /** @type {Map<PythonLegendKey, Partial<SpecificColorRule>[]>} */
  const byKey = new Map();
  for (const rule of context.rules || []) {
    for (const key of new Set(ruleRowFills(rule, fills).map((each) => ruleRowId(each)))) {
      const rules = byKey.get(key);
      if (rules) rules.push(rule);
      else byKey.set(key, [rule]);
    }
  }
  return byKey;
};
// The rules the Legend row of `key` draws, read from `legendRowRulesByKey` of its Legend state.
/**
 * @param {ReadonlyMap<PythonLegendKey, readonly Partial<SpecificColorRule>[]>} rulesByKey
 * @param {PythonLegendKey | undefined} key
 * @returns {readonly Partial<SpecificColorRule>[]}
 */
export const rulesOfLegendRow = (rulesByKey, key) => {
  const target = normalizeText(key);
  return (target && rulesByKey.get(/** @type {PythonLegendKey} */ (target))) || [];
};
// The rules the Legend row of `key` draws in the Legend state `context`.
/**
 * @param {PythonLegendKey | undefined} key
 * @param {LegendRowContext} context
 * @returns {Partial<SpecificColorRule>[]}
 */
export const legendRowRules = (key, context) => (normalizeText(key) ? [...rulesOfLegendRow(legendRowRulesByKey(context), key)] : []);

// The table after the rules `rows` of the Legend rows of `keys` take `patch` (a Legend color or name), each in its
// row (Q5 (i), Owner 2026-11-19). A named rule for every type of the type color value draws one row per type
// (`typedRowFills`): it stays as written, and a copy of it for each type whose features it colors in a row of `keys`
// (`feat` that type, then `patch`) goes just before it. Python and the Web take the first matching rule, so the copy
// draws that type's row and the other types' rows and features keep the rule. Such a rule that colors no feature of
// those rows (a copy before it took them) stays as written. Any other rule of `rows` takes `patch`. The types come
// from the Legend state the build reads (`legendRows`): the features the rule takes (`drawnRuleMatches`), or while
// a match is not known the types the rows' keys name, and their rows' keys, never a caption or a fill.
/**
 * @param {readonly SpecificColorRule[]} current
 * @param {readonly Partial<SpecificColorRule>[]} rows
 * @param {readonly PythonLegendKey[]} keys
 * @param {() => LegendRowContext} legendRows The Legend state, read only when `rows` hold such a rule.
 * @param {Partial<SpecificColorRule>} patch
 * @param {(row: SpecificColorRule, patch: Partial<SpecificColorRule>) => SpecificColorRule} revise
 * @returns {SpecificColorRule[]}
 */
export const reviseLegendRowRules = (current, rows, keys, legendRows, patch, revise) => {
  /** @type {((rule: SpecificColorRule) => string[]) | null} */
  let editedTypes = null;
  /** @param {SpecificColorRule} rule A rule of `current`, as the Legend state holds it. */
  const typesOf = (rule) => {
    if (!editedTypes) {
      const context = legendRows();
      const fills = ruleFillsOf(context);
      const { known, takenBy } = drawnRuleMatches(context);
      const edited = new Set(keys.map(normalizeText));
      editedTypes = (each) => {
        const colored = new Set((takenBy.get(each) ?? []).map((feature) => normalizeText(feature.type)));
        // While a match is not known (a Load, before any is evaluated), the type a row's id names is the edit's.
        return typedRowFills(each, fills).filter(({ type, row }) => (!known || colored.has(type)) && edited.has(ruleRowId(row))).map(({ type }) => type);
      };
    }
    return editedTypes(rule);
  };
  return current.flatMap((rule) => {
    if (!rows.includes(rule)) return [rule];
    const normalized = normalizeSpecificRule(rule);
    if (!keys.length || normalized.feat !== '*' || !isTypeColorValue(normalized.color) || !normalized.cap) return [revise(rule, patch)];
    return [...typesOf(rule).map((type) => ({ ...normalized, feat: type, ...patch })), rule];
  });
};

/** @typedef {Record<string, any> & { caption: string, color: string }} DiffEntry A Legend entry with its caption and color normalized; its other fields are kept. */
/**
 * @param {readonly { caption?: unknown, color?: unknown }[] | null | undefined} currentEntries
 * @param {readonly { caption?: unknown, color?: unknown }[] | null | undefined} desiredIntents
 */
export const diffLegendIntents = (currentEntries, desiredIntents) => {
  const desired = new Map(
    (Array.isArray(desiredIntents) ? desiredIntents : [])
      .map((entry) => /** @type {[string, string]} */ ([normalizeText(entry?.caption), normalizeColor(entry?.color)]))
      .filter(([caption]) => caption)
  );
  /** @type {Map<string, DiffEntry>} */
  const current = new Map();
  (Array.isArray(currentEntries) ? currentEntries : []).forEach((entry) => {
    const caption = normalizeText(entry?.caption);
    if (!caption || current.has(caption)) return;
    current.set(caption, { ...entry, caption, color: normalizeColor(entry?.color) });
  });

  /** @type {Record<'add' | 'update' | 'remove' | 'unchanged', DiffEntry[]>} */
  const diff = { add: [], update: [], remove: [], unchanged: [] };
  current.forEach((entry, caption) => {
    if (!desired.has(caption)) {
      diff.remove.push(entry);
    } else if (desired.get(caption) === entry.color) {
      diff.unchanged.push(entry);
    } else {
      diff.update.push({ ...entry, color: /** @type {string} */ (desired.get(caption)) }); // `desired.has(caption)` held above
    }
    desired.delete(caption);
  });
  desired.forEach((color, caption) => diff.add.push({ caption, color }));
  return diff;
};

/**
 * @param {string | null | undefined} text
 * @param {readonly SpecificRuleInput[]} [currentRules]
 */
export const prepareSpecificColorImport = (text, currentRules = []) => {
  const { rules, lines } = parseSpecificRules(text);
  // The file's rows replace the rows of the card's earlier file (OV-1280).
  const retainedRules = withoutImportedRows((Array.isArray(currentRules) ? currentRules : [])
    .map((rule) => normalizeSpecificRule(rule)), 't_color');
  const imported = markedRows(savedSpecificRules(rules), 't_color').map((rule) => normalizeSpecificRule(rule));
  // The first file line of each pattern the file brings, by rule key: the line
  // Python names when it refuses that pattern (`RuleFileLines`, OV-4624).
  /** @type {Map<string, number>} */
  const fileLines = new Map();
  imported.forEach((rule, index) => { if (!fileLines.has(ruleKey(rule))) fileLines.set(ruleKey(rule), lines[index]); });
  return {
    nextRules: [...retainedRules, ...imported],
    importedCount: rules.length,
    fileLines
  };
};

