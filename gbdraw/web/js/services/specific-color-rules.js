// @ts-check
import { paletteFeatureColor, resolveColorToHex } from '../utils/color-utils.js';
import { markedRows, parseSpecificRules, withoutImportedRows } from './file-imports.js';
import { legendColorIdentity as fillIdentity } from './legend-row-names.js';
import { ruleMatcher } from './rule-matchers.js';
import { isPlainObject } from '../utils/contract-shape.js';
/** @import { PythonLegendKey, PythonLegendRow, SwatchColor } from './legend-svg.js' */

/**
 * A rule as the normalization reads it: a table row, a stored rule, or a rule built from a Legend row.
 * @typedef {Readonly<{ feat?: unknown, qual?: unknown, val?: unknown, color?: unknown, cap?: unknown, fromFile?: unknown }> | null | undefined} SpecificRuleInput
 */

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
  cap: normalizeText(rule?.cap),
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

// The key of the Legend row a rule draws (PD-OI-042 scenario revision 2):
// Python keeps a rule's caption and draws it, numbered by the naming rule
// (legend-row-names.js). The row's key is the caption, or "<caption> [<fill>]",
// made unique like a legend key, when the caption is written with several
// colors in the rule table or names a renderer row of another swatch (a
// feature type, "other ...", or a numeric track; another fill, or another
// line than a rule row's, D-13): gbdraw/legend/table.py::
// rule_legend_keys, with tests/fixtures/legend_rule_keys.json holding both
// answers. The renderer rows are the rows Python drew for the displayed
// Result that no rule draws. The live legend, the stroke reach, the feature
// popup and the Legend editor use this one allocation to address the row
// Generate draws for a rule; the key is an identity and is never shown.
/** @param {unknown} value @returns {SwatchColor} */
const fillOf = (value) => /** @type {SwatchColor} */ (fillIdentity(value));
// The key of the row Python draws under a caption: the caption itself (a
// feature type's row by the type, a rule's row by the rule's caption), where
// N-06 allocates no "<caption> [<hex>]" key.
/** @param {string} caption @returns {PythonLegendKey} */
const captionRowKey = (caption) => /** @type {PythonLegendKey} */ (caption);
/** @param {Pick<SpecificColorRule, 'cap' | 'color'>} rule */
const allocatedRowBase = (rule) => `${rule.cap} [${fillIdentity(rule.color)}]`;
// The caption of a rule as a saved Session or a color table file is read
// (PD-OI-042 scenario revision 2, accepted residual risk). Builds from
// first-parent `main` fe6861f0 until the naming rule saved the key above as
// the caption of a rule whose caption was written with several colors. A
// caption that ends in the color ID of its own rule is read without it, once;
// one that would be left blank is read as written. Python's reading is
// gbdraw/legend/table.py::saved_rule_caption; both answer
// tests/fixtures/saved_rule_captions.json.
/** @param {string} caption @param {unknown} color */
export const savedRuleCaption = (caption, color) => {
  const colorId = allocatedRowBase({ cap: '', color: String(color ?? '') });
  const name = caption.endsWith(colorId) ? caption.slice(0, -colorId.length) : caption;
  return name.trim() ? name : caption;
};
/**
 * Saved rules with each caption read by `savedRuleCaption`; an entry that is
 * no object stays (the rules' reader drops it, listed).
 * @template {{ readonly cap?: unknown, readonly color?: unknown }} Rule
 * @param {readonly Rule[]} rules
 * @returns {Rule[]}
 */
export const savedSpecificRules = (rules) => rules.map((rule) => {
  if (!rule || typeof rule !== 'object') return rule;
  const caption = String(rule.cap ?? '');
  const read = savedRuleCaption(caption, rule.color);
  return read === caption ? rule : { ...rule, cap: read };
});
/**
 * The color of a per-feature color edit: an edit object's `color`, or an
 * older bare color.
 * @param {unknown} edit
 * @returns {unknown}
 */
export const featureColorEditColor = (edit) => (
  edit && typeof edit === 'object' && Object.hasOwn(edit, 'color') ? /** @type {{ color?: unknown }} */ (edit).color : edit
);
// Per-feature color edits as a saved Session is read: an older build wrote a
// rule's rewritten caption into the edits of the features the rule colored,
// so an edit's caption is read as its rule's is, by the edit's own color.
/**
 * @param {unknown} edits Unvalidated: a map of no object is no edit, as its
 *   reader (`readFeatureColorEdits`) lists it (OV-866).
 * @returns {Record<string, unknown>}
 */
export const savedFeatureColorEdits = (edits) => Object.fromEntries(Object.entries(isPlainObject(edits) ? edits : {}).map(
  /** @param {[string, unknown]} entry @returns {[string, unknown]} */ ([key, edit]) => {
  if (!edit || typeof edit !== 'object' || typeof (/** @type {{ caption?: unknown }} */ (edit)).caption !== 'string') return [key, edit];
  const { caption, color } = /** @type {{ caption: string, color?: unknown }} */ (edit);
  const read = savedRuleCaption(caption, color);
  return [key, read === caption ? edit : { ...edit, caption: read }];
}));
/**
 * @param {string} caption
 * @param {Pick<SpecificColorRule, 'cap' | 'color'>} rule
 */
const isAllocatedRow = (caption, rule) => {
  const base = allocatedRowBase(rule);
  return caption === base || (caption.startsWith(`${base} (`) && /^\d+\)$/.test(caption.slice(base.length + 2)));
};
// Whether a row has the swatch a rule row of `color` is drawn with: that fill,
// and a rule row's line (Python's `legend_swatch` of both, D-13).
/** @param {RendererLegendRow} row @param {unknown} color */
const hasRuleSwatch = (row, color) => row.color === fillIdentity(color) && row.ruleLine !== false;
/**
 * @param {RendererLegendRow} row
 * @param {Pick<SpecificColorRule, 'cap' | 'color'>} rule
 */
const drawsRow = (row, rule) => hasRuleSwatch(row, rule.color)
  && (row.caption === rule.cap || isAllocatedRow(row.caption, rule));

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
 *   Result (`pythonLegendRows`; none before the first Generate). A rule is compared with each row's key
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
 * @property {readonly LegendRowUse[]} uses The drawn features as `rows` read them, in `features` order.
 */

/**
 * A drawn feature as the feature rows read it: its type, and the rule it takes (null: no rule; it is drawn
 * in its type's color).
 * @typedef {{ type: string, winner: SpecificRuleInput | null }} LegendRowUse
 */

/**
 * The row a feature is in: a type's own row or its "other" row, by its key; a captioned rule's row, as the
 * caption and color of its rules (its key: `ruleLegendCaptions`, tests/fixtures/legend_rule_keys.json); null
 * for none.
 * @typedef {PythonLegendKey | Pick<SpecificColorRule, 'cap' | 'color'> | null} FeatureLegendRow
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
 * @property {(rule: SpecificRuleInput) => boolean} drawsRow Whether the rules of a captioned rule's caption
 *   and color draw a row.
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

// The drawn state of a context that reads no drawn feature: no feature, so no type color.
/** @type {Pick<LegendRowContext, 'features' | 'palette'>} */
export const NO_DRAWN_FEATURES = Object.freeze({ features: [], palette: Object.freeze({}) });

// The key of a feature type's "other" row: Python's `_other_feature_legend_key`.
/** @param {string} type @returns {PythonLegendKey} */
export const otherFeatureRowKey = (type) => captionRowKey(type === 'CDS' ? 'other proteins' : `other ${type}s`);

// The type among `types` whose own row or "other" row `key` is.
/** @param {string} key @param {Iterable<string>} types @returns {string | undefined} */
const typeOfRow = (key, types) => [...types].find((type) => key === type || key === otherFeatureRowKey(type));
// The type whose row `key` is, among `types`; else the key itself, a key that
// names a type's row.
/** @param {PythonLegendKey} key @param {Iterable<string>} types @returns {string} */
export const legendRowType = (key, types) => typeOfRow(key, types) ?? key;

// THE feature rows of a Legend and the row each drawn feature is in, the twin
// of Python's `FeatureLegendRows` (gbdraw/legend/table.py), whose rows Generate
// draws: both answer tests/fixtures/legend_generated_rows.json (`feature_rows`).
// A rule for every type (`*`) is read as the same rule written for each type
// (OV-3460). The captioned rules the drawn features take, by the features'
// type, caption and color, are used (Python's `legend_rule_use`; OV-3465): a
// type whose features take a captioned rule draws its "other" row for its
// features of no rule, and no row for its features of an uncaptioned rule;
// any other type draws its own row (Legend contract 05A4-04 L-C2, L-C3). A
// rule named like its type's "other" row in the type's palette color (the rule
// Reset fill color writes) draws its features in the type's own row while no
// other captioned rule is used for the type (Python's `is_other_row_rule`;
// OV-3350, Owner 2026-11-11).
/**
 * @param {readonly SpecificRuleInput[]} rules The rule table, in table order.
 * @param {Iterable<LegendRowUse>} drawn The drawn features.
 * @param {FeatureTypeColors} palette The type colors.
 * @returns {FeatureLegendRows}
 */
export const featureLegendRows = (rules, drawn, palette) => {
  const table = rules.map((rule) => normalizeSpecificRule(rule));
  /** @param {Pick<SpecificColorRule, 'cap' | 'color'>} rule */
  const use = (rule) => JSON.stringify([rule.cap, rule.color]);
  /** @param {string} type @param {Pick<SpecificColorRule, 'cap' | 'color'>} rule */
  const typeUse = (type, rule) => JSON.stringify([type, rule.cap, rule.color]);
  /** @type {Set<string>} The captioned rules the drawn features take, by `typeUse`. */
  const used = new Set();
  /** @type {Set<string>} */
  const defaultTypes = new Set();
  /** @type {Set<string>} */
  const present = new Set();
  /** @param {string} type @param {Pick<SpecificColorRule, 'cap' | 'color'>} rule */
  const isOtherRowRule = (type, rule) => rule.cap === otherFeatureRowKey(type)
    && fillIdentity(rule.color) === fillIdentity(paletteFeatureColor(palette, type));
  /** @type {Map<string, string>} The rules drawn as their type's "other" row, by `typeUse`, and their type. */
  const otherRows = new Map();
  for (const { type, winner } of drawn) {
    present.add(type);
    const rule = winner && normalizeSpecificRule(winner);
    if (!rule) defaultTypes.add(type);
    else if (rule.cap) (isOtherRowRule(type, rule) ? otherRows.set(typeUse(type, rule), type) : used.add(typeUse(type, rule)));
  }
  const ruled = new Set([...used].map((key) => JSON.parse(key)[0]));
  otherRows.forEach((type, key) => (ruled.has(type) ? used.add(key) : defaultTypes.add(type)));
  /** @param {string} type */
  const typeRules = (type) => table.filter((rule) => (rule.feat === type || rule.feat === '*') && rule.cap);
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
      const rule = winner && normalizeSpecificRule(winner);
      if (rule?.cap && !(isOtherRowRule(type, rule) && !rulesDraw(type))) return { cap: rule.cap, color: rule.color };
      if (!rulesDraw(type)) return captionRowKey(type);
      return rule ? null : otherFeatureRowKey(type);
    },
    drawsRow: (rule) => {
      const group = normalizeSpecificRule(rule);
      return Boolean(group.cap)
        && [...present].some((type) => used.has(typeUse(type, group)) && typeRules(type).some((each) => use(each) === use(group)));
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
    if (!rule || !normalizeText(rule.cap)) continue;
    const colored = takenBy.get(rule);
    if (colored) colored.push(feature);
    else takenBy.set(rule, [feature]);
  }
  return { known, takenBy, rows: featureLegendRows(rules, drawn, palette), winnerOf, uses: drawn };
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
// that row (`editRowOf`), any other in the row of the rule it takes
// (`featureLegendRows().rowOf`), a rule's row by the key the allocation gives
// it against `context.pythonRows` (`ruleLegendCaptions`). It reads no paint:
// two rows of one color keep their own features (a Legend row stroke reaches
// only its row's, Owner 2026-11-14). One pass of the matches.
/**
 * @param {LegendRowContext} context
 * @param {{ editRowOf?: (feature: LegendRowFeature) => FeatureLegendRow | undefined }} [options]
 *   `editRowOf`: the row a feature's color edit puts it in, undefined for none.
 * @returns {DrawnFeatureRowKeys}
 */
export const drawnFeatureRowKeys = (context, { editRowOf = () => undefined } = {}) => {
  const matches = drawnRuleMatches(context);
  const ruleRowKey = ruleLegendCaptions(context, matches);
  const targeted = new Set((context.rules || []).map((rule) => normalizeSpecificRule(rule).feat));
  /** @param {FeatureLegendRow} row */
  const keyOfRow = (row) => (row === null || typeof row === 'string' ? row : ruleRowKey(row));
  return {
    known: matches.known,
    keyOf: (feature) => {
      const edited = editRowOf(feature);
      if (edited !== undefined) return keyOfRow(edited);
      const type = normalizeText(feature.type);
      const winner = matches.winnerOf(feature);
      if (winner === undefined || (!matches.known && (targeted.has('*') || targeted.has(type)))) return undefined;
      return keyOfRow(matches.rows.rowOf(type, winner));
    }
  };
};

// The Python rows N-06 does not compare a rule with, read from the displayed
// features and their known rule matches (`drawnRuleMatches`; a match not
// known yet colors no feature), only when a captioned rule may need them:
// - OV-306: Python draws no row under a feature type's name once a captioned
//   rule of that type, or of every type, colors a feature (`rulesDraw`).
// - OV-307: a row Python drew for a rule is no row of the renderer, also when
//   a live edit of the rule's color leaves the row in the color Python drew it
//   in until Generate: a feature Python drew in the row's color takes a rule
//   of the row's caption, and the caption names no row Python generates (a
//   track's row, or a displayed type's own or "other" row).
// `ruleMatches` is `drawnRuleMatches` of the same `context.rules` and
// `context.features`, when the caller read it already, so one compile reads
// the features once; it is an argument, not a context field, so a context
// copied with other rules never carries it.
/**
 * @param {LegendRowContext} context
 * @param {DrawnRuleMatches} [ruleMatches]
 * @returns {Set<PythonLegendKey>}
 */
const rowsLeftOut = (context, ruleMatches) => {
  const { rules = [], pythonRows, features = [] } = context;
  const captioned = rules.map((rule) => normalizeSpecificRule(rule)).filter((rule) => rule.cap);
  const typed = new Set(captioned.map((rule) => rule.feat).filter((feat) => feat === '*' || pythonRows.has(captionRowKey(feat))));
  /** @type {Map<string, string>} A caption naming a Python row of another color, and that row's fill. */
  const recolored = new Map();
  captioned.forEach((rule) => {
    const color = fillIdentity(pythonRows.get(captionRowKey(rule.cap))?.color);
    if (color && color !== fillIdentity(rule.color)) recolored.set(rule.cap, color);
  });
  if (typed.size === 0 && recolored.size === 0) return new Set();
  const { takenBy, rows } = ruleMatches ?? drawnRuleMatches({ rules, features, palette: context.palette });
  /** @type {Set<string>} */
  const drawnForRules = new Set();
  for (const [rule, colored] of takenBy) {
    const caption = normalizeText(rule.cap);
    for (const feature of colored) {
      if (recolored.get(caption) === fillIdentity(feature.fill_color)) drawnForRules.add(caption);
    }
  }
  /** @param {string} caption */
  const generated = (caption) => isTrackLegendKey(caption) || typeOfRow(caption, rows.present) !== undefined;
  const types = [...typed].flatMap((feat) => (feat === '*' ? rows.present : [feat]));
  return new Set([
    ...types.filter((type) => pythonRows.has(captionRowKey(type)) && rows.rulesDraw(type)),
    ...[...drawnForRules].filter((caption) => !generated(caption))
  ].map(captionRowKey));
};

// Python's rows of the displayed Result, by key and drawn fill: those N-06
// compares a rule with, and those the rules take (`rowsLeftOut`).
/**
 * @param {LegendRowContext} context
 * @param {DrawnRuleMatches} [ruleMatches] As for `rowsLeftOut`.
 */
const pythonRowsOf = (context, ruleMatches) => {
  const leftOut = rowsLeftOut(context, ruleMatches);
  /** @type {RendererLegendRow[]} */
  const compared = [];
  /** @type {Set<PythonLegendKey>} */
  const taken = new Set();
  for (const row of context.pythonRows.values()) {
    if (!row.color) continue;
    if (leftOut.has(row.key)) taken.add(row.key);
    else compared.push({ caption: row.key, color: fillOf(row.color), ruleLine: row.ruleLine });
  }
  return { compared, taken };
};

/**
 * @param {RendererLegendRow[]} rows
 * @param {LegendRowContext} context
 * @returns {RendererLegendRow[]}
 */
const rendererRowsOf = (rows, { originalLegendOrder = [], rules = [] }) => {
  const generated = new Set(originalLegendOrder.map(normalizeText).filter(Boolean));
  const normalizedRules = rules.map((rule) => normalizeSpecificRule(rule)).filter((rule) => rule.cap);
  return rows.filter((row) => row.caption && generated.has(row.caption)
    && !normalizedRules.some((rule) => drawsRow(row, rule)));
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
 * @property {RendererLegendRow[]} rendererRows The renderer rows the table's rule keys are allocated against
 *   (Python's `rule_legend_keys` reads the rows of the same table): its types' own and "other" rows, and the others.
 * @property {TableLegendJoinRow[]} rows In Legend order.
 * @property {(PythonLegendKey | null)[]} featureKeys The key of the row each drawn feature is in, in
 *   `context.features` order: the key of the row it joins; null for none.
 * @property {readonly string[]} types The drawn feature types (`FeatureLegendRows.present`).
 * @property {boolean} known Whether every drawn feature's match is known.
 */

// The swatch of a row: its fill, and whether it has a rule row's line (`hasRuleSwatch`).
/** @param {SwatchColor} color @param {boolean | undefined} ruleLine */
const swatchOf = (color, ruleLine) => `${color}|${ruleLine !== false}`;

// The renderer rows of a rule table's feature types: each drawn type's own or "other" row, in the color the
// palette gives the type (else the fill Python drew the row in), with the line Python drew it with.
/** @param {LegendRowContext} context @param {FeatureLegendRows} rows @returns {RendererLegendRow[]} */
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
 * @param {LegendRowContext} context
 * @param {readonly Partial<SpecificColorRule>[]} rules
 * @param {readonly RendererLegendRow[]} otherRows
 * @returns {TableLegendRows}
 */
const tableLegendRows = (context, rules, otherRows) => {
  const matches = drawnRuleMatches({ rules, features: context.features, palette: context.palette }, { unknownMatch: 'bestKnown' });
  const typeRows = typeRendererRows(context, matches.rows);
  const typeKeys = new Set(matches.rows.present.flatMap((type) => [captionRowKey(type), otherFeatureRowKey(type)]));
  const rendererRows = [...typeRows, ...otherRows.filter((row) => !typeKeys.has(row.caption))];
  const keyOf = createRuleLegendCaptions([...rules], rendererRows);
  const typeRowOf = new Map(typeRows.map((row) => [row.caption, row]));
  /** @type {TableLegendJoinRow[]} */
  const joined = [];
  /** @type {Map<PythonLegendKey, PythonLegendKey>} Each row's key, and the key of the row it joins. */
  const joinedKey = new Map();
  for (const entry of matches.rows.rows()) {
    const row = typeof entry === 'string' ? typeRowOf.get(entry) : undefined;
    const source = typeof entry === 'string'
      ? { key: entry, name: entry, swatch: row ? swatchOf(row.color, row.ruleLine) : '', rule: null }
      : { key: keyOf(entry), name: entry.cap, swatch: swatchOf(fillOf(entry.color), true), rule: entry };
    const into = source.swatch ? joined.find((each) => each.name === source.name && each.swatch === source.swatch) : undefined;
    if (!into) joined.push({ ...source, rendererKeys: source.rule ? [] : [source.key] });
    else if (!source.rule) into.rendererKeys.push(source.key);
    joinedKey.set(source.key, into ? into.key : source.key);
  }
  const featureKeys = matches.uses.map(({ type, winner }) => {
    const row = matches.rows.rowOf(type, winner);
    const key = row === null || typeof row === 'string' ? row : keyOf(row);
    return key === null ? null : joinedKey.get(key) ?? key;
  });
  return { rendererRows, rows: joined, featureKeys, types: matches.rows.present, known: matches.known };
};

/**
 * The Legend rows a rule commit reads (`ruleCommitLegendRows`).
 * @typedef {object} RuleCommitLegendRows
 * @property {RendererLegendRow[]} rendererRows The renderer rows the candidate table's rule keys are allocated against.
 * @property {Set<PythonLegendKey>} takenKeys The keys of the rows Python drew that the candidate rules take, whose
 *   listed rows the commit replaces.
 * @property {RuleLegendIntent[]} intents The candidate table's rule rows: the rows whose first row joined is a
 *   rule's, never a type's row a rule joins.
 * @property {Set<PythonLegendKey>} typeRowKeys The candidate table's type rows: the rows whose first row joined is a
 *   type's. A rule that joins one of them does not own it (OV-4214).
 * @property {Map<PythonLegendKey, PythonLegendKey>} rekeyed The rows both tables draw under another key, old key to
 *   new key: a rule group re-allocated (`rekeyedRuleRows`), or a type's row a rule row now draws first.
 * @property {Set<PythonLegendKey>} typeRowsTakenOver The keys of the type rows the current table draws that a
 *   re-keyed rule row takes in the candidate table (a rule that takes every feature of the type gives another rule's
 *   row the type row's key): the only rows a re-keyed row replaces. A rule row both tables draw is none of them.
 * @property {Map<PythonLegendKey, Set<PythonLegendKey>>} rowSources The keys of the current table's rows whose drawn
 *   features each row of the candidate table draws, by that row's key: the rows a candidate row joins.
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
  const { compared, taken } = pythonRowsOf(context);
  const otherRows = rendererRowsOf(compared, context);
  const before = tableLegendRows(context, current, otherRows);
  const after = tableLegendRows(context, candidate, otherRows);
  const ruleRows = after.rows.filter((row) => row.rule !== null);
  const rendererFirst = new Set(after.rows.filter((row) => row.rule === null).map((row) => row.key));
  const rekeyed = new Map([...rekeyedRuleRows(current, candidate, before.rendererRows, after.rendererRows)].filter(([, to]) => !rendererFirst.has(to)));
  for (const row of ruleRows) {
    for (const key of row.rendererKeys) {
      const from = before.rows.find((each) => each.rendererKeys.includes(key))?.key;
      if (from !== undefined && from !== row.key) rekeyed.set(from, row.key);
    }
  }
  const currentTypeKeys = new Set(before.rows.filter((row) => row.rule === null).map((row) => row.key));
  /** @type {Map<PythonLegendKey, Set<PythonLegendKey>>} */
  const rowSources = new Map();
  after.featureKeys.forEach((to, index) => {
    const from = before.featureKeys[index];
    if (to !== null && from !== null) rowSources.set(to, (rowSources.get(to) ?? new Set()).add(from));
  });
  const drawnKeys = new Set(after.rows.map((row) => row.key));
  const rowTypes = new Set(after.rows.filter((row) => row.rule === null)
    .flatMap((row) => row.rendererKeys).map((key) => legendRowType(key, after.types)));
  const dropped = before.known && after.known ? before.rows.filter((row) => row.rule === null && !drawnKeys.has(row.key)
    && !rowTypes.has(legendRowType(row.key, before.types))).map((row) => row.key) : [];
  return {
    rendererRows: after.rendererRows,
    typeRowKeys: rendererFirst,
    takenKeys: new Set([...taken, ...dropped]),
    intents: ruleRows.map(({ key, rule }) => {
      const { cap, color } = /** @type {SpecificColorRule} */ (rule);
      return { caption: key, color, ...(cap === key ? {} : { name: cap }) };
    }),
    rekeyed,
    typeRowsTakenOver: new Set([...rekeyed.values()].filter((key) => currentTypeKeys.has(key))),
    rowSources
  };
};

// Python's `_unique_legend_key` (gbdraw/legend/table.py).
/** @param {ReadonlySet<string>} reserved @param {string} preferred @returns {string} */
const uniqueLegendKey = (reserved, preferred) => {
  if (!reserved.has(preferred)) return preferred;
  let suffix = 2;
  while (reserved.has(`${preferred} (${suffix})`)) suffix += 1;
  return `${preferred} (${suffix})`;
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
 */

/**
 * A next rule table that Python answered with the Legend order Generate draws from it on the
 * displayed Result (`SynthesizedColorRules.legend`): a number is a rule row, by the index in `rules`
 * of a rule that draws it; a text is the key of the renderer's own row of a feature type. Null when
 * the build did not ask for it.
 * @typedef {{ rules: Partial<SpecificColorRule>[], legend: readonly (number | string)[] | null }} AnsweredRuleTable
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
 * @returns {Partial<SpecificColorRule>[] | AnsweredRuleTable | null
 *   | Promise<Partial<SpecificColorRule>[] | AnsweredRuleTable | null>}
 */

// The rules of one caption and one fill draw one Legend row: that pair is the
// identity of their Legend group, for the row allocation and for the groups below.
/** @param {Pick<SpecificColorRule, 'cap' | 'color'>} rule */
const legendGroupKey = (rule) => JSON.stringify([rule.cap, fillIdentity(rule.color)]);

// Whether `rule` is in the Legend group `group` names: the same caption and the
// same fill identity, a color name or spelling that is one fill being one fill.
/**
 * @param {Pick<SpecificColorRule, 'cap' | 'color'>} group
 * @param {SpecificRuleInput} rule
 */
export const inRuleGroup = (group, rule) => (
  legendGroupKey(normalizeSpecificRule(group)) === legendGroupKey(normalizeSpecificRule(rule))
);

// The fills each non-blank caption of a rule table is written with.
/** @param {readonly Pick<SpecificColorRule, 'cap' | 'color'>[]} rules @returns {Map<string, Set<string>>} */
const captionFills = (rules) => {
  /** @type {Map<string, Set<string>>} */
  const fills = new Map();
  rules.forEach((rule) => {
    if (rule.cap) fills.set(rule.cap, (fills.get(rule.cap) || new Set()).add(fillIdentity(rule.color)));
  });
  return fills;
};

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
 */

// A group takes a feature of a type one of its rules is for; a rule for every
// type (`*`) is for each type. The popup lists the groups that take the clicked
// feature, and a pick joins every group it lists (PD-OI-061 revision 4).
/** @param {ColorRuleLegendGroup} group @param {string} type */
export const colorRuleGroupTakes = (group, type) => group.types.includes(type) || group.types.includes('*');

// The color-rule Legend groups of a rule table, each once, in rule order; with
// `type`, those that take a feature of that type. The feature popup's list and
// the target of a Legend rename read this one derivation.
/**
 * @param {readonly SpecificRuleInput[]} rules
 * @param {string} [type]
 * @returns {ColorRuleLegendGroup[]}
 */
export const colorRuleLegendGroups = (rules, type) => {
  /** @type {Map<string, { name: ColorRuleGroupName, color: SwatchColor, types: string[] }>} */
  const groups = new Map();
  for (const rule of rules) {
    const normalized = normalizeSpecificRule(rule);
    if (!normalized.cap) continue;
    const key = legendGroupKey(normalized);
    const group = groups.get(key)
      || { name: /** @type {ColorRuleGroupName} */ (normalized.cap), color: fillOf(normalized.color), types: [] };
    if (!group.types.includes(normalized.feat)) group.types.push(normalized.feat);
    groups.set(key, group);
  }
  return [...groups.values()].filter((group) => type === undefined || colorRuleGroupTakes(group, type));
};

/**
 * Returns rule -> the key of the Legend row Generate draws for that rule.
 * @param {readonly Partial<SpecificColorRule>[] | null} [rules]
 * @param {RendererLegendRow[]} [rendererRows]
 * @returns {(rule: SpecificRuleInput) => PythonLegendKey}
 */
export const createRuleLegendCaptions = (rules = [], rendererRows = []) => {
  /** @type {Map<string, RendererLegendRow>} */
  const rows = new Map((rendererRows || []).map((row) => [row.caption, row]));
  const normalizedRules = (rules || []).map((rule) => normalizeSpecificRule(rule)).filter((rule) => rule.cap);
  const fillsOf = captionFills(normalizedRules);
  /** @type {Set<string>} */
  const reserved = new Set([...rows.keys(), ...fillsOf.keys()]);
  /** @type {Map<string, PythonLegendKey>} */
  const allocated = new Map();
  // Python allocates in sorted order; the order never changes a key, since
  // each caption and fill has its own "<caption> [<fill>]".
  [...fillsOf.keys()].sort().forEach((cap) => {
    const fills = /** @type {Set<string>} */ (fillsOf.get(cap));
    const row = rows.get(cap);
    [...fills].sort().forEach((color) => {
      if (fills.size < 2 && (!row || hasRuleSwatch(row, color))) return;
      const key = uniqueLegendKey(reserved, allocatedRowBase({ cap, color }));
      reserved.add(key);
      allocated.set(legendGroupKey({ cap, color }), captionRowKey(key));
    });
  });
  return (rule) => {
    const normalized = normalizeSpecificRule(rule);
    return allocated.get(legendGroupKey(normalized)) || captionRowKey(normalized.cap);
  };
};

// The rule rows a change of the rule table re-keys (OV-645): a group of one
// caption and one fill that both tables hold is one Legend row, and its key
// changes when its caption starts or stops being written in several colors,
// or when a renderer row of its caption appears or goes (OV-4043: a rule
// takes, or gives back, every feature of a type). Each table's keys are
// allocated against that table's own renderer rows, as Python's
// `rule_legend_keys` reads them. Old key to new key; the Legend owner keeps
// such a row in its place.
/**
 * @param {readonly Partial<SpecificColorRule>[]} before
 * @param {readonly Partial<SpecificColorRule>[]} after
 * @param {RendererLegendRow[]} [beforeRows] The renderer rows Generate draws beside the `before` table.
 * @param {RendererLegendRow[]} [afterRows] The renderer rows Generate draws beside the `after` table.
 * @returns {Map<PythonLegendKey, PythonLegendKey>}
 */
export const rekeyedRuleRows = (before, after, beforeRows = [], afterRows = beforeRows) => {
  const kept = new Set(after.map((rule) => legendGroupKey(normalizeSpecificRule(rule))));
  const groups = before.map((rule) => normalizeSpecificRule(rule)).filter((group) => kept.has(legendGroupKey(group)));
  return changedRowKeys(groups.map((group) => [group, group]),
    createRuleLegendCaptions([...before], beforeRows), createRuleLegendCaptions([...after], afterRows));
};

// The Legend rows a take-back of rules removes from a drawing (Delete
// settings: rows that name a feature instance of a turned-off record, which
// no Result draws), and the rows it re-keys, read from the keys the drawing's
// Legend stores (OV-1280). Python's fills and swatch lines of those rows are
// not read, and no key is allocated again from the colors its rows list: a Legend
// recolor, or a type row drawn in a rule's fill with its own line (D-13),
// would read as a rule row. A rule group's row is its allocated key
// ("<cap> [<fill>]", or "<cap> [<fill>] (n)") when the drawing lists one,
// else its caption. `listedKeys` are the keys of every row the drawing lists,
// deleted and dormant rows too, which Python still draws. `gone`: the rows
// only removed groups drew; `rekeyed`: a kept group whose caption is now
// written in one color moves to the caption, unless a row that is no rule
// row has it (as `rekeyedRuleRows` allocates).
/**
 * @param {readonly Partial<SpecificColorRule>[]} before
 * @param {readonly Partial<SpecificColorRule>[]} after The rules of `before` that stay.
 * @param {Iterable<string>} listedKeys
 * @returns {{ gone: RuleRowColor[], rekeyed: Map<PythonLegendKey, PythonLegendKey> }}
 */
export const listedRuleRowRemoval = (before, after, listedKeys) => {
  const listed = [...listedKeys].map(captionRowKey);
  /** @param {readonly Partial<SpecificColorRule>[]} rules @returns {Map<string, SpecificColorRule>} */
  const groupsOf = (rules) => new Map(rules.map((rule) => normalizeSpecificRule(rule))
    .filter((rule) => rule.cap).map((rule) => [legendGroupKey(rule), rule]));
  const removed = groupsOf(before);
  const kept = groupsOf(after);
  kept.forEach((_group, id) => removed.delete(id));
  const captions = new Set([...removed.values(), ...kept.values()].map((group) => group.cap));
  /** @param {SpecificColorRule} group @returns {PythonLegendKey} */
  const storedKey = (group) => captionRowKey(listed.find((key) => !captions.has(key) && isAllocatedRow(key, group)) ?? group.cap);
  const ruleRows = new Set([...removed.values(), ...kept.values()].map(storedKey));
  const fills = captionFills([...kept.values()]);
  /** @type {Map<PythonLegendKey, PythonLegendKey>} */
  const rekeyed = new Map();
  kept.forEach((group) => {
    const from = storedKey(group);
    if (from !== group.cap && fills.get(group.cap)?.size === 1 && !listed.some((key) => key === group.cap && !ruleRows.has(key))) {
      rekeyed.set(from, captionRowKey(group.cap));
    }
  });
  const held = new Set([...[...kept.values()].map(storedKey), ...rekeyed.values()]);
  const gone = [...removed.values()].map((group) => ({ caption: storedKey(group), color: group.color }))
    .filter(({ caption }) => !held.has(caption));
  return { gone, rekeyed };
};

/**
 * A rule row: its Legend key and the color its rules draw it in.
 * @typedef {{ caption: PythonLegendKey, color: string }} RuleRowColor
 */

// OV-152: the keys of the Legend colors that copy a removed rule row's color,
// which go with the row: left behind, a copy would paint the row Generate
// draws for the features' palette color. A copy is stored under the row's key
// in the row's color (the popup stores the caption's color when it recolors a
// whole group, OV-61). A color set in the Legend editor is no copy: the editor
// recolors the rules of a row a rule draws (legend.js), so its colors sit on
// rows no rule draws and stay. Each removed row is read on its own, so two
// removed groups stored under one key each retire their own copy.
/**
 * @param {Readonly<Record<string, string>>} overrides
 * @param {readonly RuleRowColor[]} removedRows
 * @returns {PythonLegendKey[]}
 */
export const legendColorCopies = (overrides, removedRows) => {
  /** @type {PythonLegendKey[]} */
  const copies = [];
  for (const { caption, color } of removedRows) {
    if (Object.hasOwn(overrides, caption) && resolveColorToHex(overrides[caption]) === resolveColorToHex(color)) copies.push(caption);
  }
  return copies;
};

// The rule rows the reading of saved captions re-keys (F2): a caption saved
// with its own rule's color ID is read without it (`savedSpecificRules`), and
// when the read caption has one swatch, its row's key is the caption, no
// longer the text saved. `context.rules` are the rules as saved; each is
// paired with its own reading. A caption still written in several colors, or
// naming a row of another swatch, keeps its key.
/**
 * @param {LegendRowContext} context
 * @returns {Map<PythonLegendKey, PythonLegendKey>}
 */
export const savedRuleRowRekeys = (context) => {
  const saved = [...context.rules || []];
  const read = savedSpecificRules(saved);
  return changedRowKeys(saved.map((rule, index) => [rule, read[index]]),
    ruleLegendCaptions({ ...context, rules: saved }), ruleLegendCaptions({ ...context, rules: read }));
};

// Old key to new key of each pair of one rule before and after a change whose key differs.
/**
 * @param {readonly [Partial<SpecificColorRule>, Partial<SpecificColorRule>][]} pairs
 * @param {(rule: Partial<SpecificColorRule>) => PythonLegendKey} keyBefore
 * @param {(rule: Partial<SpecificColorRule>) => PythonLegendKey} keyAfter
 * @returns {Map<PythonLegendKey, PythonLegendKey>}
 */
const changedRowKeys = (pairs, keyBefore, keyAfter) => {
  /** @type {Map<PythonLegendKey, PythonLegendKey>} */
  const rekeyed = new Map();
  for (const [before, after] of pairs) {
    if (!normalizeText(before.cap) || !normalizeText(after.cap)) continue;
    const from = keyBefore(before);
    const to = keyAfter(after);
    if (from !== to) rekeyed.set(from, to);
  }
  return rekeyed;
};

// Only a caption written with several colors, or one that names a current row
// of another swatch, can be allocated.
/** @param {ReturnType<typeof normalizeSpecificRule>} rule @param {RendererLegendRow[]} rows */
const namesRowOfAnotherSwatch = (rule, rows) => Boolean(rule.cap) && rows.some((row) => (
  row.caption === captionRowKey(rule.cap) && !hasRuleSwatch(row, rule.color)
));

// The key of the Legend row Generate draws for a rule of `context.rules`,
// read for many rules: the keys are allocated once, when a rule first needs it.
/**
 * @param {LegendRowContext} context
 * @param {DrawnRuleMatches} [ruleMatches] As for `rowsLeftOut`.
 * @returns {(rule: Partial<SpecificColorRule> | null | undefined) => PythonLegendKey}
 */
export const ruleLegendCaptions = (context, ruleMatches) => {
  const rows = pythonRowsOf(context, ruleMatches).compared;
  /** @type {Map<string, Set<string>> | null} */
  let fillsOf = null;
  /** @type {((rule: Partial<SpecificColorRule> | null | undefined) => PythonLegendKey) | null} */
  let allocated = null;
  return (rule) => {
    const normalized = normalizeSpecificRule(rule);
    fillsOf ||= captionFills((context.rules || []).map((each) => normalizeSpecificRule(each)));
    if ((fillsOf.get(normalized.cap)?.size || 0) < 2 && !namesRowOfAnotherSwatch(normalized, rows)) return captionRowKey(normalized.cap);
    allocated ||= createRuleLegendCaptions([...context.rules || []], rendererRowsOf(rows, context));
    return allocated(normalized);
  };
};

// The key of the Legend row each color-rule group of `context.rules` is drawn
// in: a group is the rules of one caption and one color, which share that row.
/**
 * @param {LegendRowContext} context
 * @returns {(group: Pick<ColorRuleLegendGroup, 'name' | 'color'>) => PythonLegendKey}
 */
export const groupLegendRowKeys = (context) => {
  const rowOf = ruleLegendCaptions(context);
  return (group) => rowOf({ cap: group.name, color: group.color });
};

/**
 * A rule's Legend row as a rule commit draws it: its key (`caption`), its name
 * (the rule's caption) where that is not the key, and its color.
 * @typedef {{ caption: PythonLegendKey, name?: string, color: string }} RuleLegendIntent
 */

// The Legend rows of a rule table: one per row key. The keys are allocated
// from the whole table, as Python allocates them, whichever rules draw a row.
/**
 * @param {readonly Partial<SpecificColorRule>[] | null | undefined} rules
 * @param {RendererLegendRow[]} [rendererRows]
 */
export const buildLegendIntents = (rules, rendererRows = []) => {
  const legendCaption = createRuleLegendCaptions(rules, rendererRows);
  // An intent is a rule's Legend row: its key (`caption`), its color, and its
  // name (the rule's caption) where that is not the key, as `data-legend-name`.
  /** @type {Map<PythonLegendKey, RuleLegendIntent>} */
  const byCaption = new Map();
  for (const rule of rules || []) {
    const normalized = normalizeSpecificRule(rule);
    const caption = legendCaption(normalized);
    if (caption && !byCaption.has(caption)) {
      byCaption.set(caption, { caption, color: normalized.color, ...(normalized.cap === caption ? {} : { name: normalized.cap }) });
    }
  }
  return { intents: [...byCaption.values()] };
};

// The rules a legend row draws, by the allocation above (never by reading a
// suffix back): editing that row edits these rules. The row is Python's key
// (`legendEntryKey` of a listed row), never the caption a rename shows.
/**
 * @param {PythonLegendKey | undefined} key
 * @param {LegendRowContext} context
 * @returns {Partial<SpecificColorRule>[]}
 */
export const legendRowRules = (key, context) => {
  const target = normalizeText(key);
  if (!target) return [];
  const rules = context.rules || [];
  const legendCaption = createRuleLegendCaptions([...rules], rendererRowsOf(pythonRowsOf(context).compared, context));
  return rules.filter((rule) => legendCaption(rule) === target);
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
  const { rules } = parseSpecificRules(text);
  // The file's rows replace the rows of the card's earlier file (OV-1280).
  const retainedRules = withoutImportedRows((Array.isArray(currentRules) ? currentRules : [])
    .map((rule) => normalizeSpecificRule(rule)), 't_color');
  const nextRules = [...retainedRules, ...markedRows(savedSpecificRules(rules), 't_color').map((rule) => normalizeSpecificRule(rule))];
  return {
    nextRules,
    importedCount: rules.length
  };
};

