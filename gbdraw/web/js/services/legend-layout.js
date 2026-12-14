// @ts-check
/** @import { LegendFontMetricsTable, LegendFontFaceTable } from '../utils/legend-font-metrics.generated.js' */
import { FALLBACK_FACE_PREFIX, bundledFacePrefix, comparableFamilyName, isGenericFamily, parseFontFamilyList } from './font-families.js';

// Python's Legend measurement and layout, ported operation for operation so
// that the Web places an edited Legend's rows, sizes the Legend and docks it
// exactly where Python would (zero shift). Sources:
// - text: gbdraw/core/text.py `drawn_text_box`, `drawn_runs_box`,
//   `italic_markup_runs`, gbdraw/legend/metrics.py `legend_caption_box` and
//   gbdraw/core/fonts.py `resolve_font_face`;
// - rows: gbdraw/legend/metrics.py, linear_layout.py, circular_layout.py;
// - Legend size: gbdraw/configurators/legend.py `_linear_legend_local_bounds`,
//   `_circular_legend_local_bounds`;
// - docking and canvas: gbdraw/layout/composition.py `plan_composition`.
// The ports keep Python's min/max boxes and its order of operations, because
// doubles are equal only when computed the same way. The vectors in
// tests/fixtures/legend_layout_vectors.json hold Python's results; the node
// and Python tests require exact equality. A change to one side fails them.
// State-free: callers pass the font metrics (`loadLegendFontMetrics`, with
// the fonts registered in the page added by `withRegisteredFontFaces`).

const LEGEND_LINE_HEIGHT_RATIO = 24.0 / 14.0;
const LEGEND_TEXT_OFFSET_RATIO = 22.0 / 14.0;
const GRADIENT_BAR_WIDTH_RATIO = 10;
const GRADIENT_LABEL_GAP_RATIO = 0.2;
// Python's GRADIENT_TEXT_GAP (gbdraw/legend/metrics.py): between a gradient bar and the text above or below it.
const GRADIENT_TEXT_GAP = 2.0;
// The similarity-ring block (gbdraw/legend/circular_layout.py, PD-OI-110).
const RING_OUTER_CAPTION = 'outer';
const RING_INNER_CAPTION = 'inner';
const RING_BAND_LINE_GAP = 1.5;
const GLYPH_FIELDS = 5;
const KERNING_KEY_BASE = 65536;
const HORIZONTAL_SIDES = new Set(['top', 'bottom']);
const DOCK_SIDES = new Set(['left', 'right', 'top', 'bottom']);
const OVERLAY_SIDES = new Set(['upper_left', 'upper_right', 'lower_left', 'lower_right']);

/**
 * One measured face, indexed for lookups.
 * @typedef {object} LegendFontFace
 * @property {number} unitsPerEm
 * @property {ReadonlyMap<number, number>} glyphByCodePoint
 * @property {readonly number[]} glyphs Flat [advance, lsb, xMax, yMax, yMin, ...] by glyph index.
 * @property {readonly number[]} missingGlyph The facts of a character the face lacks: an em box
 *   ([unitsPerEm, 0, unitsPerEm, line ascent, -line descent]), as Python measures it.
 * @property {ReadonlyMap<number, number>} kerning Keyed `left * 65536 + right`.
 * @property {number} lineHeightEm The face's line box (line ascent + line descent) in em.
 */

/**
 * The measured faces, ready for `measureTextBox`: the bundled ones and those of
 * the fonts registered in the page.
 * @typedef {object} LegendFontMetrics
 * @property {ReadonlyMap<string, LegendFontFace>} faces By measurement name: a bundled face stem
 *   ("LiberationSans-Regular") or a registered face's `user-<hash>-<style>`.
 * @property {readonly string[]} bundledFaces
 * @property {ReadonlyMap<string, readonly RegisteredLegendFace[]>} registeredFamilies By comparable
 *   family name, in registration order.
 */

/**
 * A face of a font registered in the page, as Python registered it
 * (`register_font_file`, `font_metrics_table`).
 * @typedef {object} RegisteredLegendFace
 * @property {string} family
 * @property {number} weight The OS/2 weight class.
 * @property {boolean} italic
 * @property {string} measurementName
 * @property {LegendFontFaceTable} table
 */

/**
 * An axis-aligned box as Python's `Aabb` holds it.
 * @typedef {{ minX: number, minY: number, maxX: number, maxY: number }} LayoutBox
 */

/**
 * One Legend row of Python's legend table, in table order.
 * @typedef {object} LegendLayoutRow
 * @property {string} key The row key, which places the row's layout.
 * @property {string} name The name the row draws, which the layout measures (Python measures
 *   `drawn_names[key].drawn`); a renamed row keeps its key and draws its new name.
 * @property {'solid' | 'gradient' | 'ring'} type `ring`: a drawn similarity ring of the ring block.
 * @property {string} [stroke] The swatch stroke color, `none` for no stroke.
 * @property {number} [strokeWidth]
 * @property {number | string} [minValue] Gradient and ring rows: the lowest identity, which names the scale's
 *   first label.
 * @property {string} [minLabel] A gradient row that names its scale's ends (an annotation gradient: `start`, `end`;
 *   Python's `min_label`, `max_label`, drawn as `data-legend-min-label`, `data-legend-max-label`).
 * @property {string} [maxLabel]
 * @property {string | null} [color] Ring rows: the ring's color, which its own identity ramp ends at, when the
 *   drawn rings differ in color (Python's `fill`); null when they are one color.
 */

/**
 * What Python's layout reads besides the rows (the `legendReflow` metadata of the Result).
 * @typedef {object} LegendLayoutOptions
 * @property {string} side The Legend side (`left`, `right`, `top`, `bottom`, or an overlay corner).
 * @property {number} wrapWidth The width Python passed to `measure_legend`.
 * @property {string} fontFile The measured face stem.
 * @property {number} fontSize
 * @property {number} colorRectSize
 */

/**
 * @typedef {object} LegendEntryLayout
 * @property {string} key
 * @property {LegendLayoutRow} row
 * @property {number} rectX
 * @property {number} rectY
 * @property {number} textX
 * @property {number} textY
 */

/** @param {unknown} value */
const text = (value) => String(value ?? '');

// ---- fonts ----

/**
 * Index a generated metrics table (`utils/legend-font-metrics.generated.js`).
 * @param {LegendFontMetricsTable} table
 * @returns {LegendFontMetrics}
 */
export const createLegendFontMetrics = (table) => {
  /** @type {Map<string, LegendFontFace>} */
  const faces = new Map();
  Object.entries(table.faces).forEach(([name, face]) => faces.set(name, indexFace(face)));
  return Object.freeze({ faces, bundledFaces: table.bundledFaces, registeredFamilies: new Map() });
};

/**
 * Index one face table.
 * @param {LegendFontFaceTable} face
 * @returns {LegendFontFace}
 */
const indexFace = (face) => {
  /** @type {Map<number, number>} */
  const glyphByCodePoint = new Map();
  for (let index = 0; index < face.cmap.length; index += 2) {
    glyphByCodePoint.set(face.cmap[index], face.cmap[index + 1]);
  }
  /** @type {Map<number, number>} */
  const kerning = new Map();
  for (let index = 0; index < face.kerning.length; index += 3) {
    kerning.set(face.kerning[index] * KERNING_KEY_BASE + face.kerning[index + 1], face.kerning[index + 2]);
  }
  const missingGlyph = Object.freeze([face.unitsPerEm, 0, face.unitsPerEm, face.lineAscent, -face.lineDescent]);
  // Python's `FontVerticalMetrics.ascent + .descent`, each divided by the em first.
  const lineHeightEm = (face.lineAscent / face.unitsPerEm) + (face.lineDescent / face.unitsPerEm);
  return Object.freeze({ unitsPerEm: face.unitsPerEm, glyphByCodePoint, glyphs: face.glyphs, kerning, missingGlyph, lineHeightEm });
};

/**
 * The bundled metrics with the faces of the fonts registered in the page, in
 * registration order (Python's registry order).
 * @param {LegendFontMetrics} metrics
 * @param {readonly RegisteredLegendFace[]} registered
 * @returns {LegendFontMetrics}
 */
export const withRegisteredFontFaces = (metrics, registered) => {
  if (registered.length === 0) return metrics;
  const faces = new Map(metrics.faces);
  /** @type {Map<string, RegisteredLegendFace[]>} */
  const registeredFamilies = new Map();
  registered.forEach((face) => {
    if (!faces.has(face.measurementName)) faces.set(face.measurementName, indexFace(face.table));
    // As Python's registry: a face of the same family, weight and style replaces the earlier one.
    const key = comparableFamilyName(face.family);
    const others = (registeredFamilies.get(key) || []).filter((other) => other.weight !== face.weight || other.italic !== face.italic);
    registeredFamilies.set(key, [...others, face]);
  });
  return Object.freeze({ faces, bundledFaces: metrics.bundledFaces, registeredFamilies });
};

/** @type {Promise<LegendFontMetrics> | null} */
let pendingFontMetrics = null;

/**
 * The bundled-font metrics, loaded on first use (about 320 KB of generated
 * module, 80 KB gzipped), so the app shell does not load them.
 * @returns {Promise<LegendFontMetrics>}
 */
export const loadLegendFontMetrics = () => {
  if (!pendingFontMetrics) {
    pendingFontMetrics = import('../utils/legend-font-metrics.generated.js')
      .then((module) => createLegendFontMetrics(module.LEGEND_FONT_METRICS))
      .catch((error) => {
        pendingFontMetrics = null;
        throw error;
      });
  }
  return pendingFontMetrics;
};

/**
 * Python's `collapse_svg_white_space` (gbdraw/core/text.py): a line break or
 * tab becomes a space and a run of spaces one space, with no trimming; NBSP and
 * the other Unicode spaces stay.
 * @param {string} value
 */
const collapseSvgWhiteSpace = (value) => value
  .replace(/\r\n/g, ' ')
  .replace(/[\t\n\r]/g, ' ')
  .replace(/ +/g, ' ');

/**
 * CSS font matching for weight 400 among a family's faces (Python's
 * `_match_face`): the requested style (upright, or italic for a caption's `<i>`
 * runs) before the other; then 400 to 500 ascending, below 400 descending,
 * above 500 ascending. The Legend is measured with the normal weight.
 * @param {readonly RegisteredLegendFace[]} faces
 * @param {boolean} [italic]
 * @returns {RegisteredLegendFace | undefined}
 */
const normalFace = (faces, italic = false) => {
  const styled = faces.filter((face) => face.italic === italic);
  const candidates = styled.length > 0 ? styled : faces;
  /** @param {number} weight */
  const rank = (weight) => (weight >= 400 && weight <= 500 ? [0, weight] : weight < 400 ? [1, -weight] : [2, weight]);
  return [...candidates].sort((left, right) => {
    const [leftClass, leftKey] = rank(left.weight);
    const [rightClass, rightKey] = rank(right.weight);
    return leftClass - rightClass || leftKey - rightKey;
  })[0];
};

/**
 * Python's `_bundled_variant` for the normal weight: the bundled face of a
 * prefix in the style, else its Regular face; null when neither is bundled.
 * @param {LegendFontMetrics} metrics
 * @param {string} prefix
 * @param {boolean} italic
 * @returns {string | null}
 */
const bundledFace = (metrics, prefix, italic) => (
  [...(italic ? [`${prefix}-Italic`] : []), `${prefix}-Regular`].find((stem) => metrics.bundledFaces.includes(stem)) || null
);

/**
 * The face Python measures a font family with for the default weight and style
 * (`resolve_font_face` in a browser: the fonts registered in the page, then
 * bundled aliases; no fontconfig): the first family of the list that resolves,
 * else Liberation Sans.
 * @param {LegendFontMetrics} metrics
 * @param {string} fontFamily A CSS-style list ("'Liberation Sans', Arial, sans-serif").
 * @returns {string} A measurement name such as "LiberationSans-Regular".
 */
export const resolveLegendFontFace = (metrics, fontFamily) => {
  for (const family of parseFontFamilyList(fontFamily)) {
    // A family loaded in the page wins over the bundled font of the same alias name (OV-685).
    const registered = isGenericFamily(family) ? undefined : normalFace(metrics.registeredFamilies.get(comparableFamilyName(family)) || []);
    if (registered) return registered.measurementName;
    const prefix = bundledFacePrefix(family);
    const face = prefix ? bundledFace(metrics, prefix, false) : null;
    if (face) return face;
  }
  return bundledFace(metrics, FALLBACK_FACE_PREFIX, false) || metrics.bundledFaces[0];
};

/**
 * The face a caption's `<i>` runs are measured with when its upright runs are
 * measured with `fontFile`: the italic face of the same family, as Python
 * resolves the caption's font family for the italic style (a registered
 * family's face by CSS matching, a bundled face's Italic sibling, else the
 * upright face). In a browser the italic style resolves to the family the
 * upright one does: a registered family has a face in every style and a
 * bundled alias falls back to its Regular face.
 * @param {LegendFontMetrics} metrics
 * @param {string} fontFile The upright measurement name (`legendMeasurementFace`).
 * @returns {string}
 */
export const italicLegendFace = (metrics, fontFile) => {
  for (const faces of metrics.registeredFamilies.values()) {
    if (faces.some((face) => face.measurementName === fontFile)) return normalFace(faces, true)?.measurementName || fontFile;
  }
  const prefix = fontFile.endsWith('-Regular') ? fontFile.slice(0, -'-Regular'.length) : null;
  return (prefix && bundledFace(metrics, prefix, true)) || fontFile;
};

/**
 * The face an edited Legend is measured with: the face Python recorded
 * (`legendReflow.fontFile`) when these metrics have it, else the face the
 * label's font family resolves to here (bundled or registered in this page).
 * A Result drawn on the CLI with a system font records a face the Web has no
 * metrics for (OV-683).
 * @param {LegendFontMetrics} metrics
 * @param {string | null | undefined} recordedFontFile
 * @param {string} fontFamily The label's `font-family`.
 * @returns {string}
 */
export const legendMeasurementFace = (metrics, recordedFontFile, fontFamily) => (
  recordedFontFile && metrics.faces.has(recordedFontFile)
    ? recordedFontFile
    : resolveLegendFontFace(metrics, fontFamily)
);

/**
 * The box text is drawn in, as gbdraw's Python layout measures it:
 * `drawn_text_box(text, family, size)` in gbdraw/core/text.py, with the face it
 * resolves to. Units are CSS px at `fontSize` px.
 *
 * The width is the advance sum with Python's kerning
 * (`calculate_svg_bbox_dimensions`, what a browser's `getComputedTextLength`
 * reports) or, when a glyph's ink ends past it, the right edge of the ink
 * (`text_ink`). The height is the face's line box, whatever the characters.
 * White space collapses as an SVG renderer draws it (`collapseSvgWhiteSpace`),
 * and a character the face lacks counts as an em box (OV-165).
 * @param {LegendFontMetrics} metrics From `loadLegendFontMetrics()` or `createLegendFontMetrics()`.
 * @param {{ text: string, fontFile: string, fontSize: number }} request
 *   `fontFile`: a measurement name in `metrics` (`resolveLegendFontFace` or `legendMeasurementFace`).
 * @returns {{ width: number, height: number }}
 */
export const measureTextBox = (metrics, request) => {
  const { width, height } = measureTextRun(metrics, request);
  return { width, height };
};

/**
 * `measureTextBox` with the text's advance (`calculate_svg_bbox_dimensions`'s width), which places the next run.
 * @param {LegendFontMetrics} metrics
 * @param {{ text: string, fontFile: string, fontSize: number }} request
 * @returns {{ width: number, height: number, advance: number }}
 */
const measureTextRun = (metrics, { text: value, fontFile, fontSize }) => {
  const face = metrics.faces.get(fontFile);
  if (!face) throw new Error(`No font metrics for ${JSON.stringify(fontFile)}.`);
  const characters = Array.from(collapseSvgWhiteSpace(text(value)));
  if (characters.length === 0) return { width: 0.0, height: 0.0, advance: 0.0 };
  let origin = 0;
  let inkRight = -Infinity;
  /** @type {number | null} */
  let previous = null;
  characters.forEach((character) => {
    const glyph = face.glyphByCodePoint.get(/** @type {number} */ (character.codePointAt(0)));
    const offset = glyph === undefined ? -1 : glyph * GLYPH_FIELDS;
    const facts = offset < 0 ? face.missingGlyph : face.glyphs.slice(offset, offset + GLYPH_FIELDS);
    const [advance, inkLeft, xMax, yMax, yMin] = facts;
    if (previous !== null) {
      origin += (previous < 0 || glyph === undefined)
        ? 0
        : (face.kerning.get(previous * KERNING_KEY_BASE + glyph) || 0);
    }
    // Only a painted glyph has ink (`_face_text_ink`).
    if (xMax > inkLeft || yMax > yMin) inkRight = Math.max(inkRight, origin + xMax);
    origin += advance;
    previous = glyph === undefined ? -1 : glyph;
  });
  const size = Number(fontSize);
  const advanceWidth = origin * (size / face.unitsPerEm);
  const width = inkRight === -Infinity ? advanceWidth : Math.max(advanceWidth, (inkRight / face.unitsPerEm) * size);
  return { width, height: face.lineHeightEm * size, advance: advanceWidth };
};

/**
 * One styled run of a Legend caption (Python's `TextRun`).
 * @typedef {object} LegendCaptionRun
 * @property {string} text
 * @property {boolean} italic
 */

// Python's `_ITALIC_CAPTION` (gbdraw/legend/metrics.py): non-empty `<i>...</i>` runs, lower case and not nested,
// with no other `<`, `>` or `&`, and no character XML rewrites or refuses.
const CAPTION_CHARACTER = '[^<>&\\u0000-\\u0008\\u000b-\\u001f\\ud800-\\udfff\\ufffe\\uffff]';
const ITALIC_CAPTION = new RegExp(`^${CAPTION_CHARACTER}*(?:<i>${CAPTION_CHARACTER}+</i>${CAPTION_CHARACTER}*)+$`, 'u');

/**
 * Python's `italic_markup_runs`: the styled runs a Legend caption is drawn and measured as. A caption in the
 * italic subset splits at its tags (inside the subset this is what Python's XML parse gives); any other caption is
 * one literal upright run.
 * @param {string} caption
 * @returns {LegendCaptionRun[]}
 */
export const legendCaptionRuns = (caption) => (
  ITALIC_CAPTION.test(caption)
    ? caption.split(/<\/?i>/).flatMap((part, index) => (part ? [{ text: part, italic: index % 2 === 1 }] : []))
    : [{ text: caption, italic: false }]
);

/**
 * Python's `legend_caption_box` (`drawn_runs_box` of the caption's runs): each run measured in its own face,
 * starting at the previous run's advance, white space collapsed across runs (a run's leading space after a space
 * is not drawn); the width is the last advance or a run's box end past it, the height the tallest run's line box.
 * One run measures as `measureTextBox`.
 * @param {LegendFontMetrics} metrics
 * @param {{ text: string, fontFile: string, fontSize: number }} request `fontFile`: the upright face.
 * @returns {{ width: number, height: number }}
 */
export const measureCaptionBox = (metrics, { text: caption, fontFile, fontSize }) => {
  const runs = legendCaptionRuns(text(caption));
  /** @param {LegendCaptionRun} run */
  const runFace = (run) => (run.italic ? italicLegendFace(metrics, fontFile) : fontFile);
  if (runs.length === 1) return measureTextBox(metrics, { text: runs[0].text, fontFile: runFace(runs[0]), fontSize });
  let right = 0.0;
  let origin = 0.0;
  let height = 0.0;
  let afterSpace = false;
  runs.forEach((run) => {
    const collapsed = collapseSvgWhiteSpace(run.text);
    const drawn = afterSpace && collapsed.startsWith(' ') ? collapsed.slice(1) : collapsed;
    if (drawn) afterSpace = drawn.endsWith(' ');
    const box = measureTextRun(metrics, { text: drawn, fontFile: runFace(run), fontSize });
    right = Math.max(right, origin + box.width);
    origin += box.advance;
    height = Math.max(height, box.height);
  });
  return { width: Math.max(right, origin), height };
};

// ---- shared ----

/**
 * CPython (3.12 and later) `sum()` of floats: Neumaier compensated summation
 * (Python/bltinmodule.c). Python's layout calls `sum`, so its port must too.
 * @param {readonly number[]} values
 * @returns {number}
 */
export const pythonFloatSum = (values) => {
  if (values.length === 0) return 0;
  let result = 0 + values[0];
  let compensation = 0.0;
  for (let index = 1; index < values.length; index += 1) {
    const value = values[index];
    const total = result + value;
    if (Math.abs(result) >= Math.abs(value)) compensation += (result - total) + value;
    else compensation += (value - total) + result;
    result = total;
  }
  if (compensation && Number.isFinite(compensation)) result += compensation;
  return result;
};

/** @param {number | string | undefined} value Python's `gradient_label_text`. */
const minGradientLabelText = (value) => {
  const minIdentity = Number(value || 0);
  if (minIdentity === Math.trunc(minIdentity)) return `${Math.trunc(minIdentity)}%`;
  return `${String(minIdentity)}%`;
};

/**
 * Python's `gradient_scale_texts`: a row's scale texts, its named ends, or its identity percentages (an identity
 * scale ends at 100%, `identity_color_domain`).
 * @param {LegendLayoutRow} row
 * @returns {[string, string]}
 */
const gradientScaleTexts = (row) => [
  typeof row.minLabel === 'string' ? row.minLabel : minGradientLabelText(row.minValue ?? 0),
  typeof row.maxLabel === 'string' ? row.maxLabel : minGradientLabelText(100)
];

/**
 * One scale line below gradient bars (Python's `GradientScaleLayout`).
 * @typedef {object} GradientScaleLayout
 * @property {string} minLabelText
 * @property {string} maxLabelText
 * @property {number} minLabelX
 * @property {number} maxLabelX
 * @property {number} scaleLabelY
 */

/**
 * Python's `stack_compact_gradient_rows`: the rows that share scale texts, in order of first appearance, then their
 * one scale line; the next group starts half a legend line below that line. `rows` holds (index of the input row,
 * centre y of its bar and caption) in drawn order.
 * @param {readonly [string, string][]} scaleTexts
 * @param {{ rect: number, lineHeight: number, labelHeight: number, minLabelX: number, maxLabelX: number }} metrics
 * @returns {{ rows: [number, number][], scales: GradientScaleLayout[], height: number }}
 */
const stackCompactGradientRows = (scaleTexts, { rect, lineHeight, labelHeight, minLabelX, maxLabelX }) => {
  /** @type {Map<string, { texts: [string, string], indexes: number[] }>} */
  const groups = new Map();
  scaleTexts.forEach((texts, index) => {
    const key = JSON.stringify(texts);
    const group = groups.get(key) || { texts, indexes: [] };
    group.indexes.push(index);
    groups.set(key, group);
  });
  /** @type {[number, number][]} */
  const rows = [];
  /** @type {GradientScaleLayout[]} */
  const scales = [];
  let top = 0.0;
  for (const { texts: [minLabelText, maxLabelText], indexes } of groups.values()) {
    if (scales.length) top = scales[scales.length - 1].scaleLabelY + labelHeight + (lineHeight / 2.0);
    indexes.forEach((index, position) => rows.push([index, top + (rect / 2.0) + (position * lineHeight)]));
    const scaleLabelY = top + rect + ((indexes.length - 1) * lineHeight) + GRADIENT_TEXT_GAP;
    scales.push({ minLabelText, maxLabelText, minLabelX, maxLabelX, scaleLabelY });
  }
  return { rows, scales, height: scales[scales.length - 1].scaleLabelY + labelHeight };
};

/**
 * @param {LegendFontMetrics} metrics
 * @param {LegendLayoutOptions} options
 */
const measurer = (metrics, { fontFile, fontSize }) => (
  // The fixed texts (`100%`, `outer`) are one upright run, measured as `drawn_text_box`.
  /** @param {string} caption */ (caption) => measureCaptionBox(metrics, { text: caption, fontFile, fontSize })
);

/** @param {LayoutBox} box */
export const boxWidth = (box) => box.maxX - box.minX;
/** @param {LayoutBox} box */
export const boxHeight = (box) => box.maxY - box.minY;
/** @type {(minX: number, minY: number, maxX: number, maxY: number) => LayoutBox} */
const layoutBox = (minX, minY, maxX, maxY) => ({ minX, minY, maxX, maxY });
/** @type {(box: LayoutBox, dx: number, dy: number) => LayoutBox} */
const translatedBox = (box, dx, dy) => layoutBox(box.minX + dx, box.minY + dy, box.maxX + dx, box.maxY + dy);
/** @type {(box: LayoutBox, padding: number) => LayoutBox} */
const expandedBox = (box, padding) => layoutBox(box.minX - padding, box.minY - padding, box.maxX + padding, box.maxY + padding);
/** @param {readonly LayoutBox[]} boxes */
const unionBoxes = (boxes) => {
  let { minX, minY, maxX, maxY } = boxes[0];
  boxes.slice(1).forEach((box) => {
    minX = Math.min(minX, box.minX);
    minY = Math.min(minY, box.minY);
    maxX = Math.max(maxX, box.maxX);
    maxY = Math.max(maxY, box.maxY);
  });
  return layoutBox(minX, minY, maxX, maxY);
};

/** @param {LegendLayoutRow} row */
const halfStrokeWidth = (row) => {
  if (text(row.stroke ?? 'none').trim().toLowerCase() === 'none') return 0.0;
  const width = Number(row.strokeWidth || 0.0);
  if (!Number.isFinite(width) || width < 0) throw new Error('Legend stroke widths must be finite and non-negative.');
  return 0.5 * width;
};

// ---- Linear (gbdraw/legend/linear_layout.py) ----

/**
 * @typedef {object} LinearGradientEntryLayout
 * @property {string} key
 * @property {LegendLayoutRow} row
 * @property {number} titleX
 * @property {number} titleY
 * @property {number} barX
 * @property {number} barY
 */

/**
 * @typedef {object} LinearGradientLayout
 * @property {boolean} compact
 * @property {LinearGradientEntryLayout[]} entries
 * @property {number} width
 * @property {number} height
 * @property {number} barWidth
 * @property {string} minLabelText The first group's scale line (`moreScales`: the later groups', each below its rows).
 * @property {string} maxLabelText
 * @property {number} minLabelX
 * @property {number} maxLabelX
 * @property {number} scaleLabelY
 * @property {GradientScaleLayout[]} moreScales
 */

/**
 * @typedef {object} LinearOrientationLayout
 * @property {{ entries: LegendEntryLayout[], width: number, height: number, numLines: number }} feature
 * @property {LinearGradientLayout | null} gradient
 * @property {number} featureX
 * @property {number} featureY
 * @property {number} gradientX
 * @property {number} gradientY
 * @property {number} width
 * @property {number} height
 */

/**
 * @typedef {object} LinearLegendLayout
 * @property {LinearOrientationLayout} horizontal
 * @property {LinearOrientationLayout} vertical
 * @property {'horizontal' | 'vertical'} activeOrientation
 */

/**
 * Python's `single_gradient_block_x`: a one-gradient block is as wide as its
 * centred title, with the bar centred under it (OV-1261, OV-1640).
 * @param {number} barWidth
 * @param {number} titleWidth
 * @returns {{ width: number, barX: number }}
 */
const singleGradientBlockX = (barWidth, titleWidth) => {
  const width = Math.max(barWidth, titleWidth);
  return { width, barX: (width - barWidth) / 2.0 };
};

/**
 * Python's `single_gradient_row_ys`: a one-gradient block's title, a gap, its bar, a gap and its scale line, the
 * title box starting at y = 0 (OV-2982).
 * @param {number} titleHeight
 * @param {number} rect
 * @param {number} labelHeight
 * @returns {{ barY: number, scaleLabelY: number, height: number }}
 */
const singleGradientRowYs = (titleHeight, rect, labelHeight) => {
  const barY = titleHeight + GRADIENT_TEXT_GAP + (rect / 2.0);
  const scaleLabelY = barY + (rect / 2.0) + GRADIENT_TEXT_GAP;
  return { barY, scaleLabelY, height: scaleLabelY + labelHeight };
};

/**
 * @param {readonly LegendLayoutRow[]} rows
 * @param {(caption: string) => { width: number, height: number }} measure
 * @param {number} rect
 * @param {number} lineHeight
 * @returns {LinearGradientLayout | null}
 */
const linearGradientLayout = (rows, measure, rect, lineHeight) => {
  const gradients = rows.filter((row) => row.type === 'gradient');
  if (gradients.length === 0) return null;
  const barWidth = GRADIENT_BAR_WIDTH_RATIO * rect;
  // The scale labels share one line box, whatever their digits.
  const scaleLabelHeight = measure('100%').height;
  if (gradients.length > 1) {
    const labelWidth = Math.max(...gradients.map((row) => measure(row.name).width));
    const barX = labelWidth + (GRADIENT_LABEL_GAP_RATIO * rect);
    const stack = stackCompactGradientRows(gradients.map(gradientScaleTexts), {
      rect, lineHeight, labelHeight: scaleLabelHeight, minLabelX: barX, maxLabelX: barX + barWidth
    });
    const entries = stack.rows.map(([index, y]) => ({
      key: gradients[index].key, row: gradients[index], titleX: 0.0, titleY: y, barX, barY: y
    }));
    const [first, ...moreScales] = stack.scales;
    return { compact: true, entries, width: barX + barWidth, height: stack.height, barWidth, ...first, moreScales };
  }
  const row = gradients[0];
  const title = measure(row.name);
  const { width, barX } = singleGradientBlockX(barWidth, title.width);
  const { barY, scaleLabelY, height } = singleGradientRowYs(title.height, rect, scaleLabelHeight);
  const [minLabelText, maxLabelText] = gradientScaleTexts(row);
  return {
    compact: false,
    entries: [{ key: row.key, row, titleX: width / 2.0, titleY: 0.0, barX, barY }],
    width, height, barWidth,
    minLabelText, maxLabelText, minLabelX: barX, maxLabelX: barX + barWidth, scaleLabelY, moreScales: []
  };
};

/**
 * Python's Linear Legend layout, both orientations (`build_linear_legend_layout`).
 * @param {readonly LegendLayoutRow[]} rows
 * @param {LegendLayoutOptions} options
 * @param {LegendFontMetrics} metrics
 * @returns {LinearLegendLayout}
 */
export const buildLinearLegendLayout = (rows, options, metrics) => {
  const activeOrientation = HORIZONTAL_SIDES.has(options.side) ? 'horizontal' : 'vertical';
  const rect = options.colorRectSize;
  if (rows.length === 0) {
    /** @type {LinearOrientationLayout} */
    const empty = {
      feature: { entries: [], width: 0.0, height: 0.0, numLines: 0 }, gradient: null,
      featureX: 0.0, featureY: 0.0, gradientX: 0.0, gradientY: 0.0, width: 0.0, height: 0.0
    };
    return { horizontal: empty, vertical: empty, activeOrientation };
  }
  const lineHeight = LEGEND_LINE_HEIGHT_RATIO * rect;
  const offset = LEGEND_TEXT_OFFSET_RATIO * rect;
  const measure = measurer(metrics, options);
  const solids = rows.filter((row) => row.type === 'solid')
    .map((row) => ({ row, textWidth: measure(row.name).width }));
  const gradient = linearGradientLayout(rows, measure, rect, lineHeight);
  const gradientWidth = gradient ? gradient.width : 0.0;

  let wrapWidth = Number(options.wrapWidth);
  if (gradientWidth > 0.0 && wrapWidth > 0.0) {
    wrapWidth = Math.max(wrapWidth - gradientWidth - offset, rect + (2.0 * offset));
  }
  let yOffset = rect / 2.0;
  let currentX = 0.0;
  let currentRowWidth = 0.0;
  let maxRowWidth = 0.0;
  let height = lineHeight;
  let numLines = solids.length ? 1 : 0;
  /** @type {LegendEntryLayout[]} */
  const horizontalEntries = [];
  for (const { row, textWidth } of solids) {
    const entryWidth = rect + offset + textWidth + offset;
    if (wrapWidth > 0.0 && currentX + entryWidth > wrapWidth) {
      maxRowWidth = Math.max(maxRowWidth, currentRowWidth);
      currentX = 0.0;
      currentRowWidth = 0.0;
      yOffset += lineHeight;
      height += lineHeight;
      numLines += 1;
    }
    horizontalEntries.push({ key: row.key, row, rectX: currentX, rectY: yOffset, textX: currentX + offset, textY: yOffset });
    currentX += entryWidth;
    currentRowWidth += entryWidth;
  }
  const horizontalFeature = {
    entries: horizontalEntries, width: Math.max(maxRowWidth, currentRowWidth), height, numLines
  };

  let verticalY = rect / 2.0;
  let maxWidth = 0.0;
  /** @type {LegendEntryLayout[]} */
  const verticalEntries = [];
  for (const { row, textWidth } of solids) {
    verticalEntries.push({ key: row.key, row, rectX: 0.0, rectY: verticalY, textX: offset, textY: verticalY });
    maxWidth = Math.max(maxWidth, offset + textWidth);
    verticalY += lineHeight;
  }
  const verticalFeature = { entries: verticalEntries, width: maxWidth, height: verticalY, numLines: solids.length };

  if (!gradient) {
    return {
      horizontal: {
        feature: horizontalFeature, gradient: null, featureX: 0.0, featureY: 0.0, gradientX: 0.0, gradientY: 0.0,
        width: horizontalFeature.width, height: horizontalFeature.height
      },
      vertical: {
        feature: verticalFeature, gradient: null, featureX: 0.0, featureY: 0.0, gradientX: 0.0, gradientY: 0.0,
        width: verticalFeature.width, height: verticalFeature.height
      },
      activeOrientation
    };
  }
  return {
    horizontal: {
      feature: horizontalFeature,
      gradient,
      featureX: 0.0,
      featureY: Math.max(0.0, (gradient.height - horizontalFeature.height) / 2.0),
      gradientX: horizontalFeature.width + offset,
      gradientY: Math.max(0.0, (horizontalFeature.height - gradient.height) / 2.0),
      width: horizontalFeature.width + offset + gradient.width,
      height: Math.max(horizontalFeature.height, gradient.height)
    },
    vertical: {
      feature: verticalFeature,
      gradient,
      featureX: Math.max(0.0, (gradient.width - verticalFeature.width) / 2.0),
      featureY: 0.0,
      gradientX: 0.0,
      gradientY: verticalFeature.height + (lineHeight / 2.0),
      width: Math.max(verticalFeature.width, gradient.width),
      height: verticalFeature.height + (lineHeight / 2.0) + gradient.height
    },
    activeOrientation
  };
};

/**
 * The local bounds of the shown orientation (`_linear_legend_local_bounds`).
 * @param {LinearLegendLayout} layout
 * @param {number} colorRectSize
 * @returns {LayoutBox}
 */
export const linearLegendLocalBounds = (layout, colorRectSize) => {
  const active = layout[layout.activeOrientation];
  const rect = colorRectSize;
  const boxes = [layoutBox(0.0, 0.0, active.width, active.height)];
  for (const entry of active.feature.entries) {
    boxes.push(expandedBox(layoutBox(
      active.featureX + entry.rectX,
      active.featureY + entry.rectY - (0.5 * rect),
      active.featureX + entry.rectX + rect,
      active.featureY + entry.rectY + (0.5 * rect)
    ), halfStrokeWidth(entry.row)));
  }
  if (active.gradient) {
    for (const entry of active.gradient.entries) {
      boxes.push(expandedBox(layoutBox(
        active.gradientX + entry.barX,
        active.gradientY + entry.barY - (0.5 * rect),
        active.gradientX + entry.barX + active.gradient.barWidth,
        active.gradientY + entry.barY + (0.5 * rect)
      ), halfStrokeWidth(entry.row)));
    }
  }
  return unionBoxes(boxes);
};

// ---- Circular (gbdraw/legend/circular_layout.py) ----

/**
 * An entry of a compact block: its label, and its bar at the block's `barX`.
 * @typedef {object} CircularCompactGradientEntryLayout
 * @property {string} key
 * @property {LegendLayoutRow} row
 * @property {number} labelX
 * @property {number} labelY
 * @property {number} barY
 */

/**
 * The entry of a one-gradient block: its centred title and its bar.
 * @typedef {object} CircularSingleGradientEntryLayout
 * @property {string} key
 * @property {LegendLayoutRow} row
 * @property {number} titleX
 * @property {number} titleY
 * @property {number} barX
 * @property {number} barY
 */

/**
 * The gradient rows (Python's `CircularGradientLegendLayout`; an annotation gradient's bar, or the identity rows of
 * a Result saved before the similarity-ring block): two or more rows with their captions left of the bars, or one
 * row with its title centred over its bar. The rows that share scale texts share one scale line below them; the
 * `minLabelText` .. `scaleLabelY` fields are the first group's, `moreScales` the later groups'. Every y is in the side
 * block: below a ring block it includes the ring block's height and the gap.
 * @typedef {object} CircularGradientLayout
 * @property {boolean} compact
 * @property {number} width
 * @property {number} height
 * @property {number} barWidth
 * @property {number} barX
 * @property {string} minLabelText
 * @property {string} maxLabelText
 * @property {number} minLabelX
 * @property {number} maxLabelX
 * @property {number} scaleLabelY
 * @property {GradientScaleLayout[]} moreScales
 * @property {CircularCompactGradientEntryLayout[]} compactEntries
 * @property {CircularSingleGradientEntryLayout[]} singleEntries
 */

/**
 * One drawn ring's row of the ring block: its name at the block's `namesX` and, when the rings differ in color,
 * its own identity ramp at the block's `barX`, both centred on `y`.
 * @typedef {object} CircularRingRowLayout
 * @property {string} key
 * @property {LegendLayoutRow} row
 * @property {number} y
 */

/**
 * The similarity-ring block (Python's `CircularRingLegendLayout`, PD-OI-110 scenario revision 2). One color:
 * caption `outer`, the drawn rings outermost first, caption `inner` (the names block, at `namesX`), and the identity
 * band at `bandY` (at `barX`); a vertical Legend centres the two on the block's width. Colors that differ (`bandY`
 * null): each row's name at `namesX` and its own ramp at `barX`, as one block, and the captions only when two or
 * more drawn rings share a color (`showCaptions`). Either form has one scale line under its bars: the minimum at
 * their left end, `identity` centred, 100% at their right end.
 * @typedef {object} CircularRingLayout
 * @property {number} width
 * @property {number} height
 * @property {boolean} showCaptions
 * @property {number} outerCaptionY
 * @property {number} innerCaptionY
 * @property {CircularRingRowLayout[]} rows
 * @property {number} namesX
 * @property {number} barX
 * @property {number} barWidth
 * @property {number | null} bandY
 * @property {number} identityLabelX
 * @property {number} identityLabelY
 * @property {string} minLabelText
 * @property {number} minLabelX
 * @property {number} maxLabelX
 * @property {number} scaleLabelY
 */

/**
 * @typedef {object} CircularLegendLayout
 * @property {boolean} horizontal
 * @property {number} width
 * @property {number} height
 * @property {number} featureWidth
 * @property {number} featureHeight
 * @property {number} pairwiseLegendWidth
 * @property {number} lineMargin
 * @property {number} xMargin
 * @property {number} numLines
 * @property {number} numColumns
 * @property {number} numItemsPerLine
 * @property {LegendEntryLayout[]} entries
 * @property {CircularGradientLayout | null} gradient The gradient rows, below the ring block in the side block.
 * @property {CircularRingLayout | null} rings The similarity-ring block, at the side block's origin.
 * @property {number} gradientX Where the side block (the ring block, then the gradient rows) sits.
 * @property {number} gradientY
 */

/** @typedef {{ row: LegendLayoutRow, key: string, textWidth: number, entryWidth: number }} MeasuredCircularEntry */

/**
 * The ring block with its names at `namesX` and its bars at `barX`, and the scale line under the bars (Python's
 * `CircularRingLegendLayout` properties and `shifted`).
 * @param {Omit<CircularRingLayout, 'namesX' | 'barX' | 'identityLabelX' | 'identityLabelY' | 'minLabelX' | 'maxLabelX'>} block
 * @param {number} namesX
 * @param {number} barX
 * @returns {CircularRingLayout}
 */
const ringBlockAt = (block, namesX, barX) => ({
  ...block, namesX, barX,
  identityLabelX: barX + (block.barWidth / 2), identityLabelY: block.scaleLabelY,
  minLabelX: barX, maxLabelX: barX + block.barWidth
});

/**
 * Python's `_build_ring_layout`: rows with a color draw their own ramps, and rows that share a color (one color
 * included) keep the captions. `centred` (a vertical Legend) centres the one-color names block and band on the
 * block's width.
 * @param {readonly MeasuredCircularEntry[]} rings
 * @param {(caption: string) => { width: number, height: number }} measure
 * @param {number} rect
 * @param {boolean} centred
 * @returns {CircularRingLayout | null}
 */
const circularRingLayout = (rings, measure, rect, centred) => {
  if (rings.length === 0) return null;
  const line = LEGEND_LINE_HEIGHT_RATIO * rect;
  const colors = rings.map((entry) => entry.row.color ?? null);
  const perRingRamps = colors.some(Boolean);
  const showCaptions = !perRingRamps || new Set(colors).size < colors.length;
  const barWidth = GRADIENT_BAR_WIDTH_RATIO * rect;
  const outerCaptionY = rect / 2;
  // The rows start a line below `outer` when it is drawn; `inner` stands a line below the last row.
  const lead = showCaptions ? 1 : 0;
  const rows = rings.map((entry, index) => ({ key: entry.key, row: entry.row, y: outerCaptionY + ((index + lead) * line) }));
  const lastRowY = rows[rows.length - 1].y;
  const innerCaptionY = outerCaptionY + ((rings.length + lead) * line);
  const labelHeight = measure('100%').height;
  const captionWidth = showCaptions
    ? Math.max(measure(RING_OUTER_CAPTION).width, measure(RING_INNER_CAPTION).width)
    : 0.0;
  const namesWidth = Math.max(captionWidth, ...rings.map((entry) => entry.textWidth));
  const minLabelText = minGradientLabelText(rings[0].row.minValue ?? 0);
  if (perRingRamps) {
    const barX = namesWidth + rect;
    const scaleLabelY = lastRowY + (rect / 2) + GRADIENT_TEXT_GAP;
    return ringBlockAt({
      width: barX + barWidth,
      height: Math.max(scaleLabelY + labelHeight, showCaptions ? innerCaptionY + (rect / 2) : 0.0),
      showCaptions, outerCaptionY, innerCaptionY, rows, barWidth, bandY: null, minLabelText, scaleLabelY
    }, 0.0, barX);
  }
  const width = Math.max(namesWidth, barWidth);
  const bandY = innerCaptionY + (RING_BAND_LINE_GAP * line);
  const scaleLabelY = bandY + (rect / 2) + GRADIENT_TEXT_GAP;
  const block = {
    width, height: scaleLabelY + labelHeight, showCaptions, outerCaptionY, innerCaptionY, rows, barWidth, bandY,
    minLabelText, scaleLabelY
  };
  return centred ? ringBlockAt(block, (width - namesWidth) / 2, (width - barWidth) / 2) : ringBlockAt(block, 0.0, 0.0);
};

/**
 * Python's `CircularGradientLegendLayout.shifted`: the same rows `dx` to the right in the side block.
 * @param {CircularGradientLayout} rows
 * @param {number} dx
 * @returns {CircularGradientLayout}
 */
const shiftedGradientRows = (rows, dx) => (dx === 0 ? rows : {
  ...rows,
  barX: rows.barX + dx,
  minLabelX: rows.minLabelX + dx,
  maxLabelX: rows.maxLabelX + dx,
  moreScales: rows.moreScales.map((scale) => ({ ...scale, minLabelX: scale.minLabelX + dx, maxLabelX: scale.maxLabelX + dx })),
  compactEntries: rows.compactEntries.map((entry) => ({ ...entry, labelX: entry.labelX + dx })),
  singleEntries: rows.singleEntries.map((entry) => ({ ...entry, titleX: entry.titleX + dx, barX: entry.barX + dx }))
});

/**
 * The lines of the ring block in a vertical Legend (Python's `CircularRingLegendLayout.lines`): the captions, the
 * rings, and the band and its scale labels (one color) or the one scale line (colors that differ).
 * @param {CircularRingLayout} rings
 */
const circularRingLines = (rings) => (rings.showCaptions ? 2 : 0) + rings.rows.length + (rings.bandY === null ? 1 : 2);

/**
 * Python's `_build_gradient_layout`: the gradient rows, their first row `top` below the side block's origin.
 * @param {readonly MeasuredCircularEntry[]} gradients
 * @param {(caption: string) => { width: number, height: number }} measure
 * @param {number} rect
 * @param {number} top
 * @returns {CircularGradientLayout | null}
 */
const circularGradientLayout = (gradients, measure, rect, top) => {
  if (gradients.length === 0) return null;
  const barWidth = GRADIENT_BAR_WIDTH_RATIO * rect;
  const rowHeight = LEGEND_LINE_HEIGHT_RATIO * rect;
  // The scale labels share one line box, whatever their digits.
  const labelHeight = measure('100%').height;
  if (gradients.length > 1) {
    const labelWidth = Math.max(...gradients.map((entry) => entry.textWidth));
    const barX = labelWidth + rect;
    const stack = stackCompactGradientRows(gradients.map((entry) => gradientScaleTexts(entry.row)), {
      rect, lineHeight: rowHeight, labelHeight, minLabelX: barX, maxLabelX: barX + barWidth
    });
    const [first, ...moreScales] = stack.scales.map((scale) => ({ ...scale, scaleLabelY: top + scale.scaleLabelY }));
    return {
      compact: true,
      width: barX + barWidth,
      height: stack.height,
      barWidth,
      barX,
      ...first,
      moreScales,
      compactEntries: stack.rows.map(([index, y]) => ({
        key: gradients[index].key, row: gradients[index].row, labelX: 0, labelY: top + y, barY: top + y
      })),
      singleEntries: []
    };
  }
  const entry = gradients[0];
  const title = measure(entry.row.name);
  const { barY, scaleLabelY, height } = singleGradientRowYs(title.height, rect, labelHeight);
  const { width, barX } = singleGradientBlockX(barWidth, title.width);
  const [minLabelText, maxLabelText] = gradientScaleTexts(entry.row);
  return {
    compact: false,
    width,
    height,
    barWidth,
    barX,
    minLabelText,
    maxLabelText,
    minLabelX: barX,
    maxLabelX: barX + barWidth,
    scaleLabelY: top + scaleLabelY,
    moreScales: [],
    compactEntries: [],
    singleEntries: [{ key: entry.key, row: entry.row, titleX: width / 2.0, titleY: top, barX, barY: top + barY }]
  };
};

/**
 * Python's `_build_side_block`: the ring block, then the gradient rows half a legend line below it; its size, the
 * width it reserves (`pairwiseLegendWidth`), and its lines in a vertical Legend. Null without either. `centred` (a
 * vertical Legend) centres the ring block and the gradient rows on the side block's width.
 * @param {readonly MeasuredCircularEntry[]} ringEntries
 * @param {readonly MeasuredCircularEntry[]} gradients
 * @param {(caption: string) => { width: number, height: number }} measure
 * @param {number} rect
 * @param {boolean} centred
 */
const circularSideBlock = (ringEntries, gradients, measure, rect, centred) => {
  const lineMargin = LEGEND_LINE_HEIGHT_RATIO * rect;
  const xMargin = LEGEND_TEXT_OFFSET_RATIO * rect;
  const builtRings = circularRingLayout(ringEntries, measure, rect, centred);
  const rowsTop = builtRings ? builtRings.height + (lineMargin / 2.0) : 0.0;
  const builtRows = circularGradientLayout(gradients, measure, rect, rowsTop);
  if (!builtRings && !builtRows) return null;
  const width = Math.max(builtRings ? builtRings.width : 0.0, builtRows ? builtRows.width : 0.0);
  const rings = builtRings && centred
    ? ringBlockAt(builtRings, builtRings.namesX + ((width - builtRings.width) / 2), builtRings.barX + ((width - builtRings.width) / 2))
    : builtRings;
  const rows = builtRows && centred ? shiftedGradientRows(builtRows, (width - builtRows.width) / 2) : builtRows;
  const barWidth = GRADIENT_BAR_WIDTH_RATIO * rect;
  // One gradient reserves its block, title included (OV-1611).
  const gradientReserved = gradients.length === 0 ? 0.0 : gradients.length > 1
    ? barWidth + (Math.max(...gradients.map((entry) => entry.textWidth)) + xMargin)
    : singleGradientBlockX(barWidth, gradients[0].textWidth).width;
  // the ring block's lines; the rows and one scale line per group, or a title, its bar and its scale line
  const lines = (rings ? circularRingLines(rings) : 0)
    + (rows ? gradients.length + (rows.compact ? 1 + rows.moreScales.length : 2) : 0);
  return {
    rings,
    rows,
    width,
    height: rows ? rowsTop + rows.height : /** @type {CircularRingLayout} */ (rings).height,
    reservedWidth: Math.max(rings ? rings.width : 0.0, gradientReserved),
    lines
  };
};

/**
 * Python's Circular Legend layout (`build_circular_legend_layout`).
 * @param {readonly LegendLayoutRow[]} rows
 * @param {LegendLayoutOptions} options
 * @param {LegendFontMetrics} metrics
 * @returns {CircularLegendLayout}
 */
export const buildCircularLegendLayout = (rows, options, metrics) => {
  const rect = options.colorRectSize;
  const canvasWidth = Number(options.wrapWidth);
  const lineMargin = LEGEND_LINE_HEIGHT_RATIO * rect;
  const xMargin = LEGEND_TEXT_OFFSET_RATIO * rect;
  const measure = measurer(metrics, options);
  /** @type {MeasuredCircularEntry[]} */
  const solids = [];
  /** @type {MeasuredCircularEntry[]} */
  const gradients = [];
  /** @type {MeasuredCircularEntry[]} */
  const ringEntries = [];
  rows.forEach((row) => {
    if (row.type !== 'solid' && row.type !== 'gradient' && row.type !== 'ring') return;
    const textWidth = measure(row.name).width;
    const measured = { row, key: row.key, textWidth, entryWidth: textWidth + (2 * xMargin) };
    ({ solid: solids, gradient: gradients, ring: ringEntries })[row.type].push(measured);
  });
  // The block beside or below the solid rows: the ring block, then the gradient rows below it.
  const gradient = circularSideBlock(ringEntries, gradients, measure, rect, !HORIZONTAL_SIDES.has(options.side));
  const pairwiseLegendWidth = gradient ? gradient.reservedWidth : 0.0;
  const base = {
    pairwiseLegendWidth, lineMargin, xMargin, gradient: gradient ? gradient.rows : null,
    rings: gradient ? gradient.rings : null
  };

  if (HORIZONTAL_SIDES.has(options.side)) {
    let width = 0.0;
    const desiredSolid = pythonFloatSum(solids.map((entry) => entry.entryWidth)) + (solids.length ? 2 * xMargin : 0.0);
    let desired = desiredSolid;
    if (gradient) desired += Math.max(pairwiseLegendWidth, gradient.width);
    if (desired > 0) {
      let minWidth = solids.length ? Math.max(...solids.map((entry) => entry.entryWidth + (2 * xMargin))) : 0.0;
      if (gradient) {
        minWidth += Math.max(pairwiseLegendWidth, gradient.width);
        if (solids.length) minWidth += xMargin;
      }
      if (minWidth <= 0) minWidth = rect;
      width = Math.max(minWidth, Math.min(desired, canvasWidth));
    }
    let wrapWidth = width;
    if (gradient) wrapWidth = Math.max(rect, wrapWidth - pairwiseLegendWidth - xMargin);
    if (wrapWidth <= 0) wrapWidth = Infinity;
    /** @type {MeasuredCircularEntry[][]} */
    const rowsOfEntries = [];
    if (solids.length) {
      /** @type {MeasuredCircularEntry[]} */
      let current = [];
      let currentWidth = 0.0;
      const limit = wrapWidth <= 0 ? Infinity : wrapWidth;
      for (const entry of solids) {
        if (Number.isFinite(limit) && current.length && ((currentWidth + xMargin + entry.entryWidth) > limit)) {
          rowsOfEntries.push(current);
          current = [];
          currentWidth = 0.0;
        }
        current.push(entry);
        currentWidth += entry.entryWidth;
      }
      if (current.length) rowsOfEntries.push(current);
    }
    const featureHeight = rowsOfEntries.length ? rect + ((rowsOfEntries.length - 1) * lineMargin) : 0.0;
    const gradientHeight = gradient ? gradient.height : 0.0;
    const featureYOffset = Math.max(0.0, (gradientHeight - featureHeight) / 2.0);
    /** @type {LegendEntryLayout[]} */
    const entries = [];
    rowsOfEntries.forEach((rowEntries, rowIndex) => {
      const rowY = gradient ? featureYOffset + (rect / 2.0) + (rowIndex * lineMargin) : rowIndex * lineMargin;
      const rowWidth = pythonFloatSum(rowEntries.map((entry) => entry.entryWidth));
      const rowStartX = Number.isFinite(wrapWidth) ? xMargin + Math.max(0.0, (wrapWidth - rowWidth) * 0.5) : xMargin;
      let currentX = rowStartX;
      for (const entry of rowEntries) {
        entries.push({ key: entry.key, row: entry.row, rectX: currentX - xMargin, rectY: rowY, textX: currentX, textY: rowY });
        currentX += entry.entryWidth;
      }
    });
    const numLines = (solids.length || gradient) ? Math.max(1, rowsOfEntries.length) : 0;
    const numItemsPerLine = rowsOfEntries.reduce((most, rowEntries) => Math.max(most, rowEntries.length), 0);
    const featureWidth = Number.isFinite(wrapWidth) ? wrapWidth : width;
    let gradientX = 0.0;
    let gradientY = 0.0;
    let height = featureHeight;
    if (gradient) {
      gradientY = Math.max(0.0, (featureHeight - gradient.height) / 2.0);
      // Without feature rows the gradient block is the whole Legend (OV-1612).
      gradientX = Math.max(solids.length ? featureWidth + xMargin : 0.0, width - gradient.width);
      const contentBottom = Math.max(
        entries.length ? Math.max(...entries.map((entry) => entry.rectY)) + rect / 2.0 : 0.0,
        gradientY + gradient.height
      );
      height = contentBottom + (rect / 2.0);
    }
    return {
      ...base, horizontal: true, width, height, featureWidth, featureHeight, numLines,
      numColumns: numItemsPerLine + (gradient ? 1 : 0), numItemsPerLine, entries, gradientX, gradientY
    };
  }

  const featureBlockWidth = solids.length ? Math.max(...solids.map((entry) => xMargin + entry.textWidth)) : 0.0;
  const width = Math.max(featureBlockWidth, pairwiseLegendWidth, gradient ? gradient.width : 0.0);
  // With a side block, every block of a vertical Legend is centred on one axis (OV-2835): the feature rows here, the
  // side block's blocks on its own width, and the side block on the Legend's.
  const alignmentWidth = Math.max(width, featureBlockWidth, gradient ? gradient.width : 0.0);
  const featureX = gradient && solids.length ? (alignmentWidth - featureBlockWidth) / 2.0 : 0.0;
  const entries = solids.map((entry, index) => ({
    key: entry.key, row: entry.row,
    rectX: featureX, rectY: index * lineMargin, textX: featureX + xMargin, textY: index * lineMargin
  }));
  const featureHeight = solids.length ? rect + ((solids.length - 1) * lineMargin) : 0.0;
  let gradientX = 0.0;
  let gradientY = 0.0;
  let height = featureHeight;
  if (gradient) {
    gradientX = (alignmentWidth - gradient.width) / 2.0;
    gradientY = solids.length * lineMargin + (solids.length ? lineMargin * 0.5 : 0.0);
    height = Math.max(featureHeight, gradientY + gradient.height) + (rect / 2.0);
  }
  const numLines = solids.length + (gradient ? gradient.lines : 0);
  return {
    ...base, horizontal: false, width, height, featureWidth: featureBlockWidth, featureHeight, numLines,
    numColumns: 1, numItemsPerLine: solids.length ? 1 : 0, entries, gradientX, gradientY
  };
};

/**
 * The Circular Legend's local bounds (`_circular_legend_local_bounds`).
 * @param {CircularLegendLayout} layout
 * @param {number} colorRectSize
 * @returns {LayoutBox}
 */
export const circularLegendLocalBounds = (layout, colorRectSize) => {
  const rect = colorRectSize;
  const boxes = [layoutBox(0.0, -0.5 * rect, layout.width, layout.height - (0.5 * rect))];
  for (const entry of layout.entries) {
    boxes.push(expandedBox(
      layoutBox(entry.rectX, entry.rectY - (0.5 * rect), entry.rectX + rect, entry.rectY + (0.5 * rect)),
      halfStrokeWidth(entry.row)
    ));
  }
  const rings = layout.rings;
  if (rings) {
    // Each ring's own ramp (colors that differ), or the one band (one color).
    const x = layout.gradientX + rings.barX;
    const y = layout.gradientY;
    const barYs = rings.bandY === null ? rings.rows.map((row) => row.y) : [rings.bandY];
    for (const barY of barYs) {
      boxes.push(layoutBox(x, y + barY - (0.5 * rect), x + rings.barWidth, y + barY + (0.5 * rect)));
    }
  }
  const gradient = layout.gradient;
  if (gradient) {
    for (const entry of [...gradient.compactEntries, ...gradient.singleEntries]) {
      boxes.push(expandedBox(layoutBox(
        layout.gradientX + gradient.barX,
        layout.gradientY + entry.barY - (0.5 * rect),
        layout.gradientX + gradient.barX + gradient.barWidth,
        layout.gradientY + entry.barY + (0.5 * rect)
      ), halfStrokeWidth(entry.row)));
    }
  }
  return unionBoxes(boxes);
};

// ---- composition (gbdraw/layout/composition.py) ----

/**
 * A request's canvas padding, px per side (`canvas.padding`; metadata `spacing.canvasPadding`).
 * @typedef {object} CompositionCanvasPaddingPx
 * @property {number} top
 * @property {number} right
 * @property {number} bottom
 * @property {number} left
 */

/**
 * @typedef {object} CompositionSpacingPx
 * @property {number} edgePaddingPx
 * @property {number} dockGapPx
 * @property {number} titleGapPx
 * @property {number} stackGapPx
 * @property {number} overlayClearancePx
 * @property {CompositionCanvasPaddingPx} [canvasPadding] Room outside the edge padding; absent: none.
 */

/**
 * @typedef {object} CompositionOverlayPolicy
 * @property {readonly string[]} candidateScoreOrder
 * @property {readonly string[]} canvasGrowthCandidateOrder
 * @property {readonly string[]} canvasGrowthScoreOrder
 * @property {number} quadrantBoundaryRatio
 */

/**
 * @typedef {object} CompositionPlanRequest
 * @property {LayoutBox} primary
 * @property {LayoutBox | null} [legend]
 * @property {LayoutBox | null} [title]
 * @property {string} [legendSide]
 * @property {string} [titleSide]
 * @property {readonly LayoutBox[]} [overlayObstacles] In the primary item's coordinates.
 * @property {CompositionSpacingPx} spacing
 * @property {CompositionOverlayPolicy} overlayPolicy
 * @property {RequestedCanvas | null} [requestedCanvas] The canvas a figure size asked for; null for Auto.
 */

/**
 * The canvas sides a requested figure size asks for, in px (Python's `CompositionRequest.requested_width_px` and
 * `requested_height_px`); a side that is null is Auto, and at least one side is set.
 * @typedef {{ widthPx: number | null, heightPx: number | null }} RequestedCanvas
 */

/** @typedef {{ role: string, dx: number, dy: number, local: LayoutBox, bounds: LayoutBox }} WorkingPlacement */

/**
 * @typedef {object} CompositionPlanResult
 * @property {LayoutBox} canvas From (0, 0).
 * @property {Array<{ role: string, translation: [number, number], finalBounds: LayoutBox }>} placements
 * @property {LayoutBox[]} overlayObstacles
 * @property {number[]} overlayConflictIndices
 * @property {string | null} overlayResolution `anchored`, `shifted`, `canvas_growth`, or null.
 */

/** @type {(role: string, local: LayoutBox, minX: number, minY: number) => WorkingPlacement} */
const alignMin = (role, local, minX, minY) => {
  const dx = minX - local.minX;
  const dy = minY - local.minY;
  return { role, dx, dy, local, bounds: translatedBox(local, dx, dy) };
};

/** @type {(box: LayoutBox, other: LayoutBox, clearance?: number) => boolean} */
const boxesIntersect = (box, other, clearance = 0.0) => (
  box.minX < other.maxX + clearance
  && box.maxX > other.minX - clearance
  && box.minY < other.maxY + clearance
  && box.maxY > other.minY - clearance
);

/** @param {readonly number[]} left @param {readonly number[]} right */
const compareTuples = (left, right) => {
  for (let index = 0; index < left.length; index += 1) {
    if (left[index] < right[index]) return -1;
    if (left[index] > right[index]) return 1;
  }
  return 0;
};

/** @type {(primaryMin: number, primaryMax: number, itemSize: number, nearMin: boolean, ratio: number) => [number, number] | null} */
const overlayAxisRange = (primaryMin, primaryMax, itemSize, nearMin, ratio) => {
  let minimum = primaryMin;
  let maximum = primaryMax - itemSize;
  const midpointStart = minimum + (ratio * (maximum - minimum));
  if (nearMin) maximum = Math.min(maximum, midpointStart);
  else minimum = Math.max(minimum, midpointStart);
  return minimum > maximum ? null : [minimum, maximum];
};

const float64 = new Float64Array(1);
const float64Bits = new BigUint64Array(float64.buffer);
/**
 * Python's `math.nextafter(value, direction * inf)` for a finite value: the next double toward `direction`.
 * @type {(value: number, direction: 1 | -1) => number}
 */
const nextDouble = (value, direction) => {
  if (value === 0) return direction * Number.MIN_VALUE;
  float64[0] = value;
  float64Bits[0] += (value > 0) === (direction > 0) ? 1n : -1n;
  return float64[0];
};

/**
 * Python's `_overlay_outward_value`: the minimum edge of a Legend just outward of `limit` on one axis, stepped
 * outward until its edge facing `limit`, computed as `alignMin` computes it, does not cross `limit` (OV-4183).
 * @type {(limit: number, localMin: number, localMax: number, nearMin: boolean) => number}
 */
const overlayOutwardValue = (limit, localMin, localMax, nearMin) => {
  if (nearMin) {
    let value = limit - (localMax - localMin);
    while (localMax + (value - localMin) > limit) value = nextDouble(value, -1);
    return value;
  }
  let value = limit;
  while (localMin + (value - localMin) < limit) value = nextDouble(value, 1);
  return value;
};

/** @type {(range: [number, number], itemSize: number, obstacles: readonly LayoutBox[], clearance: number, axis: 'x' | 'y', fixed?: readonly number[]) => number[]} */
const overlayAxisValues = ([minimum, maximum], itemSize, obstacles, clearance, axis, fixed = []) => {
  const values = new Set([minimum, maximum, ...fixed]);
  obstacles.forEach((obstacle) => {
    if (axis === 'x') {
      values.add(obstacle.minX - clearance - itemSize);
      values.add(obstacle.maxX + clearance);
    } else {
      values.add(obstacle.minY - clearance - itemSize);
      values.add(obstacle.maxY + clearance);
    }
  });
  return [...values].filter((value) => minimum <= value && value <= maximum).sort((a, b) => a - b);
};

/**
 * Python's `_overlay_outward_axis_values`: a corner Legend's candidate minimum edges on one axis, from its quadrant
 * (or its corner) outward, and the value where it clears every obstacle.
 * @type {(quadrant: [number, number] | null, anchor: number, primaryMin: number, primaryMax: number, localMin: number, localMax: number, nearMin: boolean, obstacles: readonly LayoutBox[], clearance: number, axis: 'x' | 'y') => { values: number[], clear: number }}
 */
const overlayOutwardAxisValues = (quadrant, anchor, primaryMin, primaryMax, localMin, localMax, nearMin, obstacles,
  clearance, axis) => {
  const size = localMax - localMin;
  const edges = obstacles.map((obstacle) => (axis === 'x'
    ? (nearMin ? obstacle.minX : obstacle.maxX)
    : (nearMin ? obstacle.minY : obstacle.maxY)));
  if (nearMin) {
    const beside = primaryMin - clearance - size;
    const clear = overlayOutwardValue(
      (edges.length ? edges.reduce((a, b) => Math.min(a, b)) : primaryMin) - clearance, localMin, localMax, true
    );
    const range = /** @type {[number, number]} */ ([Math.min(beside, clear), quadrant ? quadrant[1] : anchor]);
    return { values: overlayAxisValues(range, size, obstacles, clearance, axis, [anchor, beside, clear]), clear };
  }
  const beside = primaryMax + clearance;
  const clear = overlayOutwardValue(
    (edges.length ? edges.reduce((a, b) => Math.max(a, b)) : primaryMax) + clearance, localMin, localMax, false
  );
  const range = /** @type {[number, number]} */ ([quadrant ? quadrant[0] : anchor, Math.max(beside, clear)]);
  return { values: overlayAxisValues(range, size, obstacles, clearance, axis, [anchor, beside, clear]), clear };
};

/**
 * Python's `_overlay_free_search`: the first of a Legend's candidate minimum corners whose bounds clear every obstacle,
 * or null; boxesIntersect, with the obstacles that overlap a candidate's columns listed once per column.
 * @type {(legend: LayoutBox, obstacles: readonly LayoutBox[], clearance: number) => (coordinates: ReadonlyArray<{ x: number, y: number }>) => { x: number, y: number } | null}
 */
const overlayFreeSearch = (legend, obstacles, clearance) => {
  /** @type {Map<number, Array<[number, number]>>} */
  const columnObstacles = new Map();
  return (coordinates) => {
    for (const coordinate of coordinates) {
      let column = columnObstacles.get(coordinate.x);
      if (!column) {
        const dx = coordinate.x - legend.minX;
        const leftEdge = legend.minX + dx;
        const rightEdge = legend.maxX + dx;
        column = obstacles
          .filter((obstacle) => leftEdge < obstacle.maxX + clearance && rightEdge > obstacle.minX - clearance)
          .map((obstacle) => /** @type {[number, number]} */ ([obstacle.maxY + clearance, obstacle.minY - clearance]));
        columnObstacles.set(coordinate.x, column);
      }
      const dy = coordinate.y - legend.minY;
      const topEdge = legend.minY + dy;
      const bottomEdge = legend.maxY + dy;
      if (!column.some(([bottomLimit, topLimit]) => topEdge < bottomLimit && bottomEdge > topLimit)) return coordinate;
    }
    return null;
  };
};

/**
 * Python's `_overlay_quadrant_terms`: a corner Legend's candidate minimum edges in its quadrant on one axis, each with
 * its distance from the corner and its near-edge order.
 * @type {(quadrant: [number, number] | null, size: number, axis: 'x' | 'y', anchorValue: number, nearMin: boolean, obstacles: readonly LayoutBox[], clearance: number) => Map<number, [number, number]>}
 */
const overlayQuadrantTerms = (quadrant, size, axis, anchorValue, nearMin, obstacles, clearance) => new Map(
  quadrant
    ? overlayAxisValues(quadrant, size, obstacles, clearance, axis)
      .map((value) => [value, [Math.abs(value - anchorValue), nearMin ? value : -value]])
    : []
);

/**
 * Python's `_place_overlay_legend`: the corner, else the nearest free spot in the quadrant by distance from the
 * corner, else, outward of the quadrant, where the canvas grows least (OV-3905).
 * @param {LayoutBox} primary
 * @param {LayoutBox} legend
 * @param {string} side
 * @param {readonly LayoutBox[]} obstacles
 * @param {CompositionSpacingPx} spacing
 * @param {CompositionOverlayPolicy} policy
 * @returns {{ placement: WorkingPlacement, conflicts: number[], resolution: string }}
 */
const placeOverlayLegend = (primary, legend, side, obstacles, spacing, policy) => {
  const clearance = spacing.overlayClearancePx;
  const left = side === 'upper_left' || side === 'lower_left';
  const upper = side === 'upper_left' || side === 'upper_right';
  const width = boxWidth(legend);
  const height = boxHeight(legend);
  const anchorX = left ? primary.minX : primary.maxX - width;
  const anchorY = upper ? primary.minY : primary.maxY - height;
  const anchor = alignMin('legend', legend, anchorX, anchorY);
  const initialConflicts = obstacles
    .map((obstacle, index) => (boxesIntersect(anchor.bounds, obstacle, clearance) ? index : -1))
    .filter((index) => index >= 0);
  const xQuadrant = overlayAxisRange(primary.minX, primary.maxX, width, left, policy.quadrantBoundaryRatio);
  const yQuadrant = overlayAxisRange(primary.minY, primary.maxY, height, upper, policy.quadrantBoundaryRatio);
  if (xQuadrant && yQuadrant && initialConflicts.length === 0) {
    return { placement: anchor, conflicts: [], resolution: 'anchored' };
  }

  const firstFree = overlayFreeSearch(legend, obstacles, clearance);
  /** @type {(metrics: Record<string, number>) => number[]} */
  const candidateScore = (metrics) => policy.candidateScoreOrder.map((name) => metrics[name]);

  const xNear = overlayQuadrantTerms(xQuadrant, width, 'x', anchorX, left, obstacles, clearance);
  const yNear = overlayQuadrantTerms(yQuadrant, height, 'y', anchorY, upper, obstacles, clearance);
  if (xQuadrant && yQuadrant) {
    /** @type {Array<{ x: number, y: number, key: number[] }>} */
    const inside = [];
    xNear.forEach(([xDistance, nearEdgeX], x) => yNear.forEach(([yDistance, nearEdgeY], y) => inside.push({
      x,
      y,
      key: candidateScore({
        totalAnchorDistance: xDistance + yDistance,
        xAnchorDistance: xDistance,
        yAnchorDistance: yDistance,
        nearEdgeX,
        nearEdgeY
      })
    })));
    const found = firstFree(inside.sort((a, b) => compareTuples(a.key, b.key)));
    if (found) {
      return { placement: alignMin('legend', legend, found.x, found.y), conflicts: initialConflicts, resolution: 'shifted' };
    }
  }

  const xOutward = overlayOutwardAxisValues(xQuadrant, anchorX, primary.minX, primary.maxX, legend.minX, legend.maxX,
    left, obstacles, clearance, 'x');
  const yOutward = overlayOutwardAxisValues(yQuadrant, anchorY, primary.minY, primary.maxY, legend.minY, legend.maxY,
    upper, obstacles, clearance, 'y');
  /**
   * The primary's extent once the Legend joins it (unchanged inside the quadrant), and the distance from the corner.
   * @type {(value: number, size: number, low: number, high: number, near: Map<number, [number, number]>, anchorValue: number, nearMin: boolean) => [number, number, number]}
   */
  const axisTerms = (value, size, low, high, near, anchorValue, nearMin) => {
    const inQuadrant = near.get(value);
    return inQuadrant
      ? [high - low, ...inQuadrant]
      : [Math.max(high, value + size) - Math.min(low, value), Math.abs(value - anchorValue), nearMin ? value : -value];
  };
  const primaryWidth = boxWidth(primary);
  const primaryHeight = boxHeight(primary);
  const growthOrder = policy.canvasGrowthCandidateOrder;
  // The side the canvas grows on, in the policy's order; both last.
  const growthSide = {
    horizontal: growthOrder.indexOf('horizontal'),
    vertical: growthOrder.indexOf('vertical'),
    both: growthOrder.length
  };
  const yTerms = yOutward.values.map((y) => ({ y, terms: axisTerms(y, height, primary.minY, primary.maxY, yNear, anchorY, upper) }));
  /** @type {Array<{ x: number, y: number, key: number[] }>} */
  const outward = [];
  xOutward.values.forEach((x) => {
    const [unionWidth, xDistance, nearEdgeX] = axisTerms(x, width, primary.minX, primary.maxX, xNear, anchorX, left);
    const growsX = unionWidth > primaryWidth;
    yTerms.forEach(({ y, terms: [unionHeight, yDistance, nearEdgeY] }) => {
      // The quadrant's candidates were tried above.
      if (xNear.has(x) && yNear.has(y)) return;
      const growsY = unionHeight > primaryHeight;
      /** @type {Record<string, number>} */
      const growth = {
        addedArea: (unionWidth * unionHeight) - (primaryWidth * primaryHeight),
        addedExtent: (unionWidth - primaryWidth) + (unionHeight - primaryHeight),
        candidateOrder: growsX && growsY ? growthSide.both
          : growsX ? growthSide.horizontal
            : growsY ? growthSide.vertical : -1
      };
      outward.push({
        x,
        y,
        key: [
          ...policy.canvasGrowthScoreOrder.map((name) => growth[name]),
          ...candidateScore({
            totalAnchorDistance: xDistance + yDistance,
            xAnchorDistance: xDistance,
            yAnchorDistance: yDistance,
            nearEdgeX,
            nearEdgeY
          })
        ]
      });
    });
  });
  // The outward column clears every obstacle by construction, so the search always finds a candidate; naming the
  // column spares the function an error path (OV-4183).
  const found = firstFree(outward.sort((a, b) => compareTuples(a.key, b.key))) ?? { x: xOutward.clear, y: anchorY };
  return { placement: alignMin('legend', legend, found.x, found.y), conflicts: initialConflicts, resolution: 'canvas_growth' };
};

/**
 * @param {LayoutBox} primary
 * @param {LayoutBox} title
 * @param {string} side
 * @param {CompositionSpacingPx} spacing
 * @param {WorkingPlacement | null} legend
 * @returns {WorkingPlacement}
 */
const placeTitle = (primary, title, side, spacing, legend) => {
  const centerX = 0.5 * (primary.minX + primary.maxX);
  const centerY = 0.5 * (primary.minY + primary.maxY);
  if (side === 'center') {
    return alignMin('title', title, centerX - (0.5 * boxWidth(title)), centerY - (0.5 * boxHeight(title)));
  }
  const titleMinX = centerX - (0.5 * boxWidth(title));
  let result;
  if (side === 'top') {
    result = alignMin('title', title, titleMinX, primary.minY - spacing.titleGapPx - boxHeight(title));
  } else if (side === 'bottom') {
    result = alignMin('title', title, titleMinX, primary.maxY + spacing.titleGapPx);
  } else {
    throw new Error(`Unsupported title placement ${JSON.stringify(side)}.`);
  }
  // Python's _place_title: a Legend the title meets, whatever its placement,
  // stays nearest the primary and the title takes the outer lane.
  if (legend && boxesIntersect(result.bounds, legend.bounds)) {
    result = alignMin(
      'title',
      title,
      titleMinX,
      side === 'top'
        ? legend.bounds.minY - spacing.stackGapPx - boxHeight(title)
        : legend.bounds.maxY + spacing.stackGapPx
    );
  }
  return result;
};

/** @param {LayoutBox | null | undefined} box */
const isEmptyBox = (box) => !box || boxWidth(box) <= 0.0 || boxHeight(box) <= 0.0;

/**
 * Python's `plan_composition`: dock or overlay the Legend, place the title,
 * pad the union (the edge padding, then the canvas padding of each side), and
 * move everything to start at (0, 0). A requested canvas side larger than the
 * padded content is the canvas side, with the content centred in it.
 * @param {CompositionPlanRequest} request
 * @returns {CompositionPlanResult}
 */
export const planLegendComposition = ({
  primary,
  legend = null,
  title = null,
  legendSide = 'none',
  titleSide = 'none',
  overlayObstacles = [],
  spacing,
  overlayPolicy,
  requestedCanvas = null
}) => {
  if (isEmptyBox(primary)) throw new Error('Primary bounds must have positive width and height.');
  /** @type {WorkingPlacement[]} */
  const working = [{ role: 'primary', dx: 0.0, dy: 0.0, local: primary, bounds: translatedBox(primary, 0.0, 0.0) }];
  /** @type {WorkingPlacement | null} */
  let legendPlacement = null;
  /** @type {number[]} */
  let overlayConflictIndices = [];
  /** @type {string | null} */
  let overlayResolution = null;
  if (legend && !isEmptyBox(legend) && legendSide !== 'none') {
    const primaryBounds = working[0].bounds;
    if (DOCK_SIDES.has(legendSide)) {
      const gap = spacing.dockGapPx;
      if (legendSide === 'left') {
        legendPlacement = alignMin('legend', legend, primaryBounds.minX - gap - boxWidth(legend),
          0.5 * (primaryBounds.minY + primaryBounds.maxY - boxHeight(legend)));
      } else if (legendSide === 'right') {
        legendPlacement = alignMin('legend', legend, primaryBounds.maxX + gap,
          0.5 * (primaryBounds.minY + primaryBounds.maxY - boxHeight(legend)));
      } else if (legendSide === 'top') {
        legendPlacement = alignMin('legend', legend, 0.5 * (primaryBounds.minX + primaryBounds.maxX - boxWidth(legend)),
          primaryBounds.minY - gap - boxHeight(legend));
      } else {
        legendPlacement = alignMin('legend', legend, 0.5 * (primaryBounds.minX + primaryBounds.maxX - boxWidth(legend)),
          primaryBounds.maxY + gap);
      }
    } else if (OVERLAY_SIDES.has(legendSide)) {
      const overlay = placeOverlayLegend(primaryBounds, legend, legendSide, overlayObstacles, spacing, overlayPolicy);
      legendPlacement = overlay.placement;
      overlayConflictIndices = overlay.conflicts;
      overlayResolution = overlay.resolution;
    } else {
      throw new Error(`Unsupported legend placement ${JSON.stringify(legendSide)}.`);
    }
    working.push(legendPlacement);
  }
  if (title && !isEmptyBox(title) && titleSide !== 'none') {
    working.push(placeTitle(working[0].bounds, title, titleSide, spacing, legendPlacement));
  }
  const edgePadded = expandedBox(unionBoxes(working.map((placement) => placement.bounds)), spacing.edgePaddingPx);
  const { top, right, bottom, left } = spacing.canvasPadding ?? { top: 0.0, right: 0.0, bottom: 0.0, left: 0.0 };
  const padded = layoutBox(edgePadded.minX - left, edgePadded.minY - top, edgePadded.maxX + right, edgePadded.maxY + bottom);
  const canvasWidth = Math.max(boxWidth(padded), requestedCanvas?.widthPx ?? 0.0);
  const canvasHeight = Math.max(boxHeight(padded), requestedCanvas?.heightPx ?? 0.0);
  // Room a requested canvas leaves around the padded content is shared equally by both sides.
  const outerDx = 0.5 * (canvasWidth - boxWidth(padded)) - padded.minX;
  const outerDy = 0.5 * (canvasHeight - boxHeight(padded)) - padded.minY;
  return {
    canvas: layoutBox(0.0, 0.0, canvasWidth, canvasHeight),
    placements: working.map((placement) => ({
      role: placement.role,
      translation: /** @type {[number, number]} */ ([placement.dx + outerDx, placement.dy + outerDy]),
      finalBounds: translatedBox(placement.bounds, outerDx, outerDy)
    })),
    overlayObstacles: overlayObstacles.map((obstacle) => translatedBox(obstacle, outerDx, outerDy)),
    overlayConflictIndices,
    overlayResolution
  };
};
