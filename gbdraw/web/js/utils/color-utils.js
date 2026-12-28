// @ts-check
import { namedColorHex } from './named-colors.js';
import { t } from './i18n.js';
import {
  DECIMAL_DIGIT_ZEROS, FALLBACK_TYPE_COLOR, PALETTE_NAME_ALIASES, PYTHON_SPACE_PATTERN, TYPE_COLOR_VALUE,
} from '../contracts/schema.generated.js';
import { PYTHON_SPACES, pythonStrip } from './python-spaces.js';
import { normalizeTsvCell } from './tsv-cell.js';
/**
 * @param {string} hex
 * @returns {{ r: number, g: number, b: number }}
 */
export const hexToRgb = (hex) => {
  const result = /^#?([a-f\d]{2})([a-f\d]{2})([a-f\d]{2})$/i.exec(hex);
  return result
    ? {
        r: parseInt(result[1], 16),
        g: parseInt(result[2], 16),
        b: parseInt(result[3], 16)
      }
    : { r: 128, g: 128, b: 128 };
};

export const COLLINEAR_ORIENTATION_COLOR_KEYS = Object.freeze({
  plus: 'collinear_block_plus',
  minus: 'collinear_block_minus'
});

export const COLLINEAR_ORIENTATION_MIN_COLOR_KEYS = Object.freeze({
  plus: 'collinear_block_plus_min',
  minus: 'collinear_block_minus_min'
});

export const DEFAULT_COLLINEAR_ORIENTATION_MIN_COLORS = Object.freeze({
  plus: '#f0f1f5',
  minus: '#FFE7E7'
});

export const DEFAULT_COLLINEAR_ORIENTATION_COLORS = Object.freeze({
  plus: '#8b9cc1',
  minus: '#E15759'
});

export const DEFAULT_COMPARISON_COLORS = Object.freeze({
  pairwise_match: '#d3d3d3',
  pairwise_match_min: '#FFE7E7',
  pairwise_match_max: '#FF7272',
  collinear_block_plus_min: DEFAULT_COLLINEAR_ORIENTATION_MIN_COLORS.plus,
  collinear_block_plus: DEFAULT_COLLINEAR_ORIENTATION_COLORS.plus,
  collinear_block_minus_min: DEFAULT_COLLINEAR_ORIENTATION_MIN_COLORS.minus,
  collinear_block_minus: DEFAULT_COLLINEAR_ORIENTATION_COLORS.minus
});

export const COMPARISON_COLOR_KEYS = Object.freeze(Object.keys(DEFAULT_COMPARISON_COLORS));

/** @param {unknown} legendKey */
export const resolvePairwiseLegendGradientColorKeys = (legendKey) => {
  const normalizedKey = String(legendKey || '').trim();
  if (
    normalizedKey === 'Collinear' ||
    normalizedKey === 'Same direction' ||
    normalizedKey === 'Collinear identity'
  ) {
    return {
      minKey: COLLINEAR_ORIENTATION_MIN_COLOR_KEYS.plus,
      maxKey: COLLINEAR_ORIENTATION_COLOR_KEYS.plus
    };
  }
  if (normalizedKey === 'Inverted' || normalizedKey === 'Inverted identity') {
    return {
      minKey: COLLINEAR_ORIENTATION_MIN_COLOR_KEYS.minus,
      maxKey: COLLINEAR_ORIENTATION_COLOR_KEYS.minus
    };
  }
  return { minKey: 'pairwise_match_min', maxKey: 'pairwise_match_max' };
};

/**
 * Each channel is truncated, as Python's `int()` in `gbdraw/core/color.py`
 * does, so a colour interpolated here equals the one Generate draws (OV-2393).
 * @param {number} r
 * @param {number} g
 * @param {number} b
 * @returns {string}
 */
export const rgbToHex = (r, g, b) => {
  return (
    '#' +
    [r, g, b]
      .map((x) => {
        const hex = Math.trunc(Math.max(0, Math.min(255, x))).toString(16);
        return hex.length === 1 ? '0' + hex : hex;
      })
      .join('')
  );
};

/**
 * @param {string} color1
 * @param {string} color2
 * @param {number} factor
 * @returns {string}
 */
export const interpolateColor = (color1, color2, factor) => {
  const c1 = hexToRgb(color1);
  const c2 = hexToRgb(color2);
  return rgbToHex(
    c1.r + (c2.r - c1.r) * factor,
    c1.g + (c2.g - c1.g) * factor,
    c1.b + (c2.b - c1.b) * factor
  );
};

/**
 * @param {string} currentColor
 * @param {string} minColor
 * @param {string} maxColor
 * @returns {number}
 */
export const estimateColorFactor = (currentColor, minColor, maxColor) => {
  const current = hexToRgb(currentColor);
  const min = hexToRgb(minColor);
  const max = hexToRgb(maxColor);

  const totalDist = Math.sqrt(
    Math.pow(max.r - min.r, 2) +
      Math.pow(max.g - min.g, 2) +
      Math.pow(max.b - min.b, 2)
  );
  if (totalDist < 1) return 0.5;

  const currentDist = Math.sqrt(
    Math.pow(current.r - min.r, 2) +
      Math.pow(current.g - min.g, 2) +
      Math.pow(current.b - min.b, 2)
  );
  return Math.max(0, Math.min(1, currentDist / totalDist));
};

// The key of a paint, one for every spelling of one paint: the #rrggbb of an
// opaque color (`opaqueColorHex`: a name and its hex, any letter case, #RGB and
// #RRGGBB, an alpha digit of full alpha, an opaque rgb() or hsl()); any other
// paint, such as a color with alpha below 1, in the spelling a browser draws
// (`functionPaintSpelling`), in lower case, without the CSS whitespace around
// it. Read where a Map or a list keys colors.
/** @param {unknown} value @returns {string} */
export const paintKey = (value) => opaqueColorHex(value) ?? functionPaintSpelling(cssTrim(value)).toLowerCase();

// Whether two paints are one (`paintKey`).
/** @param {unknown} left @param {unknown} right */
export const samePaint = (left, right) => paintKey(left) === paintKey(right);

// Whether a paint paints nothing (Python's `paints_nothing`): `none` or
// `transparent` in any letter case, or a color of alpha 0 in any spelling
// (#RGBA, #RRGGBBAA, rgba(), hsla(), a slash alpha), without the CSS whitespace
// around it.
/** @param {unknown} value @returns {boolean} */
export const paintsNothing = (value) => {
  const color = cssTrim(value);
  if (/^(?:none|transparent|#[0-9a-f]{3}0|#[0-9a-f]{6}00)$/i.test(color)) return true;
  const fn = cssColorFunction(functionPaintSpelling(color));
  return fn !== null && fn.alpha !== null && cssAmount(fn.alpha, 1) <= 0;
};

// A CSS color name resolves through the table Python shares (OV-160), so
// Load, the Session split and Python agree with or without a browser; a name
// outside that table, such as a system color, stays as written (OV-272).
/**
 * @template T
 * @param {T} colorValue a non-string comes back unchanged
 * @returns {T | string}
 */
export const resolveColorToHex = (colorValue) => {
  if (!colorValue || typeof colorValue !== 'string') return colorValue;
  const trimmed = colorValue.trim();
  if (!trimmed) return trimmed;
  if (trimmed.startsWith('#')) return trimmed;
  return namedColorHex(trimmed) || trimmed;
};

// A color as a Session holds it: lowercase #rrggbb, or null for a value that
// does not resolve to one (also `none`).
/** @param {unknown} value @returns {string | null} */
export const normalizeOptionalHexColor = (value) => {
  if (value === null || value === undefined || value === '') return null;
  const resolved = resolveColorToHex(String(value).trim());
  const color = String(resolved || '').trim();
  const shortMatch = color.match(/^#([0-9a-fA-F]{3})$/);
  if (shortMatch) {
    return `#${shortMatch[1].split('').map((char) => char + char).join('').toLowerCase()}`;
  }
  return /^#[0-9a-fA-F]{6}$/.test(color) ? color.toLowerCase() : null;
};

// Specific-color table domain, shared with Python's read_color_table
// (`is_color_table_color`): `none`, `TYPE_COLOR_VALUE` (the feature's type
// color), #RGB, #RRGGBB, or a color name of the table Python uses, resolved
// to hex. Names only a browser knows are rejected as in Python (OV-271).
// Both read the value without the spaces Python's str.strip() takes around it
// (R4).
/**
 * @param {unknown} colorValue
 * @returns {string | null}
 */
export const normalizeSpecificRuleColor = (colorValue) => {
  const color = pythonStrip(String(colorValue ?? '')).toLowerCase();
  if (color === 'none' || color === TYPE_COLOR_VALUE || /^#(?:[0-9a-f]{3}|[0-9a-f]{6})$/.test(color)) return color;
  return namedColorHex(color)?.toLowerCase() || null;
};

// Whether a rule's color is the type color value (any letter case), as
// Python's `is_type_color_value` reads it.
/** @param {unknown} color @returns {boolean} */
export const isTypeColorValue = (color) => typeof color === 'string' && color.trim().toLowerCase() === TYPE_COLOR_VALUE;

// Default colors (-d) domain, shared with Python's is_user_color minus
// svgwrite's other paint values (OV-272, OV-302): `none` or `transparent`, a
// color name of the shared table resolved to hex, #RGB, #RGBA, #RRGGBB,
// #RRGGBBAA, or rgb()/rgba()/hsl()/hsla() that `_is_css_color_function`
// reads, both as written without the spaces Python's str.strip() takes around
// them (R4). Anything else is null.
// The decimal digits Python's check takes (DECIMAL_DIGIT_ZEROS, generated from
// gbdraw/io/colors.py): ten in a row, 0 to 9, from each zero, whatever Unicode
// version the engine knows.
const DIGIT = `[${DECIMAL_DIGIT_ZEROS.map((zero) => `\\u{${zero.toString(16)}}-\\u{${(zero + 9).toString(16)}}`).join('')}]`;
// A number as Python's float() reads it after its digits become ASCII digits,
// which the domain takes (the digits of any script, a "." with no digit after
// it), and a CSS number token (CSS Syntax 3, 4.3.12), which a browser reads.
const FLOAT_NUMBER = String.raw`[+-]?(?:${DIGIT}+(?:\.${DIGIT}*)?|\.${DIGIT}+)(?:[eE][+-]?${DIGIT}+)?`;
const CSS_NUMBER = String.raw`[+-]?(?:[0-9]+(?:\.[0-9]+)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?`;
const HUE_UNITS = '(?:deg|grad|rad|turn)?';
const FLOAT_NUMBER_OR_PERCENT = new RegExp(`^${FLOAT_NUMBER}%?$`, 'u');
const FLOAT_HUE = new RegExp(`^${FLOAT_NUMBER}${HUE_UNITS}$`, 'iu');
const CSS_NUMBER_OR_PERCENT = new RegExp(`^${CSS_NUMBER}%?$`);
const CSS_HUE = new RegExp(`^${CSS_NUMBER}${HUE_UNITS}$`, 'i');
/**
 * A committed paint read with the Default colors domain (D-41): '' when it is
 * unset, its color, or null when it names no color. The live projection
 * refuses such a paint, and Load drops it before (RL-D): one predicate.
 * @param {unknown} value
 * @returns {string | null}
 */
export const readCommittedPaint = (value) => {
  const raw = String(value ?? '').trim();
  return raw ? normalizeDefaultColor(raw) : '';
};

/**
 * @param {unknown} colorValue
 * @returns {string | null}
 */
export const normalizeDefaultColor = (colorValue) => {
  const color = pythonStrip(String(colorValue ?? ''));
  const keyword = color.toLowerCase();
  if (keyword === 'none' || keyword === 'transparent') return keyword;
  if (/^#(?:[0-9a-f]{3,4}|[0-9a-f]{6}|[0-9a-f]{8})$/i.test(color)) return color;
  return cssColorFunction(color)?.drawn ? color : namedColorHex(color) || null;
};

// CSS whitespace (CSS Syntax 3, 4.2): JavaScript's trim() and \s also take
// U+00A0, U+3000 and other spaces, around which a browser draws nothing.
const CSS_SPACE = '[ \\t\\n\\r\\f]';
const CSS_TRIM = new RegExp(`^${CSS_SPACE}+|${CSS_SPACE}+$`, 'g');
/** A value without the CSS whitespace around it. @param {unknown} value */
export const cssTrim = (value) => String(value ?? '').replace(CSS_TRIM, '');
// Of the spaces Python's str.strip() and str.split() take (R4, utils/python-spaces.js),
// those that are not CSS whitespace, and those that no XML document holds: a
// value with one breaks the whole SVG, so no output draws it.
const NOT_CSS_SPACE = new RegExp(`(?!${CSS_SPACE})${PYTHON_SPACE_PATTERN}`);
const NOT_XML = /[\v\f\x1c-\x1f]/;
/**
 * The arguments of rgb()/rgba()/hsl()/hsla() as `_is_css_color_function`
 * reads them (three channels, the first a hue for hsl, an optional alpha),
 * whether CSS reads them as written (`css`: CSS numbers and CSS whitespace;
 * with commas, rgb() channels of one kind, all numbers or all percentages, and
 * hsl() saturation and lightness in percent), and whether some output draws
 * them (`drawn`: CSS, or CairoSVG, the PNG and PDF export, which reads rgb()
 * with three and rgba() with four comma-separated channels through Python's
 * float(); a character no XML document holds draws nothing), or null when `color` is no such function. No color name holds a
 * parenthesis.
 * @typedef {{ hsl: boolean, css: boolean, drawn: boolean, channels: string[], alpha: string | null }} CssColorFunction
 * @param {string} color trimmed
 * @returns {CssColorFunction | null}
 */
const cssColorFunction = (color) => {
  const fn = /^(rgba?|hsla?)\(([\s\S]*)\)$/i.exec(color);
  if (!fn) return null;
  const name = fn[1].toLowerCase();
  const args = pythonStrip(fn[2]);
  let channels;
  let alpha;
  const commas = args.includes(',');
  if (commas) {
    const parts = args.split(',').map(pythonStrip);
    if (args.includes('/') || (parts.length !== 3 && parts.length !== 4)) return null;
    [channels, alpha] = [parts.slice(0, 3), parts.slice(3)];
  } else {
    const slash = args.indexOf('/');
    const words = (/** @type {string} */ text) => text.split(PYTHON_SPACES).filter(Boolean);
    channels = words(slash < 0 ? args : args.slice(0, slash));
    alpha = slash < 0 ? [] : words(args.slice(slash + 1));
    if (channels.length !== 3 || (slash >= 0 && alpha.length !== 1)) return null;
  }
  const hsl = name.startsWith('hsl');
  const parts = [...channels, ...alpha];
  /** @param {RegExp} hue @param {RegExp} other */
  const reads = (hue, other) => parts.every((part, index) => (index === 0 && hsl ? hue : other).test(part));
  if (!reads(FLOAT_HUE, FLOAT_NUMBER_OR_PERCENT)) return null;
  const percent = channels.map((channel) => channel.endsWith('%'));
  const css = !NOT_CSS_SPACE.test(fn[2]) && reads(CSS_HUE, CSS_NUMBER_OR_PERCENT)
    && (!commas || (hsl ? percent[1] && percent[2] : percent.every((each) => each === percent[0])));
  const drawn = !NOT_XML.test(color) && (css || (commas && ((name === 'rgb' && parts.length === 3) || (name === 'rgba' && parts.length === 4))));
  return { hsl, css, drawn, channels, alpha: alpha[0] ?? null };
};

// Each digit (DIGIT) as its ASCII digit, as Python's check reads it.
const ASCII_DIGITS = new Map(DECIMAL_DIGIT_ZEROS.flatMap((zero) => Array.from(
  '0123456789',
  (ascii, value) => /** @type {[string, string]} */ ([String.fromCodePoint(zero + value), ascii]),
)));
/** A number as float() reads it. @param {string} text */
const floatOf = (text) => parseFloat(Array.from(text, (character) => ASCII_DIGITS.get(character) ?? character).join(''));
/** A number or percentage argument; a percentage is of `whole`. @param {string} text @param {number} whole */
const cssAmount = (text, whole) => (text.endsWith('%') ? (floatOf(text.slice(0, -1)) * whole) / 100 : floatOf(text));
// `value` within 0 and `highest`, as Python's repr() writes it without a
// trailing ".0" (`_css_number`): the shortest text that reads back, in
// scientific notation below 1e-4.
/** @param {number} value @param {number} highest */
const pythonNumber = (value, highest) => {
  const clamped = Math.min(Math.max(value, 0), highest);
  if (clamped === 0 || clamped >= 1e-4) return String(clamped);
  const [digits, exponent] = clamped.toExponential().split('e');
  return `${digits}e-${String(-Number(exponent)).padStart(2, '0')}`;
};

/**
 * `color` as Python writes a Default color into the SVG (Python's
 * `browser_color_spelling`): a value of the Default colors domain loses the
 * spaces Python's str.strip() takes around it, then is written as
 * `functionPaintSpelling` writes it; a value outside the domain stays as
 * written. The `drawn` field of tests/fixtures/default_color_domain.json pins
 * it.
 * @param {string} color
 * @returns {string}
 */
export const browserColorSpelling = (color) => {
  const text = pythonStrip(color);
  return normalizeDefaultColor(text) === null ? color : functionPaintSpelling(text);
};

/**
 * `color` as written when a browser draws it; else, for an rgb() or rgba()
 * only CairoSVG reads as written, the comma-separated rgb() or rgba() of its
 * paint, which both draw. A channel keeps its kind (number or percentage)
 * unless the kinds are mixed: then each is a number; the alpha is a number.
 * The readers that compare paints give it the value as a browser reads it, so
 * a value with other spaces around it stays a paint no browser draws.
 * @param {string} color
 * @returns {string}
 */
const functionPaintSpelling = (color) => {
  const fn = cssColorFunction(color);
  if (!fn || fn.css || !fn.drawn) return color;
  const percent = fn.channels.map((channel) => channel.endsWith('%'));
  const keep = percent.every((each) => each === percent[0]);
  const channels = fn.channels.map((channel, index) => (keep && percent[index]
    ? `${pythonNumber(floatOf(channel.slice(0, -1)), 100)}%`
    : pythonNumber(cssAmount(channel, 255), 255)));
  const alpha = fn.alpha === null ? [] : [pythonNumber(cssAmount(fn.alpha, 1), 1)];
  return `${alpha.length ? 'rgba' : 'rgb'}(${[...channels, ...alpha].join(', ')})`;
};
const HUE_DEGREES = Object.freeze({ deg: 1, grad: 0.9, rad: 180 / Math.PI, turn: 360 });

/**
 * The #rrggbb an opaque color names, as CSS computes it (OV-4038, OV-4170): a
 * name of the shared table, #RGB, #RRGGBB, #RGBA or #RRGGBBAA of full alpha, or
 * rgb()/rgba()/hsl()/hsla() of the Default colors domain whose alpha is absent
 * or 1 (100%), read in the spelling a browser is given (`functionPaintSpelling`),
 * with only CSS whitespace around it. Null for anything else; a color with
 * alpha below 1 names no #rrggbb, and a value no output draws names none: CSS
 * reads no number that ends in "." and no space but CSS whitespace, and it
 * reads commas only between rgb() channels of one kind, all numbers or all
 * percentages, and between hsl() channels whose saturation and lightness are
 * percentages; an rgb() or rgba() of such a spelling that CairoSVG reads is
 * written in one CSS reads, and an hsl() of one draws nowhere.
 * Read where colors are compared or shown in a color input; a value
 * that is saved or sent keeps its spelling (`resolveColorToHex`,
 * `normalizeOptionalHexColor`).
 * @param {unknown} value
 * @returns {string | null}
 */
export const opaqueColorHex = (value) => {
  const color = cssTrim(value);
  if (color !== color.trim()) return null;
  const fullAlpha = /^(#[0-9a-f]{3})f$|^(#[0-9a-f]{6})ff$/i.exec(color);
  const fn = fullAlpha ? null : cssColorFunction(functionPaintSpelling(color));
  if (!fn) return normalizeOptionalHexColor(fullAlpha ? fullAlpha[1] ?? fullAlpha[2] : color);
  if (!fn.css || (fn.alpha !== null && !(cssAmount(fn.alpha, 1) >= 1))) return null;
  let rgb = fn.channels.map((channel) => cssAmount(channel, 255));
  if (fn.hsl) {
    const unit = /** @type {keyof typeof HUE_DEGREES} */ (/[a-z]+$/i.exec(fn.channels[0])?.[0].toLowerCase() ?? 'deg');
    const hue = (((parseFloat(fn.channels[0]) * HUE_DEGREES[unit]) % 360) + 360) % 360;
    const [saturation, lightness] = fn.channels.slice(1).map((channel) => Math.min(1, Math.max(0, cssAmount(channel, 100) / 100)));
    const chroma = saturation * Math.min(lightness, 1 - lightness);
    rgb = [0, 8, 4].map((n) => {
      const k = (n + hue / 30) % 12;
      return 255 * (lightness - chroma * Math.max(-1, Math.min(k - 3, 9 - k, 1)));
    });
  }
  const [red, green, blue] = rgb.map((channel) => Math.round(channel));
  return rgb.every(Number.isFinite) ? rgbToHex(red, green, blue) : null;
};

/**
 * @param {unknown} colorValue
 * @returns {'auto' | 'none' | 'color'}
 */
export const colorValueMode = (colorValue) => {
  if (colorValue === null || colorValue === undefined || String(colorValue).trim() === '') {
    return 'auto';
  }
  return String(colorValue).trim().toLowerCase() === 'none' ? 'none' : 'color';
};

/**
 * @param {unknown} colorValue
 * @param {unknown} [fallback]
 * @returns {string}
 */
export const toNativeColorInputValue = (colorValue, fallback = '#000000') =>
  opaqueColorHex(colorValue) ?? opaqueColorHex(fallback) ?? '#000000';

/**
 * How a view shows a color it draws as a swatch (the Legend rows, the Legend
 * popup): the swatch fill, the value of a native color input, and the caption.
 * A color of `none` shows an empty swatch and the caption None, as the Palette
 * pane shows None (the Owner's choice, 2026-10-20), never a stale fill or a
 * black input; a color input starts at `fallback`.
 * @typedef {{ none: boolean, fill: string, picker: string, label: string }} ColorSwatchView
 * @param {unknown} color
 * @param {unknown} [fallback]
 * @returns {ColorSwatchView}
 */
export const colorSwatchView = (color, fallback = '#000000') => {
  const none = colorValueMode(color) === 'none';
  const written = String(color ?? '').trim();
  return {
    none,
    fill: none ? 'transparent' : browserColorSpelling(written),
    picker: toNativeColorInputValue(none ? null : color, fallback),
    label: none ? t('None') : written
  };
};

/**
 * @param {unknown} mode
 * @param {unknown} [currentColor]
 * @param {unknown} [fallback]
 * @returns {string | null}
 */
export const colorValueForMode = (mode, currentColor = null, fallback = '#000000') => {
  const normalizedMode = String(mode || '').trim().toLowerCase();
  if (normalizedMode === 'auto') return null;
  if (normalizedMode === 'none') return 'none';
  return toNativeColorInputValue(currentColor, fallback);
};

/**
 * @param {Record<string, string>} [colors]
 * @returns {Record<string, string>}
 */
export const normalizePaletteColors = (colors = {}) => {
  const normalized = { ...(colors || {}) };
  Object.keys(normalized).forEach((key) => {
    if (/^collinear_block_\d+$/.test(key)) delete normalized[key];
  });
  if (normalized.collinear_block_plus_max && !normalized.collinear_block_plus) {
    normalized.collinear_block_plus = normalized.collinear_block_plus_max;
  }
  Object.entries(DEFAULT_COMPARISON_COLORS).forEach(([key, value]) => {
    if (!normalized[key]) normalized[key] = value;
  });
  return normalized;
};

/**
 * The current name of the palette `name` names: a former name
 * (`PALETTE_NAME_ALIASES` of gbdraw/io/colors.py) reads as its current one.
 * @param {string} name
 * @returns {string}
 */
export const currentPaletteName = (name) => (Object.hasOwn(PALETTE_NAME_ALIASES, name)
  ? PALETTE_NAME_ALIASES[/** @type {keyof typeof PALETTE_NAME_ALIASES} */ (name)] : name);

/**
 * The palettes by current name. A former name looks its palette up too but is
 * not enumerable, so lists show only current names (as `packaged_color_palettes`).
 * @param {Record<string, Record<string, string> | string> | null} [palettes] the palette file: palette tables and a `title`
 * @returns {Record<string, Record<string, string>>}
 */
export const normalizePaletteDefinitions = (palettes = {}) => {
  /** @type {Record<string, Record<string, string>>} */
  const normalized = {};
  Object.entries(palettes || {}).forEach(([name, colors]) => {
    if (name === 'title') return;
    // Every entry but `title` is a palette table.
    normalized[name] = normalizePaletteColors(/** @type {Record<string, string>} */ (colors || {}));
  });
  Object.entries(PALETTE_NAME_ALIASES).forEach(([former, current]) => {
    if (Object.hasOwn(normalized, current)) {
      Object.defineProperty(normalized, former, { value: normalized[current], enumerable: false });
    }
  });
  return normalized;
};

// OV-262, OV-263: the colors the shown Result draws, for every reader of a
// feature or Legend color: the applied palette's colors under the non-empty
// applied colors. A key that is Auto (empty), as a live edit, the Generate
// commit, Load, and a History restore leave it, shows the applied palette's
// color, as Generate draws a key without a `-d` row.
/**
 * @param {{
 *   paletteDefinitions?: { value: Record<string, Record<string, string>> | null },
 *   appliedPaletteName?: { value: string },
 *   appliedPaletteColors?: { value: Record<string, string | null> | null }
 * }} state
 * @returns {Record<string, string>}
 */
export const appliedFeatureColors = ({ paletteDefinitions, appliedPaletteName, appliedPaletteColors }) => {
  /** @type {Record<string, string>} */
  const colors = { ...(paletteDefinitions?.value?.[appliedPaletteName?.value ?? ''] || {}) };
  Object.entries(appliedPaletteColors?.value || {}).forEach(([key, color]) => {
    if (color && String(color).trim() !== '') colors[key] = color;
  });
  return colors;
};

// The color of a feature type in a palette: its own entry, else the palette's
// `default`, as Python draws it (gbdraw/features/colors.py
// `feature_type_color`; twin `concern:color-precedence`). A type is file text
// (GFF3), so only an own key of the palette names a color: `constructor` or
// `toString` takes the `default`. Undefined when the palette has neither.
/**
 * @param {Readonly<Record<string, string>>} colors
 * @param {unknown} type
 * @returns {string | undefined}
 */
export const paletteFeatureColor = (colors, type) => {
  const key = String(type ?? '');
  if (Object.hasOwn(colors, key) && colors[key]) return colors[key];
  return Object.hasOwn(colors, 'default') && colors.default ? colors.default : undefined;
};

// The color a rule of `color` draws a feature of the type in: the type's
// color in `colors` (`paletteFeatureColor`, else `FALLBACK_TYPE_COLOR` when
// the palette has neither the type nor a `default`) for the type color value,
// else `color` itself, as Python draws it (gbdraw/features/colors.py
// `rule_color`; twin `concern:color-precedence`). Never the type color value
// itself: it is no paint.
/**
 * @param {unknown} color
 * @param {unknown} type
 * @param {Readonly<Record<string, string>>} colors
 * @returns {string}
 */
export const ruleFill = (color, type, colors) => (
  isTypeColorValue(color) ? paletteFeatureColor(colors, type) ?? FALLBACK_TYPE_COLOR : String(color ?? '')
);

// The applied palette's color of a feature type (`paletteFeatureColor`).
/**
 * @param {Parameters<typeof appliedFeatureColors>[0]} state
 * @param {string | undefined} type
 * @returns {string | undefined}
 */
export const appliedFeatureColorOf = (state, type) => (
  type === undefined ? undefined : paletteFeatureColor(appliedFeatureColors(state), type)
);

// The fill a rule color draws a feature of the type in with the applied
// palette (`ruleFill`): the type color value draws the type's color; any
// other color as written.
/**
 * @param {Parameters<typeof appliedFeatureColors>[0]} state
 * @param {string} color
 * @param {unknown} type
 * @returns {string}
 */
export const appliedRuleFill = (state, color, type) => ruleFill(color, type, appliedFeatureColors(state));

// One color, compared: case, a color name, and `#rgb` against `#rrggbb` (D-15).
/** @param {unknown} colorValue */
const normalizeComparableColor = (colorValue) => {
  const color = String(resolveColorToHex(String(colorValue || '').trim()) || '').trim().toLowerCase();
  return /^#[0-9a-f]{3}$/.test(color) ? color.replace(/[0-9a-f]/g, '$&$&') : color;
};

/**
 * @param {{ colors?: Record<string, string | null> | null, paletteColors?: Record<string, string> | null }} [options]
 * @returns {[string, string][]}
 */
export const buildPaletteColorOverrideRows = ({
  colors = {},
  paletteColors = {}
} = {}) => {
  /** @type {[string, string][]} */
  const rows = [];
  Object.entries(colors || {}).forEach(([key, color]) => {
    // One cell each, as every table the Web writes for Python.
    const normalizedKey = normalizeTsvCell(key || '');
    const normalizedColor = normalizeTsvCell(color || '');
    if (!normalizedKey || !normalizedColor) return;
    const paletteColor = paletteColors?.[normalizedKey];
    if (normalizeComparableColor(normalizedColor) === normalizeComparableColor(paletteColor)) return;
    rows.push([normalizedKey, normalizedColor]);
  });
  return rows;
};

/**
 * @param {{ colors?: Record<string, string | null> | null, paletteColors?: Record<string, string> | null }} [options]
 * @returns {string}
 */
export const buildDefaultColorOverrideTsv = ({
  colors = {},
  paletteColors = {}
} = {}) => buildPaletteColorOverrideRows({ colors, paletteColors })
  .map(([key, color]) => `${key}\t${color}`)
  .join('\n');

// OV-3259: which saved colors are the palette's. A Web Session saves a
// drawing's whole color table, its palette's rows with the user's
// (`config.colors`), the colors its Result shows (`ui.appliedPaletteColors`),
// and only the user's rows in its committed Default colors table. A saved row
// that still holds the color its palette had when a released writer saved it
// (`earlier`: the rows the palette has changed since) was the palette's own,
// as that release read it (a row equal to the palette was no user color and
// wrote no `-d` row), so Load reads it as the palette's color now, as the CLI
// replay of the committed request draws it. A row stays as saved when the
// committed table sets it (a user color the last Generate drew), or when the
// Result shows another color under the same palette (an edit after that
// Generate). Saved colors without applied colors of their palette (a Session
// that no Web Generate saved, a palette switched after the Generate) are read
// as the release read them.
/**
 * @param {Readonly<Record<string, unknown>>} colors The saved `config.colors`.
 * @param {{
 *   palette: string,
 *   paletteColors: Readonly<Record<string, string>> | null,
 *   earlier: Readonly<Record<string, Readonly<Record<string, string>>>>,
 *   committedColors: () => Readonly<Record<string, unknown>>,
 *   appliedPaletteName: unknown,
 *   appliedPaletteColors: Readonly<Record<string, unknown>> | null
 * }} saved
 * @returns {Record<string, unknown>}
 */
export const savedColorsOverPalette = (colors, saved) => {
  const palette = currentPaletteName(saved.palette);
  const earlier = Object.hasOwn(saved.earlier, palette) ? saved.earlier[palette] : null;
  const paletteColors = saved.paletteColors;
  if (!earlier || !paletteColors) return { ...colors };
  const applied = currentPaletteName(String(saved.appliedPaletteName ?? '')) === palette ? saved.appliedPaletteColors : null;
  /** @param {unknown} left @param {unknown} right */
  const same = (left, right) => normalizeComparableColor(left) === normalizeComparableColor(right);
  const rows = Object.entries(earlier).filter(([key, earlierColor]) => (
    Object.hasOwn(colors, key) && paletteColors[key] && same(colors[key], earlierColor) && !same(earlierColor, paletteColors[key])
    && (!applied || same(applied[key], colors[key]))
  ));
  // The committed table is read only when a row may be the palette's.
  const committed = rows.length ? saved.committedColors() : {};
  const result = { ...colors };
  rows.forEach(([key]) => { if (!Object.hasOwn(committed, key)) result[key] = paletteColors[key]; });
  return result;
};

/**
 * @param {{
 *   blockId: unknown, colorMode: unknown, orientation: unknown, identityFactor: unknown,
 *   colors?: Record<string, string>
 * }} options
 * @returns {string | null}
 */
export const resolveCollinearMatchColor = ({
  blockId,
  colorMode,
  orientation,
  identityFactor,
  colors = {}
}) => {
  const normalizedBlockId = String(blockId || '').trim();
  if (!normalizedBlockId) return null;

  const normalizedMode = String(colorMode || '').trim().toLowerCase().replace(/-/g, '_');
  const normalizedOrientation = String(orientation || '').trim().toLowerCase();
  // Own keys only: `constructor` and `__proto__` name inherited members, not orientations.
  if (!Object.hasOwn(COLLINEAR_ORIENTATION_COLOR_KEYS, normalizedOrientation)) return null;
  // The four orientation tables have the same keys.
  const orientationKey = /** @type {keyof typeof COLLINEAR_ORIENTATION_COLOR_KEYS} */ (normalizedOrientation);
  const orientationColor = colors[COLLINEAR_ORIENTATION_COLOR_KEYS[orientationKey]]
    || DEFAULT_COLLINEAR_ORIENTATION_COLORS[orientationKey];

  if (normalizedMode === 'orientation') return orientationColor;
  if (normalizedMode === 'orientation_identity') {
    const factor = Number(identityFactor);
    if (!Number.isFinite(factor)) return null;
    const minColor = colors[COLLINEAR_ORIENTATION_MIN_COLOR_KEYS[orientationKey]]
      || DEFAULT_COLLINEAR_ORIENTATION_MIN_COLORS[orientationKey];
    return interpolateColor(
      minColor,
      orientationColor,
      factor
    );
  }

  return null;
};
