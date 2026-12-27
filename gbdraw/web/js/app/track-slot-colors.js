// @ts-check
import { resolveColorToHex } from '../utils/color-utils.js';
import { normalizeOptionalText } from '../services/track-slot-display.js';

/**
 * Where a color a drawing's palette gives comes from: the drawing's own
 * colors, its selected palette, and the palette definitions. Each may be a Vue
 * ref or a plain value (`unwrapRef`).
 * @typedef {object} PaletteColorSources
 * @property {MaybeRef<Record<string, unknown> | null | undefined>} [currentColors]
 * @property {MaybeRef<Record<string, Record<string, unknown> | undefined> | null | undefined>} [paletteDefinitions]
 * @property {unknown} [selectedPalette]
 */

/**
 * Where an inherited skew color comes from.
 * @typedef {PaletteColorSources & { key?: string }} InheritedSkewSlotColorOptions
 *   `key` is the slot param: `positive_color` or `negative_color`.
 */

/**
 * @typedef {InheritedSkewSlotColorOptions & { slot?: { params?: Record<string, unknown> } }} TrackSlotSkewColorOptions
 */

/**
 * @template T
 * @typedef {T | { value: T }} MaybeRef A plain value or a Vue ref holding it.
 */

const SKEW_COLOR_PARAM_TO_PALETTE_KEY = Object.freeze({
  positive_color: 'skew_high',
  negative_color: 'skew_low'
});

const FINAL_SKEW_COLOR_FALLBACKS = Object.freeze({
  skew_high: '#6dded3',
  skew_low: '#ad72e3'
});

/**
 * @template T
 * @param {MaybeRef<T>} value
 * @returns {T}
 */
const unwrapRef = (value) => {
  if (value && typeof value === 'object' && 'value' in value) {
    return value.value;
  }
  return value;
};

/** @param {unknown} value */
export const normalizeColorInputValue = (value) => {
  const text = normalizeOptionalText(value);
  if (text === null) return null;
  const resolved = String(resolveColorToHex(text) || '').trim();
  const fullHex = resolved.match(/^#([0-9a-f]{6})$/i);
  if (fullHex) return `#${fullHex[1].toLowerCase()}`;
  const shortHex = resolved.match(/^#([0-9a-f])([0-9a-f])([0-9a-f])$/i);
  if (shortHex) {
    return `#${shortHex[1]}${shortHex[1]}${shortHex[2]}${shortHex[2]}${shortHex[3]}${shortHex[3]}`.toLowerCase();
  }
  return null;
};

/** @param {unknown} selectedPalette */
const resolvePaletteName = (selectedPalette) => {
  const text = String(unwrapRef(selectedPalette) || 'default').trim();
  return text || 'default';
};

/**
 * The color the palette gives `paletteKey` for a drawing, as a color input
 * takes it: the drawing's own color, then its selected palette's, then the
 * default palette's, the order Generate reads them in (the request carries the
 * palette name and the drawing's colors that differ from it). Null when none
 * is known: before the palette file has loaded, a drawing has no colors and
 * there are no palettes.
 * @param {string} paletteKey
 * @param {PaletteColorSources} sources
 * @returns {string | null}
 */
const resolvePaletteColor = (paletteKey, { currentColors = {}, paletteDefinitions = {}, selectedPalette = 'default' }) => {
  const colors = unwrapRef(currentColors) || {};
  const palettes = unwrapRef(paletteDefinitions) || {};
  const candidates = [colors[paletteKey], palettes[resolvePaletteName(selectedPalette)]?.[paletteKey], palettes.default?.[paletteKey]];
  for (const candidate of candidates) {
    const normalized = normalizeColorInputValue(candidate);
    if (normalized !== null) return normalized;
  }
  return null;
};

/**
 * What the GC content negative color field shows: the drawing's own negative
 * color, else the color the GC content track draws (the palette's
 * `gc_content`), which Generate also draws below the baseline then. Null
 * before the palette file has loaded.
 * @param {PaletteColorSources & { negativeColor: unknown }} options
 * @returns {string | null}
 */
export const resolveGcContentNegativeColorValue = ({ negativeColor, ...sources }) => (
  normalizeColorInputValue(negativeColor) ?? resolvePaletteColor('gc_content', sources)
);

/** @param {InheritedSkewSlotColorOptions} [options] */
export const resolveInheritedSkewSlotColor = ({
  key,
  currentColors = {},
  paletteDefinitions = {},
  selectedPalette = 'default'
} = {}) => {
  if (!key) return '#777777';
  // The callers pass the two slot params named in the table; an unnamed key reads undefined below.
  const paletteKey = SKEW_COLOR_PARAM_TO_PALETTE_KEY[/** @type {keyof typeof SKEW_COLOR_PARAM_TO_PALETTE_KEY} */ (key)];
  if (!paletteKey) return '#777777';

  return resolvePaletteColor(paletteKey, { currentColors, paletteDefinitions, selectedPalette })
    ?? FINAL_SKEW_COLOR_FALLBACKS[paletteKey];
};

/** @param {TrackSlotSkewColorOptions} [options] */
export const resolveTrackSlotSkewColorValue = ({
  slot,
  key,
  currentColors = {},
  paletteDefinitions = {},
  selectedPalette = 'default'
} = {}) => {
  const inherited = resolveInheritedSkewSlotColor({
    key,
    currentColors,
    paletteDefinitions,
    selectedPalette
  });
  const explicit = normalizeColorInputValue(key === undefined ? undefined : slot?.params?.[key]);
  return explicit || inherited;
};
