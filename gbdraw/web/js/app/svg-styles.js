// @ts-check
/** @import { DrawnTrack } from '../services/track-legend-rows.js' */
/** @import { WebState } from '../state.js' */
import {
  appliedFeatureColors,
  estimateColorFactor,
  interpolateColor,
  resolveCollinearMatchColor,
  resolvePairwiseLegendGradientColorKeys
} from '../utils/color-utils.js';
import { PAIRWISE_LEGEND_SELECTOR } from '../services/legend-svg.js';
import {
  DINUCLEOTIDE_CONTENT_GROUPS, DINUCLEOTIDE_SKEW_GROUPS, findTrackGroups
} from '../services/drawn-groups.js';
import { GRADIENT_SCALE_NAME_ATTRIBUTES } from '../services/drawn-attributes.generated.js';
import { drawnSeriesTrack, skewTrackColor } from '../services/track-legend-rows.js';


/** @param {unknown} value */
const normalizeComparableColor = (value) => String(value || '').trim().toLowerCase();

/**
 * @param {Element} element
 * @param {string} attribute
 * @param {string} value
 */
const setColorAttributeIfChanged = (element, attribute, value) => {
  if (normalizeComparableColor(element.getAttribute(attribute)) === normalizeComparableColor(value)) {
    return false;
  }
  element.setAttribute(attribute, value);
  return true;
};

// The paths of a series track that its colours paint, as Python draws a series (`_series_paths` of both modes'
// drawers): the series path, and its copy clipped to the part below the baseline (by its `clip-path`), drawn in the
// colour below it. Not the shape of a clip path, the band background (a path with an id), or the paths of the
// border and axis groups (groups with ids; a wrapped Linear row's group has none). An area is filled in its colour
// and a line stroked in it, so the colour goes to the attribute the track's style paints, which the request that drew
// the Result states (`DrawnTrack.style`), not the path's attributes: an area a None colour left unfilled is filled
// again (OV-4543, OV-4800).
/**
 * @param {Element} group
 * @param {DrawnTrack} track The track the group draws (`drawnSeriesTrack`).
 * @param {(below: boolean) => string | null | undefined} colorOf
 */
const paintSeriesTrack = (group, track, colorOf) => {
  const attribute = track.style === 'line' ? 'stroke' : 'fill';
  let updated = 0;
  group.querySelectorAll('path').forEach((path) => {
    if (path.closest('clipPath') || path.hasAttribute('id') || path.closest('g[id]') !== group) return;
    const color = colorOf(path.hasAttribute('clip-path'));
    if (color && setColorAttributeIfChanged(path, attribute, color)) updated++;
  });
  return updated;
};

// Whether two palettes give every key the same color (the palette watcher's test).
/**
 * @param {Record<string, unknown> | null | undefined} left
 * @param {Record<string, unknown> | null | undefined} right
 */
export const paletteColorsEqual = (left, right) => {
  const keys = new Set([...Object.keys(left || {}), ...Object.keys(right || {})]);
  return Array.from(keys).every(
    (key) => normalizeComparableColor(left?.[key]) === normalizeComparableColor(right?.[key])
  );
};

/**
 * @param {Record<string, unknown> | null | undefined} left
 * @param {Record<string, unknown> | null | undefined} right
 * @param {string[]} keys
 */
const paletteColorKeysEqual = (left, right, keys) => keys.every(
  (key) => normalizeComparableColor(left?.[key]) === normalizeComparableColor(right?.[key])
);

/**
 * Paints the identity gradients of a pairwise Legend in the palette's colors.
 * @param {Element} pairwiseLegend
 * @param {Record<string, string>} colors
 */
const updatePairwiseLegendGradientStops = (pairwiseLegend, colors) => {
  let updated = false;
  pairwiseLegend.querySelectorAll('linearGradient').forEach((gradient) => {
    const entry = gradient.closest('g[data-legend-key]');
    // An annotation gradient (a sequence search's Query position bar) keeps its set's colors (OV-2621).
    if (entry?.hasAttribute(GRADIENT_SCALE_NAME_ATTRIBUTES.min)) return;
    const legendKey = entry?.getAttribute('data-legend-key') || '';
    const { minKey, maxKey } = resolvePairwiseLegendGradientColorKeys(legendKey);
    const minColor = colors[minKey];
    const maxColor = colors[maxKey];
    if (!minColor || !maxColor) return;
    const stops = gradient.querySelectorAll('stop');
    if (stops.length >= 2) {
      updated = setColorAttributeIfChanged(stops[0], 'stop-color', minColor) || updated;
      updated = setColorAttributeIfChanged(stops[1], 'stop-color', maxColor) || updated;
    }
  });
  return updated;
};

/**
 * @typedef {object} SvgStylesOptions
 * @property {Pick<WebState, 'svgContent' | 'svgContainer' | 'appliedPaletteColors' | 'pairwiseMatchFactors'
 *   | 'sessionOperationAvailability' | 'semanticFileWatchersSuppressed' | 'paletteDefinitions'
 *   | 'appliedPaletteName'>} state App state (state.js): the members this owner reads, with those
 *   `appliedFeatureColors` reads.
 * @property {<T>(
 *   source: { readonly value: T },
 *   callback: (value: T, previous: T) => void,
 *   options?: { deep?: boolean }
 * ) => unknown} watch Vue `watch`.
 * @property {(callback?: () => void) => Promise<void>} nextTick Vue `nextTick`
 * @property {((reason: string) => boolean) | null} [commitActiveResultEdit]
 *   The preview owner's commit of an edit to the displayed Result (R1, R13).
 * @property {(options?: {
 *   recolor?: { recolorPairwise?: boolean, recolorCollinear?: boolean }, prepareRules?: boolean
 * }) => boolean | Promise<boolean>} projectPaletteAndRules
 *   The root's projection of the palette and the rules (R3), which prepares the
 *   rule matches, paints the tracks through this owner, and shows the fills.
 * @property {() => readonly DrawnTrack[]} readDrawnTracks
 *   The tracks of the request that drew the displayed Result (`drawnTracks`).
 */

/** @param {SvgStylesOptions} options */
export const createSvgStyles = ({
  state,
  watch,
  nextTick,
  // R13: the preview owner's commit of an edit to the displayed Result.
  commitActiveResultEdit = null,
  // R13: the composition root's projection of the palette and the rules (R3),
  // which prepares the rule matches and paints the tracks through this owner.
  projectPaletteAndRules,
  readDrawnTracks
}) => {
  const {
    svgContent,
    appliedPaletteColors,
    pairwiseMatchFactors,
    svgContainer
  } = state;

  // The palette styles the tracks of the displayed Result. A content track
  // takes the palette's gc_content: no slot gives it a color. A skew track takes
  // the colors of the slot that drew it, as its Legend rows do (`skewTrackColor`,
  // OV-484): the slots of the request that drew the Result, of its own mode
  // (OV-108), never the draft's, which apply on Generate (R1, OV-488); a content
  // or skew track that request names no slot for keeps its drawn colors. Feature and
  // Legend row fills are editor operations (`projectPaletteAndRules`).
  const applyPaletteToSvg = ({
    recolorPairwise = false,
    recolorCollinear = false
  } = {}) => {
    const busy = state.sessionOperationAvailability();
    if (busy) return busy;
    if (!svgContent.value) return;
    if (!svgContainer.value) return;

    /** @type {SVGSVGElement | null} */
    const svg = svgContainer.value.querySelector('svg');
    if (!svg) return;

    const colors = appliedFeatureColors(state);
    let updatedCount = 0;

    const tracks = readDrawnTracks();
    /** @param {Element} group @param {'content' | 'skew'} kind */
    const groupTrack = (group, kind) => drawnSeriesTrack(tracks, kind,
      String(group.getAttribute('data-gbdraw-slot-id') || '').trim() || null);
    findTrackGroups(svg, DINUCLEOTIDE_CONTENT_GROUPS).forEach((gcContentGroup) => {
      const track = groupTrack(gcContentGroup, 'content');
      // The series path only: the part below the baseline keeps its
      // negative colour, and the band and axis paths stay unfilled (OV-4083).
      if (track) updatedCount += paintSeriesTrack(gcContentGroup, track, (below) => (below ? null : colors.gc_content));
    });
    findTrackGroups(svg, DINUCLEOTIDE_SKEW_GROUPS).forEach((skewGroup) => {
      const track = groupTrack(skewGroup, 'skew');
      if (!track) return;
      // The series path in the positive colour, its part below the baseline in the negative.
      const positive = skewTrackColor(track, 'positive', colors);
      const negative = skewTrackColor(track, 'negative', colors);
      updatedCount += paintSeriesTrack(skewGroup, track, (below) => (below ? negative : positive));
    });

    if (
      (recolorPairwise || recolorCollinear)
      && colors.pairwise_match_min
      && colors.pairwise_match_max
    ) {
      const committedPairwiseFactors = pairwiseMatchFactors.value;
      let nextPairwiseFactors = committedPairwiseFactors;
      /**
       * @param {string} pathKey
       * @param {number} factor
       */
      const retainPairwiseFactor = (pathKey, factor) => {
        if (committedPairwiseFactors[pathKey] === factor) return;
        if (nextPairwiseFactors === committedPairwiseFactors) {
          nextPairwiseFactors = { ...committedPairwiseFactors };
        }
        nextPairwiseFactors[pathKey] = factor;
      };
      let compIdx = 1;
      let compGroup = svg.getElementById(`comparison${compIdx}`);
      while (compGroup) {
        const matchPaths = compGroup.querySelectorAll('path');
        matchPaths.forEach((path, pathIdx) => {
          const pathKey = `comp${compIdx}_path${pathIdx}`;
          const currentFill = path.getAttribute('fill');
          if (currentFill) {
            const collinearityBlockId = path.getAttribute('data-collinearity-block-id') || '';
            const collinearityColorMode = path.getAttribute('data-collinearity-color-mode') || '';
            const metadataText = path.getAttribute('data-identity-factor');
            const metadataFactor = metadataText === null || metadataText === '' ? NaN : Number(metadataText);
            const collinearColor = resolveCollinearMatchColor({
              blockId: collinearityBlockId,
              colorMode: collinearityColorMode,
              orientation: path.getAttribute('data-collinearity-orientation') || '',
              identityFactor: Number.isFinite(metadataFactor) ? metadataFactor : null,
              colors
            });
            if (collinearColor) {
              if (
                recolorCollinear
                && setColorAttributeIfChanged(path, 'fill', collinearColor)
              ) {
                updatedCount++;
              }
              return;
            }
            if (collinearityBlockId && !collinearityColorMode) return;
            if (!recolorPairwise) return;

            let factor;
            if (Number.isFinite(metadataFactor)) {
              factor = metadataFactor;
              retainPairwiseFactor(pathKey, factor);
            } else if (committedPairwiseFactors[pathKey] !== undefined) {
              factor = committedPairwiseFactors[pathKey];
            } else {
              const origMin = window._origPairwiseMin || '#FFE7E7';
              const origMax = window._origPairwiseMax || '#FF7272';
              factor = estimateColorFactor(currentFill, origMin, origMax);
              retainPairwiseFactor(pathKey, factor);
            }
            const newColor = interpolateColor(colors.pairwise_match_min, colors.pairwise_match_max, factor);
            if (setColorAttributeIfChanged(path, 'fill', newColor)) updatedCount++;
          }
        });
        compIdx++;
        compGroup = svg.getElementById(`comparison${compIdx}`);
      }
      if (nextPairwiseFactors !== committedPairwiseFactors) {
        pairwiseMatchFactors.value = nextPairwiseFactors;
      }
    }

    if (colors.pairwise_match_min && colors.pairwise_match_max) {
      const allPairwiseLegends = svg.querySelectorAll(PAIRWISE_LEGEND_SELECTOR);
      allPairwiseLegends.forEach((pairwiseLegend) => {
        if (updatePairwiseLegendGradientStops(pairwiseLegend, colors)) updatedCount++;
      });
    }

    if (updatedCount > 0) commitActiveResultEdit?.('palette');
  };

  watch(
    appliedPaletteColors,
    (colors, previousColors) => {
      if (state.semanticFileWatchersSuppressed.value || paletteColorsEqual(colors, previousColors)) return;
      // Inferred comparison factors are lossy, so only re-interpolate a family
      // when one of its palette endpoints actually changed.
      const recolorPairwise = !paletteColorKeysEqual(
        colors,
        previousColors,
        ['pairwise_match_min', 'pairwise_match_max']
      );
      const recolorCollinear = !paletteColorKeysEqual(
        colors,
        previousColors,
        [
          'collinear_block_plus_min',
          'collinear_block_plus',
          'collinear_block_minus_min',
          'collinear_block_minus'
        ]
      );
      nextTick(() => projectPaletteAndRules({ recolor: { recolorPairwise, recolorCollinear } }));
    },
    { deep: true }
  );

  return {
    applyPaletteToSvg
  };
};
