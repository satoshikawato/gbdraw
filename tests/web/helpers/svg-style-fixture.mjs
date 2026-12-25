import { createRulePreparation } from '../../../gbdraw/web/js/app/rule-matching.js';
import { catalogRulesOver, ownCommittedRequest } from './python-evaluator.mjs';
import { createSvgStyles } from '../../../gbdraw/web/js/app/svg-styles.js';
import { createPreviewRuntime } from '../../../gbdraw/web/js/app/preview-runtime.js';
import { serializeCleanSvg } from '../../../gbdraw/web/js/services/svg-serialization.js';
import { withDrawings } from './drawing-state.mjs';
import { drawnTracks } from '../../../gbdraw/web/js/services/track-legend-rows.js';

const ref = value => ({ value });
globalThis.XMLSerializer = class { serializeToString(svg) { return svg.snapshot(); } };
// `slots`: the Circular track slots of the request that drew the Result (services/track-legend-rows.js);
// null: none, so Python drew the default tracks, the skew group under its preset slot id.
export const fixture = (colors, rules, { slots = null } = {}) => {
  const tracks = drawnTracks({ mode: 'circular', diagramOptions: { dinucleotide: 'GC', tracks: { circularTrackSlots: slots } } });
  const attrs = { id: 'f1', 'data-gbdraw-feature-id': 'f1', 'data-gbdraw-feature-part': 'block', fill: '#000000' };
  const feature = { svg_id: 'f1', record_key: 'record-1', biological_feature_id: 'f1', type: 'unlisted_type', start: 1, end: 10, qualifiers: { gene: ['sample'] } };
  const path = { getAttribute: key => attrs[key] ?? null, setAttribute: (key, value) => { attrs[key] = value; } };
  const depthAttrs = {};
  const depth = { getAttribute: key => depthAttrs[key] ?? null,
    setAttribute: (key, value) => { depthAttrs[key] = value; }, removeAttribute: key => { delete depthAttrs[key]; } };
  // One dinucleotide skew group of slot `gc_skew`: its two drawn paths.
  const skewFills = ['#6dded3', '#ad72e3'];
  const skewPaths = skewFills.map((_, index) => ({ getAttribute: key => (key === 'fill' ? skewFills[index] : null),
    setAttribute: (key, value) => { if (key === 'fill') skewFills[index] = value; } }));
  const skew = { getAttribute: key => (key === 'data-gbdraw-slot-id' ? 'gc_skew' : null), querySelectorAll: () => skewPaths };
  // One GC content group: its drawn area, then the unfilled band background, border arc and range-label path.
  const contentFills = ['#a1a1a1', 'none', 'none', 'none'];
  const contentPaths = contentFills.map((_, index) => ({ getAttribute: key => (key === 'fill' ? contentFills[index] : null),
    setAttribute: (key, value) => { if (key === 'fill') contentFills[index] = value; } }));
  const content = { getAttribute: () => null, querySelectorAll: () => contentPaths };
  const rootAttrs = { xmlns: 'http://www.w3.org/2000/svg', 'xmlns:xlink': 'http://www.w3.org/1999/xlink' };
  const svg = { querySelectorAll: selector => selector.startsWith('g[') ? (selector.includes('depth') ? [depth] : selector.includes('skew') ? [skew] : selector.includes('content') ? [content] : []) : selector.includes('data-gbdraw-feature-id') ? [path] : [],
    getElementById: () => null, getAttribute: key => rootAttrs[key] ?? null,
    setAttribute: (key, value) => { rootAttrs[key] = value; }, removeAttribute: key => { delete rootAttrs[key]; }, cloneNode: () => svg,
    snapshot: () => JSON.stringify({ fill: attrs.fill, depth: depthAttrs }) };
  const state = { svgContent: ref('<svg/>'), extractedFeatures: ref([feature]), featuresBySvgId: ref(new Map([['f1', feature]])),
    appliedPaletteColors: ref(colors), manualSpecificRules: rules, featureColorOverrides: {}, legendColorOverrides: {},
    legendEntries: ref([]), legendStrokeOverrides: {}, featureOverrides: {},
    pairwiseMatchFactors: ref({}), results: ref([{ content: JSON.stringify({ fill: '#000000', depth: {} }) }]), selectedResultIndex: ref(0),
    biologicalFeatures: ref([]), svgResultIdentity: ref(null),
    skipCaptureBaseConfig: ref(false), svgContainer: ref({ querySelector: () => svg }), adv: {}, mode: ref('circular'), form: { show_depth: true } };
  withDrawings(state);
  const rulePreparation = createRulePreparation({ state, committedRequest: ownCommittedRequest(),
    evaluate: catalogRulesOver(() => state.extractedFeatures.value) });
  const ready = rulePreparation.prepare();
  // Style edits commit through the app's preview runtime (R1).
  const previewRuntime = createPreviewRuntime({ state, serializeSvg: serializeCleanSvg });
  const actions = createSvgStyles({ state, watch() {}, nextTick: fn => fn(),
    commitActiveResultEdit: previewRuntime.commitActiveResultEdit, readDrawnTracks: () => tracks });
  return { actions, state, attrs, depthAttrs, skewFills, contentFills, ready, currentResults: previewRuntime.currentResults };
};
