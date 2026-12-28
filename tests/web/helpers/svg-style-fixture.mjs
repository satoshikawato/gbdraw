import { createRulePreparation } from '../../../gbdraw/web/js/app/rule-matching.js';
import { catalogRulesOver, ownCommittedRequest } from './python-evaluator.mjs';
import { createSvgStyles } from '../../../gbdraw/web/js/app/svg-styles.js';
import { createPreviewRuntime } from '../../../gbdraw/web/js/app/preview-runtime.js';
import { serializeCleanSvg } from '../../../gbdraw/web/js/services/svg-serialization.js';
import { withDrawings } from './drawing-state.mjs';
import { drawnTracks } from '../../../gbdraw/web/js/services/track-legend-rows.js';
import { SERIES_PAINT_ATTRIBUTE } from '../../../gbdraw/web/js/services/drawn-attributes.generated.js';

const ref = value => ({ value });
globalThis.XMLSerializer = class { serializeToString(svg) { return svg.snapshot(); } };
// `slots`: the Circular track slots of the request that drew the Result (services/track-legend-rows.js);
// null: none, so Python drew the default tracks, the skew group under its preset slot id.
// A drawn SVG element as the palette reads it: its attributes, its parent, and `closest` of a tag or of `g[id]`.
const element = (localName, attrs, parentElement) => {
  const node = { localName, attrs, parentElement, getAttribute: key => attrs[key] ?? null,
    hasAttribute: key => key in attrs, setAttribute: (key, value) => { attrs[key] = value; },
    closest: selector => {
      for (let at = node; at; at = at.parentElement) {
        if (selector === 'g[id]' ? at.localName === 'g' && 'id' in at.attrs : at.localName === selector) return at;
      }
      return null;
    } };
  return node;
};
// One series track group as Python draws it (`_series_paths` of both modes' drawers), with a colour of its own
// below the baseline: a clip path holding a white shape, the series path, and its copy clipped to the part below
// the baseline in that colour. An `area` is filled in its colours, a `line` stroked in them (fill `none`) and its two
// paths say so (`SERIES_PAINT_ATTRIBUTE`, as Python writes it). A wrapped Linear track draws each row in a group
// without an id. `paint`: the two colours, which the series path and the copy read and write in the attribute their
// style paints.
const seriesGroup = (id, paint, style, wrapped, extra = () => []) => {
  const group = element('g', { id }, null);
  const row = wrapped ? element('g', {}, group) : group;
  const key = style === 'line' ? 'stroke' : 'fill';
  const painted = index => {
    const attrs = { fill: 'none', stroke: 'none', ...(style === 'line' ? { [SERIES_PAINT_ATTRIBUTE]: 'stroke' } : {}) };
    Object.defineProperty(attrs, key, { get: () => paint[index], set: value => { paint[index] = value; }, enumerable: true });
    return attrs;
  };
  const clip = element('path', { fill: 'white', stroke: 'none' }, element('clipPath', { id: `${id}_clip` }, row));
  const main = element('path', painted(0), row);
  const belowAttrs = painted(1);
  belowAttrs['clip-path'] = `url(#${id}_clip)`;
  const below = element('path', belowAttrs, row);
  const paths = { clip, main, below, ...extra(group) };
  return { group: Object.assign(group, { querySelectorAll: () => Object.values(paths) }), paths };
};
const seriesGroups = (style, wrapped) => {
  // One dinucleotide skew group of slot `gc_skew`: its positive colour, then its negative.
  const skewFills = ['#6dded3', '#ad72e3'];
  const skewTrack = seriesGroup('gc_skew', skewFills, style, wrapped);
  const skewPaths = Object.fromEntries(Object.entries(skewTrack.paths).map(([name, path]) => [name, path.attrs]));
  const skew = Object.assign(skewTrack.group, { getAttribute: key => (key === 'data-gbdraw-slot-id' ? 'gc_skew' : null) });
  // One GC content group with the negative colour #ff0000, on a shared circle: also the band background arc (an
  // id of its own), a border arc and the range label's path (in groups with ids), which are drawn unfilled.
  const contentPaint = ['#a1a1a1', '#ff0000'];
  const unfilled = (stroke, parent) => element('path', { fill: 'none', stroke }, parent);
  const contentTrack = seriesGroup('gc_content', contentPaint, style, wrapped, group => ({
    background: element('path', { id: 'gc_content_percent_background', fill: 'none', stroke: '#f0f0f0' }, group),
    border: unfilled('#000000', element('g', { id: 'gc_content_percent_border' }, group)),
    label: unfilled('#808080', element('g', { id: 'gc_content_axis' }, group))
  }));
  const contentPaths = Object.fromEntries(Object.entries(contentTrack.paths).map(([name, path]) => [name, path.attrs]));
  return { skew, content: contentTrack.group, skewFills, skewPaths, contentPaths };
};
// `requestStyle`: the series style the committed request states, which need not be the style the shown SVG was drawn
// in (the previous request's, until a Generate's request is adopted). `tracks`: the tracks the painter reads, else
// those of the request.
export const fixture = (colors, rules, { slots = null, style = 'area', requestStyle = style, wrapped = false, tracks: given = null } = {}) => {
  const configOverrides = { 'objects.gc_content.style': requestStyle, 'objects.gc_skew.style': requestStyle };
  const tracks = given ?? drawnTracks({ mode: 'circular', diagramOptions: { dinucleotide: 'GC', tracks: { circularTrackSlots: slots }, configOverrides } });
  const attrs = { id: 'f1', 'data-gbdraw-feature-id': 'f1', 'data-gbdraw-feature-part': 'block', fill: '#000000' };
  const feature = { svg_id: 'f1', record_key: 'record-1', biological_feature_id: 'f1', type: 'unlisted_type', start: 1, end: 10, qualifiers: { gene: ['sample'] } };
  const path = { getAttribute: key => attrs[key] ?? null, setAttribute: (key, value) => { attrs[key] = value; } };
  const depthAttrs = {};
  const depth = { getAttribute: key => depthAttrs[key] ?? null,
    setAttribute: (key, value) => { depthAttrs[key] = value; }, removeAttribute: key => { delete depthAttrs[key]; } };
  const { skew, content, skewFills, skewPaths, contentPaths } = seriesGroups(style, wrapped);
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
  return { actions, state, attrs, depthAttrs, skewFills, skewPaths, contentPaths, ready, currentResults: previewRuntime.currentResults };
};
