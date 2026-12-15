// OV-3738: the colors the shown drawing's Legend rows show (`createShownLegendRowColors`, the cached
// reader app-setup.js builds) are derived again only when a value they are derived from changes. A new
// Result whose Legend, features and Legend lists hold the same values (a label edit, its Undo and Redo)
// changes the identity of the Result text, its mounted root, its metadata and the Legend lists; the
// colors stay the same object, so the Legend panel does not derive them again. Every change of a value
// they read derives them again. Built over the vendored Vue, as app-setup.js builds it.
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import test from 'node:test';
import vm from 'node:vm';
import { installFakeSvgDom } from './fake-svg-dom.mjs';
import { row, svgOf } from './helpers/legend-result-svg.mjs';

const repoRoot = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
const vueContext = vm.createContext({});
vm.runInContext(await readFile(join(repoRoot, 'gbdraw', 'web', 'vendor', 'vue', 'vue.global.prod.js'), 'utf8'), vueContext);
const Vue = vm.runInContext('Vue', vueContext);
globalThis.window = { Vue, DOMPurify: { sanitize: (value) => value } };
globalThis.document = { createElement: () => ({ click: () => {} }) };
globalThis.CSS = { escape: (value) => String(value) };
installFakeSvgDom();

const { createShownLegendRowColors } = await import('../../gbdraw/web/js/app/candidate-render.js');
const { featureIdentityKeyOf } = await import('../../gbdraw/web/js/services/feature-placement.js');

const { ref, shallowRef, reactive } = Vue;
const legendSvg = () => svgOf([row('CDS', '#84b9ec', 0), row('tRNA', '#ddce76', 20)]);
const mounted = (svg) => ({ querySelector: (selector) => (selector === 'svg' ? svg : null) });
const entries = () => [
  { caption: 'CDS', originalCaption: 'CDS', featureIds: [] },
  { caption: 'tRNA', originalCaption: 'tRNA', featureIds: [] }
];
const features = [
  { svg_id: 'f1', type: 'CDS', record_key: 'r1', biological_feature_id: 'b1' },
  { svg_id: 'f2', type: 'tRNA', record_key: 'r1', biological_feature_id: 'b2' }
];
const drawingOf = () => ({
  legendEntries: ref(entries()), deletedLegendEntries: ref([]), dormantLegendEntries: ref([]),
  legendColorOverrides: reactive({}), manualSpecificRules: reactive([]), featureOverrides: reactive({}),
  featureVisibilityManualRules: reactive([])
});
const metadataOf = () => ({
  renderedFeatureIdentities: { renderedIds: new Set(['f1', 'f2']) }, legendRowFacts: { suppressed: new Set() }
});

const fixture = () => {
  const drawing = drawingOf();
  const active = shallowRef(drawing);
  const metadata = shallowRef(metadataOf());
  const tracks = shallowRef([]);
  const state = {
    svgContent: ref('<svg>first</svg>'), svgContainer: shallowRef(mounted(legendSvg())),
    displayedResultMetadata: () => metadata.value, extractedFeatures: shallowRef(features),
    paletteDefinitions: ref({ default: { CDS: '#111111', tRNA: '#222222' } }), appliedPaletteName: ref('default'),
    appliedPaletteColors: ref({}), originalLegendOrder: ref(['CDS', 'tRNA']),
    originalLegendColors: ref({ CDS: '#84b9ec', tRNA: '#ddce76' }), activeDrawing: () => active.value
  };
  // As app-setup.js reads them: new arrays from the committed request on every call.
  const readDrawnTracks = () => tracks.value.map((track) => ({ ...track }));
  const colors = createShownLegendRowColors({ state, readDrawnTracks });
  /** The colors the shown drawing's listed rows show. */
  const shown = () => active.value.legendEntries.value.map((entry) => colors.value.listed(entry));
  return { drawing, active, metadata, tracks, state, colors, shown };
};

test('a new Result with the same Legend values keeps the derived colors', () => {
  const { drawing, metadata, state, colors, shown } = fixture();
  const first = colors.value;
  assert.deepEqual(shown(), ['#111111', '#222222'], 'the palette colors of the drawn types');
  // A label edit's Result: new text, a new mounted root with the same Legend, new metadata with equal facts.
  state.svgContent.value = '<svg>second</svg>';
  state.svgContainer.value = mounted(legendSvg());
  metadata.value = metadataOf();
  assert.equal(colors.value, first, 'new Result text, root and metadata with equal values');
  // The Legend lists rewritten at binding with equal rows, and the Result's Legend inventory and swatches.
  drawing.legendEntries.value = entries();
  drawing.deletedLegendEntries.value = [];
  drawing.dormantLegendEntries.value = [];
  state.originalLegendOrder.value = ['CDS', 'tRNA'];
  state.originalLegendColors.value = { CDS: '#84b9ec', tRNA: '#ddce76' };
  state.appliedPaletteColors.value = {};
  assert.equal(colors.value, first, 'equal Legend lists, inventory, swatches and palette');
  // A label text edit writes the feature's draft row; the feature stays drawn.
  drawing.featureOverrides[featureIdentityKeyOf(features[0])] = { labelText: 'dnaA' };
  assert.equal(colors.value, first, 'a label text edit');
  delete drawing.featureOverrides[featureIdentityKeyOf(features[0])];
  assert.equal(colors.value, first, 'its Undo');
  assert.deepEqual(shown(), ['#111111', '#222222']);
});

test('each value the colors are derived from derives them again', () => {
  const { drawing, active, tracks, state, colors, shown } = fixture();
  /** @param {string} what @param {() => void} change */
  const derivesAgain = (what, change) => {
    const before = colors.value;
    change();
    assert.notEqual(colors.value, before, what);
  };
  derivesAgain('a palette color', () => { state.appliedPaletteColors.value = { CDS: '#333333' }; });
  assert.deepEqual(shown(), ['#333333', '#222222']);
  derivesAgain('a user Legend color', () => { drawing.legendColorOverrides.CDS = '#ff0000'; });
  assert.deepEqual(shown(), ['#ff0000', '#222222']);
  derivesAgain('a Legend row rename in place', () => { drawing.legendEntries.value[1].caption = 'transfer RNA'; });
  derivesAgain('a color rule', () => {
    drawing.manualSpecificRules.push({ feat: 'CDS', qual: 'product', val: 'x', color: '#00ff00', cap: 'Mine' });
  });
  derivesAgain('a hidden feature', () => {
    drawing.featureOverrides[featureIdentityKeyOf(features[1])] = { featureVisibility: 'off' };
  });
  derivesAgain('a Legend row Python drew', () => {
    state.svgContainer.value = mounted(svgOf([row('CDS', '#84b9ec', 0)]));
  });
  derivesAgain('a track the request draws', () => {
    tracks.value = [{ slotId: 's1', kind: 'content', nt: 'GC', label: 'GC content' }];
  });
  derivesAgain('the drawing shown', () => { active.value = drawingOf(); });
  derivesAgain('no Result', () => { state.svgContent.value = ''; });
  assert.deepEqual(shown(), ['#84b9ec', '#ddce76'], 'Python\'s swatches without a displayed Result');
});
