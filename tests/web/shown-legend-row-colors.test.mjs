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

const { createShownLegendRowColors, displayedLegendRowColors } = await import('../../gbdraw/web/js/app/candidate-render.js');
const { featureIdentityKeyOf } = await import('../../gbdraw/web/js/services/feature-placement.js');

const { ref, shallowRef, reactive } = Vue;
const legendSvg = () => svgOf([row('CDS', '#84b9ec', 0), row('tRNA', '#ddce76', 20)]);
// What the colors read of the displayed Result, counted: each read of Python's Legend from a mounted
// surface, and each pass over the read features (`drawnFeaturesOf` materializes the drawn ones).
const reads = { legend: 0, features: 0 };
const mounted = (svg) => ({ querySelector: (selector) => (selector === 'svg' ? (reads.legend += 1, svg) : null) });
class CountedFeatures extends Array {
  [Symbol.iterator]() { reads.features += 1; return super[Symbol.iterator](); }
}
const counted = (items) => CountedFeatures.from(items);
/** The reads `change` makes until the colors are read again. */
const readsOf = (change, read) => {
  const before = { ...reads };
  change();
  read();
  return { legend: reads.legend - before.legend, features: reads.features - before.features };
};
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
// A new Result's committed metadata keeps the rendered IDs' Set when Python drew the same features.
const RENDERED_IDS = new Set(['f1', 'f2']);
const metadataOf = (renderedIds = RENDERED_IDS) => ({
  renderedFeatureIdentities: { renderedIds }, legendRowFacts: { suppressed: new Set() }
});

const fixture = () => {
  const drawing = drawingOf();
  const active = shallowRef(drawing);
  const metadata = shallowRef(metadataOf());
  const tracks = shallowRef([]);
  const state = {
    svgContent: ref('<svg>first</svg>'), svgContainer: shallowRef(mounted(legendSvg())),
    displayedResultMetadata: () => metadata.value, extractedFeatures: shallowRef(counted(features)),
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

test('an edit reads the drawn features once and Python\'s Legend once per surface', () => {
  const { drawing, metadata, state, colors } = fixture();
  const read = () => colors.value;
  read();
  // A label text edit with Auto Reflow on, read as the page reads it between the steps of its Result:
  // the feature's draft row, the new Result text, its metadata, its mounted surface, the Legend lists.
  const edit = () => {
    const key = featureIdentityKeyOf(features[0]);
    const steps = [
      () => { drawing.featureOverrides[key] = { labelText: `dnaA ${reads.features}` }; },
      () => { state.svgContent.value = `<svg>${reads.features}</svg>`; },
      () => { metadata.value = metadataOf(); },
      () => { state.svgContainer.value = mounted(legendSvg()); },
      () => {
        drawing.legendEntries.value = entries();
        drawing.dormantLegendEntries.value = [];
        state.originalLegendOrder.value = ['CDS', 'tRNA'];
      }
    ];
    for (const step of steps) { step(); read(); }
  };
  assert.deepEqual(readsOf(edit, read), { legend: 1, features: 1 }, 'one pass over the features, one read of the new surface');
  assert.deepEqual(readsOf(() => { metadata.value = metadataOf(); }, read), { legend: 0, features: 0 }, 'equal metadata reads neither');
});

test('a change of what the features or Python\'s Legend are read from reads them again', () => {
  const { drawing, active, metadata, state, colors } = fixture();
  const read = () => colors.value;
  read();
  /** @type {Array<[string, () => void, { legend: number, features: number }]>} */
  const cases = [
    ['a hidden feature', () => { drawing.featureOverrides[featureIdentityKeyOf(features[1])] = { featureVisibility: 'off' }; }, { legend: 0, features: 1 }],
    ['new read features', () => { state.extractedFeatures.value = counted(features); }, { legend: 0, features: 1 }],
    ['other rendered IDs', () => { metadata.value = metadataOf(new Set(['f1'])); }, { legend: 0, features: 1 }],
    ['a Legend row Python drew', () => { state.svgContainer.value = mounted(svgOf([row('CDS', '#84b9ec', 0)])); }, { legend: 1, features: 0 }],
    ['the drawing shown', () => { active.value = drawingOf(); }, { legend: 0, features: 1 }],
    ['no Result', () => { state.svgContent.value = ''; }, { legend: 0, features: 0 }],
    ['a Result again', () => { state.svgContent.value = '<svg>again</svg>'; }, { legend: 1, features: 1 }],
    ['a palette color', () => { state.appliedPaletteColors.value = { CDS: '#333333' }; }, { legend: 0, features: 0 }]
  ];
  for (const [what, change, expected] of cases) {
    assert.deepEqual(readsOf(change, read), expected, what);
    const direct = displayedLegendRowColors(state, active.value, []);
    assert.deepEqual(
      active.value.legendEntries.value.map((entry) => colors.value.listed(entry)),
      active.value.legendEntries.value.map((entry) => direct.listed(entry)),
      `${what}: the colors the one-call reader derives`
    );
  }
});
