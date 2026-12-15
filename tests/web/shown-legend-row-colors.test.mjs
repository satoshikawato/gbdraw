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
const { createDisplayedPythonLegendRows, displayedLegendRowContext } = await import('../../gbdraw/web/js/services/feature-visibility.js');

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

// As state.js builds them: the surface, the revisions of its root and Python's rows read from it.
const surfaceState = (svg) => {
  const svgContainer = shallowRef(mounted(svg));
  const resultEditRevision = shallowRef(0);
  const mountedResultRevision = shallowRef(0);
  return {
    svgContainer, resultEditRevision, mountedResultRevision,
    displayedPythonLegendRows: createDisplayedPythonLegendRows({
      surface: svgContainer, editRevision: resultEditRevision, mountedRevision: mountedResultRevision
    })
  };
};
const PALETTE = { CDS: '#111111', tRNA: '#222222' };
const SWATCHES = { CDS: '#84b9ec', tRNA: '#ddce76' };
const fixture = ({ svg = legendSvg(), order = ['CDS', 'tRNA'], swatches = SWATCHES, palette = PALETTE, drawnTracks = [] } = {}) => {
  const drawing = drawingOf();
  drawing.legendEntries.value = order.map((key) => ({ caption: key, originalCaption: key, featureIds: [] }));
  const active = shallowRef(drawing);
  const metadata = shallowRef(metadataOf());
  const tracks = shallowRef(drawnTracks);
  const state = {
    svgContent: ref('<svg>first</svg>'), ...surfaceState(svg),
    displayedResultMetadata: () => metadata.value, extractedFeatures: shallowRef(counted(features)),
    paletteDefinitions: ref({ default: palette }), appliedPaletteName: ref('default'),
    appliedPaletteColors: ref({}), originalLegendOrder: ref(order),
    originalLegendColors: ref(swatches), activeDrawing: () => active.value
  };
  // As app-setup.js reads them: new arrays from the committed request on every call.
  const readDrawnTracks = () => tracks.value.map((track) => ({ ...track }));
  const colors = createShownLegendRowColors({ state, readDrawnTracks });
  /** The colors the shown drawing's listed rows show. */
  const shown = () => active.value.legendEntries.value.map((entry) => colors.value.listed(entry));
  /** What a new reader derives now (the oracle): the colors of each listed row by its caption. */
  const fresh = () => {
    const colorsNow = createShownLegendRowColors({ state, readDrawnTracks }).value;
    return Object.fromEntries(active.value.legendEntries.value.map((entry) => [entry.caption, colorsNow.listed(entry)]));
  };
  const byCaption = () => Object.fromEntries(active.value.legendEntries.value.map((entry) => [entry.caption, colors.value.listed(entry)]));
  return { drawing, active, metadata, tracks, state, colors, shown, fresh, byCaption };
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
    ['a Result again', () => {
      state.svgContent.value = '<svg>again</svg>';
      state.svgContainer.value = mounted(svgOf([row('CDS', '#84b9ec', 0)]));
    }, { legend: 1, features: 1 }],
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

// H1 of the S2e review: the executor edits the mounted Legend in place (the surface element stays) and
// commits the edit (`commitActiveResultEdit` bumps `resultEditRevision`); the binder's ready root bumps
// `mountedResultRevision`. Python's rows are read again on each, so the panel shows what a new read shows.
const GC_TRACK = { slotId: 's1', kind: 'content', nt: 'GC', label: 'GC content' };
const gcFixture = (rows = []) => fixture({
  svg: svgOf([row('CDS', '#84b9ec', 0), row('tRNA', '#ddce76', 20), row('GC content', '#9e9e9e', 40), ...rows]),
  order: ['CDS', 'tRNA', 'GC content'], swatches: { ...SWATCHES, 'GC content': '#9e9e9e' },
  palette: { ...PALETTE, gc_content: '#00aa00' }, drawnTracks: [GC_TRACK]
});
const editorRow = (key, fill, y) => row(key, fill, y, { 'data-legend-owner': 'direct-editor' });
const featureLegend = (svg) => svg.querySelector('#feature_legend');
const svgOfState = (state) => state.svgContainer.value.querySelector('svg');

test('a Legend row the editor adds in place is read again, as a new read shows it', () => {
  const { drawing, state, fresh, byCaption } = gcFixture();
  assert.equal(byCaption()['GC content'], '#00aa00', 'the palette color of the GC content track');
  // The executor's add (`applyLegendOperations`, `legendAdds`) on the same mounted element, then its commit.
  const svg = svgOfState(state);
  const added = editorRow('GC content (2)', '#ff00ff', 60);
  added.parentElement = featureLegend(svg);
  featureLegend(svg).children.push(added);
  drawing.legendEntries.value = [...drawing.legendEntries.value, { caption: 'GC content (2)', originalCaption: 'GC content (2)', featureIds: [], color: '#ff00ff' }];
  state.resultEditRevision.value += 1;
  assert.equal(byCaption()['GC content'], '#9e9e9e', 'the track row is numbered again when the editor row exists');
  assert.deepEqual(byCaption(), fresh(), 'the colors a new read derives');
  assert.ok(displayedLegendRowContext(state, drawing).pythonRows.has('GC content (2)'), 'every caller reads the added row');
});

test('a Legend row the editor removes in place is read again, as a new read shows it', () => {
  const { drawing, state, fresh, byCaption } = gcFixture([editorRow('GC content (2)', '#ff00ff', 60)]);
  drawing.legendEntries.value = [...drawing.legendEntries.value, { caption: 'GC content (2)', originalCaption: 'GC content (2)', featureIds: [], color: '#ff00ff' }];
  assert.equal(byCaption()['GC content'], '#9e9e9e');
  // `restoreLegendStructure` removes the editor row from the same element; the binder's ready root counts.
  const legend = featureLegend(svgOfState(state));
  legend.children = legend.children.filter((child) => child.getAttribute('data-legend-key') !== 'GC content (2)');
  drawing.legendEntries.value = drawing.legendEntries.value.slice(0, 3);
  state.mountedResultRevision.value += 1;
  assert.equal(byCaption()['GC content'], '#00aa00', 'the palette color again');
  assert.deepEqual(byCaption(), fresh(), 'the colors a new read derives');
  assert.ok(!displayedLegendRowContext(state, drawing).pythonRows.has('GC content (2)'), 'every caller reads the row gone');
});

test('a text edit reads the mounted Legend once per change of its root, for the colors and every other reader', () => {
  const { drawing, metadata, state, colors } = fixture();
  const firstRows = state.displayedPythonLegendRows.value;
  // The Legend panel's colors and the other readers of `displayedLegendRowContext` (the compile, the
  // Legend editor, the popup, the rule actions), read after each step as the page reads them.
  const read = () => {
    void colors.value;
    for (let call = 0; call < 8; call += 1) displayedLegendRowContext(state, drawing);
  };
  read();
  const key = featureIdentityKeyOf(features[0]);
  // A label text edit with Auto Reflow on: the live edit's commit, the draft row, the rerendered Result's
  // text, metadata and surface, the Legend lists the binding writes, and the binder's ready root.
  const steps = [
    () => { state.resultEditRevision.value += 1; },
    () => { drawing.featureOverrides[key] = { labelText: 'dnaA' }; },
    () => { state.svgContent.value = '<svg>second</svg>'; },
    () => { metadata.value = metadataOf(); },
    () => { state.svgContainer.value = mounted(legendSvg()); },
    () => { drawing.legendEntries.value = entries(); state.originalLegendOrder.value = ['CDS', 'tRNA']; },
    () => { state.mountedResultRevision.value += 1; }
  ];
  assert.deepEqual(readsOf(() => steps.forEach((step) => { step(); read(); }), () => {}), { legend: 3, features: 1 },
    'one read per change of the root (the commit, the new surface, the ready root), none per reader');
  assert.equal(state.displayedPythonLegendRows.value, firstRows, 'equal rows keep the Map every reader holds');
});
