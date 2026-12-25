import assert from 'node:assert/strict';
import { cp, readFile, writeFile } from 'node:fs/promises';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { shownLegendRowColorsReader, withDrawings } from './helpers/drawing-state.mjs';
import { makeTempDir } from './helpers/temp-dir.cjs';

const repoRoot = process.cwd();
globalThis.CSS = { escape: (value) => String(value) };
const tempRoot = await makeTempDir('gbdraw-legend-sync-');
await cp(join(repoRoot, 'gbdraw', 'web', 'js', 'app'), join(tempRoot, 'app'), { recursive: true });
await cp(join(repoRoot, 'gbdraw', 'web', 'js', 'services'), join(tempRoot, 'services'), { recursive: true });
await cp(join(repoRoot, 'gbdraw', 'web', 'js', 'utils'), join(tempRoot, 'utils'), { recursive: true });
await cp(join(repoRoot, 'gbdraw', 'web', 'js', 'contracts'), join(tempRoot, 'contracts'), { recursive: true });
await cp(join(repoRoot, 'gbdraw', 'web', 'js', 'config.js'), join(tempRoot, 'config.js'));
// track-slot-display.js reads the generated size-class boundaries.
await cp(join(repoRoot, 'gbdraw', 'web', 'js', 'mode-profiles.generated.js'), join(tempRoot, 'mode-profiles.generated.js'));
// specific-color-rules.js reads the earlier palette rows a saved reset rule may be written in.
await cp(join(repoRoot, 'gbdraw', 'web', 'js', 'mode-slice-defaults.generated.js'), join(tempRoot, 'mode-slice-defaults.generated.js'));
await writeFile(join(tempRoot, 'package.json'), '{"type":"module"}\n', 'utf8');

const {
  buildLegendIntents,
  diffLegendIntents
} = await import(pathToFileURL(join(tempRoot, 'services', 'specific-color-rules.js')));
const {
  SPECIFIC_COLOR_FILE_OWNER,
  COMPARISON_LEGEND_SELECTOR,
  PAIRWISE_LEGEND_SELECTOR,
  getComparisonLegendGroup,
  getLegendChildById,
  isLegendOrderEdited,
  parseTransformXY
} = await import(
  pathToFileURL(join(tempRoot, 'services', 'legend-svg.js'))
);
const { createLegendEntryActions } = await import(
  pathToFileURL(join(tempRoot, 'app', 'legend', 'entry-actions.js'))
);
// The root's reader of the colors Legend rows show (app-setup.js); without a
// displayed Result, a row shows the color it records.
const { createShownLegendRowColors } = await import(pathToFileURL(join(tempRoot, 'app', 'candidate-render.js')));
const shownLegendRowColors = shownLegendRowColorsReader(createShownLegendRowColors);
// The root's reader without a displayed Result or its inventory: a row shows the color it holds.
const NO_DISPLAYED_RESULT = { svgContent: { value: null }, originalLegendOrder: { value: [] }, originalLegendColors: { value: {} } };
const { draftLegendRows, legendEditConfigLeaves, legendRowIds } = await import(pathToFileURL(join(tempRoot, 'services', 'legend-draft-rows.js')));
const { legendEntryKey } = await import(pathToFileURL(join(tempRoot, 'services', 'drawing', 'paint.js')));
const { installShownSetLegend } = await import(pathToFileURL(join(tempRoot, 'services', 'artifact-slot.js')));
const { normalizeStrokeOverrideMap } = await import(pathToFileURL(join(tempRoot, 'services', 'style-overrides.js')));
const { createLegendStrokeActions } = await import(
  pathToFileURL(join(tempRoot, 'app', 'legend', 'stroke-actions.js'))
);
const { createLegendSortActions } = await import(
  pathToFileURL(join(tempRoot, 'app', 'legend', 'sort-actions.js'))
);
assert.equal(SPECIFIC_COLOR_FILE_OWNER, 'specific-color-file');
assert.deepEqual(parseTransformXY('translate(12.5,-3.25)'), { x: 12.5, y: -3.25 });
assert.deepEqual(parseTransformXY('translate(.5 2e1)'), { x: 0.5, y: 20 });
assert.match(COMPARISON_LEGEND_SELECTOR, /^\[data-gbdraw-role="comparison-legend"\]/);
assert.doesNotMatch(PAIRWISE_LEGEND_SELECTOR, /conservation_identity_legend/);

const comparisonLegend = {
  id: 'pairwise_legend_h',
  getAttribute: (name) => name === 'data-gbdraw-role' ? 'comparison-legend' : null
};
const parent = { children: [comparisonLegend] };
assert.equal(getLegendChildById(parent, 'pairwise_legend'), comparisonLegend);
assert.equal(getComparisonLegendGroup(parent), comparisonLegend);

const svgStylesSource = await readFile(join(tempRoot, 'app', 'svg-styles.js'), 'utf8');
const repositionSource = await readFile(
  join(tempRoot, 'app', 'legend-layout', 'reposition-actions.js'),
  'utf8'
);
const legendLayoutSource = await readFile(join(tempRoot, 'app', 'legend-layout.js'), 'utf8');
const entryActionsSource = await readFile(
  join(tempRoot, 'app', 'legend', 'entry-actions.js'),
  'utf8'
);
const sortActionsSource = await readFile(join(tempRoot, 'app', 'legend', 'sort-actions.js'), 'utf8');
const colorActionsSource = await readFile(join(tempRoot, 'app', 'feature-editor', 'color-actions.js'), 'utf8');
const appSetupSource = await readFile(join(tempRoot, 'app', 'app-setup.js'), 'utf8');
// The editor intent and the Result binder steps the root wires.
const editorIntentSource = await readFile(join(tempRoot, 'app', 'editor-intent.js'), 'utf8');
const resultBinderSource = await readFile(join(tempRoot, 'app', 'mounted-result-binder.js'), 'utf8');
const watchersSource = await readFile(join(tempRoot, 'app', 'watchers.js'), 'utf8');
const configSource = await readFile(join(tempRoot, 'services', 'config.js'), 'utf8');
assert.match(svgStylesSource, /querySelectorAll\(PAIRWISE_LEGEND_SELECTOR\)/);
assert.match(repositionSource, /applyCompositionEdit/);
assert.match(repositionSource, /bindCompositionMetadata/);
assert.doesNotMatch(repositionSource, /data-horizontal-viewbox|data-vertical-viewbox/);
assert.doesNotMatch(repositionSource, /0\.025|0\.85|0\.875|0\.75/);
assert.match(
  legendLayoutSource,
  /resetAllPositions[\s\S]+resetCompositionUserDeltas[\s\S]+commitActiveResultEdit\('layout-position-reset'\)/
);
assert.match(entryActionsSource, /setLegendGeometryChangedHandler/);
// U3a A2a (R1): the Legend editor's writers edit the drawing's intent; only
// the Result executor writes Legend rows, shown through the root's port.
[['entry-actions', entryActionsSource], ['sort-actions', sortActionsSource], ['color-actions', colorActionsSource]]
  .forEach(([name, source]) => assert.doesNotMatch(
    source,
    /\.setAttribute\('data-legend-|\.appendChild\(|\.replaceWith\(|\borderLegendEntries\(|textContent = |\.remove\(\)/,
    `${name} writes no Legend row`
  ));
assert.match(appSetupSource, /deleteLegendEntry: editEditorIntent\(msg\('Delete legend item'\), deleteLegendEntry, \{ domains: \[\.\.\.LEGEND_STRUCTURE_DOMAINS, \.\.\.STROKE_DOMAINS\] \}\)/);
assert.match(editorIntentSource, /const restoreLegendItems = async \(label, restore\) => \{\n    if \(!await whenLegendFactsCurrent\(\)\) return false;\n    return runUndoable\(label,/);
[appSetupSource, editorIntentSource, resultBinderSource].forEach((source) => assert.doesNotMatch(
  source, /reconcileLegendEntries|prepareDisplayedResultLegend|hasRetiredResultLegend|legendChanged/
));
assert.match(
  appSetupSource,
  /setLegendGeometryChangedHandler\(legendLayout\.refreshLegendGeometry\)/
);
assert.match(
  resultBinderSource,
  /bindComposition\(context\)[\s\S]+captureBaseConfig\(\)/
);
assert.doesNotMatch(watchersSource, /captureBaseConfig/);
assert.match(configSource, /skipCaptureBaseConfig\.value = true;\s+applyResultsData/);
const sessionLegendSyncSource = resultBinderSource.match(
  /adoptLegend\(context\)[\s\S]*?\n    bindComposition/
)?.[0] || '';
assert.match(
  sessionLegendSyncSource,
  /const drawn = !context\.bindingOptions\.isIncrementalEdit\s*\|\| Boolean\(context\.bindingOptions\.replaceGeneratedLegend\);[\s\S]+extractLegendEntries\(\{\s*replaceGeneratedInventory: !selecting && drawn,/
);
assert.doesNotMatch(sessionLegendSyncSource, /initPyodide|addLegendEntry|removeLegendEntry/);
[appSetupSource, editorIntentSource, resultBinderSource].forEach((source) => assert.doesNotMatch(source, /restoreLoadedSessionLegendEntries/));
// Load reads a stored Legend's listed, dormant and deleted rows through one owner, which a Gallery publication's
// rebuilt request also reads them through (`readStoredLegendRows`).
assert.match(
  configSource,
  /const \{ entries, dormantEntries, deletedEntries \} = readStoredLegendRows\(legend, \{/
);
assert.doesNotMatch(configSource, /entry\.dormant !== true|dormant: _dormant|normalizeSessionLegendEntries/);
const sessionRequestSource = await readFile(join(tempRoot, 'services', 'session-request.js'), 'utf8');
assert.match(sessionRequestSource, /const rows = readStoredLegendRows\(legend, \{/);
const { readStoredLegendRows } = await import(pathToFileURL(join(repoRoot, 'gbdraw', 'web', 'js', 'services', 'stored-legend-rows.js')));
const storedRow = (key, fields = {}) => ({ caption: key, originalCaption: key, featureIds: [], ...fields });
assert.deepEqual(
  readStoredLegendRows({
    entries: [storedRow('a'), storedRow('b', { dormant: true }), storedRow('c', { dormant: false }), storedRow('a', { caption: 'A' })],
    dormantEntries: [storedRow('d')],
    deletedEntries: [storedRow('e')]
  }, { repairs: null, path: 'legend', captionRows: false, inventory: new Set(['a', 'b', 'c', 'd', 'e']), overrides: {} }),
  {
    // A later entry of a row is dropped (the first is kept); a dormant row loses its mark.
    entries: [storedRow('a'), storedRow('c', { dormant: false })],
    dormantEntries: [storedRow('d'), storedRow('b')],
    deletedEntries: [storedRow('e')]
  }
);

const rules = [
  { feat: 'CDS', qual: 'gene', val: 'a', color: '#112233', cap: 'Shared' },
  { feat: 'CDS', qual: 'product', val: 'b', color: '#112233', cap: 'Shared' }
];
const desired = buildLegendIntents(rules, { palette: {}, types: [] }).intents;
assert.deepEqual(desired, [{ caption: 'Shared', color: '#112233' }]);

const first = diffLegendIntents([], desired);
assert.deepEqual(first, {
  add: [{ caption: 'Shared', color: '#112233' }],
  update: [],
  remove: [],
  unchanged: []
});
const second = diffLegendIntents(first.add, desired);
assert.deepEqual(second, {
  add: [],
  update: [],
  remove: [],
  unchanged: [{ caption: 'Shared', color: '#112233' }]
});

assert.deepEqual(buildLegendIntents([
  { feat: 'CDS', qual: 'gene', val: 'a', color: '#112233', cap: 'Historical [#112233]' },
  { feat: 'CDS', qual: 'gene', val: 'b', color: '#445566', cap: 'Historical [#445566]' }
], { palette: {}, types: [] }).intents, [
  { caption: 'Historical [#112233]', color: '#112233' },
  { caption: 'Historical [#445566]', color: '#445566' }
]);

class MockElement {
  constructor(tagName, attributes = {}, textContent = '') {
    this.tagName = tagName;
    this.localName = tagName;
    this.attributes = new Map(Object.entries(attributes));
    this.children = [];
    this.parentElement = null;
    this.textContent = textContent;
  }

  get id() { return this.getAttribute('id') || ''; }
  getAttribute(name) { return this.attributes.has(name) ? this.attributes.get(name) : null; }
  hasAttribute(name) { return this.attributes.has(name); }
  setAttribute(name, value) { this.attributes.set(name, String(value)); }
  removeAttribute(name) { this.attributes.delete(name); }
  appendChild(child) {
    if (child.parentElement) {
      child.parentElement.children = child.parentElement.children.filter((entry) => entry !== child);
    }
    child.parentElement = this;
    this.children.push(child);
    return child;
  }
  remove() {
    if (!this.parentElement) return;
    this.parentElement.children = this.parentElement.children.filter((entry) => entry !== this);
    this.parentElement = null;
  }
  cloneNode(deep = false) {
    const clone = new MockElement(this.tagName, Object.fromEntries(this.attributes), this.textContent);
    if (deep) this.children.forEach((child) => clone.appendChild(child.cloneNode(true)));
    return clone;
  }
  matchesSelector(selector) {
    if (selector === 'text' || selector === 'path') return this.tagName === selector;
    if (selector === '[transform]') return this.hasAttribute('transform');
    if (selector === 'g[data-legend-key]') {
      return this.tagName === 'g' && this.hasAttribute('data-legend-key');
    }
    if (selector.startsWith('#')) return this.id === selector.slice(1);
    return false;
  }
  querySelectorAll(selector) {
    const matches = [];
    const visit = (node) => {
      node.children.forEach((child) => {
        if (child.matchesSelector(selector)) matches.push(child);
        visit(child);
      });
    };
    visit(this);
    return matches;
  }
  querySelector(selector) { return this.querySelectorAll(selector)[0] || null; }
  getElementById(id) { return this.id === id ? this : this.querySelector(`#${id}`); }
}

const mockLegendEntry = (caption, color, x) => {
  const group = new MockElement('g', { 'data-legend-key': caption });
  group.appendChild(new MockElement('path', { fill: color, transform: `translate(${x},7)` }));
  group.appendChild(new MockElement('text', { transform: `translate(${x + 22},7)` }, caption));
  return group;
};

{
  const ref = (value) => ({ value });
  const svg = new MockElement('svg');
  const legend = new MockElement('g', { id: 'legend' });
  const featureLegend = new MockElement('g', { id: 'feature_legend' });
  featureLegend.appendChild(mockLegendEntry('Alpha', '#112233', 0));
  featureLegend.appendChild(mockLegendEntry('Beta', '#445566', 70));
  legend.appendChild(featureLegend);
  svg.appendChild(legend);

  let dirtyMarks = 0;
  let layoutRefreshes = 0;
  const state = {
    results: ref([{ name: 'diagram.svg', content: 'unchanged' }]),
    selectedResultIndex: ref(0),
    svgContainer: ref({ querySelector: () => svg }),
    displayedResultMetadata: () => null, legendKeyIsStale: () => false, extractedFeatures: ref([]),
    adv: {},
    legendEntries: ref([
      { caption: 'Alpha', color: '#112233' },
      { caption: 'Beta', color: '#445566' }
    ]),
    deletedLegendEntries: ref([]),
    dormantLegendEntries: ref([]),
    originalLegendOrder: ref(['Alpha', 'Beta']),
    originalLegendColors: ref({ Alpha: '#112233', Beta: '#445566' }),
    legendStrokeOverrides: {},
    featureStrokeOverrides: {},
    legendColorOverrides: {},
    manualSpecificRules: [],
    skipCaptureBaseConfig: ref(false)
  };
  const actions = createLegendEntryActions({
    state: withDrawings(state),
    commitActiveResultEdit: () => {
      dirtyMarks += 1;
      return true;
    },
    readLegendRowColors: (drawing) => shownLegendRowColors({ ...NO_DISPLAYED_RESULT,
      originalLegendOrder: state.originalLegendOrder, originalLegendColors: state.originalLegendColors }, drawing, [])
  });
  // The layout owner lays the Legend out after a restore (zero shift).
  actions.setLegendGeometryChangedHandler(() => { layoutRefreshes += 1; });

  // U3a A2a: Delete and Restore write the drawing's intent only; the
  // composition root shows it on the Result through the port in one compile.
  // Gamma and Gamma (1) are editor rows a Session keeps from the retired Add
  // legend item (R15-2): no generated row has their captions.
  const shownRows = () => JSON.stringify(featureLegend.children.map((entry) => [
    [...entry.attributes], entry.children.map((child) => [[...child.attributes], child.textContent])
  ]));
  const drawnRows = shownRows();
  const listedRows = () => state.legendEntries.value.map((entry) => entry.caption);
  state.legendEntries.value = [
    ...state.legendEntries.value,
    { caption: 'Gamma', originalCaption: 'Gamma', color: '#778899', featureIds: [] },
    { caption: 'Gamma (1)', originalCaption: 'Gamma (1)', color: '#000000', featureIds: [] }
  ];
  assert.deepEqual(listedRows(), ['Alpha', 'Beta', 'Gamma', 'Gamma (1)']);
  assert.equal(actions.deleteLegendEntry(3), true);
  assert.equal(actions.deleteLegendEntry(0), true);
  assert.deepEqual(listedRows(), ['Beta', 'Gamma']);
  assert.deepEqual(state.deletedLegendEntries.value.map((entry) => entry.caption), ['Gamma (1)', 'Alpha']);
  // Restore returns a row at its place in the default order and names the
  // rows of Python's it returns, which the root asks Python for when the
  // Result lacks them (O-2); an editor row is the editor's own.
  assert.deepEqual(await actions.restoreDeletedLegendEntries([1]), ['Alpha']);
  assert.deepEqual(listedRows(), ['Alpha', 'Beta', 'Gamma']);
  assert.deepEqual(await actions.restoreDeletedLegendEntries(), []);
  assert.deepEqual(listedRows(), ['Alpha', 'Beta', 'Gamma', 'Gamma (1)']);
  assert.deepEqual(state.deletedLegendEntries.value, []);
  assert.equal(await actions.restoreDeletedLegendEntries(), false);
  assert.equal(shownRows(), drawnRows, 'the writers leave the Result to the executor');
  assert.equal(dirtyMarks, 0);
  assert.equal(layoutRefreshes, 0);

  featureLegend.children.forEach((entry) => { entry.parentElement = null; });
  featureLegend.children = [];
  featureLegend.appendChild(mockLegendEntry('Beta', '#abcdef', 0));
  featureLegend.appendChild(mockLegendEntry('Gamma', '#778899', 70));
  state.legendEntries.value = [
    {
      caption: 'Beta',
      color: '#abcdef',
      showStroke: true,
      featureIds: ['feature-safe']
    },
    {
      caption: 'Gamma',
      color: 'url(javascript:unsafe)',
      showStroke: true,
      featureIds: ['feature-unsafe']
    }
  ];
  // A new Result: the extraction writes its swatches (OV-282, OV-1725).
  actions.extractLegendEntries();
  const shown = shownLegendRowColors({ ...NO_DISPLAYED_RESULT,
    originalLegendOrder: state.originalLegendOrder, originalLegendColors: state.originalLegendColors }, state, []);
  assert.deepEqual(
    state.legendEntries.value.map((entry) => ({
      caption: entry.caption,
      color: entry.color,
      shown: shown.listed(entry),
      featureIds: entry.featureIds
    })),
    [
      {
        caption: 'Beta',
        color: undefined,
        shown: '#abcdef',
        featureIds: ['feature-safe']
      },
      {
        caption: 'Gamma',
        color: undefined,
        shown: '#778899',
        featureIds: ['feature-unsafe']
      }
    ],
    'the paint is the sanitized Result\'s, which no row of Python\'s holds (OV-282), and each row keeps the feature ids of its key (U3b)'
  );
  assert.equal(state.legendEntries.value.some((entry) => Object.hasOwn(entry, 'showStroke')), false,
    'the Stroke options disclosure is view state, not a Legend entry field (OV-157)');

  const noOpDirtyMarks = dirtyMarks;
  assert.equal(actions.updateLegendEntryColor(0, '#abcdef'), false);
  assert.equal(dirtyMarks, noOpDirtyMarks);

  // A Legend row stroke edit writes the intent only, from the stroke Python
  // drew on the swatch (its base record when the Result has one); the
  // composition root shows it through the executor (EU U2a).
  state.extractedFeatures = ref([]);
  const strokeActions = createLegendStrokeActions({ state: withDrawings(state) });
  const betaSwatch = featureLegend.children[0].querySelector('path');
  betaSwatch.setAttribute('stroke', '#999999');
  betaSwatch.setAttribute('data-gbdraw-base-stroke', 'gray');
  betaSwatch.setAttribute('stroke-width', '2');
  const strokeDirtyMarks = dirtyMarks;
  assert.equal(strokeActions.updateLegendEntryStrokeColor(0, '#222222'), true);
  assert.equal(strokeActions.updateLegendEntryStrokeColor(0, '#222222'), false);
  assert.equal(strokeActions.updateLegendEntryStrokeWidth(0, 2), true);
  assert.equal(strokeActions.updateLegendEntryStrokeWidth(0, 2), false);
  assert.deepEqual(state.legendStrokeOverrides.Beta, {
    originalStrokeColor: '#808080', originalStrokeWidth: 2, strokeColor: '#222222', strokeWidth: 2
  });
  assert.equal(betaSwatch.getAttribute('stroke'), '#999999', 'the action leaves the Result to the executor');
  assert.equal(dirtyMarks, strokeDirtyMarks);
  assert.equal(strokeActions.resetLegendEntryStroke(0), true);
  assert.deepEqual(state.legendStrokeOverrides, {});
  assert.equal(strokeActions.resetLegendEntryStroke(0), false);
  assert.equal(strokeActions.resetAllStrokes(), false);
  state.featureStrokeOverrides['record:0:feature:1'] = { strokeColor: '#222222' };
  assert.equal(strokeActions.resetAllStrokes(), true);
  assert.deepEqual(state.featureStrokeOverrides, {});
  assert.equal(dirtyMarks, strokeDirtyMarks);
  betaSwatch.removeAttribute('data-gbdraw-base-stroke');

  // The generated inventory follows the current diagram, independently of
  // explicitly owned rows and the default order of surviving categories.
  // The intent lists the editor row.
  state.legendEntries.value = [{ caption: 'Manual', originalCaption: 'Manual', color: '#884422', featureIds: [] }];
  state.originalLegendOrder.value = ['Alpha', 'Beta'];
  state.deletedLegendEntries.value = [{ caption: 'Deleted', originalCaption: 'Deleted' }];
  state.originalLegendOrder.value.push('Deleted');
  featureLegend.children.forEach(entry => { entry.parentElement = null; });
  featureLegend.children = [];
  featureLegend.appendChild(mockLegendEntry('Gamma', '#334455', 0));
  featureLegend.appendChild(mockLegendEntry('Beta', '#445566', 70));
  const manual = mockLegendEntry('Manual', '#884422', 140);
  manual.setAttribute('data-legend-owner', 'direct-editor');
  featureLegend.appendChild(manual);
  actions.extractLegendEntries();
  assert.deepEqual(state.originalLegendOrder.value, ['Alpha', 'Beta', 'Deleted']);
  actions.extractLegendEntries({ replaceGeneratedInventory: true });
  // No Move or Sort recorded the order as the user's own (`legendOrderEdited`), so the drawn order becomes the
  // default order; the deleted row keeps its place.
  assert.deepEqual(state.originalLegendOrder.value, ['Gamma', 'Beta', 'Deleted']);
  assert.deepEqual(state.legendEntries.value.map(e => e.caption), ['Gamma', 'Beta', 'Manual']);
  actions.extractLegendEntries();
  assert.deepEqual(state.originalLegendOrder.value, ['Gamma', 'Beta', 'Deleted']);
  featureLegend.children[0].remove();
  actions.extractLegendEntries();
  assert.deepEqual(state.originalLegendOrder.value, ['Gamma', 'Beta', 'Deleted']);
  actions.extractLegendEntries({ replaceGeneratedInventory: true });
  assert.deepEqual(state.originalLegendOrder.value, ['Beta', 'Deleted']);
  assert.deepEqual(state.legendEntries.value.map(e => e.caption), ['Beta', 'Manual']);
}

{
  // D-08 (PD-OI-063): without an order edit, Generate shows the renderer's
  // order, including a category it adds between existing ones, and the next
  // Generate replays no order. An edited order keeps being replayed.
  const { compileDirectEditorMutationPlan } = await import(
    pathToFileURL(join(tempRoot, 'app', 'candidate-render.js'))
  );
  const ref = (value) => ({ value });
  const svg = new MockElement('svg');
  const legend = new MockElement('g', { id: 'legend' });
  const featureLegend = new MockElement('g', { id: 'feature_legend' });
  legend.appendChild(featureLegend);
  svg.appendChild(legend);
  const render = (...captions) => {
    featureLegend.children.forEach(entry => { entry.parentElement = null; });
    featureLegend.children = [];
    captions.forEach((caption, index) => featureLegend.appendChild(mockLegendEntry(caption, '#112233', index * 70)));
  };
  const state = {
    results: ref([{ name: 'diagram.svg', content: 'unchanged' }]),
    selectedResultIndex: ref(0),
    svgContainer: ref({ querySelector: () => svg }),
    displayedResultMetadata: () => null, legendKeyIsStale: () => false, extractedFeatures: ref([]),
    adv: {},
    legendEntries: ref([]),
    deletedLegendEntries: ref([]),
    dormantLegendEntries: ref([]),
    originalLegendOrder: ref([]),
    originalLegendColors: ref({}),
    legendStrokeOverrides: {},
    legendColorOverrides: {},
    manualSpecificRules: [],
    skipCaptureBaseConfig: ref(false)
  };
  const actions = createLegendEntryActions({
    state: withDrawings(state),
    commitActiveResultEdit: () => true
  });
  const generate = (...rendered) => {
    const replayed = compileDirectEditorMutationPlan({
      catalogAdmission: { resultNames: ['diagram.svg'], renderedTargetsByOverrideKey: new Map(), resultIndexesByRenderedId: new Map() },
      legendEntries: state.legendEntries.value,
      originalLegendOrder: state.originalLegendOrder.value,
      legendOrderEdited: state.legendOrderEdited.value
    }).operationsByResult[0].legendOrder.map(({ captions }) => [...captions]);
    render(...rendered);
    actions.extractLegendEntries({ replaceGeneratedInventory: true });
    return replayed;
  };

  assert.deepEqual(generate('Core', 'Other'), []);
  assert.deepEqual(state.originalLegendOrder.value, ['Core', 'Other']);
  assert.deepEqual(generate('Core', 'Added', 'Other'), []);
  assert.deepEqual(state.originalLegendOrder.value, ['Core', 'Added', 'Other']);
  assert.deepEqual(generate('Core', 'Added', 'Other'), [], 'an unedited Legend order replays no order');

  // Sort Z-A, then Generate replays it; a new category follows the edited order.
  createLegendSortActions({ state: withDrawings(state), showLegendStructure: () => render(...state.legendEntries.value.map((entry) => entry.caption)) })
    .sortLegendEntries('desc');
  assert.equal(state.legendOrderEdited.value, true, 'the Sort records the order as the user\'s own');
  assert.deepEqual(generate('Other', 'Core', 'Added', 'Late'), [['Other', 'Core', 'Added']]);
  assert.deepEqual(state.originalLegendOrder.value, ['Core', 'Added', 'Other', 'Late']);
  assert.deepEqual(generate('Other', 'Core', 'Added', 'Late'), [['Other', 'Core', 'Added', 'Late']]);

  // B20 (D-07): a displayed batch Result that may still show an earlier edited
  // order receives the default order; Generate still replays none.
  render('Core', 'Added', 'Other', 'Late');
  actions.extractLegendEntries();
  const compile = (options) => compileDirectEditorMutationPlan({
    catalogAdmission: { resultNames: ['diagram.svg'], renderedTargetsByOverrideKey: new Map(), resultIndexesByRenderedId: new Map() },
    legendEntries: state.legendEntries.value,
    originalLegendOrder: ['Core', 'Added', 'Other', 'Late'],
    ...options
  }).operationsByResult[0].legendOrder.map(({ captions }) => [...captions]);
  assert.deepEqual(compile({}), []);
  assert.deepEqual(compile({ replayDefaultLegendOrder: ['Core', 'Added', 'Other', 'Late'] }), [['Core', 'Added', 'Other', 'Late']]);
}

{
  // B19 (D-07, D-08): a History step made on another batch Result gives the
  // displayed Result the step's shared Legend intent; it never gains an entry
  // only the other Result draws and keeps its own entries.
  const ref = (value) => ({ value });
  const svg = new MockElement('svg');
  const legend = new MockElement('g', { id: 'legend' });
  const featureLegend = new MockElement('g', { id: 'feature_legend' });
  legend.appendChild(featureLegend);
  svg.appendChild(legend);
  const render = (...captions) => {
    featureLegend.children.forEach(entry => { entry.parentElement = null; });
    featureLegend.children = [];
    captions.forEach((caption, index) => featureLegend.appendChild(mockLegendEntry(caption, '#112233', index * 70)));
  };
  const drawn = () => featureLegend.children.map((entry) => entry.getAttribute('data-legend-key'));
  const listed = () => state.legendEntries.value.map((entry) => entry.caption);
  const list = (...captions) => captions.map((caption) => ({ caption, originalCaption: caption, color: '#112233' }));
  const state = {
    results: ref([{ name: 'r1.svg', content: 'unchanged' }, { name: 'r2.svg', content: 'unchanged' }]),
    selectedResultIndex: ref(0),
    svgContainer: ref({ querySelector: () => svg }),
    displayedResultMetadata: () => null, legendKeyIsStale: () => false, extractedFeatures: ref([]),
    adv: {},
    legendEntries: ref([]),
    deletedLegendEntries: ref([]),
    dormantLegendEntries: ref([]),
    originalLegendOrder: ref(['Alpha', 'Beta']),
    originalLegendColors: ref({}),
    legendStrokeOverrides: {},
    legendColorOverrides: {},
    manualSpecificRules: [],
    skipCaptureBaseConfig: ref(false)
  };
  let commits = 0;
  const actions = createLegendEntryActions({
    state: withDrawings(state),
    commitActiveResultEdit: () => { commits += 1; return true; },
    readActiveResultIdentity: () => 'result-1'
  });
  // U3a A2a: the Legend owner writes the list the displayed Result shows into
  // the intent, and the port compiles it; it writes no row.
  const shownRows = () => JSON.stringify(featureLegend.children.map((entry) => [...entry.attributes]));
  // Result 1 draws Own1; Result 2 drew Only2 and was sorted Z-A, which Result 1
  // shows. Undo restores Result 2's list from before the sort.
  state.originalLegendOrder.value = ['Alpha', 'Beta', 'Own1'];
  actions.rememberResultInventory('result-2', ['Alpha', 'Beta', 'Only2']);
  render('Beta', 'Alpha', 'Own1');
  let drawnRows = shownRows();
  state.legendEntries.value = list('Alpha', 'Beta', 'Only2');
  assert.equal(actions.adoptRestoredLegend({ from: list('Only2', 'Beta', 'Alpha') }), true);
  assert.deepEqual(listed(), ['Alpha', 'Beta', 'Own1'], 'Undo lists Result 1 in its order, without the Result 2 entry');
  assert.equal(shownRows(), drawnRows);

  // Redo of a deletion made on Result 2 removes the entry here too, and its
  // Undo returns this Result's entry; Only2 never appears.
  render('Alpha', 'Beta', 'Own1');
  state.legendEntries.value = list('Alpha', 'Only2');
  actions.adoptRestoredLegend({ from: list('Alpha', 'Beta', 'Only2') });
  assert.deepEqual(listed(), ['Alpha', 'Own1']);
  featureLegend.children[1].setAttribute('display', 'none');
  state.legendEntries.value = list('Alpha', 'Beta', 'Only2');
  actions.adoptRestoredLegend({ from: list('Alpha', 'Only2') });
  assert.deepEqual(listed(), ['Alpha', 'Beta', 'Own1'], 'Undo returns the deleted entry to Result 1');
  featureLegend.children[1].removeAttribute('display');

  // A step that renames and recolors a shared entry renames and recolors it
  // here; an editor row the step adds is listed, after this Result's own. A
  // row of Python's the step leaves holds no color (OV-282).
  state.legendEntries.value = [
    { caption: 'A2', originalCaption: 'Alpha', color: '#445566' }, ...list('Beta', 'Only2', 'Mine')
  ];
  actions.adoptRestoredLegend({ from: list('Alpha', 'Beta', 'Only2') });
  assert.deepEqual(state.legendEntries.value.map(({ caption, originalCaption, color }) => [caption, originalCaption, color]), [
    ['A2', 'Alpha', '#445566'], ['Beta', 'Beta', undefined], ['Own1', 'Own1', undefined], ['Mine', 'Mine', '#112233']
  ]);

  // A list that describes the displayed Result installs as is.
  state.legendEntries.value = list('Own1', 'Beta', 'Alpha');
  assert.equal(actions.adoptRestoredLegend({ from: list('Alpha', 'Beta', 'Own1') }), false);
  assert.deepEqual(listed(), ['Own1', 'Beta', 'Alpha']);

  // Live Sort and Move write the order into the intent and show it through
  // the port once (R3); an order already listed shows nothing.
  let shows = 0;
  const sortActions = createLegendSortActions({
    state: withDrawings(state),
    showLegendStructure: () => { shows += 1; }
  });
  drawnRows = shownRows();
  sortActions.sortLegendEntries('asc');
  assert.deepEqual(listed(), ['Alpha', 'Beta', 'Own1']);
  assert.equal(shows, 1);
  sortActions.sortLegendEntries('asc');
  assert.equal(shows, 1, 'an order already listed records nothing');
  sortActions.moveLegendEntry(0, 1);
  assert.deepEqual(listed(), ['Beta', 'Alpha', 'Own1']);
  assert.equal(shows, 2);
  sortActions.sortLegendEntriesByDefault();
  assert.deepEqual(listed(), ['Alpha', 'Beta', 'Own1']);
  assert.equal(shows, 3);
  assert.equal(shownRows(), drawnRows);

  // Outside a batch the restored list describes the displayed Result, so it
  // installs as is whatever the step's other side lists (B19).
  state.results.value = [{ name: 'r1.svg', content: 'unchanged' }];
  state.legendEntries.value = list('Beta', 'Alpha', 'Only2');
  assert.equal(actions.adoptRestoredLegend({ from: list('Only2', 'Alpha', 'Beta') }), false);
  assert.deepEqual(listed(), ['Beta', 'Alpha', 'Only2']);
  assert.equal(commits, 0);
}

{
  // The order acts record whether the listed order is the user's own: Move
  // and Sort record it, a Move back to the default order and Default order
  // (also on a list already in the default order) clear it. The paint reset
  // (a new drawing, Reset this drawing's slice) clears it; Settings Reset keeps
  // the rows in their order, so it keeps the record with them.
  const { PAINT_SLICE, resetPaintEdits } = await import(pathToFileURL(join(tempRoot, 'services', 'drawing', 'paint.js')));
  const ref = (value) => ({ value });
  const row = (caption) => ({ caption, originalCaption: caption, color: '#112233' });
  const drawing = withDrawings({
    legendEntries: ref([row('CDS'), row('tRNA'), row('rRNA')]),
    originalLegendOrder: ref(['CDS', 'tRNA', 'rRNA'])
  });
  let shows = 0;
  const sortActions = createLegendSortActions({ state: drawing, showLegendStructure: () => { shows += 1; } });
  const listed = () => drawing.legendEntries.value.map((entry) => entry.caption);
  const edited = () => drawing.legendOrderEdited?.value;
  sortActions.moveLegendEntry(0, 2);
  assert.deepEqual([listed(), edited()], [['tRNA', 'rRNA', 'CDS'], true], 'Move records the user order');
  sortActions.moveLegendEntry(2, 0);
  assert.deepEqual([listed(), edited()], [['CDS', 'tRNA', 'rRNA'], false], 'a Move back to the default order is no edit');
  sortActions.sortLegendEntries('asc');
  assert.deepEqual([listed(), edited()], [['CDS', 'rRNA', 'tRNA'], true], 'Sort A-Z records the user order');
  sortActions.sortLegendEntriesByDefault();
  assert.deepEqual([listed(), edited()], [['CDS', 'tRNA', 'rRNA'], false], 'Default order clears the record');
  const before = shows;
  PAINT_SLICE.install(drawing.slices.paint, { legendOrderEdited: true });
  sortActions.sortLegendEntriesByDefault();
  assert.deepEqual([listed(), edited(), shows], [['CDS', 'tRNA', 'rRNA'], false, before + 1],
    'Default order on a list already in the default order clears the record and shows once');
  sortActions.sortLegendEntriesByDefault();
  assert.equal(shows, before + 1, 'Default order with nothing to change records nothing');
  sortActions.sortLegendEntries('desc');
  resetPaintEdits(drawing.slices.paint);
  assert.deepEqual([listed(), edited()], [['tRNA', 'rRNA', 'CDS'], true], 'Settings Reset keeps the rows and their record');
  PAINT_SLICE.reset(drawing.slices.paint);
  assert.deepEqual([listed(), edited()], [[], false], 'the paint reset clears the rows and the record');
}

{
  // OV-47: each batch Result has its own generated Legend order. A draw made
  // while Result 2 is displayed does not replace the order of Result 1, which
  // is read from its Legend when it is displayed first, and each Result gets
  // its own order back when it is displayed again.
  const ref = (value) => ({ value });
  const svg = new MockElement('svg');
  const legend = new MockElement('g', { id: 'legend' });
  const featureLegend = new MockElement('g', { id: 'feature_legend' });
  legend.appendChild(featureLegend);
  svg.appendChild(legend);
  const render = (...captions) => {
    featureLegend.children.forEach(entry => { entry.parentElement = null; });
    featureLegend.children = [];
    captions.forEach((caption, index) => featureLegend.appendChild(mockLegendEntry(caption, '#112233', index * 70)));
  };
  const state = {
    results: ref([{ name: 'r1.svg', content: 'unchanged' }, { name: 'r2.svg', content: 'unchanged' }]),
    selectedResultIndex: ref(0),
    svgContainer: ref({ querySelector: () => svg }),
    displayedResultMetadata: () => null, legendKeyIsStale: () => false, extractedFeatures: ref([]),
    adv: {},
    legendEntries: ref([]),
    deletedLegendEntries: ref([]),
    dormantLegendEntries: ref([]),
    originalLegendOrder: ref([]),
    originalLegendColors: ref({}),
    legendStrokeOverrides: {},
    legendColorOverrides: {},
    manualSpecificRules: [],
    skipCaptureBaseConfig: ref(false)
  };
  let identity = 'result-2';
  const live = ['result-1', 'result-2'];
  const actions = createLegendEntryActions({
    state: withDrawings(state),
    commitActiveResultEdit: () => true,
    readActiveResultIdentity: () => identity
  });
  // Generate draws while Result 2 is displayed: it keeps Result 2's order.
  render('Rule', 'Other', 'tRNA', 'GC');
  actions.extractLegendEntries({ replaceGeneratedInventory: true, liveResultIdentities: live });
  assert.deepEqual(state.originalLegendOrder.value, ['Rule', 'Other', 'tRNA', 'GC']);
  // Result 1 is displayed first: its order is read before any projection, and
  // the inventory of Result 2 is not its own.
  render('CDS', 'tRNA', 'GC');
  identity = 'result-1';
  assert.deepEqual(actions.captureResultInventory(svg, { resultIdentity: 'result-1', liveResultIdentities: live }), ['CDS', 'tRNA', 'GC']);
  actions.adoptResultInventory('result-1');
  assert.deepEqual(state.originalLegendOrder.value, ['CDS', 'tRNA', 'GC']);
  // Result 2 comes back with its own inventory, not Result 1's.
  identity = 'result-2';
  assert.deepEqual(actions.captureResultInventory(svg, { resultIdentity: 'result-2', liveResultIdentities: live }), ['Rule', 'Other', 'tRNA', 'GC']);
  actions.adoptResultInventory('result-2');
  assert.deepEqual(state.originalLegendOrder.value, ['Rule', 'Other', 'tRNA', 'GC']);
  // A Result that no longer exists is forgotten.
  actions.captureResultInventory(svg, { resultIdentity: 'result-2', liveResultIdentities: ['result-2'] });
  identity = 'result-1';
  render('Z', 'CDS');
  assert.deepEqual(actions.captureResultInventory(svg, { resultIdentity: 'result-1', liveResultIdentities: ['result-1', 'result-2'] }), ['Z', 'CDS']);
  // A draw that replays an edited order shows it on the other Results, whose
  // order is then the displayed one with their own entries after it.
  state.originalLegendOrder.value = ['A', 'B'];
  render('B', 'A');
  actions.extractLegendEntries();
  // The Move that listed B first recorded the order as the user's own.
  state.legendOrderEdited.value = true;
  identity = 'result-2';
  actions.extractLegendEntries({ replaceGeneratedInventory: true, liveResultIdentities: ['result-1', 'result-2', 'result-3'] });
  render('B', 'A', 'Own');
  assert.deepEqual(
    actions.captureResultInventory(svg, { resultIdentity: 'result-3', liveResultIdentities: ['result-1', 'result-2', 'result-3'] }),
    ['A', 'B', 'Own'],
    'a Result drawn with a replayed edited order keeps the displayed default order'
  );
  // OV-348: a Result arriving from the other diagram mode brings the inventory
  // it left with (a live Legend rename changed it in place), which replaces
  // the copy stored when it was last displayed.
  actions.rememberResultInventory('result-3', ['A', 'Coding', 'Own']);
  actions.adoptResultInventory('result-3');
  assert.deepEqual(state.originalLegendOrder.value, ['A', 'Coding', 'Own']);
  // OV-3282: an artifact install of a set showing no Result installs no
  // inventory (`installShownSetLegend`); each Result keeps its own for when it
  // is displayed again.
  const shownResults = state.results.value;
  state.results.value = [];
  installShownSetLegend(state, { originalOrder: ['A', 'Coding', 'Own'], originalColors: {} });
  assert.deepEqual(state.originalLegendOrder.value, []);
  state.results.value = shownResults;
  actions.adoptResultInventory('result-3');
  assert.deepEqual(state.originalLegendOrder.value, ['A', 'Coding', 'Own']);
}

{
  // U3a (L1): a Result whose rows the executor reordered keeps Python's order
  // as a record, which its inventory reads; a row a Legend delete hid is not
  // listed.
  const ref = (value) => ({ value });
  const svg = new MockElement('svg');
  const legend = new MockElement('g', { id: 'legend' });
  const featureLegend = new MockElement('g', { id: 'feature_legend' });
  legend.appendChild(featureLegend);
  svg.appendChild(legend);
  ['tRNA', 'CDS', 'GC'].forEach((caption, index) => featureLegend.appendChild(mockLegendEntry(caption, '#112233', index * 70)));
  featureLegend.setAttribute('data-gbdraw-base-legend-order', JSON.stringify(['CDS', 'tRNA', 'GC']));
  const state = {
    results: ref([{ name: 'r1.svg', content: 'unchanged' }]),
    selectedResultIndex: ref(0),
    svgContainer: ref({ querySelector: () => svg }),
    displayedResultMetadata: () => null, legendKeyIsStale: () => false, extractedFeatures: ref([]),
    adv: {},
    legendEntries: ref([]),
    deletedLegendEntries: ref([]),
    dormantLegendEntries: ref([]),
    originalLegendOrder: ref(['CDS', 'tRNA', 'GC']),
    originalLegendColors: ref({}),
    legendStrokeOverrides: {},
    legendColorOverrides: {},
    manualSpecificRules: [],
    skipCaptureBaseConfig: ref(false)
  };
  const actions = createLegendEntryActions({
    state: withDrawings(state), commitActiveResultEdit: () => true, readActiveResultIdentity: () => 'result-1'
  });
  assert.deepEqual(actions.captureResultInventory(svg, { resultIdentity: 'result-1', liveResultIdentities: ['result-1'] }), ['CDS', 'tRNA', 'GC']);
  featureLegend.children[0].setAttribute('display', 'none');
  actions.extractLegendEntries();
  assert.deepEqual(state.legendEntries.value.map((entry) => entry.caption), ['CDS', 'GC']);
}

{
  // U3b B2: the Legend list is the intent's view of the Result's rows (one
  // direction). A row is Python's key (its record), listed unless the intent
  // deletes that key and named by the intent's rename of it; the Result gives
  // the rows' order and the paint the executor showed.
  const ref = (value) => ({ value });
  const svg = new MockElement('svg');
  const legend = new MockElement('g', { id: 'legend' });
  const featureLegend = new MockElement('g', { id: 'feature_legend' });
  legend.appendChild(featureLegend);
  svg.appendChild(legend);
  const row = (caption, color, index, attributes = {}) => {
    const entry = mockLegendEntry(caption, color, index * 70);
    Object.entries(attributes).forEach(([name, value]) => entry.setAttribute(name, value));
    featureLegend.appendChild(entry);
    return entry;
  };
  const state = {
    results: ref([{ name: 'r1.svg', content: 'unchanged' }]),
    selectedResultIndex: ref(0),
    svgContainer: ref({ querySelector: () => svg }),
    displayedResultMetadata: () => null, legendKeyIsStale: () => false, extractedFeatures: ref([]),
    adv: {},
    legendEntries: ref([
      { caption: 'CDS', originalCaption: 'CDS', color: '#111111', featureIds: ['cds-1'] },
      { caption: 'Skew+', originalCaption: 'GC skew (+)', color: '#6dded3', featureIds: [] }
    ]),
    deletedLegendEntries: ref([]),
    dormantLegendEntries: ref([]),
    originalLegendOrder: ref(['CDS', 'GC skew (+)']),
    originalLegendColors: ref({}),
    legendStrokeOverrides: {},
    legendColorOverrides: {},
    manualSpecificRules: [],
    skipCaptureBaseConfig: ref(false)
  };
  const actions = createLegendEntryActions({
    state: withDrawings(state), commitActiveResultEdit: () => true, readActiveResultIdentity: () => 'result-1'
  });
  const listed = () => state.legendEntries.value.map(({ caption, originalCaption, color, featureIds }) => (
    [caption, originalCaption, color, featureIds]
  ));
  // OV-243: a palette change gives the renamed GC skew row another color at
  // Generate; the row stays the rename of Python's "GC skew (+)", so the next
  // Generate renames it again.
  row('CDS', '#222222', 0);
  row('Skew+', '#80b1d3', 1, { 'data-gbdraw-base-data-legend-key': 'GC skew (+)' });
  actions.extractLegendEntries({ replaceGeneratedInventory: true });
  // A row of Python's holds no color: its swatch is the Result's (OV-282).
  assert.deepEqual(listed(), [['CDS', 'CDS', undefined, ['cds-1']], ['Skew+', 'GC skew (+)', undefined, []]]);
  assert.deepEqual(state.originalLegendOrder.value, ['CDS', 'GC skew (+)']);

  // A Result that differs from the intent only in its DOM leaves the list to
  // the intent: a row renamed without the intent keeps its name, a row hidden
  // without a delete is listed, a row the intent deletes is not, nor an
  // editor row the intent does not list, nor a row a rule commit retired.
  featureLegend.children.forEach((entry) => { entry.parentElement = null; });
  featureLegend.children = [];
  state.legendEntries.value = [
    { caption: 'Alpha', originalCaption: 'Alpha', color: '#112233', featureIds: [] },
    { caption: 'Beta', originalCaption: 'Beta', color: '#445566', featureIds: [] },
    { caption: 'Gamma', originalCaption: 'Gamma', color: '#778899', featureIds: [] }
  ];
  state.deletedLegendEntries.value = [{ caption: 'Gamma', originalCaption: 'Gamma', color: '#778899' }];
  state.originalLegendOrder.value = ['Alpha', 'Beta', 'Gamma', 'Retired'];
  row('Stale', '#112233', 0, { 'data-gbdraw-base-data-legend-key': 'Alpha' });
  row('Beta', '#445566', 1, { display: 'none', 'data-gbdraw-base-display': '' });
  row('Gamma', '#778899', 2);
  row('Manual', '#884422', 3, { 'data-legend-owner': 'direct-editor' });
  row('Retired', '#aa0000', 4, { display: 'none' });
  state.legendEntries.value = [...state.legendEntries.value];
  actions.extractLegendEntries();
  assert.deepEqual(listed().map(([caption, originalCaption]) => [caption, originalCaption]), [['Alpha', 'Alpha'], ['Beta', 'Beta']]);

  const named = () => listed().map(([caption, originalCaption]) => [caption, originalCaption]);
  const redraw = (entries, { deleted = [], dormant = [], inventory }, ...shown) => {
    featureLegend.children.forEach((entry) => { entry.parentElement = null; });
    featureLegend.children = [];
    state.legendEntries.value = entries;
    state.deletedLegendEntries.value = deleted;
    state.dormantLegendEntries.value = dormant;
    state.originalLegendOrder.value = inventory;
    shown.forEach(([caption, color, attributes], index) => row(caption, color, index, attributes));
  };
  const cds = { caption: 'CDS', originalCaption: 'CDS', color: '#111111', featureIds: [] };
  const skewRenamed = { caption: 'GC skew (-)', originalCaption: 'GC skew (+)', color: '#6dded3', featureIds: [] };
  const skewMinusDeleted = { deleted: [{ caption: 'GC skew (-)', originalCaption: 'GC skew (-)', color: '#aa0000' }], inventory: ['CDS', 'GC skew (+)', 'GC skew (-)'] };
  // Review M1: Remove "GC skew (-)", rename "GC skew (+)" to "GC skew (-)",
  // Generate. Python's hidden "GC skew (-)" row has no key record; another
  // row of the Result is Python's "GC skew (+)", so the hidden row is not
  // that rename and stays deleted: the row is listed once.
  redraw([cds, skewRenamed], skewMinusDeleted,
    ['CDS', '#111111'],
    ['GC skew (-)', '#6dded3', { 'data-gbdraw-base-data-legend-key': 'GC skew (+)' }],
    ['GC skew (-)', '#aa0000', { display: 'none', 'data-gbdraw-base-display': '' }]);
  actions.extractLegendEntries({ replaceGeneratedInventory: true });
  assert.deepEqual(named(), [['CDS', 'CDS'], ['GC skew (-)', 'GC skew (+)']]);
  // A Result saved before U3a shows the rename without a record and lacks
  // the deleted row: the row is the rename of the intent entry that names it.
  redraw([cds, skewRenamed], skewMinusDeleted, ['CDS', '#111111'], ['GC skew (-)', '#6dded3']);
  actions.extractLegendEntries();
  assert.deepEqual(named(), [['CDS', 'CDS'], ['GC skew (-)', 'GC skew (+)']]);
  // Review L1: a listed entry that names "tRNA" unrenamed outranks a dormant
  // rename of it, as the compile drops that dormant entry; the list names the
  // row as Generate draws it.
  redraw([cds, { caption: 'tRNA', originalCaption: 'tRNA', color: '#222222', featureIds: [] }], {
    dormant: [{ caption: 'T', originalCaption: 'tRNA', color: '#222222', featureIds: [] }], inventory: ['CDS', 'tRNA']
  }, ['CDS', '#111111'], ['tRNA', '#222222']);
  actions.extractLegendEntries();
  assert.deepEqual(named(), [['CDS', 'CDS'], ['tRNA', 'tRNA']]);
  // OV-4816: a Generate under Legend position none draws no Legend; each rename waits in the drawing, as for a row
  // the Result leaves out (OV-120), so the Generate that draws the Legend again names the rows so.
  const gcRenamed = { caption: 'GC pct', originalCaption: 'GC content', color: '#a1a1a1', featureIds: [] };
  redraw([cds, gcRenamed, skewRenamed], { inventory: ['CDS', 'GC content', 'GC skew (+)'] });
  state.svgContainer.value = { querySelector: () => new MockElement('svg') };
  actions.extractLegendEntries({ replaceGeneratedInventory: true });
  assert.deepEqual(state.dormantLegendEntries.value.map(({ caption, originalCaption }) => [caption, originalCaption]),
    [['GC pct', 'GC content'], ['GC skew (-)', 'GC skew (+)']], 'Legend none keeps the renames');
  state.svgContainer.value = { querySelector: () => svg };
  featureLegend.children.forEach((entry) => { entry.parentElement = null; });
  featureLegend.children = [];
  [['CDS', '#111111'], ['GC content', '#a1a1a1'], ['GC skew (+)', '#6dded3']].forEach(([caption, color], index) => row(caption, color, index));
  actions.extractLegendEntries({ replaceGeneratedInventory: true });
  assert.deepEqual(named(), [['CDS', 'CDS'], ['GC pct', 'GC content'], ['GC skew (-)', 'GC skew (+)']], 'the Legend back names the rows');
}

{
  // U3a A2a (gaps 1 and 2): the Legend rows of a rule commit are intent. The
  // diff, the OV-158 replacement of a renamed row (a re-key of its records),
  // and the D-29 placement of a split row are computed on the listed rows; `apply`
  // writes them and names the rows the displayed Result shows at once: a
  // rule's new row where the Result lacks it, before the row it replaces, and
  // the retired row of a removed or renamed rule, which Python drew.
  const ref = (value) => ({ value });
  const svg = new MockElement('svg');
  const legend = new MockElement('g', { id: 'legend' });
  const featureLegend = new MockElement('g', { id: 'feature_legend' });
  [['CDS', '#112233'], ['Old', '#aa0000'], ['tRNA', '#334455']]
    .forEach(([caption, color], index) => featureLegend.appendChild(mockLegendEntry(caption, color, index * 70)));
  legend.appendChild(featureLegend);
  svg.appendChild(legend);
  const shownRows = () => JSON.stringify(featureLegend.children.map((entry) => [
    [...entry.attributes], entry.children.map((child) => [[...child.attributes], child.textContent])
  ]));
  const state = {
    results: ref([{ name: 'r1.svg', content: 'unchanged' }]),
    selectedResultIndex: ref(0),
    svgContainer: ref({ querySelector: () => svg }),
    displayedResultMetadata: () => null, legendKeyIsStale: () => false, extractedFeatures: ref([]),
    adv: {},
    legendEntries: ref([
      { caption: 'CDS', originalCaption: 'CDS', color: '#112233' },
      { caption: 'Old', originalCaption: 'Old', color: '#aa0000' },
      { caption: 'tRNA', originalCaption: 'tRNA', color: '#334455' }
    ]),
    deletedLegendEntries: ref([]),
    dormantLegendEntries: ref([]),
    originalLegendOrder: ref(['CDS', 'Old', 'tRNA']),
    originalLegendColors: ref({}),
    legendStrokeOverrides: {},
    legendColorOverrides: {},
    addedLegendCaptions: ref(new Set()),
    manualSpecificRules: [],
    skipCaptureBaseConfig: ref(false)
  };
  let commits = 0;
  const actions = createLegendEntryActions({
    state: withDrawings(state), commitActiveResultEdit: () => { commits += 1; return true; }, readActiveResultIdentity: () => 'result-1',
    readLegendRowColors: (drawing) => shownLegendRowColors(NO_DISPLAYED_RESULT, drawing, [])
  });
  const listed = () => state.legendEntries.value.map(({ caption, color }) => [caption, color]);
  const drawnRows = shownRows();
  const renamed = await actions.prepareFileLegendEntries([{ caption: 'New', color: '#aa0000' }], {
    ownedKeys: new Set(['Old']),
    rekeyed: new Map([['Old', 'New']])
  });
  assert.deepEqual(renamed.diff, {
    add: [{ caption: 'New', color: '#aa0000' }], update: [], remove: [{ caption: 'Old', color: '#aa0000' }], unchanged: []
  });
  assert.equal(renamed.isCurrent(), true);
  assert.deepEqual(renamed.apply(), { add: [{ caption: 'New', color: '#aa0000', before: 'Old' }], retire: ['Old'] });
  assert.deepEqual(listed(), [['CDS', '#112233'], ['New', '#aa0000'], ['tRNA', '#334455']]);
  // D-29: a row split off goes right after the row of its name, before the
  // row that followed it.
  const split = await actions.prepareFileLegendEntries([{ caption: 'New', color: '#aa0000' }, { caption: 'CDS [#00aa00]', name: 'CDS', color: '#00aa00' }], {
    ownedKeys: new Set(['New']),
    placement: { caption: 'CDS [#00aa00]', after: 'CDS' }
  });
  assert.deepEqual(split.apply(), { add: [{ caption: 'CDS [#00aa00]', name: 'CDS', color: '#00aa00', before: 'New' }], retire: [] });
  assert.deepEqual(listed(), [['CDS', '#112233'], ['CDS [#00aa00]', '#00aa00'], ['New', '#aa0000'], ['tRNA', '#334455']]);
  // That place is the user's order, which the commit records as a Move does, so the redraw and Generate replay it.
  assert.equal(state.legendOrderEdited.value, true, 'the split row\'s place is recorded as the user\'s order');
  state.legendEntries.value = state.legendEntries.value.filter(({ caption }) => caption !== 'CDS [#00aa00]');
  state.legendOrderEdited.value = false;
  // OV-2194, OV-2247 (Owner 2026-10-29): the rows go where Python's answer
  // puts them (the keys of its feature rows in Legend order). A row the commit
  // adds goes before the first listed row the answer puts after it, and the
  // Result shows it there; in the default order an old row the answer moves
  // takes its place too, among the places of the answer's rows.
  const listedRows = state.legendEntries.value;
  const twoNews = [{ caption: 'New', color: '#aa0000' }, { caption: 'Newer', color: '#aa0000' }];
  // Rows in Python's order are no edit (D-08): the inventory takes the
  // answer's order and the placed rows (with a deleted row it still holds), so
  // the list stays the default order, and Generate replays no order on
  // another Result.
  const inventory = state.originalLegendOrder.value;
  // An old row the answer moves is shown in the answer's order at once
  // (`order`), and the commit asks for the rerender (`reorders`), which keeps it.
  for (const [name, order, before, rows, nextInventory, moves] of [
    ['a split row', ['CDS', 'Newer', 'New', 'tRNA'], 'New', ['CDS', 'Newer', 'New', 'tRNA'], ['CDS', 'Gone', 'Newer', 'New', 'tRNA'], false],
    ['an old row that moves', ['CDS', 'Newer', 'tRNA', 'New'], 'tRNA', ['CDS', 'Newer', 'tRNA', 'New'], ['CDS', 'Gone', 'Newer', 'tRNA', 'New'], true]
  ]) {
    state.legendEntries.value = listedRows;
    state.originalLegendOrder.value = [...inventory.slice(0, 1), 'Gone', ...inventory.slice(1)];
    const placed = await actions.prepareFileLegendEntries(twoNews, {
      ownedKeys: new Set(['New']), legendOrder: order
    });
    assert.equal(placed.reorders, moves, name);
    assert.deepEqual(placed.apply(), {
      add: [{ caption: 'Newer', color: '#aa0000', before }], retire: [], ...(moves ? { order: rows } : {})
    }, name);
    assert.deepEqual(listed().map(([caption]) => caption), rows, name);
    assert.deepEqual(state.originalLegendOrder.value, nextInventory, name);
    assert.equal(isLegendOrderEdited(state.legendEntries.value, state.originalLegendOrder.value), false, name);
  }
  // In an edited order, which Generate replays (PD-OI-063), the old rows stay,
  // and so does the inventory.
  state.originalLegendOrder.value = [...inventory];
  state.legendEntries.value = [listedRows[2], listedRows[0], listedRows[1]];
  // The Move that listed tRNA first recorded the order as the user's own (OV-4136).
  state.legendOrderEdited.value = true;
  const edited = await actions.prepareFileLegendEntries(twoNews, {
    ownedKeys: new Set(['New']), legendOrder: ['CDS', 'Newer', 'New', 'tRNA']
  });
  assert.deepEqual(edited.apply(), { add: [{ caption: 'Newer', color: '#aa0000', before: 'tRNA' }], retire: [] });
  assert.deepEqual(listed().map(([caption]) => caption), ['Newer', 'tRNA', 'CDS', 'New']);
  assert.deepEqual(state.originalLegendOrder.value, inventory);
  state.legendEntries.value = listedRows;
  state.legendOrderEdited.value = false;
  // A rule color change draws no row; a listed row the rules do not own keeps
  // its color or stops the commit.
  const recolored = await actions.prepareFileLegendEntries([{ caption: 'New', color: '#00aa00' }], {
    ownedKeys: new Set(['New'])
  });
  assert.deepEqual(recolored.diff.update, [{ caption: 'New', color: '#00aa00' }]);
  assert.equal(recolored.apply(), null);
  // The row of Python's shows its rules' color once the caller writes them (`createShownLegendRowColors`); the
  // commit writes none into it (OV-282).
  assert.equal(state.legendEntries.value[1], listedRows[1]);
  const rules = state.manualSpecificRules;
  state.manualSpecificRules = [{ feat: 'CDS', qual: 'gene', val: 'new', color: '#00aa00', cap: 'New' }];
  const shownOnResult = shownLegendRowColors({
    // The spread drops the state's non-enumerable members: the Legend rows `withDrawings` built over its surface.
    ...state, displayedPythonLegendRows: state.displayedPythonLegendRows,
    svgContent: { value: '<svg/>' }, extractedFeatures: ref([{ type: 'CDS', svg_id: 'cds', qualifiers: { gene: ['new'] } }])
  }, withDrawings(state).activeDrawing(), []);
  assert.deepEqual(shownOnResult.listed(state.legendEntries.value[1]), '#00aa00');
  state.manualSpecificRules = rules;
  await assert.rejects(
    actions.prepareFileLegendEntries([{ caption: 'tRNA', color: '#000000' }]),
    // OV-644: a typed refusal that names no row key.
    (error) => error.code === 'LEGEND_ROW_CONFLICT' && !String(error.message).includes('tRNA')
  );
  const reused = await actions.prepareFileLegendEntries([{ caption: 'tRNA', color: '#334455' }]);
  assert.deepEqual(reused.diff.unchanged, [{ caption: 'tRNA', color: '#334455' }]);
  assert.equal(reused.apply(), null);
  assert.equal(shownRows(), drawnRows, 'a rule commit leaves the Result to the executor');
  assert.equal(commits, 0);
  // OV-4375 (OV-2264): in the default order, a re-keyed row that Python's answer
  // moves (its first drawing rule is now after another row's) is a kept row the
  // answer moves: the Result shows the answer's order at once (`order`), the
  // inventory takes it, the commit asks for the rerender (`reorders`), and the
  // order stays the default one, not the user's.
  state.legendEntries.value = listedRows;
  state.originalLegendOrder.value = ['CDS', 'New', 'tRNA'];
  state.legendOrderEdited.value = false;
  const rekeyedRow = await actions.prepareFileLegendEntries([{ caption: 'New [#aa0000]', name: 'New', color: '#aa0000' }], {
    ownedKeys: new Set(['New']), rekeyed: new Map([['New', 'New [#aa0000]']]), legendOrder: ['CDS', 'tRNA', 'New [#aa0000]']
  });
  assert.equal(rekeyedRow.reorders, true, 'the re-keyed row the answer moves asks for the rerender');
  assert.deepEqual(rekeyedRow.apply(), {
    add: [{ caption: 'New [#aa0000]', name: 'New', color: '#aa0000', before: 'New' }], retire: ['New'],
    order: ['CDS', 'tRNA', 'New [#aa0000]']
  });
  assert.deepEqual(listed().map(([caption]) => caption), ['CDS', 'tRNA', 'New [#aa0000]']);
  assert.deepEqual(state.originalLegendOrder.value, ['CDS', 'tRNA', 'New [#aa0000]']);
  assert.equal(state.legendOrderEdited.value, false, 'Python\'s order is no edit of the Legend order');
}

{
  // OV-3783, V-OD27 (review R2 findings 3 and 4): a rule commit that stops drawing a renamed type row keeps its name
  // dormant while the type still has a default row after the commit (`defaultRowOf`, which the rule owner reads from
  // the next table; tests/web/specific-color-actions.test.mjs): a captioned rule takes some of the CDS features, and
  // Python draws the rest in the type's "other" row, which it names by the type's name. A Merge of the whole row into
  // another row's rules leaves the type no default row: the name retires, as before OV-3783, also when the commit
  // names no next table.
  const ref = (value) => ({ value });
  const svg = new MockElement('svg');
  const legend = new MockElement('g', { id: 'legend' });
  const featureLegend = new MockElement('g', { id: 'feature_legend' });
  [['CDS', '#112233'], ['tRNA', '#334455']]
    .forEach(([caption, color], index) => featureLegend.appendChild(mockLegendEntry(caption, color, index * 70)));
  legend.appendChild(featureLegend);
  svg.appendChild(legend);
  const commit = async (defaultRowOf) => {
    const state = {
      results: ref([{ name: 'r1.svg', content: 'unchanged' }]), selectedResultIndex: ref(0),
      svgContainer: ref({ querySelector: () => svg }), displayedResultMetadata: () => null, extractedFeatures: ref([]), adv: {},
      legendEntries: ref([
        { caption: 'Coding', originalCaption: 'CDS', color: '#112233' }, { caption: 'tRNA', originalCaption: 'tRNA', color: '#334455' }
      ]),
      deletedLegendEntries: ref([]), dormantLegendEntries: ref([]), originalLegendOrder: ref(['CDS', 'tRNA']), originalLegendColors: ref({}),
      legendStrokeOverrides: {}, legendColorOverrides: {}, addedLegendCaptions: ref(new Set()), manualSpecificRules: [],
      skipCaptureBaseConfig: ref(false)
    };
    const actions = createLegendEntryActions({
      state: withDrawings(state), commitActiveResultEdit: () => true, readActiveResultIdentity: () => 'result-1',
      readLegendRowColors: (drawing) => shownLegendRowColors(NO_DISPLAYED_RESULT, drawing, [])
    });
    const prepared = await actions.prepareFileLegendEntries([{ caption: 'Marker', color: '#e63946' }], {
      ownedKeys: new Set(['CDS']), ...(defaultRowOf ? { defaultRowOf } : {})
    });
    assert.deepEqual(prepared.diff.remove, [{ caption: 'CDS', color: '#112233' }]);
    prepared.apply();
    return {
      listed: state.legendEntries.value.map(({ caption, originalCaption }) => [caption, originalCaption]),
      dormant: state.dormantLegendEntries.value.map(({ caption, originalCaption }) => [caption, originalCaption])
    };
  };
  const listed = [['tRNA', 'tRNA'], ['Marker', 'Marker']];
  assert.deepEqual(await commit((type) => (type === 'CDS' ? 'other proteins' : type)), { listed, dormant: [['Coding', 'CDS']] },
    'a split: the type keeps its name');
  assert.deepEqual(await commit(() => null), { listed, dormant: [] }, 'a Merge of the whole row: the name retires');
  assert.deepEqual(await commit(null), { listed, dormant: [] }, 'no next table: the name retires');
}

{
  // Review R3 finding 2 (V-OD27): in S2 (CDS renamed Coding, then a captioned rule "Marker" for some CDS) the type's
  // name waits on its key (dormant [CDS, Coding]) and names its "other" row. A Merge of that whole row into Marker
  // leaves CDS no default row: the commit maps the removed row to its type by key (`rowTypeOf`, the rule owner's
  // `otherRowType`), asks `defaultRowOf` with the type, and retires the type's name, also [CDS, CDS] and an own name
  // of the "other" row (an older Session's). The request then names no CDS row, so once the Marker rules go Python
  // draws the row `CDS`, as before V-OD27.
  const ref = (value) => ({ value });
  const svg = new MockElement('svg');
  const legend = new MockElement('g', { id: 'legend' });
  const featureLegend = new MockElement('g', { id: 'feature_legend' });
  [['Marker', '#e63946'], ['other proteins', '#54bcf8'], ['tRNA', '#334455']]
    .forEach(([caption, color], index) => featureLegend.appendChild(mockLegendEntry(caption, color, index * 70)));
  legend.appendChild(featureLegend);
  svg.appendChild(legend);
  const merge = async ({ otherName = 'other proteins', dormant = [], defaultRowOf = () => null } = {}) => {
    const state = {
      results: ref([{ name: 'r1.svg', content: 'unchanged' }]), selectedResultIndex: ref(0),
      svgContainer: ref({ querySelector: () => svg }), displayedResultMetadata: () => null, extractedFeatures: ref([]), adv: {},
      legendEntries: ref([
        { caption: 'Marker', originalCaption: 'Marker', color: '#e63946' },
        { caption: otherName, originalCaption: 'other proteins', color: '#54bcf8' },
        { caption: 'tRNA', originalCaption: 'tRNA', color: '#334455' }
      ]),
      deletedLegendEntries: ref([]), dormantLegendEntries: ref(dormant.map(([caption, originalCaption]) => ({ caption, originalCaption, featureIds: [] }))),
      originalLegendOrder: ref(['Marker', 'other proteins', 'tRNA']), originalLegendColors: ref({}),
      legendStrokeOverrides: {}, legendColorOverrides: {}, addedLegendCaptions: ref(new Set()), manualSpecificRules: [],
      skipCaptureBaseConfig: ref(false)
    };
    const actions = createLegendEntryActions({
      state: withDrawings(state), commitActiveResultEdit: () => true, readActiveResultIdentity: () => 'result-1',
      readLegendRowColors: (drawing) => shownLegendRowColors(NO_DISPLAYED_RESULT, drawing, [])
    });
    const prepared = await actions.prepareFileLegendEntries([{ caption: 'Marker', color: '#e63946' }], {
      ownedKeys: new Set(['Marker', 'other proteins']),
      rowTypeOf: (key) => (key === 'other proteins' ? 'CDS' : key), defaultRowOf
    });
    assert.deepEqual(prepared.diff.remove, [{ caption: 'other proteins', color: '#54bcf8' }]);
    prepared.apply();
    const leaves = legendEditConfigLeaves({
      legendEntries: state.legendEntries.value, deletedLegendEntries: [], dormantLegendEntries: state.dormantLegendEntries.value,
      originalLegendOrder: state.originalLegendOrder.value, pythonRowKeys: state.originalLegendOrder.value, rules: [], results: { renderedFeaturesByResult: [[]], palette: {} },
      canvasPadding: { top: 0, right: 0, bottom: 0, left: 0 }
    });
    return {
      listed: state.legendEntries.value.map(({ caption, originalCaption }) => [caption, originalCaption]),
      dormant: state.dormantLegendEntries.value.map(({ caption, originalCaption }) => [caption, originalCaption]),
      leaves
    };
  };
  const listed = [['Marker', 'Marker'], ['tRNA', 'tRNA']];
  for (const [label, options] of [
    ['the type named Coding', { dormant: [['Coding', 'CDS']] }],
    ['the type named its key', { dormant: [['CDS', 'CDS']] }],
    ['the "other" row named by an older Session', { otherName: 'Other coding' }]
  ]) {
    assert.deepEqual(await merge(options), { listed, dormant: [], leaves: {} }, `S2 Merge of the whole "other" row, ${label}: the name retires`);
  }
  // A split of the "other" row (some CDS still take no rule) keeps the type's name.
  assert.deepEqual((await merge({ dormant: [['Coding', 'CDS']], defaultRowOf: (type) => (type === 'CDS' ? 'other proteins' : type) })).dormant,
    [['Coding', 'CDS']], 'S2 split: the type keeps its name');
}

// OV-645: a rule row whose key the allocation changes (its name starts or
// stops being written in several colors) is the same row. `apply` writes it in
// the place of its old key, in the list and in the generated inventory, so the
// default order stays the default order and a user order keeps the row's
// place; the displayed Result shows it before the row it replaces.
{
  const ref = (value) => ({ value });
  const svg = new MockElement('svg');
  const legend = new MockElement('g', { id: 'legend' });
  const featureLegend = new MockElement('g', { id: 'feature_legend' });
  legend.appendChild(featureLegend);
  svg.appendChild(legend);
  const RED = 'alpha [#e63946]';
  const TEAL = 'alpha [#2a9d8f]';
  const setup = (order) => {
    const colors = { [RED]: '#e63946', [TEAL]: '#2a9d8f', alpha: '#e63946', beta: '#2a9d8f', CDS: '#112233', tRNA: '#334455' };
    const state = {
      results: ref([{ name: 'r1.svg', content: 'unchanged' }]),
      selectedResultIndex: ref(0),
      svgContainer: ref({ querySelector: () => svg }),
      displayedResultMetadata: () => null, legendKeyIsStale: () => false, extractedFeatures: ref([]),
      adv: {},
      legendEntries: ref(order.listed.map((caption) => ({ caption, originalCaption: caption, color: colors[caption] }))),
      deletedLegendEntries: ref([]),
      dormantLegendEntries: ref([]),
      originalLegendOrder: ref([...order.inventory]),
      originalLegendColors: ref({}),
      legendStrokeOverrides: {},
      legendColorOverrides: {},
      addedLegendCaptions: ref(new Set()),
      manualSpecificRules: [],
      skipCaptureBaseConfig: ref(false)
    };
    featureLegend.children.splice(0);
    order.listed.forEach((caption, index) => featureLegend.appendChild(mockLegendEntry(caption, colors[caption], index * 70)));
    const actions = createLegendEntryActions({
      state: withDrawings(state), readActiveResultIdentity: () => 'result-1', readLegendRowColors: (drawing) => shownLegendRowColors(NO_DISPLAYED_RESULT, drawing, [])
    });
    return {
      state, actions,
      listed: () => state.legendEntries.value.map(({ caption, originalCaption }) => (assert.equal(originalCaption, caption), caption)),
      edited: () => isLegendOrderEdited(state.legendEntries.value, state.originalLegendOrder.value)
    };
  };
  const shared = [{ caption: RED, color: '#e63946', name: 'alpha' }, { caption: TEAL, color: '#2a9d8f', name: 'alpha' }];
  const sharedRows = [{ caption: RED, color: '#e63946' }, { caption: TEAL, color: '#2a9d8f' }];

  // The Legend editor renames the teal row "gamma": the red row's key becomes
  // "alpha". Both rows stay where they were.
  const generated = [RED, TEAL, 'CDS', 'tRNA'];
  const stops = setup({ listed: generated, inventory: generated });
  // OV-660: the row's stored edits follow its key.
  stops.state.legendStrokeOverrides[RED] = { strokeColor: '#111111', strokeWidth: 3 };
  stops.state.legendColorOverrides[RED] = '#ff0000';
  stops.state.legendStrokeOverrides[TEAL] = { strokeColor: '#222222', strokeWidth: 1 };
  const listIds = legendRowIds(stops.state.legendEntries.value.map(legendEntryKey));
  const unshared = await stops.actions.prepareFileLegendEntries(
    [{ caption: 'alpha', color: '#e63946' }, { caption: 'gamma', color: '#2a9d8f' }],
    // The renamed row replaces the teal row (OV-158), as a re-key of its records. The previous
    // intents name each row in the color it shows: the red row's Legend color (OV-2265, OV-282).
    { ownedKeys: new Set([RED, sharedRows[1].caption]), rekeyed: new Map([[RED, 'alpha'], [TEAL, 'gamma']]) }
  );
  assert.deepEqual(unshared.apply(), {
    add: [{ caption: 'alpha', color: '#e63946', before: RED }, { caption: 'gamma', color: '#2a9d8f', before: TEAL }],
    retire: [RED, TEAL]
  });
  assert.deepEqual(stops.listed(), ['alpha', 'gamma', 'CDS', 'tRNA']);
  assert.deepEqual(stops.state.originalLegendOrder.value, ['alpha', 'gamma', 'CDS', 'tRNA'], 'each re-keyed row keeps its rank');
  assert.deepEqual(stops.state.legendStrokeOverrides, {
    alpha: { strokeColor: '#111111', strokeWidth: 3 }, gamma: { strokeColor: '#222222', strokeWidth: 1 }
  }, 'OV-660: the stroke follows the re-keyed row, and the renamed row\'s (D-25)');
  assert.deepEqual(stops.state.legendColorOverrides, { alpha: '#ff0000' });
  assert.deepEqual(legendRowIds(stops.state.legendEntries.value.map(legendEntryKey)), listIds, 'OV-3070: each re-keyed row keeps its list identity');

  // The rule list renames "beta" onto "alpha" (no placement): the first row
  // keeps its place under its new key, and the order is still the default one.
  const starts = setup({ listed: ['alpha', 'beta', 'CDS', 'tRNA'], inventory: ['alpha', 'beta', 'CDS', 'tRNA'] });
  const inventoryBefore = starts.state.originalLegendOrder.value;
  starts.state.legendStrokeOverrides.alpha = { strokeColor: '#111111', strokeWidth: 3 };
  const nowShared = await starts.actions.prepareFileLegendEntries(shared, {
    ownedKeys: new Set(['alpha', 'beta']),
    rekeyed: new Map([['alpha', RED]])
  });
  assert.deepEqual(nowShared.apply(), {
    add: [{ caption: RED, color: '#e63946', name: 'alpha', before: 'alpha' }, { caption: TEAL, color: '#2a9d8f', name: 'alpha' }],
    retire: ['alpha', 'beta']
  });
  assert.deepEqual(starts.listed(), [RED, 'CDS', 'tRNA', TEAL]);
  assert.deepEqual(starts.state.originalLegendOrder.value, [RED, 'beta', 'CDS', 'tRNA']);
  assert.deepEqual(inventoryBefore, ['alpha', 'beta', 'CDS', 'tRNA'], 'the inventory History holds is not written in place');
  assert.equal(starts.edited(), false, 'a re-key alone is no edited order');
  assert.deepEqual(starts.state.legendStrokeOverrides, { [RED]: { strokeColor: '#111111', strokeWidth: 3 } }, 'OV-660, the other direction');

  // A user order keeps the re-keyed row's place.
  const moved = setup({ listed: ['tRNA', RED, 'CDS', TEAL], inventory: generated });
  assert.equal(moved.edited(), true);
  const kept = await moved.actions.prepareFileLegendEntries([{ caption: 'alpha', color: '#e63946' }], {
    ownedKeys: new Set(sharedRows.map((row) => row.caption)), rekeyed: new Map([[RED, 'alpha']])
  });
  kept.apply();
  assert.deepEqual(moved.listed(), ['tRNA', 'alpha', 'CDS']);
  assert.equal(moved.edited(), true);

  // A key that names no row the commit replaces moves nothing: the old row
  // stays (another rule still draws it), or the new key is already listed.
  const other = setup({ listed: generated, inventory: generated });
  const stays = await other.actions.prepareFileLegendEntries([...shared, { caption: 'beta', color: '#2a9d8f' }], {
    ownedKeys: new Set(sharedRows.map((row) => row.caption)), rekeyed: new Map([[RED, 'beta']])
  });
  assert.deepEqual(stays.apply(), { add: [{ caption: 'beta', color: '#2a9d8f' }], retire: [] });
  assert.deepEqual(other.listed(), [...generated, 'beta']);
  assert.deepEqual(other.state.originalLegendOrder.value, generated);
}

// OV-531: Restore reads the color override by the row's caption, which is free
// text. A caption that names an inherited member of a plain object
// (`constructor`) has no override; an own entry still wins.
{
  const ref = (value) => ({ value });
  const svg = new MockElement('svg');
  const state = {
    results: ref([{ name: 'diagram.svg', content: 'unchanged' }]),
    selectedResultIndex: ref(0),
    svgContainer: ref({ querySelector: () => svg }),
    displayedResultMetadata: () => null, legendKeyIsStale: () => false, extractedFeatures: ref([]),
    adv: {},
    legendEntries: ref([]),
    deletedLegendEntries: ref([
      { caption: 'constructor', originalCaption: 'constructor', color: '#112233', featureIds: [] },
      { caption: 'Alpha', originalCaption: 'Alpha', color: '#445566', featureIds: [] },
      { caption: 'Zed', originalCaption: 'Zed', color: '#778899', featureIds: [] }
    ]),
    dormantLegendEntries: ref([]),
    originalLegendOrder: ref([]),
    originalLegendColors: ref({}),
    legendStrokeOverrides: {},
    legendColorOverrides: { Alpha: '#aabbcc' },
    manualSpecificRules: [],
    skipCaptureBaseConfig: ref(false)
  };
  const actions = createLegendEntryActions({
    state: withDrawings(state),
    commitActiveResultEdit: () => true,
    readLegendRowColors: (drawing) => shownLegendRowColors(NO_DISPLAYED_RESULT, drawing, [])
  });
  await actions.restoreDeletedLegendEntries();
  const colors = Object.fromEntries(state.legendEntries.value.map((entry) => [entry.caption, entry.color]));
  assert.deepEqual(colors, { constructor: '#112233', Alpha: '#aabbcc', Zed: '#778899' },
    'a caption named like an inherited member keeps its recorded color; an own override and an unknown caption read as before');
}

// Review r1 of OV-282: an editor row a rule commit added before a Generate
// returns from Restore in its rule's current color, which the live compile
// draws (`legendAdds` reads the row's color) and Generate draws, not the color
// it held when it was deleted.
{
  const ref = (value) => ({ value });
  const svg = new MockElement('svg');
  const state = {
    results: ref([{ name: 'diagram.svg', content: 'unchanged' }]), selectedResultIndex: ref(0),
    svgContainer: ref({ querySelector: () => svg }), displayedResultMetadata: () => null, legendKeyIsStale: () => false, extractedFeatures: ref([]), adv: {},
    legendEntries: ref([]),
    deletedLegendEntries: ref([{ caption: 'Phage', originalCaption: 'Phage', color: '#ff0000', featureIds: [] }]),
    dormantLegendEntries: ref([]), originalLegendOrder: ref(['CDS']), originalLegendColors: ref({ CDS: '#84b9ec' }),
    legendStrokeOverrides: {}, legendColorOverrides: {},
    // The rule was recolored blue while its row was deleted; the commit maps only the listed rows.
    manualSpecificRules: [{ feat: 'CDS', qual: 'gene', val: 'phage', color: '#0000ff', cap: 'Phage' }],
    skipCaptureBaseConfig: ref(false)
  };
  const actions = createLegendEntryActions({
    state: withDrawings(state), commitActiveResultEdit: () => true,
    readLegendRowColors: (drawing) => shownLegendRowColors(NO_DISPLAYED_RESULT, drawing, [])
  });
  await actions.restoreDeletedLegendEntries();
  assert.deepEqual(state.legendEntries.value.map(({ caption, color }) => [caption, color]), [['Phage', '#0000ff']]);
}

// OV-532: a first stroke edit reads the existing override by the row's caption.
// An inherited member is no override, so the stored override gets the drawn
// stroke like that of any other row. OV-3702: it stores the drawn stroke in the
// form Load reads it (`normalizeStrokeOverrideMap`), so Save then Load gives
// the override back: Python's `none` as null, a color name as its hex value.
{
  const ref = (value) => ({ value });
  const strokeOverridesAfterFirstEdit = (caption, edit, drawnStroke = 'gray') => {
    const svg = new MockElement('svg');
    const featureLegend = new MockElement('g', { id: 'feature_legend' });
    const row = mockLegendEntry(caption, '#112233', 0);
    featureLegend.appendChild(row);
    const legend = new MockElement('g', { id: 'legend' });
    legend.appendChild(featureLegend);
    svg.appendChild(legend);
    const swatch = row.querySelector('path');
    swatch.setAttribute('stroke', '#999999');
    swatch.setAttribute('data-gbdraw-base-stroke', drawnStroke);
    swatch.setAttribute('stroke-width', '2');
    const state = {
      svgContainer: ref({ querySelector: () => svg }),
      legendEntries: ref([{ caption, color: '#112233' }]),
      legendStrokeOverrides: {},
      featureStrokeOverrides: {},
      extractedFeatures: ref([])
    };
    const actions = createLegendStrokeActions({ state: withDrawings(state) });
    assert.equal(edit(actions), true);
    return state.legendStrokeOverrides[caption];
  };
  // A first edit stores the stroke Python drew and the one field it writes.
  // OV-4495: the None choice stores the color `none`, which Load reads as None.
  for (const [name, edit, written] of [
    ['color', (actions) => actions.updateLegendEntryStrokeColor(0, '#222222'), { strokeColor: '#222222' }],
    ['None', (actions) => actions.setLegendEntryStrokeColorValue(0, 'none'), { strokeColor: 'none' }],
    ['width', (actions) => actions.updateLegendEntryStrokeWidth(0, 3), { strokeWidth: 3 }]
  ]) {
    const ordinary = strokeOverridesAfterFirstEdit('Gamma', edit);
    assert.deepEqual(ordinary, { originalStrokeColor: '#808080', originalStrokeWidth: 2, ...written });
    for (const caption of ['constructor', 'toString']) {
      assert.deepEqual(strokeOverridesAfterFirstEdit(caption, edit), ordinary,
        `a first stroke ${name} edit of the row named ${caption} stores the drawn stroke like any other row`);
    }
    for (const drawnStroke of ['gray', 'none']) {
      const stored = strokeOverridesAfterFirstEdit('Gamma', edit, drawnStroke);
      assert.deepEqual(normalizeStrokeOverrideMap({ Gamma: stored }).Gamma, stored,
        `a first stroke ${name} edit of a row drawn with stroke ${drawnStroke} stores the override Load reads back (OV-3702)`);
    }
  }
}

// D-35 (Owner, 2026-10-14): rows of one name and one swatch draw as one row
// (D-28). A color or stroke edit of that row edits every row it merges, by
// their keys, so it stays one row; a draw lists the merged row's entry, so the
// Legend tab has it at once when it shows again.
{
  const ref = (value) => ({ value });
  const svg = new MockElement('svg');
  const legend = new MockElement('g', { id: 'legend' });
  const featureLegend = new MockElement('g', { id: 'feature_legend' });
  featureLegend.appendChild(mockLegendEntry('Alpha', '#112233', 0));
  const merged = mockLegendEntry('Alpha', '#112233', 70);
  merged.setAttribute('data-gbdraw-base-data-legend-key', 'Beta');
  merged.setAttribute('display', 'none');
  merged.setAttribute('data-legend-merged', 'Alpha');
  featureLegend.appendChild(merged);
  featureLegend.appendChild(mockLegendEntry('Gamma', '#445566', 140));
  legend.appendChild(featureLegend);
  svg.appendChild(legend);
  merged.children.forEach((child) => child.setAttribute('stroke', '#999999'));
  featureLegend.children[0].querySelector('path').setAttribute('stroke', '#999999');
  // Rows of Python's, as Session 51 lists them: no color (V-OD22).
  const entries = () => [
    { caption: 'Alpha', originalCaption: 'Alpha', featureIds: [] },
    { caption: 'Alpha', originalCaption: 'Beta', featureIds: [] },
    { caption: 'Gamma', originalCaption: 'Gamma', featureIds: [] }
  ];
  const state = {
    results: ref([{ name: 'diagram.svg', content: 'unchanged' }]),
    selectedResultIndex: ref(0),
    svgContainer: ref({ querySelector: () => svg }),
    displayedResultMetadata: () => null,
    adv: {},
    legendEntries: ref(entries()),
    deletedLegendEntries: ref([]),
    dormantLegendEntries: ref([]),
    originalLegendOrder: ref(['Alpha', 'Beta', 'Gamma']),
    originalLegendColors: ref({}),
    legendStrokeOverrides: {},
    legendColorOverrides: {},
    manualSpecificRules: [],
    featureStrokeOverrides: {},
    extractedFeatures: ref([]),
    skipCaptureBaseConfig: ref(false)
  };
  const actions = createLegendEntryActions({ state: withDrawings(state), readLegendRowColors: (drawing) => shownLegendRowColors(NO_DISPLAYED_RESULT, drawing, []) });
  const strokeActions = createLegendStrokeActions({ state: withDrawings(state) });
  assert.equal(actions.updateLegendEntryColor(0, '#ff0000'), true);
  assert.deepEqual(state.legendColorOverrides, { Alpha: '#ff0000', Beta: '#ff0000' }, 'the color reaches both keys');
  assert.equal(state.legendEntries.value.some((entry) => Object.hasOwn(entry, 'color')), false, 'the rows hold no copy of it (V-OD22)');
  assert.equal(actions.updateLegendEntryColor(2, '#00ff00'), true);
  assert.deepEqual(state.legendColorOverrides, { Alpha: '#ff0000', Beta: '#ff0000', Gamma: '#00ff00' }, 'a row that merges none: its key');
  assert.equal(strokeActions.updateLegendEntryStrokeColor(0, '#222222'), true);
  assert.equal(strokeActions.updateLegendEntryStrokeWidth(0, 3), true);
  assert.deepEqual(Object.keys(state.legendStrokeOverrides), ['Alpha', 'Beta'], 'the stroke reaches both keys');
  assert.deepEqual(state.legendStrokeOverrides.Beta, state.legendStrokeOverrides.Alpha);
  assert.deepEqual([state.legendStrokeOverrides.Alpha.strokeColor, state.legendStrokeOverrides.Alpha.strokeWidth], ['#222222', 3]);
  assert.equal(strokeActions.setLegendEntryStrokeColorValue(0, null), true);
  assert.deepEqual([state.legendStrokeOverrides.Alpha.strokeColor, state.legendStrokeOverrides.Beta.strokeColor], [undefined, undefined]);
  assert.equal(strokeActions.resetLegendEntryStroke(0), true);
  assert.deepEqual(state.legendStrokeOverrides, {}, 'Reset stroke resets both keys');

  // After a draw, the merged row's entry stays listed (the Legend tab leaves
  // it out while it is merged), never a dormant rename.
  state.legendEntries.value = entries();
  actions.extractLegendEntries({ replaceGeneratedInventory: true });
  assert.deepEqual(state.legendEntries.value.map((entry) => [entry.originalCaption, entry.caption]),
    [['Alpha', 'Alpha'], ['Beta', 'Alpha'], ['Gamma', 'Gamma']]);
  assert.deepEqual(state.dormantLegendEntries.value, []);
}

// Review L-1 (D-37): Keep both onto a deleted row restores it only when the
// two rows would be one row: the same name and the whole swatch, as the
// naming pass compares them (D-28), not the fill alone.
{
  const ref = (value) => ({ value });
  const svg = new MockElement('svg');
  const legend = new MockElement('g', { id: 'legend' });
  const featureLegend = new MockElement('g', { id: 'feature_legend' });
  featureLegend.appendChild(mockLegendEntry('Alpha', '#112233', 0));
  const deleted = mockLegendEntry('Beta', '#112233', 70);
  deleted.setAttribute('display', 'none');
  const deletedSwatch = deleted.querySelector('path');
  deletedSwatch.setAttribute('stroke', '#000000');
  deletedSwatch.setAttribute('stroke-width', '2');
  featureLegend.appendChild(deleted);
  legend.appendChild(featureLegend);
  svg.appendChild(legend);
  const state = {
    results: ref([]), selectedResultIndex: ref(0), svgContainer: ref({ querySelector: () => svg }), adv: {},
    displayedResultMetadata: () => null, legendKeyIsStale: () => false, extractedFeatures: ref([]),
    legendEntries: ref([{ caption: 'Alpha', originalCaption: 'Alpha', color: '#112233', featureIds: [] }]),
    deletedLegendEntries: ref([{ caption: 'Beta', originalCaption: 'Beta', color: '#112233', featureIds: [] }]),
    dormantLegendEntries: ref([]), originalLegendOrder: ref(['Alpha', 'Beta']), originalLegendColors: ref({}),
    legendStrokeOverrides: {}, legendColorOverrides: {}, manualSpecificRules: [], skipCaptureBaseConfig: ref(false)
  };
  const actions = createLegendEntryActions({ state: withDrawings(state), readLegendRowColors: (drawing) => shownLegendRowColors(NO_DISPLAYED_RESULT, drawing, []) });
  const keepBoth = () => {
    actions.readLegendRowNames();
    return actions.keepBothNamesOf({ name: 'Beta', renamedKey: 'Alpha', targetKey: null, color: '#112233', deletedKey: 'Beta' });
  };
  assert.deepEqual(keepBoth(), { keepBothName: 'Beta', targetNameAfter: null, restores: false, joinsTarget: false },
    'one fill, another line: two rows, so Keep both leaves the deleted row deleted');
  deletedSwatch.removeAttribute('stroke');
  deletedSwatch.removeAttribute('stroke-width');
  assert.deepEqual(keepBoth(), { keepBothName: 'Beta', targetNameAfter: null, restores: true, joinsTarget: true }, 'one swatch: one row, restored');
}

// OV-4135 (PD-OI-061 scenario revision 5): Keep both names the rows by the
// swatches the displayed Result shows when the dialog asks. A type's default
// color set from the Legend item popup recolors the Result's swatch without
// a Legend row change; the names read before it are not the rows' swatches.
{
  const ref = (value) => ({ value });
  const svg = new MockElement('svg');
  const legend = new MockElement('g', { id: 'legend' });
  const featureLegend = new MockElement('g', { id: 'feature_legend' });
  const typeRow = mockLegendEntry('tRNA', '#e8b441', 0);
  featureLegend.appendChild(typeRow);
  featureLegend.appendChild(mockLegendEntry('beta', '#e8b441', 70));
  legend.appendChild(featureLegend);
  svg.appendChild(legend);
  const state = {
    results: ref([]), selectedResultIndex: ref(0), svgContainer: ref({ querySelector: () => svg }), adv: {},
    displayedResultMetadata: () => null, legendKeyIsStale: () => false, extractedFeatures: ref([]),
    legendEntries: ref(['tRNA', 'beta'].map((caption) => ({ caption, originalCaption: caption, color: '#e8b441', featureIds: [] }))),
    deletedLegendEntries: ref([]), dormantLegendEntries: ref([]), originalLegendOrder: ref(['tRNA', 'beta']), originalLegendColors: ref({}),
    legendStrokeOverrides: {}, legendColorOverrides: {}, manualSpecificRules: [], skipCaptureBaseConfig: ref(false)
  };
  const actions = createLegendEntryActions({ state: withDrawings(state), readLegendRowColors: (drawing) => shownLegendRowColors(NO_DISPLAYED_RESULT, drawing, []) });
  actions.readLegendRowNames();
  typeRow.querySelector('path').setAttribute('fill', '#123456');
  assert.deepEqual(actions.keepBothNamesOf({ name: 'tRNA', renamedKey: 'beta', targetKey: 'tRNA', color: '#e8b441' }),
    { keepBothName: 'tRNA (2)', targetNameAfter: 'tRNA (1)', restores: false, joinsTarget: false },
    'two swatches: two rows, numbered in Legend order');
}

// PD-OI-061 scenario revision 6: a row renamed onto the name of a row of
// another feature type in its swatch is one Legend item with Keep both (rows
// of one name and one swatch are one row, PD-OI-095). The Legend owner's
// naming rule says so (`joinsTarget`), for a listed target, a deleted one,
// and a color rule's name that no row draws; the dialog only reads it.
{
  const ref = (value) => ({ value });
  /** @param {string} rrnaColor @param {{ deletedTarget?: boolean }} [options] */
  const keepBothOnto = (rrnaColor, { deletedTarget = false } = {}) => {
    const svg = new MockElement('svg');
    const legend = new MockElement('g', { id: 'legend' });
    const featureLegend = new MockElement('g', { id: 'feature_legend' });
    const trnaRow = mockLegendEntry('tRNA', '#e8b441', 0);
    if (deletedTarget) trnaRow.setAttribute('display', 'none');
    featureLegend.appendChild(trnaRow);
    featureLegend.appendChild(mockLegendEntry('rRNA', rrnaColor, 70));
    legend.appendChild(featureLegend);
    svg.appendChild(legend);
    const row = (caption, color) => ({ caption, originalCaption: caption, color, featureIds: [] });
    const state = {
      results: ref([]), selectedResultIndex: ref(0), svgContainer: ref({ querySelector: () => svg }), adv: {},
      displayedResultMetadata: () => null, legendKeyIsStale: () => false, extractedFeatures: ref([]),
      legendEntries: ref(deletedTarget ? [row('rRNA', rrnaColor)] : [row('tRNA', '#e8b441'), row('rRNA', rrnaColor)]),
      deletedLegendEntries: ref(deletedTarget ? [row('tRNA', '#e8b441')] : []), dormantLegendEntries: ref([]),
      originalLegendOrder: ref(['tRNA', 'rRNA']), originalLegendColors: ref({}),
      legendStrokeOverrides: {}, legendColorOverrides: {}, manualSpecificRules: [], skipCaptureBaseConfig: ref(false)
    };
    const actions = createLegendEntryActions({ state: withDrawings(state), readLegendRowColors: (drawing) => shownLegendRowColors(NO_DISPLAYED_RESULT, drawing, []) });
    actions.readLegendRowNames();
    return actions;
  };
  assert.deepEqual(keepBothOnto('#e8b441').keepBothNamesOf({ name: 'tRNA', renamedKey: 'rRNA', targetKey: 'tRNA', color: '#e8b441', rule: null }),
    { keepBothName: 'tRNA', targetNameAfter: null, restores: false, joinsTarget: true }, 'one swatch: one Legend item');
  assert.deepEqual(keepBothOnto('#71ee7d').keepBothNamesOf({ name: 'tRNA', renamedKey: 'rRNA', targetKey: 'tRNA', color: '#71ee7d', rule: null }),
    { keepBothName: 'tRNA (2)', targetNameAfter: 'tRNA (1)', restores: false, joinsTarget: false }, 'two swatches: two items');
  assert.deepEqual(keepBothOnto('#e8b441').keepBothNamesOf({ name: 'trna', renamedKey: 'rRNA', targetKey: 'tRNA', color: '#e8b441', rule: null }),
    { keepBothName: 'trna', targetNameAfter: null, restores: false, joinsTarget: false }, 'another name in one swatch: two items');
  assert.deepEqual(keepBothOnto('#e8b441', { deletedTarget: true }).keepBothNamesOf({ name: 'tRNA', renamedKey: 'rRNA', targetKey: null,
    color: '#e8b441', deletedKey: 'tRNA', rule: null }),
  { keepBothName: 'tRNA', targetNameAfter: null, restores: true, joinsTarget: true }, 'a deleted target in one swatch: restored, one item');
  assert.deepEqual(keepBothOnto('#71ee7d', { deletedTarget: true }).keepBothNamesOf({ name: 'tRNA', renamedKey: 'rRNA', targetKey: null,
    color: '#71ee7d', deletedKey: 'tRNA', rule: null }),
  { keepBothName: 'tRNA', targetNameAfter: null, restores: false, joinsTarget: false }, 'a deleted target in another swatch: two items');
  // A color rule's name that no row draws: the rule's row would be drawn in its color with the Result's block stroke.
  const ruleOnly = keepBothOnto('#e8b441', { deletedTarget: true });
  assert.equal(ruleOnly.keepBothNamesOf({ name: 'Leu', renamedKey: 'rRNA', targetKey: null, color: '#e8b441', rule: { name: 'Leu', color: '#e8b441' } }).joinsTarget,
    true, 'a rule of the name in one swatch: one item');
  assert.equal(ruleOnly.keepBothNamesOf({ name: 'Leu', renamedKey: 'rRNA', targetKey: null, color: '#e8b441', rule: { name: 'Leu', color: '#123456' } }).joinsTarget,
    false, 'a rule of the name in another color: two items');
}

{
  // GT review 1 M1: a live redraw keeps in the inventory only the rows of a
  // drawn track the draft hides (and those an earlier live redraw kept); a
  // row it stops drawing for another reason (a color rule's row retired live)
  // leaves it, so a row the editor adds under that caption is the editor's.
  const ref = (value) => ({ value });
  const svg = new MockElement('svg');
  const legend = new MockElement('g', { id: 'legend' });
  const featureLegend = new MockElement('g', { id: 'feature_legend' });
  legend.appendChild(featureLegend);
  svg.appendChild(legend);
  const render = (...captions) => {
    featureLegend.children.forEach(entry => { entry.parentElement = null; });
    featureLegend.children = [];
    captions.forEach((caption, index) => featureLegend.appendChild(mockLegendEntry(caption, '#112233', index * 70)));
  };
  const state = {
    results: ref([{ name: 'r1.svg', content: 'unchanged' }]),
    selectedResultIndex: ref(0),
    svgContainer: ref({ querySelector: () => svg }),
    displayedResultMetadata: () => null, legendKeyIsStale: () => false, extractedFeatures: ref([]),
    adv: {},
    legendEntries: ref([]),
    deletedLegendEntries: ref([]),
    dormantLegendEntries: ref([]),
    originalLegendOrder: ref([]),
    originalLegendColors: ref({}),
    legendStrokeOverrides: {},
    legendColorOverrides: {},
    manualSpecificRules: [],
    skipCaptureBaseConfig: ref(false)
  };
  // The rows of a drawn track the draft hides (`hiddenTrackLegendKeys` of the committed request).
  let hidden = [];
  const actions = createLegendEntryActions({
    state: withDrawings(state), commitActiveResultEdit: () => true, readActiveResultIdentity: () => 'result-1',
    readHiddenTrackRows: () => hidden
  });
  render('CDS', 'Rule', 'GC content', 'GC skew');
  actions.extractLegendEntries({ replaceGeneratedInventory: true, liveResultIdentities: ['result-1'] });
  assert.deepEqual(state.originalLegendOrder.value, ['CDS', 'Rule', 'GC content', 'GC skew']);
  // The draft hides GC content; the live redraw requested now stops drawing it
  // and the retired Rule row. Once it commits, its request draws no GC content.
  hidden = ['GC content'];
  const keep = ['GC content'];
  assert.deepEqual(actions.liveRedrawLegend(state.activeDrawing()).keep, keep);
  hidden = [];
  render('CDS', 'GC skew');
  actions.extractLegendEntries({ replaceGeneratedInventory: true, liveRedraw: { keep }, liveResultIdentities: ['result-1'] });
  assert.ok(state.originalLegendOrder.value.includes('GC content'), 'the hidden track row stays');
  assert.ok(!state.originalLegendOrder.value.includes('Rule'), 'the retired row leaves the inventory');
  // A row the editor adds under the retired caption is the editor's, not Python's.
  state.legendEntries.value = [...state.legendEntries.value, { caption: 'Rule', originalCaption: 'Rule', color: '#445566' }];
  const draftRows = draftLegendRows({
    legendEntries: state.legendEntries.value, deletedLegendEntries: state.deletedLegendEntries.value,
    dormantLegendEntries: state.dormantLegendEntries.value, originalLegendOrder: state.originalLegendOrder.value
  });
  assert.equal(draftRows.styledRow('Rule').isOriginal, false, 'the added Rule row is not Python\'s');
  assert.equal(draftRows.styledRow('GC content').isOriginal, true, 'the kept hidden track row is Python\'s');
  // The next live redraw (the skew hidden too) keeps the row the last one kept.
  hidden = ['GC skew'];
  assert.deepEqual(actions.liveRedrawLegend(state.activeDrawing()).keep, ['GC content', 'GC skew']);
}

// OV-4541: a content or Depth track draws one row `<label>`, or `<label> (+)` and `<label> (-)` where Python drew it
// below its baseline in its negative color, so one track changes form between two Generates (new data, a new
// baseline, the negative color set or cleared). A Legend edit is kept under the row's Python key: a Generate that
// draws the same rows applies it again; the extraction of one that draws the other form keeps it waiting (a rename as
// a dormant row, a color, stroke or deletion where it is) and moves it onto no other row; when the form returns, the
// edit does. The rows of a GC skew track a Generate does not draw (GC skew hidden) leave and return the same way.
// Admission of such a Result: OV-4805 in svg-result-ingestion.test.mjs.
{
  const { compileDirectEditorMutationPlan } = await import(
    pathToFileURL(join(tempRoot, 'app', 'candidate-render.js'))
  );
  const ref = (value) => ({ value });
  const svg = new MockElement('svg');
  const legend = new MockElement('g', { id: 'legend' });
  const featureLegend = new MockElement('g', { id: 'feature_legend' });
  legend.appendChild(featureLegend);
  svg.appendChild(legend);
  const state = {
    results: ref([{ name: 'diagram.svg', content: 'unchanged' }]),
    selectedResultIndex: ref(0),
    svgContainer: ref({ querySelector: () => svg }),
    displayedResultMetadata: () => null, legendKeyIsStale: () => false, extractedFeatures: ref([]),
    adv: {},
    legendEntries: ref([]), deletedLegendEntries: ref([]), dormantLegendEntries: ref([]),
    originalLegendOrder: ref([]), originalLegendColors: ref({}),
    legendStrokeOverrides: {}, legendColorOverrides: {},
    manualSpecificRules: [], skipCaptureBaseConfig: ref(false)
  };
  const actions = createLegendEntryActions({ state: withDrawings(state), commitActiveResultEdit: () => true });
  // Generate: the plan of the drawing's edits for the next Result, then Python's rows of that Result, renamed by
  // the plan as the executor renames them, then the extraction of the drawn Result.
  const generate = (...keys) => {
    const plan = compileDirectEditorMutationPlan({
      catalogAdmission: {
        resultNames: ['diagram.svg'], renderedTargetsByOverrideKey: new Map(), resultIndexesByRenderedId: new Map(),
        renderedFeaturesByResult: [new Map()]
      },
      legendEntries: state.legendEntries.value, deletedLegendEntries: state.deletedLegendEntries.value,
      dormantLegendEntries: state.dormantLegendEntries.value, originalLegendOrder: state.originalLegendOrder.value,
      legendOrderEdited: state.legendOrderEdited.value, legendColorOverrides: state.legendColorOverrides,
      legendStrokeOverrides: state.legendStrokeOverrides
    }).operationsByResult[0];
    featureLegend.children.forEach((entry) => { entry.parentElement = null; });
    featureLegend.children = [];
    keys.forEach((key, index) => {
      const entry = mockLegendEntry(key, '#112233', index * 70);
      const rename = plan.legendRenames.find(({ from }) => from === key);
      if (rename) entry.children[1].textContent = rename.to;
      featureLegend.appendChild(entry);
    });
    actions.extractLegendEntries({ replaceGeneratedInventory: true });
    return {
      renames: plan.legendRenames.map(({ from, to, allowMissing }) => [from, to, allowMissing]),
      fills: plan.legendFills.map(({ caption, allowMissing }) => [caption, allowMissing]),
      strokes: plan.legendStrokes.map(({ caption, allowMissing }) => [caption, allowMissing]),
      deletes: plan.legendDeletes.map(({ caption, allowMissing }) => [caption, allowMissing])
    };
  };
  const listed = () => state.legendEntries.value.map((entry) => [entry.originalCaption, entry.caption]);
  const dormant = () => state.dormantLegendEntries.value.map((entry) => [entry.originalCaption, entry.caption]);
  const TWO = ['CDS', 'GC content (+)', 'GC content (-)', 'GC skew (+)', 'GC skew (-)'];
  const ONE = ['CDS', 'GC content', 'GC skew (+)', 'GC skew (-)'];

  generate(...TWO);
  // The user renames the content (+) row and the skew (+) row, recolors and strokes the content (-) row, and deletes
  // the skew (-) row.
  state.legendEntries.value = state.legendEntries.value.map((entry) => (
    { 'GC content (+)': { ...entry, caption: 'High GC' }, 'GC skew (+)': { ...entry, caption: 'Skew up' } }[entry.originalCaption] || entry));
  state.legendColorOverrides['GC content (-)'] = '#0000ff';
  state.legendStrokeOverrides['GC content (-)'] = { strokeColor: '#445566', strokeWidth: 2 };
  actions.deleteLegendEntry(state.legendEntries.value.findIndex((entry) => entry.originalCaption === 'GC skew (-)'));

  // The next Generate draws two rows again: every edit applies to its own row.
  const styled = (allowMissing) => ({
    fills: [['GC content (-)', allowMissing]], strokes: [['GC content (-)', allowMissing]], deletes: [['GC skew (-)', true]]
  });
  const same = generate(...TWO);
  assert.deepEqual(same.renames, [['GC content (+)', 'High GC', false], ['GC skew (+)', 'Skew up', false]]);
  assert.deepEqual({ fills: same.fills, strokes: same.strokes, deletes: same.deletes }, styled(false));
  assert.deepEqual(listed(), [['CDS', 'CDS'], ['GC content (+)', 'High GC'], ['GC content (-)', 'GC content (-)'], ['GC skew (+)', 'Skew up']]);
  assert.deepEqual(dormant(), []);

  // The next Generate draws one content row and no skew row (GC skew hidden). The plan still requires the listed
  // rows (a Result may lack them only where Python's facts report them suppressed or of the form a track did not draw,
  // `otherForm`: OV-4805, svg-result-ingestion).
  // The extraction keeps both renames waiting, the color, stroke and deletion where they are, and gives the one row
  // none of them.
  assert.deepEqual(generate('CDS', 'GC content').renames, [['GC content (+)', 'High GC', false], ['GC skew (+)', 'Skew up', false]]);
  assert.deepEqual(listed(), [['CDS', 'CDS'], ['GC content', 'GC content']]);
  assert.deepEqual(dormant(), [['GC content (+)', 'High GC'], ['GC skew (+)', 'Skew up']]);
  assert.deepEqual(state.legendColorOverrides, { 'GC content (-)': '#0000ff' });
  assert.deepEqual(Object.keys(state.legendStrokeOverrides), ['GC content (-)']);
  assert.deepEqual(state.deletedLegendEntries.value.map(legendEntryKey), ['GC skew (-)']);
  // A later Generate of the same form may miss every waiting edit.
  const waiting = generate('CDS', 'GC content');
  assert.deepEqual(waiting.renames, [['GC content (+)', 'High GC', true], ['GC skew (+)', 'Skew up', true]]);
  assert.deepEqual({ fills: waiting.fills, strokes: waiting.strokes, deletes: waiting.deletes }, styled(true));

  // The one row is renamed; then the two rows return: the waiting edits apply to them, and the one row's rename
  // waits in its place.
  state.legendEntries.value = state.legendEntries.value.map((entry) => (
    entry.originalCaption === 'GC content' ? { ...entry, caption: 'GC' } : entry));
  const back = generate(...TWO);
  assert.deepEqual(back.renames, [['GC content', 'GC', false], ['GC content (+)', 'High GC', true], ['GC skew (+)', 'Skew up', true]]);
  assert.deepEqual(listed(), [['CDS', 'CDS'], ['GC content (+)', 'High GC'], ['GC content (-)', 'GC content (-)'], ['GC skew (+)', 'Skew up']]);
  assert.deepEqual(dormant(), [['GC content', 'GC']]);
  assert.deepEqual(state.legendColorOverrides, { 'GC content (-)': '#0000ff' });
  assert.deepEqual(state.deletedLegendEntries.value.map(legendEntryKey), ['GC skew (-)']);
  // One row again: its rename returns to it, and the two rows' wait.
  generate(...ONE);
  assert.deepEqual(listed(), [['CDS', 'CDS'], ['GC content', 'GC'], ['GC skew (+)', 'Skew up']]);
  assert.deepEqual(dormant(), [['GC content (+)', 'High GC']]);
}
