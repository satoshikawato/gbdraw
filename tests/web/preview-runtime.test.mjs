import assert from 'node:assert/strict';
import { cp, mkdir, readFile, writeFile } from 'node:fs/promises';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { makeTempDir } from './helpers/temp-dir.cjs';
import { isSingleThreadedCheck, runSingleThreadedCheck } from './helpers/single-threaded-check.mjs';
import { copyImportClosure } from './helpers/module-closure.mjs';

const repoRoot = process.cwd();
const sourcePath = join(repoRoot, 'gbdraw', 'web', 'js', 'app', 'preview-runtime.js');
const featureDomSourcePath = join(repoRoot, 'gbdraw', 'web', 'js', 'services', 'feature-dom.js');
const serviceNames = [
  'current-worker-result-source.js',
  'drawn-groups.js',
  'drawn-attributes.generated.js',
  'card-row-marks.js',
  'file-imports.js',
  'legend-row-names.js',
  'drawing/paint.js',
  'drawing/slice-handle.js',
  'json-clone.js',
  'font-families.js',
  // legend-svg.js reads a caption's italic runs with the Legend layout's rule.
  'legend-layout.js',
  'legend-svg.js',
  // legend-svg.js reads a stroke width with the style overrides' rule.
  'style-overrides.js',
  'result-paint-bases.js',
  'result-records.generated.js',
  'rule-matchers.js',
  // rule-matchers reads a feature's instance key with the selector owner.
  'feature-selector.js',
  'runtime-test-hooks.js',
  'session-feature-metadata.js',
  'specific-color-rules.js',
  // specific-color-rules.js strips a caption as Python strips it.
  'genbank-header.js',
  'svg-result-normalization.js',
  'svg-result-ingestion.js',
  // svg-result-ingestion.js finds an override key's rendered features with feature-identity.js.
  'feature-identity.js',
  'input-types.js',
  'svg-sanitization.js',
  'svg-serialization.js',
  'preview-affordances.js',
  'svg-transform.js'
];
const tempDir = await makeTempDir('gbdraw-preview-runtime-');
// The slice editors and svg-serialization resolve a drawing's ID by its mode.
await cp(join(repoRoot, 'gbdraw', 'web', 'js', 'services', 'drawing-view.js'), join(tempDir, 'services', 'drawing-view.js'));
// svg-result-ingestion reads the mode-scoped Session version from the generated schema.
await cp(join(repoRoot, 'gbdraw', 'web', 'js', 'contracts', 'schema.generated.js'), join(tempDir, 'contracts', 'schema.generated.js'));
await writeFile(join(tempDir, 'package.json'), '{"type":"module"}\n', 'utf8');
await mkdir(join(tempDir, 'app'), { recursive: true });
await mkdir(join(tempDir, 'services', 'drawing'), { recursive: true });
await writeFile(join(tempDir, 'app', 'preview-runtime.js'), await readFile(sourcePath, 'utf8'), 'utf8');
await writeFile(join(tempDir, 'services', 'feature-dom.js'), await readFile(featureDomSourcePath, 'utf8'), 'utf8');
await Promise.all(serviceNames.map(async (name) => {
  const servicePath = join(repoRoot, 'gbdraw', 'web', 'js', 'services', name);
  await writeFile(join(tempDir, 'services', name), await readFile(servicePath, 'utf8'), 'utf8');
}));

await mkdir(join(tempDir, 'contracts'), { recursive: true });
// svg-sanitization.js and svg-result-normalization.js read the legacy attribute table.
await writeFile(join(tempDir, 'contracts', 'schema.generated.js'), await readFile(join(repoRoot, 'gbdraw', 'web', 'js', 'contracts', 'schema.generated.js'), 'utf8'), 'utf8');
await mkdir(join(tempDir, 'utils'), { recursive: true });
await Promise.all(['color-utils.js', 'contract-shape.js', 'error-normalization.js', 'field-reading.js', 'font-family-rules.generated.js', 'i18n.js', 'limited-list.js', 'named-colors.js', 'own-entry.js', 'python-spaces.js', 'reactivity.js', 'tsv-cell.js', 'typed-list.js', 'vue-raw.js', 'xml-text.js'].map(async (name) => {
  await writeFile(join(tempDir, 'utils', name), await readFile(join(repoRoot, 'gbdraw', 'web', 'js', 'utils', name), 'utf8'), 'utf8');
}));
// error-normalization.js reads Python's figure length units from the generated mode profiles.
await cp(join(repoRoot, 'gbdraw', 'web', 'js', 'mode-profiles.generated.js'), join(tempDir, 'mode-profiles.generated.js'));
// specific-color-rules.js reads the earlier palette rows a saved reset rule may be written in.
await cp(join(repoRoot, 'gbdraw', 'web', 'js', 'mode-slice-defaults.generated.js'), join(tempDir, 'mode-slice-defaults.generated.js'));
// rule-matchers.js keys its results by the row identity that feature-catalog.js owns.
await copyImportClosure(tempDir, ['services/rule-matchers.js']);

const { createPreviewRuntime } = await import(pathToFileURL(join(tempDir, 'app', 'preview-runtime.js')));

const ref = (value) => ({ value });

class FakeFeatureElement {
  constructor(id, { featureId = id, part = 'block', fill = null } = {}) {
    this.id = id;
    this.attributes = {
      'data-gbdraw-feature-id': featureId,
      'data-gbdraw-feature-part': part
    };
    if (fill !== null) this.attributes.fill = fill;
  }

  getAttribute(name) {
    return Object.hasOwn(this.attributes, name) ? this.attributes[name] : null;
  }

  setAttribute(name, value) {
    this.attributes[name] = String(value);
  }

  removeAttribute(name) {
    delete this.attributes[name];
  }
}

const makeSvg = (elements) => ({
  elements,
  isConnected: true,
  querySelectorAll: () => elements,
  // The figure has no Legend: the naming pass of a reconcile finds none.
  querySelector: () => null,
  getElementById: (id) => elements.find((element) => element.id === id) || null
});

// The released-root check alone, in its own process (end of this file).
const RELEASED_ROOT_CHECK = 'released root';
if (isSingleThreadedCheck(RELEASED_ROOT_CHECK)) {
  await checkReleasedRootIsDropped();
  console.log('released root check passed');
  process.exit(0);
}

const featureA = new FakeFeatureElement('feature-a');
const featureBBlock = new FakeFeatureElement('feature-b__part1', {
  featureId: 'feature-b',
  fill: '#111111'
});
const featureBConnector = new FakeFeatureElement('feature-b__line1', {
  featureId: 'feature-b',
  part: 'connector',
  fill: 'none'
});
const svg = makeSvg([featureA, featureBConnector, featureBBlock]);
let resultReplacementCount = 0;
let trackedResults = [
  { name: 'one.svg', content: '<svg id="old-one"></svg>' },
  { name: 'two.svg', content: '<svg id="old-two"></svg>' }
];
const resultsRef = {
  get value() { return trackedResults; },
  set value(nextResults) {
    resultReplacementCount += 1;
    trackedResults = nextResults;
  }
};
const state = {
  results: resultsRef,
  selectedResultIndex: ref(0),
  skipCaptureBaseConfig: ref(false),
  featureCatalog: ref(null),
  sessionOperationAvailability: () => null,
  svgContainer: ref({
    querySelector: (selector) => (selector === 'svg' ? svg : null)
  })
};
let serializeCount = 0;
const editRevision = { value: 0 };
const runtime = createPreviewRuntime({
  state,
  editRevision,
  serializeSvg: (targetSvg) => {
    serializeCount += 1;
    return `<svg data-count="${serializeCount}" data-elements="${targetSvg.elements.length}"></svg>`;
  }
});

// An editor's edit of the mounted elements' display, committed as every editor
// edit commits (R1); false when nothing changed or no Result is displayed.
const editDisplay = (edits) => {
  const changed = edits.filter(([element, mode]) => (mode === 'off'
    ? element.getAttribute('display') !== 'none' : element.getAttribute('display') !== null));
  changed.forEach(([element, mode]) => (mode === 'off' ? element.setAttribute('display', 'none') : element.removeAttribute('display')));
  return changed.length > 0 && runtime.commitActiveResultEdit('feature-visibility');
};

runtime.mountResultSvg(0, svg);
// U1 (R1): an editor's edit marks the mounted root changed and serializes
// nothing; the Results stay as they are.
const resultsBeforeEdits = state.results.value;
assert.equal(editDisplay([[featureA, 'off']]), true);
assert.equal(featureA.getAttribute('display'), 'none');
assert.equal(editDisplay([[featureA, 'off']]), false);
assert.equal(editDisplay([[featureA, 'on'], [featureBBlock, 'off'], [featureBConnector, 'off']]), true);
assert.equal(featureA.getAttribute('display'), null);
assert.equal(featureBBlock.getAttribute('display'), 'none');
assert.equal(featureBConnector.getAttribute('display'), 'none');
assert.deepEqual([serializeCount, resultReplacementCount], [0, 0]);
assert.equal(state.results.value, resultsBeforeEdits);
assert.equal(runtime.getActiveRuntime().dirty, true);
assert.equal(state.skipCaptureBaseConfig.value, false);
// Each edit of the root counts once, so views of the root that follow no
// Result object (the Similarity alignment overlay) measure again.
assert.equal(editRevision.value, 2);

// U2: the first read after edits serializes the root once and writes it once;
// the Result keeps its identity. A second read serializes nothing.
const identityBeforeWrite = runtime.getResultIdentity(state.results.value[0]);
const firstRead = runtime.currentResults();
assert.deepEqual([serializeCount, resultReplacementCount], [1, 1]);
assert.equal(firstRead, state.results.value);
assert.equal(firstRead[0].content, '<svg data-count="1" data-elements="3"></svg>');
assert.equal(runtime.getResultIdentity(firstRead[0]), identityBeforeWrite);
assert.equal(runtime.getActiveRuntime().dirty, false);
// The write leaves the remount-only flag alone (OV-1758).
assert.equal(state.skipCaptureBaseConfig.value, false);
assert.equal(runtime.currentResults(), firstRead);
assert.deepEqual([serializeCount, resultReplacementCount], [1, 1]);

// U4: a Result switch writes the departing Result's edits before it releases it.
featureBBlock.setAttribute('fill', '#abcdef');
assert.equal(runtime.commitActiveResultEdit('feature-fill'), true);
assert.deepEqual([serializeCount, resultReplacementCount], [1, 1]);
runtime.selectResult(1);
assert.deepEqual([serializeCount, resultReplacementCount], [2, 2]);
assert.equal(state.results.value[0].content, '<svg data-count="2" data-elements="3"></svg>');
assert.equal(state.skipCaptureBaseConfig.value, false);
assert.equal(state.selectedResultIndex.value, 1);
assert.equal(runtime.getActiveRuntime(), null);

const legacyConnector = new FakeFeatureElement('feature-c__line1', {
  featureId: '',
  part: '',
  fill: 'none'
});
delete legacyConnector.attributes['data-gbdraw-feature-id'];
delete legacyConnector.attributes['data-gbdraw-feature-part'];
const legacyBlock = new FakeFeatureElement('feature-c__part1', {
  featureId: '',
  part: '',
  fill: '#222222'
});
delete legacyBlock.attributes['data-gbdraw-feature-id'];
delete legacyBlock.attributes['data-gbdraw-feature-part'];
const legacySvg = makeSvg([legacyConnector, legacyBlock]);
state.svgContainer.value = { querySelector: (selector) => (selector === 'svg' ? legacySvg : null) };
assert.equal(editDisplay([[legacyBlock, 'off'], [legacyConnector, 'off']]), true);
assert.equal(legacyBlock.getAttribute('display'), 'none');
assert.equal(legacyConnector.getAttribute('display'), 'none');
assert.equal(runtime.getActiveRuntime().resultIndex, 1);
assert.equal(runtime.currentResults()[1].content, '<svg data-count="3" data-elements="2"></svg>');

// E1: a Session Load releases the displayed Result; a Load that fails and
// rolls back selects the same Result again, under the same root, which edits
// commit into as before (REVIEW-2 R).
{
  const kept = state.results.value;
  runtime.clearActiveRuntime();
  // The Load empties the Results, fails, and its rollback resets again.
  state.results.value = [];
  runtime.clearActiveRuntime();
  state.results.value = [...kept];
  const writes = resultReplacementCount;
  assert.equal(editDisplay([[legacyBlock, 'on'], [legacyConnector, 'on']]), true);
  assert.equal(runtime.getActiveRuntime().svg, legacySvg);
  assert.equal(resultReplacementCount, writes);
  assert.equal(runtime.currentResults()[1].content, '<svg data-count="4" data-elements="2"></svg>');
  assert.equal(resultReplacementCount, writes + 1);
}

// U6: a released root bound again is marked changed. The Results selected
// again may be a copy taken before its last edit (a Load's rollback), so the
// next read writes the root once.
{
  const keptBeforeEdit = runtime.currentResults();
  assert.equal(editDisplay([[legacyBlock, 'off']]), true);
  // The release writes the edit into the departing Result while it is current.
  const writesBeforeRelease = resultReplacementCount;
  runtime.clearActiveRuntime();
  assert.equal(resultReplacementCount, writesBeforeRelease + 1);
  assert.equal(state.results.value[1].content, '<svg data-count="5" data-elements="2"></svg>');
  state.results.value = keptBeforeEdit;
  const writes = resultReplacementCount;
  // Binds the released root again and edits nothing.
  assert.equal(runtime.commitResultEdit(1, () => false), false);
  assert.equal(runtime.getActiveRuntime().svg, legacySvg);
  assert.equal(runtime.getActiveRuntime().dirty, true);
  assert.equal(runtime.currentResults()[1].content, '<svg data-count="6" data-elements="2"></svg>');
  assert.equal(resultReplacementCount, writes + 1);
}

// E1: a mode switch releases the displayed Result and installs the other
// mode's Results before the next render replaces the released root. An edit
// made in between (a Show Depth repair) leaves the arriving Result alone.
{
  runtime.clearActiveRuntime();
  const arriving = [{ name: 'arriving.svg', content: '<svg id="arriving"></svg>' }];
  state.results.value = arriving;
  state.selectedResultIndex.value = 0;
  const writes = resultReplacementCount;
  assert.equal(editDisplay([[legacyBlock, 'off']]), false);
  assert.equal(runtime.commitActiveResultEdit('track-visibility'), false);
  assert.equal(resultReplacementCount, writes);
  assert.equal(state.results.value[0].content, '<svg id="arriving"></svg>');
  assert.equal(runtime.getActiveRuntime(), null);
  // The render mounts the arriving Result's own root, which edits commit into.
  const arrivingBlock = new FakeFeatureElement('feature-d__part1', { featureId: 'feature-d', fill: '#333333' });
  const arrivingSvg = makeSvg([arrivingBlock]);
  state.svgContainer.value = { querySelector: (selector) => (selector === 'svg' ? arrivingSvg : null) };
  assert.equal(editDisplay([[arrivingBlock, 'off']]), true);
  assert.equal(runtime.getActiveRuntime().svg, arrivingSvg);
  assert.equal(state.results.value[0].content, '<svg id="arriving"></svg>');
  assert.equal(runtime.currentResults()[0].content, '<svg data-count="7" data-elements="1"></svg>');
}

// OV-345: a display, History restore, or Reset that changes nothing in the
// displayed Result neither lays out its Legend nor serializes it, so the
// Result keeps the bytes it has (Python's, after a Generate or a Load).
{
  const { createEmptySvgMutationPlan } = await import(pathToFileURL(join(tempDir, 'services', 'svg-result-ingestion.js')));
  const shown = state.results.value[0];
  const serialized = serializeCount;
  const writes = resultReplacementCount;
  let laidOut = 0;
  const afterApply = () => { laidOut += 1; };
  assert.equal(runtime.applyEditorOperations(null, { afterApply }), false);
  assert.equal(runtime.applyEditorOperations(createEmptySvgMutationPlan(1).operationsByResult[0], { domains: [], afterApply }), false);
  assert.deepEqual([serializeCount, resultReplacementCount, laidOut], [serialized, writes, 0]);
  assert.equal(state.results.value[0], shown);
}

// U3 (OV-345): a read after an edit that leaves the root's text as the
// Result holds it writes nothing. U5: a release after the Results were
// replaced writes nothing and drops the edits (their Results were captured).
{
  let content = '<svg id="same"></svg>';
  let serialized = 0;
  let writes = 0;
  let list = [{ name: 'same.svg', content }];
  const root = makeSvg([]);
  const ownState = {
    results: { get value() { return list; }, set value(next) { writes += 1; list = next; } },
    selectedResultIndex: ref(0),
    skipCaptureBaseConfig: ref(false),
    featureCatalog: ref(null),
    sessionOperationAvailability: () => null,
    svgContainer: ref({ querySelector: (selector) => (selector === 'svg' ? root : null) })
  };
  const own = createPreviewRuntime({ state: ownState, serializeSvg: () => { serialized += 1; return content; } });
  own.mountResultSvg(0, root);
  const shown = list[0];
  assert.equal(own.commitActiveResultEdit('palette'), true);
  assert.equal(own.currentResults()[0], shown);
  assert.deepEqual([serialized, writes], [1, 0]);

  content = '<svg id="edited"></svg>';
  assert.equal(own.commitActiveResultEdit('palette'), true);
  const mounted = own.getActiveRuntime();
  // A Load or a Generate installed other Results before the release.
  list = [{ name: 'other.svg', content: '<svg id="other"></svg>' }];
  own.clearActiveRuntime();
  assert.deepEqual([serialized, writes], [1, 0]);
  assert.equal(mounted.dirty, false);
  assert.equal(list[0].content, '<svg id="other"></svg>');
}

const structuralMetrics = [];
const lifecycleEvents = [];
globalThis.__GBDRAW_TEST_HOOKS__ = {
  onStructuralMetric(metric) {
    structuralMetrics.push(metric);
  },
  onSessionLifecycleEvent(event) {
    lifecycleEvents.push(event);
  }
};
const readinessResult = { name: 'ready.svg', content: '<svg></svg>' };
const readinessRoot = makeSvg([]);
const readinessState = {
  results: ref([readinessResult]),
  selectedResultIndex: ref(0),
  skipCaptureBaseConfig: ref(false),
  sessionOperationAvailability: () => null,
  featureCatalog: ref({ schema: 4, items: [] }),
  svgContainer: ref({
    querySelector: (selector) => (selector === 'svg' ? readinessRoot : null)
  })
};
const readinessRuntime = createPreviewRuntime({
  state: readinessState,
  serializeSvg: () => '<svg></svg>'
});
const binderCalls = new Map();
const countStep = (name) => {
  binderCalls.set(name, Number(binderCalls.get(name) || 0) + 1);
};
readinessRuntime.configureMountedResultBinder({
  adoptLegend: () => countStep('legend'),
  bindComposition: () => countStep('composition'),
  setupDragAffordances: () => countStep('drag'),
  installDelegatedInteractions: () => countStep('interactions'),
  synchronizeLabelEditor: () => countStep('label'),
  initializeStrokeAndCanvas: () => countStep('stroke-canvas'),
  reconcileSelection: () => countStep('selection')
});
const readyExpectation = readinessRuntime.registerReadinessExpectation({
  result: readinessResult,
  resultIndex: 0,
  artifactIdentity: { fingerprint: 'artifact-ready' },
  generationToken: 'generation-1',
  catalogState: readinessState.featureCatalog.value,
  phase: 'generate',
  isCurrent: () => true
});
const readyContext = readinessRuntime.createMountedResultContext({
  root: readinessRoot,
  result: readinessResult,
  resultIndex: 0
});
const readyReceipt = await readinessRuntime.bindMountedResult(readyContext);
assert.equal(await readyExpectation.promise, readyReceipt);
assert.deepEqual(Object.keys(readyReceipt).sort(), [
  'artifactIdentity',
  'bindSequence',
  'generationToken',
  'phase',
  'readyTimestamp',
  'requiredBindingFlags',
  'resultIdentity',
  'resultIndex',
  'rootGeneration',
  'rootIdentity'
]);
assert.deepEqual(readyReceipt.requiredBindingFlags, {
  rootAdopted: true,
  legendReady: true,
  compositionReady: true,
  dragReady: true,
  interactionsReady: true,
  labelEditorReady: true,
  strokeCanvasReady: true,
  selectionReady: true
});
assert.equal(readinessRuntime.isActiveResultReady(), true);
for (const step of [
  'legend',
  'composition',
  'drag',
  'interactions',
  'label',
  'stroke-canvas',
  'selection'
]) {
  assert.equal(binderCalls.get(step), 1, step);
}

const repeatedContext = readinessRuntime.createMountedResultContext({
  root: readinessRoot,
  result: readinessResult,
  resultIndex: 0
});
assert.equal(await readinessRuntime.bindMountedResult(repeatedContext), readyReceipt);
assert.equal(binderCalls.get('legend'), 1);

const incompleteResult = { name: 'incomplete.svg', content: '<svg></svg>' };
readinessState.results.value = [incompleteResult];
const incompleteRoot = makeSvg([]);
readinessState.svgContainer.value = {
  querySelector: (selector) => (selector === 'svg' ? incompleteRoot : null)
};
const incompleteExpectation = readinessRuntime.registerReadinessExpectation({
  result: incompleteResult,
  resultIndex: 0,
  artifactIdentity: 'artifact-incomplete',
  generationToken: 'generation-incomplete',
  phase: 'generate-incomplete',
  isCurrent: () => true
});
const incompleteContext = readinessRuntime.createMountedResultContext({
  root: incompleteRoot,
  result: incompleteResult,
  resultIndex: 0
});
assert.equal(readinessRuntime.acceptReadyReceipt(Object.freeze({
  artifactIdentity: incompleteContext.artifactIdentity,
  resultIdentity: incompleteContext.resultIdentity,
  resultIndex: incompleteContext.resultIndex,
  generationToken: incompleteContext.generationToken,
  rootGeneration: incompleteContext.rootGeneration,
  bindSequence: incompleteContext.bindSequence,
  requiredBindingFlags: Object.freeze({ rootAdopted: true }),
  phase: incompleteContext.phase
})).accepted, false);
await assert.rejects(incompleteExpectation.promise, /did not complete/);

const canceledExpectation = readinessRuntime.registerReadinessExpectation({
  result: incompleteResult,
  resultIndex: 0,
  artifactIdentity: 'artifact-canceled',
  generationToken: 'generation-canceled',
  phase: 'generate-canceled',
  isCurrent: () => true
});
const canceledContext = readinessRuntime.createMountedResultContext({
  root: incompleteRoot,
  result: incompleteResult,
  resultIndex: 0
});
assert.equal(
  readinessRuntime.invalidateReadinessExpectation(
    'generation-canceled',
    new Error('canceled generation')
  ),
  true
);
await assert.rejects(canceledExpectation.promise, /canceled generation/);
assert.equal(readinessRuntime.acceptReadyReceipt(Object.freeze({
  artifactIdentity: canceledContext.artifactIdentity,
  resultIdentity: canceledContext.resultIdentity,
  resultIndex: canceledContext.resultIndex,
  generationToken: canceledContext.generationToken,
  rootIdentity: canceledContext.rootGeneration,
  rootGeneration: canceledContext.rootGeneration,
  bindSequence: canceledContext.bindSequence,
  requiredBindingFlags: Object.freeze({
    rootAdopted: true,
    legendReady: true,
    compositionReady: true,
    dragReady: true,
    interactionsReady: true,
    labelEditorReady: true,
    strokeCanvasReady: true,
    selectionReady: true
  }),
  readyTimestamp: Date.now(),
  phase: canceledContext.phase
})).accepted, false);

const staleResult = { name: 'stale.svg', content: '<svg></svg>' };
const staleRoot = makeSvg([]);
readinessState.results.value = [staleResult];
readinessState.svgContainer.value = {
  querySelector: (selector) => (selector === 'svg' ? staleRoot : null)
};
const staleExpectation = readinessRuntime.registerReadinessExpectation({
  result: staleResult,
  resultIndex: 0,
  artifactIdentity: 'artifact-stale',
  generationToken: 'generation-stale',
  phase: 'generate-stale',
  isCurrent: () => false
});
const staleContext = readinessRuntime.createMountedResultContext({
  root: staleRoot,
  result: staleResult,
  resultIndex: 0
});
await assert.rejects(readinessRuntime.bindMountedResult(staleContext), /stale or canceled/);
await assert.rejects(staleExpectation.promise, /stale or canceled/);

const failedResult = { name: 'failed.svg', content: '<svg></svg>' };
const failedRoot = makeSvg([]);
readinessState.results.value = [failedResult];
readinessState.svgContainer.value = {
  querySelector: (selector) => (selector === 'svg' ? failedRoot : null)
};
readinessRuntime.configureMountedResultBinder({
  adoptLegend: () => { throw new Error('forced binder failure'); }
});
const failedExpectation = readinessRuntime.registerReadinessExpectation({
  result: failedResult,
  resultIndex: 0,
  artifactIdentity: 'artifact-failed',
  generationToken: 'generation-failed',
  phase: 'generate-failed',
  isCurrent: () => true
});
const failedContext = readinessRuntime.createMountedResultContext({
  root: failedRoot,
  result: failedResult,
  resultIndex: 0
});
await assert.rejects(
  readinessRuntime.bindMountedResult(failedContext),
  /forced binder failure/
);
await assert.rejects(failedExpectation.promise, /forced binder failure/);

const selectedResult = { name: 'selected.svg', content: '<svg></svg>' };
const selectedRoot = makeSvg([]);
readinessState.results.value = [failedResult, selectedResult];
readinessRuntime.configureMountedResultBinder({
  adoptLegend: () => countStep('selection-flow-legend')
});
assert.equal(readinessRuntime.selectResult(1), true);
readinessState.svgContainer.value = {
  querySelector: (selector) => (selector === 'svg' ? selectedRoot : null)
};
const selectedContext = readinessRuntime.createMountedResultContext({
  root: selectedRoot,
  result: selectedResult,
  resultIndex: 1
});
const selectedReceipt = await readinessRuntime.bindMountedResult(selectedContext);
assert.equal(selectedReceipt.resultIndex, 1);
assert.equal(binderCalls.get('selection-flow-legend'), 1);

const metricTotal = (name, phase = null) => structuralMetrics
  .filter((metric) => metric.name === name && (phase === null || metric.phase === phase))
  .reduce((total, metric) => total + Number(metric.value || 0), 0);
assert.equal(metricTotal('previewMaterializationObservedCount', 'generate'), 1);
assert.equal(metricTotal('previewMountAdoptionCount', 'generate'), 1);
assert.equal(metricTotal('previewBinderInvocationCount', 'generate'), 1);
assert.equal(metricTotal('previewReadyReceiptEmittedCount', 'generate'), 1);
assert.equal(metricTotal('previewReadyReceiptAcceptedCount', 'generate'), 1);
assert.equal(metricTotal('previewDuplicateBindRejectedCount', 'generate'), 1);
assert.equal(metricTotal('featureDomFullScanCount', 'generate'), 0);
assert.equal(metricTotal('perFeatureListenerRegistrationCount', 'generate'), 0);
assert.equal(metricTotal('featureSearchIndexBuildCount', 'generate'), 0);
assert.ok(lifecycleEvents.some(({ name }) => name === 'preview.ready-receipt-accepted'));

// OV-16: a Generate that fails before it replaces the Result rolls back to the
// Result that is still mounted. The restore changes nothing the mount watcher
// observes, so the rollback binds that root itself and settles.
const keptResult = { name: 'kept.svg', content: '<svg></svg>' };
const keptRoot = makeSvg([]);
const keptState = {
  results: ref([keptResult]),
  selectedResultIndex: ref(0),
  skipCaptureBaseConfig: ref(false),
  featureCatalog: ref(null),
  sessionOperationAvailability: () => null,
  svgContainer: ref({
    querySelector: (selector) => (selector === 'svg' ? keptRoot : null)
  })
};
const keptRuntime = createPreviewRuntime({ state: keptState, serializeSvg: () => '<svg></svg>' });
let keptBindCount = 0;
keptRuntime.configureMountedResultBinder({ adoptLegend: () => { keptBindCount += 1; } });
const keptExpectation = keptRuntime.registerReadinessExpectation({
  result: keptResult,
  resultIndex: 0,
  generationToken: 'generation-kept',
  phase: 'generate-kept',
  isCurrent: () => true
});
const keptReceipt = await keptRuntime.bindMountedResult(keptRuntime.createMountedResultContext({
  root: keptRoot,
  result: keptResult,
  resultIndex: 0
}));
assert.equal(await keptExpectation.promise, keptReceipt);
const keptHandle = {
  ownerSet: { results: keptState.results.value },
  mutableIntent: { ui: { selectedResultIndex: 0 } }
};
// The restore owner installs the same Result set and marks the remount as an
// incremental edit, as restoreGeneratedArtifactHandle does.
const restoreKept = async () => {
  keptState.skipCaptureBaseConfig.value = true;
  keptState.results.value = keptHandle.ownerSet.results;
};
const settleWithin = (promise) => {
  let timer;
  return Promise.race([
    promise,
    new Promise((resolve) => { timer = setTimeout(() => resolve('unsettled'), 1000); })
  ]).finally(() => clearTimeout(timer));
};
// Generate's rollback invalidates the displayed receipt before it restores.
keptRuntime.invalidateReadyReceipt(keptReceipt, 'History finalization failed.');
const restoredReceipt = await settleWithin(keptRuntime.restorePreviousSelectedResult({
  handle: keptHandle,
  restore: restoreKept
}));
assert.notEqual(restoredReceipt, 'unsettled', 'the rollback must settle when the Result stays mounted');
assert.equal(restoredReceipt.resultIndex, 0);
assert.equal(restoredReceipt.phase, 'rollback-restoration');
assert.equal(keptBindCount, 2);
assert.equal(keptRuntime.isActiveResultReady(), true);
assert.equal(keptState.skipCaptureBaseConfig.value, false);
// The target-record rollback restores without invalidating the receipt first.
const targetReceipt = await settleWithin(keptRuntime.restorePreviousSelectedResult({
  handle: keptHandle,
  phase: 'target-history-finalization-rollback',
  restore: restoreKept
}));
assert.notEqual(targetReceipt, 'unsettled', 'the rollback must settle when the receipt is still valid');
assert.equal(targetReceipt.phase, 'target-history-finalization-rollback');
assert.equal(keptBindCount, 3);
assert.equal(keptRuntime.isActiveResultReady(), true);

// OV-3773: a drawing switch whose arriving drawing shows the Result the mounted root already shows (a drawing that
// displays another's Result) releases it and expects it again. The mount watcher observes no change, so the
// expectation binds that root itself and settles; a Save waiting on the readiness ends.
{
  const switchedBefore = keptBindCount;
  keptRuntime.clearActiveRuntime();
  const arrival = keptRuntime.presentSelectedResult({ modeArrival: true });
  const arrivalReceipt = await settleWithin(arrival.promise);
  assert.notEqual(arrivalReceipt, 'unsettled', 'the arrival must settle when the mounted root shows its Result');
  assert.equal(arrivalReceipt.phase, 'result-selection');
  assert.equal(await settleWithin(keptRuntime.pendingReadiness() ?? Promise.resolve(arrivalReceipt)), arrivalReceipt);
  assert.equal(keptBindCount, switchedBefore + 1);
  assert.equal(keptRuntime.isActiveResultReady(), true);
  // A Result switch to another Result is the mount watcher's to bind: nothing binds before the render.
  const otherResult = { name: 'other.svg', content: '<svg id="other"></svg>' };
  keptState.results.value = [keptResult, otherResult];
  keptRuntime.selectResult(1);
  assert.equal(keptBindCount, switchedBefore + 1);
  assert.equal(await settleWithin(keptRuntime.pendingReadiness()), 'unsettled');
}

// OV-3737: a root released with its Result is kept only while it is the mounted
// root. Once the binder adopts the next render's root, nothing holds the
// released one. The check runs in a single-threaded process
// (helpers/single-threaded-check.mjs), started at the end of this file, where
// one turn and one full collection free whatever no JavaScript reference holds.
async function checkReleasedRootIsDropped() {
  assert.equal(typeof globalThis.gc, 'function', 'the check runs with --expose-gc');
  const ownResults = { value: [{ name: 'first.svg', content: '<svg id="first"></svg>' }] };
  let mounted = null;
  const ownState = {
    results: ownResults,
    selectedResultIndex: ref(0),
    skipCaptureBaseConfig: ref(false),
    featureCatalog: ref(null),
    sessionOperationAvailability: () => null,
    svgContainer: ref({ querySelector: (selector) => (selector === 'svg' ? mounted : null) })
  };
  const own = createPreviewRuntime({ state: ownState, serializeSvg: () => '<svg></svg>' });
  own.configureMountedResultBinder({});
  const releasedRoot = (() => {
    const root = makeSvg([new FakeFeatureElement('feature-r')]);
    mounted = root;
    own.mountResultSvg(0, root);
    // A Session reset or a mode switch releases the displayed Result.
    own.clearActiveRuntime();
    return new WeakRef(root);
  })();
  // The next render mounts its own root, which the binder adopts.
  const next = { name: 'next.svg', content: '<svg id="next"></svg>' };
  ownResults.value = [next];
  mounted = makeSvg([]);
  own.registerReadinessExpectation({
    result: next, resultIndex: 0, artifactIdentity: 'artifact-next', generationToken: 'generation-next',
    catalogState: null, phase: 'generate', isCurrent: () => true
  });
  await own.bindMountedResult(own.createMountedResultContext({ root: mounted, result: next, resultIndex: 0 }));
  assert.equal(own.getActiveRuntime().svg, mounted);
  // A new WeakRef keeps its target until the turn ends; then one collection.
  await new Promise((resolve) => { setImmediate(resolve); });
  globalThis.gc();
  assert.equal(releasedRoot.deref(), undefined, 'the released root is not held after the next root is adopted');
}
{
  const check = runSingleThreadedCheck(import.meta.url, RELEASED_ROOT_CHECK);
  assert.equal(check.status, 0, check.output);
  assert.match(check.output, /^released root check passed$/m, check.output);
}

// OV-4562: an edit of a Result that is not displayed parses its content and edits its root
// only when the root is a Result root (`resultSvgRoot`): an `svg` root in the SVG namespace, of that letter case, in a
// well-formed text. Any other root is refused, and the edit does not run on an element without getElementById.
{
  const { installSvgDom } = await import(pathToFileURL(join(repoRoot, 'tools', 'svg-dom.mjs')));
  const parserBefore = globalThis.DOMParser;
  installSvgDom();
  try {
    const shown = { value: [] };
    const own = createPreviewRuntime({
      state: {
        results: shown, selectedResultIndex: ref(0), skipCaptureBaseConfig: ref(false), featureCatalog: ref(null),
        sessionOperationAvailability: () => null, svgContainer: ref({ querySelector: () => null })
      },
      serializeSvg: () => '<svg xmlns="http://www.w3.org/2000/svg" id="edited"></svg>'
    });
    /** @param {string} content */
    const editedAs = (content) => {
      shown.value = [{ name: 'other.svg', content }];
      const roots = [];
      const committed = own.commitResultEdit(0, (root, { mounted }) => { roots.push([root.localName, mounted]); return true; });
      return { committed, roots, content: shown.value[0].content };
    };
    for (const content of [
      '<svg id="no-namespace"></svg>',
      '<SVG xmlns="http://www.w3.org/2000/svg"></SVG>',
      '<svg xmlns="http://www.w3.org/2000/svg"><g></svg>'
    ]) {
      assert.deepEqual(editedAs(content), { committed: false, roots: [], content }, content);
    }
    assert.deepEqual(editedAs('<svg xmlns="http://www.w3.org/2000/svg" id="kept"></svg>'), {
      committed: true, roots: [['svg', false]], content: '<svg xmlns="http://www.w3.org/2000/svg" id="edited"></svg>'
    });
  } finally {
    globalThis.DOMParser = parserBefore;
  }
}

console.log('preview runtime tests passed');
