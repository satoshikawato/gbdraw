// OV-4840: the similarity-group highlight (app/orthogroups.js) draws the group's features blue from one page
// stylesheet rule while the preview surface is marked, and writes nothing into the mounted Result: a stroke edit
// made during it records Python's stroke, the Result serialized during it (History, Save, export) holds no
// highlight, and the readers of the drawn stroke (the feature popup, a stroke edit's comparison) read Python's.
// Sessions an earlier gbdraw saved while a group was highlighted get their strokes back at Load.
import assert from 'node:assert/strict';
import test from 'node:test';
import { loadPageVue } from './helpers/vue-runtime.mjs';
import { installSvgDom } from '../../tools/svg-dom.mjs';
import { withDrawings } from './helpers/drawing-state.mjs';

const Vue = loadPageVue();
globalThis.window = { Vue, DOMPurify: { sanitize: (value) => value } };
// The page head, which holds the highlight's stylesheet.
const pageHead = [];
globalThis.document = { createElement: () => ({ textContent: '', setAttribute: () => {} }), head: { append: (node) => pageHead.push(node) } };
installSvgDom();
globalThis.CSS = { escape: (value) => String(value) };
// The text of an element of this DOM as it is now (the installed serializer gives the parsed text back).
const serialize = (node) => (typeof node === 'string' ? node : `<${node.tagName}${
  [...node.attributes].map(([name, value]) => ` ${name}="${value}"`).join('')}>${node.childNodes.map(serialize).join('')}</${node.tagName}>`);
globalThis.XMLSerializer = class { serializeToString(node) { return serialize(node); } };

const { createOrthogroupEditor } = await import('../../gbdraw/web/js/app/orthogroups.js');
const {
  admitLegacyImportedResults, createEmptySvgMutationPlan, createLegacyImportResultSource, createSavedResultPlan, getCommittedSvgContent,
  reconcileMountedResult
} = await import('../../gbdraw/web/js/services/svg-result-ingestion.js');
const { serializeCleanSvg } = await import('../../gbdraw/web/js/services/svg-serialization.js');
const { popupBlockStroke } = await import('../../gbdraw/web/js/app/feature-editor/svg-actions.js');
const { strokeColorAttributeMatches, strokeWidthAttributeMatches } = await import('../../gbdraw/web/js/app/feature-editor/color-actions.js');
const {
  FEATURE_ID_ATTRIBUTE, RENDERED_FEATURE_ID_ATTRIBUTE, featureElementSelector, getFeatureElements, getFeatureIdentity, normalizeFeatureIdentity
} = await import('../../gbdraw/web/js/services/feature-dom.js');

const HIGHLIGHT = 'data-gbdraw-similarity-highlight';
const block = (id, stable) => `<path id="${id}" data-gbdraw-feature-id="${id}" data-gbdraw-feature-part="block" data-gbdraw-record-index="0"`
  + ` data-gbdraw-stable-feature-id="${stable}" fill="#84b9ec" stroke="#000000" stroke-width="0.5" d="M0 0h1"/>`;
const parse = (text) => new DOMParser().parseFromString(text, 'image/svg+xml').documentElement;

// A mounted Result of two features on its preview surface, and the similarity-group editor of a group of the first.
const mounted = () => {
  const svg = parse(`<svg xmlns="http://www.w3.org/2000/svg"><g id="features">${block('f1', 's1')}${block('f2', 's2')}</g></svg>`);
  const attributes = new Set();
  const surface = {
    querySelector: () => svg, setAttribute: (name) => attributes.add(name),
    removeAttribute: (name) => attributes.delete(name), hasAttribute: (name) => attributes.has(name)
  };
  const feature = (id, stable) => ({ type: 'CDS', svg_id: id, record_idx: 0, stable_feature_id: stable, qualifiers: {} });
  const editor = createOrthogroupEditor({
    state: withDrawings({
      mode: 'linear', orthogroups: Vue.ref([{ id: 'og_1', members: [{ recordIndex: 0, stableFeatureId: 's1' }] }]),
      selectedOrthogroupId: Vue.ref('og_1'), orthogroupSearch: Vue.ref(''), orthogroupSortMode: Vue.ref('id'),
      clickedFeature: Vue.ref(null), showRightDrawer: Vue.ref(false), rightDrawerTab: Vue.ref('features'),
      svgContainer: Vue.shallowRef(surface), linearSeqs: Vue.reactive([]),
      extractedFeatures: Vue.shallowRef([feature('f1', 's1'), feature('f2', 's2')]), biologicalFeatures: Vue.ref([])
    }),
    memberAction: () => null
  });
  return { svg, surface, editor };
};

test('the highlight draws the group from the page stylesheet while its surface is marked', () => {
  const { svg, surface, editor } = mounted();
  editor.highlightOrthogroupById('og_1');
  assert.ok(surface.hasAttribute(HIGHLIGHT));
  assert.equal(pageHead.at(-1).textContent, `[${HIGHLIGHT}] svg :is(path[data-gbdraw-feature-id="f1"]`
    + ':not([data-gbdraw-rendered-feature-id]:not([data-gbdraw-rendered-feature-id=""]))) { stroke: #2563eb; stroke-width: 2.4px; }');
  assert.deepEqual(['f1', 'f2'].map((id) => svg.getElementById(id).getAttribute('stroke')), ['#000000', '#000000']);
  editor.clearOrthogroupHighlight();
  assert.ok(!surface.hasAttribute(HIGHLIGHT));
  assert.equal(pageHead.at(-1).textContent, '');
});

test('a stroke edit made while a group is highlighted records Python\'s stroke, and Clear keeps the edit', () => {
  const { svg, editor } = mounted();
  editor.highlightOrthogroupById('og_1');
  reconcileMountedResult(svg, {
    ...createEmptySvgMutationPlan(1).operationsByResult[0],
    featureStrokes: [{ renderedId: 'f1', strokeColor: '#ff00ff', strokeWidth: 3 }]
  });
  const edited = svg.getElementById('f1');
  assert.deepEqual(['data-gbdraw-base-stroke', 'data-gbdraw-base-stroke-width'].map((name) => edited.getAttribute(name)), ['#000000', '0.5']);
  editor.clearOrthogroupHighlight();
  assert.deepEqual(['stroke', 'stroke-width'].map((name) => edited.getAttribute(name)), ['#ff00ff', '3']);
});

test('the Result serialized while a group is highlighted is the Result without it', () => {
  const { svg, editor } = mounted();
  const drawn = serializeCleanSvg(svg);
  editor.highlightOrthogroupById('og_1');
  const highlighted = serializeCleanSvg(svg);
  assert.doesNotMatch(highlighted, /#2563eb|og-original/);
  assert.equal(highlighted, drawn);
});

test('the feature popup and a stroke edit read the drawn stroke while a group is highlighted', () => {
  const { svg, editor } = mounted();
  editor.highlightOrthogroupById('og_1');
  const elements = getFeatureElements(svg, 'f1');
  assert.deepEqual(popupBlockStroke(elements, elements[0]), { strokeColor: '#000000', strokeWidth: 0.5 });
  assert.equal(strokeColorAttributeMatches(elements[0], '#000000'), true);
  assert.equal(strokeWidthAttributeMatches(elements[0], 0.5), true);
});

// gbdraw 0.12.0 to 0.14.5 wrote the highlight into the Result: a blue stroke and, in `data-og-original-*`, the
// value before it ('': none). A Session saved while a group was highlighted holds both.
const savedPath = (id, attributes) => `<path id="${id}" data-gbdraw-feature-id="${id}" ${attributes} d="M0 0h1"/>`;
const savedResult = (paths) => `<svg xmlns="http://www.w3.org/2000/svg"><g id="features">${paths.join('')}</g></svg>`;
// The stroke attributes of each feature of a Result after Load's plan for a current Session.
const strokesAfterPlan = (content, ids) => {
  const results = [{ name: 'diagram.svg', content }];
  const plan = createSavedResultPlan(results, { renderedFeaturesByResult: [[]] }, null);
  assert.equal(plan.kind, 'MUTATING');
  const svg = parse(content);
  plan.operationsByResult[0].callerTransforms.forEach((transform) => transform(svg, { result: results[0], resultIndex: 0 }));
  return strokesOf(svg, ids);
};
const strokesOf = (svg, ids) => Object.fromEntries(ids.map((id) => [id, Object.fromEntries(
  [...svg.getElementById(id).attributes].filter(([name]) => name.includes('stroke'))
)]));

test('Load puts back the strokes a Session saved while a group was highlighted', () => {
  const path = savedPath;
  const content = '<svg xmlns="http://www.w3.org/2000/svg"><g id="features">'
    // Highlighted.
    + path('f1', 'stroke="#2563eb" stroke-width="2.4" data-og-original-stroke="#000000" data-og-original-stroke-width="0.5"')
    // Highlighted where Python drew no stroke.
    + path('f2', 'stroke="#2563eb" stroke-width="2.4" data-og-original-stroke="" data-og-original-stroke-width=""')
    // Edited during the highlight, which the edit recorded as Python's stroke.
    + path('f3', 'stroke="#ff00ff" stroke-width="3" data-gbdraw-base-stroke="#2563eb" data-gbdraw-base-stroke-width="2.4"'
      + ' data-og-original-stroke="#000000" data-og-original-stroke-width="0.5"')
    // Its color edited back to Python's during the highlight; its width still the highlight's.
    + path('f4', 'stroke="#000000" stroke-width="2.4" data-gbdraw-base-stroke="#2563eb"'
      + ' data-og-original-stroke="#000000" data-og-original-stroke-width="0.5"')
    + '</g></svg>';
  assert.deepEqual(strokesAfterPlan(content, ['f1', 'f2', 'f3', 'f4']), {
    f1: { stroke: '#000000', 'stroke-width': '0.5' },
    f2: {},
    f3: { stroke: '#ff00ff', 'stroke-width': '3', 'data-gbdraw-base-stroke': '#000000', 'data-gbdraw-base-stroke-width': '0.5' },
    f4: { stroke: '#000000', 'stroke-width': '0.5' }
  });
});

// gbdraw 0.12.0 to 0.13.0 wrote Sessions 29 and 30, whose Results Load admits without a catalog
// (`admitLegacyImportedResults`); 0.12.1 wrote the mounted figure at every Save.
test('Load puts back the strokes of a Session admitted without a catalog that was saved while a group was highlighted', () => {
  const content = savedResult([
    savedPath('f1', 'stroke="#2563eb" stroke-width="2.4" data-og-original-stroke="#000000" data-og-original-stroke-width="0.5"'),
    savedPath('f2', 'stroke="#000000" stroke-width="0.5"')
  ]);
  const [admitted] = admitLegacyImportedResults(createLegacyImportResultSource([{ name: 'diagram.svg', content }]), { displayChecks: null });
  assert.deepEqual(strokesOf(parse(getCommittedSvgContent(admitted)), ['f1', 'f2']), {
    f1: { stroke: '#000000', 'stroke-width': '0.5' },
    f2: { stroke: '#000000', 'stroke-width': '0.5' }
  });
});

// Python drew the highlight's own stroke, and a stroke edit made before the highlight recorded it as Python's.
test('Load keeps a stroke edit made before the highlight where Python drew the highlight\'s stroke', () => {
  const content = savedResult([
    savedPath('f1', 'stroke="#2563eb" stroke-width="2.4" data-gbdraw-base-stroke="#2563eb" data-gbdraw-base-stroke-width="2.4"'
      + ' data-og-original-stroke="#ff0000" data-og-original-stroke-width="3"'),
    savedPath('f2', 'stroke="#2563eb" stroke-width="2.4"')
  ]);
  assert.deepEqual(strokesAfterPlan(content, ['f1', 'f2']), {
    f1: { stroke: '#ff0000', 'stroke-width': '3', 'data-gbdraw-base-stroke': '#2563eb', 'data-gbdraw-base-stroke-width': '2.4' },
    f2: { stroke: '#2563eb', 'stroke-width': '2.4' }
  });
});

// A stroke edit made during the highlight recorded the highlight's stroke as Python's; Clear then dropped the
// highlight's record. Python's stroke is the one the features of the same kind that no edit reached show.
test('Load records Python\'s stroke where an edit during the highlight recorded the highlight\'s and Clear followed', () => {
  const content = savedResult([
    savedPath('f1', 'stroke="#ff0000" stroke-width="3" data-gbdraw-base-stroke="#2563eb" data-gbdraw-base-stroke-width="2.4"'),
    savedPath('f2', 'stroke="#000000" stroke-width="3" data-gbdraw-base-stroke="#2563eb"'),
    savedPath('f3', 'stroke="#000000" stroke-width="0.5"')
  ]);
  assert.deepEqual(strokesAfterPlan(content, ['f1', 'f2', 'f3']), {
    f1: { stroke: '#ff0000', 'stroke-width': '3', 'data-gbdraw-base-stroke': '#000000', 'data-gbdraw-base-stroke-width': '0.5' },
    f2: { stroke: '#000000', 'stroke-width': '3' },
    f3: { stroke: '#000000', 'stroke-width': '0.5' }
  });
  // Where every feature of the kind shows an edit, Python's stroke is not known: the record stays as saved.
  const unknown = savedResult([savedPath('f1', 'stroke="#ff0000" stroke-width="3" data-gbdraw-base-stroke="#2563eb"')]);
  assert.deepEqual(strokesAfterPlan(unknown, ['f1']), { f1: { stroke: '#ff0000', 'stroke-width': '3', 'data-gbdraw-base-stroke': '#2563eb' } });
});

// Python's own stroke may be the highlight's color or width. A stroke edit made before the highlight recorded it as
// Python's, and the highlight's record holds the edit; a stroke edit during the highlight (on that feature, or on
// another, which draws the earlier edit again) leaves the shown stroke apart from the highlight's. The record is
// Python's, as the feature of the same kind that no edit reached shows: Reset draws it.
// The stroke attributes of each feature after Load's plan for a current Session and then Reset of every edit.
const strokesAfterReset = (content, ids) => {
  const results = [{ name: 'diagram.svg', content }];
  const svg = parse(content);
  createSavedResultPlan(results, { renderedFeaturesByResult: [[]] }, null).operationsByResult[0].callerTransforms
    .forEach((transform) => transform(svg, { result: results[0], resultIndex: 0 }));
  reconcileMountedResult(svg, createEmptySvgMutationPlan(1).operationsByResult[0]);
  return strokesOf(svg, ids);
};

test('Reset after Load draws Python\'s stroke where it is the highlight\'s color and the feature was edited before and during it', () => {
  // Python's #2563eb / 0.5; f1 edited red / 3; highlight; f1 edited green / 4.
  const content = savedResult([
    savedPath('f1', 'stroke="#00ff00" stroke-width="4" data-gbdraw-base-stroke="#2563eb" data-gbdraw-base-stroke-width="0.5"'
      + ' data-og-original-stroke="#ff0000" data-og-original-stroke-width="3"'),
    savedPath('f2', 'stroke="#2563eb" stroke-width="0.5"')
  ]);
  assert.deepEqual(strokesAfterReset(content, ['f1', 'f2']), {
    f1: { stroke: '#2563eb', 'stroke-width': '0.5' },
    f2: { stroke: '#2563eb', 'stroke-width': '0.5' }
  });
});

test('Reset after Load draws Python\'s stroke where it is the highlight\'s width and another feature was edited during it', () => {
  // Python's #000000 / 2.4; f1 edited red / 3; highlight; f2 edited green / 4, which draws f1's edit again.
  const content = savedResult([
    savedPath('f1', 'stroke="#ff0000" stroke-width="3" data-gbdraw-base-stroke="#000000" data-gbdraw-base-stroke-width="2.4"'
      + ' data-og-original-stroke="#ff0000" data-og-original-stroke-width="3"'),
    savedPath('f2', 'stroke="#00ff00" stroke-width="4" data-gbdraw-base-stroke="#000000" data-gbdraw-base-stroke-width="2.4"'),
    savedPath('f3', 'stroke="#000000" stroke-width="2.4"')
  ]);
  assert.deepEqual(strokesAfterReset(content, ['f1', 'f2', 'f3']), {
    f1: { stroke: '#000000', 'stroke-width': '2.4' },
    f2: { stroke: '#000000', 'stroke-width': '2.4' },
    f3: { stroke: '#000000', 'stroke-width': '2.4' }
  });
});

// The admission without a catalog reads Python's strokes record by record: Circular records may differ. Here no
// highlight was ever on, and the first record's one feature was edited.
test('Load without a catalog keeps a record of Python\'s stroke that another record\'s features do not show', () => {
  const recordPath = (id, record, attributes) => savedPath(id, `data-gbdraw-record-index="${record}" ${attributes}`);
  const content = savedResult([
    recordPath('f1', 0, 'stroke="#000000" stroke-width="3" data-gbdraw-base-stroke-width="2.4"'),
    recordPath('f2', 1, 'stroke="#000000" stroke-width="0.5"')
  ]);
  const [admitted] = admitLegacyImportedResults(createLegacyImportResultSource([{ name: 'diagram.svg', content }]), { displayChecks: null });
  assert.deepEqual(strokesOf(parse(getCommittedSvgContent(admitted)), ['f1', 'f2']), {
    f1: { stroke: '#000000', 'stroke-width': '3', 'data-gbdraw-base-stroke-width': '2.4' },
    f2: { stroke: '#000000', 'stroke-width': '0.5' }
  });
});

// The identity of a feature element as the reader before featureElementSelector read it.
const identityBefore = (element) => normalizeFeatureIdentity(
  element?.getAttribute?.(RENDERED_FEATURE_ID_ATTRIBUTE) || element?.getAttribute?.(FEATURE_ID_ATTRIBUTE)
  || element?.getAttribute?.('id') || element?.id || ''
);

test('a feature element\'s selector names the attribute its identity is read from', () => {
  const element = (attributes) => parse(`<svg xmlns="http://www.w3.org/2000/svg"><path ${attributes}/></svg>`).children[0];
  const cases = [
    [`${RENDERED_FEATURE_ID_ATTRIBUTE}="r1__part2" ${FEATURE_ID_ATTRIBUTE}="f1" id="f1__part2"`, `path[${RENDERED_FEATURE_ID_ATTRIBUTE}="r1__part2"]`],
    [`${RENDERED_FEATURE_ID_ATTRIBUTE}="" ${FEATURE_ID_ATTRIBUTE}="f1"`,
      `path[${FEATURE_ID_ATTRIBUTE}="f1"]:not([${RENDERED_FEATURE_ID_ATTRIBUTE}]:not([${RENDERED_FEATURE_ID_ATTRIBUTE}=""]))`],
    ['id="f9__line1"', `path[id="f9__line1"]:not([${RENDERED_FEATURE_ID_ATTRIBUTE}]:not([${RENDERED_FEATURE_ID_ATTRIBUTE}=""]))`
      + `:not([${FEATURE_ID_ATTRIBUTE}]:not([${FEATURE_ID_ATTRIBUTE}=""]))`],
    ['fill="none"', null]
  ];
  for (const [attributes, selector] of cases) {
    const path = element(attributes);
    assert.equal(featureElementSelector(path), selector, attributes);
    assert.equal(getFeatureIdentity(path), identityBefore(path), attributes);
  }
  for (const missing of [null, undefined, { id: 'f7__part1' }]) assert.equal(getFeatureIdentity(missing), identityBefore(missing));
});
