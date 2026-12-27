import { catalogRulesOver, groupColorRulesOver, reviseColorRulesOver, synthesisOver, ownCommittedRequest } from './helpers/python-evaluator.mjs';
import { TYPE_COLOR_VALUE } from '../../gbdraw/web/js/contracts/schema.generated.js';
import assert from 'node:assert/strict';
import { cp, readFile, writeFile } from 'node:fs/promises';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { withDrawings } from './helpers/drawing-state.mjs';
import { makeTempDir } from './helpers/temp-dir.cjs';
import { ruleOwnerPorts } from './helpers/rule-preparation-ports.mjs';
import { installSvgDom } from '../../tools/svg-dom.mjs';

// No type colors and no drawn types: rules of literal colors only (`RuleFills`).
// A displayed Result that draws no feature: its color-rule groups are keyed in rule order (`colorRuleLegendGroups`).
const NO_DRAWN_ROWS = Object.freeze({ features: Object.freeze([]), palette: Object.freeze({}), pythonRows: new Map(), drawnRows: new Map() });

// The Legend owner's writer of a row's own color (app/feature-editor.js wires it); these tests record its calls.
const legendRowColorWrites = [];
/** @param {unknown[]} write */
const recordLegendRowColor = (...write) => { legendRowColorWrites.push(write); };
// The Legend owner's lookup of a row by a typed name, where a test names no row: none.
const noRowNamed = () => null;
// The same lookup for a table whose row keys are their names: it names the rows a case lists.
const rowsNamed = (...keys) => (/** @type {string} */ typed) => (keys.includes(typed) ? typed : null);

const repoRoot = process.cwd();
const sourceDir = join(repoRoot, 'gbdraw', 'web', 'js');
const tempDir = await makeTempDir('gbdraw-feature-color-actions-');
await writeFile(join(tempDir, 'package.json'), '{"type":"module"}\n', 'utf8');
await cp(sourceDir, tempDir, { recursive: true });
const colorActionsSource = await readFile(join(sourceDir, 'app', 'feature-editor', 'color-actions.js'), 'utf8');

const { LIVE_EDIT_DOMAINS } = await import(pathToFileURL(join(tempDir, 'app', 'candidate-render.js')));
const { createFeatureColorActions } = await import(
  pathToFileURL(join(tempDir, 'app', 'feature-editor', 'color-actions.js'))
);
const { getFeatureColorRuleHash } = await import(pathToFileURL(join(tempDir, 'services', 'feature-utils.js')));
const { colorRuleJoinableGroups, colorRuleLegendGroups, legendRowRules, ruleCommitLegendRows, ruleRowId } = await import(pathToFileURL(join(tempDir, 'services', 'specific-color-rules.js')));
const { diagnosticError } = await import(pathToFileURL(join(tempDir, 'utils', 'error-normalization.js')));
const { LEGEND_MERGED_ROW } = await import(pathToFileURL(join(tempDir, 'services', 'result-records.generated.js')));

assert.doesNotMatch(colorActionsSource, /serializeCleanSvg|results\.value\[[^\]]+\]\s*=/);

const ref = (value) => ({ value });
// The mounted SVG as `getAllFeatureLegendGroups` (services/legend-svg.js) reads it:
// `#legend` holding one `#feature_legend` group, or no legend.
const legendSvg = (featureLegend = null) => ({
  getElementById: (id) => (id === 'legend' && featureLegend
    ? { querySelector: (selector) => (selector === '#feature_legend' ? featureLegend : null) }
    : null)
});

// Each catalog feature carries its catalog identity (`record_key`,
// `biological_feature_id`), from which Python composes its feature instance.
const featureA = {
  id: 'feature-a',
  svg_id: 'hash-a',
  record_key: 'record-1',
  biological_feature_id: 'hash-a',
  type: 'CDS',
  qualifiers: { gene_kind: 'core biosynthetic genes' },
  start: 1,
  end: 10
};
const featureB = {
  id: 'feature-b',
  svg_id: 'hash-b',
  record_key: 'record-1',
  biological_feature_id: 'hash-b',
  type: 'CDS',
  qualifiers: { gene_kind: 'core biosynthetic genes' },
  start: 11,
  end: 20
};
const hashOnlyFeature = {
  id: 'feature-c',
  svg_id: 'hash-c',
  record_key: 'record-1',
  biological_feature_id: 'hash-c',
  type: 'CDS',
  qualifiers: { gene_kind: 'transport' },
  start: 21,
  end: 30
};

const specificRule = {
  feat: 'CDS',
  qual: 'gene_kind',
  val: '^core biosynthetic genes$',
  color: '#111111',
  cap: 'Core'
};
const manualSpecificRules = [
  specificRule,
  { feat: 'CDS', qual: 'hash', val: 'hash-a', color: '#222222', cap: 'Core' },
  { feat: 'CDS', qual: 'hash', val: 'hash-b', color: '#222222', cap: 'Core' },
  { feat: 'CDS', qual: 'hash', val: 'hash-c', color: '#333333', cap: 'Core' },
  { feat: 'CDS', qual: 'hash', val: 'hash-z', color: '#444444', cap: 'Other' }
];
const featureColorOverrides = {};
const legendColorOverrides = {};
const committedLegendIntents = [];
const extractedFeatures = ref([featureA, featureB, hashOnlyFeature]);
const biologicalFeatures = ref([featureA, featureB, hashOnlyFeature]);
const legendEntries = ref([{ caption: 'Core', color: '#111111', featureIds: ['hash-a', 'hash-b', 'hash-c'] }]);
const featureStyleScopeDialog = {
  show: true,
  kind: 'fill',
  feat: featureA,
  color: '#abcdef',
  strokeColor: null,
  strokeWidth: null,
  matchingRule: specificRule,
  ruleMatchCount: 2,
  legendName: 'Core',
  siblingCount: 2,
  displayLabel: null,
  displayLabelSiblingCount: 0,
  annotationLabel: null,
  annotationLabelSiblingCount: 0,
  existingCaptionColor: null,
  defaultColorChanges: []
};

let applySpecificRulesCount = 0;
/** @type {Array<{ domains: readonly string[] }>} */
const shownIntents = [];
const previewFillColors = new Map();
const featureElementsById = new Map();
let previewFillApplyCount = 0;
const svgContainer = ref(null);
const clickedFeature = ref(null);
const featureStrokeOverrides = {};
const legendStrokeOverrides = {};
// The rule commit shows its fills itself (svg-styles); the color action
// commits only its own DOM edits.
const applyRulePreviewFill = (featureId, color) => {
  if (previewFillColors.get(featureId) === color) return;
  previewFillColors.set(featureId, color);
  previewFillApplyCount += 1;
};

const { featureOverrideKey } = await import(pathToFileURL(join(tempDir, 'services', 'feature-override-identity.js')));
const { normalizeStrokeOverrideMap } = await import(pathToFileURL(join(tempDir, 'services', 'style-overrides.js')));
const { createRulePreparation, runWhenPrepared } = await import(pathToFileURL(join(tempDir, 'app', 'rule-matching.js')));
const { createFeatureRuleActions } = await import(pathToFileURL(join(tempDir, 'app', 'feature-editor', 'rule-actions.js')));
const { ruleMatcher } = await import(pathToFileURL(join(tempDir, 'services', 'rule-matchers.js')));
const firstMatchingRule = (feature, rules) => ruleMatcher(rules).first(feature);
// The rule owner's `runWithRuleMatches` for these fakes: the color matches of the rules, prepared once.
const runWithRuleMatchesOf = (preparation, state) => (rules, commit) => runWhenPrepared(state, () => [preparation.prepare(rules)], commit);
// The state.js members a rule preparation reads besides the features and rules, as state.js creates them, and the
// members of the drawing (the fixture itself) whose Legend rows and overrides it reads, as a new drawing has them.
const preparationMembers = () => ({ svgResultIdentity: ref(null), mode: ref('circular'), results: ref([]), selectedResultIndex: ref(0),
  legendEntries: ref([]), legendColorOverrides: {}, legendStrokeOverrides: {}, featureColorOverrides: {}, featureOverrides: {} });
const preparationState = { ...preparationMembers(), extractedFeatures, biologicalFeatures, manualSpecificRules };
let matchingRegexRule = specificRule;
const preparedRuleSets = [];
// The rows a preparation matches: the catalog and biological features of its state.
const catalogOf = (state) => catalogRulesOver(() => [...state.extractedFeatures.value, ...state.biologicalFeatures.value]);
const synthesisOf = (state) => synthesisOver(() => [...state.extractedFeatures.value, ...state.biologicalFeatures.value]);
const actionsPreparation = createRulePreparation({ committedRequest: ownCommittedRequest(), state: withDrawings(preparationState), evaluate: catalogOf(preparationState), synthesize: synthesisOf(preparationState) });
const runWithRuleMatchesForActions = runWithRuleMatchesOf(actionsPreparation, preparationState);
// The key of the row `single feature` holds in `#123456`, as the case sets that Legend table.
let singleFeatureRowKey = 'single feature';
const actions = createFeatureColorActions({ readDrawnTracks: () => [], writeLegendRowColor: recordLegendRowColor, findLegendRowNamed: (typed, color) => (typed === 'single feature' && color === '#123456' ? singleFeatureRowKey : ({ Core: 'Core' })[typed] ?? null),
  state: withDrawings({
    errorLog: ref(null),
    results: ref([]),
    svgContent: ref(null),
    selectedResultIndex: ref(0),
    appliedPaletteColors: ref({ CDS: '#cccccc' }),
    manualSpecificRules,
    extractedFeatures,
    biologicalFeatures,
    featureColorOverrides,
    svgContainer,
    displayedResultMetadata: () => null,
    clickedFeature,
    featureStyleScopeDialog,
    resetColorDialog: {},
    legendRenameDialog: {},
    legendEntries,
    deletedLegendEntries: ref([]),
    dormantLegendEntries: ref([]),
    legendStrokeOverrides,
    legendColorOverrides,
    originalLegendOrder: ref([]),
    originalLegendColors: ref({}),
    featureStrokeOverrides,
    skipCaptureBaseConfig: ref(false),
    skipExtractOnSvgChange: ref(false),
    addedLegendCaptions: ref(new Set())
  }),
  nextTick: async () => {},
  showEditorIntent: (options) => { shownIntents.push(options); },
  runWithRuleMatches: (rules, commit) => {
    preparedRuleSets.push(rules.map((rule) => `${rule.feat}|${rule.qual}|${rule.val}`));
    return runWithRuleMatchesForActions(rules, commit);
  },
  commitSpecificRules: async (build, _label, {afterCommit = () => {}, previousLegendIntents = []} = {}) => {
    const rules = await build(manualSpecificRules, (row, patch) => ({ ...row, ...patch }));
    if (!rules) return false;
    committedLegendIntents.push(previousLegendIntents);
    const preparationOwn = {...preparationMembers(),extractedFeatures,biologicalFeatures,manualSpecificRules};
    const preparation = createRulePreparation({committedRequest:ownCommittedRequest(),state:withDrawings(preparationOwn),evaluate:catalogOf(preparationOwn)});
    const candidate = await preparation.prepareCandidate(rules);
    if (!candidate) return false;
    // The rule rows the commit draws on these features, from the owner (no Python rows, no type colors).
    const { intents } = ruleCommitLegendRows({ pythonRows: new Map(), originalLegendOrder: [], rules: [...manualSpecificRules, ...candidate.rules],
      features: extractedFeatures.value, palette: {} }, [...manualSpecificRules], candidate.rules);
    manualSpecificRules.splice(0,manualSpecificRules.length,...candidate.rules);
    legendEntries.value = intents.map(entry=>({...entry}));
    for (const feature of extractedFeatures.value) {
      const rule=firstMatchingRule(feature,manualSpecificRules);
      if(rule) featureColorOverrides[featureOverrideKey(feature)]={color:rule.color,caption:rule.cap};
      else delete featureColorOverrides[featureOverrideKey(feature)];
    }
    afterCommit(intents);
    // As `commitOnce`: the fills show after `afterCommit`, at the end of the step.
    for (const feature of extractedFeatures.value) {
      const rule=firstMatchingRule(feature,manualSpecificRules);
      if(rule) applyRulePreviewFill(feature.svg_id, rule.color);
    }
    applySpecificRulesCount++;
    return true;
  },
  countFeaturesMatchingRule: () => 0,
  findExistingColorForCaption: () => null,
  findFeaturesWithSameDisplayedLabel: (currentFeature, label) => extractedFeatures.value.filter(
    (feature) =>
      feature.svg_id !== currentFeature.svg_id &&
      (feature.displayLabel || feature.product) === label
  ),
  findFeaturesWithSameIndividualLabel: () => [],
  findMatchingRegexRule: () => matchingRegexRule,
  getDisplayedFeatureLabel: (feature) => feature.displayLabel || feature.product || '',
  effectiveLegendCaptions: () => () => 'Core',
  // The port's answer for this table, whose row `Core` holds every rule captioned `Core` (the key
  // allocation, which gives one caption in several colors a row per color, has its own fixture).
  getLegendRowRules: (_drawing, caption) => manualSpecificRules.filter((rule) => rule.cap === caption),
  otherLegendRowType: () => null,
  getIndividualFeatureLabel: (feature) => feature.product || '',
  // FE-09 (rule-actions.js): a feature's single-feature condition is its stable hash.
  getFeatureQualifier: (feature) => ({ qual: 'hash', val: getFeatureColorRuleHash(feature) }),
  groupColorRules: groupColorRulesOver(actionsPreparation, (feature) => [feature.displayLabel || feature.product || '', feature.product || '']),
  reviseColorRules: reviseColorRulesOver(actionsPreparation, (caption) => manualSpecificRules.filter((rule) => rule.cap === caption)),
  getFeatureElements: (_svg, featureId) => featureElementsById.get(featureId) || [],
  getFeatureFillElements: (_svg, featureId) => featureElementsById.get(featureId) || []
});

await actions.handleColorScopeChoice('caption');

assert.equal(applySpecificRulesCount, 1);
assert.equal(manualSpecificRules.find(rule => rule.qual === 'gene_kind').color, '#abcdef');
assert.equal(legendEntries.value[0].color, '#abcdef');
assert.equal(manualSpecificRules.some((rule) => rule.qual === 'hash' && rule.val === 'hash-a'), false);
assert.equal(manualSpecificRules.some((rule) => rule.qual === 'hash' && rule.val === 'hash-b'), false);
assert.equal(manualSpecificRules.find((rule) => rule.qual === 'hash' && rule.val === 'hash-c')?.color, '#abcdef');
assert.equal(manualSpecificRules.find((rule) => rule.qual === 'hash' && rule.val === 'hash-z')?.color, '#444444');
assert.deepEqual(featureColorOverrides[featureOverrideKey(featureA)], { color: '#abcdef', caption: 'Core' });
assert.deepEqual(featureColorOverrides[featureOverrideKey(featureB)], { color: '#abcdef', caption: 'Core' });
assert.deepEqual(featureColorOverrides[featureOverrideKey(hashOnlyFeature)], { color: '#abcdef', caption: 'Core' });

// Replacing an inherited caption requires every existing contributor.
manualSpecificRules.splice(0);
legendEntries.value = [{ caption: 'Core', color: '#111111' }];
Object.assign(featureStyleScopeDialog, { show: true, feat: featureA, color: '#abcdef', legendName: 'Core' });
await actions.handleColorScopeChoice('caption');
assert.deepEqual(committedLegendIntents.at(-1), [{ caption: 'Core' }], 'the listed row, by its key alone (its color is read from the Legend)');
// The replaced row's color goes to the first row the new rules draw: its selector's id, never the name `Core`.
assert.equal(legendColorOverrides[ruleRowId(manualSpecificRules[0])], '#abcdef');
assert.equal(legendColorOverrides.Core, undefined);

// A partial group or a new caption cannot adopt an unrelated existing row.
manualSpecificRules.splice(0);
legendEntries.value = [{ caption: 'Core', color: '#111111' }];
delete legendColorOverrides.Core;
await actions.setFeatureColor(featureA, '#abcdef', 'Core');
assert.deepEqual(committedLegendIntents.at(-1), []);
assert.equal(legendColorOverrides.Core, undefined);
manualSpecificRules.splice(0);
legendEntries.value = [{ caption: 'Manual row', color: '#111111' }];
await actions.setFeatureColor(featureA, '#abcdef', 'Manual row');
assert.deepEqual(committedLegendIntents.at(-1), []);
assert.equal(legendColorOverrides['Manual row'], undefined);

// A popup color change prepares only the clicked feature's rules: the sibling
// features of its legend item add no rules, so the request stays constant
// (it was siblings x features on a large Session).
{
  manualSpecificRules.splice(0);
  extractedFeatures.value = [featureA, ...Array.from({ length: 50 }, (_, index) => ({
    id: `sibling-${index}`,
    svg_id: `hash-sibling-${index}`,
    type: 'CDS',
    product: `product ${index}`,
    qualifiers: { product: [`product ${index}`] },
    start: 100 + index,
    end: 110 + index
  }))];
  preparedRuleSets.length = 0;
  clickedFeature.value = { feat: featureA, legendName: 'Core' };
  await actions.updateClickedFeatureColor('#123456');
  const distinctRuleKeys = new Set(preparedRuleSets.flat());
  assert.ok(distinctRuleKeys.size <= 3, `prepared ${distinctRuleKeys.size} distinct rules for 50 siblings`);
  extractedFeatures.value = [featureA, featureB, hashOnlyFeature];
  clickedFeature.value = null;
  Object.assign(featureStyleScopeDialog, { show: false });
  manualSpecificRules.splice(0);
}

// Each popup action prepares an allowlisted set of rules (OV-198): a stroke
// edit reads only the saved rules, a color edit also the clicked feature's hash
// rule, once it commits; the scope dialog reads only the saved rules (OV-225).
// A group edit's other rules are Python's (OV-244) and prepared at its commit.
{
  const popupFeature = {
    id: 'popup-feature', svg_id: 'hash-popup', type: 'CDS', product: 'popup product',
    qualifiers: { product: ['popup product'] }, start: 40, end: 50
  };
  const ruleKey = (rule) => `${rule.feat}|${rule.qual}|${rule.val}`;
  const savedRules = [specificRule, { feat: 'CDS', qual: 'hash', val: 'hash-z', color: '#444444', cap: 'Other' }];
  const savedKeys = savedRules.map(ruleKey);
  const clickedKeys = [...savedKeys, `CDS|hash|${getFeatureColorRuleHash(popupFeature)}`];
  const strokeScope = (kind) => () => {
    Object.assign(featureStyleScopeDialog, { show: true, kind, feat: popupFeature, color: '#123456', strokeColor: '#123456' });
    return actions.handleFeatureStyleScopeChoice('cancel');
  };
  const allowlist = [
    ['applyStrokeToSelectedFeatures', () => actions.applyStrokeToSelectedFeatures([popupFeature], '#112233', 2), savedKeys],
    ['resetClickedFeatureStroke', () => actions.resetClickedFeatureStroke(), savedKeys],
    ['setClickedFeatureStrokeColorValue', () => actions.setClickedFeatureStrokeColorValue('#112233'), savedKeys],
    ['setClickedFeatureStrokeWidthValue', () => actions.setClickedFeatureStrokeWidthValue(3), savedKeys],
    ['updateClickedFeatureStroke', () => actions.updateClickedFeatureStroke('#112233', 2), savedKeys],
    ['handleFeatureStyleScopeChoice (stroke)', strokeScope('stroke'), savedKeys],
    ['handleFeatureStyleScopeChoice (fill)', strokeScope('fill'), clickedKeys],
    ['updateClickedFeatureColor (scope dialog)', () => actions.updateClickedFeatureColor('#123456'), savedKeys],
    ['updateClickedFeatureColor (no dialog)', async () => {
      matchingRegexRule = null;
      // The clicked feature is alone in its Legend row.
      extractedFeatures.value = [popupFeature];
      try { await actions.updateClickedFeatureColor('#123456'); } finally {
        matchingRegexRule = specificRule;
        extractedFeatures.value = [featureA, featureB, hashOnlyFeature];
      }
    }, clickedKeys],
    // Review r1: Selected features writes Python's table, which Python verified,
    // so it prepares only the saved rules before the synthesis, not a hash
    // rule per selected feature that it no longer writes.
    ['applyColorToSelectedFeatures', async () => {
      await actions.applyColorToSelectedFeatures([featureA, featureB], '#13579b', 'Picked');
      assert.deepEqual([featureA, featureB, hashOnlyFeature].map((feature) => firstMatchingRule(feature, manualSpecificRules)?.color),
        ['#13579b', '#13579b', undefined], 'the selected features take the color, and no other feature does');
    }, savedKeys]
  ];
  for (const [name, run, expected] of allowlist) {
    manualSpecificRules.splice(0, manualSpecificRules.length, ...savedRules);
    clickedFeature.value = { feat: popupFeature, svg_id: popupFeature.svg_id, legendName: 'Core', strokeColor: '#000000', strokeWidth: 1 };
    Object.assign(featureStyleScopeDialog, { show: false, kind: 'fill', feat: null });
    preparedRuleSets.length = 0;
    await run();
    assert.deepEqual([...new Set(preparedRuleSets.flat())].sort(), [...expected].sort(), `${name} prepares exactly its allowlisted rules`);
  }
  clickedFeature.value = null;
  Object.assign(featureStyleScopeDialog, { show: false, kind: 'fill', feat: null });
  manualSpecificRules.splice(0);
}

const labelFeatureA = {
  id: 'label-feature-a',
  svg_id: 'f11111111_record_1',
  record_key: 'record-1',
  biological_feature_id: 'f11111111',
  rendered_feature_svg_id: 'f11111111_record_1',
  stable_svg_id: 'faaaaaaaa',
  type: 'CDS',
  product: 'wsv360-like protein',
  qualifiers: { product: ['wsv360-like protein'] },
  selector: { hash: 'f11111111', qualifiers: { product: ['wsv360-like protein'] } }
};
const labelFeatureB = {
  id: 'label-feature-b',
  svg_id: 'f22222222_record_2',
  record_key: 'record-2',
  biological_feature_id: 'f22222222',
  rendered_feature_svg_id: 'f22222222_record_2',
  stable_svg_id: 'fbbbbbbbb',
  type: 'CDS',
  product: 'wsv360-like protein',
  qualifiers: { product: ['wsv360-like protein'] },
  selector: { hash: 'f22222222', qualifiers: { product: ['wsv360-like protein'] } }
};

manualSpecificRules.splice(
  0,
  manualSpecificRules.length,
  {
    feat: 'CDS',
    qual: 'product',
    val: '^wsv.*$',
    color: '#999999',
    cap: 'broad product rule'
  },
  {
    feat: 'CDS',
    qual: 'product',
    val: '^wsv360-like protein$',
    color: '#000000',
    cap: 'old caption',
    fromFile: true
  }
);
legendEntries.value = [];
Object.keys(featureColorOverrides).forEach((key) => delete featureColorOverrides[key]);
extractedFeatures.value = [labelFeatureA, labelFeatureB];
biologicalFeatures.value = [labelFeatureA, labelFeatureB];
Object.assign(featureStyleScopeDialog, {
  show: true,
  feat: labelFeatureA,
  color: '#8cf04f',
  matchingRule: null,
  ruleMatchCount: 0,
  legendName: 'CDS',
  siblingCount: 0,
  displayLabel: 'wsv360-like protein',
  displayLabelSiblingCount: 1,
  annotationLabel: 'wsv360-like protein',
  annotationLabelSiblingCount: 1,
  existingCaptionColor: null
});

await actions.handleColorScopeChoice('displayLabel');

assert.deepEqual(manualSpecificRules, [
  {
    feat: 'CDS',
    qual: 'product',
    val: '^wsv360-like protein$',
    color: '#8cf04f',
    cap: 'wsv360-like protein'
  },
  {
    feat: 'CDS',
    qual: 'product',
    val: '^wsv.*$',
    color: '#999999',
    cap: 'broad product rule'
  }
]);
assert.equal(manualSpecificRules.some((rule) => rule.qual === 'hash'), false);
assert.equal(Object.hasOwn(manualSpecificRules[0], 'fromFile'), false);
assert.deepEqual(featureColorOverrides[featureOverrideKey(labelFeatureA)], {
  color: '#8cf04f',
  caption: 'wsv360-like protein'
});
assert.deepEqual(featureColorOverrides[featureOverrideKey(labelFeatureB)], {
  color: '#8cf04f',
  caption: 'wsv360-like protein'
});

manualSpecificRules.splice(0);
Object.keys(featureColorOverrides).forEach((key) => delete featureColorOverrides[key]);
extractedFeatures.value = [labelFeatureA];
biologicalFeatures.value = [labelFeatureA];
await actions.setFeatureColor(labelFeatureA, '#123456', 'single feature');
assert.deepEqual(manualSpecificRules, [{
  feat: 'CDS',
  qual: 'hash',
  // "This feature only" names the feature instance (PD-OI-069 revision 2).
  val: '^f11111111@record-1$',
  color: '#123456',
  cap: 'single feature'
}]);
assert.equal(getFeatureColorRuleHash(labelFeatureA), 'f11111111');

// The rule's Legend row is keyed by its selector (`ruleRowId`); its name is the caption.
const singleFeatureRuleRow = ruleRowId(manualSpecificRules[0]);
singleFeatureRowKey = singleFeatureRuleRow;
legendEntries.value = [{ caption: 'single feature', originalCaption: singleFeatureRuleRow, color: '#123456', featureIds: ['f11111111_record_1'] }];
const noOpFillCount = previewFillApplyCount;
assert.equal(await actions.setFeatureColor(labelFeatureA, '#123456', 'single feature'), false);
assert.equal(previewFillApplyCount, noOpFillCount);
// Review L-3 (D-37): the row a name names is found through the Legend owner's
// key port (the row of that name in the color first), never by reading the
// name as a key: a row whose key is the name in another color is not it.
legendEntries.value = [
  { caption: 'single feature', originalCaption: 'single feature', color: '#ff0000', featureIds: [] },
  { caption: 'single feature', originalCaption: singleFeatureRuleRow, color: '#123456', featureIds: ['f11111111_record_1'] }
];
assert.equal(await actions.setFeatureColor(labelFeatureA, '#123456', 'single feature'), false, 'the same color again is no edit');
assert.equal(previewFillApplyCount, noOpFillCount);
legendEntries.value = [{ caption: 'single feature', originalCaption: singleFeatureRuleRow, color: '#123456', featureIds: ['f11111111_record_1'] }];

const compoundFillCount = previewFillApplyCount;
assert.equal(await actions.setFeatureColor(labelFeatureA, '#654321', 'renamed feature'), true);
assert.ok(previewFillApplyCount > compoundFillCount);
assert.equal(manualSpecificRules[0].cap, 'renamed feature');
// A new caption keeps the rule's row key (the selector is unchanged) and names the row.
assert.equal(legendEntries.value[0].caption, singleFeatureRuleRow);
assert.equal(legendEntries.value[0].name, 'renamed feature');
singleFeatureRowKey = 'single feature';
legendEntries.value = [];

const outsideLabelGroup = {
  ...labelFeatureB,
  id: 'label-feature-outside',
  svg_id: 'f33333333_record_2',
  rendered_feature_svg_id: 'f33333333_record_2',
  biological_feature_id: 'f33333333',
  // Its own feature: a feature that shares a hash is one target for Python (OV-244).
  selector: { ...labelFeatureB.selector, hash: 'f33333333' },
  displayLabel: 'a different edited label'
};
manualSpecificRules.splice(0);
Object.keys(featureColorOverrides).forEach((key) => delete featureColorOverrides[key]);
extractedFeatures.value = [labelFeatureA, labelFeatureB];
biologicalFeatures.value = [labelFeatureA, labelFeatureB, outsideLabelGroup];
Object.assign(featureStyleScopeDialog, {
  show: true,
  feat: labelFeatureA,
  color: '#654321',
  displayLabel: 'wsv360-like protein',
  displayLabelSiblingCount: 1
});

await actions.handleColorScopeChoice('displayLabel');

assert.deepEqual(
  manualSpecificRules.map(({ feat, qual, val, color }) => ({ feat, qual, val, color })),
  [
    { feat: 'CDS', qual: 'hash', val: '^f11111111@record-1$', color: '#654321' },
    { feat: 'CDS', qual: 'hash', val: '^f22222222@record-2$', color: '#654321' }
  ]
);
assert.equal(featureColorOverrides[featureOverrideKey(outsideLabelGroup)], undefined);

const conflictingFeatureA = {
  ...labelFeatureA,
  qualifiers: { product: ['wsv360-like protein'], gene: ['wsv360'] },
  selector: {
    hash: 'f11111111',
    record_location: 'RecA:0..90:+',
    qualifiers: { product: ['wsv360-like protein'], gene: ['wsv360'] }
  }
};
const conflictingFeatureB = {
  ...labelFeatureB,
  qualifiers: { product: ['wsv360-like protein'], gene: ['wsv360'] },
  selector: {
    hash: 'f22222222',
    record_location: 'RecB:0..90:+',
    qualifiers: { product: ['wsv360-like protein'], gene: ['wsv360'] }
  }
};
manualSpecificRules.splice(0, manualSpecificRules.length, {
  feat: 'CDS',
  qual: 'gene',
  val: '^wsv360$',
  color: '#101010',
  cap: 'existing gene rule'
});
extractedFeatures.value = [conflictingFeatureA, conflictingFeatureB];
biologicalFeatures.value = [conflictingFeatureA, conflictingFeatureB];
Object.assign(featureStyleScopeDialog, {
  show: true,
  feat: conflictingFeatureA,
  color: '#abcdef',
  displayLabel: 'wsv360-like protein',
  displayLabelSiblingCount: 1
});
await actions.handleColorScopeChoice('displayLabel');
// Python's matcher reads the product before the gene of these features, so the
// product rule colors both and no other feature changes (OV-244, Owner R-07).
assert.deepEqual(manualSpecificRules.map(({ qual, color }) => [qual, color]), [['gene', '#101010'], ['product', '#abcdef']]);

manualSpecificRules.splice(0, manualSpecificRules.length, {
  feat: 'CDS',
  qual: 'record_location',
  val: '^RecA:0\\.\\.90:\\+$',
  color: '#202020',
  cap: 'existing record rule'
});
Object.assign(featureStyleScopeDialog, { show: true, feat: conflictingFeatureA, color: '#aabbcc' });
await actions.handleColorScopeChoice('displayLabel');
// The record rule wins over a product rule for feature A, which takes a hash rule.
assert.deepEqual(manualSpecificRules.map(({ qual, val, color }) => [qual, qual === 'hash' ? val : '', color]), [
  ['record_location', '', '#202020'], ['product', '', '#aabbcc'], ['hash', '^f11111111@record-1$', '#aabbcc']
]);

const geneLabelFeature = {
  ...labelFeatureB,
  product: '',
  gene: 'wsv360-like protein',
  displayLabel: 'wsv360-like protein',
  qualifiers: { gene: ['wsv360-like protein'] },
  selector: { hash: 'f22222222', qualifiers: { gene: ['wsv360-like protein'] } }
};
manualSpecificRules.splice(0);
extractedFeatures.value = [labelFeatureA, geneLabelFeature];
biologicalFeatures.value = [labelFeatureA, geneLabelFeature];
Object.assign(featureStyleScopeDialog, {
  show: true,
  feat: labelFeatureA,
  color: '#fedcba',
  displayLabel: 'wsv360-like protein',
  displayLabelSiblingCount: 1
});
await actions.handleColorScopeChoice('displayLabel');
// The label comes from another qualifier on each: one exact rule each (OV-244).
assert.deepEqual(manualSpecificRules.map(({ qual, val }) => [qual, val]).sort(),
  [['gene', '^wsv360-like protein$'], ['product', '^wsv360-like protein$']]);

const duplicateFeatureA = {
  ...labelFeatureA,
  id: 'duplicate-a',
  svg_id: 'f44444444_record_1',
  rendered_feature_svg_id: 'f44444444_record_1',
  product: '',
  qualifiers: {},
  // The catalog identity of the copy in the first Linear card.
  record_key: 'linear-seq-a',
  biological_feature_id: 'f44444444',
  selector: { hash: 'f44444444', qualifiers: {} }
};
const duplicateFeatureB = {
  ...duplicateFeatureA,
  id: 'duplicate-b',
  svg_id: 'f44444444_record_2',
  rendered_feature_svg_id: 'f44444444_record_2',
  record_key: 'linear-seq-b'
};
const sharedDuplicateRule = { feat: 'CDS', qual: 'hash', val: 'f44444444', color: '#999999', cap: 'shared duplicate rule' };
const duplicateRules = () => manualSpecificRules.map(({ feat, qual, val, color, cap }) => ({ feat, qual, val, color, cap }));
// The rule Python gives each copy (its index, -1 for none), over the committed request's rows by identity.
const duplicateWinners = async () => {
  const copies = [duplicateFeatureA, duplicateFeatureB];
  const { records } = await catalogRulesOver(() => copies)({ kind: 'color', rules: manualSpecificRules });
  return copies.map(({ record_key: recordKey, biological_feature_id: id }) => (
    records.find((record) => record.recordKey === recordKey)?.winners.findIndex((ids) => ids.includes(id)) ?? -1));
};
extractedFeatures.value = [duplicateFeatureA, duplicateFeatureB];
biologicalFeatures.value = [duplicateFeatureA, duplicateFeatureB];
// The same file drawn twice, with a rule an older "This feature only" wrote: it
// names the stable hash both copies share. Resetting one copy keeps the other
// copy's color and Legend row: the rule names that copy's instance instead
// (PD-OI-069 revision 2).
manualSpecificRules.splice(0, manualSpecificRules.length, { ...sharedDuplicateRule });
await actions.setFeatureColorValue(duplicateFeatureA, null);
assert.deepEqual(duplicateRules(), [{ ...sharedDuplicateRule, val: '^f44444444@linear-seq-b$' }]);
assert.deepEqual(await duplicateWinners(), [-1, 0]);
// "This feature only" names the clicked copy's instance, before the
// stable-hash rule both copies share, so the other copy keeps that rule's color.
manualSpecificRules.splice(0, manualSpecificRules.length, { ...sharedDuplicateRule });
await actions.setFeatureColor(duplicateFeatureA, '#112233', 'one duplicate');
const ownDuplicateRule = { feat: 'CDS', qual: 'hash', val: '^f44444444@linear-seq-a$', color: '#112233', cap: 'one duplicate' };
assert.deepEqual(duplicateRules(), [ownDuplicateRule, sharedDuplicateRule]);
assert.deepEqual(await duplicateWinners(), [0, 1]);
// The other copy's reset takes back what names it. The shared rule colors no
// other copy (the clicked copy's own rule wins), so it leaves no row behind.
await actions.setFeatureColorValue(duplicateFeatureB, null);
assert.deepEqual(duplicateRules(), [ownDuplicateRule]);
assert.deepEqual(await duplicateWinners(), [0, -1]);

const sharedHashCds = {
  ...labelFeatureA,
  id: 'shared-hash-cds',
  svg_id: 'f55555555',
  rendered_feature_svg_id: 'f55555555',
  product: ''
};
manualSpecificRules.splice(0, manualSpecificRules.length, {
  feat: 'tRNA',
  qual: 'hash',
  val: 'f55555555',
  color: '#aaaaaa',
  cap: 'tRNA rule'
});
extractedFeatures.value = [sharedHashCds];
biologicalFeatures.value = [sharedHashCds];
await actions.setFeatureColor(sharedHashCds, '#445566', 'CDS rule');
assert.equal(manualSpecificRules.find((rule) => rule.feat === 'tRNA')?.color, '#aaaaaa');
assert.equal(manualSpecificRules.find((rule) => rule.feat === 'CDS')?.color, '#445566');

manualSpecificRules.splice(0, manualSpecificRules.length, {
  feat: 'CDS',
  qual: 'hash',
  val: '^f.*$',
  color: '#999999',
  cap: 'broad hash rule'
});
extractedFeatures.value = [labelFeatureA];
biologicalFeatures.value = [labelFeatureA];
await actions.setFeatureColor(labelFeatureA, '#778899', 'exact hash rule');
assert.equal(manualSpecificRules[0].val, '^f11111111@record-1$');
assert.equal(manualSpecificRules[1].val, '^f.*$');

const stableColorFeature = {
  ...labelFeatureA,
  id: 'legacy-color-id',
  record_key: 'record-key-a',
  biological_feature_id: 'biological-a',
  recordKey: 'record-key-a',
  biologicalFeatureId: 'biological-a'
};
const stableColorKey = 'record-key-a\u0000biological-a';
extractedFeatures.value = [stableColorFeature];
biologicalFeatures.value = [stableColorFeature];
manualSpecificRules.splice(0);
featureColorOverrides[stableColorKey] = {
  color: '#123456',
  caption: 'Stable feature'
};
await actions.setFeatureColorValue(stableColorFeature, null);
assert.equal(featureColorOverrides[stableColorKey], undefined);

await actions.setFeatureColorValue(stableColorFeature, 'none', 'No fill');
assert.deepEqual(featureColorOverrides[stableColorKey], {
  color: 'none',
  caption: 'No fill'
});
assert.equal(manualSpecificRules[0].color, 'none');

const strokeAttributes = new Map([
  ['stroke', '#111111'],
  ['stroke-width', '1']
]);
let strokeMutationCount = 0;
const strokeElement = {
  getAttribute: (name) => strokeAttributes.has(name) ? strokeAttributes.get(name) : null,
  setAttribute: (name, value) => {
    strokeAttributes.set(name, String(value));
    strokeMutationCount += 1;
  },
  removeAttribute: (name) => {
    strokeAttributes.delete(name);
    strokeMutationCount += 1;
  }
};
const strokeFeature = {
  id: 'stroke-feature',
  svg_id: 'stroke-feature-svg',
  type: 'CDS',
  product: 'Stroke feature'
};
const strokeSvg = legendSvg();
svgContainer.value = { querySelector: (selector) => selector === 'svg' ? strokeSvg : null };
featureElementsById.set(strokeFeature.svg_id, [strokeElement]);
clickedFeature.value = {
  svg_id: strokeFeature.svg_id,
  feat: strokeFeature,
  color: '#cccccc',
  strokeColor: '#111111',
  strokeWidth: 1
};
// A stroke edit writes the intent only, with the stroke Python drew; the
// composition root shows it through the executor (EU U2a).
const strokeKey = featureOverrideKey(strokeFeature) || strokeFeature.svg_id;
assert.equal(await actions.updateClickedFeatureStroke('#111111', 1), false);
assert.equal(await actions.updateClickedFeatureStroke('#222222', 2), true);
assert.deepEqual(featureStrokeOverrides[strokeKey], {
  originalStrokeColor: '#111111', originalStrokeWidth: 1, strokeColor: '#222222', strokeWidth: 2
});
assert.equal(strokeMutationCount, 0);
assert.equal(await actions.resetClickedFeatureStroke(), true);
assert.equal(featureStrokeOverrides[strokeKey], undefined);
assert.deepEqual([clickedFeature.value.strokeColor, clickedFeature.value.strokeWidth], ['#111111', 1],
  'the popup shows the stroke Python drew');
assert.equal(await actions.resetClickedFeatureStroke(), false);
// OV-4370: the popup writes only the stroke field the user changed, so the
// other field stays Python's (or its Legend row's); the Change Scope dialog
// carries null for the field the user did not touch.
assert.equal(await actions.setClickedFeatureStrokeColorValue('#222222'), false);
assert.deepEqual([featureStyleScopeDialog.strokeColor, featureStyleScopeDialog.strokeWidth], ['#222222', null],
  'OV-4370: the dialog of a color edit carries no width');
assert.equal(await actions.handleFeatureStyleScopeChoice('single'), true);
assert.deepEqual(featureStrokeOverrides[strokeKey], {
  originalStrokeColor: '#111111', originalStrokeWidth: 1, strokeColor: '#222222'
}, 'OV-4370: a stroke color edit writes no width');
assert.equal(await actions.resetClickedFeatureStroke(), true);
assert.equal(await actions.setClickedFeatureStrokeWidthValue(3), false);
assert.deepEqual([featureStyleScopeDialog.strokeColor, featureStyleScopeDialog.strokeWidth], [null, 3],
  'OV-4370: the dialog of a width edit carries no color');
assert.equal(await actions.handleFeatureStyleScopeChoice('single'), true);
assert.deepEqual(featureStrokeOverrides[strokeKey], {
  originalStrokeColor: '#111111', originalStrokeWidth: 1, strokeWidth: 3
}, 'OV-4370: a stroke width edit writes no color');
assert.equal(await actions.resetClickedFeatureStroke(), true);
// A multi-part feature as Python draws it in both modes: its connector line
// (lightgray, 5) before its blocks (gray, 2). The stroke Python drew is the
// block's, found by part, not the feature's first element.
const strokePopup = clickedFeature.value;
for (const mode of ['linear', 'circular']) {
  const joinedFeature = { id: `joined-${mode}`, svg_id: `joined-${mode}-svg`, type: 'CDS', product: 'Joined feature' };
  const drawnPart = (suffix, part, stroke, width) => {
    const attributes = new Map([
      ['id', `${joinedFeature.svg_id}__${suffix}`], ['data-gbdraw-feature-id', joinedFeature.svg_id],
      ['data-gbdraw-feature-part', part], ['fill', part === 'connector' ? 'none' : '#54bcf8'],
      ['stroke', stroke], ['stroke-width', width]
    ]);
    return { getAttribute: (name) => attributes.get(name) ?? null, setAttribute: () => {}, removeAttribute: () => {} };
  };
  // OV-3725: a partial feature's fill path has no stroke; its `__outline`
  // path carries the block stroke.
  const drawnShapes = {
    joined: [
      drawnPart('line1', 'connector', 'lightgray', '5.0'),
      drawnPart('part1', 'block', 'gray', '2.0'),
      drawnPart('part2', 'block', 'gray', '2.0')
    ],
    partial: [drawnPart('part1', 'block', 'none', '2.0'), drawnPart('part1__outline', 'block', 'gray', '2.0')]
  };
  for (const [shape, elements] of Object.entries(drawnShapes)) {
    featureElementsById.set(joinedFeature.svg_id, elements);
    clickedFeature.value = { svg_id: joinedFeature.svg_id, feat: joinedFeature, color: '#54bcf8', strokeColor: 'gray', strokeWidth: 2 };
    const joinedKey = featureOverrideKey(joinedFeature) || joinedFeature.svg_id;
    // OV-3726: the stroke the blocks already show is no change, though the
    // connector line and a fill path under an outline carry other strokes.
    assert.equal(await actions.updateClickedFeatureStroke('gray', 2), false, `${mode}, ${shape}: the shown stroke is no change`);
    assert.equal(await actions.applyStrokeToSelectedFeatures([joinedFeature], 'gray', 2), false,
      `${mode}, ${shape}: the shown stroke is no change for a selection`);
    assert.equal(featureStrokeOverrides[joinedKey], undefined);
    assert.equal(await actions.updateClickedFeatureStroke('#222222', 3), true);
    assert.deepEqual(
      [featureStrokeOverrides[joinedKey].originalStrokeColor, featureStrokeOverrides[joinedKey].originalStrokeWidth],
      ['#808080', 2],
      `${mode}, ${shape}: the edit records the block stroke Python drew`
    );
    // OV-3702: in the form Load reads it, so Save then Load gives the override back.
    assert.deepEqual(normalizeStrokeOverrideMap({ [joinedKey]: featureStrokeOverrides[joinedKey] })[joinedKey],
      featureStrokeOverrides[joinedKey], `${mode}, ${shape}: the edit stores the override Load reads back`);
    // OV-4495: the None choice stores the color `none`, which Load reads as None.
    assert.equal(await actions.updateClickedFeatureStroke('none', null), true);
    assert.equal(featureStrokeOverrides[joinedKey].strokeColor, 'none');
    assert.deepEqual(normalizeStrokeOverrideMap({ [joinedKey]: featureStrokeOverrides[joinedKey] })[joinedKey],
      featureStrokeOverrides[joinedKey], `${mode}, ${shape}: the None choice stores the override Load reads back`);
    assert.equal(await actions.resetClickedFeatureStroke(), true);
    assert.deepEqual([clickedFeature.value.strokeColor, clickedFeature.value.strokeWidth], ['gray', 2],
      `${mode}, ${shape}: after Reset the popup shows the block stroke Python drew`);
  }
  featureElementsById.delete(joinedFeature.svg_id);
}
clickedFeature.value = strokePopup;
assert.equal(await actions.applyStrokeToSelectedFeatures([strokeFeature], '#111111', 1), false);
[featureB, hashOnlyFeature].forEach((feature) => {
  const attributes = new Map([
    ['stroke', '#111111'],
    ['stroke-width', '1']
  ]);
  featureElementsById.set(feature.svg_id, [{
    getAttribute: (name) => attributes.has(name) ? attributes.get(name) : null,
    setAttribute: (name, value) => attributes.set(name, String(value)),
    removeAttribute: (name) => attributes.delete(name)
  }]);
});
legendEntries.value = [{
  caption: 'Core',
  color: '#cccccc',
  featureIds: [strokeFeature.svg_id, featureB.svg_id, hashOnlyFeature.svg_id]
}];

featureStyleScopeDialog.show = false;
// A commit ends the field's draft, also when it changes nothing (OV-3068).
clickedFeature.value.strokeWidthDraft = '1';
assert.equal(await actions.setClickedFeatureStrokeWidthValue(1), false);
assert.equal(clickedFeature.value.strokeWidthDraft, null);
assert.equal(featureStyleScopeDialog.show, false);
assert.equal(await actions.setClickedFeatureStrokeWidthValue(''), false);
assert.equal(featureStyleScopeDialog.show, false);
assert.equal(await actions.setClickedFeatureStrokeWidthValue(2.5), false);
assert.equal(featureStyleScopeDialog.show, true);
assert.equal(featureStyleScopeDialog.kind, 'stroke');
assert.equal(featureStyleScopeDialog.strokeColor, null, 'OV-4370: the dialog of a width edit carries no color');
assert.equal(featureStyleScopeDialog.strokeWidth, 2.5);
assert.equal(clickedFeature.value?.svg_id, strokeFeature.svg_id, 'OV-1278: the popup stays open while the dialog asks');
assert.equal(strokeAttributes.get('stroke'), '#111111');
assert.equal(strokeAttributes.get('stroke-width'), '1');
assert.equal(await actions.handleFeatureStyleScopeChoice('cancel'), false);
assert.equal(featureStyleScopeDialog.show, false);
assert.deepEqual([clickedFeature.value?.svg_id, clickedFeature.value?.strokeWidth], [strokeFeature.svg_id, 1],
  'OV-1278: Cancel leaves the popup open with the stroke the feature has');

// The Legend row `Core` draws the stroked feature and two others.
extractedFeatures.value = [strokeFeature, featureB, hashOnlyFeature];
clickedFeature.value = {
  svg_id: strokeFeature.svg_id,
  feat: strokeFeature,
  color: '#cccccc',
  legendName: 'Core',
  strokeColor: '#111111',
  strokeWidth: 1
};
assert.equal(await actions.setClickedFeatureStrokeColorValue('#445566'), false);
assert.equal(await actions.handleFeatureStyleScopeChoice('caption'), true);
assert.equal(strokeAttributes.get('stroke'), '#111111');
assert.deepEqual(legendStrokeOverrides.Core, {
  originalStrokeColor: null,
  originalStrokeWidth: null,
  strokeColor: '#445566'
}, 'OV-4370: the dialog of a color edit writes no width');
assert.equal(strokeMutationCount, 0);

// Rule scope uses Python's wildcard feature type and inline flags too.
const wildcardRule = { feat: '*', qual: 'gene_kind', val: '(?i)core', color: '#111111', cap: '' };
manualSpecificRules.splice(0, manualSpecificRules.length, wildcardRule);
extractedFeatures.value = [featureB, hashOnlyFeature];
biologicalFeatures.value = [featureB, hashOnlyFeature];
Object.assign(featureStyleScopeDialog, { show: true, kind: 'stroke', feat: featureB,
  matchingRule: wildcardRule, strokeColor: '#abcdef', strokeWidth: 2 });
assert.equal(await actions.handleFeatureStyleScopeChoice('rule'), true);
assert.deepEqual([featureB, hashOnlyFeature].map((feature) => (
  featureStrokeOverrides[featureOverrideKey(feature) || feature.svg_id]?.strokeColor ?? null
)), ['#abcdef', '#445566'], 'the rule scope restrokes only the features its rule matches');

clickedFeature.value = null;
featureElementsById.clear();

globalThis.CSS = { escape: (value) => String(value) };
const legendText = { textContent: 'Short caption' };
const legendPath = {
  getAttribute: (name) => name === 'fill' ? '#123456' : null,
  setAttribute: () => {}
};
const legendAttributes = new Map([['data-legend-key', 'Short caption']]);
const legendEntryGroup = {
  getAttribute: (name) => legendAttributes.get(name) || null,
  setAttribute: (name, value) => legendAttributes.set(name, value),
  querySelector: (selector) => selector === 'text' ? legendText : null,
  querySelectorAll: (selector) => selector === 'path' ? [legendPath] : []
};
const legendFeatureGroup = {
  getAttribute: () => null,
  querySelector: (selector) => selector.includes('Short caption') ? legendEntryGroup : null,
  querySelectorAll: () => []
};
const svg = legendSvg(legendFeatureGroup);
svgContainer.value = { querySelector: (selector) => selector === 'svg' ? svg : null };
legendEntries.value = [{ caption: 'Short caption', color: '#123456', featureIds: [] }];
extractedFeatures.value = [];
biologicalFeatures.value = [];

await actions.renameLegendEntry(0, 'Oxidative phosphorylation');

// U3a A2a (gap 3): the rename of an editor row writes the intent, its name;
// the row keeps its key (D-25), and the port shows the row with its styles in
// one compile.
assert.deepEqual(legendEntries.value[0], {
  caption: 'Oxidative phosphorylation', originalCaption: 'Short caption', color: '#123456', featureIds: []
});
assert.deepEqual(shownIntents.map(({ domains }) => [...domains]), [[
  ...LIVE_EDIT_DOMAINS.legendStructure, ...LIVE_EDIT_DOMAINS.legendFills, ...LIVE_EDIT_DOMAINS.strokes
]]);
assert.equal(legendText.textContent, 'Short caption', 'the executor renames the row');
assert.equal(legendAttributes.get('data-legend-key'), 'Short caption');

// FE-10: Reset fill uses the palette default of the feature being reset. A
// canceled or completed Reset dialog of another feature type must not leave a
// color behind for a later Reset that has no dialog.
{
  const feature = (svgId, type, product, start, end) => ({
    id: svgId, svg_id: svgId, record_key: 'record-1', biological_feature_id: svgId,
    type, product, qualifiers: { product: [product] }, start, end
  });
  const trnaA = feature('trna-a', 'tRNA', 'tRNA-Leu', 1, 70);
  const trnaB = feature('trna-b', 'tRNA', 'tRNA-Leu', 80, 150);
  const rrna = feature('rrna-s', 'rRNA', 's-rRNA', 200, 900);
  const resetRules = [{ feat: 'rRNA', qual: 'product', val: '^s-rRNA$', color: '#ff00ff', cap: 'small rRNA' }];
  const committed = [];
  const resetDialog = { show: false, caption: '', siblingCount: 0 };
  const resetClicked = ref(null);
  const resetFeatures = ref([trnaA, trnaB, rrna]);
  // The Legend row that draws each feature (the row owner's answer): its type
  // unless a case names another row.
  /** @type {Map<string, string>} */
  const resetRows = new Map();
  const resetRowOf = (feature) => resetRows.get(feature.svg_id) ?? feature.type;
  const resetState = { ...preparationMembers(), extractedFeatures: resetFeatures, biologicalFeatures: resetFeatures, manualSpecificRules: resetRules };
  const resetPreparation = createRulePreparation({
    committedRequest: ownCommittedRequest(),
    state: withDrawings(resetState),
    evaluate: catalogOf(resetState),
    synthesize: synthesisOf(resetState)
  });
  const resetActions = createFeatureColorActions({ readDrawnTracks: () => [], writeLegendRowColor: recordLegendRowColor, findLegendRowNamed: noRowNamed,
    state: withDrawings({
      errorLog: ref(null),
      results: ref([]),
      svgContent: ref(null),
      selectedResultIndex: ref(0),
      appliedPaletteColors: ref({ tRNA: '#e8b441', rRNA: '#71ee7d', CDS: '#cccccc' }),
      manualSpecificRules: resetRules,
      extractedFeatures: resetFeatures,
      biologicalFeatures: resetFeatures,
      featureColorOverrides: {},
      svgContainer: ref({ querySelector: () => null }),
      displayedResultMetadata: () => null,
      clickedFeature: resetClicked,
      featureStyleScopeDialog: {},
      resetColorDialog: resetDialog,
      legendRenameDialog: {},
      legendEntries: ref([]),
      legendStrokeOverrides: {},
      legendColorOverrides: {},
      originalLegendOrder: ref([]),
      originalLegendColors: ref({}),
      featureStrokeOverrides: {},
      skipCaptureBaseConfig: ref(false),
      skipExtractOnSvgChange: ref(false),
      addedLegendCaptions: ref(new Set())
    }),
    nextTick: async () => {},
    runWithRuleMatches: runWithRuleMatchesOf(resetPreparation, resetState),
    commitSpecificRules: async (next) => {
      committed.push((await next(resetRules, (row, patch) => ({ ...row, ...patch }))).map((rule) => ({ ...rule })));
      return true;
    },
    effectiveLegendCaptions: () => resetRowOf,
    getLegendRowRules: (_drawing, caption) => legendRowRules(caption, { rules: resetRules, pythonRows: new Map() }),
    otherLegendRowType: () => null,
    getFeatureQualifier: (feature) => ({ qual: 'hash', val: feature.svg_id }),
    findFeaturesWithSameDisplayedLabel: () => [],
    findFeaturesWithSameIndividualLabel: () => [],
    getDisplayedFeatureLabel: (feature) => feature.product,
    getIndividualFeatureLabel: (feature) => feature.product,
    groupColorRules: groupColorRulesOver(resetPreparation, (feature) => [feature.product]),
    reviseColorRules: reviseColorRulesOver(resetPreparation, (caption) => legendRowRules(caption, { rules: resetRules, pythonRows: new Map() })),
    getFeatureElements: () => [],
    getFeatureFillElements: () => []
  });
  for (const choice of ['cancel', 'this']) {
    committed.length = 0;
    resetClicked.value = { svg_id: trnaA.svg_id, feat: trnaA };
    await resetActions.resetClickedFeatureFillColor();
    assert.equal(resetDialog.show, true, 'a tRNA with a sibling opens the Reset dialog');
    assert.equal(Object.hasOwn(resetDialog, 'defaultColor'), false, 'the dialog holds display values only');
    await resetActions.handleResetColorChoice(choice);
    resetClicked.value = { svg_id: rrna.svg_id, feat: rrna };
    await resetActions.resetClickedFeatureFillColor();
    // Python takes the reset feature's rules back and names its instance (PD-OI-069 revision 2).
    const rrnaReset = committed.at(-1).find((rule) => rule.qual === 'hash' && rule.val === `^${rrna.svg_id}@record-1$`);
    // The rule follows the type color (the rRNA default) by the type color value, without a caption.
    assert.deepEqual([rrnaReset?.color, rrnaReset?.cap], [TYPE_COLOR_VALUE, ''], `Reset after a ${choice} dialog uses the rRNA default`);
  }
  // OV-548: a type is file text. `constructor` is no palette key, so the Reset
  // button has no default to offer: no dialog, no rule write.
  const ctorA = feature('ctor-a', 'constructor', 'x', 1000, 1100);
  const ctorB = feature('ctor-b', 'constructor', 'x', 1200, 1300);
  resetFeatures.value = [trnaA, trnaB, rrna, ctorA, ctorB];
  resetDialog.show = false;
  committed.length = 0;
  resetClicked.value = { svg_id: ctorA.svg_id, feat: ctorA };
  await resetActions.resetClickedFeatureFillColor();
  assert.equal(resetDialog.show, false, 'a type that names an inherited member opens no Reset dialog');
  assert.deepEqual(committed, [], 'and Reset writes no rule for it');

  // OV-3498 (PD-OI-2108, Owner choice A 2026-11-17): the Reset dialog asks by
  // the feature's Legend row, the row its "Reset all" resets. (a) A feature
  // that shares its label with a feature of another row, alone in its own row,
  // resets at once as "This feature only".
  resetFeatures.value = [trnaA, trnaB, rrna];
  resetRows.set(trnaA.svg_id, 'Leu 1');
  const leuRule = { feat: 'tRNA', qual: 'hash', val: `^${trnaA.svg_id}@record-1$`, color: '#123456', cap: 'Leu 1' };
  resetRules.push(leuRule);
  resetDialog.show = false;
  committed.length = 0;
  resetClicked.value = { svg_id: trnaA.svg_id, feat: trnaA };
  await resetActions.resetClickedFeatureFillColor();
  assert.equal(resetDialog.show, false, 'a feature alone in its Legend row opens no Reset dialog, whatever its label');
  assert.deepEqual(committed, [resetRules.filter((rule) => rule !== leuRule)], 'and resets as "This feature only"');
  resetRules.splice(resetRules.indexOf(leuRule), 1);
  // (b) A feature with a label of its own whose row draws other features asks,
  // naming that row and counting its other features.
  const ndA = feature('nd-a', 'CDS', 'NADH dehydrogenase subunit 1', 1000, 1900);
  const ndB = feature('nd-b', 'CDS', 'NADH dehydrogenase subunit 2', 2000, 2900);
  const ndC = feature('nd-c', 'CDS', 'NADH dehydrogenase subunit 3', 3000, 3300);
  resetFeatures.value = [trnaA, trnaB, rrna, ndA, ndB, ndC];
  for (const nd of [ndA, ndB, ndC]) resetRows.set(nd.svg_id, 'NADH');
  committed.length = 0;
  resetClicked.value = { svg_id: ndA.svg_id, feat: ndA };
  await resetActions.resetClickedFeatureFillColor();
  assert.deepEqual({ show: resetDialog.show, caption: resetDialog.caption, siblingCount: resetDialog.siblingCount },
    { show: true, caption: 'NADH', siblingCount: 2 }, 'the Reset dialog names the Legend row and counts its other features');
  assert.deepEqual(committed, [], 'and writes nothing before a choice');
  await resetActions.handleResetColorChoice('cancel');
  resetRows.clear();
}

// PV-02 and PV-04 (D-06, PD-OI-061): Legend editor renames.
{
  const { compileDirectEditorMutationPlan } = await import(pathToFileURL(join(tempDir, 'app', 'candidate-render.js')));
  const trna = { id: 't1', svg_id: 't1', type: 'tRNA', product: 'tRNA-Leu', qualifiers: { product: ['tRNA-Leu'] }, start: 1, end: 70 };
  const fakeEntry = (caption) => {
    const attributes = new Map([['data-legend-key', caption]]);
    const text = { textContent: caption };
    return {
      getAttribute: (name) => attributes.get(name) || null,
      hasAttribute: (name) => attributes.has(name),
      setAttribute: (name, value) => attributes.set(name, value),
      querySelector: (selector) => selector === 'text' ? text : null,
      querySelectorAll: () => []
    };
  };
  const build = ({ entries, order, rules = [], features = [], legendColorOverrides = {}, deleted = [], scopeDialog = {}, clicked = null, legendRowIsNamed,
    legendRowName, legendEntryName, findLegendRowNamed = noRowNamed, keepBothNamesOf, ruleOverrides = {}, otherRows = {}, featureColorOverrides = {}, dormant = [],
    productionRules = false, appliedPaletteColors = { tRNA: '#e8b441' }, merged = {}, displayedResultMetadata = null, drawnIds = null }) => {
    // Each derivation of the Legend row colors reads the displayed Result once.
    const derivations = { count: 0 };
    // A drawn row carries its key (`data-legend-key`): a rule row's key is its selector id, never its name.
    const groupEntries = new Map(entries.map((entry) => [entry.originalCaption ?? entry.caption, fakeEntry(entry.originalCaption ?? entry.caption)]));
    // `merged`: the rows the one-name-one-swatch merge drew hidden under a shown row (member key -> shown row's key),
    // as Python marks them (`data-legend-merged`); the Legend list holds only the shown row.
    const mergedRows = Object.entries(merged).map(([member, shown]) => {
      const row = fakeEntry(member);
      row.setAttribute(LEGEND_MERGED_ROW, shown);
      row.setAttribute('display', 'none');
      return row;
    });
    const legendGroup = {
      getAttribute: () => null,
      querySelector: (selector) => [...groupEntries].find(([caption]) => selector.includes(`"${caption}"`))?.[1] || null,
      querySelectorAll: (selector) => (selector === 'g[data-legend-key]' ? mergedRows : [])
    };
    const svgRoot = legendSvg(legendGroup);
    const committed = [];
    const commitOptions = [];
    const errorLog = ref(null);
    const legendRenameDialog = {};
    const stateLegendEntries = ref(entries.map((entry) => ({ featureIds: [], originalCaption: entry.caption, ...entry })));
    const originalOrder = ref([...order]);
    // Catalog features: each has its catalog identity, here its rendered id in one record.
    const featureList = ref(features.map((feature) => ({ record_key: 'record-1', biological_feature_id: feature.svg_id, ...feature })));
    // The popup's feature is the catalog's, as the feature click gives it (`buildClickedFeaturePayload`).
    if (clicked?.feat) clicked.feat = featureList.value.find((feature) => feature.svg_id === clicked.feat.svg_id) ?? clicked.feat;
    // `drawnIds`: the features the Result draws, as production's `extractedFeatures` holds only those; the catalog
    // (`biologicalFeatures`) holds every feature. Without it every feature is drawn.
    const drawnList = drawnIds ? ref(featureList.value.filter((feature) => drawnIds.includes(feature.svg_id))) : featureList;
    const renameState = { ...preparationMembers(), extractedFeatures: featureList, biologicalFeatures: featureList, manualSpecificRules: rules };
    const renamePreparation = createRulePreparation({ committedRequest: ownCommittedRequest(), state: withDrawings(renameState), evaluate: catalogOf(renameState), synthesize: synthesisOf(renameState) });
    // The rules of a Legend row in the Legend state a rule build reads (`legendRowContext`, below): Python's rows of
    // the displayed Result as the fixture lists them, its features and type colors, as production's
    // `displayedLegendRowContext` gives them (a rule of the type color value reads the type colors).
    /** @param {string} caption */
    const rowRules = (caption) => legendRowRules(caption, legendRowContext());
    const stateDormantEntries = ref(dormant.map((entry) => ({ featureIds: [], ...entry })));
    const typeColors = { tRNA: '#e8b441', CDS: '#54bcf8' };
    // The Legend state a rule build reads (`SpecificRuleBuild`'s `legendRows`): the displayed Result's rows as the
    // fixture lists them, its features and type colors.
    const legendRowContext = () => ({
      rules, originalLegendOrder: originalOrder.value, features: featureList.value, palette: typeColors,
      pythonRows: new Map(stateLegendEntries.value.map((entry) => [entry.originalCaption, { key: entry.originalCaption, color: entry.color }]))
    });
    // `productionRules`: the rule owner's own builds (app/feature-editor/rule-actions.js), not the test's stand-in,
    // over the same rule preparation.
    const ruleOwner = productionRules ? createFeatureRuleActions({
      state: withDrawings({ ...renameState, errorLog: ref(null), newSpecRule: {}, specificRulePresets: [], selectedSpecificPreset: ref(''),
        specificRulePresetLoading: ref(false), editableLabels: ref([]) }),
      ref, computed: (get) => ({ get value() { return get(); } }), watch: () => () => {}, nextTick: async () => {},
      ...ruleOwnerPorts(renamePreparation)
    }) : null;
    // History's checkpoint steps the owner runs, by label.
    const checkpoints = [];
    // The app state the actions read, also for the popup's list (`createFeatureChoiceReaders`).
    let actionState;
    const renameActions = createFeatureColorActions({ readDrawnTracks: () => [],
      runUndoableCheckpoint: (label, fn) => { checkpoints.push(label); return fn(); }, writeLegendRowColor: recordLegendRowColor, legendRowIsNamed, legendRowName, legendEntryName, findLegendRowNamed, keepBothNamesOf,
      state: actionState = withDrawings({
        results: ref([]), selectedResultIndex: ref(0), appliedPaletteColors: ref(appliedPaletteColors),
        manualSpecificRules: rules, extractedFeatures: drawnList, biologicalFeatures: featureList,
        featureColorOverrides, svgContainer: ref({ querySelector: (selector) => selector === 'svg' ? svgRoot : null }),
        displayedResultMetadata: () => displayedResultMetadata,
        clickedFeature: ref(clicked), featureStyleScopeDialog: scopeDialog, resetColorDialog: {}, legendRenameDialog,
        legendEntries: stateLegendEntries, deletedLegendEntries: ref(deleted), dormantLegendEntries: stateDormantEntries,
        legendStrokeOverrides: {}, legendColorOverrides,
        // Python's swatch of each of its rows is the Result's (OV-282): the fixture's colors of the rows of `order`.
        originalLegendOrder: originalOrder, originalLegendColors: ref(Object.fromEntries([...stateLegendEntries.value, ...deleted]
          .map((entry) => [entry.originalCaption || entry.caption, entry.color]).filter(([key, color]) => order.includes(key) && color))),
        featureStrokeOverrides: {}, skipCaptureBaseConfig: ref(false), skipExtractOnSvgChange: ref(false),
        addedLegendCaptions: ref(new Set()), errorLog,
        svgContent: { get value() { derivations.count += 1; return null; } }
      }),
      nextTick: async () => {},
      runWithRuleMatches: runWithRuleMatchesOf(renamePreparation, renameState),
      commitSpecificRules: async (next, _label, options = {}) => {
        const built = await next(rules, (row, patch) => ({ ...row, ...patch }), () => featureList.value, legendRowContext);
        committed.push((Array.isArray(built) ? built : built.rules).map((rule) => ({ ...rule })));
        commitOptions.push(options);
        return true;
      },
      // A feature's row: the fixture's, else its type's rule's row (keyed by the rule's selector), else its type's.
      effectiveLegendCaptions: () => (feature) => feature.legendCaption || ((rule) => (rule ? ruleRowId(rule) : feature.type))(rules.find((rule) => rule.feat === feature.type)),
      getLegendRowRules: (_drawing, key) => rowRules(key),
      otherLegendRowType: (key) => otherRows[key] ?? null,
      getFeatureQualifier: (feature) => ({ qual: 'hash', val: feature.svg_id }),
      findFeaturesWithSameDisplayedLabel: () => [],
      findFeaturesWithSameIndividualLabel: () => [], getDisplayedFeatureLabel: (feature) => feature.product,
      getIndividualFeatureLabel: (feature) => feature.product,
      groupColorRules: ruleOwner ? ruleOwner.groupColorRules : groupColorRulesOver(renamePreparation, (feature) => [feature.product], rowRules),
      reviseColorRules: ruleOwner ? ruleOwner.reviseColorRules : reviseColorRulesOver(renamePreparation, rowRules),
      ...ruleOverrides,
      getFeatureElements: () => [],
      getFeatureFillElements: () => []
    });
    return { renameActions, committed, commitOptions, errorLog, scopeDialog, legendRenameDialog, stateLegendEntries, stateDormantEntries, originalOrder, legendColorOverrides, deleted, derivations, checkpoints, state: actionState };
  };

  // A row's name field shows the name the Legend draws (`Shared (1)`), not the
  // row's key: typing that, or the row's own name, is no rename (PD-OI-042
  // scenario revision 2); another name renames the row.
  const sharedRows = {
    entries: [{ caption: 'Shared [#112233]', color: '#112233' }, { caption: 'Shared [#445566]', color: '#445566' }],
    order: ['Shared [#112233]', 'Shared [#445566]'],
    legendRowIsNamed: (caption, typed) => typed === caption || (caption === 'Shared [#112233]' && ['Shared', 'Shared (1)'].includes(typed))
  };
  for (const typed of ['Shared (1)', 'Shared', 'Shared [#112233]']) {
    const own = build(sharedRows);
    await own.renameActions.renameLegendEntry(0, typed);
    assert.equal(own.stateLegendEntries.value[0].caption, 'Shared [#112233]', `"${typed}" is the row itself`);
    assert.notEqual(own.legendRenameDialog.show, true, `"${typed}" asks nothing`);
  }
  const otherName = build(sharedRows);
  await otherName.renameActions.renameLegendEntry(0, 'Packaging');
  assert.equal(otherName.stateLegendEntries.value[0].caption, 'Packaging');
  // OV-4626: a rename is committed as the Result writes it (U+000B pasted from a word processor reads as a space);
  // a name of only such characters, or of characters that draw nothing, is no name (OV-4616).
  const forbidden = build(sharedRows);
  await forbidden.renameActions.renameLegendEntry(0, 'Ribo\u000bsomal');
  assert.equal(forbidden.stateLegendEntries.value[0].caption, 'Ribo somal');
  for (const blank of ['\u0001', '\u200b\u000b']) {
    const none = build(sharedRows);
    await none.renameActions.renameLegendEntry(0, blank);
    assert.equal(none.stateLegendEntries.value[0].caption, 'Shared [#112233]', `${JSON.stringify(blank)} is no name`);
  }
  // OV-1216: a renamed row's key names it back; its name is no rename.
  for (const [typed, caption] of [['depth', 'depth'], ['Coverage', 'Coverage']]) {
    const renamed = build({
      entries: [{ caption: 'Coverage', originalCaption: 'depth', color: '#555555' }],
      order: ['depth'],
      legendRowIsNamed: (key, text) => text === key || (key === 'depth' && text === 'Coverage')
    });
    await renamed.renameActions.renameLegendEntry(0, typed);
    assert.equal(renamed.stateLegendEntries.value[0].caption, caption, `"${typed}" on a row renamed Coverage`);
  }
  // PD-OI-061 scenario revision 5: a shown numbered name (`Shared (2)`) names
  // that row, which the Legend owner finds by its drawn name; a Merge adopts
  // the row's name, never its key (OV-640).
  const numbered = build({
    entries: [...sharedRows.entries, { caption: 'tRNA', color: '#e8b441', featureIds: ['t1'] }],
    order: [...sharedRows.order, 'tRNA'],
    features: [{ ...trna, legendCaption: 'tRNA' }, { ...trna, id: 't2', svg_id: 't2', legendCaption: 'Shared [#445566]' }],
    findLegendRowNamed: (typed) => ({ 'Shared (1)': 'Shared [#112233]', 'Shared (2)': 'Shared [#445566]' })[typed] ?? null,
    legendRowName: (key) => (/^Shared \[/.test(key) ? 'Shared' : key)
  });
  await numbered.renameActions.renameLegendEntry(2, 'Shared (2)');
  assert.deepEqual([numbered.legendRenameDialog.show, numbered.legendRenameDialog.mode, numbered.legendRenameDialog.mergeAvailable,
    numbered.legendRenameDialog.targetColor], [true, 'target', true, '#445566'], 'a shown numbered name targets its row');
  await numbered.renameActions.handleLegendRenameChoice('merge');
  assert.deepEqual(numbered.committed.at(-1).map(({ cap, color }) => [cap, color]), [['Shared', '#445566']], 'Merge adopts the name, not the key');
  // Review M-3 (D-37): with that row's color and feature type no dialog asks,
  // and the row joins it under its name, never the typed numbered name.
  const sameRow = build({
    entries: [...sharedRows.entries, { caption: 'tRNA', color: '#445566', featureIds: ['t1'] }],
    order: [...sharedRows.order, 'tRNA'],
    features: [{ ...trna, legendCaption: 'tRNA' }, { ...trna, id: 't2', svg_id: 't2', legendCaption: 'Shared [#445566]' }],
    findLegendRowNamed: (typed) => ({ 'Shared (1)': 'Shared [#112233]', 'Shared (2)': 'Shared [#445566]' })[typed] ?? null,
    legendRowName: (key) => (/^Shared \[/.test(key) ? 'Shared' : key)
  });
  await sameRow.renameActions.renameLegendEntry(2, 'Shared (2)');
  assert.notEqual(sameRow.legendRenameDialog.show, true, 'one color and one type: no dialog');
  assert.deepEqual(sameRow.committed.at(-1).map(({ cap, color }) => [cap, color]), [['Shared', '#445566']],
    'a typed shown numbered name joins that row under its name');

  // PV-02: a renamed renderer-generated row keeps its generated identity, so
  // Generate replays the rename.
  const gc = build({
    entries: [{ caption: 'CDS', color: '#54bcf8' }, { caption: 'GC content', color: '#a1a1a1' }],
    order: ['CDS', 'GC content']
  });
  await gc.renameActions.renameLegendEntry(1, 'GC percent');
  // Review L4: a rename onto a caption no row shows derives the row colors
  // once, for the source row's color, and none for the absent target.
  assert.equal(gc.derivations.count, 1, 'one Legend row color derivation');
  assert.equal(gc.stateLegendEntries.value[1].caption, 'GC percent');
  assert.equal(gc.stateLegendEntries.value[1].originalCaption, 'GC content');
  assert.deepEqual(gc.originalOrder.value, ['CDS', 'GC content']);
  const gcPlan = compileDirectEditorMutationPlan({
    catalogAdmission: { resultNames: ['a.svg'], renderedTargetsByOverrideKey: new Map(), resultIndexesByRenderedId: new Map(), renderedFeaturesByResult: [new Map()] },
    legendEntries: gc.stateLegendEntries.value,
    originalLegendOrder: gc.originalOrder.value
  });
  assert.deepEqual(gcPlan.operationsByResult[0].legendRenames.map(({ from, to }) => [from, to]), [['GC content', 'GC percent']]);

  // PR 3 (D-25): a Legend row's styles are stored under its key, so a rename
  // moves none: the renamed row keeps its own, and a style stored under the
  // key of another row (OV-60's earlier row) stays that row's. Generate
  // replays the rename also once a color rule without a drawn row carries the
  // name (Add rule).
  const unusedRule = { feat: 'CDS', qual: 'locus_tag', val: '^NOMATCH$', color: '#c83366', cap: 'Zeta' };
  const gcRows = { entries: [{ caption: 'CDS', color: '#54bcf8' }, { caption: 'GC content', color: '#a1a1a1' }], order: ['CDS', 'GC content'] };
  const staleStyle = build({ ...gcRows, legendColorOverrides: { Zeta: '#7b2cbf', 'GC content': '#123123' } });
  await staleStyle.renameActions.renameLegendEntry(1, 'Zeta');
  assert.notEqual(staleStyle.legendRenameDialog.show, true);
  assert.deepEqual(staleStyle.legendColorOverrides, { Zeta: '#7b2cbf', 'GC content': '#123123' }, 'a rename moves no style');
  const onRulePlan = compileDirectEditorMutationPlan({
    catalogAdmission: { resultNames: ['a.svg'], renderedTargetsByOverrideKey: new Map(), resultIndexesByRenderedId: new Map(), renderedFeaturesByResult: [new Map()] },
    legendEntries: staleStyle.stateLegendEntries.value,
    originalLegendOrder: staleStyle.originalOrder.value,
    legendColorOverrides: staleStyle.legendColorOverrides,
    manualSpecificRules: [unusedRule]
  });
  // Form 2 option B: a rule's name is no row key and no row joins a rule's row by written name before the edits, so
  // the renamed track row stays drawn and its rename is required.
  assert.deepEqual(onRulePlan.operationsByResult[0].legendRenames.map(({ from, to, allowMissing }) => [from, to, allowMissing]),
    [['GC content', 'Zeta', false]]);
  assert.deepEqual(onRulePlan.operationsByResult[0].legendFills.map(({ caption, color }) => [caption, color]),
    [['Zeta', '#7b2cbf'], ['GC content', '#123123']], 'each style fills the row of its key');
  // PD-OI-061 revision 4: the name of a color rule is a rename target also
  // when the rule draws no row. A row without features cannot merge into it:
  // Keep both or Cancel, and no rule commit.
  const onRule = build({ ...gcRows, rules: [unusedRule] });
  await onRule.renameActions.renameLegendEntry(1, 'Zeta');
  assert.equal(onRule.legendRenameDialog.show, true, 'a rename onto the name of a rule without a row asks');
  assert.deepEqual([onRule.legendRenameDialog.mergeAvailable, onRule.legendRenameDialog.targetCaption, onRule.legendRenameDialog.targetColor,
    onRule.legendRenameDialog.keepBothName], [false, 'Zeta', '#c83366', 'Zeta']);
  await onRule.renameActions.handleLegendRenameChoice('keep-both');
  assert.deepEqual(onRule.committed, [], 'no rule commit');
  assert.deepEqual(onRule.stateLegendEntries.value.map(({ caption, originalCaption }) => [caption, originalCaption]),
    [['CDS', 'CDS'], ['Zeta', 'GC content']], 'Keep both keeps the typed name (PD-OI-061 scenario revision 5)');
  // D-23: the rename of a type's "other" row, which the drawing names, is a
  // name change in its place, as for a row without features, also now that
  // the editor knows the row's features (OV-3461): no rule is written. Onto
  // that row, a rename asks Keep both or Cancel (PD-OI-061 scenario revision
  // 2, accepted residual risk). Its features take their type's default color
  // (PD-OI-089), as on its type's own row.
  const nd1Rule = { feat: 'CDS', qual: 'product', val: '^ND1$', color: '#e63946', cap: 'ND1' };
  const cds = (id, product, legendCaption) => ({ id, svg_id: id, type: 'CDS', product, legendCaption, qualifiers: { product: [product] }, start: 1, end: 90 });
  const otherRow = () => build({
    entries: [{ caption: 'ND1', color: '#e63946' }, { caption: 'other proteins', color: '#54bcf8' }], order: ['ND1', 'other proteins'],
    rules: [nd1Rule], features: [cds('n1', 'ND1', 'ND1'), cds('c1', 'COX1', 'other proteins'), cds('c2', 'COX2', 'other proteins')],
    otherRows: { 'other proteins': 'CDS' },
    findLegendRowNamed: (typed) => ({ ND1: 'ND1', 'other proteins': 'other proteins' })[typed] ?? null
  });
  const renamedOther = otherRow();
  await renamedOther.renameActions.renameLegendEntry(1, 'other CDS');
  assert.notEqual(renamedOther.legendRenameDialog.show, true, 'a rename onto a new name asks nothing');
  assert.deepEqual(renamedOther.committed, [], 'no rule is written');
  // V-OD27: the row is the type's default row while no CDS row is listed; its name is written on the type's key,
  // which Python gives the "other" row in its place (`apply_legend_row_edits`).
  assert.deepEqual(renamedOther.stateLegendEntries.value.map(({ caption, originalCaption }) => [caption, originalCaption]),
    [['ND1', 'ND1'], ['other proteins', 'other proteins']], 'the "other" row has no name of its own');
  assert.deepEqual(renamedOther.stateDormantEntries.value.map(({ caption, originalCaption }) => [caption, originalCaption]),
    [['other CDS', 'CDS']], 'the type is named');
  const ontoOther = otherRow();
  await ontoOther.renameActions.renameLegendEntry(0, 'other proteins');
  assert.deepEqual([ontoOther.legendRenameDialog.show, ontoOther.legendRenameDialog.mergeAvailable], [true, false],
    'a rename onto the "other" row offers Keep both and Cancel');
  assert.deepEqual(await otherRow().renameActions.preparedLegendRowDefaultColorTypes('other proteins'), ['CDS'],
    'the "other" row is drawn in the CDS default color');
  // OV-244 (c): a whole-row rename of a type's palette row (a row no Specific
  // color rule draws, whose features all take their type's Default color: the
  // test the row's color takes, D-15) names the row only, through Python's row
  // names (`objects.legends.row_names`), from the Legend tab and from the
  // popup's Legend name for every feature of the row. No rule is written.
  // Merge into a listed row and "This feature only" still write rules, and a
  // row a per-feature color edit draws is no palette row.
  const { legendEditConfigLeaves } = await import(pathToFileURL(join(tempDir, 'services', 'legend-draft-rows.js')));
  const paletteFeatures = [cds('p1', 'COX1', 'CDS'), cds('p2', 'COX2', 'CDS'), cds('p3', 'ATP6', 'CDS')];
  const paletteRow = (options = {}) => build({
    entries: [{ caption: 'CDS', color: '#54bcf8' }, { caption: 'GC content', color: '#a1a1a1' }], order: ['CDS', 'GC content'],
    features: paletteFeatures, ...options
  });
  const rowNames = (fixture, rules = []) => legendEditConfigLeaves({
    legendEntries: fixture.stateLegendEntries.value, deletedLegendEntries: [], originalLegendOrder: fixture.originalOrder.value,
    pythonRowKeys: fixture.originalOrder.value, rules, results: { renderedFeaturesByResult: [[]], palette: {} },
    canvasPadding: { top: 0, right: 0, bottom: 0, left: 0 }
  });
  const namesOf = (fixture) => fixture.stateLegendEntries.value.map(({ caption, originalCaption }) => [caption, originalCaption]);
  const renamedPalette = paletteRow();
  await renamedPalette.renameActions.renameLegendEntry(0, 'Coding');
  assert.notEqual(renamedPalette.legendRenameDialog.show, true, 'a palette row rename asks nothing');
  assert.deepEqual(renamedPalette.committed, [], 'a palette row rename writes no rule');
  assert.deepEqual(namesOf(renamedPalette), [['Coding', 'CDS'], ['GC content', 'GC content']], 'the row is renamed in its place');
  assert.deepEqual(rowNames(renamedPalette), { 'objects.legends.row_names': [['CDS', 'Coding']] }, 'Python draws the name');
  // The rename is a History step of its own, as the rule commit it replaces was: called without an open step (or in
  // the Legend tab field's), it is "Rename legend item", and a sized figure's refit and its Undo come from it.
  assert.deepEqual(renamedPalette.checkpoints, ['Rename legend item'], 'one checkpoint step of the rename');
  // Its key names it back: the name leaf goes.
  await renamedPalette.renameActions.renameLegendEntry(0, 'CDS');
  assert.deepEqual(renamedPalette.committed, [], 'naming it back writes no rule');
  assert.deepEqual(namesOf(renamedPalette)[0], ['CDS', 'CDS']);
  assert.deepEqual(rowNames(renamedPalette), {}, 'no name leaf');
  // The popup's Legend name for every feature of the row is the same rename, and the field then names the row.
  const popupClicked = { svg_id: 'p1', feat: paletteFeatures[0], color: '#54bcf8', legendName: 'Coding', appliedLegendName: 'CDS' };
  const popupPalette = paletteRow({ clicked: popupClicked });
  await popupPalette.renameActions.handleLegendNameCommit();
  assert.deepEqual([popupPalette.legendRenameDialog.mode, popupPalette.legendRenameDialog.siblingCount], ['scope', 2]);
  await popupPalette.renameActions.handleLegendRenameChoice('group');
  assert.deepEqual(popupPalette.committed, [], 'the popup group rename writes no rule');
  assert.deepEqual(namesOf(popupPalette)[0], ['Coding', 'CDS']);
  assert.deepEqual([popupClicked.legendName, popupClicked.appliedLegendName], ['CDS', 'CDS'],
    'the popup field holds the row\'s key, which it shows by the row\'s name');
  // The popup's rename of the "other" row for every feature of it is D-23's name change too.
  const otherClicked = { svg_id: 'c1', feat: cds('c1', 'COX1', 'other proteins'), color: '#54bcf8', legendName: 'other CDS', appliedLegendName: 'other proteins' };
  const popupOther = build({ clicked: otherClicked,
    entries: [{ caption: 'ND1', color: '#e63946' }, { caption: 'other proteins', color: '#54bcf8' }], order: ['ND1', 'other proteins'],
    rules: [nd1Rule], features: [cds('n1', 'ND1', 'ND1'), cds('c1', 'COX1', 'other proteins'), cds('c2', 'COX2', 'other proteins')],
    otherRows: { 'other proteins': 'CDS' } });
  await popupOther.renameActions.handleLegendNameCommit();
  await popupOther.renameActions.handleLegendRenameChoice('group');
  assert.deepEqual(popupOther.committed, [], 'the popup group rename of the "other" row writes no rule');
  assert.deepEqual(namesOf(popupOther), [['ND1', 'ND1'], ['other proteins', 'other proteins']]);
  assert.deepEqual(popupOther.stateDormantEntries.value.map(({ caption, originalCaption }) => [caption, originalCaption]), [['other CDS', 'CDS']]);
  // "This feature only" splits the feature off with a rule of its own.
  const singleClicked = { svg_id: 'p1', feat: paletteFeatures[0], color: '#54bcf8', legendName: 'Coding', appliedLegendName: 'CDS' };
  const singlePalette = paletteRow({ clicked: singleClicked });
  await singlePalette.renameActions.handleLegendNameCommit();
  await singlePalette.renameActions.handleLegendRenameChoice('single');
  assert.deepEqual(singlePalette.committed.map((rules) => rules.map(({ val, cap }) => [val, cap])), [[['^COX1$', 'Coding']]],
    'This feature only writes one rule for the feature');
  assert.deepEqual(namesOf(singlePalette)[0], ['CDS', 'CDS'], 'the row keeps its name');
  // Keep both onto a row of another color renames the row only; Python numbers the two names.
  const ontoOtherColor = paletteRow({
    entries: [{ caption: 'CDS', color: '#54bcf8' }, { caption: 'ND1', color: '#e63946' }], order: ['CDS', 'ND1'],
    rules: [nd1Rule], features: [...paletteFeatures, cds('n1', 'ND1', 'ND1')]
  });
  await ontoOtherColor.renameActions.renameLegendEntry(0, 'ND1');
  assert.deepEqual([ontoOtherColor.legendRenameDialog.mode, ontoOtherColor.legendRenameDialog.mergeAvailable], ['target', true]);
  await ontoOtherColor.renameActions.handleLegendRenameChoice('keep-both');
  assert.deepEqual(ontoOtherColor.committed, [], 'Keep both writes no rule');
  assert.deepEqual(namesOf(ontoOtherColor), [['ND1', 'CDS'], ['ND1', 'ND1']]);
  // Merge into a listed row of the same color joins its rules: the features take the row's rule.
  const sameColorRule = { ...nd1Rule, color: '#54bcf8' };
  const ontoSameColor = paletteRow({
    entries: [{ caption: 'CDS', color: '#54bcf8' }, { caption: 'ND1', color: '#54bcf8' }], order: ['CDS', 'ND1'],
    rules: [sameColorRule], features: [...paletteFeatures, cds('n1', 'ND1', 'ND1')]
  });
  await ontoSameColor.renameActions.renameLegendEntry(0, 'ND1');
  assert.notEqual(ontoSameColor.legendRenameDialog.show, true, 'one color and one type: no dialog');
  assert.equal(ontoSameColor.committed.length, 1, 'the join writes rules');
  assert.deepEqual([...new Set(ontoSameColor.committed[0].map(({ cap }) => cap))], ['ND1']);
  // A row a per-feature color edit draws is no palette row: its rename writes rules, as its color edit does (D-15).
  const overridden = paletteRow({
    featureColorOverrides: { [featureOverrideKey({ record_key: 'record-1', biological_feature_id: 'p2', ...paletteFeatures[1] })]: { color: '#123456', caption: 'CDS' } }
  });
  await overridden.renameActions.renameLegendEntry(0, 'Coding');
  assert.equal(overridden.committed.length, 1, 'a row with a per-feature color edit takes rules');
  // OV-3806: a rename that keeps a rule row's color writes only the caption: each rule keeps its own color, so a
  // rule of the type color value still follows the palette (a captioned one, and a `*` one: the row's type gets a
  // copy of it before it, Q5 (i), so every other type keeps the `*` rule), and a literal stays the same literal.
  // HmmtDNA, `* product rRNA|cytochrome palette "Highlighted"`, the row renamed "rRNA genes".
  for (const [shape, rule] of [
    ['a captioned rule of the type color value', { feat: 'CDS', qual: 'product', val: '^COX', color: 'palette', cap: 'Highlighted' }],
    ['a rule for every type of the type color value', { feat: '*', qual: 'product', val: '^COX', color: 'palette', cap: 'Highlighted' }],
    ['a rule for every type of a literal color', { feat: '*', qual: 'product', val: '^COX', color: '#54BCF8', cap: 'Highlighted' }],
    ['a rule of a literal color', { feat: 'CDS', qual: 'product', val: '^COX', color: '#54BCF8', cap: 'Highlighted' }]
  ]) {
    // The row is the rule's, keyed by its selector (for a `*` rule of the type color value, its CDS row).
    const rowKey = ruleRowId(rule, 'CDS');
    const renamedRule = build({
      entries: [{ caption: 'Highlighted', originalCaption: rowKey, color: '#54bcf8' }, { caption: 'GC content', color: '#a1a1a1' }], order: [rowKey, 'GC content'],
      rules: [rule], features: [cds('h1', 'COX1', rowKey), cds('h2', 'COX2', rowKey)], productionRules: true,
      ruleOverrides: { getLegendRowRules: (_drawing, key) => (key === rowKey ? [rule] : []) }
    });
    await renamedRule.renameActions.renameLegendEntry(0, 'rRNA genes');
    if (renamedRule.legendRenameDialog.mode === 'scope') await renamedRule.renameActions.handleLegendRenameChoice('group');
    const written = rule.feat === '*' && rule.color === 'palette' ? [['CDS', rule.color, 'rRNA genes'], ['*', rule.color, 'Highlighted']] : [[rule.feat, rule.color, 'rRNA genes']];
    assert.deepEqual(renamedRule.committed.map((rules) => rules.map(({ feat, color, cap }) => [feat, color, cap])), [written], shape);
  }
  // Q5 (i) (Owner 2026-11-19): a Legend edit of one type's row that a named `*` rule of the type color value draws
  // writes, just before the `*` rule, a rule for that type only (a copy of the `*` rule with the row's type); the `*`
  // rule stays as written, so the other type's row and features keep it. HmmtDNA-like, `* product tRNA|COX palette
  // "Highlighted"` draws a tRNA row and a CDS row; the CDS row is renamed "Renamed". The row's type comes from the
  // Legend state the rule build reads (its features and type colors), never from the row's name.
  const starRule = { feat: '*', qual: 'product', val: 'tRNA|COX', color: 'palette', cap: 'Highlighted' };
  // The `*` rule draws one row per type, keyed by its selector and the type (`ruleRowId`), each named "Highlighted".
  const [starTrna, starCds] = [ruleRowId(starRule, 'tRNA'), ruleRowId(starRule, 'CDS')];
  const starFeatures = [
    { id: 't1', svg_id: 't1', type: 'tRNA', product: 'tRNA-Leu', legendCaption: starTrna, qualifiers: { product: ['tRNA-Leu'] }, start: 1, end: 70 },
    cds('h1', 'COX1', starCds)
  ];
  const starEntries = [{ caption: 'Highlighted', originalCaption: starTrna, color: '#e8b441' }, { caption: 'Highlighted', originalCaption: starCds, color: '#54bcf8' }];
  // The rules of a row are the Legend owner's (`legendRowRules`, by the rules' row ids).
  const starRows = ({ rules, features = starFeatures, entries = [], findLegendRowNamed = noRowNamed, merged = {} }) => build({
    entries: [...starEntries, ...entries], order: [...starEntries, ...entries].map((entry) => entry.originalCaption ?? entry.caption), rules, features,
    productionRules: true, findLegendRowNamed, merged
  });
  /** @param {{ committed: object[][] }} fixture */
  const written = (fixture) => fixture.committed.map((rules) => rules.map(({ feat, val, color, cap }) => [feat, val, color, cap]));
  const starRename = async (fixture, name) => {
    await fixture.renameActions.renameLegendEntry(1, name);
    if (fixture.legendRenameDialog.mode === 'scope') await fixture.renameActions.handleLegendRenameChoice('group');
  };
  // (a) The rename: the CDS copy keeps the type color value and takes the name; the `*` rule is the same object.
  const renamedStar = starRows({ rules: [starRule] });
  await starRename(renamedStar, 'Renamed');
  assert.deepEqual(written(renamedStar), [[['CDS', 'tRNA|COX', 'palette', 'Renamed'], ['*', 'tRNA|COX', 'palette', 'Highlighted']]],
    'Q5 (i): a rename writes a rule for the row\'s type before the `*` rule');
  assert.deepEqual(renamedStar.committed[0][1], starRule, 'Q5 (i): the `*` rule stays as written');
  // (c) A second edit of the same row revises that type's rule as an ordinary rule row.
  const copy = { ...starRule, feat: 'CDS', cap: 'Renamed' };
  const copyKey = ruleRowId(copy);
  const secondEdit = build({
    entries: [{ caption: 'Highlighted', originalCaption: starTrna, color: '#e8b441' }, { caption: 'Renamed', originalCaption: copyKey, color: '#54bcf8' }],
    order: [starTrna, copyKey],
    rules: [copy, starRule], features: [starFeatures[0], cds('h1', 'COX1', copyKey)], productionRules: true,
    ruleOverrides: { getLegendRowRules: (_drawing, key) => (key === copyKey ? [copy] : key === starTrna ? [starRule] : []) }
  });
  await secondEdit.renameActions.renameLegendEntry(1, 'Renamed again');
  if (secondEdit.legendRenameDialog.mode === 'scope') await secondEdit.renameActions.handleLegendRenameChoice('group');
  assert.deepEqual(written(secondEdit), [[['CDS', 'tRNA|COX', 'palette', 'Renamed again'], ['*', 'tRNA|COX', 'palette', 'Highlighted']]],
    'Q5 (i): a second edit revises the type\'s rule, and adds no second copy');
  // (f) Review R6 finding 2: a D-28 row (the `*` rule's CDS row and a literal rule of the same hex and name) renamed:
  // the copy takes the `*` rule's own color (the type color value), never the hex the row shows; the literal keeps its hex.
  const literal = { feat: 'CDS', qual: 'product', val: '^ND1$', color: '#54bcf8', cap: 'Highlighted' };
  // The literal rule's row is merged after the edits into the `*` rule's CDS row (one name, one swatch).
  const d28 = starRows({ rules: [starRule, literal], features: [...starFeatures, cds('n1', 'ND1', ruleRowId(literal))],
    merged: { [ruleRowId(literal)]: starCds } });
  await starRename(d28, 'Renamed');
  assert.deepEqual(written(d28), [[['CDS', 'tRNA|COX', 'palette', 'Renamed'], ['*', 'tRNA|COX', 'palette', 'Highlighted'],
    ['CDS', '^ND1$', '#54bcf8', 'Renamed']]], 'Q5 (i): the copy of a D-28 row keeps the type color value');
  // A Merge of the `*` rule's CDS row into a color-rule group that draws no row of its own (no feature matches
  // `CDS product ^NAD$ #e63946 "Ghost"`) joins no listed row: the CDS copy takes the group's name and color, and the
  // `*` rule and the group's rule stay as written.
  const ghostRule = { feat: 'CDS', qual: 'product', val: '^NAD$', color: '#e63946', cap: 'Ghost' };
  const ghost = starRows({ rules: [starRule, ghostRule] });
  await ghost.renameActions.renameLegendEntry(1, 'Ghost');
  assert.deepEqual([ghost.legendRenameDialog.mode, ghost.legendRenameDialog.mergeAvailable], ['target', true]);
  await ghost.renameActions.handleLegendRenameChoice('merge');
  assert.deepEqual(written(ghost), [[['CDS', 'tRNA|COX', '#e63946', 'Ghost'], ['*', 'tRNA|COX', 'palette', 'Highlighted'],
    ['CDS', '^NAD$', '#e63946', 'Ghost']]], 'Q5 (i): a Merge into a group without a row writes a rule for the row\'s type');
  // D-23: a join of the `*` rule's CDS row into a listed row (a Merge onto `CDS product ^ND1$ #e63946 "Other"`) writes
  // the CDS copy with the target's name and color; the `*` rule stays as written, so the tRNA feature keeps its row and
  // color. As every join, the copy goes before the joined row's first rule, so that row keeps its place (OV-2193): a
  // rule for one type comes before every `*` rule for its features, wherever it stands, so it still colors CDS.
  const otherRule = { feat: 'CDS', qual: 'product', val: '^ND1$', color: '#e63946', cap: 'Other' };
  const otherKey = ruleRowId(otherRule);
  const otherJoinRow = { caption: 'Other', originalCaption: otherKey, color: '#e63946' };
  const joinedStar = starRows({ rules: [starRule, otherRule], features: [...starFeatures, cds('n1', 'ND1', otherKey)], entries: [otherJoinRow],
    findLegendRowNamed: (typed) => (typed === 'Other' ? otherKey : null) });
  await starRename(joinedStar, 'Other');
  assert.deepEqual([joinedStar.legendRenameDialog.mode, joinedStar.legendRenameDialog.mergeAvailable], ['target', true]);
  await joinedStar.renameActions.handleLegendRenameChoice('merge');
  assert.deepEqual(written(joinedStar), [[['*', 'tRNA|COX', 'palette', 'Highlighted'], ['CDS', 'tRNA|COX', '#e63946', 'Other'],
    ['CDS', '^ND1$', '#e63946', 'Other']]], 'D-23: a Merge of one type\'s row of a `*` palette rule writes a rule for that type');
  assert.deepEqual(joinedStar.committed[0][0], starRule, 'D-23: the `*` rule stays as written');
  // D-23 with OV-3808: a join into a row a rule of the type color value draws for the row's type (same color, no
  // dialog) writes the copy in the type color value.
  const paletteOther = { ...otherRule, color: 'palette' };
  const paletteOtherKey = ruleRowId(paletteOther);
  const joinedPalette = starRows({ rules: [starRule, paletteOther], features: [...starFeatures, cds('n1', 'ND1', paletteOtherKey)],
    entries: [{ caption: 'Other', originalCaption: paletteOtherKey, color: '#54bcf8' }],
    findLegendRowNamed: (typed) => (typed === 'Other' ? paletteOtherKey : null) });
  await starRename(joinedPalette, 'Other');
  assert.notEqual(joinedPalette.legendRenameDialog.mode, 'target', 'one color and one type: no dialog');
  assert.deepEqual(written(joinedPalette), [[['*', 'tRNA|COX', 'palette', 'Highlighted'], ['CDS', 'tRNA|COX', 'palette', 'Other'],
    ['CDS', '^ND1$', 'palette', 'Other']]], 'D-23: a join into a row of the type color value writes the copy in that value');
  // OV-3808: the color a join into a row writes has one owner (`joinedGroupColor`): a Legend Merge and the feature
  // popup's pick of a group write the type color value into a row that a rule of that value draws for the features'
  // type, as "Use existing" does, so the joined feature stays in the row after a palette change; never the row's hex.
  const redRule = { feat: 'CDS', qual: 'product', val: '^A$', color: '#ff0000', cap: 'Red' };
  const blueRule = { feat: 'CDS', qual: 'product', val: '^B$', color: 'palette', cap: 'Blue' };
  const [redKey, blueKey] = [ruleRowId(redRule), ruleRowId(blueRule)];
  const redFeature = cds('a', 'A', redKey);
  const blueRows = (options = {}) => build({
    entries: [{ caption: 'Red', originalCaption: redKey, color: '#ff0000' }, { caption: 'Blue', originalCaption: blueKey, color: '#54bcf8' }], order: [redKey, blueKey],
    rules: [redRule, blueRule], features: [redFeature, cds('b', 'B', blueKey)], productionRules: true,
    appliedPaletteColors: { tRNA: '#e8b441', CDS: '#54bcf8' }, findLegendRowNamed: (typed) => (typed === 'Blue' ? blueKey : null), ...options
  });
  /** @param {{ committed: object[][] }} fixture The colors of the rules the join wrote for A. */
  const joinedColors = (fixture) => (fixture.committed.at(-1) || []).filter(({ cap, val }) => cap === 'Blue' && val !== '^B$').map(({ color }) => color);
  const mergedRed = blueRows();
  await mergedRed.renameActions.renameLegendEntry(0, 'Blue');
  if (mergedRed.legendRenameDialog.mode === 'scope') await mergedRed.renameActions.handleLegendRenameChoice('group');
  assert.deepEqual([mergedRed.legendRenameDialog.mode, mergedRed.legendRenameDialog.mergeAvailable], ['target', true]);
  await mergedRed.renameActions.handleLegendRenameChoice('merge');
  assert.deepEqual(written(mergedRed), [[['CDS', '^A$', 'palette', 'Blue'], ['CDS', '^B$', 'palette', 'Blue']]],
    'OV-3808: a Merge into a row of the type color value writes that value');
  const pickedBlue = blueRows({ clicked: { svg_id: 'a', feat: redFeature, color: '#ff0000', legendName: redKey, appliedLegendName: redKey } });
  await pickedBlue.renameActions.joinLegendGroup({ name: 'Blue', color: '#54bcf8' });
  assert.notEqual(pickedBlue.legendRenameDialog.show, true, 'a pick asks nothing');
  assert.deepEqual([...new Set(joinedColors(pickedBlue))], ['palette'], 'OV-3808: a pick of a group of the type color value writes that value');
  // OV-3806 through the feature popup's Legend name, in the rule owner's own builds: a feature alone in its row, and
  // "This feature only" on a row of two, keep the type color value of the row's rule; a literal rule's row writes the
  // hex it shows, as before. HmmtDNA, `CDS product ^COX1$ palette "Mine"` (alone), `CDS product ^COX palette
  // "Highlighted"` (two features), COX1 renamed "Renamed" in the popup.
  for (const color of ['palette', '#54BCF8']) {
    const written = color === 'palette' ? 'palette' : '#54bcf8';
    const mine = { feat: 'CDS', qual: 'product', val: '^COX1$', color, cap: 'Mine' };
    const mineKey = ruleRowId(mine);
    const alone = cds('h1', 'COX1', mineKey);
    const aloneRow = build({
      entries: [{ caption: 'Mine', originalCaption: mineKey, color: '#54bcf8' }, { caption: 'GC content', color: '#a1a1a1' }], order: [mineKey, 'GC content'],
      rules: [mine], features: [alone], productionRules: true,
      clicked: { svg_id: 'h1', feat: alone, color: '#54bcf8', legendName: 'Renamed', appliedLegendName: mineKey },
      ruleOverrides: { getLegendRowRules: (_drawing, key) => (key === mineKey ? [mine] : []) }
    });
    await aloneRow.renameActions.handleLegendNameCommit();
    assert.deepEqual(aloneRow.committed.map((rules) => rules.map(({ color: each, cap }) => [each, cap])), [[[written, 'Renamed']]],
      `${color}: a feature alone in its row`);
    const highlighted = { feat: 'CDS', qual: 'product', val: '^COX', color, cap: 'Highlighted' };
    const highlightedKey = ruleRowId(highlighted);
    const cox1 = cds('h1', 'COX1', highlightedKey);
    const split = build({
      entries: [{ caption: 'Highlighted', originalCaption: highlightedKey, color: '#54bcf8' }, { caption: 'GC content', color: '#a1a1a1' }], order: [highlightedKey, 'GC content'],
      rules: [highlighted], features: [cox1, cds('h2', 'COX2', highlightedKey)], productionRules: true,
      clicked: { svg_id: 'h1', feat: cox1, color: '#54bcf8', legendName: 'Renamed', appliedLegendName: highlightedKey },
      ruleOverrides: { getLegendRowRules: (_drawing, key) => (key === highlightedKey ? [highlighted] : []) }
    });
    await split.renameActions.handleLegendNameCommit();
    assert.deepEqual([split.legendRenameDialog.show, split.legendRenameDialog.mode], [true, 'scope'], 'a row of two features asks the scope');
    await split.renameActions.handleLegendRenameChoice('single');
    assert.equal(split.committed.length, 1, `${color}: "This feature only" writes rules`);
    const [renamed, kept] = split.committed[0];
    assert.deepEqual([renamed.color, renamed.cap], [written, 'Renamed'], `${color}: the feature split off keeps the rule's color`);
    assert.deepEqual(kept, highlighted, `${color}: the row's rule stays as written`);
  }
  // OV-3806 (review R5 findings 1 and 5): a rename writes, for each feature it writes a rule for, the color that
  // feature follows now, read from the rule that colors it, not from every rule of its row. A D-28 row (HmmtDNA,
  // `CDS product ^COX1$ palette "Highlighted"` and `CDS product ^COX2$ #54bcf8 "Highlighted"` draw one row):
  // "This feature only" on COX1 keeps the type color value, on COX2 the hex; a feature of a type's default row (no
  // rule) takes the type color value, so it follows a palette switch.
  const { ruleFill } = await import(pathToFileURL(join(tempDir, 'utils', 'color-utils.js')));
  const paletteRule = { feat: 'CDS', qual: 'product', val: '^COX1$', color: 'palette', cap: 'Highlighted' };
  const literalRule = { feat: 'CDS', qual: 'product', val: '^COX2$', color: '#54bcf8', cap: 'Highlighted' };
  // `rows`: the key of each feature's row (COX1's, COX2's); a second key is a row merged into the first's (one name,
  // one swatch), whose rules the Legend owner reads by its key (`legendRowRules`).
  const onlyThisFeature = async ({ rules, name, rows, product, appliedPaletteColors }) => {
    const [row, secondRow = row] = rows;
    const features = [cds('h1', 'COX1', row), cds('h2', 'COX2', secondRow)];
    const clickedFeature = features.find((feature) => feature.product === product);
    const clickedRow = clickedFeature.legendCaption;
    const fixture = build({
      entries: [{ caption: name, originalCaption: row, color: '#54bcf8' }, { caption: 'GC content', color: '#a1a1a1' }], order: [row, 'GC content'],
      rules, features, productionRules: true, appliedPaletteColors, merged: secondRow === row ? {} : { [secondRow]: row },
      clicked: { svg_id: clickedFeature.svg_id, feat: clickedFeature, color: '#54bcf8', legendName: 'Renamed', appliedLegendName: clickedRow }
    });
    await fixture.renameActions.handleLegendNameCommit();
    assert.deepEqual([fixture.legendRenameDialog.show, fixture.legendRenameDialog.mode], [true, 'scope'], `${row} ${product}: the scope`);
    await fixture.renameActions.handleLegendRenameChoice('single');
    assert.equal(fixture.committed.length, 1, `${row} ${product}: "This feature only" writes rules`);
    return fixture.committed[0];
  };
  for (const [product, written] of [['COX1', 'palette'], ['COX2', '#54bcf8']]) {
    const rules = await onlyThisFeature({ rules: [paletteRule, literalRule], name: 'Highlighted', rows: [ruleRowId(paletteRule), ruleRowId(literalRule)], product });
    const renamed = rules.find((rule) => rule.cap === 'Renamed');
    assert.deepEqual([renamed?.val, renamed?.color], [`^${product}$`, written], `a D-28 row: ${product} keeps the color its rule gives it`);
    assert.deepEqual(rules.filter((rule) => rule.cap === 'Highlighted').map(({ val, color }) => [val, color]),
      [[product === 'COX1' ? '^COX2$' : '^COX1$', product === 'COX1' ? '#54bcf8' : 'palette']], `a D-28 row: the other rule stays (${product})`);
  }
  const typeRowRules = await onlyThisFeature({ rules: [], name: 'CDS', rows: ['CDS'], product: 'COX1', appliedPaletteColors: { CDS: '#54bcf8' } });
  assert.deepEqual(typeRowRules.map(({ feat, val, color, cap }) => [feat, val, color, cap]), [['CDS', '^COX1$', 'palette', 'Renamed']],
    'a feature of a type\'s default row keeps its type color');
  assert.equal(ruleFill(typeRowRules[0].color, 'CDS', { CDS: '#e63946' }), '#e63946', 'and follows a palette switch');
  // V-OD27 (review R2 findings 1 and 2): a type's default row has one name, on the type's key. In S2 (CDS renamed
  // Coding, then a captioned rule "Marker" for COX1) the figure draws CDS's default row as its "other" row, named
  // "Coding" from the dormant [CDS, Coding]. A rename of that row from the Legend tab or the popup writes the name on
  // CDS (the dormant entry) and leaves the "other" row no name of its own; the request then names the type in either
  // state of the rule. The row's default caption, "other proteins", names neither key; the type's own key, "CDS", is a
  // name the type keeps ([CDS, CDS], which Python gives the "other" row while the rule holds).
  const markerRule = { feat: 'CDS', qual: 'product', val: '^COX1$', color: '#e63946', cap: 'Marker' };
  const s2Features = [cds('m1', 'COX1', 'Marker'), cds('c2', 'COX2', 'other proteins'), cds('c3', 'ATP6', 'other proteins')];
  const s2 = ({ dormantName = 'Coding', clicked = null } = {}) => {
    // The displayed Result draws the "other" row by the type's name (the Legend owner's drawn name), as the live
    // edit of the last rename left it.
    let fixture = null;
    const drawnName = (key) => (key === 'other proteins'
      ? fixture?.stateDormantEntries.value.find((entry) => entry.originalCaption === 'CDS')?.caption ?? key : key);
    fixture = build({
      entries: [{ caption: 'Marker', color: '#e63946' }, { caption: 'other proteins', color: '#54bcf8' }], order: ['Marker', 'other proteins'],
      rules: [markerRule], features: s2Features, otherRows: { 'other proteins': 'CDS' }, clicked,
      dormant: dormantName ? [{ caption: dormantName, originalCaption: 'CDS', color: '#54bcf8' }] : [],
      legendRowName: drawnName, legendEntryName: (entry) => drawnName(entry.originalCaption),
      legendRowIsNamed: (key, typed) => typed === key || typed === drawnName(key)
    });
    return fixture;
  };
  const s2Leaves = (fixture, rules) => legendEditConfigLeaves({
    legendEntries: fixture.stateLegendEntries.value, deletedLegendEntries: [], dormantLegendEntries: fixture.stateDormantEntries.value,
    originalLegendOrder: fixture.originalOrder.value, pythonRowKeys: fixture.originalOrder.value, rules, results: { renderedFeaturesByResult: [[]], palette: {} },
    canvasPadding: { top: 0, right: 0, bottom: 0, left: 0 }
  });
  const dormantOf = (fixture) => fixture.stateDormantEntries.value.map(({ caption, originalCaption }) => [caption, originalCaption]);
  const s2Renames = [
    ['Proteins', [['Proteins', 'CDS']], { 'objects.legends.row_names': [['CDS', 'Proteins']] }],
    ['other proteins', [], {}],
    ['CDS', [['CDS', 'CDS']], { 'objects.legends.row_names': [['CDS', 'CDS']] }]
  ];
  for (const [typed, dormantRows, leaves] of s2Renames) {
    for (const [route, rename] of [
      ['the Legend tab', async () => {
        const fixture = s2();
        await fixture.renameActions.renameLegendEntry(1, typed);
        return fixture;
      }],
      ['the popup', async () => {
        // The user typed the text: the field's input handler marks it edited.
        const clicked = { svg_id: 'c2', feat: s2Features[1], color: '#54bcf8', legendName: typed, appliedLegendName: 'other proteins',
          legendNameEdited: true };
        const fixture = s2({ clicked });
        await fixture.renameActions.handleLegendNameCommit();
        await fixture.renameActions.handleLegendRenameChoice('group');
        return fixture;
      }]
    ]) {
      const fixture = await rename();
      const label = `S2, ${route}, "${typed}"`;
      assert.deepEqual(fixture.committed, [], `${label}: no rule`);
      assert.deepEqual(namesOf(fixture), [['Marker', 'Marker'], ['other proteins', 'other proteins']], `${label}: the "other" row has no name of its own`);
      assert.deepEqual(dormantOf(fixture), dormantRows, `${label}: the type's name`);
      assert.deepEqual(s2Leaves(fixture, [markerRule]), leaves, `${label}: the request with the rule`);
      assert.deepEqual(s2Leaves(fixture, []), leaves, `${label}: the request once the rule goes`);
    }
  }
  // Review R3 finding 1: Enter (or a blur) in the popup's Legend name field as it opens, untouched, is no rename in
  // every state (as before V-OD27): the field holds the row's key and shows its drawn name, and only a field the user
  // edited commits. S1 (CDS renamed Coding) on a row of several features and of one feature, and S2.
  const s1Untouched = (features) => {
    const clicked = { svg_id: 'p1', feat: features[0], color: '#54bcf8', legendName: 'CDS', appliedLegendName: 'CDS' };
    return { clicked, fixture: paletteRow({ clicked, features,
      entries: [{ caption: 'Coding', originalCaption: 'CDS', color: '#54bcf8' }, { caption: 'GC content', color: '#a1a1a1' }],
      legendRowName: (key) => (key === 'CDS' ? 'Coding' : key), legendEntryName: (entry) => entry.caption,
      legendRowIsNamed: (key, typed) => typed === key || (key === 'CDS' && typed === 'Coding') }) };
  };
  for (const [label, features] of [['several features', paletteFeatures], ['one feature', paletteFeatures.slice(0, 1)]]) {
    const { clicked, fixture } = s1Untouched(features);
    await fixture.renameActions.handleLegendNameCommit();
    assert.notEqual(fixture.legendRenameDialog.show, true, `S1, ${label}, untouched Enter: no scope dialog`);
    assert.deepEqual([fixture.committed, namesOf(fixture)[0], dormantOf(fixture)], [[], ['Coding', 'CDS'], []],
      `S1, ${label}, untouched Enter: the row keeps its name`);
    assert.deepEqual([clicked.legendName, clicked.appliedLegendName], ['CDS', 'CDS']);
  }
  {
    const clicked = { svg_id: 'c2', feat: s2Features[1], color: '#54bcf8', legendName: 'other proteins', appliedLegendName: 'other proteins' };
    const fixture = s2({ clicked });
    await fixture.renameActions.handleLegendNameCommit();
    assert.notEqual(fixture.legendRenameDialog.show, true, 'S2, untouched Enter: no scope dialog');
    assert.deepEqual([fixture.committed, namesOf(fixture), dormantOf(fixture)],
      [[], [['Marker', 'Marker'], ['other proteins', 'other proteins']], [['Coding', 'CDS']]], 'S2, untouched Enter: the type keeps its name');
  }
  // The drawn name is no rename; with no earlier rename, the rename adds the type's name.
  const sameName = s2();
  await sameName.renameActions.renameLegendEntry(1, 'Coding');
  assert.deepEqual(dormantOf(sameName), [['Coding', 'CDS']], 'the drawn name is no rename');
  // A group color edit of every feature of the "other" row, which shows the type key's name (`Coding`) while the row's
  // entry keeps its own name: the edit replaces the row, as on a row the Result shows under its entry's name. The row
  // is the one the features are drawn in, named as the Result names it (the Legend owner's `legendEntryName`), never
  // by the name its entry stores.
  {
    const fixture = s2();
    assert.equal(fixture.stateLegendEntries.value[1].caption, 'other proteins', 'the entry keeps its own name');
    await fixture.renameActions.applyColorToSelectedFeatures(s2Features.slice(1), '#123456', 'other proteins');
    assert.deepEqual(fixture.commitOptions.at(-1)?.previousLegendIntents, [{ caption: 'other proteins' }],
      'S2: the color edit of all the "other" row\'s features replaces the row');
  }
  const unnamed = s2({ dormantName: '' });
  await unnamed.renameActions.renameLegendEntry(1, 'Proteins');
  assert.deepEqual([namesOf(unnamed)[1], dormantOf(unnamed)], [['other proteins', 'other proteins'], [['Proteins', 'CDS']]]);
  await unnamed.renameActions.renameLegendEntry(1, 'other proteins');
  assert.deepEqual(dormantOf(unnamed), [], 'its default caption is no name');
  // The type's own row, listed again, takes the name; the "other" row's own name (an older Session's) goes with it.
  const ownRow = build({
    entries: [{ caption: 'CDS', color: '#54bcf8' }], order: ['CDS'], features: paletteFeatures,
    dormant: [{ caption: 'Other coding', originalCaption: 'other proteins', color: '#54bcf8' }]
  });
  await ownRow.renameActions.renameLegendEntry(0, 'Proteins');
  assert.deepEqual([namesOf(ownRow), dormantOf(ownRow)], [[['Proteins', 'CDS']], []]);
  // D-26: a CDS that an uncaptioned rule colors while a captioned CDS rule is
  // used is in no Legend row ('' from the rule owner). Its Color Change Scope
  // dialog names no Legend item, and a popup rename from its empty name takes
  // This feature only, from no row: one rule for it, the typed name.
  const cytb = cds('b1', 'CYTB', '');
  const greenRule = { feat: 'CDS', qual: 'product', val: '^CYTB$', color: '#00aa00', cap: '' };
  const noRow = (clicked = null) => build({
    entries: [{ caption: 'ND1', color: '#e63946' }, { caption: 'other proteins', color: '#54bcf8' }], order: ['ND1', 'other proteins'],
    rules: [nd1Rule, greenRule], features: [cds('n1', 'ND1', 'ND1'), cds('c1', 'COX1', 'other proteins'), cytb],
    otherRows: { 'other proteins': 'CDS' }, scopeDialog: {}, clicked,
    ruleOverrides: { effectiveLegendCaptions: () => (feature) => feature.legendCaption,
      findMatchingRegexRule: (feature) => (feature.svg_id === 'b1' ? greenRule : null), countFeaturesMatchingRule: () => 1,
      findExistingColorForCaption: () => null }
  });
  const noRowScope = noRow();
  await noRowScope.renameActions.requestFeatureColorChange(cytb, '#123456');
  assert.equal(noRowScope.errorLog.value, null);
  assert.deepEqual([noRowScope.scopeDialog.show, noRowScope.scopeDialog.legendName, noRowScope.scopeDialog.siblingCount], [true, '', 0],
    'no Legend item for a feature of no row');
  const renamedNoRow = noRow({ svg_id: 'b1', feat: cytb, legendName: 'Cytochrome', appliedLegendName: '' });
  await renamedNoRow.renameActions.handleLegendNameCommit();
  assert.notEqual(renamedNoRow.legendRenameDialog.show, true, 'no scope to ask: the feature alone');
  assert.deepEqual(renamedNoRow.committed.map((rules) => rules.filter(({ cap }) => cap === 'Cytochrome').map(({ val }) => val)),
    [['^CYTB$']], 'one rule names the feature');
  // No fill names the feature's rule as a color does: by the row the figure
  // draws the feature in, and a feature of no row by its own label, never by
  // its type's row ('CDS', a row it is not drawn in).
  const noFill = noRow();
  await noFill.renameActions.setFeatureColorValue(cytb, 'none');
  await noFill.renameActions.setFeatureColorValue(cds('c1', 'COX1', 'other proteins'), 'none');
  assert.deepEqual(noFill.committed.map((rules) => rules.filter(({ color }) => color === 'none').map(({ cap }) => cap)),
    [['CYTB'], ['other proteins']], 'No fill captions a feature of no row by its label, an "other" feature by its row');
  // OV-294 residual: a renamed row's rules are read by its Python key, not by
  // the caption it shows, so renaming a row that shows a rule's caption
  // renames the row and leaves that rule alone.
  const showsRuleCaption = build({
    entries: [{ caption: 'CDS', color: '#54bcf8' }, { caption: 'Zeta', originalCaption: 'GC content', color: '#a1a1a1' }],
    order: ['CDS', 'GC content'], rules: [unusedRule]
  });
  await showsRuleCaption.renameActions.renameLegendEntry(1, 'GC percent');
  assert.deepEqual(showsRuleCaption.committed, [], 'no rule commit');
  assert.deepEqual(showsRuleCaption.stateLegendEntries.value.map(({ caption, originalCaption }) => [caption, originalCaption]),
    [['CDS', 'CDS'], ['GC percent', 'GC content']]);
  // Review M1 of 2b96350f: the popup and Apply to all hold the rule's row key
  // (the feature's effective caption), so a renamed row that shows the same
  // caption does not take the rule's place: Apply to all recolors the rule and
  // a group rename recaptions it, as on 579ea705.
  const locusFeature = (tag) => ({ id: tag, svg_id: tag, type: 'CDS', product: 'p', qualifiers: { locus_tag: [tag] }, start: 1, end: 90 });
  const [fl1, fl2] = [locusFeature('FL1'), locusFeature('FL2')];
  const drawnRule = { feat: 'CDS', qual: 'locus_tag', val: '^FL[12]$', color: '#c83366', cap: 'Zeta' };
  const shownByRenamedRow = (options) => build({
    entries: [{ caption: 'CDS', color: '#54bcf8' }, { caption: 'Zeta', originalCaption: 'GC content', color: '#a1a1a1' }],
    order: ['CDS', 'GC content'], rules: [drawnRule], features: [fl1, fl2], ...options
  });
  const drawnKey = ruleRowId(drawnRule);
  const applyToAll = shownByRenamedRow({ scopeDialog: { feat: fl1, color: '#123456', legendName: drawnKey, defaultColorChanges: [] } });
  await applyToAll.renameActions.handleColorScopeChoice('caption');
  assert.deepEqual(applyToAll.committed.map((rules) => rules.map(({ val, color, cap }) => [val, color, cap])),
    [[['^FL[12]$', '#123456', 'Zeta']]], 'Apply to all recolors the rule');
  const popupRename = shownByRenamedRow({ clicked: { svg_id: 'FL1', feat: fl1, legendName: 'Eta', appliedLegendName: drawnKey } });
  await popupRename.renameActions.handleLegendNameCommit();
  await popupRename.renameActions.handleLegendRenameChoice('group');
  assert.deepEqual(popupRename.committed.map((rules) => rules.map(({ val, cap }) => [val, cap])),
    [[['^FL[12]$', 'Eta']]], 'a group rename recaptions the rule');

  // PV-04 (PD-OI-061 amended, OV-62): rows that draw features of one same type
  // ask Merge, Suffix, or Cancel before any rule commit. Any other pair, with
  // or without features, asks Suffix or Cancel only.
  const collide = () => build({
    entries: [{ caption: 'Leu A', color: '#e8b441', featureIds: ['t1'] }, { caption: 'Leu B', color: '#71ee7d', featureIds: ['t2'] }],
    order: ['Leu A', 'Leu B'],
    features: [{ ...trna, legendCaption: 'Leu A' }, { ...trna, id: 't2', svg_id: 't2', legendCaption: 'Leu B' }],
    findLegendRowNamed: (typed) => ({ 'Leu A': 'Leu A', 'Leu B': 'Leu B' })[typed] ?? null
  });
  const merge = collide();
  await merge.renameActions.renameLegendEntry(0, 'Leu B');
  assert.equal(merge.legendRenameDialog.show, true);
  assert.equal(merge.legendRenameDialog.mode, 'target');
  assert.equal(merge.legendRenameDialog.mergeAvailable, true);
  assert.equal(merge.committed.length, 0);
  await merge.renameActions.handleLegendRenameChoice('merge');
  assert.deepEqual(merge.committed.at(-1).map(({ cap, color }) => [cap, color]), [['Leu B', '#71ee7d']]);
  const keepBoth = collide();
  await keepBoth.renameActions.renameLegendEntry(0, 'Leu B');
  await keepBoth.renameActions.handleLegendRenameChoice('keep-both');
  // Keep both keeps the row's color: its features, which no rule colors and which draw tRNA's color, keep the type
  // color value (OV-3806).
  assert.deepEqual(keepBoth.committed.at(-1).map(({ cap, color }) => [cap, color]), [['Leu B', 'palette']]);
  const cancel = collide();
  await cancel.renameActions.renameLegendEntry(0, 'Leu B');
  await cancel.renameActions.handleLegendRenameChoice('cancel');
  assert.equal(cancel.committed.length, 0);
  assert.equal(cancel.legendRenameDialog.show, false);

  // OV-648: the Color Change Scope dialog leaves out a label scope that selects
  // the features the Legend item scope selects (or, for the annotation label,
  // the display label scope), whatever the names: a row key such as
  // `Shared [#112233]` is no label, and a label that repeats a row's name can
  // select other features.
  const scoped = (legendName, { legend, display, annotation }) => {
    const feature = (id, legendCaption) => ({ ...trna, id, svg_id: id, product: 'Shared', legendCaption });
    const others = (ids) => () => ids.map((id) => feature(id, legendName));
    // The row's other features are drawn (`legend`); a label's other features are in another row.
    const elsewhere = [...new Set([...display, ...annotation])].filter((id) => !legend.includes(id));
    const fixture = build({ entries: [{ caption: legendName, color: '#e8b441', featureIds: ['t1'] }], order: [legendName],
      features: [feature(trna.svg_id, legendName), ...legend.map((id) => feature(id, legendName)), ...elsewhere.map((id) => feature(id, 'Elsewhere'))],
      scopeDialog: {}, ruleOverrides: { findFeaturesWithSameDisplayedLabel: others(display),
        findFeaturesWithSameIndividualLabel: others(annotation), getDisplayedFeatureLabel: () => 'Shared',
        findMatchingRegexRule: () => null, countFeaturesMatchingRule: () => 0, findExistingColorForCaption: () => null } });
    return fixture;
  };
  for (const [name, legendName, sets, offered] of [
    ['a keyed row selecting the labeled features', 'Shared [#112233]', { legend: ['t2'], display: ['t2'], annotation: ['t2'] }, [false, false]],
    ['a row named like the label selecting other features', 'Shared', { legend: ['t2'], display: ['t2', 't3'], annotation: ['t2', 't3'] }, [true, false]],
    ['an annotation label selecting other features than both', 'Shared', { legend: ['t2'], display: ['t2'], annotation: ['t2', 't4'] }, [false, true]]
  ]) {
    const fixture = scoped(legendName, sets);
    await fixture.renameActions.requestFeatureColorChange({ ...trna, product: 'Shared', legendCaption: legendName }, '#123456');
    assert.equal(fixture.errorLog.value, null, name);
    assert.deepEqual([fixture.scopeDialog.displayLabelOffered, fixture.scopeDialog.annotationLabelOffered], offered, name);
  }

  // Review r1 (OV-244): a group edit whose rule synthesis Python refuses shows
  // the failure, on the Legend panel rename and on Selected features alike.
  // The row's key (`Leu`) is not its feature type, so the row is not its
  // type's palette row, whose rename writes no rule.
  for (const [name, run] of [
    ['the Legend panel rename', (fixture) => fixture.renameActions.renameLegendEntry(0, 'Leucine')],
    ['Selected features', (fixture) => fixture.renameActions.applyColorToSelectedFeatures([{ ...trna, legendCaption: 'Leu' }], '#123456', 'Leucine')]
  ]) {
    const synthesized = [];
    const fixture = build({ entries: [{ caption: 'Leu', color: '#e8b441', featureIds: ['t1'] }], order: ['Leu'],
      features: [{ ...trna, legendCaption: 'Leu' }],
      ruleOverrides: { groupColorRules: () => async () => {
        synthesized.push(name);
        throw new Error('The rule synthesis could not color the selected features.');
      } } });
    await run(fixture);
    assert.deepEqual(synthesized, [name], `${name} asks Python for its rules`);
    assert.notEqual(fixture.errorLog.value, null, `${name} reports the refused synthesis`);
    assert.deepEqual(fixture.committed, [], `${name} writes no rules`);
  }

  // OV-2189 (Owner 2026-10-29): a popup Legend name on the only feature of a
  // rule row asks Python for its rules, which keep the renamed rule in its
  // place in the table (the old rule colored the feature there), so the row
  // keeps its place at Generate (OV-158).
  {
    const alphaRule = { feat: 'tRNA', qual: 'product', val: '^alpha$', color: '#e63946', cap: 'alpha' };
    const betaRule = { feat: 'tRNA', qual: 'product', val: '^beta$', color: '#2a9d8f', cap: 'beta' };
    // Each rule's row is keyed by its selector (`ruleRowId`) and named by its caption.
    const [alphaKey, betaKey] = [ruleRowId(alphaRule), ruleRowId(betaRule)];
    const alpha = { ...trna, product: 'alpha', qualifiers: { product: ['alpha'] }, legendCaption: alphaKey };
    const beta = { ...trna, id: 't2', svg_id: 't2', product: 'beta', qualifiers: { product: ['beta'] }, start: 101, end: 170, legendCaption: betaKey };
    const fixture = build({ entries: [{ caption: 'alpha', originalCaption: alphaKey, color: '#e63946', featureIds: ['t1'] },
      { caption: 'beta', originalCaption: betaKey, color: '#2a9d8f', featureIds: ['t2'] }],
      order: [alphaKey, betaKey], rules: [alphaRule, betaRule], features: [alpha, beta],
      clicked: { svg_id: 't2', feat: beta, color: '#2a9d8f', legendName: 'gamma', appliedLegendName: betaKey } });
    await fixture.renameActions.handleLegendNameCommit();
    assert.equal(fixture.errorLog.value, null);
    assert.deepEqual(fixture.committed.at(-1).map(({ val, cap, color }) => [val, cap, color]),
      [['^alpha$', 'alpha', '#e63946'], ['^beta$', 'gamma', '#2a9d8f']], 'the renamed rule keeps its place');
    assert.deepEqual(fixture.commitOptions.at(-1).legendPlacement, { name: 'gamma', at: betaKey, replaces: true });
  }

  // A popup Legend name that joins another listed row of the same color is
  // not a row renamed in its place: Python writes the rules as for any group
  // edit (here the feature's hash rule), before the joined row's first rule,
  // so the joined row stays where it is, as live keeps it (review of OV-2192,
  // OV-2193).
  {
    const betaRule = { feat: 'tRNA', qual: 'locus_tag', val: '^T1$', color: '#2a9d8f', cap: 'beta' };
    const deltaRule = { feat: 'tRNA', qual: 'product', val: '^delta$', color: '#e9c46a', cap: 'delta' };
    const alphaRule = { feat: 'tRNA', qual: 'product', val: '^alpha$', color: '#2a9d8f', cap: 'alpha' };
    const [betaKey, deltaKey, alphaKey] = [betaRule, deltaRule, alphaRule].map((rule) => ruleRowId(rule));
    const tagged = { ...trna, product: 'shared', qualifiers: { locus_tag: ['T1'], product: ['shared'] }, legendCaption: betaKey };
    const twin = { ...trna, id: 't2', svg_id: 't2', product: 'shared', qualifiers: { product: ['shared'] }, start: 101, end: 170, legendCaption: 'tRNA' };
    const delta = { ...trna, id: 't3', svg_id: 't3', product: 'delta', qualifiers: { product: ['delta'] }, start: 201, end: 270, legendCaption: deltaKey };
    const alpha = { ...trna, id: 't4', svg_id: 't4', product: 'alpha', qualifiers: { product: ['alpha'] }, start: 301, end: 370, legendCaption: alphaKey };
    const fixture = build({
      entries: [{ caption: 'beta', originalCaption: betaKey, color: '#2a9d8f', featureIds: ['t1'] },
        { caption: 'delta', originalCaption: deltaKey, color: '#e9c46a', featureIds: ['t3'] },
        { caption: 'alpha', originalCaption: alphaKey, color: '#2a9d8f', featureIds: ['t4'] }, { caption: 'tRNA', color: '#e8b441', featureIds: ['t2'] }],
      order: [betaKey, deltaKey, alphaKey, 'tRNA'], rules: [betaRule, deltaRule, alphaRule], features: [tagged, twin, delta, alpha],
      findLegendRowNamed: (typed) => ({ alpha: alphaKey })[typed] ?? null,
      clicked: { svg_id: 't1', feat: tagged, color: '#2a9d8f', legendName: 'alpha', appliedLegendName: betaKey } });
    await fixture.renameActions.handleLegendNameCommit();
    assert.equal(fixture.errorLog.value, null);
    assert.deepEqual(fixture.committed.at(-1).map(({ qual, cap }) => [qual, cap]),
      [['locus_tag', 'beta'], ['product', 'delta'], ['hash', 'alpha'], ['product', 'alpha']], 'the joined rule goes before the joined row');
  }

  // OV-2193 (Owner 2026-10-29): a rename that joins a listed row of the same
  // color through a rule of the same pattern puts the joined rule just before
  // the joined row's first rule, so Generate keeps the joined row in place as
  // the live Legend does: the popup Legend name on the row's only feature
  // (Python's rules), and the Legend editor's rename (the row's rules,
  // re-captioned, then moved by Python). The fixture's rule owner is a
  // stand-in (`reviseColorRulesOver`): this owner only chooses the build and
  // its `joins`; specific-color-actions.test.mjs runs the rule owner's own
  // `reviseColorRules`.
  {
    const tealRule = (val, cap) => ({ feat: 'tRNA', qual: 'product', val, color: '#2a9d8f', cap });
    const deltaRule = { feat: 'tRNA', qual: 'product', val: '^delta$', color: '#e9c46a', cap: 'delta' };
    const feature = (id, product, legendCaption, start) => ({ ...trna, id, svg_id: id, product, qualifiers: { product: [product] },
      start, end: start + 69, legendCaption });
    // A row's key is its rule's selector id; `beta` is the clicked feature's rule's row, `alpha` the joined row.
    const [deltaKey, alphaKey] = [ruleRowId(deltaRule), ruleRowId(tealRule('^alpha$', 'alpha'))];
    const joinRows = (rules, features, legendName = 'alpha') => {
      const betaKey = features[0].legendCaption;
      return build({
        entries: [{ caption: 'beta', originalCaption: betaKey, color: '#2a9d8f', featureIds: features.filter((f) => f.legendCaption === betaKey).map((f) => f.id) },
          { caption: 'delta', originalCaption: deltaKey, color: '#e9c46a', featureIds: ['t3'] },
          { caption: 'alpha', originalCaption: alphaKey, color: '#2a9d8f', featureIds: ['t4'] }],
        order: [betaKey, deltaKey, alphaKey], rules, features, findLegendRowNamed: (typed) => ({ alpha: alphaKey })[typed] ?? null,
        clicked: { svg_id: 't1', feat: features[0], color: '#2a9d8f', legendName, appliedLegendName: betaKey } });
    };
    const only = [feature('t1', 'dup alpha', ruleRowId(tealRule('^dup alpha$', 'beta')), 1), feature('t3', 'delta', deltaKey, 201),
      feature('t4', 'alpha', alphaKey, 301)];
    const popup = joinRows([tealRule('^dup alpha$', 'beta'), deltaRule, tealRule('^alpha$', 'alpha')], only);
    await popup.renameActions.handleLegendNameCommit();
    assert.equal(popup.errorLog.value, null);
    assert.deepEqual(popup.committed.at(-1).map(({ val, cap }) => [val, cap]),
      [['^delta$', 'delta'], ['^dup alpha$', 'alpha'], ['^alpha$', 'alpha']], 'the popup join goes before the joined row');
    // One rule `^dup` draws the beta row of two features.
    const dupKey = ruleRowId(tealRule('^dup', 'beta'));
    const both = [feature('t1', 'dup alpha', dupKey, 1), feature('t2', 'dup beta', dupKey, 101), ...only.slice(1)];
    const editor = joinRows([tealRule('^dup', 'beta'), deltaRule, tealRule('^alpha$', 'alpha')], both);
    await editor.renameActions.renameLegendEntry(0, 'alpha');
    assert.equal(editor.errorLog.value, null);
    assert.deepEqual(editor.committed.at(-1).map(({ val, cap }) => [val, cap]),
      [['^delta$', 'delta'], ['^dup', 'alpha'], ['^alpha$', 'alpha']], 'the Legend editor join goes before the joined row');

    // OV-2194 (Owner 2026-10-29): a popup Legend name on one feature of the
    // row, split off it ("This feature"), takes no placement of its own: the
    // rule owner places it by Python's answer.
    const split = joinRows([tealRule('^dup alpha$', 'beta'), tealRule('^dup beta$', 'beta'), tealRule('^alpha$', 'alpha')], both, 'gamma');
    await split.renameActions.handleLegendNameCommit();
    assert.equal(split.legendRenameDialog.mode, 'scope');
    await split.renameActions.handleLegendRenameChoice('single');
    assert.equal(split.errorLog.value, null);
    assert.deepEqual(split.committed.at(-1).map(({ val, cap }) => [val, cap]),
      [['^dup alpha$', 'gamma'], ['^dup beta$', 'beta'], ['^alpha$', 'alpha']], 'the rule is re-captioned in its place');
    assert.equal(split.commitOptions.at(-1).legendPlacement, null);
  }

  // PD-OI-061 scenario revision 5: the dialog names what Keep both draws (the
  // Legend owner's `keepBothNamesOf`). A row renamed whole keeps its place and
  // its key's records; a feature split off its row is placed right after the
  // target row (D-29).
  const names = [];
  const keepBothNamesOf = (rename) => {
    names.push(rename);
    return { keepBothName: 'Leu B (1)', targetNameAfter: 'Leu B (2)', restores: false };
  };
  const whole = build({ ...{ entries: [{ caption: 'Leu A', color: '#e8b441', featureIds: ['t1'] }, { caption: 'Leu B', color: '#71ee7d', featureIds: ['t2'] }],
    order: ['Leu A', 'Leu B'], features: [{ ...trna, legendCaption: 'Leu A' }, { ...trna, id: 't2', svg_id: 't2', legendCaption: 'Leu B' }] }, keepBothNamesOf,
    findLegendRowNamed: (typed) => ({ 'Leu B': 'Leu B' })[typed] ?? null });
  await whole.renameActions.renameLegendEntry(0, 'Leu B');
  assert.deepEqual(names.at(-1), { name: 'Leu B', renamedKey: 'Leu A', targetKey: 'Leu B', color: '#e8b441', deletedKey: null, rule: null });
  assert.deepEqual([whole.legendRenameDialog.keepBothName, whole.legendRenameDialog.targetNameAfter], ['Leu B (1)', 'Leu B (2)']);
  await whole.renameActions.handleLegendRenameChoice('keep-both');
  assert.deepEqual(whole.committed.at(-1).map(({ cap }) => cap), ['Leu B'], 'the typed name, not the drawn one');
  assert.deepEqual(whole.commitOptions.at(-1).legendPlacement, { name: 'Leu B', at: 'Leu A', replaces: true });
  const leuA2 = { ...trna, id: 't3', svg_id: 't3', legendCaption: 'Leu A' };
  const split = build({ entries: [{ caption: 'Leu A', color: '#e8b441', featureIds: ['t1', 't3'] }, { caption: 'Leu B', color: '#71ee7d', featureIds: ['t2'] }],
    order: ['Leu A', 'Leu B'], features: [{ ...trna, legendCaption: 'Leu A' }, leuA2, { ...trna, id: 't2', svg_id: 't2', legendCaption: 'Leu B' }],
    clicked: { svg_id: 't1', feat: { ...trna, legendCaption: 'Leu A' }, legendName: 'Leu B', appliedLegendName: 'Leu A' }, keepBothNamesOf,
    findLegendRowNamed: (typed) => ({ 'Leu B': 'Leu B' })[typed] ?? null });
  await split.renameActions.handleLegendNameCommit();
  await split.renameActions.handleLegendRenameChoice('single');
  assert.equal(split.legendRenameDialog.mode, 'target');
  assert.deepEqual(names.at(-1), { name: 'Leu B', renamedKey: null, targetKey: 'Leu B', color: '#e8b441', deletedKey: null, rule: null }, 'a split row is named as placed after the target');
  await split.renameActions.handleLegendRenameChoice('keep-both');
  assert.deepEqual(split.commitOptions.at(-1).legendPlacement, { name: 'Leu B', at: 'Leu B' }, 'D-29: right after the target row');
  // A row without features (GC content) is renamed whole, in its place, also now that features its row draws none of
  // split off (D-107): the dialog names it as the renamed row.
  const featurelessWhole = build({ entries: [{ caption: 'Leu B', color: '#71ee7d', featureIds: ['t2'] }, { caption: 'GC content', color: '#a1a1a1' }],
    order: ['Leu B', 'GC content'], features: [{ ...trna, id: 't2', svg_id: 't2', legendCaption: 'Leu B' }], keepBothNamesOf,
    findLegendRowNamed: (typed) => ({ 'Leu B': 'Leu B' })[typed] ?? null });
  await featurelessWhole.renameActions.renameLegendEntry(1, 'Leu B');
  assert.equal(names.at(-1).renamedKey, 'GC content', 'a row without features is renamed whole');

  // Different types, a row without features, and a target without live features
  // offer no Merge; a programmatic Merge is refused like Cancel (OV-62).
  // `source` is the renamed row's index, `target` the caption it takes.
  const gcSkew = (color) => build({
    entries: [{ caption: 'CDS', color: '#54bcf8', featureIds: ['t1'] },
      { caption: 'GC skew (+)', color: '#6dded3' }, { caption: 'GC skew (-)', color }],
    order: ['CDS', 'GC skew (+)', 'GC skew (-)'],
    features: [{ ...trna, type: 'CDS', legendCaption: 'CDS' }],
    findLegendRowNamed: rowsNamed('GC skew (-)')
  });
  const noMerge = {
    differentTypes: { source: 0, target: 'rRNA', make: () => build({
      entries: [{ caption: 'tRNA', color: '#e8b441', featureIds: ['t1'] }, { caption: 'rRNA', color: '#71ee7d', featureIds: ['r1'] }],
      order: ['tRNA', 'rRNA'],
      features: [trna, { ...trna, id: 'r1', svg_id: 'r1', type: 'rRNA' }],
      findLegendRowNamed: rowsNamed('rRNA')
    }) },
    // The colors match: the row still asks, as a silent rename would draw two rows of one caption.
    differentTypesSameColor: { source: 0, target: 'rRNA', make: () => build({
      entries: [{ caption: 'tRNA', color: '#e8b441', featureIds: ['t1'] }, { caption: 'rRNA', color: '#e8b441', featureIds: ['r1'] }],
      order: ['tRNA', 'rRNA'],
      features: [trna, { ...trna, id: 'r1', svg_id: 'r1', type: 'rRNA' }],
      findLegendRowNamed: rowsNamed('rRNA')
    }) },
    featureless: { source: 1, target: 'tRNA', make: () => build({
      entries: [{ caption: 'tRNA', color: '#e8b441', featureIds: ['t1'] }, { caption: 'GC content', color: '#a1a1a1' }],
      order: ['tRNA', 'GC content'],
      features: [trna],
      findLegendRowNamed: rowsNamed('tRNA')
    }) },
    // OV-151 (GUI audit FL-04, PD-OI-061 revision 2): two rows without features
    // on one track, GC skew (+) onto GC skew (-), with other and with equal colors.
    featurelessSameTrack: { source: 1, target: 'GC skew (-)', renamed: true, make: () => gcSkew('#ad72e3') },
    featurelessSameTrackSameColor: { source: 1, target: 'GC skew (-)', renamed: true, make: () => gcSkew('#6dded3') }
  };
  for (const [name, { source, target, renamed, make }] of Object.entries(noMerge)) {
    const refused = make();
    const captions = refused.stateLegendEntries.value.map((entry) => entry.caption);
    await refused.renameActions.renameLegendEntry(source, target);
    assert.equal(refused.legendRenameDialog.show, true, name);
    assert.equal(refused.legendRenameDialog.mergeAvailable, false, name);
    await refused.renameActions.handleLegendRenameChoice('merge');
    assert.equal(refused.legendRenameDialog.show, false, name);
    assert.equal(refused.committed.length, 0, name);
    assert.deepEqual(refused.stateLegendEntries.value.map((entry) => entry.caption), captions, name);
    const keptBoth = make();
    await keptBoth.renameActions.renameLegendEntry(source, target);
    await keptBoth.renameActions.handleLegendRenameChoice('keep-both');
    const keptCaption = keptBoth.committed.length
      ? keptBoth.committed.at(-1)[0].cap : keptBoth.stateLegendEntries.value[source].caption;
    assert.equal(keptCaption, target, `${name}: Keep both keeps the typed name (PD-OI-061 scenario revision 5)`);
    if (!renamed) continue;
    // A row without features renames in the Legend only: no rule commit, one
    // rename that Generate replays, and nothing that reaches the target row.
    // It never wrote rules, so it stays in its caller's History step.
    assert.equal(keptBoth.committed.length, 0, name);
    assert.deepEqual(keptBoth.checkpoints, [], `${name}: no History step of its own`);
    assert.deepEqual(keptBoth.stateLegendEntries.value.map((entry) => entry.caption),
      captions.map((caption, index) => (index === source ? target : caption)), `${name}: the renamed row keeps its place`);
    const plan = compileDirectEditorMutationPlan({
      catalogAdmission: { resultNames: ['a.svg'], renderedTargetsByOverrideKey: new Map(), resultIndexesByRenderedId: new Map(), renderedFeaturesByResult: [new Map()] },
      legendEntries: keptBoth.stateLegendEntries.value,
      originalLegendOrder: keptBoth.originalOrder.value
    });
    const operations = plan.operationsByResult[0];
    assert.deepEqual(operations.legendRenames.map(({ from, to }) => [from, to]), [[captions[source], target]], name);
    // Operations address rows by key; a rename's `to` is a name.
    const touchingTarget = Object.entries(operations).flatMap(([kind, list]) => (Array.isArray(list) ? list : [])
      .filter((operation) => [operation?.caption, operation?.from].includes(target))
      .map((operation) => [kind, operation]));
    assert.deepEqual(touchingTarget, [], `${name}: no operation reaches ${target}`);
  }

  // PD-OI-061 scenario revision 6: rRNA renamed onto "tRNA", a row of another
  // type. In tRNA's swatch, Keep both gives one Legend item, which the Legend
  // owner's naming rule says (`joinsTarget`) and the dialog shows instead of
  // "cannot be merged"; in another swatch the dialog says what it said before.
  // The dialog's Rename choice renames again with the name typed in its field.
  const ontoTrna = (rrnaColor) => build({
    entries: [{ caption: 'tRNA', color: '#e8b441', featureIds: ['t1'] }, { caption: 'rRNA', color: rrnaColor, featureIds: ['r1'] },
      { caption: 'CDS', color: '#54bcf8', featureIds: ['c1'] }],
    order: ['tRNA', 'rRNA', 'CDS'],
    features: [trna, { ...trna, id: 'r1', svg_id: 'r1', type: 'rRNA' }, { ...trna, id: 'c1', svg_id: 'c1', type: 'CDS' }],
    findLegendRowNamed: rowsNamed('tRNA', 'CDS'),
    // The Legend owner's answer for this fixture: one Legend item only onto tRNA in tRNA's swatch.
    keepBothNamesOf: ({ name, color }) => (name === 'tRNA' && color === '#e8b441'
      ? { keepBothName: name, targetNameAfter: null, restores: false, joinsTarget: true }
      : { keepBothName: `${name} (2)`, targetNameAfter: `${name} (1)`, restores: false, joinsTarget: false })
  });
  // A whole-row rename of a type row may commit no rule: the rRNA row's name is
  // then the committed rule's caption or, without one, its Legend caption.
  const rrnaName = (fixture) => (fixture.committed.length
    ? fixture.committed.at(-1).find((rule) => rule.val === 'r1')?.cap : fixture.stateLegendEntries.value[1].caption);
  const oneItem = ontoTrna('#e8b441');
  await oneItem.renameActions.renameLegendEntry(1, 'tRNA');
  assert.equal(oneItem.legendRenameDialog.mode, 'target');
  assert.equal(oneItem.legendRenameDialog.mergeAvailable, false);
  assert.equal(oneItem.legendRenameDialog.joinsTarget, true, 'one swatch: the dialog says the two are one Legend item');
  assert.equal(oneItem.legendRenameDialog.reason, '', 'no "cannot be merged" sentence for one Legend item');
  assert.equal(oneItem.legendRenameDialog.keepBothName, 'tRNA');
  assert.equal(oneItem.legendRenameDialog.renameTo, 'tRNA', 'Another name starts as the typed name');
  await oneItem.renameActions.handleLegendRenameChoice('keep-both');
  assert.equal(oneItem.legendRenameDialog.show, false);
  assert.equal(rrnaName(oneItem), 'tRNA', 'Keep both names the rRNA row "tRNA", unnumbered');
  assert.deepEqual(oneItem.stateLegendEntries.value.map(({ caption, color }) => [caption, color]),
    [['tRNA', '#e8b441'], ['tRNA', '#e8b441'], ['CDS', '#54bcf8']],
    'the target keeps its name and both rows keep one swatch: one name and one swatch, one Legend item');
  const twoItems = ontoTrna('#71ee7d');
  await twoItems.renameActions.renameLegendEntry(1, 'tRNA');
  assert.equal(twoItems.legendRenameDialog.joinsTarget, false);
  assert.match(twoItems.legendRenameDialog.reason, /draws a different feature type, so the two cannot be merged/);
  assert.deepEqual([twoItems.legendRenameDialog.keepBothName, twoItems.legendRenameDialog.targetNameAfter], ['tRNA (2)', 'tRNA (1)']);
  // Rename with a free name: the rename runs again with it and applies (a popup case below checks the scope).
  const renamed = ontoTrna('#e8b441');
  await renamed.renameActions.renameLegendEntry(1, 'tRNA');
  renamed.legendRenameDialog.renameTo = '  rRNA 12S ';
  await renamed.renameActions.handleLegendRenameChoice('rename');
  assert.equal(renamed.legendRenameDialog.show, false, 'a free name applies and closes the dialog');
  assert.equal(rrnaName(renamed), 'rRNA 12S', 'the field\'s name, trimmed');
  assert.deepEqual(renamed.stateLegendEntries.value.map(({ caption }) => caption).filter((caption) => caption !== 'rRNA 12S'),
    ['tRNA', 'CDS'], 'no other row changes');
  assert.deepEqual(renamed.checkpoints, ['Rename legend item'], 'Rename is one History step');
  // Rename onto another taken name: the dialog asks again, for that name.
  const again = ontoTrna('#e8b441');
  await again.renameActions.renameLegendEntry(1, 'tRNA');
  again.legendRenameDialog.renameTo = 'CDS';
  await again.renameActions.handleLegendRenameChoice('rename');
  assert.equal(again.legendRenameDialog.show, true, 'a taken name asks again');
  assert.equal(again.legendRenameDialog.mode, 'target');
  assert.deepEqual([again.legendRenameDialog.newCaption, again.legendRenameDialog.targetKey, again.legendRenameDialog.renameTo],
    ['CDS', 'CDS', 'CDS']);
  assert.equal(again.legendRenameDialog.joinsTarget, false);
  assert.match(again.legendRenameDialog.reason, /^"CDS" already exists and draws a different feature type/);
  assert.equal(again.committed.length, 0, 'nothing changes until a choice applies');
  await again.renameActions.handleLegendRenameChoice('cancel');
  assert.equal(again.legendRenameDialog.show, false);
  assert.equal(again.committed.length, 0, 'Cancel after a Rename that asked again changes nothing');
  // Rename to a name of the renamed row itself (the numbered name the Legend draws for it) is no rename, as in the
  // row's name field: two rRNA rows in two swatches, drawn "rRNA (1)" and "rRNA (2)"; "rRNA (2)" renamed onto
  // "tRNA", then Rename with "rRNA (2)" changes nothing: the dialog closes, no rule, no History step.
  const rrnaRows = { 'rRNA [#71ee7d]': ['rRNA', 'rRNA (1)'], 'rRNA [#aabbcc]': ['rRNA', 'rRNA (2)'] };
  const ownName = build({
    entries: [{ caption: 'tRNA', color: '#e8b441', featureIds: ['t1'] }, { caption: 'rRNA [#71ee7d]', color: '#71ee7d', featureIds: ['r1'] },
      { caption: 'rRNA [#aabbcc]', color: '#aabbcc', featureIds: ['r2'] }],
    order: ['tRNA', 'rRNA [#71ee7d]', 'rRNA [#aabbcc]'],
    features: [trna, { ...trna, id: 'r1', svg_id: 'r1', type: 'rRNA', legendCaption: 'rRNA [#71ee7d]' },
      { ...trna, id: 'r2', svg_id: 'r2', type: 'rRNA', legendCaption: 'rRNA [#aabbcc]' }],
    legendRowIsNamed: (key, typed) => typed === key || (rrnaRows[key] ?? []).includes(typed),
    findLegendRowNamed: (typed) => ({ tRNA: 'tRNA', 'rRNA (1)': 'rRNA [#71ee7d]', 'rRNA (2)': 'rRNA [#aabbcc]' })[typed] ?? null
  });
  const ownNameCaptions = ownName.stateLegendEntries.value.map(({ caption }) => caption);
  await ownName.renameActions.renameLegendEntry(2, 'tRNA');
  assert.deepEqual([ownName.legendRenameDialog.show, ownName.legendRenameDialog.mode], [true, 'target']);
  ownName.legendRenameDialog.renameTo = 'rRNA (2)';
  await ownName.renameActions.handleLegendRenameChoice('rename');
  assert.equal(ownName.legendRenameDialog.show, false, 'a name of the row itself closes the dialog');
  assert.deepEqual([ownName.committed, ownName.checkpoints], [[], []], 'a name of the row itself writes no rule and no History step');
  assert.deepEqual(ownName.stateLegendEntries.value.map(({ caption }) => caption), ownNameCaptions, 'no row is renamed');
  // Rename keeps the scope chosen before: in a feature's popup, "This feature only", then a name that conflicts, then
  // Rename with a free name: only that feature takes the name, the other feature of its row keeps the row's.
  const leuA = { ...trna, legendCaption: 'Leu A' };
  const onlyThis = build({ entries: [{ caption: 'Leu A', color: '#e8b441', featureIds: ['t1', 't3'] }, { caption: 'Leu B', color: '#71ee7d', featureIds: ['t2'] }],
    order: ['Leu A', 'Leu B'], features: [leuA, { ...leuA, id: 't3', svg_id: 't3' }, { ...trna, id: 't2', svg_id: 't2', legendCaption: 'Leu B' }],
    clicked: { svg_id: 't1', feat: leuA, legendName: 'Leu B', appliedLegendName: 'Leu A' }, findLegendRowNamed: rowsNamed('Leu B') });
  await onlyThis.renameActions.handleLegendNameCommit();
  await onlyThis.renameActions.handleLegendRenameChoice('single');
  assert.deepEqual([onlyThis.legendRenameDialog.show, onlyThis.legendRenameDialog.mode], [true, 'target']);
  onlyThis.legendRenameDialog.renameTo = 'Leu C';
  await onlyThis.renameActions.handleLegendRenameChoice('rename');
  assert.equal(onlyThis.legendRenameDialog.show, false, 'a free name applies and closes the dialog');
  assert.equal(onlyThis.committed.length, 1, 'Rename is one rule commit, one History step');
  assert.deepEqual(onlyThis.committed[0].filter(({ cap }) => cap === 'Leu C').map(({ val }) => val), ['^t1@record-1$'],
    '"This feature only" kept: only the clicked feature takes the name');

  // OV-4133 (PD-OI-061): a Legend Name Conflict choice whose rule commit is
  // refused closes the dialog and leaves the rows as before the choice; the
  // refusal shows in the Rule error banner (`errorLog`), never behind the
  // dialog. Keep both onto a type row of another type, and Merge onto a rule
  // row of the same type in another color.
  const nd1 = { id: 'n1', svg_id: 'n1', type: 'CDS', product: 'ND1', qualifiers: { gene: ['ND1'] }, start: 100, end: 900 };
  const refusedCommit = { commitSpecificRules: async () => {
    throw diagnosticError('LEGEND_ROW_CONFLICT', {}, { stage: 'rule-validation', operation: 'evaluateRules' });
  } };
  const betaRule = { feat: 'CDS', qual: 'gene', val: '^ND1$', color: '#e8b441', cap: 'beta' };
  const nd2Rule = { ...betaRule, val: '^ND2$', color: '#123456', cap: 'tRNA' };
  // Each rule's row is keyed by its selector (`ruleRowId`) and named by its caption.
  const [refusedBetaKey, nd2Key] = [ruleRowId(betaRule), ruleRowId(nd2Rule)];
  const refusedChoices = {
    'keep-both': () => build({
      entries: [{ caption: 'tRNA', color: '#123456', featureIds: ['t1'] }, { caption: 'beta', originalCaption: refusedBetaKey, color: '#e8b441', featureIds: ['n1'] }],
      order: ['tRNA', refusedBetaKey], rules: [betaRule], features: [trna, nd1], findLegendRowNamed: rowsNamed('tRNA'), ruleOverrides: refusedCommit
    }),
    merge: () => build({
      entries: [{ caption: 'tRNA', originalCaption: nd2Key, color: '#123456', featureIds: ['n2'] },
        { caption: 'beta', originalCaption: refusedBetaKey, color: '#e8b441', featureIds: ['n1'] }],
      order: [nd2Key, refusedBetaKey], rules: [betaRule, nd2Rule],
      features: [{ ...nd1, id: 'n2', svg_id: 'n2', product: 'ND2', qualifiers: { gene: ['ND2'] }, legendCaption: nd2Key }, { ...nd1, legendCaption: refusedBetaKey }],
      findLegendRowNamed: (typed) => (typed === 'tRNA' ? nd2Key : null), ruleOverrides: refusedCommit
    })
  };
  for (const [choice, make] of Object.entries(refusedChoices)) {
    const refusal = make();
    const rowsBefore = refusal.stateLegendEntries.value.map(({ caption, originalCaption }) => [caption, originalCaption]);
    await refusal.renameActions.renameLegendEntry(1, 'tRNA');
    assert.deepEqual([refusal.legendRenameDialog.show, refusal.legendRenameDialog.mode, refusal.legendRenameDialog.mergeAvailable],
      [true, 'target', choice === 'merge'], `${choice}: the rename asks`);
    await refusal.renameActions.handleLegendRenameChoice(choice);
    assert.equal(refusal.legendRenameDialog.show, false, `${choice}: a refused commit closes the dialog`);
    assert.equal(refusal.legendRenameDialog.pendingRequest, null, `${choice}: no choice stays pending`);
    assert.deepEqual(refusal.stateLegendEntries.value.map(({ caption, originalCaption }) => [caption, originalCaption]), rowsBefore,
      `${choice}: the rows are as before the choice`);
    assert.equal(refusal.errorLog.value?.code, 'LEGEND_ROW_CONFLICT', `${choice}: the refusal shows in the Rule error banner`);
  }

  // PD-OI-061 revision 4 (OV-580 to OV-582): the name of a color rule is a
  // rename target like any other row's, drawn or not, and a pick from the
  // popup's list joins the picked group with its name and its color.
  const specialRule = { feat: 'tRNA', qual: 'product', val: '^NOMATCH$', color: '#ff0000', cap: 'Special' };
  const connectorRule = { feat: 'tRNA', qual: 'product', val: '^NOMATCH2$', color: '#5a5a5a', cap: 'Connector' };
  const cdsRule = { feat: 'CDS', qual: 'product', val: '^NOMATCH3$', color: '#00aa00', cap: 'Tail' };
  // The groups are the rule table's (specific-color-rules.js): one per name
  // and color, with the feature types of its rules. The popup lists those of
  // the clicked feature's type.
  assert.deepEqual(colorRuleLegendGroups({ ...NO_DRAWN_ROWS, rules: [specialRule, connectorRule, cdsRule, { ...specialRule, val: '^NOMATCH4$' },
    { ...cdsRule, feat: 'tRNA' }, { ...cdsRule, cap: '' }] }, []), [
    { name: 'Special', color: '#ff0000', types: ['tRNA'], rowKey: ruleRowId(specialRule) },
    { name: 'Connector', color: '#5a5a5a', types: ['tRNA'], rowKey: ruleRowId(connectorRule) },
    { name: 'Tail', color: '#00aa00', types: ['CDS', 'tRNA'], rowKey: ruleRowId(cdsRule) }
  ]);
  assert.deepEqual(colorRuleJoinableGroups({ ...NO_DRAWN_ROWS, rules: [specialRule, connectorRule, cdsRule] }, 'tRNA').map(({ name }) => name), ['Special', 'Connector'],
    'a rule of another feature type is not offered');
  assert.deepEqual(colorRuleLegendGroups({ ...NO_DRAWN_ROWS, rules: [specialRule, connectorRule, cdsRule] }, ['tRNA']).map(({ name }) => name), ['Special', 'Connector', 'Tail'],
    'a typed name is read against every group, also one of another feature type\'s rules (RV10c R-1, B1)');
  assert.deepEqual(colorRuleJoinableGroups({ ...NO_DRAWN_ROWS, rules: [specialRule, { ...specialRule, color: '#F00' }, { ...specialRule, color: '#0000ff' }] }, 'tRNA'),
    [{ name: 'Special', color: '#ff0000', types: ['tRNA'], rowKey: ruleRowId(specialRule) },
      { name: 'Special', color: '#0000ff', types: ['tRNA'], rowKey: ruleRowId(specialRule) }],
    'one group per name and color');
  const [special, connector] = colorRuleJoinableGroups({ ...NO_DRAWN_ROWS, rules: [specialRule, connectorRule] }, 'tRNA');
  const [tail] = colorRuleJoinableGroups({ ...NO_DRAWN_ROWS, rules: [cdsRule] }, 'CDS');
  // A rule's row is keyed by its selector (`ruleRowId`) and named by its caption.
  const specialKey = ruleRowId(specialRule);
  const t1 = { ...trna, legendCaption: 'tRNA' };
  const t2 = { ...trna, id: 't2', svg_id: 't2', legendCaption: specialKey };
  const t3 = { ...trna, id: 't3', svg_id: 't3', legendCaption: 'tRNA' };
  const ruleRows = (options = {}) => build({
    entries: [{ caption: 'tRNA', color: '#e8b441', featureIds: ['t1'] }, { caption: 'Special', originalCaption: specialKey, color: '#ff0000', featureIds: ['t2'] }],
    order: ['tRNA', specialKey],
    rules: [specialRule, connectorRule, cdsRule],
    features: [t1, t2],
    clicked: { svg_id: 't1', feat: t1, legendName: 'tRNA', appliedLegendName: 'tRNA' },
    findLegendRowNamed: (typed) => ({ tRNA: 'tRNA', Special: specialKey })[typed] ?? null,
    ...options
  });
  // A feature's own rule names its instance (`^<id>@record-1$`); read it by the feature's id.
  const ownId = (val) => /^\^(.*)@record-1\$$/.exec(val)?.[1] ?? val;
  const committedFor = (fixture, ...ids) => (fixture.committed.at(-1) || []).filter(({ val }) => ids.includes(ownId(val)))
    .map(({ val, cap, color }) => [ownId(val), cap, color]);

  // A typed rename onto a rule's listed row asks; Merge adopts its color.
  const ruleOwned = ruleRows();
  await ruleOwned.renameActions.renameLegendEntry(0, 'Special');
  assert.equal(ruleOwned.legendRenameDialog.show, true, 'a rename onto a color rule\'s row asks');
  assert.deepEqual([ruleOwned.legendRenameDialog.mode, ruleOwned.legendRenameDialog.mergeAvailable, ruleOwned.legendRenameDialog.reason],
    ['target', true, '"Special" already exists with another color.']);
  assert.equal(ruleOwned.committed.length, 0);
  await ruleOwned.renameActions.handleLegendRenameChoice('merge');
  assert.deepEqual(committedFor(ruleOwned, 't1'), [['t1', 'Special', '#ff0000']]);
  // A typed rename onto the name of a rule that draws no row asks too, from
  // the Legend editor and from the popup's field. Keep both of the tRNA row
  // (its type's palette row) renamed whole names the row only (OV-244 (c)),
  // also from the popup on the row's only feature: the rename takes the whole
  // row, so it writes no rule there either.
  for (const [typed, keptRule, keptName] of [
    [(fixture) => fixture.renameActions.renameLegendEntry(0, 'Connector'), [], 'Connector'],
    [(fixture) => fixture.renameActions.handleLegendNameCommit(), [], 'Connector']
  ]) {
    const asked = ruleRows({ clicked: { svg_id: 't1', feat: t1, legendName: 'Connector', appliedLegendName: 'tRNA' } });
    await typed(asked);
    assert.equal(asked.legendRenameDialog.show, true, 'a rename onto the name of a rule without a row asks');
    assert.deepEqual([asked.legendRenameDialog.mode, asked.legendRenameDialog.mergeAvailable, asked.legendRenameDialog.targetCaption,
      asked.legendRenameDialog.targetColor, asked.legendRenameDialog.keepBothName], ['target', true, 'Connector', '#5a5a5a', 'Connector']);
    assert.equal(asked.legendRenameDialog.reason, '"Connector" is the name of a color rule with another color.',
      'OV-586: the dialog says the name is a color rule\'s, not a Legend item\'s');
    assert.equal(asked.committed.length, 0);
    await asked.renameActions.handleLegendRenameChoice('merge');
    assert.deepEqual(committedFor(asked, 't1'), [['t1', 'Connector', '#5a5a5a']]);
    const kept = ruleRows({ clicked: { svg_id: 't1', feat: t1, legendName: 'Connector', appliedLegendName: 'tRNA' } });
    await typed(kept);
    await kept.renameActions.handleLegendRenameChoice('keep-both');
    assert.deepEqual(committedFor(kept, 't1'), keptRule);
    assert.equal(kept.stateLegendEntries.value[0].caption, keptName);
  }
  // The name of a rule of another feature type offers no Merge.
  const otherType = ruleRows();
  await otherType.renameActions.renameLegendEntry(0, 'Tail');
  assert.deepEqual([otherType.legendRenameDialog.show, otherType.legendRenameDialog.mergeAvailable], [true, false]);
  assert.equal(otherType.legendRenameDialog.reason, '"Tail" is the name of a color rule with another color.');
  await otherType.renameActions.handleLegendRenameChoice('merge');
  assert.equal(otherType.committed.length, 0, 'a Merge that is not offered is refused');
  // OV-649 (Owner, Q-01 a): in the renamed row's own color the reason is the
  // feature type, not the color.
  const sameColorOtherType = ruleRows({ rules: [specialRule, connectorRule, { ...cdsRule, color: '#e8b441' }] });
  await sameColorOtherType.renameActions.renameLegendEntry(0, 'Tail');
  assert.deepEqual([sameColorOtherType.legendRenameDialog.show, sameColorOtherType.legendRenameDialog.mergeAvailable,
    sameColorOtherType.legendRenameDialog.reason], [true, false, '"Tail" is the name of a color rule for another feature type.']);

  // A pick joins the group without the conflict dialog: a group that draws a
  // row, and one that draws none.
  for (const [group, expected] of [[special, ['t1', 'Special', '#ff0000']], [connector, ['t1', 'Connector', '#5a5a5a']]]) {
    const picked = ruleRows();
    await picked.renameActions.joinLegendGroup(group);
    assert.notEqual(picked.legendRenameDialog.show, true, `a pick of ${group.name} asks nothing`);
    assert.deepEqual(committedFor(picked, 't1'), [expected]);
  }
  // The pick carries its group: the color is the picked group's, not the first
  // rule's of that name.
  const twins = [{ ...connectorRule, cap: 'Twin', color: '#111111' }, { ...connectorRule, cap: 'Twin', color: '#222222' }];
  const twinPick = ruleRows({ rules: twins });
  await twinPick.renameActions.joinLegendGroup(colorRuleJoinableGroups({ ...NO_DRAWN_ROWS, rules: twins }, 'tRNA')[1]);
  assert.deepEqual(committedFor(twinPick, 't1'), [['t1', 'Twin', '#222222']]);
  // OV-4764 (P4 Q1-D2, D-106): after the Load of a Session that names a rule's row, the rule carries the name and the
  // row's entry is keyed by the row's id; the list names the group by the name the row shows, and a pick lands in
  // that row: the committed rule is of the row's group (one name and one color, keyed by the row's id).
  const shownRule = { ...specialRule, cap: 'Shown' };
  const loadedNamed = ruleRows({
    rules: [shownRule, connectorRule, cdsRule],
    entries: [{ caption: 'tRNA', color: '#e8b441', featureIds: ['t1'] }, { caption: specialKey, originalCaption: specialKey, color: '#ff0000', featureIds: ['t2'] }],
    findLegendRowNamed: (typed) => ({ tRNA: 'tRNA', Shown: specialKey })[typed] ?? null
  });
  const [shown] = colorRuleJoinableGroups({ ...NO_DRAWN_ROWS, rules: [shownRule, connectorRule, cdsRule] }, 'tRNA');
  assert.deepEqual([shown.name, shown.color, shown.rowKey], ['Shown', '#ff0000', specialKey], 'the list names the row\'s group by its shown name');
  await loadedNamed.renameActions.joinLegendGroup(shown);
  assert.notEqual(loadedNamed.legendRenameDialog.show, true, 'the pick asks nothing');
  assert.deepEqual(committedFor(loadedNamed, 't1'), [['t1', 'Shown', '#ff0000']]);
  // One name and one color are one Legend row: the row's rule stays as it was and the feature's rule joins its group.
  const pickedRules = loadedNamed.committed.at(-1);
  assert.ok(pickedRules.some((rule) => ruleRowId(rule) === specialKey && rule.cap === 'Shown' && rule.color === '#ff0000'), 'the row\'s rule stays');
  assert.deepEqual(colorRuleLegendGroups({ ...NO_DRAWN_ROWS, rules: pickedRules }, ['tRNA'])
    .filter(({ name }) => name === 'Shown').map(({ name, color }) => [name, color]),
  [['Shown', '#ff0000']], 'the picked feature is drawn in the row the list named, not a row of its own');
  // A typed name that two groups carry is the group in the renamed row's
  // color (one name and one color share a Legend row), not the first group of
  // the name: nothing to ask. In a third color it asks, with the first group.
  const twinTyped = ruleRows({
    rules: twins, entries: [{ caption: 'tRNA', color: '#222222', featureIds: ['t1'] }], order: ['tRNA'], features: [t1]
  });
  await twinTyped.renameActions.renameLegendEntry(0, 'Twin');
  assert.notEqual(twinTyped.legendRenameDialog.show, true, 'the typed name and the row\'s color are a group\'s: nothing to ask');
  // OV-244: the row's features are a group; Python writes the exact product rule that colors only them.
  assert.deepEqual(committedFor(twinTyped, '^tRNA-Leu$'), [['^tRNA-Leu$', 'Twin', '#222222']]);
  const twinAsked = ruleRows({ rules: twins });
  await twinAsked.renameActions.renameLegendEntry(0, 'Twin');
  assert.deepEqual([twinAsked.legendRenameDialog.show, twinAsked.legendRenameDialog.targetColor, twinAsked.legendRenameDialog.reason],
    [true, '#111111', '"Twin" is the name of a color rule with another color.'], 'in another color the first group of the name is the target');
  // Other features share the feature's row: the scope question stays, and
  // neither answer is followed by the conflict dialog.
  for (const [scope, ids] of [['single', ['t1']], ['group', ['t1', 't3']]]) {
    const shared = ruleRows({ features: [t1, t2, t3] });
    await shared.renameActions.joinLegendGroup(special);
    assert.deepEqual([shared.legendRenameDialog.show, shared.legendRenameDialog.mode, shared.legendRenameDialog.siblingCount],
      [true, 'scope', 1]);
    assert.equal(shared.committed.length, 0);
    await shared.renameActions.handleLegendRenameChoice(scope);
    assert.equal(shared.legendRenameDialog.show, false, `${scope}: no conflict dialog`);
    assert.deepEqual(committedFor(shared, 't1', 't3'), ids.map((id) => [id, 'Special', '#ff0000']));
  }
  // Where Merge is not allowed the pick asks as a typed rename does: a group
  // of another feature type, and a group whose row is deleted (OV-285).
  const pickedOtherType = ruleRows();
  await pickedOtherType.renameActions.joinLegendGroup(tail);
  assert.deepEqual([pickedOtherType.legendRenameDialog.show, pickedOtherType.legendRenameDialog.mode,
    pickedOtherType.legendRenameDialog.mergeAvailable], [true, 'target', false]);
  assert.equal(pickedOtherType.committed.length, 0);
  // D-07: a rule for every feature type (`*`) is a rule for each type, so the
  // popup lists its group for any feature. A pick joins every group the list
  // offers: a group of `*` rules only, a group with rules of several types,
  // and a group whose row draws only features of another type.
  const everyRule = { feat: '*', qual: 'note', val: '^NOMATCH5$', color: '#123456', cap: 'Everything' };
  const mixedRules = [{ ...cdsRule, cap: 'Mixed' }, { ...cdsRule, cap: 'Mixed', feat: 'tRNA', val: '^NOMATCH6$' }];
  assert.deepEqual(colorRuleJoinableGroups({ ...NO_DRAWN_ROWS, rules: [everyRule, cdsRule, ...mixedRules] }, 'tRNA').map(({ name, types }) => [name, types]),
    [['Everything', ['*']], ['Mixed', ['CDS', 'tRNA']]], 'the list offers the group of a rule for every type');
  const mixedKey = ruleRowId(mixedRules[0]);
  const c1 = { id: 'c1', svg_id: 'c1', type: 'CDS', product: 'p', qualifiers: { product: ['p'] }, start: 100, end: 190, legendCaption: mixedKey };
  // OV-244: where t1 is the only tRNA, Python writes the exact product rule that colors only it.
  for (const [rules, name, color, options, ruleValue = 't1'] of [
    [[everyRule], 'Everything', '#123456', {}],
    [mixedRules, 'Mixed', '#00aa00', {}],
    [mixedRules, 'Mixed', '#00aa00', {
      entries: [{ caption: 'tRNA', color: '#e8b441', featureIds: ['t1'] }, { caption: 'Mixed', originalCaption: mixedKey, color: '#00aa00', featureIds: ['c1'] }],
      order: ['tRNA', mixedKey], features: [t1, c1]
    }, '^tRNA-Leu$']
  ]) {
    const picked = ruleRows({ rules, ...options });
    await picked.renameActions.joinLegendGroup(colorRuleJoinableGroups({ ...NO_DRAWN_ROWS, rules: rules }, 'tRNA')[0]);
    assert.notEqual(picked.legendRenameDialog.show, true, `a pick of ${name} asks nothing`);
    assert.deepEqual(committedFor(picked, ruleValue), [[ruleValue, name, color]]);
    // A typed rename keeps the Merge rule of rows of one same feature type.
    const typed = ruleRows({ rules, ...options });
    await typed.renameActions.renameLegendEntry(0, name);
    assert.deepEqual([typed.legendRenameDialog.show, typed.legendRenameDialog.mergeAvailable], [true, false],
      `a typed rename onto ${name} offers no Merge`);
  }
  // D-11 (OV-587): the two results above are told apart by where the name
  // comes from, so the Legend name field suggests no group: a group's name is
  // a typed rename only when the user types it, and the list under the field
  // is the only place that offers a group.
  const template = await readFile(join(repoRoot, 'gbdraw', 'web', 'index.html'), 'utf8');
  const nameField = template.match(/<input\b[^>]*aria-label="t\('Feature legend name'\)"[^>]*>/)?.[0] || '';
  assert.match(nameField, /@change="settleCommittedField\(\$event\.target, handleLegendNameCommit\(\)\)"/, 'the popup has its Legend name field');
  assert.doesNotMatch(nameField, /\blist=/, 'the Legend name field suggests no group');
  assert.doesNotMatch(template, /<datalist\b[^>]*legend-name/);
  const pickedDeleted = ruleRows({
    entries: [{ caption: 'tRNA', color: '#e8b441', featureIds: ['t1'] }],
    deleted: [{ caption: 'Special', originalCaption: specialKey, color: '#ff0000', featureIds: ['t2'] }]
  });
  await pickedDeleted.renameActions.joinLegendGroup(special);
  assert.deepEqual([pickedDeleted.legendRenameDialog.show, pickedDeleted.legendRenameDialog.mode,
    pickedDeleted.legendRenameDialog.deletedTargetKey], [true, 'target', specialKey]);
  assert.equal(pickedDeleted.committed.length, 0);
  pickedDeleted.stateLegendEntries.value = [...pickedDeleted.stateLegendEntries.value, ...pickedDeleted.deleted.splice(0)];
  await pickedDeleted.renameActions.handleLegendRenameChoice('merge');
  assert.deepEqual(committedFor(pickedDeleted, 't1'), [['t1', 'Special', '#ff0000']]);

  // D-99 (RV10 F2, scenario S7): the popup's list is built before the rule matches are prepared (the rules were just
  // written; the automatic rerender runs), and the pick commits after `runWithRuleMatches` prepared them. The pick
  // carries the group's identity (its name and color); the commit finds that group in its own context and joins the
  // row Python draws for it then, not the row the list read before the matches (`rule:["tRNA",...]`). X: a tRNA rule
  // and a CDS rule of one name and color; the CDS feature comes first, so Python draws the CDS rule's row and merges
  // the tRNA rule's row into it. The same holds for a pick that waits in the scope dialog across the preparation.
  {
    const window = globalThis.window;
    globalThis.window = { Vue: { computed: (get) => ({ get value() { return get(); } }), isRef: () => false } };
    const { createFeatureChoiceReaders } = await import(pathToFileURL(join(tempDir, 'app', 'shown-drawing-settings.js')));
    globalThis.window = window;
    const { displayedLegendRowContext } = await import(pathToFileURL(join(tempDir, 'services', 'feature-visibility.js')));
    const ruleA = { feat: 'tRNA', qual: 'product', val: '^A$', color: '#ff0000', cap: 'X' };
    const ruleB = { feat: 'CDS', qual: 'product', val: '^B$', color: '#ff0000', cap: 'X' };
    const [aKey, bKey] = [ruleRowId(ruleA), ruleRowId(ruleB)];
    const fA = { ...trna, id: 'a', svg_id: 'a', product: 'A', qualifiers: { product: ['A'] }, legendCaption: aKey };
    const t1 = { ...trna, legendCaption: 'tRNA' };
    const t3 = { ...trna, id: 't3', svg_id: 't3', legendCaption: 'tRNA' };
    const xRows = (features) => build({
      entries: [{ caption: 'X', originalCaption: bKey, color: '#ff0000', featureIds: ['b', 'a'] },
        { caption: 'tRNA', color: '#e8b441', featureIds: features.slice(2).map(({ id }) => id) }],
      order: [bKey, aKey, 'tRNA'], merged: { [aKey]: bKey }, rules: [ruleA, ruleB], features, productionRules: true,
      clicked: { svg_id: 't1', feat: t1, legendName: 'tRNA', appliedLegendName: 'tRNA' },
      findLegendRowNamed: (typed) => ({ tRNA: 'tRNA', X: bKey })[typed] ?? null, appliedPaletteColors: { tRNA: '#e8b441', CDS: '#54bcf8' }
    });
    /** The popup's list as the page builds it, and the groups' rows the context gives now. */
    const listOf = (fixture) => createFeatureChoiceReaders({ state: fixture.state, shownLegendName: (key) => key }).popupLegendGroups.value;
    const rowsNow = (fixture) => colorRuleJoinableGroups(displayedLegendRowContext(fixture.state, fixture.state.activeDrawing()), 'tRNA')
      .map(({ name, rowKey }) => [name, rowKey]);
    for (const [label, features, scope, copy] of [
      ['a pick', [cds('b', 'B', bKey), fA, t1], null, { feat: 'tRNA', qual: 'product', val: '^tRNA-Leu$', color: '#ff0000', cap: 'X' }],
      ['a pick that waits in the scope dialog', [cds('b', 'B', bKey), fA, t1, t3], 'single', { feat: 'tRNA', qual: 'hash', val: '^t1@record-1$', color: '#ff0000', cap: 'X' }]
    ]) {
      const fixture = xRows(features);
      const listed = listOf(fixture);
      assert.deepEqual(rowsNow(fixture), [['X', aKey]], `${label}: before the matches are prepared the group reads the tRNA rule's row`);
      assert.deepEqual(listed.map(({ group }) => group), [{ name: 'X', color: '#ff0000' }], `${label}: the list holds the group's identity, no row key`);
      await fixture.renameActions.joinLegendGroup(listed[0].group);
      assert.equal(fixture.legendRenameDialog.show, scope !== null, `${label}: the dialog`);
      if (scope) await fixture.renameActions.handleLegendRenameChoice(scope);
      assert.deepEqual(rowsNow(fixture), [['X', bKey]], `${label}: once prepared, the group's row is the CDS rule's, the row Python draws`);
      // The pick joins that row, which keeps its place (OV-2193): its rule is written just before the row's first rule.
      assert.deepEqual(fixture.committed, [[ruleA, copy, ruleB]], `${label}: the pick joins the row Python draws for X`);
    }
    // A picked group gone by the commit (no group of that name and color now) is the name the pick wrote, read as a
    // typed name: the same question as typing X.
    const gone = xRows([cds('b', 'B', bKey), fA, t1]);
    await gone.renameActions.joinLegendGroup({ name: 'X', color: '#00ff00' });
    const typedX = xRows([cds('b', 'B', bKey), fA, t1]);
    typedX.state.clickedFeature.value.legendName = 'X';
    await typedX.renameActions.handleLegendNameCommit();
    assert.equal(gone.legendRenameDialog.show, true, 'a pick of a group gone asks as a typed name does');
    const asked = ({ legendRenameDialog: { mode, targetKey, targetCaption, targetColor, mergeAvailable } }) => [mode, targetKey, targetCaption, targetColor, mergeAvailable];
    assert.deepEqual(asked(gone), asked(typedX), 'a pick of a group gone is the typed name it wrote');
    assert.deepEqual([gone.committed, typedX.committed], [[], []]);
  }

  // RV10b N1: a pick from the popup's list, for a feature the Result does not draw (a hidden feature, R-5) of a type no
  // drawn feature has, joins the group the list offered it with no dialog (D-98). The list derives the groups with
  // the clicked feature's type, which adds that type to the drawn types (a `*` rule of the type color value has a
  // group in the type's color); the commit finds the picked group among the groups derived with the same type.
  // In the CDS color the group draws the CDS row, which the pick joins: its rule goes before the row's first rule
  // (OV-2193). In its own color the group draws no row: the rule is added after the group's rules, and the rename is
  // no rename of the rRNA type's row alone (the groups of the row's type hold the picked group).
  // Ribo: a `*` rule of the type color value; the CDS feature b is drawn in its row, the rRNA feature r1 is hidden.
  {
    const window = globalThis.window;
    globalThis.window = { Vue: { computed: (get) => ({ get value() { return get(); } }), isRef: () => false } };
    const { createFeatureChoiceReaders } = await import(pathToFileURL(join(tempDir, 'app', 'shown-drawing-settings.js')));
    globalThis.window = window;
    const ribo = { feat: '*', qual: 'product', val: '^B$', color: TYPE_COLOR_VALUE, cap: 'Ribo' };
    const riboCds = ruleRowId(ribo, 'CDS');
    const b = cds('b', 'B', riboCds);
    const r1 = { id: 'r1', svg_id: 'r1', type: 'rRNA', product: 's-rRNA', qualifiers: { product: ['s-rRNA'] }, start: 300, end: 900, legendCaption: 'rRNA' };
    const joined = { feat: 'rRNA', qual: 'product', val: '^s-rRNA$', color: TYPE_COLOR_VALUE, cap: 'Ribo' };
    for (const [label, palette, listed, rules] of [
      ['rRNA in the CDS color', { CDS: '#54bcf8', rRNA: '#54bcf8', tRNA: '#e8b441' }, [['Ribo', '#54bcf8']], [joined, ribo]],
      ['rRNA in its own color', { CDS: '#54bcf8', rRNA: '#71ee7d', tRNA: '#e8b441' }, [['Ribo', '#71ee7d']], [ribo, joined]]
    ]) {
      const fixture = build({
        entries: [{ caption: 'Ribo', originalCaption: riboCds, color: '#54bcf8', featureIds: ['b'] }],
        order: [riboCds], rules: [ribo], features: [b, r1], productionRules: true,
        clicked: { svg_id: 'r1', feat: r1, legendName: 'rRNA', appliedLegendName: 'rRNA' },
        findLegendRowNamed: (typed) => ({ Ribo: riboCds })[typed] ?? null, appliedPaletteColors: palette,
        displayedResultMetadata: { renderedFeatureIdentities: { renderedIds: new Set(['b']) } }
      });
      const list = createFeatureChoiceReaders({ state: fixture.state, shownLegendName: (key) => key }).popupLegendGroups.value;
      assert.deepEqual(list.map(({ group: { name, color } }) => [name, color]), listed, `${label}: the list for the hidden rRNA feature`);
      await fixture.renameActions.joinLegendGroup(list[0].group);
      assert.equal(fixture.legendRenameDialog.show === true, false, `${label}: a pick from the list asks nothing`);
      assert.deepEqual(fixture.committed, [rules], `${label}: the pick joins the listed group`);
    }
  }

  // RV10c B1 and R-1: the groups a typed name is read against (the typed-name lookup and the palette-row test) are the
  // groups of the drawn types plus the renamed feature's type, all of them, not only those that take that type; the
  // popup's list and a pick's commit keep those that take it.
  // B1: a typed name on a hidden feature of a type no drawn feature has finds the group in that type's color that the
  // popup lists for it, as the same name typed on that feature drawn does: Ribo (a `*` rule of the type color value)
  // in the rRNA color joins with no dialog.
  {
    const ribo = { feat: '*', qual: 'product', val: '^B$', color: TYPE_COLOR_VALUE, cap: 'Ribo' };
    const r1 = { id: 'r1', svg_id: 'r1', type: 'rRNA', product: 's-rRNA', qualifiers: { product: ['s-rRNA'] }, start: 300, end: 900, legendCaption: 'rRNA' };
    const joined = { feat: 'rRNA', qual: 'product', val: '^s-rRNA$', color: TYPE_COLOR_VALUE, cap: 'Ribo' };
    for (const [label, drawn] of [['the hidden rRNA feature', false], ['the drawn rRNA feature', true]]) {
      const fixture = build({
        entries: [{ caption: 'CDS', color: '#54bcf8', featureIds: ['c'] }, ...(drawn ? [{ caption: 'rRNA', color: '#71ee7d', featureIds: ['r1'] }] : [])],
        order: ['CDS', ...(drawn ? ['rRNA'] : [])], rules: [ribo], features: [cds('c', 'C', 'CDS'), r1], productionRules: true,
        clicked: { svg_id: 'r1', feat: r1, legendName: 'rRNA', appliedLegendName: 'rRNA' },
        findLegendRowNamed: (typed) => ({ CDS: 'CDS', ...(drawn ? { rRNA: 'rRNA' } : {}) })[typed] ?? null,
        appliedPaletteColors: { CDS: '#54bcf8', rRNA: '#71ee7d', tRNA: '#e8b441' },
        displayedResultMetadata: { renderedFeatureIdentities: { renderedIds: new Set(drawn ? ['c', 'r1'] : ['c']) } }
      });
      fixture.state.clickedFeature.value.legendName = 'Ribo';
      await fixture.renameActions.handleLegendNameCommit();
      assert.equal(fixture.legendRenameDialog.show === true, false, `B1, ${label}: the typed name of the group in the rRNA color asks nothing`);
      assert.deepEqual(fixture.committed, [[ribo, joined]], `B1, ${label}: the typed name joins Ribo in the rRNA color`);
    }
  }
  // OV-4831 (D-107): a plain typed name in the popup of a feature its Legend row does not draw (hidden, or of a type
  // not selected: the Result draws no rRNA row) is kept, by the rule the same popup writes for a hidden feature of a
  // drawn type: the feature splits off its row into a row of the name, in one History step (the rule commit). It was
  // dropped with no message: the rename took the undrawn type row "whole" and named no listed row. Controls: r1 drawn
  // alone in its row names the row (one checkpoint step, no rule); r1 hidden beside a drawn r2 writes the same rule.
  {
    const r1 = { id: 'r1', svg_id: 'r1', type: 'rRNA', product: 's-rRNA', qualifiers: { product: ['s-rRNA'] }, start: 300, end: 900, legendCaption: 'rRNA' };
    const r2 = { ...r1, id: 'r2', svg_id: 'r2', product: 'l-rRNA', qualifiers: { product: ['l-rRNA'] }, start: 1000, end: 1600 };
    const fooRule = { feat: 'rRNA', qual: 'product', val: '^s-rRNA$', color: TYPE_COLOR_VALUE, cap: 'Foo' };
    /** @param {string} label @param {readonly object[]} members @param {readonly string[]} drawnIds @param {string} [typed] */
    const typedFoo = async (label, members, drawnIds, typed = 'Foo') => {
      const drawnRrna = members.filter(({ id }) => drawnIds.includes(id)).map(({ id }) => id);
      const fixture = build({
        entries: [{ caption: 'CDS', color: '#54bcf8', featureIds: ['c'] }, ...(drawnRrna.length ? [{ caption: 'rRNA', color: '#71ee7d', featureIds: drawnRrna }] : [])],
        order: ['CDS', ...(drawnRrna.length ? ['rRNA'] : [])], features: [cds('c', 'C', 'CDS'), ...members], productionRules: true,
        clicked: { svg_id: 'r1', feat: r1, legendName: 'rRNA', appliedLegendName: 'rRNA' },
        findLegendRowNamed: (typed) => ({ CDS: 'CDS', ...(drawnRrna.length ? { rRNA: 'rRNA' } : {}) })[typed] ?? null,
        appliedPaletteColors: { CDS: '#54bcf8', rRNA: '#71ee7d', tRNA: '#e8b441' },
        displayedResultMetadata: { renderedFeatureIdentities: { renderedIds: new Set(['c', ...drawnRrna]) } }, drawnIds: ['c', ...drawnRrna]
      });
      fixture.state.clickedFeature.value.legendName = typed;
      await fixture.renameActions.handleLegendNameCommit();
      if (typed !== 'Foo') return fixture;
      assert.equal(fixture.legendRenameDialog.show === true, false, `OV-4831, ${label}: a name no row or group has asks nothing`);
      assert.equal(fixture.errorLog.value, null, `OV-4831, ${label}: no error`);
      return fixture;
    };
    for (const [label, members] of [['r1 hidden, no drawn rRNA', [r1]], ['r1 and r2 hidden, no drawn rRNA', [r1, r2]]]) {
      const fixture = await typedFoo(label, members, []);
      assert.deepEqual([fixture.committed, fixture.checkpoints], [[[fooRule]], []],
        `OV-4831, ${label}: the name is kept by the feature's rule, one History step (the rule commit)`);
      assert.deepEqual(fixture.stateLegendEntries.value.map(({ caption }) => caption), ['CDS'], `OV-4831, ${label}: no listed row is renamed`);
    }
    const besideDrawn = await typedFoo('r1 hidden beside a drawn r2', [r1, r2], ['r2']);
    assert.deepEqual([besideDrawn.committed, besideDrawn.checkpoints], [[[fooRule]], []], 'OV-4831 control: r1 hidden beside a drawn r2 writes the same rule');
    assert.deepEqual(besideDrawn.stateLegendEntries.value.map(({ caption }) => caption), ['CDS', 'rRNA'], 'OV-4831 control: the drawn rRNA row keeps its name');
    const alone = await typedFoo('r1 drawn alone', [r1], ['r1']);
    assert.deepEqual([alone.committed, alone.checkpoints], [[], ['Rename legend item']], 'OV-4831 control: r1 drawn alone names its row, one step, no rule');
    assert.deepEqual(alone.stateLegendEntries.value.map(({ caption }) => caption), ['CDS', 'Foo'], 'OV-4831 control: the rRNA row is named Foo');
    // Keep both (the third caller of the whole-row test): the hidden r1 typed "CDS", a listed row of another color and
    // type, asks with no Merge; Keep both splits r1 off by a rule of the typed name, placed right after the CDS row (D-29).
    const keptBoth = await typedFoo('r1 hidden, Keep both onto CDS', [r1], [], 'CDS');
    assert.deepEqual([keptBoth.legendRenameDialog.mode, keptBoth.legendRenameDialog.mergeAvailable], ['target', false], 'OV-4831, Keep both: the CDS row asks, with no Merge');
    await keptBoth.renameActions.handleLegendRenameChoice('keep-both');
    assert.deepEqual(keptBoth.committed, [[{ ...fooRule, cap: 'CDS' }]], 'OV-4831, Keep both: r1 is kept by its rule of the typed name');
    assert.deepEqual(keptBoth.commitOptions.at(-1).legendPlacement, { name: 'CDS', at: 'CDS' }, 'OV-4831, Keep both: right after the CDS row');
  }
  // R-1: a drawn CDS type row (a palette row of one feature) renamed X, the name of a tRNA rule in the CDS color that
  // takes no feature: the dialog asks (a color rule for another feature type), and Keep both moves the feature into the
  // group X in the CDS color by a rule, as a typed name of a group of the row's color does, from the popup and from the
  // Legend tab alike. Control: with the rule for CDS no dialog asks and the same rule is written.
  {
    const c1 = cds('c1', 'C', 'CDS');
    const written = { feat: 'CDS', qual: 'product', val: '^C$', color: TYPE_COLOR_VALUE, cap: 'X' };
    const cdsRow = (rule) => build({
      entries: [{ caption: 'CDS', color: '#54bcf8', featureIds: ['c1'] }], order: ['CDS'], rules: [rule], features: [c1], productionRules: true,
      clicked: { svg_id: 'c1', feat: c1, legendName: 'CDS', appliedLegendName: 'CDS' },
      findLegendRowNamed: (typed) => ({ CDS: 'CDS' })[typed] ?? null, appliedPaletteColors: { CDS: '#54bcf8', tRNA: '#e8b441' },
      displayedResultMetadata: { renderedFeatureIdentities: { renderedIds: new Set(['c1']) } }
    });
    const typedX = async (fixture) => { fixture.state.clickedFeature.value.legendName = 'X'; await fixture.renameActions.handleLegendNameCommit(); };
    const xRule = { feat: 'tRNA', qual: 'product', val: '^NOMATCH$', color: '#54bcf8', cap: 'X' };
    for (const [label, rename] of [['the popup', typedX], ['the Legend tab', (fixture) => fixture.renameActions.renameLegendEntry(0, 'X')]]) {
      const fixture = cdsRow(xRule);
      await rename(fixture);
      const { show, mode, mergeAvailable } = fixture.legendRenameDialog;
      assert.deepEqual([show, mode, mergeAvailable], [true, 'target', false], `R-1, ${label}: a tRNA rule's name asks, with no Merge`);
      await fixture.renameActions.handleLegendRenameChoice('keep-both');
      assert.deepEqual(fixture.committed, [[xRule, written]], `R-1, ${label}: Keep both moves the CDS feature into the group X by a rule`);
    }
    const yRule = { ...xRule, feat: 'CDS' };
    const control = cdsRow(yRule);
    await typedX(control);
    assert.equal(control.legendRenameDialog.show === true, false, 'R-1 control: a CDS rule\'s name asks nothing');
    assert.deepEqual(control.committed, [[written, yRule]], 'R-1 control: the CDS feature joins the group X by a rule');
  }
  // RV10d L-2: a typed name is read against the groups of the drawn types plus EVERY type of the renamed features, not
  // only the first one's. A literal `*` rule row (Mix, #71ee7d) of a tRNA and an rRNA feature, renamed Ribo for the
  // whole row: the dialog's target is Ribo in the row's color (#71ee7d, a group of the rRNA type color), a color rule
  // for another feature type, whether the row is drawn or hidden and whichever feature comes first.
  {
    const ribo = { feat: '*', qual: 'product', val: '^B$', color: TYPE_COLOR_VALUE, cap: 'Ribo' };
    const mixRule = { feat: '*', qual: 'product', val: '^(s-rRNA|leu)$', color: '#71ee7d', cap: 'Mix' };
    const mixKey = ruleRowId(mixRule);
    const r1 = { id: 'r1', svg_id: 'r1', type: 'rRNA', product: 's-rRNA', qualifiers: { product: ['s-rRNA'] }, start: 300, end: 900, legendCaption: mixKey };
    const t9 = { id: 't9', svg_id: 't9', type: 'tRNA', product: 'leu', qualifiers: { product: ['leu'] }, start: 400, end: 470, legendCaption: mixKey };
    for (const [order, members] of [['tRNA first', [t9, r1]], ['rRNA first', [r1, t9]]]) {
      for (const [shown, drawn] of [['hidden', false], ['drawn', true]]) {
        const label = `L-2, the ${shown} row, ${order}`;
        const fixture = build({
          entries: [{ caption: 'CDS', color: '#54bcf8', featureIds: ['c'] }, ...(drawn ? [{ caption: 'Mix', originalCaption: mixKey, color: '#71ee7d', featureIds: members.map(({ id }) => id) }] : [])],
          order: ['CDS', ...(drawn ? [mixKey] : [])], rules: [mixRule, ribo], features: [cds('c', 'C', 'CDS'), ...members], productionRules: true,
          clicked: { svg_id: 'r1', feat: r1, legendName: 'Mix', appliedLegendName: mixKey },
          findLegendRowNamed: (typed) => ({ CDS: 'CDS', ...(drawn ? { Mix: mixKey } : {}) })[typed] ?? null,
          appliedPaletteColors: { CDS: '#54bcf8', rRNA: '#71ee7d', tRNA: '#e8b441' },
          displayedResultMetadata: { renderedFeatureIdentities: { renderedIds: new Set(drawn ? ['c', 'r1', 't9'] : ['c']) } }
        });
        fixture.state.clickedFeature.value.legendName = 'Ribo';
        await fixture.renameActions.handleLegendNameCommit();
        assert.equal(fixture.legendRenameDialog.mode, 'scope', `${label}: a row of two features asks the scope first`);
        await fixture.renameActions.handleLegendRenameChoice('group');
        const { show, mode, targetCaption, targetColor, mergeAvailable, reason } = fixture.legendRenameDialog;
        assert.deepEqual([show, mode, targetCaption, targetColor, mergeAvailable], [true, 'target', 'Ribo', '#71ee7d', false],
          `${label}: the target is Ribo in the row's color, with no Merge`);
        assert.match(String(reason), /another feature type/, `${label}: Ribo #71ee7d is a color rule for another feature type`);
      }
    }
  }

  // R15-3 (OV-285): a rename onto a deleted row's caption asks as onto a
  // listed row. The dialog names the deleted row by its Python key; the merge
  // goes into that row once the composition root restored it, so this owner
  // alone refuses it like a Merge it does not offer.
  // The Legend owner answers whether the deleted row has the renamed row's
  // swatch (review L-1); here, whether it has its color.
  /** @type {unknown[]} */
  const asks = [];
  const ontoDeleted = (deletedColor) => build({
    entries: [{ caption: 'Leu A', color: '#e8b441', featureIds: ['t1'] }],
    deleted: [{ caption: 'Leu B', originalCaption: 'tRNA', color: deletedColor, featureIds: ['t2'] }],
    order: ['tRNA'],
    // A feature's Legend item is its row's key: the deleted row's is `tRNA`.
    features: [{ ...trna, legendCaption: 'Leu A' }, { ...trna, id: 't2', svg_id: 't2', legendCaption: 'tRNA' }],
    findLegendRowNamed: (typed) => ({ 'Leu B': 'tRNA' })[typed] ?? null,
    keepBothNamesOf: (rename) => {
      asks.push(rename.deletedKey);
      return { keepBothName: rename.name, targetNameAfter: null, restores: deletedColor === '#e8b441' };
    }
  });
  for (const deletedColor of ['#71ee7d', '#e8b441']) {
    const asked = ontoDeleted(deletedColor);
    await asked.renameActions.renameLegendEntry(0, 'Leu B');
    assert.equal(asked.legendRenameDialog.show, true, `a deleted caption asks (${deletedColor})`);
    assert.equal(asked.legendRenameDialog.mode, 'target');
    assert.equal(asked.legendRenameDialog.mergeAvailable, true, 'one feature type: Restore and merge is offered');
    assert.equal(asked.legendRenameDialog.deletedTargetKey, 'tRNA', 'the deleted row is named by its Python key');
    assert.equal(asked.committed.length, 0);
    await asked.renameActions.handleLegendRenameChoice('merge');
    assert.equal(asked.legendRenameDialog.show, false, 'a merge into a row still deleted is refused');
    assert.equal(asked.committed.length, 0);
    assert.deepEqual(asked.stateLegendEntries.value.map((entry) => entry.caption), ['Leu A']);
    // D-28: onto a deleted row in the renamed row's color, Keep both restores
    // it first (the composition root), as the two are one row.
    assert.equal(asked.legendRenameDialog.keepBothRestores, false, 'the dialog is closed');
  }
  for (const [deletedColor, restores] of [['#71ee7d', false], ['#e8b441', true]]) {
    const asked = ontoDeleted(deletedColor);
    await asked.renameActions.renameLegendEntry(0, 'Leu B');
    assert.equal(asked.legendRenameDialog.keepBothRestores, restores, `Keep both restores the deleted row of one swatch only (${deletedColor})`);
    assert.equal(asks.at(-1), 'tRNA', 'the Legend owner is asked about the deleted row by its key');
    assert.equal(asked.legendRenameDialog.targetNameAfter, '', 'a deleted target gets no sentence');
  }
  const restored = ontoDeleted('#71ee7d');
  await restored.renameActions.renameLegendEntry(0, 'Leu B');
  // The composition root's Restore returns the row to the list before the merge.
  restored.stateLegendEntries.value = [...restored.stateLegendEntries.value, ...restored.deleted.splice(0)];
  await restored.renameActions.handleLegendRenameChoice('merge');
  assert.deepEqual(restored.committed.at(-1).map(({ cap, color }) => [cap, color]), [['Leu B', '#71ee7d']]);
  // A deleted row a color rule draws: its merge adopts its color, as any row's does.
  // The deleted rule row is keyed by its rule's selector (`ruleRowId`), named by its caption.
  const deletedRule = { feat: 'tRNA', qual: 'product', val: '^NOMATCH$', color: '#ff0000', cap: 'Special' };
  const deletedRuleKey = ruleRowId(deletedRule);
  const ruleOwnedDeleted = build({
    entries: [{ caption: 'tRNA', color: '#e8b441', featureIds: ['t1'] }],
    deleted: [{ caption: 'Special', originalCaption: deletedRuleKey, color: '#ff0000', featureIds: ['t2'] }],
    order: ['tRNA', deletedRuleKey],
    rules: [deletedRule],
    features: [{ ...trna, legendCaption: 'tRNA' }, { ...trna, id: 't2', svg_id: 't2', legendCaption: deletedRuleKey }],
    findLegendRowNamed: (typed) => (typed === 'Special' ? deletedRuleKey : null)
  });
  await ruleOwnedDeleted.renameActions.renameLegendEntry(0, 'Special');
  assert.equal(ruleOwnedDeleted.legendRenameDialog.show, true, 'a rule-owned deleted caption asks');
  assert.equal(ruleOwnedDeleted.legendRenameDialog.deletedTargetKey, deletedRuleKey);
  ruleOwnedDeleted.stateLegendEntries.value = [...ruleOwnedDeleted.stateLegendEntries.value, ...ruleOwnedDeleted.deleted.splice(0)];
  await ruleOwnedDeleted.renameActions.handleLegendRenameChoice('merge');
  assert.deepEqual(ruleOwnedDeleted.committed.at(-1).filter(({ val }) => ownId(val) === 't1').map(({ cap, color }) => [cap, color]),
    [['Special', '#ff0000']]);
  const keptOntoDeleted = ontoDeleted('#71ee7d');
  await keptOntoDeleted.renameActions.renameLegendEntry(0, 'Leu B');
  await keptOntoDeleted.renameActions.handleLegendRenameChoice('keep-both');
  // Its features draw tRNA's color without a rule: they keep the type color value (OV-3806).
  assert.deepEqual(keptOntoDeleted.committed.at(-1).map(({ cap, color }) => [cap, color]), [['Leu B', 'palette']]);
  const cancelledOntoDeleted = ontoDeleted('#71ee7d');
  await cancelledOntoDeleted.renameActions.renameLegendEntry(0, 'Leu B');
  await cancelledOntoDeleted.renameActions.handleLegendRenameChoice('cancel');
  assert.equal(cancelledOntoDeleted.committed.length, 0);
  assert.equal(cancelledOntoDeleted.legendRenameDialog.show, false);
  assert.equal(cancelledOntoDeleted.legendRenameDialog.deletedTargetKey, '');
  assert.deepEqual(cancelledOntoDeleted.deleted.map((entry) => entry.caption), ['Leu B']);
  // A row without features (GC skew) onto a deleted GC skew row: Keep both
  // or Cancel only; Keep both keeps the typed name beside the deleted row.
  const gcOntoDeleted = () => build({
    entries: [{ caption: 'CDS', color: '#54bcf8', featureIds: ['t1'] }, { caption: 'GC skew (+)', color: '#6dded3' }],
    deleted: [{ caption: 'GC skew (-)', originalCaption: 'GC skew (-)', color: '#ad72e3' }],
    order: ['CDS', 'GC skew (+)', 'GC skew (-)'],
    features: [{ ...trna, type: 'CDS', legendCaption: 'CDS' }],
    findLegendRowNamed: rowsNamed('GC skew (-)')
  });
  const gcAsked = gcOntoDeleted();
  await gcAsked.renameActions.renameLegendEntry(1, 'GC skew (-)');
  assert.equal(gcAsked.legendRenameDialog.show, true, 'a featureless rename onto a deleted caption asks');
  assert.equal(gcAsked.legendRenameDialog.mergeAvailable, false);
  assert.equal(gcAsked.legendRenameDialog.deletedTargetKey, 'GC skew (-)');
  assert.deepEqual(gcAsked.stateLegendEntries.value.map((entry) => entry.caption), ['CDS', 'GC skew (+)']);
  await gcAsked.renameActions.handleLegendRenameChoice('keep-both');
  assert.deepEqual(gcAsked.stateLegendEntries.value.map((entry) => entry.caption), ['CDS', 'GC skew (-)']);
  assert.equal(gcAsked.committed.length, 0);
}

// Review M1 of OV-288: the popup finds the stroked Legend row a feature shows
// through the rule the compile reads (`draftLegendRows`), so a deleted row's
// stroke does not reach it. CDS is stroked and deleted; FL1 is given a stroke
// of its own and then Reset: it shows the stroke Python drew, and a later
// width edit saves that color, not the deleted row's.
{
  const fl1 = { id: 'fl1', svg_id: 'fl1-svg', type: 'CDS', product: 'FL1', start: 1, end: 10 };
  const fl1Attributes = new Map([['fill', '#cccccc'], ['stroke', '#000000'], ['stroke-width', '1']]);
  const fl1Element = {
    getAttribute: (name) => fl1Attributes.get(name) ?? null, setAttribute: () => {}, removeAttribute: () => {}
  };
  const fl1Svg = legendSvg();
  const fl1StrokeOverrides = {};
  const fl1Clicked = ref(null);
  const fl1Features = ref([fl1]);
  const fl1Rules = [];
  const fl1State = { ...preparationMembers(), extractedFeatures: fl1Features, biologicalFeatures: fl1Features, manualSpecificRules: fl1Rules };
  const fl1Actions = createFeatureColorActions({ readDrawnTracks: () => [], writeLegendRowColor: recordLegendRowColor, findLegendRowNamed: noRowNamed,
    state: withDrawings({
      errorLog: ref(null),
      results: ref([]), svgContent: ref(null), selectedResultIndex: ref(0), appliedPaletteColors: ref({ CDS: '#cccccc' }),
      manualSpecificRules: fl1Rules, extractedFeatures: fl1Features, biologicalFeatures: fl1Features,
      featureColorOverrides: {}, svgContainer: ref({ querySelector: (selector) => selector === 'svg' ? fl1Svg : null }),
      displayedResultMetadata: () => null,
      clickedFeature: fl1Clicked, featureStyleScopeDialog: {}, resetColorDialog: {}, legendRenameDialog: {},
      legendEntries: ref([{ caption: 'GC content', originalCaption: 'GC content', color: '#a1a1a1', featureIds: [] }]),
      deletedLegendEntries: ref([{ caption: 'CDS', originalCaption: 'CDS', color: '#cccccc', featureIds: [] }]),
      dormantLegendEntries: ref([]),
      legendStrokeOverrides: { CDS: { strokeColor: '#e63946', strokeWidth: 3 } }, legendColorOverrides: {},
      originalLegendOrder: ref(['CDS', 'GC content']), originalLegendColors: ref({}),
      featureStrokeOverrides: fl1StrokeOverrides, skipCaptureBaseConfig: ref(false), skipExtractOnSvgChange: ref(false),
      addedLegendCaptions: ref(new Set())
    }),
    nextTick: async () => {},
    showEditorIntent: () => {},
    runWithRuleMatches: runWithRuleMatchesOf(createRulePreparation({ committedRequest: ownCommittedRequest(), state: withDrawings(fl1State), evaluate: catalogOf(fl1State) }), fl1State),
    commitSpecificRules: async () => true,
    countFeaturesMatchingRule: () => 0,
    effectiveLegendCaptions: () => () => 'CDS',
    getLegendRowRules: () => [],
    otherLegendRowType: () => null,
    getFeatureQualifier: (feature) => ({ qual: 'hash', val: feature.svg_id }),
    findMatchingRegexRule: () => null,
    findFeaturesWithSameDisplayedLabel: () => [],
    findFeaturesWithSameIndividualLabel: () => [], getDisplayedFeatureLabel: () => '',
    getIndividualFeatureLabel: () => '',
    getFeatureElements: () => [fl1Element],
    getFeatureFillElements: () => [fl1Element]
  });
  const fl1Key = featureOverrideKey(fl1) || fl1.svg_id;
  fl1Clicked.value = { svg_id: fl1.svg_id, feat: fl1, color: '#cccccc', strokeColor: '#000000', strokeWidth: 1 };
  assert.equal(await fl1Actions.updateClickedFeatureStroke('#2a9d8f', 1), true);
  assert.equal(fl1StrokeOverrides[fl1Key]?.strokeColor, '#2a9d8f');
  assert.equal(await fl1Actions.resetClickedFeatureStroke(), true);
  assert.equal(fl1StrokeOverrides[fl1Key], undefined);
  assert.equal(fl1Clicked.value.strokeColor, '#000000', 'Reset shows the stroke Python drew, not the deleted row\'s');
  await fl1Actions.setClickedFeatureStrokeWidthValue(4);
  assert.deepEqual(
    [fl1StrokeOverrides[fl1Key]?.strokeColor, fl1StrokeOverrides[fl1Key]?.strokeWidth], [undefined, 4],
    'the width edit saves only the width, no deleted row\'s color (OV-4370)'
  );
}

// D-62 (OV-4370): a feature's own stroke edit wins over its Legend row's
// field by field, so a field the popup returns to Auto shows the row's value
// where the row's stroke reaches the feature, whatever field the feature keeps,
// else the value Python drew. CDS is stroked and lists the feature (the
// displayed Result here has no Legend to find its row by); `deleted` deletes
// the row.
{
  const strokedFeature = (deleted, {
    other = false, legendStrokeOverrides = { CDS: { strokeColor: '#e63946', strokeWidth: 3 } }, legendColorOverrides = {},
    svg = legendSvg(), split = null, deletedEntry = null
  } = {}) => {
    const feature = {
      id: 'fs1', svg_id: 'fs1-svg', type: 'CDS', product: 'FS1', start: 1, end: 10,
      ...(split ? { record_key: 'record-1', biological_feature_id: 'fs1-svg', qualifiers: { product: 'FS1' } } : {})
    };
    const attributes = new Map([['fill', '#cccccc'], ['stroke', '#000000'], ['stroke-width', '1']]);
    const element = { getAttribute: (name) => attributes.get(name) ?? null, setAttribute: () => {}, removeAttribute: () => {} };
    const strokeOverrides = {};
    const clicked = ref(null);
    const features = ref([feature, ...(split ? [split.taken] : [])]);
    const rules = split ? [{ ...split.rule }] : [];
    const row = { caption: 'CDS', originalCaption: 'CDS', color: '#cccccc', featureIds: [feature.svg_id] };
    const gc = { caption: 'GC content', originalCaption: 'GC content', color: '#a1a1a1', featureIds: [] };
    const rRna = { caption: 'rRNA', originalCaption: 'rRNA', color: '#7cecd5', featureIds: [feature.svg_id] };
    const preparationState = { ...preparationMembers(), extractedFeatures: features, biologicalFeatures: features, manualSpecificRules: rules };
    const preparation = createRulePreparation({ committedRequest: ownCommittedRequest(), state: withDrawings(preparationState), evaluate: catalogOf(preparationState) });
    const actions = createFeatureColorActions({ readDrawnTracks: () => [], writeLegendRowColor: recordLegendRowColor, findLegendRowNamed: noRowNamed,
      state: withDrawings({
        errorLog: ref(null),
        results: ref([]), svgContent: ref(null), selectedResultIndex: ref(0), appliedPaletteColors: ref({ CDS: '#cccccc' }),
        manualSpecificRules: rules, extractedFeatures: features, biologicalFeatures: features,
        featureColorOverrides: {}, svgContainer: ref({ querySelector: (selector) => selector === 'svg' ? svg : null }),
        displayedResultMetadata: () => null,
        clickedFeature: clicked, featureStyleScopeDialog: {}, resetColorDialog: {}, legendRenameDialog: {},
        legendEntries: ref(split ? split.entries(feature.svg_id).filter(({ caption }) => caption !== deletedEntry?.caption) : [...(deleted ? [] : [row]), ...(other ? [rRna] : []), gc]),
        deletedLegendEntries: ref(deletedEntry ? [deletedEntry] : deleted ? [row] : []), dormantLegendEntries: ref([]),
        legendStrokeOverrides, legendColorOverrides,
        originalLegendOrder: ref(split ? split.order : ['CDS', ...(other ? ['rRNA'] : []), 'GC content']), originalLegendColors: ref({}),
        featureStrokeOverrides: strokeOverrides, skipCaptureBaseConfig: ref(false), skipExtractOnSvgChange: ref(false),
        addedLegendCaptions: ref(new Set())
      }),
      nextTick: async () => {},
      showEditorIntent: () => {},
      runWithRuleMatches: runWithRuleMatchesOf(preparation, preparationState),
      commitSpecificRules: async () => true,
      countFeaturesMatchingRule: () => 0,
      effectiveLegendCaptions: () => () => 'CDS',
      getLegendRowRules: () => [],
      otherLegendRowType: () => null,
      getFeatureQualifier: (each) => ({ qual: 'hash', val: each.svg_id }),
      findMatchingRegexRule: () => null,
      findFeaturesWithSameLegendItem: () => [], findFeaturesWithSameDisplayedLabel: () => [],
      findFeaturesWithSameIndividualLabel: () => [], getDisplayedFeatureLabel: () => '',
      getIndividualFeatureLabel: () => '',
      getFeatureElements: () => [element],
      getFeatureFillElements: () => [element]
    });
    clicked.value = { svg_id: feature.svg_id, feat: feature, color: '#cccccc', strokeColor: '#000000', strokeWidth: 1 };
    return { actions, clicked, strokeOverrides, key: featureOverrideKey(feature) || feature.svg_id, prepared: () => preparation.prepare(rules) };
  };
  for (const [deleted, shown] of [[false, '#e63946'], [true, '#000000']]) {
    const { actions, clicked, strokeOverrides, key } = strokedFeature(deleted);
    assert.equal(await actions.updateClickedFeatureStroke('#2a9d8f', 4), true);
    assert.equal(await actions.setClickedFeatureStrokeColorValue(null), true);
    assert.deepEqual([strokeOverrides[key]?.strokeColor, strokeOverrides[key]?.strokeWidth], [undefined, 4], 'Auto color keeps the width edit');
    assert.equal(clicked.value.strokeColor, shown, deleted
      ? 'Auto color with a kept width shows the color Python drew where no row stroke reaches'
      : 'Auto color with a kept width shows the Legend row\'s color (D-62)');
  }
  // Two rows that reach the feature: the popup shows what the executor draws,
  // each row in the compile's order, a later row's field winning
  // (tests/web/svg-result-ingestion.test.mjs, 'two Legend rows that reach one feature').
  const twoRows = { rRNA: { strokeWidth: 5 }, CDS: { strokeColor: '#e63946', strokeWidth: 3 } };
  for (const [legendColorOverrides, shown] of [[{}, ['#e63946', 3]], [{ CDS: '#cccccc' }, ['#e63946', 5]]]) {
    const { actions, clicked } = strokedFeature(false, { other: true, legendStrokeOverrides: twoRows, legendColorOverrides });
    assert.equal(await actions.updateClickedFeatureStroke('#2a9d8f', 4), true);
    assert.equal(await actions.resetClickedFeatureStroke(), true);
    assert.deepEqual([clicked.value.strokeColor, clicked.value.strokeWidth], shown,
      `Reset shows both rows' stroke as drawn (${Object.keys(legendColorOverrides).length ? 'CDS first' : 'rRNA first'})`);
  }
  // An own width and two rows that both set a color (D-67): the popup keeps
  // the width and shows the later row's color, as the executor draws it
  // (tests/web/svg-result-ingestion.test.mjs, 'two Legend rows that reach one feature').
  const coloredRows = { rRNA: { strokeColor: '#7b2cbf', strokeWidth: 5 }, CDS: { strokeColor: '#e63946', strokeWidth: 3 } };
  for (const [legendColorOverrides, shown] of [[{}, ['#e63946', 4]], [{ CDS: '#cccccc' }, ['#7b2cbf', 4]]]) {
    const { actions, clicked } = strokedFeature(false, { other: true, legendStrokeOverrides: coloredRows, legendColorOverrides });
    assert.equal(await actions.updateClickedFeatureStroke('#2a9d8f', 4), true);
    assert.equal(await actions.setClickedFeatureStrokeColorValue(null), true);
    assert.deepEqual([clicked.value.strokeColor, clicked.value.strokeWidth], shown,
      `an own width and two rows: the later row's color (${Object.keys(legendColorOverrides).length ? 'CDS first' : 'rRNA first'})`);
  }
  // RW2 F5 (OV-4651, D-73, D-77): over a Result a captioned CDS rule splits, a stroke on the type key `CDS` lands on
  // the "other proteins" row, so a feature in that row shows it, as the executor draws it. The figure is the
  // vector the executor's case lands the same stroke on (tests/fixtures/legend_row_edit_vectors.json,
  // 'circular-type-name-other-row'; tests/web/legend-row-edit-vectors.test.mjs, 'OV-4651'), which draws no row `CDS`.
  const splitResult = JSON.parse(await readFile(join(repoRoot, 'tests', 'fixtures', 'legend_row_edit_vectors.json'), 'utf8'))
    .cases.find(({ id }) => id === 'circular-type-name-other-row').unedited;
  const { DOMParser: hostParser, XMLSerializer: hostSerializer } = globalThis;
  installSvgDom();
  const splitSvg = new globalThis.DOMParser().parseFromString(splitResult, 'image/svg+xml').documentElement;
  Object.assign(globalThis, { DOMParser: hostParser, XMLSerializer: hostSerializer });
  // The captioned rule the vector's Result draws: it takes the CDS of product p0 (fs0), so the clicked feature (FS1)
  // is in the "other proteins" row.
  const ruleKey = 'rule:["CDS","product","p0"]';
  const split = {
    rule: { feat: 'CDS', qual: 'product', val: 'p0', color: '#e63946', cap: 'Marker' },
    taken: { id: 'fs0', svg_id: 'fs0-svg', type: 'CDS', record_key: 'record-1', biological_feature_id: 'fs0-svg', qualifiers: { product: 'p0' }, start: 11, end: 20 },
    order: [ruleKey, 'other proteins', 'GC content'],
    entries: (featureId) => [
      { caption: 'Marker', originalCaption: ruleKey, color: '#e63946', featureIds: ['fs0-svg'] },
      { caption: 'other proteins', originalCaption: 'other proteins', color: '#54bcf8', featureIds: [featureId] },
      { caption: 'GC content', originalCaption: 'GC content', color: '#a1a1a1', featureIds: [] }
    ]
  };
  for (const [legendStrokeOverrides, shown, why] of [
    [{ CDS: { strokeColor: '#e63946', strokeWidth: 3 } }, ['#e63946', 4], 'the type key\'s stroke on its "other" row'],
    [{ CDS: { strokeColor: '#e63946', strokeWidth: 3 }, 'other proteins': { strokeColor: '#2a9d8f' } }, ['#2a9d8f', 4],
      'the "other" row\'s own stroke wins: the type key lands on no row']
  ]) {
    const { actions, clicked, prepared } = strokedFeature(false, { svg: splitSvg, split, legendStrokeOverrides });
    // The rule's matches are known, as after the Generate that drew the Result: the feature is in "other proteins".
    assert.equal(await prepared(), true);
    assert.equal(await actions.updateClickedFeatureStroke('#123456', 4), true);
    assert.equal(await actions.setClickedFeatureStrokeColorValue(null), true);
    assert.deepEqual([clicked.value.strokeColor, clicked.value.strokeWidth], shown, `split Result: ${why}`);
  }
  // OV-4670 (D-73, D-77): the type key lands on the "other proteins" row; deleted, that row strokes nothing, so the
  // feature in it shows the stroke Python drew, not the type key's.
  {
    const deletedEntry = split.entries('fs1-svg')[1];
    const { actions, clicked, prepared } = strokedFeature(false, { svg: splitSvg, split, deletedEntry });
    assert.equal(await prepared(), true);
    assert.equal(await actions.updateClickedFeatureStroke('#123456', 4), true);
    assert.equal(await actions.setClickedFeatureStrokeColorValue(null), true);
    assert.deepEqual([clicked.value.strokeColor, clicked.value.strokeWidth], ['#000000', 4],
      'split Result: a type key landing on a deleted row strokes nothing');
  }
}

// A feature type is file text: a type named like an Object.prototype member
// (`constructor`) is not a palette key, so Reset has no palette color to write.
{
  const ctorFeature = { id: 'feature-ctor', svg_id: 'hash-ctor', type: 'constructor', qualifiers: {}, start: 1, end: 2 };
  manualSpecificRules.splice(0);
  clickedFeature.value = { feat: ctorFeature, svg_id: ctorFeature.svg_id };
  await actions.handleResetColorChoice('this_with_legend');
  assert.deepEqual(manualSpecificRules, [], 'a type that is not a palette key writes no rule');
  clickedFeature.value = null;
}
