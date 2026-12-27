import assert from 'node:assert/strict';
import { test } from 'node:test';
import { createFeatureRuleActions } from '../../gbdraw/web/js/app/feature-editor/rule-actions.js';
import { createRulePreparation } from '../../gbdraw/web/js/app/rule-matching.js';
import { createLegendManager } from '../../gbdraw/web/js/app/legend.js';
import { createFeatureColorActions } from '../../gbdraw/web/js/app/feature-editor/color-actions.js';
import { createHistoryManager } from '../../gbdraw/web/js/services/history.js';
import { compileDirectEditorMutationPlan, displayedLegendRowColors } from '../../gbdraw/web/js/app/candidate-render.js';
import { readFileSync } from 'node:fs';
import {
  colorRuleJoinableGroups, colorRuleLegendGroups, diffLegendIntents, joinedGroupColor, joinedRuleColor, legendRowRules, retiredRuleRows,
  prepareSpecificColorImport, reviseLegendRowRules, revisesWholeRuleRows, ruleCommitLegendRows, ruleLegendCaptions, savedResetTypeColors,
  savedFeatureColorEdits, savedRuleCaption, savedSpecificRules, specificRuleHasQualifier, captionedRuleRows, ruleRowId,
  resultLegendRowContexts, resultsRuleRowKeys, buildLegendIntents
} from '../../gbdraw/web/js/services/specific-color-rules.js';
import { isTypeColorValue } from '../../gbdraw/web/js/utils/color-utils.js';
import { displayedLegendRowContext, legendRuleOrder } from '../../gbdraw/web/js/services/feature-visibility.js';
import { TYPE_COLOR_VALUE } from '../../gbdraw/web/js/contracts/schema.generated.js';

// No type colors and no drawn types: rules of literal colors only.
const NO_FILLS = Object.freeze({ palette: Object.freeze({}), types: Object.freeze([]) });
import { legendColorIdentity, sameLegendLine } from '../../gbdraw/web/js/services/legend-row-names.js';
import { ruleKey } from '../../gbdraw/web/js/services/rule-matchers.js';
import { recordColorMatches, recordVisibilityMatchesOf } from './helpers/rule-matches.mjs';
import { setFeatureVisibilityOverride } from '../../gbdraw/web/js/services/feature-visibility.js';
import { isLegendOrderEdited } from '../../gbdraw/web/js/services/legend-svg.js';
import { catalogRulesOver, evaluatePython, ownCommittedRequest, synthesisOver } from './helpers/python-evaluator.mjs';
import { parseSpecificRules, serializeSpecificRules } from '../../gbdraw/web/js/services/file-imports.js';

// The rows the preparation of the latest `setup` matches: the catalog and biological features of its state, by
// identity (Python answers `CatalogRuleMatches`; a feature without identity has no row).
let catalogRows = () => [];
const evaluatePythonRules = (payload) => catalogRulesOver(catalogRows)(payload);
const synthesizePythonColorRules = (payload) => synthesisOver(catalogRows)(payload);
// The same rows answered as the Worker answers: a refusal of Python comes back as a Web error with its context.
const catalogRulesAsWorker = (payload) => catalogRulesOver(catalogRows, { webErrors: true })(payload);
import { withDrawings, withModeDrawings } from './helpers/drawing-state.mjs';
import { FEATURE_EDITS_SLICE } from '../../gbdraw/web/js/services/drawing/feature-edits.js';
import { ruleOwnerPorts } from './helpers/rule-preparation-ports.mjs';
import { legendEntryKey, setLegendColor } from '../../gbdraw/web/js/services/drawing/paint.js';
// The root's reader without a displayed Result or its inventory: a row shows the color it holds.
const NO_DISPLAYED_RESULT = { svgContent: { value: null }, originalLegendOrder: { value: [] }, originalLegendColors: { value: {} } };
// A feature-edits slice over a draft map, so a writer writes the map.
const editsOf = (featureOverrides, featurePlacementOverrides) => FEATURE_EDITS_SLICE.create({ featureOverrides, featurePlacementOverrides }).handle;

// The Legend owner's writer of a row's own color (app/feature-editor.js wires it); these tests record its calls.
const legendRowColorWrites = [];
/** @param {unknown[]} write */
const recordLegendRowColor = (...write) => { legendRowColorWrites.push(write); };

/**
 * @param {typeof evaluatePythonRules} [evaluate]
 * @param {{ createHistory?: ((state: Record<string, any>) => Record<string, any>) | null } & Record<string, any>} [options]
 *   `createHistory`: the History manager the rule owner commits through (a recorder of its steps by default);
 *   `synthesize`: the rule preparation's synthesis helper (Python's by default);
 *   `committedRequest`: the rule preparation's committed-request port (its own request by default; a test that Loads a
 *   Session passes one whose request it swaps);
 *   the other options go to the rule owner (`askChoice`).
 */
const setup = (evaluate = evaluatePythonRules, { createHistory = null, linear = null, synthesize = synthesizePythonColorRules,
  committedRequest = ownCommittedRequest(), ...options } = {}) => {
  const state = {
    manualSpecificRules: [], extractedFeatures: { value: [
      // Catalog features, each with its catalog identity.
      { type: 'CDS', svg_id: 'a', record_key: 'record-1', biological_feature_id: 'a', qualifiers: { gene: ['a'] } },
      { type: 'CDS', svg_id: 'b', record_key: 'record-1', biological_feature_id: 'b', qualifiers: { gene: ['b'] } }
    ] },
    featureColorOverrides: {}, featureOverrides: {}, results: { value: [{name:'figure',content:'before'}] },
    svgResultIdentity: { value:'before' }, addedLegendCaptions: { value:new Set() },
    legendEntries: { value:[] }, files: {t_color:null}, legendColorOverrides: {},
    newSpecRule: {feat:'CDS',qual:'gene',val:'a',color:'#112233',cap:'Shared'}, labelReflowProcessing: { value:false },
    editableLabels: { value: [] }, manualPriorityRules: [],
    deletedLegendEntries: { value: [] }, dormantLegendEntries: { value: [] }, legendStrokeOverrides: {},
    specificRulePresets: [], selectedSpecificPreset: { value: '' }, specificRulePresetLoading: { value: false },
    svgContainer: { value: null }, originalLegendOrder: { value: [] }, originalLegendColors: { value: {} }, displayedResultMetadata: () => null, legendKeyIsStale: () => false,
    errorLog: { value: null }, selectedResultIndex: { value: 0 },
    biologicalFeatures: { value: [] }, mode: { value: 'circular' }, svgContent: { value: null },
    // The drawing's type colors, which the rules table's swatches show.
    currentColors: { value: {} }
  };
  // The automatic rerender's busy flag, with the Vue `watch` the owner waits on.
  const watchers = new Set();
  const watch = (source, callback) => { const entry = {source, callback}; watchers.add(entry); return () => watchers.delete(entry); };
  const setRerendering = (busy) => {
    state.labelReflowProcessing.value = busy;
    [...watchers].filter(entry => entry.source === state.labelReflowProcessing).forEach(entry => entry.callback(busy));
  };
  const transactions = [], transactionScopes = [];
  // `linear`: a second drawing; `state.mode.value` picks the shown one.
  const view = linear ? withModeDrawings(Object.assign(state, { mode: { value: 'circular' } }), { circular: state, linear }) : withDrawings(state);
  catalogRows = () => [...state.extractedFeatures.value, ...state.biologicalFeatures.value];
  const preparation = createRulePreparation({committedRequest, state: view, evaluate, synthesize});
  let prepareLegend = async () => {};
  /** @type {ReadonlySet<string>} */
  let ownedKeys = new Set();
  let lastRekeyed = null;
  let lastDefaultRowOf = null;
  let openTransaction = null;
  const legendApplies = [];
  let rerenders = 0;
  const transact = scope => async (label, commit) => {
    const before=JSON.stringify(state.manualSpecificRules);
    openTransaction = label;
    try { await commit(); } finally { openTransaction = null; }
    if (before!==JSON.stringify(state.manualSpecificRules)) {
      transactions.push(label);
      transactionScopes.push(scope);
    }
  };
  const history = createHistory?.(state);
  const actions = createFeatureRuleActions({ref:value=>({value}),computed:get=>({get value(){return get();}}),state: view, ...ruleOwnerPorts(preparation),
    runUndoableCheckpoint: history?.runUndoableCheckpoint || transact('checkpoint'),
    runUndoable: history?.runUndoable || transact('intent'),
    prepareFileLegendEntries: async (intents, options) => {
    const {isCurrent,ownedKeys: owned,rekeyed,defaultRowOf} = options;
    ownedKeys=owned;
    lastRekeyed=rekeyed;
    lastDefaultRowOf=defaultRowOf;
    // The options the rule owner passes, for a test that runs the Legend owner's preparation on them.
    await prepareLegend(intents, options);
    if (!isCurrent()) return false;
    return { diff: diffLegendIntents(state.legendEntries.value, intents), isCurrent: () => true, apply: () => {
      legendApplies.push({ transaction: openTransaction, rules: state.manualSpecificRules.map(rule => rule.cap) });
      state.legendEntries.value=intents;
      state.results.value=[{name:'figure',content:'after'}];
    } };
  },
  // The Legend owner's writer, which the take-back of a drawing not shown calls (OV-1280, AUTH-ORIGIN-1);
  // `state` already has its drawing store, which a test may have made per mode.
  moveLegendRecords: (...args) => createLegendManager({ state, commitLegendRowRules: () => true }).moveLegendRecords(...args),
  projectPaletteAndRules:()=>true, ports:{requestAutomaticRerender:()=>{rerenders+=1;return true;}}, nextTick:async()=>{}, watch, ...options});
  return {request:committedRequest(),state,view,actions,history,preparation,transactions,transactionScopes,legendApplies, setLegendPreparation: fn => {prepareLegend=fn;}, ownedKeys:()=>ownedKeys, rekeyed:()=>lastRekeyed, defaultRowOf:()=>lastDefaultRowOf, rerenders:()=>rerenders, setRerendering};
};
// Waits until a held Legend preparation has started (`ready`). A commit that
// ends or throws before its Legend step fails the test at once instead of
// leaving it waiting on `ready` until the runner's limit (OV-1671).
/** @param {Promise<unknown>} ready @param {Promise<unknown>} pending */
const untilHeld = (ready, pending) => Promise.race([ready, pending.then((outcome) => {
  assert.fail(`the commit ended before its Legend preparation: ${JSON.stringify(outcome)}`);
})]);
// Review 3 (OV-262 in the Features drawer): with the type's default color
// Auto, the drawer's color input shows the applied palette's color, as
// Generate draws it.
test('getFeatureColor reads the applied palette color for a type set to Auto', () => {
  const s = setup();
  Object.assign(s.state, {
    paletteDefinitions: { value: { default: { CDS: '#5b8fd1' } } },
    appliedPaletteName: { value: 'default' }, appliedPaletteColors: { value: { CDS: null } }
  });
  assert.equal(s.actions.getFeatureColor(s.state.extractedFeatures.value[0]), '#5b8fd1');
});

const rules = [
  {feat:'CDS',qual:'gene',val:'a',color:'#112233',cap:'Shared',fromFile:true},
  {feat:'CDS',qual:'gene',val:'b',color:'#445566',cap:'Shared'}
];

test('rule action admits full canonical rules and legend in one transaction after preparation', async () => {
  const s=setup();
  let release, started;
  const ready=new Promise(resolve=>{started=resolve;});
  s.setLegendPreparation(()=>new Promise(resolve=>{release=resolve;started();}));
  const pending=s.actions.commitSpecificRules(() => rules);
  await untilHeld(ready, pending);
  assert.deepEqual(s.state.manualSpecificRules,[]);
  assert.equal(s.state.results.value[0].content,'before');
  assert.deepEqual(s.state.legendEntries.value,[]);
  release();
  assert.equal(await pending,true);
  s.setLegendPreparation(async () => {});
  // A caption written in two colors stays as written (PD-OI-042 scenario revision 2).
  assert.deepEqual(s.state.manualSpecificRules.map(r=>r.cap),['Shared','Shared']);
  assert.equal(s.state.manualSpecificRules[0].fromFile,true);
  assert.equal(s.transactions.length,1);
  assert.deepEqual(s.legendApplies,[{transaction:'Change specific color rules',rules:['Shared','Shared']}],
    'the legend rows apply after the rule transition, inside its History step (R13)');
  await s.actions.setSpecificRuleField(1,'cap','Renamed');
  assert.equal(s.state.manualSpecificRules[1].cap,'Renamed');
  assert.equal(s.state.manualSpecificRules[0].cap,'Shared');
  await s.actions.moveSpecificRuleUp(1);
  assert.equal(s.state.manualSpecificRules[0].cap,'Renamed');
  s.state.addedLegendCaptions.value.add('Independent manual legend');
  await s.actions.removeSpecificRule(0);
  assert(s.state.addedLegendCaptions.value.has('Independent manual legend'));
  assert.equal(s.state.manualSpecificRules.length,1);
});

for (const outcome of ['stale','error']) {
  test(`legend ${outcome} candidate leaves canonical rules, provenance, Result and History unchanged`, async () => {
    const s=setup();
    await s.actions.commitSpecificRules(() => rules);
    s.state.addedLegendCaptions.value.add('Independent manual legend');
    const before=JSON.stringify(s.state.manualSpecificRules), result=s.state.results.value;
    const count=s.transactions.length;
    let replacements=0;
    s.setLegendPreparation(async()=>{
      if(outcome==='error') throw new Error('measurement failed');
      // Every preparation goes stale, so no attempt may commit (OV-166 retries).
      s.state.svgResultIdentity.value=`replacement-${++replacements}`;
    });
    const candidate=rules.map(r=>({...r,cap:'Changed'}));
    if(outcome==='error') await assert.rejects(()=>s.actions.commitSpecificRules(() => candidate),/measurement failed/);
    else assert.equal(await s.actions.commitSpecificRules(() => candidate),false);
    assert.equal(JSON.stringify(s.state.manualSpecificRules),before);
    assert.equal(s.state.results.value,result);
    assert.equal(s.transactions.length,count);
  });
}


// OV-166: a rule commit made during an automatic rerender waits for the
// rerender, but its preparation can still span the binding of the Result the
// rerender wrote: the binder reads that Result's Legend rows, which changes
// the inputs the candidate was prepared from while the Results stay the same.
// The commit prepares once more against the bound Result and applies; it is
// not dropped.
test('a rule commit whose preparation spans the rerendered Result binding prepares again and applies (OV-166)', async () => {
  const s=setup();
  const results=s.state.results.value;
  let preparations=0;
  s.setLegendPreparation(async()=>{
    preparations+=1;
    // The binder's extraction of the rerendered Result, once.
    if(preparations===1) s.state.legendEntries.value=[{caption:'CDS',originalCaption:'CDS',color:'#808080'}];
  });
  assert.equal(await s.actions.commitSpecificRules(() => rules),true);
  assert.equal(preparations,2,'one more preparation, against the bound Result');
  assert.deepEqual(s.state.manualSpecificRules.map(r=>r.cap),['Shared','Shared']);
  assert.equal(s.transactions.length,1);
  assert.notEqual(results,s.state.results.value,'the Legend rows applied');
});

// OV-280: a run whose rules Python must still match (a color choice's
// candidate rules) waits for the automatic rerender of an earlier edit. The
// rerender replaces the Result, and its binding the Legend rows (`other
// proteins`); a preparation that spanned them went stale and the run did
// nothing. A run whose rules are prepared still runs in the caller's tick
// (PD-OI-088: the dialog opens first).
test('a rule run waits for the automatic rerender in flight before it prepares (OV-280)', async () => {
  const s=setup();
  const [saved, candidate]=[{feat:'CDS',qual:'gene',val:'a',color:'#112233',cap:'CDS'},{feat:'CDS',qual:'gene',val:'b',color:'#445566',cap:'CDS'}];
  assert.equal(await s.preparation.prepare([saved]),true);
  s.setRerendering(true);
  assert.equal(s.actions.runWithRuleMatches([saved],()=>'opened'),'opened','prepared rules run at once');
  let runs=0;
  const run=s.actions.runWithRuleMatches([saved,candidate],()=>{runs+=1;return 'applied';});
  // The rerender lands: its Result, the bound Legend rows, then idle.
  s.state.svgResultIdentity.value='rerendered';
  s.state.legendEntries.value=[{caption:'CDS',originalCaption:'CDS',color:'#112233'},{caption:'other proteins',originalCaption:'other proteins',color:'#808080'}];
  assert.equal(runs,0,'not before the rerender is idle');
  s.setRerendering(false);
  assert.equal(await run,'applied');
  assert.equal(runs,1);
  assert(s.preparation.isPrepared([saved,candidate]));
});

// OV-1133 (S4-Q5): a pattern edit made while the automatic rerender runs
// waits for it. The rerender replaces the Result the edit's turn began
// against, so the edit prepares again against the new Result and applies; it
// is not dropped as stale.
test('a pattern edit made during the automatic rerender waits for it, then applies (OV-1133)', async () => {
  const s=setup();
  await s.actions.commitSpecificRules(() => [{feat:'CDS',qual:'gene',val:'a',color:'#112233',cap:'Shared'}]);
  const row=s.state.manualSpecificRules[0];
  s.setRerendering(true);
  const pending=s.actions.setSpecificRuleField(0,'val','b');
  await new Promise(resolve => setImmediate(resolve));
  assert.equal(row.val,'a','not before the rerender is idle');
  // The rerender lands: its Result, then idle.
  s.state.svgResultIdentity.value='rerendered';
  s.state.results.value=[{name:'figure',content:'rerendered'}];
  s.setRerendering(false);
  assert.equal(await pending,true);
  assert.equal(row.val,'b');
  assert.equal(s.actions.specificRulePatternDraft(row),null,'no draft stays');
  assert.equal(s.transactions.length,2);
});

// The edit that waits is the edit of its Session: a Session operation made
// while it waits (a Load, Reset Settings, an Undo across a Load, or one still
// running when the rerender ends) supersedes it, and nothing is committed onto
// the other Session.
for (const operation of ['Load', 'Reset Settings', 'Undo across a Load', 'Session pending']) {
  test(`a pattern edit waiting for the automatic rerender is superseded by ${operation}`, async () => {
    const s=setup();
    await s.actions.commitSpecificRules(() => [{feat:'CDS',qual:'gene',val:'a',color:'#112233',cap:'Shared'}]);
    s.setRerendering(true);
    const pending=s.actions.setSpecificRuleField(0,'val','b');
    await new Promise(resolve => setImmediate(resolve));
    const replace = (rows) => s.state.manualSpecificRules.splice(0, s.state.manualSpecificRules.length, ...rows);
    if (operation === 'Load') {
      replace([{feat:'CDS',qual:'gene',val:'z',color:'#445566',cap:'Loaded'}]);
      s.actions.clearSpecificRulePatternDrafts();
    }
    if (operation === 'Reset Settings') { s.actions.clearSpecificRulePatternDrafts(); replace([]); }
    // History restores copies of the rows it saved.
    if (operation === 'Undo across a Load') replace(s.state.manualSpecificRules.map(rule => ({...rule})));
    if (operation === 'Session pending') s.state.sessionOperationAvailability = () => ({ status: 'busy' });
    const after=JSON.stringify(s.state.manualSpecificRules);
    s.state.svgResultIdentity.value='rerendered';
    s.state.results.value=[{name:'figure',content:'rerendered'}];
    s.setRerendering(false);
    const outcome=await pending;
    assert.notEqual(outcome,true);
    assert.equal(JSON.stringify(s.state.manualSpecificRules),after,'nothing is committed onto the other Session');
    assert.equal(s.transactions.length,1);
  });
}

test('a caption written in two colors keeps a row per color, each under its own key, and stays as written',async()=>{
  const s=setup();s.state.manualSpecificRules.push(...rules.map(rule=>({...rule})));
  await s.actions.setSpecificRuleField(0,'val','a');
  // The rows the rules had: one caption in two colors is two rows, each under its own selector's key.
  assert.deepEqual([...s.ownedKeys()],['rule:["CDS","gene","a"]','rule:["CDS","gene","b"]']);
  assert.deepEqual(s.state.manualSpecificRules.map(rule=>rule.cap),['Shared','Shared']);
});

test('complete caption recolor uses bounded intent while caption replacement retains checkpoint History', async () => {
  const s = setup();
  const row = 'rule:["CDS","gene","a"]';
  s.state.legendEntries.value = [{ caption: row, color: '#012345' }];
  const recolor = [{ feat: 'CDS', qual: 'gene', val: 'a', color: '#abcdef', cap: 'Shared' }];
  assert.equal(await s.actions.commitSpecificRules(() => recolor, 'Recolor', {
    previousLegendIntents: [{ caption: row, color: '#012345' }]
  }), true);
  assert.deepEqual(s.transactionScopes, ['intent']);
  assert.deepEqual(s.state.legendEntries.value, [{ caption: row, color: '#abcdef', name: 'Shared' }]);
  assert.deepEqual(s.state.manualSpecificRules.map(rule => rule.cap), ['Shared']);
  assert.equal(s.transactions.length, 1);
  // A rule row's key is its selector's id: a new caption keeps the row, so it is one more bounded intent.
  assert.equal(await s.actions.commitSpecificRules(() => recolor.map(rule => ({ ...rule, cap: 'Renamed' }))), true);
  assert.deepEqual(s.transactionScopes, ['intent', 'intent']);
  assert.deepEqual(s.state.legendEntries.value, [{ caption: row, color: '#abcdef', name: 'Renamed' }]);
  // A new selector is another row: the replacement retains checkpoint History.
  assert.equal(await s.actions.commitSpecificRules(() => recolor.map(rule => ({ ...rule, val: 'b', cap: 'Renamed' }))), true);
  assert.deepEqual(s.transactionScopes, ['intent', 'intent', 'checkpoint']);
  assert.deepEqual(s.state.legendEntries.value, [{ caption: 'rule:["CDS","gene","b"]', color: '#abcdef', name: 'Renamed' }]);
});

// A rule commit draws a legend row only for a rule a shown, rendered feature
// matches: not for an unmatched rule, a feature only the biological catalog
// holds, or a hidden feature.
test('biological safety rows and hidden rendered features do not create unused legends', async () => {
  const s = setup();
  s.state.biologicalFeatures = { value: [{ type: 'CDS', svg_id: 'unrendered', record_key: 'record-1', biological_feature_id: 'unrendered', qualifiers: { gene: ['c'] } }] };
  // Per-feature visibility is the feature's identity row (design Q4).
  Object.assign(s.state.extractedFeatures.value[1], { scope: 'circular', record_key: 'record-1', biological_feature_id: 'bio-b' });
  s.state.featureOverrides[JSON.stringify(['record-1', 'bio-b'])] = {
    recordKey: 'record-1', biologicalFeatureId: 'bio-b',
    featureVisibility: 'off', labelVisibility: null, labelText: null, labelSourceText: null
  };
  let intents = null;
  s.setLegendPreparation(async (next) => { intents = next; });
  assert.equal(await s.actions.commitSpecificRules(() => [
    { feat: 'CDS', qual: 'gene', val: 'a', color: '#112233', cap: 'Shared' },
    { feat: 'CDS', qual: 'gene', val: 'b', color: '#445566', cap: 'Shared' },
    { feat: 'CDS', qual: 'gene', val: 'c', color: '#778899', cap: 'Shared' },
    { feat: 'CDS', qual: 'gene', val: 'absent', color: '#aabbcc', cap: 'Shared' }
  ]), true);
  assert.deepEqual(s.state.manualSpecificRules.map(rule => rule.cap), ['Shared', 'Shared', 'Shared', 'Shared']);
  assert.deepEqual(intents, [{ caption: 'rule:["CDS","gene","a"]', color: '#112233', name: 'Shared' }]);
});

// F-2 (release D-39): a hash rule names the feature's hash in its source
// record (`selector.hash`), which Generate matches on a cropped or
// reverse-complemented record too, and which its rendered ID carries. The rule
// "This feature only" writes matches that feature live too.
test('a This feature only rule on a cropped record paints its feature live as Generate does', async () => {
  const s = setup();
  const cropped = {
    type: 'CDS', svg_id: 'f3ccacda4_record_1', record_key: 'record-1', biological_feature_id: 'f3ccacda4_record_1', stable_feature_id: 'f3ccacda4', record_id: 'TESTA',
    selector: { type: 'CDS', start: 300, end: 600, strand: '+', hash: 'f3ccacda4', qualifiers: { locus_tag: ['TESTA_0001'] } },
    qualifiers: { locus_tag: ['TESTA_0001'] }
  };
  s.state.extractedFeatures.value = [cropped];
  const qualifier = s.actions.getFeatureQualifier(cropped);
  assert.deepEqual(qualifier, { qual: 'hash', val: 'f3ccacda4' });
  let intents = null;
  s.setLegendPreparation(async (next) => { intents = next; });
  assert.equal(await s.actions.commitSpecificRules(() => [
    { feat: 'CDS', ...qualifier, color: '#c83366', cap: 'duplicate protein' }
  ]), true);
  assert.deepEqual(Object.values(s.state.featureColorOverrides), [{ color: '#c83366', caption: 'duplicate protein' }]);
  assert.deepEqual(intents, [{ caption: 'rule:["CDS","hash","f3ccacda4"]', color: '#c83366', name: 'duplicate protein' }]);
});

// N-06 (PD-OI-042): a rule captioned like a generated row of another color is
// drawn as "<caption> [<hex>]". The live commit adds that row, the row is tied to
// the rule, and the generated row is not.
// The mounted Result as `pythonLegendRows` (services/legend-svg.js) reads it:
// Python's Legend rows, each its key and the fill Python drew its swatch in.
const resultSvg = (rows) => {
  const element = (attributes, children = [], localName = 'g') => ({
    localName,
    children,
    getAttribute: (name) => attributes[name] ?? null,
    hasAttribute: (name) => name in attributes,
    querySelector: () => null,
    querySelectorAll: () => children
  });
  const legend = element({}, rows.map(([key, fill, attributes = {}]) => element({ 'data-legend-key': key, ...attributes }, [element({ fill }, [], 'path')])));
  return { getElementById: (id) => (id === 'legend' ? legend : null) };
};
const mounted = (rows) => {
  const svg = resultSvg(rows);
  return { value: { querySelector: () => svg } };
};

// OV-294 A (R15-6): the rules a Legend row draws are read from the row's key (the id of its rule's selector),
// never from the row's swatch. OV-307: a row Python drew for a rule is still that rule's row after a live edit of
// the rule's color or name, whatever its caption names (a feature type's row, an "other" row).
test('the rules a Legend row draws follow Python\'s rows, also after a live recolor of a rule', () => {
  const rows = (entries) => new Map(entries.map(([key, color]) => [key, { key, color }]));
  const request = ownCommittedRequest()();
  const fl2 = { type: 'CDS', svg_id: 'fl2', record_key: 'record-1', biological_feature_id: 'fl2', fill_color: '#2266aa', qualifiers: {} };
  const named = { feat: 'CDS', qual: 'locus_tag', val: '^FL2$', color: '#2266aa', cap: 'repeat_region' };
  const id = ruleRowId(named);
  assert.equal(id, 'rule:["CDS","locus_tag","^FL2$"]');
  const palette = { CDS: '#54bcf8', default: '#d3d3d3' };
  const generated = {
    rules: [named], features: [fl2], palette, originalLegendOrder: ['CDS', 'repeat_region', id],
    pythonRows: rows([['CDS', '#54bcf8'], ['repeat_region', '#d3d3d3'], [id, '#2266aa']])
  };
  recordColorMatches(request, [fl2], [ruleKey(named)], () => ({ matched: [0], priorities: [0] }));
  assert.deepEqual(legendRowRules('repeat_region', generated), [], 'the row the caption names is no rule row');
  assert.deepEqual(legendRowRules(id, generated), [named]);

  const recolored = { ...named, cap: 'Group', color: '#11aa55' };
  recordColorMatches(request, [fl2], [ruleKey(recolored)], () => ({ matched: [0], priorities: [0] }));
  const group = {
    rules: [recolored], features: [fl2], palette, originalLegendOrder: ['CDS', id],
    pythonRows: rows([['CDS', '#54bcf8'], [id, '#2266aa']])
  };
  assert.deepEqual(legendRowRules(id, group), [recolored], 'the row of the rule stays its row after a color and name change');
  assert.deepEqual(legendRowRules('Group', group), [], 'a name is no key');
  // A caption naming a feature type's row names no row of the rule.
  const other = { ...recolored, cap: 'other proteins' };
  recordColorMatches(request, [fl2], [ruleKey(other)], () => ({ matched: [0], priorities: [0] }));
  const otherRows = { ...group, rules: [other], pythonRows: rows([['CDS', '#54bcf8'], [id, '#2266aa']]),
    originalLegendOrder: ['CDS', id] };
  assert.deepEqual(legendRowRules('other proteins', otherRows), []);
  assert.deepEqual(legendRowRules(id, otherRows), [other]);
});

test('a rule captioned like a generated row commits, and is edited through, its suffixed row', async () => {
  const s = setup();
  const trna = { type: 'tRNA', svg_id: 'trna', record_key: 'record-1', biological_feature_id: 'trna', qualifiers: { product: ['tRNA-Phe'] } };
  s.state.extractedFeatures.value = [{ type: 'CDS', svg_id: 'cds', record_key: 'record-1', biological_feature_id: 'cds', qualifiers: { gene: ['a'] } }, trna];
  s.state.originalLegendOrder = { value: ['CDS', 'tRNA'] };
  s.state.legendEntries.value = [
    { caption: 'CDS', originalCaption: 'CDS', color: '#54bcf8' },
    { caption: 'tRNA', originalCaption: 'tRNA', color: '#e8b441' }
  ];
  s.state.svgContainer = mounted([['CDS', '#54bcf8'], ['tRNA', '#e8b441']]);
  let intents = null;
  s.setLegendPreparation(async (next) => { intents = next; });
  const rule = { feat: 'tRNA', qual: 'product', val: '.*', color: '#ff0000', cap: 'CDS' };
  assert.equal(await s.actions.commitSpecificRules(() => [rule]), true);
  // The row's key is never drawn: the row is named by the rule's caption.
  const ruleRow = 'rule:["tRNA","product",".*"]';
  assert.deepEqual(intents, [{ caption: ruleRow, color: '#ff0000', name: 'CDS' }]);
  assert.deepEqual(s.state.manualSpecificRules.map((row) => row.cap), ['CDS'], 'the rule keeps its caption');

  // The Result Generate drew: the generated CDS row and the rule's row.
  s.state.originalLegendOrder.value = ['CDS', ruleRow];
  s.state.legendEntries.value = [
    { caption: 'CDS', originalCaption: 'CDS', color: '#54bcf8' },
    { caption: ruleRow, originalCaption: ruleRow, color: '#ff0000' }
  ];
  s.state.svgContainer = mounted([['CDS', '#54bcf8'], [ruleRow, '#ff0000']]);
  assert.equal(s.actions.getEffectiveLegendCaption(trna), ruleRow);
  assert.deepEqual(s.actions.getLegendRowRules(s.view.activeDrawing(), 'CDS'), []);
  assert.deepEqual(s.actions.getLegendRowRules(s.view.activeDrawing(), ruleRow), s.state.manualSpecificRules);
  // OV-3804 (R15): the rules of a row are those of the drawing the action resolved, never a second read of the
  // shown drawing.
  const resolved = { ...s.view.activeDrawing(), manualSpecificRules: [...s.state.manualSpecificRules] };
  const shownRules = s.state.manualSpecificRules.splice(0);
  assert.deepEqual(s.actions.getLegendRowRules(resolved, ruleRow), resolved.manualSpecificRules, 'the resolved drawing\'s rules');
  s.state.manualSpecificRules.push(...shownRules);

  // Recoloring the rule keeps its row (the key is the selector's id) in the new color.
  assert.equal(await s.actions.commitSpecificRules(() => [{ ...rule, color: '#00ff00' }]), true);
  assert.deepEqual([...s.ownedKeys()], [ruleRow]);
  assert.deepEqual(intents, [{ caption: ruleRow, color: '#00ff00', name: 'CDS' }]);
});

// A caption written in two colors is two rows, each under its own key. A
// feature belongs to the row of its rule; the next test covers a feature with only a color edit.
test('a feature of a caption written in two colors belongs to the row of its color', () => {
  const s = setup();
  s.state.manualSpecificRules.push(...rules.map((rule) => ({ ...rule })));
  const [a, b] = s.state.extractedFeatures.value;
  const keys = s.state.manualSpecificRules.map(ruleKey);
  const matches = [[0], [1]];
  recordColorMatches(s.request, [a, b], keys, (index) => ({ matched: matches[index], priorities: matches[index].map(() => 0) }));
  const rowA = 'rule:["CDS","gene","a"]', rowB = 'rule:["CDS","gene","b"]';
  s.state.originalLegendOrder = { value: [rowA, rowB] };
  s.state.svgContainer = mounted([[rowA, '#112233'], [rowB, '#445566']]);
  const captionOf = s.actions.effectiveLegendCaptions();
  assert.deepEqual([a, b].map(captionOf), [rowA, rowB]);
});
// A feature with only a color edit of the caption and color of rule b (its rule match not known) belongs to b's
// row: `effectiveLegendCaptions` keys it by b's rule row, not by the id of a selector-less pseudo rule
// (`rule:["","",""]`, rule-actions.js `legendCaption({ cap, color })`) (OV-3814).
test('a feature with only a color edit of a caption written in two colors belongs to the row of its color', () => {
  const s = setup();
  s.state.manualSpecificRules.push(...rules.map((rule) => ({ ...rule })));
  const [a, b] = s.state.extractedFeatures.value;
  const edited = { type: 'CDS', svg_id: 'c', record_key: 'record-1', biological_feature_id: 'c', qualifiers: { gene: ['c'] } };
  s.state.extractedFeatures.value.push(edited);
  const keys = s.state.manualSpecificRules.map(ruleKey);
  const matches = [[0], [1], []];
  recordColorMatches(s.request, [a, b, edited], keys, (index) => ({ matched: matches[index], priorities: matches[index].map(() => 0) }));
  s.state.featureColorOverrides['record-1\u0000c'] = { color: '#445566', caption: 'Shared' };
  const rowA = 'rule:["CDS","gene","a"]', rowB = 'rule:["CDS","gene","b"]';
  s.state.originalLegendOrder = { value: [rowA, rowB] };
  s.state.svgContainer = mounted([[rowA, '#112233'], [rowB, '#445566']]);
  const captionOf = s.actions.effectiveLegendCaptions();
  assert.equal(captionOf(edited), rowB);
});

// A feature that a captioned rule matches and whose color edit names another
// row: Python ranks the edit's `hash` rule above a qualifier rule whatever the
// table order (`iter_specific_color_rules`), so it draws the feature in the
// edit's row (tests/test_specific_color_captions.py), and so does the editor. Once the
// user deletes the `hash` rule, the commit rewrites the edit to the rule that still
// matches (`refreshFeatureOverrides`), and Python and the editor (the compile's row,
// OV-4521) put the feature in that rule's row; no edit keeps a row no rule draws
// (Load reads an older Reset rule's edit away with its rule, OV-4523).
test('a color edit over a matching captioned rule puts its feature in the row Generate draws it in', async () => {
  const s = setup();
  const feature = {
    type: 'CDS', svg_id: 'f1_record_1', record_key: 'record-1', biological_feature_id: 'f1_record_1', stable_feature_id: 'f1', record_id: 'TESTA',
    selector: { type: 'CDS', start: 300, end: 600, strand: '+', hash: 'f1', qualifiers: { product: ['ribosomal protein L2'] } },
    qualifiers: { product: ['ribosomal protein L2'] }
  };
  s.state.extractedFeatures.value = [feature];
  const ribosomal = { feat: 'CDS', qual: 'product', val: 'ribosomal', color: '#aa0000', cap: 'Ribosomal' };
  const edit = { feat: 'CDS', ...s.actions.getFeatureQualifier(feature), color: '#00bb00', cap: 'Edited' };
  assert.equal(await s.actions.commitSpecificRules(() => [{ ...ribosomal }, { ...edit }]), true);
  const [key] = Object.keys(s.state.featureColorOverrides);
  assert.deepEqual(s.state.featureColorOverrides[key], { color: '#00bb00', caption: 'Edited' });
  const editRow = 'rule:["CDS","hash","f1"]';
  s.state.svgContainer = mounted([[editRow, '#00bb00']]);
  assert.equal(s.actions.getEffectiveLegendCaption(feature), editRow);

  assert.equal(await s.actions.commitSpecificRules(() => [{ ...ribosomal }]), true);
  assert.deepEqual(s.state.featureColorOverrides[key], { color: '#aa0000', caption: 'Ribosomal' });
  const ribosomalRow = 'rule:["CDS","product","ribosomal"]';
  s.state.svgContainer = mounted([[ribosomalRow, '#aa0000']]);
  assert.equal(s.actions.getEffectiveLegendCaption(feature), ribosomalRow);
});

// OV-308 (OV-306 on the commit path): Python draws no row for a feature type
// once a rule captioned with that type colors a feature, so the rule draws the
// row under the type's name in its own color. The commit adds that row, not
// "<type> [<hex>]", and replaces the type's row Python drew, which it owns.
test('a rule captioned with its own feature type commits the type\'s row in its color', async () => {
  const s = setup();
  // A row of Python's holds no color: its Result's swatch is its color (OV-282).
  s.state.originalLegendOrder = { value: ['CDS'] };
  s.state.originalLegendColors = { value: { CDS: '#54bcf8' } };
  s.state.legendEntries.value = [{ caption: 'CDS', originalCaption: 'CDS' }];
  s.state.svgContainer = mounted([['CDS', '#54bcf8']]);
  let intents = null;
  s.setLegendPreparation(async (next) => { intents = next; });
  const rule = { feat: 'CDS', qual: 'gene', val: '.', color: '#c83366', cap: 'CDS' };
  assert.equal(await s.actions.commitSpecificRules(() => [rule]), true);
  assert.deepEqual(intents, [{ caption: 'rule:["CDS","gene","."]', color: '#c83366', name: 'CDS' }]);
  assert.deepEqual([...s.ownedKeys()], ['CDS'], 'the commit owns the type\'s row');
});

// V-OD27: the commit tells the Legend owner each type's default row in the next table, by which a renamed type row
// the commit stops drawing keeps its name dormant: a captioned rule for some CDS leaves the others in "other
// proteins"; a rule that takes every CDS (a whole-row Merge) leaves CDS no default row.
test('a rule commit gives the Legend owner the default row each type keeps in the next table', async () => {
  for (const [val, row] of [['^a$', 'other proteins'], ['.', null]]) {
    const s = setup();
    s.state.originalLegendOrder = { value: ['CDS'] };
    s.state.originalLegendColors = { value: { CDS: '#54bcf8' } };
    s.state.legendEntries.value = [{ caption: 'Coding', originalCaption: 'CDS' }];
    s.state.svgContainer = mounted([['CDS', '#54bcf8']]);
    s.setLegendPreparation(async () => {});
    assert.equal(await s.actions.commitSpecificRules(() => [{ feat: 'CDS', qual: 'gene', val, color: '#ff0000', cap: 'Marker' }]), true);
    assert.deepEqual([...s.ownedKeys()], ['CDS'], `${val}: the commit takes the CDS row`);
    assert.equal(s.defaultRowOf()('CDS'), row, val);
  }
});

// OV-310: the commit owns the listed row of a Python row its rules take by
// the row's key, whatever color the row shows: a Legend color on the type's
// row is no other row of that caption.
test('a rule captioned with its own feature type commits while the type\'s row shows a Legend color', async () => {
  const s = setup();
  const ref = (value) => ({ value });
  Object.assign(s.state, {
    originalLegendOrder: ref(['CDS']), deletedLegendEntries: ref([]), dormantLegendEntries: ref([]),
    originalLegendColors: ref({}), legendStrokeOverrides: {}, legendColorOverrides: { CDS: '#ff8800' }, adv: {},
    selectedResultIndex: ref(0), svgContainer: mounted([['CDS', '#54bcf8']])
  });
  s.state.legendEntries.value = [{ caption: 'CDS', originalCaption: 'CDS', color: '#ff8800' }];
  let intents = null;
  s.setLegendPreparation(async (next) => { intents = next; });
  const rule = { feat: 'CDS', qual: 'gene', val: '.', color: '#c83366', cap: 'CDS' };
  assert.equal(await s.actions.commitSpecificRules(() => [rule]), true);
  assert.deepEqual(intents, [{ caption: 'rule:["CDS","gene","."]', color: '#c83366', name: 'CDS' }]);
  assert.deepEqual([...s.ownedKeys()], ['CDS'], 'the listed row, by its key');
  // The Legend preparation, which runs before the rule transition retires the Legend color (OV-61),
  // owns that row and updates it.
  s.state.legendEntries.value = [{ caption: 'CDS', originalCaption: 'CDS' }];
  const { view } = s;
  setLegendColor(view.activeDrawing().slices.paint, 'CDS', '#ff8800');
  const legend = createLegendManager({
    state: view, commitLegendRowRules: () => true, readLegendRowColors: (drawing) => displayedLegendRowColors(view, drawing, [])
  });
  const prepared = await legend.prepareFileLegendEntries(intents, { ownedKeys: s.ownedKeys() });
  // The rule draws its own row (its selector's id); the CDS row it takes every feature of is left out, not updated.
  assert.deepEqual(Object.fromEntries(Object.entries(prepared.diff).map(([k, v]) => [k, v.map(({ caption, color }) => ({ caption, color }))])), {
    add: [{ caption: 'rule:["CDS","gene","."]', color: '#c83366' }], update: [], unchanged: [],
    remove: [{ caption: 'CDS', color: '#ff8800' }]
  });
});

// OV-282 (D-26): a palette switch that no Generate drew yet leaves the swatch
// Python drew in the CDS row's record; the row shows the new palette color
// (`displayedLegendRowColors`). The Legend preparation and Restore read the
// color the row shows, never the recorded copy.
const paletteSwitched = (s, { listed = [], deleted = [] } = {}) => {
  const ref = (value) => ({ value });
  Object.assign(s.state, {
    originalLegendOrder: ref(['CDS']), deletedLegendEntries: ref(deleted), dormantLegendEntries: ref([]),
    originalLegendColors: ref({ CDS: '#54bcf8' }), legendStrokeOverrides: {}, legendColorOverrides: {}, adv: {},
    selectedResultIndex: ref(0), svgContainer: mounted([['CDS', '#54bcf8']]), svgContent: ref('<svg/>'),
    paletteDefinitions: ref({ default: { CDS: '#54bcf8' }, forest: { CDS: '#2e7d32' } }),
    appliedPaletteName: ref('forest'), appliedPaletteColors: ref({})
  });
  s.state.legendEntries.value = listed;
  const view = withDrawings(s.state);
  const legend = createLegendManager({
    state: view, commitLegendRowRules: () => true, readLegendRowColors: (drawing) => displayedLegendRowColors(view, drawing, [])
  });
  return { view, legend };
};
const recordedCds = () => ({ caption: 'CDS', originalCaption: 'CDS', color: '#54bcf8', featureIds: [] });

// The commit owns the listed row its rule takes by its key, and the Legend
// preparation updates the row from the palette color it shows.
test('a rule that takes a palette row after a palette switch owns the row in the color it shows', async () => {
  const s = setup();
  const { legend } = paletteSwitched(s, { listed: [recordedCds()] });
  let intents = null;
  s.setLegendPreparation(async (next) => { intents = next; });
  const rule = { feat: 'CDS', qual: 'gene', val: '.', color: '#c83366', cap: 'CDS' };
  assert.equal(await s.actions.commitSpecificRules(() => [rule]), true);
  assert.deepEqual([...s.ownedKeys()], ['CDS'], 'the row the rule takes, by its key');
  // The preparation runs before the rule transition: the table and the row as they were.
  s.state.manualSpecificRules.length = 0;
  s.state.legendEntries.value = [recordedCds()];
  const prepared = await legend.prepareFileLegendEntries(intents, { ownedKeys: s.ownedKeys() });
  // The rule draws its own row (its selector's id); the CDS row it takes every feature of is left out, not updated.
  assert.deepEqual(Object.fromEntries(Object.entries(prepared.diff).map(([k, v]) => [k, v.map(({ caption, color }) => ({ caption, color }))])), {
    add: [{ caption: 'rule:["CDS","gene","."]', color: '#c83366' }], update: [], unchanged: [],
    remove: [{ caption: 'CDS', color: '#2e7d32' }]
  });
});

// OV-644: a rule row of a palette row's key in the palette color that row
// shows is that row (no LEGEND_ROW_CONFLICT), also when the row holds the
// swatch a Session written before Session 51 recorded; the row then holds no
// color and shows the color of the rule that draws it (OV-282).
test('a rule row in the color a palette row shows after a palette switch is no Legend row conflict', async () => {
  const s = setup();
  const { view, legend } = paletteSwitched(s, { listed: [recordedCds()] });
  const prepared = await legend.prepareFileLegendEntries([{ caption: 'CDS', color: '#2e7d32' }]);
  assert.deepEqual(prepared.diff.unchanged.map(({ caption, color }) => ({ caption, color })), [{ caption: 'CDS', color: '#2e7d32' }]);
  assert.equal(prepared.apply(), null);
  const shown = displayedLegendRowColors(view, view.activeDrawing(), []);
  assert.deepEqual(view.activeDrawing().legendEntries.value.map((entry) => [entry.caption, shown.listed(entry)]), [['CDS', '#2e7d32']]);
  // A rule row in another color than the row shows still stops the commit.
  s.state.legendEntries.value = [recordedCds()];
  await assert.rejects(legend.prepareFileLegendEntries([{ caption: 'CDS', color: '#54bcf8' }]),
    (error) => error.code === 'LEGEND_ROW_CONFLICT');
});

// OV-2265: a rule row with a Legend color of its own (a type row's Legend
// color that a Legend name kept on the row it re-keyed) shows that color, as
// Generate draws it. A commit that leaves the row's rules alone keeps the row
// and its color; a commit that recolors the row's rule recolors the row and
// retires that color (OV-61). Neither is a Legend row conflict (OV-644).
const TRNA_ROW = 'rule:["CDS","gene","^a$"]';
const WALK_ROW = 'rule:["CDS","gene","^b$"]';
const ownColorRow = () => {
  const s = setup();
  const { legend } = paletteSwitched(s);
  const trna = { feat: 'CDS', qual: 'gene', val: '^a$', color: '#c83366', cap: 'tRNA' };
  const group = { feat: 'CDS', qual: 'gene', val: '^b$', color: '#d3d3d3', cap: 'Walk group' };
  s.state.manualSpecificRules.push(trna, group);
  // A rule row is keyed by its selector's id, never by its caption.
  s.state.svgContainer = mounted([[TRNA_ROW, '#c83366'], [WALK_ROW, '#123456']]);
  s.state.legendColorOverrides[WALK_ROW] = '#123456';
  s.state.legendEntries.value = [
    { caption: TRNA_ROW, originalCaption: TRNA_ROW, color: '#c83366', featureIds: [] },
    { caption: WALK_ROW, originalCaption: WALK_ROW, color: '#123456', featureIds: [] }
  ];
  /** @type {{ diff: Record<string, { caption: string, color: string }[]> } | null} */
  let prepared = null;
  // The Legend owner's preparation, on the table and rows before the transition.
  s.setLegendPreparation(async (intents) => { prepared = await legend.prepareFileLegendEntries(intents, { ownedKeys: s.ownedKeys() }); });
  /** @param {string} cap @param {string} color */
  const recolor = (cap, color) => s.actions.commitSpecificRules((current, revise) => current.map((rule) => (rule.cap === cap ? revise(rule, { color }) : rule)));
  const rows = (kind) => prepared.diff[kind].map(({ caption, color }) => [caption, color]);
  return { s, recolor, rows };
};
test('a commit that leaves a rule row with a Legend color of its own keeps the row in that color (OV-2265)', async () => {
  const { s, recolor, rows } = ownColorRow();
  assert.equal(await recolor('tRNA', '#2a9d8f'), true);
  assert.deepEqual(rows('update'), [[TRNA_ROW, '#2a9d8f']]);
  assert.deepEqual(rows('unchanged'), [[WALK_ROW, '#123456']]);
  assert.equal(s.state.legendColorOverrides[WALK_ROW], '#123456', 'the row keeps its Legend color');
});
test('a commit that recolors the rule of a row with a Legend color of its own recolors the row (OV-2265, OV-61)', async () => {
  const { s, recolor, rows } = ownColorRow();
  assert.equal(await recolor('Walk group', '#ff0000'), true);
  assert.deepEqual(rows('update'), [[WALK_ROW, '#ff0000']]);
  assert.equal(Object.hasOwn(s.state.legendColorOverrides, WALK_ROW), false, 'the recolored rule retires the Legend color');
});

// PD-OI-063: Restore gives a returning row the color Generate gives it; for a
// palette row, the palette's after a switch, not the swatch it recorded.
test('Restore gives a deleted palette row the palette color it shows after a palette switch', () => {
  const s = setup();
  const { view, legend } = paletteSwitched(s, { deleted: [recordedCds()] });
  assert.deepEqual(legend.restoreDeletedLegendEntries(), ['CDS']);
  // The row returns holding no color (OV-282): it shows the palette's.
  const shown = displayedLegendRowColors(view, view.activeDrawing(), []);
  assert.deepEqual(view.activeDrawing().legendEntries.value.map((entry) => [entry.caption, entry.color, shown.listed(entry)]),
    [['CDS', undefined, '#2e7d32']]);
});

// L2 (OV-306 to OV-308 in batch): the rows the rules take are read from the
// features the displayed Result draws: a rule that colors a feature only in
// another batch Result, or a feature hidden since, takes no row of this one.
test('a rule commit owns no type row of the displayed Result for a feature it does not draw', async () => {
  const s = setup();
  const a1 = { type: 'CDS', svg_id: 'a1', record_key: 'record-1', biological_feature_id: 'a1', fill_color: '#54bcf8', qualifiers: { locus_tag: ['A1'] } };
  const fl2 = { type: 'CDS', svg_id: 'fl2', record_key: 'record-1', biological_feature_id: 'fl2', fill_color: '#54bcf8', qualifiers: { locus_tag: ['FL2'] } };
  const hidden = { type: 'CDS', svg_id: 'a2', fill_color: '#54bcf8', qualifiers: { locus_tag: ['A2'] }, record_key: 'A', biological_feature_id: 'a2' };
  s.state.extractedFeatures.value = [a1, hidden, fl2];
  s.state.results.value = [{ name: 'A', content: 'a' }, { name: 'B', content: 'b' }];
  setFeatureVisibilityOverride(editsOf(s.state.featureOverrides), hidden, 'off');
  Object.assign(s.state, {
    displayedResultMetadata: () => ({ renderedFeatureIdentities: { renderedIds: new Set(['a1', 'a2']) } }),
    originalLegendOrder: { value: ['CDS'] }, svgContainer: mounted([['CDS', '#54bcf8']])
  });
  s.state.legendEntries.value = [{ caption: 'CDS', originalCaption: 'CDS', color: '#54bcf8' }];
  s.setLegendPreparation(async () => {});
  const rule = { feat: 'CDS', qual: 'locus_tag', val: '^(FL2|A2)$', color: '#2266aa', cap: 'Group' };
  assert.equal(await s.actions.commitSpecificRules(() => [rule]), true);
  assert.deepEqual([...s.ownedKeys()], [], 'Python keeps the CDS row of the displayed Result');
});

// OV-2187: a current rule that colors no feature the displayed Result draws
// owns no row of it, so a palette row of its name and color stays; the
// commit still takes the rule's caption out of the Legend editor's record of
// added rows (`addedLegendCaptions`), as before.
test('a rule edit on a Result the rule does not color owns no row there and still clears its added caption (OV-2187)', async () => {
  // The rule colors no drawn feature, so the edit asks Color Rule Not Shown: applied anyway (OV-4245).
  const s = setup(undefined, { askChoice: async () => 'anyway' });
  const a1 = { type: 'CDS', svg_id: 'a1', record_key: 'record-1', biological_feature_id: 'a1', fill_color: '#54bcf8', qualifiers: { locus_tag: ['A1'] } };
  const a2 = { type: 'CDS', svg_id: 'a2', record_key: 'record-1', biological_feature_id: 'a2', fill_color: '#54bcf8', qualifiers: { locus_tag: ['A2'] } };
  s.state.extractedFeatures.value = [a1, a2];
  s.state.results.value = [{ name: 'A', content: 'a' }, { name: 'B', content: 'b' }];
  Object.assign(s.state, {
    displayedResultMetadata: () => ({ renderedFeatureIdentities: { renderedIds: new Set(['a1']) } }),
    originalLegendOrder: { value: ['CDS'] }, svgContainer: mounted([['CDS', '#54bcf8']])
  });
  s.state.legendEntries.value = [{ caption: 'CDS', originalCaption: 'CDS', color: '#54bcf8' }];
  s.setLegendPreparation(async () => {});
  assert.equal(await s.actions.commitSpecificRules(() => [{ feat: 'CDS', qual: 'locus_tag', val: '^A2$', color: '#54bcf8', cap: 'CDS' }]), true);
  s.state.addedLegendCaptions.value = new Set(['rule:["CDS","locus_tag","^A2$"]', 'Independent manual legend']);
  await s.actions.setSpecificRuleField(0, 'cap', 'Other');
  assert.deepEqual([...s.ownedKeys()], [], 'the palette CDS row is not the rule\'s');
  assert.deepEqual([...s.state.addedLegendCaptions.value], ['Independent manual legend'], 'the rule\'s row key leaves the added rows');
});

// The commit names the rows the current rules own by the key the displayed
// Result draws each one in (`ruleLegendCaptions`, as the Legend panel keys
// them), and the Legend preparation owns a listed row by that key alone. A
// rule captioned like the palette's tRNA row is drawn under its selector's id,
// `TRNA_ROW`, beside that row.
const paletteNamedRule = (s, rows) => {
  const ref = (value) => ({ value });
  s.state.extractedFeatures.value = [
    { type: 'CDS', svg_id: 'a', record_key: 'record-1', biological_feature_id: 'a', fill_color: '#ff0000', qualifiers: { gene: ['a'] } },
    { type: 'CDS', svg_id: 'b', record_key: 'record-1', biological_feature_id: 'b', fill_color: '#54bcf8', qualifiers: { gene: ['b'] } },
    { type: 'tRNA', svg_id: 't', record_key: 'record-1', biological_feature_id: 't', fill_color: '#e6194b', qualifiers: { gene: ['t'] } }
  ];
  Object.assign(s.state, {
    originalLegendOrder: ref(rows.map(([key]) => key)), deletedLegendEntries: ref([]), dormantLegendEntries: ref([]),
    originalLegendColors: ref(Object.fromEntries(rows)), legendStrokeOverrides: {}, legendColorOverrides: {}, adv: {},
    selectedResultIndex: ref(0), svgContainer: mounted(rows), svgContent: ref('<svg/>')
  });
  s.state.manualSpecificRules.push({ feat: 'CDS', qual: 'gene', val: '^a$', color: '#ff0000', cap: 'tRNA' });
  s.state.legendEntries.value = rows.map(([key]) => ({ caption: key, originalCaption: key }));
  const { view } = s;
  const legend = createLegendManager({
    state: view, commitLegendRowRules: () => true, readLegendRowColors: (drawing) => displayedLegendRowColors(view, drawing, [])
  });
  /** @type {{ diff: Record<string, { caption: string, color: string }[]> } | null} */
  let prepared = null;
  // The Legend owner's preparation, on the table and rows before the transition.
  s.setLegendPreparation(async (intents) => { prepared = await legend.prepareFileLegendEntries(intents, { ownedKeys: s.ownedKeys() }); });
  return { rows: (kind) => prepared.diff[kind].map(({ caption, color }) => [caption, color]) };
};
// A rule row keeps its key across a recolor, also to the color of the palette row
// of its name: no rule row joins another row by written name before the edits
// (receipt legend.row-identity B, which retires PD-OI-066's join), so the commit
// recolors the rule's row and leaves the palette row alone.
test('a rule named like a palette row and recolored to its color keeps its own row', async () => {
  const s = setup();
  const { rows } = paletteNamedRule(s, [[TRNA_ROW, '#ff0000'], ['tRNA', '#e6194b']]);
  assert.equal(await s.actions.commitSpecificRules((current, revise) => current.map((rule) => revise(rule, { color: '#e6194b' }))), true);
  assert.deepEqual([...s.ownedKeys()], [TRNA_ROW], 'the row the rule draws, by the key the Result draws it in');
  assert.deepEqual(rows('remove'), []);
  assert.deepEqual(rows('update'), [[TRNA_ROW, '#e6194b']], 'the rule\'s row in its new color');
  assert.deepEqual(['add', 'update', 'remove', 'unchanged'].flatMap(rows).filter(([key]) => key === 'tRNA'), [],
    'the palette row stays its own row, which the commit leaves alone');
});
// Another rule takes the features of the palette's tRNA row, so Generate
// draws no tRNA type row; the rule named like that row keeps its own key (the
// receipt retires PD-OI-066's move of it to the type row's key "tRNA").
test('a rule that takes the palette row named like another rule leaves that rule its row', async () => {
  const s = setup();
  const { rows } = paletteNamedRule(s, [['CDS', '#54bcf8'], [TRNA_ROW, '#ff0000'], ['tRNA', '#e6194b']]);
  const marker = { feat: 'tRNA', qual: 'gene', val: '.', color: '#00aa00', cap: 'Marker' };
  assert.equal(await s.actions.commitSpecificRules((current) => [...current, marker]), true);
  assert.equal(s.ownedKeys().has(TRNA_ROW), true, 'the row the rule draws, by the key the Result draws it in');
  assert.deepEqual(rows('remove').filter(([key]) => key.startsWith('tRNA')), [['tRNA', '#e6194b']], 'the type row the rule takes');
  assert.deepEqual(rows('update'), []);
  assert.deepEqual(rows('unchanged').filter(([key]) => key === TRNA_ROW), [[TRNA_ROW, '#ff0000']]);
  assert.deepEqual(rows('add'), [[ruleRowId(marker), '#00aa00']]);
});
// A candidate rule of the same caption must not change the key of the row a
// current rule draws: the commit owns it as `TRNA_ROW`, the key the displayed
// Result draws it in, and keeps it; the new rule draws its own row.
test('a rule added in a palette row\'s color beside a rule named like that row keeps the key of that rule\'s row', async () => {
  const s = setup();
  const { rows } = paletteNamedRule(s, [['CDS', '#54bcf8'], [TRNA_ROW, '#ff0000'], ['tRNA', '#e6194b']]);
  const added = { feat: 'CDS', qual: 'gene', val: '^b$', color: '#e6194b', cap: 'tRNA' };
  assert.equal(await s.actions.commitSpecificRules((current) => [...current, added]), true);
  assert.equal(s.ownedKeys().has(TRNA_ROW), true, 'the row the rule draws, by the key the Result draws it in');
  assert.deepEqual(rows('unchanged'), [[TRNA_ROW, '#ff0000']]);
  assert.deepEqual(rows('add'), [[ruleRowId(added), '#e6194b']]);
});

// A rule captioned like a palette type's row and colored like it joins that row in Generate, which draws the
// rows by Python's order (a type's captioned rules, then its own row). These cases commit through the real Legend
// preparation and compare the live Legend keys with the keys `gbdraw circular` draws for the same rules (the CLI,
// since Generate runs it). `rows` are the keys and colors before the commit.
const ft = { type: 'tRNA', svg_id: 't', record_key: 'record-1', biological_feature_id: 't', fill_color: '#e6194b', qualifiers: { gene: ['t'] } };
const fa = { type: 'CDS', svg_id: 'a', record_key: 'record-1', biological_feature_id: 'a', fill_color: '#ff0000', qualifiers: { gene: ['a'] } };
const fb = { type: 'CDS', svg_id: 'b', record_key: 'record-1', biological_feature_id: 'b', fill_color: '#54bcf8', qualifiers: { gene: ['b'] } };
const ruleA = { feat: 'CDS', qual: 'gene', val: '^a$', color: '#ff0000', cap: 'tRNA' };
const ruleB = { ...ruleA, val: '^b$', color: '#e6194b' };
const STROKE = { strokeColor: '#111111', strokeWidth: 3 };
// `deleted`: the rows the user deleted, [key, color]; the displayed Result's inventory has them after `rows`, and
// the Result draws them hidden, as Python draws a deleted row.
// The displayed Result and the Legend of `s`, and the Legend owner over them.
const typeRowState = async (s, { rows, features, rules, strokeOn, strokes = {}, colors = {}, deleted = [], listed = rows.map(([key]) => key), palette = { CDS: '#54bcf8', tRNA: '#e6194b' }, commitLegendRowRules = () => true }) => {
  const ref = (value) => ({ value });
  s.state.extractedFeatures.value = features;
  Object.assign(s.state, {
    appliedPaletteColors: ref({ ...palette }),
    originalLegendOrder: ref([...rows, ...deleted].map(([key]) => key)),
    deletedLegendEntries: ref(deleted.map(([key, color]) => ({ caption: key, originalCaption: key, color }))), dormantLegendEntries: ref([]),
    originalLegendColors: ref(Object.fromEntries([...rows, ...deleted])), legendStrokeOverrides: { ...strokes, [strokeOn]: { ...STROKE } },
    legendColorOverrides: { ...colors }, adv: {}, selectedResultIndex: ref(0), svgContainer: mounted([...rows, ...deleted.map(([key, color]) => [key, color, { display: 'none' }])]), svgContent: ref('<svg/>')
  });
  s.state.manualSpecificRules.push(...rules.map((rule) => ({ ...rule })));
  // The displayed Result was drawn from the current rules, so their matches are known.
  assert.equal(await s.preparation.prepare(s.state.manualSpecificRules), true);
  s.state.legendEntries.value = listed.map((key) => ({ caption: key, originalCaption: key }));
  return createLegendManager({
    state: s.view, commitLegendRowRules, readLegendRowColors: (drawing) => displayedLegendRowColors(s.view, drawing, [])
  });
};
const typeRowCommit = async ({ edit, commit = [], ...result }) => {
  const s = setup();
  const legend = await typeRowState(s, result);
  let live = null;
  // The first preparation is the commit's; applying it changes the Legend rows the commit's input reads, which
  // makes the commit prepare once more, and that second answer is not the one to read.
  s.setLegendPreparation(async (intents, options) => {
    if (live) return;
    const prepared = await legend.prepareFileLegendEntries(intents, options);
    prepared.apply();
    const drawing = s.view.activeDrawing();
    live = {
      keys: drawing.legendEntries.value.map(legendEntryKey), strokes: { ...drawing.legendStrokeOverrides },
      colors: { ...drawing.legendColorOverrides }, rekeyed: [...s.rekeyed()], owned: [...s.ownedKeys()],
      deleted: drawing.deletedLegendEntries.value.map(legendEntryKey),
      intents: intents.map((intent) => ({ ...intent }))
    };
  });
  assert.equal(await s.actions.commitSpecificRules(edit, ...commit), true);
  return live;
};
// A rule row's key is its rule's selector id (`ruleRowId`), never its caption or color: no rule row joins a type
// row, or another rule's row, by written name before the edits (receipt legend.row-identity B). The tests below
// were written for the caption keys the receipt retires ("tRNA [#ff0000]", a rule row re-keyed onto a type row's
// key it took over, OV-4040 to OV-4043, OV-4130); they now pin what stays: each row keeps its key and its records
// across a commit that adds, removes or recolors another rule, and a type row whose features a rule takes goes.
const RULE_A = ruleRowId(ruleA);
const RULE_B = ruleRowId(ruleB);
const BEFORE_A = [[RULE_A, '#ff0000'], ['other proteins', '#54bcf8'], ['tRNA', '#e6194b']];
const JOINED = [[RULE_A, '#ff0000'], [RULE_B, '#e6194b'], ['tRNA', '#e6194b']];
// OV-4040: a new rule in the palette tRNA row's name and color draws its own row; the type row keeps its key and
// its records. The rows are listed in the default order, so the new row takes the place Generate draws it in
// (OV-4137).
for (const [name, added] of [
  ['a rule in a type row\'s name and color draws its own row beside that row', ruleB],
  ['a rule of any feature type in a type row\'s name and color draws its own row beside that row', { ...ruleB, feat: '*' }]
]) {
  test(`${name} (OV-4040)`, async () => {
    const live = await typeRowCommit({ rows: BEFORE_A, features: [fa, fb, ft], rules: [ruleA], edit: (current) => [...current, added], strokeOn: 'tRNA' });
    assert.deepEqual(live.keys, [RULE_A, ruleRowId(added), 'tRNA'], 'the Legend keys of `gbdraw circular` for the same rules');
    assert.deepEqual({ ...live.strokes.tRNA }, STROKE, 'the type row keeps its stroke record');
    assert.equal(Object.hasOwn(live.strokes, ruleRowId(added)), false, 'which does not move to the rule\'s row');
  });
}
// OV-4040 with the rule in the type row's name and color written as the type color value: a tRNA rule of `palette`
// draws in the tRNA palette color, as the same rule written in that hex does, so the commit reads the same Legend
// rows, re-keyed keys, and intents (the rule's row in the applied color, never "palette").
// (A rule of `palette` colors only its own type, so it meets its type row by taking the type's features.)
test('a rule of the type color value in its type row\'s name commits as the same rule in that hex does (OV-4040)', async () => {
  const joining = { feat: 'tRNA', qual: 'gene', val: '^t$', cap: 'tRNA' };
  const read = (color) => typeRowCommit({ rows: BEFORE_A, features: [fa, fb, ft], rules: [ruleA], edit: (current) => [...current, { ...joining, color }], strokeOn: 'tRNA' });
  const byHex = await read('#e6194b');
  const byPalette = await read(TYPE_COLOR_VALUE);
  assert.deepEqual(byPalette, byHex);
  // Feature b takes no rule here, so "other proteins" stays; the rule takes every tRNA feature, so the commit takes
  // the type row "tRNA" and lists the rule's row in its place.
  assert.deepEqual(byHex.keys, [RULE_A, 'other proteins', ruleRowId(joining)]);
  assert.deepEqual(byHex.intents.map((intent) => [intent.caption, intent.color]), [[RULE_A, '#ff0000'], [ruleRowId(joining), '#e6194b']]);
  assert.equal(byPalette.intents.some((intent) => intent.color === TYPE_COLOR_VALUE), false, 'an intent is in the applied color');
});
// OV-4042: with the tRNA feature first, Python draws the type row before the rule rows; the new rule's row follows.
test('a rule in a type row\'s name and color beside a type row Python draws first draws its own row (OV-4042)', async () => {
  const live = await typeRowCommit({
    rows: [['tRNA', '#e6194b'], [RULE_A, '#ff0000'], ['other proteins', '#54bcf8']],
    features: [ft, fa, fb], rules: [ruleA], edit: (current) => [...current, ruleB], strokeOn: 'tRNA'
  });
  assert.deepEqual(live.keys, ['tRNA', RULE_A, RULE_B], 'the Legend keys of `gbdraw circular` for the same rules');
  assert.deepEqual({ ...live.strokes.tRNA }, STROKE, 'the type row keeps its stroke record');
});
// OV-4041: with rule b deleted, rule a keeps its row and its records; nothing moves to the type row.
test('deleting a rule in a type row\'s name and color keeps the other rule\'s row and its records (OV-4041)', async () => {
  const live = await typeRowCommit({
    rows: JOINED, features: [fa, { ...fb, fill_color: '#e6194b' }, ft], rules: [ruleA, ruleB],
    edit: (current) => current.filter((rule) => rule.val !== '^b$'), strokeOn: RULE_A
  });
  // `gbdraw circular` also draws "other proteins"; that default row returns with the automatic rerender.
  assert.deepEqual(live.keys.filter((key) => key !== 'other proteins'), [RULE_A, 'tRNA'], 'the Legend keys of `gbdraw circular`, without the row the rerender brings back');
  assert.deepEqual({ ...live.strokes[RULE_A] }, STROKE, 'rule a\'s stroke record stays on its row');
  assert.equal(Object.hasOwn(live.strokes, 'tRNA'), false, 'and does not move to the type row');
});
// Recoloring rule b: its row keeps its key in the new color, beside rule a's row and the type row.
test('recoloring a rule in a type row\'s name and color keeps its row\'s key', async () => {
  const live = await typeRowCommit({
    rows: JOINED, features: [fa, { ...fb, fill_color: '#e6194b' }, ft], rules: [ruleA, ruleB],
    edit: (current, revise) => current.map((rule) => (rule.val === '^b$' ? revise(rule, { color: '#00aa00' }) : rule)), strokeOn: RULE_A
  });
  assert.deepEqual(live.keys, [RULE_A, RULE_B, 'tRNA'], 'the Legend keys of `gbdraw circular`');
  assert.deepEqual(live.rekeyed, [], 'a recolor moves no key');
  assert.deepEqual({ ...live.strokes[RULE_A] }, STROKE);
});
// OV-4043: rule H takes every tRNA feature, so the candidate table draws no tRNA type row while the current one does
// (or the converse). Rule G's row keeps its key and its records either way.
const ruleH = { feat: 'tRNA', qual: 'gene', val: '^t$', color: '#00aa00', cap: 'x' };
const RULE_H = ruleRowId(ruleH);
test('deleting the rule that took a type row\'s features keeps another rule\'s row and its records (OV-4043)', async () => {
  const live = await typeRowCommit({
    rows: [[RULE_A, '#ff0000'], ['other proteins', '#54bcf8'], [RULE_H, '#00aa00']], features: [fa, fb, { ...ft, fill_color: '#00aa00' }],
    rules: [ruleA, ruleH], edit: (current) => current.filter((rule) => rule.cap !== 'x'), strokeOn: RULE_A
  });
  // `gbdraw circular` draws rule G's row, "other proteins" and "tRNA"; the type row "tRNA" returns with the
  // automatic rerender, and rule H's row goes.
  assert.deepEqual(live.keys, [RULE_A, 'other proteins'], 'rule G\'s row by the key of `gbdraw circular`, in its order');
  assert.deepEqual({ ...live.strokes[RULE_A] }, STROKE, 'rule G\'s stroke record stays on its row');
  assert.equal(Object.hasOwn(live.strokes, 'tRNA'), false, 'and does not move to the type row');
});
// The commit takes the type row whose features rule H takes (OV-310); rule G's row keeps its key, its place and its
// records.
test('adding a rule that takes a type row\'s features keeps another rule\'s row and takes the type row (OV-4043)', async () => {
  const typeRowStroke = { strokeColor: '#222222', strokeWidth: 1 };
  const live = await typeRowCommit({
    rows: [[RULE_A, '#ff0000'], ['other proteins', '#54bcf8'], ['tRNA', '#e6194b']], features: [fa, fb, ft],
    rules: [ruleA], edit: (current) => [...current, ruleH], strokeOn: RULE_A, strokes: { tRNA: typeRowStroke }
  });
  assert.deepEqual(live.rekeyed, [], 'rule G\'s row keeps its key');
  assert.equal(live.owned.includes('tRNA'), true, 'the type row the rule takes is the commit\'s');
  assert.deepEqual(live.keys, [RULE_A, 'other proteins', RULE_H], 'the Legend keys of `gbdraw circular`, in its order');
  assert.deepEqual({ ...live.strokes[RULE_A] }, STROKE, 'rule G\'s stroke record stays on its row');
});
// The rule owner's commit through the real Legend preparation, read from the drawing after the commit (the first
// preparation is the commit's, as in `typeRowCommit`).
const committedLegend = async ({ edit, ...result }) => {
  const s = setup();
  const legend = await typeRowState(s, result);
  let prepared = false;
  s.setLegendPreparation(async (intents, options) => {
    if (prepared) return;
    prepared = true;
    (await legend.prepareFileLegendEntries(intents, options)).apply();
  });
  assert.equal(await s.actions.commitSpecificRules(edit), true);
  const drawing = s.view.activeDrawing();
  return { strokes: { ...drawing.legendStrokeOverrides }, deleted: drawing.deletedLegendEntries.value.map(legendEntryKey) };
};
// OV-4044: a type row's records were keyed by the row key a rule's row took over while rule H drew every tRNA
// feature, so adding H dropped the type row's stroke and deleting H gave the type row back without it. Each row keeps
// its own records now; on origin/dev 144427066 the same commits leave "tRNA" without a stroke (FX6 probe log).
test('adding then deleting a rule that takes a type row\'s features gives the type row back its stroke (OV-4044)', async () => {
  const typeRowStroke = { strokeColor: '#222222', strokeWidth: 1 };
  const added = await committedLegend({
    rows: [[RULE_A, '#ff0000'], ['other proteins', '#54bcf8'], ['tRNA', '#e6194b']], features: [fa, fb, ft],
    rules: [ruleA], edit: (current) => [...current, ruleH], strokeOn: RULE_A, strokes: { tRNA: typeRowStroke }
  });
  assert.deepEqual(added.strokes.tRNA, typeRowStroke, 'the type row no rule draws now keeps its stroke');
  const removed = await committedLegend({
    rows: [[RULE_A, '#ff0000'], ['other proteins', '#54bcf8'], [RULE_H, '#00aa00']], features: [fa, fb, { ...ft, fill_color: '#00aa00' }],
    rules: [ruleA, ruleH], edit: (current) => current.filter((rule) => rule.cap !== 'x'), strokeOn: RULE_A, strokes: added.strokes
  });
  assert.deepEqual(removed.strokes.tRNA, typeRowStroke, 'the type row is drawn again with its stroke');
  assert.deepEqual(removed.strokes[RULE_A], STROKE, 'and rule G\'s row keeps its own');
});
// OV-3812: deleting a rule's Legend row, removing the rule, then adding another rule whose row took the same key (its
// caption) left the deletion hiding the new row, which the user never deleted. The keys here are the ones the
// Web gives the rules' rows (`resultsRuleRowKeys`), so this case runs as written on origin/dev, where it fails.
test('a removed rule\'s row deletion does not hide a later rule\'s row (OV-3812)', async () => {
  const gene = (name) => ({ type: 'CDS', svg_id: name, fill_color: '#ff0000', qualifiers: { gene: [name] } });
  const features = [gene('ND1'), gene('COX1')];
  const nd1 = { feat: 'CDS', qual: 'gene', val: '^ND1$', color: '#ff0000', cap: 'alpha' };
  const cox1 = { ...nd1, val: '^COX1$' };
  const rowKeyOf = (rule) => [...resultsRuleRowKeys(resultLegendRowContexts({ rules: [rule], originalLegendOrder: [] },
    { renderedFeaturesByResult: [features], palette: { CDS: '#54bcf8' } }))][0];
  const removed = await committedLegend({
    rows: [['other proteins', '#54bcf8']], deleted: [[rowKeyOf(nd1), '#ff0000']], features, rules: [nd1], edit: () => [],
    strokeOn: 'other proteins'
  });
  const added = await committedLegend({
    rows: [['other proteins', '#54bcf8']], deleted: removed.deleted.map((key) => [key, '#ff0000']), features, rules: [],
    edit: () => [cox1], strokeOn: 'other proteins'
  });
  assert.equal(added.deleted.includes(rowKeyOf(cox1)), false, 'no deletion record hides the new rule\'s row');
});
// OV-1486 (PD-OI-063): removing the only captioned CDS rule from a sorted Legend gives the CDS type its own row back
// ("other proteins" becomes "CDS"). The type still draws a row, so the commit does not take its listed row: the row
// stays listed in its sorted place with its records. The commit leaves the record of the user's order as the Sort
// wrote it (this case starts without one; the browser case of OV-1486 sorts first). The returning "CDS" row follows the
// listed rows, as Python ignores a listed key it does not draw.
test('removing a rule keeps the listed row of the type it gives back in a sorted Legend (OV-1486)', async () => {
  const alphaRule = { feat: 'CDS', qual: 'gene', val: '^a$', color: '#ff0000', cap: 'alpha' };
  const ALPHA = ruleRowId(alphaRule);
  const live = await typeRowCommit({
    rows: [[ALPHA, '#ff0000'], ['other proteins', '#54bcf8'], ['tRNA', '#e6194b']], listed: ['tRNA', 'other proteins', ALPHA],
    features: [fa, fb, ft], rules: [alphaRule], edit: (current) => current.filter((rule) => rule.cap !== 'alpha'), strokeOn: 'other proteins'
  });
  assert.equal(live.owned.includes('other proteins'), false, 'the commit does not take the CDS type\'s row');
  assert.deepEqual(live.keys, ['tRNA', 'other proteins'], 'the CDS type\'s row stays listed in its sorted place');
  assert.deepEqual({ ...live.strokes['other proteins'] }, STROKE, 'and its records');
});
// OV-4130: a deletion hides a row by its key. With the type row "tRNA" deleted, adding rule H takes that row's
// features: rule G's row, which the user never deleted, stays listed under its own key.
test('adding a rule that takes a deleted type row\'s features keeps another rule\'s row listed (OV-4130)', async () => {
  const live = await typeRowCommit({
    rows: [[RULE_A, '#ff0000'], ['other proteins', '#54bcf8']], deleted: [['tRNA', '#e6194b']], features: [fa, fb, ft],
    rules: [ruleA], edit: (current) => [...current, ruleH], strokeOn: RULE_A
  });
  assert.deepEqual(live.rekeyed, [], 'rule G\'s row keeps its key');
  assert.deepEqual(live.keys, [RULE_A, 'other proteins', RULE_H], 'rule G\'s row stays listed under that key');
  assert.deepEqual({ ...live.strokes[RULE_A] }, STROKE, 'with its stroke record');
  assert.deepEqual(live.deleted, ['tRNA'], 'and the type row stays deleted');
});
// A deleted rule row stays deleted under its key when a commit takes a type row beside it.
test('adding a rule that takes a type row\'s features keeps a deleted rule row deleted (OV-4130)', async () => {
  const live = await typeRowCommit({
    rows: [['other proteins', '#54bcf8'], ['tRNA', '#e6194b']], deleted: [[RULE_A, '#ff0000']], features: [fa, fb, ft],
    rules: [ruleA], edit: (current) => [...current, ruleH], strokeOn: RULE_A
  });
  assert.deepEqual(live.rekeyed, []);
  assert.deepEqual(live.deleted, [RULE_A], 'the deletion stays on rule G\'s row');
  assert.deepEqual(live.keys, ['other proteins', RULE_H], 'rule G\'s row is not listed, and the type row the rule takes goes');
  assert.deepEqual({ ...live.strokes[RULE_A] }, STROKE, 'rule G\'s stroke record stays on its row');
});
// The commit writes the Legend rows in its History step: Undo lists the type row the commit took again.
test('Undo of a commit that takes a deleted type row\'s features restores the Legend rows (OV-4130)', () => withDocument(async () => {
  let legend = null;
  /** @param {Record<string, any>} state */
  const snapshot = (state) => () => structuredClone({
    rules: state.manualSpecificRules, entries: state.legendEntries.value, deleted: state.deletedLegendEntries.value
  });
  /** @param {Record<string, any>} state */
  const restore = (state) => ({ rules, entries, deleted }) => {
    state.manualSpecificRules.splice(0, Infinity, ...structuredClone(rules));
    state.legendEntries.value = structuredClone(entries);
    state.deletedLegendEntries.value = structuredClone(deleted);
  };
  const s = setup(undefined, {
    createHistory: (state) => createHistoryManager({
      buildIntent: snapshot(state), applyIntent: restore(state), buildCheckpoint: snapshot(state), applyCheckpoint: restore(state)
    }),
    prepareFileLegendEntries: (...args) => legend.prepareFileLegendEntries(...args)
  });
  legend = await typeRowState(s, {
    rows: [[RULE_A, '#ff0000'], ['other proteins', '#54bcf8']], deleted: [['tRNA', '#e6194b']], features: [fa, fb, ft],
    rules: [ruleA], strokeOn: RULE_A
  });
  await s.history.initializeIntentBaseline();
  assert.equal(await s.actions.commitSpecificRules((current) => [...current, ruleH]), true);
  assert.deepEqual(s.state.legendEntries.value.map(legendEntryKey), [RULE_A, 'other proteins', RULE_H]);
  assert.deepEqual(s.state.deletedLegendEntries.value.map(legendEntryKey), ['tRNA']);
  await s.history.undo();
  assert.deepEqual(s.state.manualSpecificRules.map((rule) => rule.cap), ['tRNA']);
  assert.deepEqual(s.state.legendEntries.value.map(legendEntryKey), [RULE_A, 'other proteins']);
  assert.deepEqual(s.state.deletedLegendEntries.value.map(legendEntryKey), ['tRNA'], 'Undo keeps the type row deleted');
}));
// A deleted rule row and a listed one whose rules a recolor gives one name and color: the merge of one name and one
// swatch runs after the edits, on the rows drawn, so the deleted row stays deleted under its key and the listed one
// stays listed; neither row takes the other's key. Rules a ("alpha" red, its row deleted) and b ("alpha" blue,
// listed); recoloring b to red.
const alphaRed = { feat: 'CDS', qual: 'gene', val: '^a$', color: '#ff0000', cap: 'alpha' };
const alphaBlue = { ...alphaRed, val: '^b$', color: '#0000ff' };
const ALPHA_RED = ruleRowId(alphaRed);
const ALPHA_BLUE = ruleRowId(alphaBlue);
const ALPHA_JOIN = {
  rows: [[ALPHA_BLUE, '#0000ff'], ['tRNA', '#e6194b']], deleted: [[ALPHA_RED, '#ff0000']],
  features: [fa, fb, ft], rules: [alphaRed, alphaBlue], strokeOn: ALPHA_BLUE
};
/** @param {readonly Record<string, string>[]} current */
const recolorBlueRed = (current) => current.map((rule) => (rule.color === '#0000ff' ? { ...rule, color: '#ff0000' } : rule));
test('a rule edit that gives a deleted rule row and a listed one one name and color keeps each row\'s records', async () => {
  const live = await typeRowCommit({ ...ALPHA_JOIN, edit: recolorBlueRed });
  assert.deepEqual(live.rekeyed, [], 'neither row takes the other\'s key');
  assert.deepEqual(live.keys, [ALPHA_BLUE, 'tRNA'], 'the Legend keys of `gbdraw circular`: the listed row stays listed');
  assert.deepEqual(live.deleted, [ALPHA_RED], 'and the deleted row stays deleted');
  assert.deepEqual({ ...live.strokes[ALPHA_BLUE] }, STROKE, 'the listed row keeps its stroke record');
});
test('Undo of a rule edit that gives a deleted rule row and a listed one one name and color restores the rows', () => withDocument(async () => {
  let legend = null;
  /** @param {Record<string, any>} state */
  const snapshot = (state) => () => structuredClone({
    rules: state.manualSpecificRules, entries: state.legendEntries.value, deleted: state.deletedLegendEntries.value
  });
  /** @param {Record<string, any>} state */
  const restore = (state) => ({ rules, entries, deleted }) => {
    state.manualSpecificRules.splice(0, Infinity, ...structuredClone(rules));
    state.legendEntries.value = structuredClone(entries);
    state.deletedLegendEntries.value = structuredClone(deleted);
  };
  const s = setup(undefined, {
    createHistory: (state) => createHistoryManager({
      buildIntent: snapshot(state), applyIntent: restore(state), buildCheckpoint: snapshot(state), applyCheckpoint: restore(state)
    }),
    prepareFileLegendEntries: (...args) => legend.prepareFileLegendEntries(...args)
  });
  legend = await typeRowState(s, ALPHA_JOIN);
  await s.history.initializeIntentBaseline();
  assert.equal(await s.actions.commitSpecificRules(recolorBlueRed), true);
  assert.deepEqual(s.state.legendEntries.value.map(legendEntryKey), [ALPHA_BLUE, 'tRNA']);
  assert.deepEqual(s.state.deletedLegendEntries.value.map(legendEntryKey), [ALPHA_RED]);
  await s.history.undo();
  assert.deepEqual(s.state.manualSpecificRules.map((rule) => rule.color), ['#ff0000', '#0000ff']);
  assert.deepEqual(s.state.legendEntries.value.map(legendEntryKey), [ALPHA_BLUE, 'tRNA']);
  assert.deepEqual(s.state.deletedLegendEntries.value.map(legendEntryKey), [ALPHA_RED], 'Undo keeps the row deleted');
}));
// The same recolor beside a rule that takes a type row's features: rule G's row (deleted) and rule G2's (listed)
// keep their keys, and the commit takes the type row "tRNA".
test('a rule edit that gives a deleted rule row and a listed one one name and color beside a taken type row keeps each row', async () => {
  const ruleG2 = { ...ruleA, val: '^b$', color: '#0000ff' };
  const G2 = ruleRowId(ruleG2);
  const live = await typeRowCommit({
    rows: [[G2, '#0000ff'], ['tRNA', '#e6194b']], deleted: [[RULE_A, '#ff0000']], features: [fa, fb, ft],
    rules: [ruleA, ruleG2], edit: (current) => [...recolorBlueRed(current), ruleH], strokeOn: G2
  });
  assert.deepEqual(live.rekeyed, []);
  assert.deepEqual(live.keys, [G2, RULE_H], 'the Legend keys of `gbdraw circular`: the listed row stays, the taken type row goes');
  assert.deepEqual(live.deleted, [RULE_A], 'and the deleted row stays deleted');
});
// OV-2193: renaming a whole row to the name of another listed rule row of its color. The rename stays on the
// renamed rule's row (its key is its selector's), so neither row takes the other's records; the one-name-one-swatch
// merge runs after the edits (here the other row's Legend color keeps their swatches apart).
test('a rename to another listed row\'s name keeps each row and its records (OV-2193)', async () => {
  const fbeta = { type: 'CDS', svg_id: 'b1', record_key: 'record-1', biological_feature_id: 'b1', fill_color: '#2a9d8f', qualifiers: { gene: ['b1'] } };
  const fdelta = { type: 'CDS', svg_id: 'd', record_key: 'record-1', biological_feature_id: 'd', fill_color: '#e9c46a', qualifiers: { gene: ['d'] } };
  const falpha = { type: 'CDS', svg_id: 'al', record_key: 'record-1', biological_feature_id: 'al', fill_color: '#2a9d8f', qualifiers: { gene: ['al'] } };
  const beta = { feat: 'CDS', qual: 'gene', val: '^b1$', color: '#2a9d8f', cap: 'beta' };
  const delta = { feat: 'CDS', qual: 'gene', val: '^d$', color: '#e9c46a', cap: 'delta' };
  const alpha = { feat: 'CDS', qual: 'gene', val: '^al$', color: '#2a9d8f', cap: 'alpha' };
  const [BETA, DELTA, ALPHA] = [beta, delta, alpha].map((rule) => ruleRowId(rule));
  const alphaStroke = { strokeColor: '#0000aa', strokeWidth: 5 };
  const live = await typeRowCommit({
    rows: [[BETA, '#2a9d8f'], [DELTA, '#e9c46a'], [ALPHA, '#2a9d8f']], features: [fbeta, fdelta, falpha],
    rules: [beta, delta, alpha], edit: (current) => [current[1], { ...current[0], cap: 'alpha' }, current[2]],
    strokeOn: BETA, strokes: { [ALPHA]: alphaStroke }, colors: { [ALPHA]: '#123456' },
    // What the Legend name edit of a whole row passes (color-actions.js).
    commit: ['rename', {
      previousLegendIntents: [{ caption: BETA, color: '#2a9d8f' }],
      legendPlacement: { name: 'alpha', at: BETA, replaces: true }
    }]
  });
  // In the default order the rows take the places Generate draws them in, by the rules' new order (OV-4137).
  assert.deepEqual(live.keys, [DELTA, BETA, ALPHA], 'each row stays listed, where Generate draws it');
  assert.deepEqual({ ...live.strokes[BETA] }, STROKE, 'the renamed row keeps its stroke record');
  assert.deepEqual({ ...live.strokes[ALPHA] }, alphaStroke, 'the other row keeps its stroke record');
  assert.deepEqual(live.colors, { [ALPHA]: '#123456' }, 'and its Legend color');
});

// OV-4132 (PD-OI-061 scenario revision 5): Keep both renames rule row "beta" (CDS, in the palette's old tRNA color)
// to "tRNA" after the Legend item popup gave the type tRNA the default color #123456 (the applied palette colors),
// before any Generate: the displayed Result still draws both rows in #e6194b. The tRNA feature is first, as in the
// app. `gbdraw circular` draws two rows, the type row "tRNA" and beta's row in its place; the Legend numbers them
// "tRNA (1)" and "tRNA (2)". The commit is the one Keep both makes for a row renamed whole (color-actions.js); the
// defect refused it with LEGEND_ROW_CONFLICT.
test('Keep both onto a type row given another default color draws two rows (OV-4132)', async () => {
  const betaRule = { ...ruleB, val: '^a$', cap: 'beta' };
  const BETA = ruleRowId(betaRule);
  const live = await typeRowCommit({
    rows: [['tRNA', '#e6194b'], [BETA, '#e6194b'], ['other proteins', '#54bcf8']],
    features: [ft, { ...fa, fill_color: '#e6194b' }, fb],
    rules: [betaRule], edit: (current) => [{ ...current[0], cap: 'tRNA' }], strokeOn: BETA,
    palette: { CDS: '#54bcf8', tRNA: '#123456' },
    commit: ['rename', {
      previousLegendIntents: [{ caption: BETA, color: '#e6194b' }],
      legendPlacement: { name: 'tRNA', at: BETA, replaces: true }
    }]
  });
  assert.deepEqual(live.keys, ['tRNA', BETA, 'other proteins'], 'the Legend keys of `gbdraw circular`, beta\'s row in its place');
  assert.deepEqual({ ...live.strokes[BETA] }, STROKE, 'beta\'s stroke record stays on its row');
});

// OV-344: the rows a rule commit draws are those of the displayed Result. A
// rule whose features only another batch Result draws, or that a Feature
// visibility rule hides, draws no row on it, as Generate draws none.
test('a rule commit draws no row for a rule that only features the displayed Result does not draw match (OV-344)', async () => {
  const s = setup();
  const shown = { type: 'CDS', svg_id: 'b1', record_key: 'record-1', biological_feature_id: 'b1', qualifiers: { locus_tag: ['B1'] } };
  const ruleHidden = { type: 'CDS', svg_id: 'b2', record_key: 'record-1', biological_feature_id: 'b2', qualifiers: { locus_tag: ['B2'] } };
  const otherResult = { type: 'CDS', svg_id: 'a2', record_key: 'record-1', biological_feature_id: 'a2', qualifiers: { locus_tag: ['A2'] } };
  s.state.extractedFeatures.value = [otherResult, shown, ruleHidden];
  s.state.results.value = [{ name: 'A', content: 'a' }, { name: 'B', content: 'b' }];
  const hideB2 = { recordId: '*', featureType: 'CDS', qualifier: 'locus_tag', value: '^B2$', action: 'off' };
  s.state.featureVisibilityManualRules = [hideB2];
  // Python's matches of the visibility rule (R4).
  recordVisibilityMatchesOf(s.request, [shown, ruleHidden, otherResult], hideB2, [ruleHidden]);
  s.state.displayedResultMetadata = () => ({ renderedFeatureIdentities: { renderedIds: new Set(['b1', 'b2']) } });
  let intents = null;
  s.setLegendPreparation(async (next) => { intents = next; });
  assert.equal(await s.actions.commitSpecificRules(() => [
    { feat: 'CDS', qual: 'locus_tag', val: '^A2$', color: '#7b2cbf', cap: 'other Result' },
    { feat: 'CDS', qual: 'locus_tag', val: '^B2$', color: '#264653', cap: 'hidden' },
    { feat: 'CDS', qual: 'locus_tag', val: '^B1$', color: '#c83366', cap: 'shown' }
  ]), true);
  assert.deepEqual(intents, [{ caption: ruleRowId({ feat: 'CDS', qual: 'locus_tag', val: '^B1$' }), color: '#c83366', name: 'shown' }]);
});

// L1: a rule captioned with a track's row (Python's own rows,
// `_generated_legend_rows`) is no rule of that row, also in the track's
// color: Python draws it under its selector's id and keeps the track's row.
test('a rule captioned with a track row draws its own row, and the commit leaves the track row alone', () => {
  const rows = (entries) => new Map(entries.map(([key, color]) => [key, { key, color }]));
  const request = ownCommittedRequest()();
  const fl2 = { type: 'CDS', svg_id: 'fl2', record_key: 'record-1', biological_feature_id: 'fl2', fill_color: '#a0a0a0', qualifiers: {} };
  const live = { feat: 'CDS', qual: 'locus_tag', val: '^FL2$', color: '#ff0000', cap: 'GC content' };
  const next = { ...live, color: '#00ff00' };
  recordColorMatches(request, [fl2], [ruleKey(live), ruleKey(next)], () => ({ matched: [0, 1], priorities: [0, 0] }));
  const context = {
    rules: [live], features: [fl2], originalLegendOrder: ['other proteins', 'GC content'],
    pythonRows: rows([['other proteins', '#54bcf8'], ['GC content', '#a0a0a0']])
  };
  assert.equal(ruleLegendCaptions(context)(live), ruleRowId(live), 'Python\'s key for the rule');
  assert.deepEqual(legendRowRules('GC content', context), [], 'the GC content row is the track\'s');
  assert.deepEqual([...ruleCommitLegendRows({ ...context, palette: {}, rules: [live, next] }, [live], [next]).takenKeys], []);
});

test('the Legend editor recolors the rule of a suffixed row, and only that row', () => {
  const ref = (value) => ({ value });
  const rule = { feat: 'tRNA', qual: 'product', val: '.*', color: '#ff0000', cap: 'CDS' };
  const state = {
    manualSpecificRules: [rule], svgContainer: mounted([['CDS', '#54bcf8'], [ruleRowId(rule), '#ff0000']]),
    displayedResultMetadata: () => null, legendKeyIsStale: () => false, extractedFeatures: ref([]),
    results: ref([]), selectedResultIndex: ref(0),
    legendEntries: ref([
      { caption: 'CDS', originalCaption: 'CDS', color: '#54bcf8' },
      { caption: ruleRowId(rule), originalCaption: ruleRowId(rule), color: '#ff0000' }
    ]),
    originalLegendOrder: ref(['CDS', ruleRowId(rule)]), deletedLegendEntries: ref([]), originalLegendColors: ref({}),
    legendStrokeOverrides: {}, legendColorOverrides: {}, adv: {}
  };
  const committed = [];
  const legend = createLegendManager({ state: withDrawings(state), commitLegendRowRules: (build, label) => {
    committed.push({ rules: build(state.manualSpecificRules, (row, patch) => ({ ...row, ...patch })), label });
    return true;
  }, readLegendRowColors: (drawing) => displayedLegendRowColors(NO_DISPLAYED_RESULT, drawing, []) });
  assert.equal(legend.updateLegendEntryColor(1, '#00ff00'), true);
  assert.deepEqual(committed, [{ rules: [{ ...rule, color: '#00ff00' }], label: 'Change legend color' }]);
  assert.deepEqual([legend.legendRowHasRules(0), legend.legendRowHasRules(1)], [false, true]);
  assert.equal(legend.updateLegendEntryColor(0, '#123456'), true, 'the generated CDS row is no rule row');
  assert.equal(committed.length, 1);
  assert.deepEqual(state.legendColorOverrides, { CDS: '#123456' }, 'a Legend-only color');
});

// The Legend editor's color edit of row `index` of the Legend Python drew (`rows`: key, caption, color) for `rules`
// over `features` in the type colors `palette`, through the rule owner's write port as the app wires it: no rule
// match is recorded first, as after a Session Load or a Gallery example open, so the owner prepares the matches the
// edit reads. The rule table it commits, and the History steps.
async function legendRowColorEdit({ rules, features, palette, rows }, index, color) {
  const s = setup();
  const ref = (value) => ({ value });
  // Every catalog row has its identity (a record key and a biological feature ID), by which Python's matches name it.
  const catalog = features.map((feature) => ({ record_key: 'record-1', biological_feature_id: feature.svg_id, ...feature }));
  Object.assign(s.state, {
    manualSpecificRules: [...rules], extractedFeatures: ref(catalog), appliedPaletteColors: ref(palette),
    svgContainer: mounted(rows.map(({ key, color: fill }) => [key, fill])),
    legendEntries: ref(rows.map(({ key, caption, color: fill }) => ({ caption, originalCaption: key, color: fill }))),
    originalLegendOrder: ref(rows.map(({ key }) => key)), adv: {}
  });
  const legend = createLegendManager({ state: s.view, commitLegendRowRules: s.actions.commitSpecificRules,
    readLegendRowColors: (drawing) => displayedLegendRowColors(NO_DISPLAYED_RESULT, drawing, []) });
  assert.equal(await legend.updateLegendEntryColor(index, color), true);
  return { rules: s.state.manualSpecificRules, steps: s.transactions };
}

// Q5 (i) (Owner 2026-11-19): a Legend color of one type's row that a named `*` rule of the type color value draws
// writes, just before the `*` rule, a rule for that type only in the new color; the `*` rule stays as written, so the
// tRNA row and feature keep the type color. The row's type is read from the Legend state (its drawn features and
// type colors), by the row's key. With no rule match recorded (a Session just loaded), the rule owner prepares
// the matches before the edit reads them, so the edit is not dropped.
test('the Legend editor recolors one type\'s row of a named `*` rule of the type color value with a rule for that type (Q5 (i))', async () => {
  const star = { feat: '*', qual: 'product', val: 'tRNA|COX', color: TYPE_COLOR_VALUE, cap: 'Highlighted' };
  const { rules, steps } = await legendRowColorEdit({
    rules: [star], palette: { tRNA: '#e8b441', CDS: '#54bcf8' },
    features: [
      { id: 't1', svg_id: 't1', type: 'tRNA', qualifiers: { product: ['tRNA-Leu'] } },
      { id: 'h1', svg_id: 'h1', type: 'CDS', qualifiers: { product: ['COX1'] } }
    ],
    rows: [
      { key: ruleRowId(star, 'tRNA'), caption: 'Highlighted', color: '#e8b441' },
      { key: ruleRowId(star, 'CDS'), caption: 'Highlighted', color: '#54bcf8' }
    ]
  }, 1, '#e63946');
  assert.deepEqual(rules, [{ ...star, feat: 'CDS', color: '#e63946' }, star]);
  assert.equal(rules[1], star, 'the `*` rule is the same row');
  assert.deepEqual(steps, ['Change legend color'], 'one History step');
});

// Q5 (i) copies a named `*` rule of the type color value only for the types whose features it colors in the edited
// row (the Legend state's rule matches), never for a type whose row only shares the fill: here the CDS copy takes
// the CDS feature, so a later edit of the CDS row revises that copy and leaves the `*` rule as written (no second
// copy), and a tRNA row in the CDS color that the `*` rule does not draw gets no rule.
test('a Legend color of one type\'s row of a named `*` rule of the type color value copies it only for the types it colors there (Q5 (i))', async () => {
  const star = { feat: '*', qual: 'product', val: 'tRNA|COX', color: TYPE_COLOR_VALUE, cap: 'Highlighted' };
  const palette = { tRNA: '#e8b441', CDS: '#54bcf8' };
  const features = [
    { id: 't1', svg_id: 't1', type: 'tRNA', qualifiers: { product: ['tRNA-Leu'] } },
    { id: 'h1', svg_id: 'h1', type: 'CDS', qualifiers: { product: ['COX1'] } }
  ];
  const cdsRule = (color) => ({ ...star, feat: 'CDS', color });
  // The CDS row is the `*` rule's CDS row until the edit writes the CDS copy, which draws it from then on.
  const rowsIn = (cds, copied) => [
    { key: ruleRowId(star, 'tRNA'), caption: 'Highlighted', color: '#e8b441' },
    { key: copied ? ruleRowId(cdsRule(cds)) : ruleRowId(star, 'CDS'), caption: 'Highlighted', color: cds }
  ];
  let rules = [star];
  let cds = '#54bcf8';
  for (const color of ['#e63946', '#54bcf8', '#ff0000']) {
    ({ rules } = await legendRowColorEdit({ rules, features, palette, rows: rowsIn(cds, rules.length > 1) }, 1, color));
    cds = color;
    assert.deepEqual(rules, [cdsRule(color), star], `CDS row to ${color}: one CDS rule, revised`);
    assert.equal(rules[1], star, 'the `*` rule is the same row');
  }
});

test('a Legend color of one type\'s row of a named `*` rule of the type color value writes no rule for another type of that fill (Q5 (i))', async () => {
  const shared = { feat: '*', qual: 'product', val: 'rRNA|cytochrome', color: TYPE_COLOR_VALUE, cap: 'Highlighted' };
  const { rules: next } = await legendRowColorEdit({
    rules: [shared], palette: { CDS: '#54bcf8', tRNA: '#54bcf8', rRNA: '#6a3d9a' },
    features: [
      { id: 'c1', svg_id: 'c1', type: 'CDS', qualifiers: { product: ['cytochrome b'] } },
      { id: 't2', svg_id: 't2', type: 'tRNA', qualifiers: { product: ['tRNA-Leu'] } },
      { id: 'r1', svg_id: 'r1', type: 'rRNA', qualifiers: { product: ['16S rRNA'] } }
    ],
    rows: [
      { key: ruleRowId(shared, 'CDS'), caption: 'Highlighted', color: '#54bcf8' },
      { key: ruleRowId(shared, 'rRNA'), caption: 'Highlighted', color: '#6a3d9a' },
      { key: 'tRNA', caption: 'tRNA', color: '#54bcf8' }
    ]
  }, 0, '#e63946');
  assert.deepEqual(next, [{ ...shared, feat: 'CDS', color: '#e63946' }, shared], 'no rule for the tRNA row the `*` rule does not draw');
});

// Q5 (i) leaves every other rule of an edited row to its revision: a named `*` rule of a literal color, an unnamed
// `*` rule of the type color value (it draws no row of its own), a rule for one type, and an edit for no row.
test('only a named `*` rule of the type color value gives an edited row\'s type a rule of its own (Q5 (i))', () => {
  const context = { rules: [], features: [{ type: 'tRNA' }, { type: 'CDS' }], palette: { tRNA: '#e8b441', CDS: '#54bcf8' } };
  const revise = (row, patch) => ({ ...row, ...patch, revised: true });
  for (const rule of [
    { feat: '*', qual: 'product', val: 'COX', color: '#54BCF8', cap: 'Highlighted' },
    { feat: '*', qual: 'product', val: 'COX', color: TYPE_COLOR_VALUE, cap: '' },
    { feat: 'CDS', qual: 'product', val: 'COX', color: TYPE_COLOR_VALUE, cap: 'Highlighted' }
  ]) {
    const rows = [rule];
    const read = () => ({ ...context, rules: rows });
    // The edited row is the rule's own row (for every type, the CDS row): still no rule of its own for the type.
    assert.deepEqual(reviseLegendRowRules(rows, rows, [ruleRowId(rule, 'CDS')], read, { color: '#ff0000' }, revise),
      [{ ...rule, color: '#ff0000', revised: true }], JSON.stringify(rule));
  }
  const star = { feat: '*', qual: 'product', val: 'COX', color: TYPE_COLOR_VALUE, cap: 'Highlighted' };
  assert.deepEqual(reviseLegendRowRules([star], [star], [], () => assert.fail('no Legend state read without a row'), { cap: 'X' }, revise),
    [{ ...star, cap: 'X', revised: true }], 'the rule scope: the rule whole');
});

// D-35: a Legend color edit of a row that merges a rule's row (one name, one
// swatch, D-28) revises that rule and writes the Legend color of the other
// keys in the rule commit's one step, so the row stays one row.
test('the Legend editor recolors every row a merged row stands for, a rule row through its rule, in one step (D-35)', () => {
  const ref = (value) => ({ value });
  const rule = { feat: 'tRNA', qual: 'product', val: '.*', color: '#ff0000', cap: 'CDS' };
  const state = {
    manualSpecificRules: [rule],
    // Python drew CDS in its palette color; its Legend color makes it the rule's swatch.
    svgContainer: mounted([['CDS', '#54bcf8'], [ruleRowId(rule), '#ff0000', { display: 'none', 'data-legend-merged': 'CDS' }]]),
    displayedResultMetadata: () => null, legendKeyIsStale: () => false, extractedFeatures: ref([]),
    results: ref([]), selectedResultIndex: ref(0),
    // Rows of Python's hold no color (V-OD22): CDS's Legend color is its override.
    legendEntries: ref([
      { caption: 'CDS', originalCaption: 'CDS' },
      { caption: ruleRowId(rule), originalCaption: ruleRowId(rule) }
    ]),
    originalLegendOrder: ref(['CDS', ruleRowId(rule)]), deletedLegendEntries: ref([]), originalLegendColors: ref({}),
    legendStrokeOverrides: {}, legendColorOverrides: { CDS: '#ff0000' }, adv: {}
  };
  const committed = [];
  const legend = createLegendManager({ state: withDrawings(state), commitLegendRowRules: (build, label, options) => {
    committed.push({ rules: build(state.manualSpecificRules, (row, patch) => ({ ...row, ...patch })), label });
    options?.afterCommit?.([]);
    return true;
  }, readLegendRowColors: (drawing) => displayedLegendRowColors(NO_DISPLAYED_RESULT, drawing, []) });
  assert.equal(legend.legendRowHasRules(0), true, 'the shown row stands for a rule row');
  assert.equal(legend.updateLegendEntryColor(0, '#00ff00'), true);
  assert.deepEqual(committed, [{ rules: [{ ...rule, color: '#00ff00' }], label: 'Change legend color' }]);
  assert.deepEqual(state.legendColorOverrides, { CDS: '#00ff00' }, 'the other key\'s Legend color, in the rule commit');
  assert.equal(Object.hasOwn(state.legendEntries.value[0], 'color'), false, 'the row holds no copy of it (V-OD22)');
});

// Review N-1 of #1051 (D-35): the feature popup's "Legend item" scope edits the
// row the Legend draws, so on a merged row it reaches every row the row stands
// for, through the Legend owner's writers, and the row stays one row.
test('the popup\'s Legend item scope recolors and restrokes every row a merged row stands for (D-35, review N-1)', async () => {
  const ref = (value) => ({ value });
  // CDS renamed `Shared` in the color of the tRNA rule row drawn `Shared` (keyed by its rule's selector id): one
  // row. With `defaultColorType`, CDS's default color draws the row of `key` beside the rule (OV-4213); without, the
  // row's feature is of no type the row names, so no default color draws it.
  const sharedRule = { feat: 'tRNA', qual: 'product', val: '.*', color: '#445566', cap: 'Shared' };
  const SHARED = ruleRowId(sharedRule);
  const fixture = (defaultColorType, key = 'CDS') => {
    const cds = { id: 'c1', svg_id: 'c1', record_key: 'record-1', biological_feature_id: 'c1', type: defaultColorType ? 'CDS' : 'gene', qualifiers: {} };
    const rule = { ...sharedRule };
    const state = {
      manualSpecificRules: [rule],
      svgContainer: mounted([[key, '#445566'], [SHARED, '#445566', { display: 'none', 'data-legend-merged': key }]]),
      results: ref([]), selectedResultIndex: ref(0), appliedPaletteColors: ref({ CDS: '#445566' }),
      extractedFeatures: ref([cds]), biologicalFeatures: ref([cds]), clickedFeature: ref(null), errorLog: ref(null),
      featureStyleScopeDialog: { show: true, kind: 'fill', feat: cds, color: '#ff0000', strokeColor: null, strokeWidth: null,
        legendName: key, matchingRule: null, siblingCount: 1, ruleMatchCount: 0,
        defaultColorChanges: defaultColorType ? [{ type: defaultColorType, replacedColor: null }] : [] },
      resetColorDialog: {}, legendRenameDialog: {},
      legendEntries: ref([
        { caption: 'Shared', originalCaption: key, color: '#445566' },
        { caption: SHARED, originalCaption: SHARED, color: '#445566' }
      ]),
      originalLegendOrder: ref([key, SHARED]), deletedLegendEntries: ref([]), dormantLegendEntries: ref([]),
      originalLegendColors: ref({}), featureColorOverrides: {}, featureStrokeOverrides: {},
      legendStrokeOverrides: {}, legendColorOverrides: { [key]: '#445566' }, adv: {}
    };
    const committed = [];
    const defaults = [];
    const legend = createLegendManager({ state: withDrawings(state), commitLegendRowRules: () => assert.fail('no Legend editor commit'),
      readLegendRowColors: (drawing) => displayedLegendRowColors(NO_DISPLAYED_RESULT, drawing, []) });
    const popup = createFeatureColorActions({
      state: withDrawings(state), readDrawnTracks: () => [], getFeatureElements: () => [], getFeatureFillElements: () => [],
      readUserDefaultColor: () => null, setDefaultColor: (_drawing, type, color) => { defaults.push([type, color]); },
      writeLegendRowColor: legend.writeLegendRowColor, findLegendRowNamed: legend.findLegendRowNamed,
      commitSpecificRules: async (build, label, options = {}) => {
        state.manualSpecificRules = build(state.manualSpecificRules, (row, patch) => ({ ...row, ...patch }));
        committed.push(label);
        options.afterCommit?.([]);
        return true;
      },
      getLegendRowRules: (_drawing, rowKey) => (rowKey === SHARED ? state.manualSpecificRules : []),
      otherLegendRowType: (caption) => (caption === 'other proteins' ? 'CDS' : null),
      effectiveLegendCaptions: () => () => key,
      findFeaturesWithSameDisplayedLabel: () => [],
      findFeaturesWithSameIndividualLabel: () => [], getDisplayedFeatureLabel: () => '', getIndividualFeatureLabel: () => '',
      getFeatureQualifier: (feature) => ({ qual: 'hash', val: feature.svg_id }), groupColorRules: () => assert.fail('a merged rule row is recolored through its rule'),
      runWithRuleMatches: (_rules, commit) => commit()
    });
    return { state, popup, committed, defaults };
  };
  for (const defaultColorType of [null, 'CDS']) {
    const { state, popup, committed, defaults } = fixture(defaultColorType);
    await popup.handleColorScopeChoice('caption');
    assert.deepEqual(state.manualSpecificRules.map(({ cap, color }) => [cap, color]), [['Shared', '#ff0000']],
      `the merged rule row's rule (${defaultColorType})`);
    assert.equal(committed.length, 1, 'one rule commit');
    if (defaultColorType) assert.deepEqual(defaults, [['CDS', '#ff0000']], 'the palette row\'s default color');
    else assert.deepEqual(state.legendColorOverrides, { CDS: '#ff0000' }, 'the other key\'s Legend color, in the rule commit');
  }
  // One route sets a type's default color: the Legend popup (`setLegendRowColor`) ends where the scope choice
  // does, the row's own Legend color released through the Legend owner by the row's key: a type's own row, or its
  // "other" row, whose type's default color draws it too (OV-3497).
  for (const key of ['CDS', 'other proteins']) {
    const viaScope = fixture('CDS', key);
    await viaScope.popup.handleColorScopeChoice('caption');
    assert.equal(key in viaScope.state.legendColorOverrides, false, `${key}: the row follows its type's default color again`);
    assert.deepEqual(viaScope.defaults, [['CDS', '#ff0000']], `${key}: the CDS default color`);
    const viaPopup = fixture('CDS', key);
    await viaPopup.popup.setLegendRowColor(key, '#ff0000');
    const outcome = ({ state, committed, defaults }) => ({
      rules: state.manualSpecificRules, overrides: { ...state.legendColorOverrides }, committed, defaults
    });
    assert.deepEqual(outcome(viaPopup), outcome(viaScope), key);
  }
  const { state, popup } = fixture(null);
  Object.assign(state.featureStyleScopeDialog, { kind: 'stroke', color: null, strokeColor: '#00aa00', strokeWidth: 2 });
  assert.equal(await popup.handleFeatureStyleScopeChoice('caption'), true);
  assert.deepEqual(Object.keys(state.legendStrokeOverrides).sort(), ['CDS', SHARED].sort(), 'the stroke of every key');
  assert.deepEqual([state.legendStrokeOverrides[SHARED].strokeColor, state.legendStrokeOverrides[SHARED].strokeWidth], ['#00aa00', 2]);
});

test('a color action prepares the color matches of its rules without the caption evaluation, and a prepared table answers at once', async () => {
  const kinds = [];
  const s = setup(async (payload, options) => { kinds.push(payload.kind); return evaluatePythonRules(payload, options); });
  const commits = [];
  const pending = s.actions.runWithRuleMatches(rules, () => { commits.push('cold'); return 'cold'; });
  assert.ok(pending instanceof Promise, 'unprepared rules are prepared first');
  assert.deepEqual(commits, []);
  assert.equal(await pending, 'cold');
  assert.deepEqual(kinds, ['color'], 'the matches only');
  assert.equal(s.actions.runWithRuleMatches(rules, () => { commits.push('warm'); return 'warm'; }), 'warm');
  assert.deepEqual(commits, ['cold', 'warm']);
  assert.deepEqual(kinds, ['color']);
});

test('a color action does not commit when its rules were replaced during the preparation, and rejects an invalid pattern', async () => {
  let release;
  const s = setup((payload) => new Promise((resolve) => { release = () => evaluatePythonRules(payload).then(resolve); }));
  let commits = 0;
  const pending = s.actions.runWithRuleMatches(rules, () => { commits++; });
  s.state.manualSpecificRules.push({ ...rules[0], val: 'other' });
  await release();
  await pending;
  assert.equal(commits, 0);
  const invalid = setup();
  await assert.rejects(() => invalid.actions.runWithRuleMatches(
    [{ feat: 'CDS', qual: 'gene', val: '(?<enzyme>a)', color: '#112233', cap: '' }], () => assert.fail('invalid commit')
  ));
});

test('a rule commit retires the Legend color a popup edit left on a row it recolors (OV-61)', async () => {
  const s = setup();
  const rule = { feat: 'CDS', qual: 'gene', val: 'a', color: '#112233', cap: 'Shared' };
  s.state.manualSpecificRules.push({ ...rule });
  const SHARED = ruleRowId(rule);
  s.state.legendColorOverrides[SHARED] = '#112233';
  s.state.legendColorOverrides.Other = '#abcdef';
  assert.equal(await s.actions.commitSpecificRules(() => [{ ...rule }]), true);
  assert.equal(s.state.legendColorOverrides[SHARED], '#112233', 'the same color keeps the row\'s Legend color');
  assert.equal(await s.actions.commitSpecificRules(() => [{ ...rule, color: '#445566' }]), true);
  assert.equal(Object.hasOwn(s.state.legendColorOverrides, SHARED), false, 'the recolored row drops the stale Legend color');
  assert.equal(s.state.legendColorOverrides.Other, '#abcdef', 'a row the commit does not draw keeps its Legend color');
});

test('a rule commit that removes a rule row retires the Legend color copied from its rule (OV-152)', async () => {
  const s = setup();
  const shared = { feat: 'CDS', qual: 'gene', val: 'a', color: '#112233', cap: 'Shared' };
  const kept = { feat: 'CDS', qual: 'gene', val: 'b', color: '#445566', cap: 'Kept' };
  const unmatched = { feat: 'CDS', qual: 'gene', val: 'none', color: '#778899', cap: 'Unmatched' };
  s.state.errorLog = { value: null };
  s.state.manualSpecificRules.push({ ...shared }, { ...kept }, { ...unmatched });
  // The popup's copy of the rule color, a Legend color set on a row no rule
  // draws, and copies on rows whose rules stay.
  const [SHARED, KEPT, UNMATCHED] = [shared, kept, unmatched].map((rule) => ruleRowId(rule));
  Object.assign(s.state.legendColorOverrides, {
    [SHARED]: '#112233', Direct: '#abcdef', [KEPT]: '#445566', [UNMATCHED]: '#778899'
  });
  assert.equal(await s.actions.removeSpecificRule(0), true);
  assert.equal(Object.hasOwn(s.state.legendColorOverrides, SHARED), false, 'the removed rule row drops the copied color');
  assert.deepEqual(s.state.legendColorOverrides, { Direct: '#abcdef', [KEPT]: '#445566', [UNMATCHED]: '#778899' },
    'rows no removed rule drew keep their Legend colors, also a rule that draws no feature now');
  assert.equal(s.transactions.length, 1, 'the retirement is part of the rule step');

  // Removing a rule retires its row's edits (receipt legend.row-identity B), also a Legend color that is no copy of
  // the rule's color: the row is the rule's, keyed by its selector, so no other row takes that key.
  s.state.legendColorOverrides[KEPT] = '#000000';
  assert.equal(await s.actions.clearAllSpecificRules(), true);
  assert.deepEqual(s.state.legendColorOverrides, { Direct: '#abcdef' },
    'Clear All retires the Legend colors of the rows of every rule it removes and keeps the other colors');

  // Rules that recolor a whole type keep its caption; removing the last of
  // them asks Python to draw the type's default row again.
  const typeRule = { feat: 'CDS', qual: 'gene', val: 'a', color: '#112233', cap: 'CDS' };
  assert.equal(await s.actions.commitSpecificRules(() => [{ ...typeRule }, { ...typeRule, val: 'b' }]), true);
  const before = s.rerenders();
  assert.equal(await s.actions.removeSpecificRule(0), true);
  assert.equal(s.rerenders(), before, 'a rule of the type row remains');
  assert.equal(await s.actions.removeSpecificRule(0), true);
  assert.equal(s.rerenders(), before + 1, 'the last rule of the type row asks for the rerender');
});

// OV-152 for a moved row: a selector edit moves the rule's row to its new id
// and the Legend owner moves the row's records with it (`rekeyed`). The copy of
// the old rule color retires under the old key first, so the moved row is not
// painted in the old color; a Legend color that is no copy stays to move. A
// removed row's records, the copy with them, retire through
// `retireRuleRowRecords` (the case above).
test('a selector edit that recolors a rule row retires the copied Legend color under its old key (OV-152)', async () => {
  const s = setup();
  const copied = { feat: 'CDS', qual: 'gene', val: 'a', color: '#112233', cap: 'Copied' };
  const own = { feat: 'CDS', qual: 'gene', val: 'b', color: '#445566', cap: 'Own' };
  s.state.manualSpecificRules.push({ ...copied }, { ...own });
  const [COPIED, OWN] = [copied, own].map((rule) => ruleRowId(rule));
  Object.assign(s.state.legendColorOverrides, { [COPIED]: '#112233', [OWN]: '#000000' });
  const moved = [{ ...copied, val: 'c', color: '#778899' }, { ...own, val: 'd', color: '#aabbcc' }];
  assert.equal(await s.actions.commitSpecificRules(() => moved), true);
  assert.deepEqual([...s.rekeyed()], [[COPIED, ruleRowId(moved[0])], [OWN, ruleRowId(moved[1])]], 'both rows move');
  assert.equal(Object.hasOwn(s.state.legendColorOverrides, COPIED), false, 'the copy of the old rule color retires');
  assert.equal(s.state.legendColorOverrides[OWN], '#000000', 'a Legend color that is no copy stays for the move');
});

// U3a 1d (R14-8): a rule commit asks for the automatic rerender only when the
// displayed Result cannot show the Legend rows it regroups (OV-43 narrowed): a
// rename keeps the rule row's key, so the row is shown at once in its place
// (from the Legend or the Rules panel), a rename of part of a row asks Python.
// History restores the rows with the rules, so Undo and Redo of the rename ask
// nothing either.
test('a whole-row rename asks no rerender, a partial one asks one, Undo and Redo ask none', async () => {
  const { resultCatalogFeatures } = await import('../../gbdraw/web/js/services/feature-catalog.js');
  const anchorProfile = { precision: 'exact', operator: 'single', partOrder: 'biological', strand: '+' };
  const ids = ['A', 'B'];
  const catalog = { schema: 5, items: [{
    resultIndex: 0, resultName: 'result-0.svg', recordKeys: ['REC1'],
    biologicalFeatures: ids.map((id, index) => ({
      recordKey: 'REC1', biologicalFeatureId: id, record_id: 'REC1', type: 'CDS', start: index * 100, end: index * 100 + 30,
      strand: 1, anchorProfile, qualifiers: { locus_tag: [id] }
    })),
    features: ids.map((id) => ({ svgId: `svg-${id}`, recordKey: 'REC1', biologicalFeatureId: id, fillColor: '#000000',
      drawnSelector: { hash: `svg-${id}`, location: null, recordLocation: null } })),
    orthogroups: [], annotations: [], comparisonMatches: []
  }] };
  // The displayed Result's Legend: the keys of the rows it shows.
  let shownKeys = [];
  const row = (key) => ({ getAttribute: (name) => (name === 'data-legend-key' ? key : null), hasAttribute: () => false, querySelector: () => null, querySelectorAll: () => [] });
  const group = { getAttribute: () => null, querySelectorAll: () => shownKeys.map(row) };
  const svg = { getElementById: (id) => (id === 'legend' ? { querySelector: (selector) => (selector === '#feature_legend' ? group : null) } : null) };
  const state = {
    featureCatalog: { value: catalog }, selectedResultIndex: { value: 0 },
    results: { value: [{ name: 'result-0.svg', content: '<svg />' }] }, svgContainer: { value: { querySelector: () => svg } },
    displayedResultMetadata: () => null, legendKeyIsStale: () => false, originalLegendOrder: { value: [] }, originalLegendColors: { value: {} },
    manualSpecificRules: [], featureColorOverrides: {}, featureOverrides: {}, featureVisibilityManualRules: [],
    svgResultIdentity: { value: 'result' }, addedLegendCaptions: { value: new Set() },
    legendEntries: { value: [] }, deletedLegendEntries: { value: [] }, files: { t_color: null }, legendColorOverrides: {},
    extractedFeatures: { value: [] }, labelReflowProcessing: { value: false }, errorLog: { value: null },
    // The fixture is its own drawing (withDrawings), so `mode` is the drawing's, as the Legend row keys read it.
    biologicalFeatures: { value: [] }, mode: 'circular', svgContent: { value: null }
  };
  state.extractedFeatures.value = [...resultCatalogFeatures(state, 'circular').renderedByIdentity.values()];
  const drawingState = withDrawings(state);
  let rerenders = 0;
  /** @type {unknown[]} The Legend order each commit gives the Legend owner. */
  const orders = [];
  /** @type {ReadonlyMap<string, string>[]} The rows each commit keeps in their place under a new key. */
  const rekeys = [];
  const actions = createFeatureRuleActions({
    ref: value => ({ value }), computed: get => ({ get value() { return get(); } }), state: drawingState,
    ...ruleOwnerPorts(createRulePreparation({ committedRequest: ownCommittedRequest(), state: drawingState, evaluate: (payload) => catalogRulesOver(() => [...drawingState.extractedFeatures.value, ...drawingState.biologicalFeatures.value])(payload), synthesize: synthesisOver(() => [...drawingState.extractedFeatures.value, ...drawingState.biologicalFeatures.value]) })),
    runUndoableCheckpoint: async (_label, commit) => commit(), runUndoable: async (_label, commit) => commit(),
    prepareFileLegendEntries: async (intents, options = {}) => {
      orders.push(options.legendOrder ?? null);
      rekeys.push(options.rekeyed ?? new Map());
      const diff = diffLegendIntents(state.legendEntries.value, intents);
      return { diff, isCurrent: () => true, apply: () => {
        state.legendEntries.value = intents;
        return { add: diff.add.map(({ caption, color }) => ({ caption, color })), retire: diff.remove.map(({ caption }) => caption) };
      } };
    },
    projectPaletteAndRules: () => true, ports: { requestAutomaticRerender: () => { rerenders += 1; return true; } }
  });
  const tagRule = (pattern, cap) => ({ feat: 'CDS', qual: 'locus_tag', val: `^(${pattern})$`, color: '#112233', cap });
  // A rule row is keyed by its selector (`ruleRowId`), so a rename keeps the row's key.
  const AB = ruleRowId(tagRule('A|B', ''));
  assert.equal(await actions.commitSpecificRules(() => [tagRule('A|B', 'alpha')]), true);
  shownKeys = [AB];
  const first = rerenders;
  const alpha = state.manualSpecificRules.map(rule => ({ ...rule }));
  // A rename in the Rules panel keeps the row's key, so the row stays in its
  // place, as Python keeps it, and is shown at once (OV-158 needs no Legend
  // placement now); the Legend rename likewise.
  const rulesPanel = state.manualSpecificRules.map(rule => ({ ...rule }));
  assert.equal(await actions.commitSpecificRules(() => [tagRule('A|B', 'beta')]), true);
  assert.equal(rerenders, first, 'a relabeled row keeps its key and place: no rerender');
  state.manualSpecificRules.splice(0, state.manualSpecificRules.length, ...rulesPanel);
  state.legendEntries.value = [{ caption: AB, name: 'alpha', color: '#112233' }];
  assert.equal(await actions.commitSpecificRules(() => [tagRule('A|B', 'beta')], 'Rename legend item',
    { legendPlacement: { name: 'beta', at: AB, replaces: true } }), true);
  assert.equal(rerenders, first, 'the renamed row is shown at once in its place');
  const beta = state.manualSpecificRules.map(rule => ({ ...rule }));
  // Undo restores the rules and the rows they drew, then Redo.
  state.manualSpecificRules.splice(0, state.manualSpecificRules.length, ...alpha.map(rule => ({ ...rule })));
  actions.followRestoredRules(beta);
  state.manualSpecificRules.splice(0, state.manualSpecificRules.length, ...beta.map(rule => ({ ...rule })));
  actions.followRestoredRules(alpha);
  assert.equal(rerenders, first, 'Undo and Redo of the rename ask no rerender');
  assert.equal(await actions.commitSpecificRules(() => [tagRule('A', 'gamma'), tagRule('B', 'beta')]), true);
  assert.equal(rerenders, first + 1, 'a rename of part of the row asks Python');
  // OV-2194, OV-2247, OV-2248 (Owner 2026-10-29): a build Python answers
  // carries the Legend order of its next table; the commit gives the Legend
  // owner that order by the keys it allocates to the rows: a rule row by its
  // rule (also rules of several feature types, review M2 of #1467), a
  // renderer row by its key. A row Keep both places takes no order (D-29),
  // and a build without an answer gives none.
  const trnaRule = { feat: 'tRNA', qual: 'product', val: '^tRNA-Gly$', color: '#112233', cap: 'delta' };
  // A rule row of the answer: its rule's index and the type it is drawn for.
  const ruleRow = (rule, type = 'CDS') => ({ rule, type });
  // The rows' keys: rule A's ("delta" after the rename), rule B's ("beta"), the tRNA rule's.
  const [ROW_A, ROW_B, ROW_T] = [tagRule('A', ''), tagRule('B', ''), trnaRule].map((rule) => ruleRowId(rule));
  for (const [name, next, legend, order, legendPlacement] of [
    ['one type', [tagRule('A', 'delta'), tagRule('B', 'beta')], [ruleRow(1), ruleRow(0), 'other proteins'], [ROW_B, ROW_A, 'other proteins'], null],
    ['two types', [trnaRule, tagRule('B', 'beta')], [ruleRow(1), ruleRow(0, 'tRNA')], [ROW_B, ROW_T], null],
    ['Keep both', [tagRule('A', 'delta'), tagRule('B', 'beta')], [ruleRow(0), ruleRow(1)], null, { name: 'delta', at: ROW_A }],
    // With no answer, in the default order, the rows Generate draws from the next table (OV-4137).
    ['no answer', [tagRule('A', 'delta'), tagRule('B', 'beta')], null, [ROW_A, ROW_B], null]
  ]) {
    state.manualSpecificRules.splice(0, state.manualSpecificRules.length, tagRule('A', 'beta'), tagRule('B', 'beta'));
    // Rows of one name and one swatch: Python shows the first and draws the other merged into it.
    state.legendEntries.value = [{ caption: ROW_A, name: 'beta', color: '#112233' }];
    assert.equal(await actions.commitSpecificRules(() => (legend ? { rules: next, legend } : next), 'Rename legend item',
      { legendPlacement }), true, name);
    assert.deepEqual(orders.at(-1), order, name);
  }
  // A rule captioned like a renderer row of another color of the same table
  // (a red rule `other proteins` beside the `other proteins` row of B, the
  // CDS row once a captioned CDS rule is used) is named by its selector's id,
  // apart from that row, as Python keys it (review N1 of #1468).
  const redOther = { feat: 'CDS', qual: 'locus_tag', val: '^(Q)$', color: '#ff0000', cap: 'other proteins' };
  const ROW_AY = ruleRowId(tagRule('A|Y', ''));
  state.manualSpecificRules.splice(0, state.manualSpecificRules.length, tagRule('A|Y', 'beta'), redOther);
  state.legendEntries.value = [{ caption: ROW_AY, name: 'beta', color: '#112233' },
    { caption: 'other proteins', originalCaption: 'other proteins', color: '#808080' }];
  const shownSvg = state.svgContainer;
  const shownOrder = state.originalLegendOrder;
  state.originalLegendOrder = { value: [ROW_AY, 'other proteins'] };
  state.svgContainer = mounted([[ROW_AY, '#112233'], ['other proteins', '#808080']]);
  assert.equal(await actions.commitSpecificRules(() => ({ rules: [tagRule('Y', 'beta'), redOther, tagRule('A', 'delta')], legend: [ruleRow(0), ruleRow(1), ruleRow(2), 'other proteins'] }),
    'Rename legend item'), true, 'renderer row');
  assert.deepEqual(orders.at(-1), [ruleRowId(tagRule('Y', '')), ruleRowId(redOther), ROW_A, 'other proteins'], 'a rule row keyed apart from the renderer row');
  state.svgContainer = shownSvg;
  state.originalLegendOrder = shownOrder;
  // OV-2193 (review L3 of #1467): the rule owner's `reviseColorRules`, the
  // Legend editor's rename. Rules renamed onto a listed row move just before
  // its first rule; a move that would change the rule coloring a feature
  // leaves them in place, and Python's answer gives the old order (OV-2248,
  // Owner 2026-10-29).
  const revise = (row, patch) => ({ ...row, ...patch });
  // The build reads the Legend state of the drawing whose table it builds, which the write passes.
  const shownLegendRows = () => displayedLegendRowContext(state, state.activeDrawing());
  // The joined row "alpha" is rule Z's row, by its selector's id.
  const ROW_Z = ruleRowId(tagRule('Z', ''));
  for (const [name, delta, table, legend] of [
    ['moved', '^(B)$', [['^(B)$', 'delta'], ['^(A)$', 'alpha'], ['^(Z)$', 'alpha']], ['delta', 'alpha']],
    ['kept in place (OV-2248)', '^(A|B)$', [['^(A)$', 'alpha'], ['^(A|B)$', 'delta'], ['^(Z)$', 'alpha']], ['alpha', 'delta']]
  ]) {
    const rows = [tagRule('A', 'beta'), { ...tagRule('B', 'delta'), val: delta, color: '#445566' }, tagRule('Z', 'alpha')];
    state.manualSpecificRules.splice(0, state.manualSpecificRules.length, ...rows);
    const next = await actions.reviseColorRules([rows[0]], { cap: 'alpha', color: '#112233' }, ROW_Z)([...rows], revise,
      () => state.extractedFeatures.value, shownLegendRows);
    assert.ok(next && !Array.isArray(next), name);
    assert.deepEqual(next.rules.map(({ val, cap }) => [val, cap]), table, name);
    // Python's Legend order of the table, by caption: the kept table keeps alpha first (OV-2248).
    assert.deepEqual(next.legend?.map((row) => (typeof row === 'string' ? row : next.rules[row.rule].cap)), legend, name);
  }
  // A join that moves no rule (the renamed rules stand after the joined row's
  // first rule) gets Python's answer too, so its rows go where Generate draws them.
  // Rule Z colors no feature of this Result, so it draws no row (D-44), and the
  // renamed rule's row is not joined to Z's by its written name before the edits
  // (receipt): it is drawn at its own rule's place, after B's.
  const after = [tagRule('Z', 'alpha'), { ...tagRule('B', 'delta'), color: '#445566' }, tagRule('A', 'beta')];
  state.manualSpecificRules.splice(0, state.manualSpecificRules.length, ...after);
  const unmoved = await actions.reviseColorRules([after[2]], { cap: 'alpha', color: '#112233' }, ROW_Z)([...after], revise,
    () => state.extractedFeatures.value, shownLegendRows);
  assert.ok(unmoved && !Array.isArray(unmoved), 'a join that moves no rule');
  assert.deepEqual(unmoved.rules.map(({ val, cap }) => [val, cap]), [['^(Z)$', 'alpha'], ['^(B)$', 'delta'], ['^(A)$', 'alpha']]);
  assert.deepEqual(unmoved.legend?.map((row) => (typeof row === 'string' ? row : unmoved.rules[row.rule].cap)), ['delta', 'alpha']);
  // OV-2264: the popup's "rule" scope recolors one rule of the rows of one name
  // and one swatch. Each rule draws its own row, keyed by its selector, and the
  // merge of one name and one swatch runs after the edits, so the recolor moves
  // no row and re-keys none: a plain table, as a revision of whole rows is (the
  // receipt retires the split of a caption row that asked Python for its order).
  const recolored = [tagRule('A', 'alpha'), { ...tagRule('B', 'delta'), color: '#445566' }, tagRule('Z', 'alpha')];
  state.manualSpecificRules.splice(0, state.manualSpecificRules.length, ...recolored);
  const recolor = await actions.reviseColorRules([recolored[0]], { cap: 'alpha', color: '#abcdef' }, null)([...recolored], revise,
    () => state.extractedFeatures.value, shownLegendRows);
  assert.ok(Array.isArray(recolor), 'a revision of one rule\'s row is a plain table');
  assert.deepEqual(recolor.map(({ val, color }) => [val, color]), [['^(A)$', '#abcdef'], ['^(B)$', '#445566'], ['^(Z)$', '#112233']]);
  const whole = await actions.reviseColorRules([recolored[0], recolored[2]], { cap: 'alpha', color: '#abcdef' }, null)([...recolored],
    revise, () => state.extractedFeatures.value, shownLegendRows);
  assert.ok(Array.isArray(whole), 'a revision of whole rows is a plain table');
  // OV-158: a row renamed whole onto the name of a rule group that draws no
  // row here (its rule colors no feature of the displayed Result) keeps its
  // key, so its place, also when a Legend color is stored under the other
  // group's row: the commit finds the placed row by its key, not by the color
  // the row would show.
  for (const legendColor of [null, '#ff0000']) {
    state.manualSpecificRules.splice(0, state.manualSpecificRules.length, tagRule('A|B', 'beta'), tagRule('Z', 'gamma'));
    state.legendEntries.value = [{ caption: AB, name: 'beta', color: '#112233' }];
    if (legendColor) state.legendColorOverrides[ROW_Z] = legendColor;
    assert.equal(await actions.commitSpecificRules(() => [tagRule('A|B', 'gamma'), tagRule('Z', 'gamma')], 'Rename legend item',
      { legendPlacement: { name: 'gamma', at: AB, replaces: true } }), true);
    assert.deepEqual([...rekeys.at(-1)], [], `the renamed row keeps its key and place (Legend color ${legendColor})`);
    delete state.legendColorOverrides[ROW_Z];
  }
});

// Review round 2 of #1474: a commit whose answer moves a listed row writes the
// displayed Result's inventory, which only a checkpoint step records, so it is
// one checkpoint step even when it adds and removes no row; Undo then returns
// the list and the inventory together, and the list keeps the default order.
test('a commit whose answer moves a listed row is a checkpoint step, so Undo keeps the default order', () => withDocument(async () => {
  const inventory = { value: ['beta', 'alpha', 'other proteins'] };
  const s = setup(undefined, {
    createHistory: (state) => createHistoryManager({
      buildIntent: () => structuredClone({ rules: state.manualSpecificRules, entries: state.legendEntries.value }),
      applyIntent: ({ rules, entries }) => {
        state.manualSpecificRules.splice(0, Infinity, ...structuredClone(rules));
        state.legendEntries.value = structuredClone(entries);
      },
      // A checkpoint records the editor state with the inventory (history-snapshot.js), an intent step not the inventory.
      buildCheckpoint: () => structuredClone({ rules: state.manualSpecificRules, entries: state.legendEntries.value, inventory: inventory.value }),
      applyCheckpoint: ({ rules, entries, inventory: kept }) => {
        state.manualSpecificRules.splice(0, Infinity, ...structuredClone(rules));
        state.legendEntries.value = structuredClone(entries);
        inventory.value = structuredClone(kept);
      }
    }),
    // The Legend owner's answer in the default order (entry-actions.js): the
    // rows and the inventory take Python's order.
    prepareFileLegendEntries: async () => ({
      diff: { add: [], update: [], remove: [], unchanged: [] }, reorders: true, isCurrent: () => true,
      apply: () => {
        const order = ['alpha', 'beta', 'other proteins'];
        s.state.legendEntries.value = order.map((caption) => ({ caption, originalCaption: caption }));
        inventory.value = [...order];
        return { add: [], retire: [], order };
      }
    })
  });
  s.state.legendEntries.value = inventory.value.map((caption) => ({ caption, originalCaption: caption }));
  s.state.manualSpecificRules.push({ feat: 'CDS', qual: 'gene', val: 'b', color: '#445566', cap: 'beta' });
  await s.history.initializeIntentBaseline();
  assert.equal(await s.actions.commitSpecificRules((current) => current.map((rule) => ({ ...rule, color: '#00aa00' }))), true);
  assert.equal(s.rerenders(), 1, 'the commit asks for the rerender');
  await s.history.undo();
  assert.deepEqual(s.state.legendEntries.value.map(({ caption }) => caption), ['beta', 'alpha', 'other proteins']);
  assert.equal(isLegendOrderEdited(s.state.legendEntries.value, inventory.value), false);
}));

// OV-445, OV-443: a rule commit runs once its rules are prepared, and a newer
// commit supersedes a pending one. An Add is never dropped that way: a second
// Add, or an edit made while an Add is pending, waits for it and applies to
// the table that holds its rule; an Add waits for a pending edit the same way.
// Each write is its own History step (R11). The `zz` row colors no feature, so
// an edit or a move of it asks Color Rule Not Shown, answered "anyway" (OV-4245).
const ADD_ANYWAY = { askChoice: async () => 'anyway' };
/** @param {Parameters<typeof setup>[1]} [options] */
const queuedRuleWrites = (options = ADD_ANYWAY) => {
  const s=setup(undefined, options);
  s.state.errorLog={value:null};
  s.state.manualSpecificRules.push(
    {feat:'CDS',qual:'gene',val:'b',color:'#445566',cap:''},
    {feat:'CDS',qual:'gene',val:'zz',color:'#778899',cap:''});
  // Holds the first commit's Legend preparation; later commits run at once.
  let release, started;
  const ready=new Promise(resolve=>{started=resolve;});
  s.setLegendPreparation(()=>new Promise(resolve=>{release=resolve;started();}));
  const held=async(pending)=>{ await untilHeld(ready, pending); s.setLegendPreparation(async()=>{}); return [pending,()=>release()]; };
  const table=()=>s.state.manualSpecificRules.map(rule=>`${rule.val} ${rule.color} ${rule.cap}`);
  return {s,held,table};
};
const withDocument=async(run)=>{
  const previousDocument=globalThis.document;
  globalThis.document={querySelector:()=>null};
  try { await run(); } finally { globalThis.document=previousDocument; }
};
const added='a #112233 Shared';
const ruleEdits={
  color:{run:s=>s.actions.setSpecificRuleField(0,'color','#000000'),label:'Edit specific color rule',
    table:['b #000000 ','zz #778899 ']},
  caption:{run:s=>s.actions.setSpecificRuleField(0,'cap','Edited'),label:'Edit specific color rule',
    table:['b #445566 Edited','zz #778899 ']},
  pattern:{run:s=>s.actions.setSpecificRuleField(0,'val','b|c'),label:'Edit specific color rule',
    table:['b|c #445566 ','zz #778899 ']},
  move:{run:s=>s.actions.moveSpecificRuleUp(1),label:'Move specific color rule',table:['zz #778899 ','b #445566 ']},
  remove:{run:s=>s.actions.removeSpecificRule(0),label:'Remove specific color rule',table:['zz #778899 ']}
};
// The second rule is shadowed by an earlier one of its pattern, which colors its feature: it asks, and is added
// anyway (OV-4245).
for (const second of ['a', 'b']) {
  test(`a second Add while the first is pending adds both rules, one History step each (OV-445, pattern ${second})`, () => withDocument(async () => {
    const {s,held,table}=queuedRuleWrites(ADD_ANYWAY);
    const [first,release]=await held(s.actions.addSpecificRule());
    s.state.newSpecRule.val=second;
    const next=s.actions.addSpecificRule();
    release();
    assert.deepEqual(await Promise.all([first,next]),[true,true]);
    assert.deepEqual(table(),['b #445566 ','zz #778899 ',added,`${second} #112233 Shared`]);
    assert.deepEqual(s.transactions,['Add specific color rule','Add specific color rule']);
    assert.equal(s.state.newSpecRule.val,'','the pattern of the last Add is cleared');
  }));
}
// An Add whose pattern may match slowly asks first. Its write takes its turn
// at the answer, so it also applies to the table an earlier Add wrote.
test('an Add that asks about a slow pattern applies after a pending Add, to the table with its rule', () => withDocument(async () => {
  let answer;
  // The Add's rule is shadowed by the pending one (OV-4245): it is added anyway.
  const {s,held,table}=queuedRuleWrites({askChoice:(request)=>(request.title==='Color Rule Not Shown'
    ? ADD_ANYWAY.askChoice() : new Promise(resolve=>{answer=resolve;}))});
  const [first,release]=await held(s.actions.addSpecificRule());
  s.state.newSpecRule.val='(a+)+';
  const asked=s.actions.addSpecificRule();
  assert.deepEqual(table(),['b #445566 ','zz #778899 '],'nothing is written before the answer');
  answer('add');
  release();
  assert.deepEqual(await Promise.all([first,asked]),[true,true]);
  assert.deepEqual(table(),['b #445566 ','zz #778899 ',added,'(a+)+ #112233 Shared']);
  assert.deepEqual(s.transactions,['Add specific color rule','Add specific color rule']);
}));
// The question is asked before the Add's History step (the real manager): the
// step is recorded once, at the answer, under the Add's name, and "Edit
// pattern" records none. An edit made while the question is asked is a step
// of its own, before the Add's.
test('an Add that asks about a slow pattern is one History step recorded at the answer; Edit pattern records none', () => withDocument(async () => {
  let answer;
  const s=setup(undefined,{askChoice:()=>new Promise(resolve=>{answer=resolve;}),createHistory:state=>createHistoryManager({
    buildIntent:()=>structuredClone({rules:state.manualSpecificRules}),
    applyIntent:({rules})=>{state.manualSpecificRules.splice(0,Infinity,...structuredClone(rules));},
    buildCheckpoint:()=>({}),applyCheckpoint:()=>{}})});
  s.state.errorLog={value:null};
  s.state.manualSpecificRules.push({feat:'CDS',qual:'gene',val:'b',color:'#445566',cap:''});
  Object.assign(s.state.newSpecRule,{val:'(a+)+',cap:''});
  const table=()=>s.state.manualSpecificRules.map(rule=>`${rule.val} ${rule.color}`);
  await s.history.initializeIntentBaseline();
  const ask=async()=>{
    const asked=s.actions.addSpecificRule();
    await new Promise(resolve=>setImmediate(resolve));
    assert.equal(s.history.mutationPending(),false,'no step is open while the question is asked');
    return [asked];
  };
  let [asked]=await ask();
  answer('cancel');
  await asked;
  assert.deepEqual([table(),s.history.getUndoCount()],[['b #445566'],0]);

  [asked]=await ask();
  assert.equal(await s.actions.setSpecificRuleField(0,'color','#000000'),true);
  assert.deepEqual([s.history.getUndoCount(),s.history.stackEntries('undo').at(-1)?.label],[1,'Edit specific color rule']);
  answer('add');
  assert.equal(await asked,true);
  assert.deepEqual([table(),s.history.getUndoCount(),s.history.stackEntries('undo').at(-1)?.label],[['b #000000','(a+)+ #112233'],2,'Add specific color rule']);
  await s.history.undo();
  assert.deepEqual([table(),s.history.stackEntries('undo').at(-1)?.label],[['b #000000'],'Edit specific color rule']);
  await s.history.redo();
  assert.deepEqual(table(),['b #000000','(a+)+ #112233']);
}));
for (const [kind, edit] of Object.entries(ruleEdits)) {
  test(`a ${kind} edit made while an Add is pending applies after it, to the table with its rule (OV-443)`, () => withDocument(async () => {
    const {s,held,table}=queuedRuleWrites();
    const [add,release]=await held(s.actions.addSpecificRule());
    const edited=edit.run(s);
    release();
    assert.deepEqual(await Promise.all([add,edited]),[true,true]);
    assert.deepEqual(table(),[...edit.table,added]);
    assert.deepEqual(s.transactions,['Add specific color rule',edit.label]);
  }));
  if (kind === 'pattern') continue;
  test(`an Add made while a ${kind} edit is pending applies after it (OV-443)`, () => withDocument(async () => {
    const {s,held,table}=queuedRuleWrites();
    const [edited,release]=await held(edit.run(s));
    const add=s.actions.addSpecificRule();
    release();
    assert.deepEqual(await Promise.all([edited,add]),[true,true]);
    assert.deepEqual(table(),[...edit.table,added]);
    assert.deepEqual(s.transactions,[edit.label,'Add specific color rule']);
  }));
}
// OV-448: a pending pattern edit is the one write a newer write cancels. Its
// draft stays, and the newer write does not wait for it, however long its
// evaluation takes.
const afterHeldPattern={
  add:{run:s=>s.actions.addSpecificRule(),label:'Add specific color rule',table:['b #445566 ','zz #778899 ',added]},
  color:{run:s=>s.actions.setSpecificRuleField(1,'color','#000000'),label:'Edit specific color rule',table:['b #445566 ','zz #000000 ']},
  move:ruleEdits.move,
  remove:{run:s=>s.actions.removeSpecificRule(1),label:'Remove specific color rule',table:['b #445566 ']},
  clear:{run:s=>s.actions.clearAllSpecificRules(),label:'Clear specific color rules',table:[]}
};
for (const [kind, later] of Object.entries(afterHeldPattern)) {
  test(`a later ${kind} does not wait for a held pattern edit, which stays as a draft (OV-448)`, () => withDocument(async () => {
    const {s,held,table}=queuedRuleWrites();
    const row=s.state.manualSpecificRules[0];
    const [edited,release]=await held(ruleEdits.pattern.run(s));
    assert.equal(await later.run(s),true,'while the pattern edit is still held');
    assert.deepEqual(table(),later.table);
    release();
    assert.equal(await edited,false);
    assert.deepEqual(table(),later.table);
    assert.deepEqual(s.transactions,[later.label]);
    if (kind !== 'clear') assert.deepEqual([s.actions.specificRulePattern(row),s.actions.specificRulePatternDraft(row).pending],['b|c',false]);
  }));
}

// OV-444: every writer of the rule table, inside the rule owner or not,
// builds its rules from the table at its turn, so a write never drops a
// pending Add. A pattern keystroke or a drawer close cancels only pattern
// commits, never a pending color edit.
// The rule owner's functions the color owner takes as its fourteen ports, by name.
const colorRulePorts=({commitSpecificRules,countFeaturesMatchingRule,findExistingColorForCaption,findFeaturesWithSameDisplayedLabel,
  findFeaturesWithSameIndividualLabel,findMatchingRegexRule,getDisplayedFeatureLabel,effectiveLegendCaptions,
  getIndividualFeatureLabel,getFeatureQualifier,getLegendRowRules,groupColorRules,reviseColorRules,runWithRuleMatches})=>({commitSpecificRules,
  countFeaturesMatchingRule,findExistingColorForCaption,findFeaturesWithSameDisplayedLabel,findFeaturesWithSameIndividualLabel,
  findMatchingRegexRule,getDisplayedFeatureLabel,effectiveLegendCaptions,getIndividualFeatureLabel,
  getFeatureQualifier,getLegendRowRules,groupColorRules,reviseColorRules,runWithRuleMatches});
const popupFor=(s,ports={})=>{
  Object.assign(s.state,{clickedFeature:{value:null},svgContainer:{value:null},biologicalFeatures:{value:[]},
    featureStyleScopeDialog:{},resetColorDialog:{},legendRenameDialog:{},originalLegendOrder:{value:[]},
    originalLegendColors:{value:{}},deletedLegendEntries:{value:[]},legendStrokeOverrides:{},featureStrokeOverrides:{},
    selectedResultIndex:{value:0},appliedPaletteColors:{value:{CDS:'#cccccc'}}});
  return createFeatureColorActions({state:s.state,...colorRulePorts(s.actions),getFeatureElements:()=>[],getFeatureFillElements:()=>[],
    readUserDefaultColor:()=>null,setDefaultColor:()=>{},writeLegendRowColor:recordLegendRowColor,findLegendRowNamed:()=>null,...ports});
};
test('a popup recolor of a rule made while an Add is pending applies after it (OV-444)', () => withDocument(async () => {
  const {s,held,table}=queuedRuleWrites();
  const popup=popupFor(s);
  const [add,release]=await held(s.actions.addSpecificRule());
  Object.assign(s.state.featureStyleScopeDialog,{show:true,feat:s.state.extractedFeatures.value[1],color:'#000000',
    matchingRule:s.state.manualSpecificRules[0]});
  const recolored=popup.handleColorScopeChoice('rule');
  release();
  await Promise.all([add,recolored]);
  assert.deepEqual(table(),['b #000000 ','zz #778899 ',added]);
  assert.deepEqual(s.transactions,['Add specific color rule','Change specific color rule']);
}));
// OV-460: a color action's rule write is a second `runUndoable` call, made
// after the Python preparation, on the step its action runs on. It joins that
// step (`joinsOpenStep`, set by color-actions.js and passed to History by
// rule-actions.js): one step, under the name the step had when the action
// started, here the color input's.
test('a popup recolor of a rule and its rule write are one History step under the step\'s name', () => withDocument(async () => {
  const {s,held,table}=queuedRuleWrites({createHistory:state=>createHistoryManager({
    buildIntent:()=>JSON.parse(JSON.stringify(state.manualSpecificRules)),
    applyIntent:()=>{},buildCheckpoint:()=>({}),applyCheckpoint:()=>{}})});
  await s.history.initializeIntentBaseline();
  const popup=popupFor(s);
  Object.assign(s.state.featureStyleScopeDialog,{show:true,feat:s.state.extractedFeatures.value[1],color:'#000000',
    matchingRule:s.state.manualSpecificRules[0]});
  // app/history-inputs.js: the control begins the step. app/history-wrappers.js: the action runs on it.
  await s.history.begin('Change color',{source:'input-adapter',owner:{tagName:'INPUT'}});
  const [recolored,release]=await held(s.history.runUndoable('Change feature color',()=>popup.handleColorScopeChoice('rule')));
  assert.equal(s.history.mutationPending(),true,'the step is open while the rule write is prepared');
  release();
  await recolored;
  assert.deepEqual(table(),['b #000000 ','zz #778899 ']);
  assert.equal(s.history.getUndoCount(),1);
  assert.equal(s.history.stackEntries('undo').at(-1)?.label,'Change color');
}));
test('a Legend recolor of a rule row made while an Add is pending applies after it (OV-444)', () => withDocument(async () => {
  const {s,held,table}=queuedRuleWrites();
  s.state.manualSpecificRules[0].cap='B';
  // The rule's row, by its selector's id.
  const B=ruleRowId(s.state.manualSpecificRules[0]);
  Object.assign(s.state,{svgContainer:mounted([['CDS','#54bcf8'],[B,'#445566']]),selectedResultIndex:{value:0},
    originalLegendOrder:{value:['CDS',B]},deletedLegendEntries:{value:[]},originalLegendColors:{value:{}},
    legendStrokeOverrides:{},adv:{}});
  s.state.legendEntries.value=[{caption:'CDS',originalCaption:'CDS',color:'#54bcf8'},{caption:B,originalCaption:B,color:'#445566'}];
  assert.equal(await s.preparation.prepare(s.state.manualSpecificRules),true);
  const legend=createLegendManager({state:s.state,commitLegendRowRules:s.actions.commitSpecificRules,readLegendRowColors: (drawing) => displayedLegendRowColors(NO_DISPLAYED_RESULT, drawing, [])});
  assert.equal(legend.legendRowHasRules(1),true);
  const [add,release]=await held(s.actions.addSpecificRule());
  const recolored=legend.updateLegendEntryColor(1,'#000000');
  release();
  await Promise.all([add,recolored]);
  assert.deepEqual(table(),['b #000000 B','zz #778899 ',added]);
  assert.deepEqual(s.transactions,['Add specific color rule','Change legend color']);
}));
test('a rules TSV import made while an Add is pending applies after it (OV-444)', () => withDocument(async () => {
  const {s,held,table}=queuedRuleWrites();
  const [add,release]=await held(s.actions.addSpecificRule());
  const imported=s.actions.importSpecificRules('CDS\tgene\tb\t#000000\tFile\n');
  release();
  assert.deepEqual(await Promise.all([add,imported]),[true,1]);
  assert.deepEqual(table(),['b #445566 ','zz #778899 ',added,'b #000000 File']);
  assert.deepEqual(s.transactions,['Add specific color rule','Import specific color rules']);
}));
for (const [kind, cancel] of [
  ['a pattern keystroke', s => s.actions.editSpecificRulePattern(s.state.manualSpecificRules[1], 'typing')],
  ['a drawer close', s => s.actions.suspendSpecificRulePatternDrafts()]
]) {
  test(`${kind} cancels only pattern commits, not a pending color edit (OV-444)`, async () => {
    const {s,held,table}=queuedRuleWrites();
    const [edited,release]=await held(s.actions.setSpecificRuleField(0,'color','#000000'));
    cancel(s);
    release();
    assert.equal(await edited,true);
    assert.deepEqual(table(),['b #000000 ','zz #778899 ']);
    assert.deepEqual(s.transactions,['Edit specific color rule']);
  });
}


// OV-3801: every reader of a rule row's key reads a rule of the type color
// value in its type's color: a caption shared by such a rule and a literal rule
// is two rows (each its own selector's id), and a rule for every type draws a
// row per drawn type.
const TYPE_COLORS = Object.freeze({ rRNA: '#71ee7d', CDS: '#54bcf8', default: '#d3d3d3' });
const smallPalette = { feat: 'rRNA', qual: 'hash', val: '^f1@record-1$', color: TYPE_COLOR_VALUE, cap: 'small rRNA' };
const smallLiteral = { feat: 'rRNA', qual: 'product', val: '^s-rRNA$', color: '#ff00ff', cap: 'small rRNA' };
const everyPalette = { feat: '*', qual: 'product', val: 'x', color: TYPE_COLOR_VALUE, cap: 'Ribosomal' };
test('a removed palette rule takes the row of its own selector with it (OV-3801)', () => {
  const fills = { palette: TYPE_COLORS, types: ['rRNA'] };
  // The literal rule's row keeps its own id, never re-keyed to the shared caption.
  assert.deepEqual([...retiredRuleRows([smallPalette, smallLiteral], [smallLiteral], fills, new Map())],
    ['rule:["rRNA","hash","^f1@record-1$"]']);
});
// V7 (Q1=A): Delete settings takes back a rule whose row names a feature instance of a turned-off record (OV-1280)
// and retires its row's records as removing the rule in the table does (`retireRuleRowRecords`): its rename,
// deletion, Legend color and stroke. The take-back retired only a Legend color that copied the rule's color, so a
// stroke or another Legend color stayed under the rule's id and came back when the same rule was added again.
test('Delete settings retires a taken-back rule row\'s records as removing the rule does (V7)', () => {
  const s = setup();
  const gone = { feat: 'CDS', qual: 'gene', val: '^a$', color: '#112233', cap: 'Hits' };
  const kept = { feat: 'CDS', qual: 'gene', val: '^b$', color: '#445566', cap: 'Kept' };
  const [goneId, keptId] = [ruleRowId(gone), ruleRowId(kept)];
  const stroke = { color: '#000000', width: 2 };
  Object.assign(s.state, {
    manualSpecificRules: [gone, kept],
    legendColorOverrides: { [goneId]: '#abcdef', [keptId]: '#fedcba' },
    legendStrokeOverrides: { [goneId]: stroke, [keptId]: stroke }
  });
  s.state.legendEntries.value = [{ caption: 'Renamed', originalCaption: goneId }, { caption: 'Kept', originalCaption: keptId }];
  s.state.dormantLegendEntries.value = [{ caption: 'Dormant', originalCaption: goneId }];
  s.state.addedLegendCaptions.value = new Set([goneId, keptId]);
  s.actions.takeBackRuleRows(s.view.activeDrawing(), (rules) => rules.filter((rule) => rule !== gone));
  const drawing = s.view.activeDrawing();
  assert.deepEqual(drawing.manualSpecificRules, [kept]);
  assert.deepEqual(drawing.legendEntries.value, [{ caption: 'Kept', originalCaption: keptId }]);
  assert.deepEqual(drawing.dormantLegendEntries.value, []);
  assert.deepEqual([...drawing.addedLegendCaptions.value], [keptId]);
  assert.deepEqual({ ...drawing.legendColorOverrides }, { [keptId]: '#fedcba' }, 'a Legend color of the removed row retires');
  assert.deepEqual({ ...drawing.legendStrokeOverrides }, { [keptId]: stroke }, 'and its stroke');
});
// The Legend state of a displayed Result that draws features of `types` whose rule matches are not recorded: its
// rules draw no row, so a color-rule group is keyed by its first row in rule order (`colorRuleLegendGroups`).
/** @param {object[]} rules @param {{ palette: Record<string, string>, types: string[] }} drawnTypes */
const unmatchedRows = (rules, { palette, types }) => ({ rules, features: types.map((type) => ({ type })), palette, pythonRows: new Map(), drawnRows: new Map() });
test('a palette rule\'s Legend group is in its type\'s color, one per drawn type for every type (OV-3801)', () => {
  const fills = { palette: TYPE_COLORS, types: ['rRNA', 'CDS'] };
  assert.deepEqual(colorRuleJoinableGroups(unmatchedRows([smallPalette, smallLiteral], fills), 'rRNA'), [
    { name: 'small rRNA', color: '#71ee7d', types: ['rRNA'], rowKey: ruleRowId(smallPalette) },
    { name: 'small rRNA', color: '#ff00ff', types: ['rRNA'], rowKey: ruleRowId(smallLiteral) }
  ]);
  assert.deepEqual(colorRuleLegendGroups(unmatchedRows([everyPalette], fills), []), [
    { name: 'Ribosomal', color: '#71ee7d', types: ['rRNA'], rowKey: ruleRowId(everyPalette, 'rRNA') },
    { name: 'Ribosomal', color: '#54bcf8', types: ['CDS'], rowKey: ruleRowId(everyPalette, 'CDS') }
  ]);
  assert.deepEqual(colorRuleJoinableGroups(unmatchedRows([everyPalette], fills), 'CDS'),
    [{ name: 'Ribosomal', color: '#54bcf8', types: ['CDS'], rowKey: ruleRowId(everyPalette, 'CDS') }],
    'a feature of a type joins the row of its type only');
  // A group whose rules draw no row is keyed by its first rule in rule order, in the drawn types and the clicked
  // type, as the group itself is derived: a type only another rule of the group names (rRNA, drawn nowhere) draws no
  // row of a rule for every type of the type color value, so that rule's rRNA row, in the group's color, is not the
  // group's row.
  const drawn = { palette: TYPE_COLORS, types: ['CDS', 'tRNA'] };
  const everyType = { feat: '*', qual: 'product', val: 'x', color: TYPE_COLOR_VALUE, cap: 'Mixed' };
  const everyGreen = { feat: '*', qual: 'note', val: 'y', color: '#71ee7d', cap: 'Mixed' };
  const rrnaGreen = { feat: 'rRNA', qual: 'product', val: 'z', color: '#71ee7d', cap: 'Mixed' };
  const [green] = colorRuleJoinableGroups(unmatchedRows([everyType, everyGreen, rrnaGreen], drawn), 'tRNA').filter(({ color }) => color === '#71ee7d');
  assert.deepEqual(green, { name: 'Mixed', color: '#71ee7d', types: ['*', 'rRNA'], rowKey: ruleRowId(everyGreen) },
    'the group\'s row is its first drawn rule\'s, not the rRNA row of the rule for every type that no type draws');
});
test('a row of a palette rule for every type has its place by the key of each drawn type (OV-3801)', () => {
  const fills = { palette: TYPE_COLORS, types: ['rRNA', 'CDS'] };
  const literal = { ...smallLiteral, cap: 'Ribosomal' };
  const first = legendRuleOrder([literal, everyPalette], fills);
  assert.deepEqual([ruleRowId(everyPalette, 'rRNA'), ruleRowId(everyPalette, 'CDS'), ruleRowId(literal), 'Ribosomal'].map(first), [1, 1, 0, -1],
    'each row by its key; a caption is no row key');
});
// Review finding 5 (OV-3801): the commit reads Python's Legend order of its
// next table as rule rows named by rule and type (`LegendOrderRuleRow`), so a
// rule for every type of the type color value gives the row of each type its
// key in that type's color.
test('a commit orders the rows of a palette rule for every type by the key of each type (OV-3801)', async () => {
  const { resultCatalogFeatures } = await import('../../gbdraw/web/js/services/feature-catalog.js');
  const anchorProfile = { precision: 'exact', operator: 'single', partOrder: 'biological', strand: '+' };
  const features = [['A', 'rRNA'], ['B', 'CDS']];
  const catalog = { schema: 5, items: [{
    resultIndex: 0, resultName: 'result-0.svg', recordKeys: ['REC1'],
    biologicalFeatures: features.map(([id, type], index) => ({
      recordKey: 'REC1', biologicalFeatureId: id, record_id: 'REC1', type, start: index * 100, end: index * 100 + 30,
      strand: 1, anchorProfile, qualifiers: { product: ['x'] }
    })),
    features: features.map(([id]) => ({ svgId: `svg-${id}`, recordKey: 'REC1', biologicalFeatureId: id, fillColor: '#000000',
      drawnSelector: { hash: `svg-${id}`, location: null, recordLocation: null } })),
    orthogroups: [], annotations: [], comparisonMatches: []
  }] };
  const group = { getAttribute: () => null, querySelectorAll: () => [] };
  const svg = { getElementById: (id) => (id === 'legend' ? { querySelector: (selector) => (selector === '#feature_legend' ? group : null) } : null) };
  const state = {
    featureCatalog: { value: catalog }, selectedResultIndex: { value: 0 },
    results: { value: [{ name: 'result-0.svg', content: '<svg />' }] }, svgContainer: { value: { querySelector: () => svg } },
    displayedResultMetadata: () => null, legendKeyIsStale: () => false, originalLegendOrder: { value: [] }, originalLegendColors: { value: {} },
    manualSpecificRules: [], featureColorOverrides: {}, featureOverrides: {}, featureVisibilityManualRules: [],
    svgResultIdentity: { value: 'result' }, addedLegendCaptions: { value: new Set() },
    legendEntries: { value: [] }, deletedLegendEntries: { value: [] }, files: { t_color: null }, legendColorOverrides: {},
    extractedFeatures: { value: [] }, labelReflowProcessing: { value: false }, errorLog: { value: null },
    paletteDefinitions: { value: { default: TYPE_COLORS } }, appliedPaletteName: { value: 'default' }, appliedPaletteColors: { value: {} },
    biologicalFeatures: { value: [] }, mode: 'circular', svgContent: { value: null }
  };
  state.extractedFeatures.value = [...resultCatalogFeatures(state, 'circular').renderedByIdentity.values()];
  const drawingState = withDrawings(state);
  const rows = () => [...drawingState.extractedFeatures.value, ...drawingState.biologicalFeatures.value];
  /** @type {unknown[]} The Legend order each commit gives the Legend owner. */
  const orders = [];
  const actions = createFeatureRuleActions({
    ref: value => ({ value }), computed: get => ({ get value() { return get(); } }), state: drawingState,
    ...ruleOwnerPorts(createRulePreparation({ committedRequest: ownCommittedRequest(), state: drawingState, evaluate: catalogRulesOver(rows), synthesize: synthesisOver(rows) })),
    runUndoableCheckpoint: async (_label, commit) => commit(), runUndoable: async (_label, commit) => commit(),
    prepareFileLegendEntries: async (intents, options = {}) => {
      orders.push(options.legendOrder ?? null);
      const diff = diffLegendIntents(state.legendEntries.value, intents);
      return { diff, isCurrent: () => true, apply: () => {
        state.legendEntries.value = intents;
        return { add: diff.add.map(({ caption, color }) => ({ caption, color })), retire: diff.remove.map(({ caption }) => caption) };
      } };
    },
    readLegendRowColors: (drawing) => displayedLegendRowColors(drawingState, drawing, []),
    projectPaletteAndRules: () => true, ports: { requestAutomaticRerender: () => true }
  });
  assert.equal(await actions.commitSpecificRules(() => ({
    rules: [everyPalette], legend: [{ rule: 0, type: 'rRNA' }, { rule: 0, type: 'CDS' }]
  }), 'Change specific color rules'), true);
  assert.deepEqual(orders.at(-1), [ruleRowId(everyPalette, 'rRNA'), ruleRowId(everyPalette, 'CDS')]);
});
// OV-3803: a rule for every type of the type color value has a row per drawn
// type and none without one: its key is never read without the type.
test('a palette rule for every type is keyed only for a type (OV-3803)', () => {
  const fills = { palette: TYPE_COLORS, types: ['rRNA', 'CDS'] };
  assert.equal(ruleRowId(everyPalette, 'CDS'), 'rule:["*","product","x"]@CDS');
  assert.throws(() => ruleRowId(everyPalette), /keyed per feature type/);
  const context = { rules: [everyPalette], pythonRows: new Map(), features: [{ type: 'rRNA' }, { type: 'CDS' }], palette: TYPE_COLORS, originalLegendOrder: [] };
  assert.deepEqual(captionedRuleRows(context), [{ key: 'rule:["*","product","x"]@rRNA', name: 'Ribosomal' }, { key: 'rule:["*","product","x"]@CDS', name: 'Ribosomal' }]);
  assert.deepEqual(captionedRuleRows({ ...context, features: [] }), [], 'a rule for every type draws no row while no type is drawn');
});
// OV-4561: a rule row's name goes into the live Result (`data-legend-name`) as the Result writes it, its caption
// with each character XML forbids a space, so a saved Result parses; the row is keyed by its rule's id
// (`ruleRowId`), as Generate writes it (gbdraw/legend/table.py `_row_attributes`).
test('a rule row is named by its caption as the Result writes it (OV-4561)', () => {
  const caption = 'Ribo\u000bsomal';
  const split = { ...everyPalette, cap: caption };
  const context = { rules: [split], pythonRows: new Map(), features: [{ type: 'rRNA' }, { type: 'CDS' }], palette: TYPE_COLORS, originalLegendOrder: [] };
  assert.deepEqual(captionedRuleRows(context), [{ key: 'rule:["*","product","x"]@rRNA', name: 'Ribo somal' }, { key: 'rule:["*","product","x"]@CDS', name: 'Ribo somal' }]);
  const feature = { type: 'CDS', svg_id: 'vt1', record_key: 'record-1', biological_feature_id: 'vt1', fill_color: '#ff0000', qualifiers: {} };
  const live = { feat: 'CDS', qual: 'locus_tag', val: '^VT1$', color: '#ff0000', cap: caption };
  recordColorMatches(ownCommittedRequest()(), [feature], [ruleKey(live)], () => ({ matched: [0], priorities: [0] }));
  const one = { rules: [live], features: [feature], palette: {}, pythonRows: new Map(), originalLegendOrder: [] };
  assert.deepEqual(captionedRuleRows(one), [{ key: ruleRowId(live), name: 'Ribo somal' }]);
  assert.deepEqual(ruleCommitLegendRows(one, [], [live]).intents, [{ caption: ruleRowId(live), color: '#ff0000', name: 'Ribo somal' }]);
  assert.deepEqual(buildLegendIntents([live], { palette: {}, types: [] }).intents, [{ caption: ruleRowId(live), color: '#ff0000', name: 'Ribo somal' }]);
});
// OV-4616: the editors read a caption as the Legend does (`writtenLegendCaption`): a color edit named only with a
// character XML forbids (U+0001) or one that draws nothing (U+200B) names no row, as no caption, and a name with
// U+000B inside is the row Generate keys with a space.
test('an editor caption of only a character XML forbids or draws nothing is blank, as in the Legend (OV-4616)', () => {
  const s = setup();
  const feature = { type: 'CDS', svg_id: 'c', qualifiers: { gene: ['c'] } };
  s.state.extractedFeatures.value = [feature];
  s.state.originalLegendOrder = { value: ['CDS'] };
  s.state.svgContainer = mounted([['CDS', '#54bcf8'], ['Ribo somal', '#445566']]);
  const unnamed = s.actions.getEffectiveLegendCaption(feature);
  for (const blank of ['\u0001', '\u200b', ' \u000b\u200b ']) {
    s.state.featureColorOverrides.c = { color: '#445566', caption: blank };
    assert.equal(s.actions.getEffectiveLegendCaption(feature), unnamed, `${JSON.stringify(blank)} names no row`);
  }
  s.state.featureColorOverrides.c = { color: '#445566', caption: 'Ribo\u000bsomal' };
  assert.equal(s.actions.getEffectiveLegendCaption(feature), 'Ribo somal');
});
// Review finding 5: a revision keeps its rows whole only when no other rule
// draws a row of a revised rule. Each rule draws its own row, keyed by its
// selector; a palette rule whose type color is a literal rule's color of the
// same name merges with it only after the edits (the receipt retires D-28's
// one row before them), so revising one of them is whole.
test('revising one of two rules a palette rule and a literal rule draw one name and fill with is whole (OV-3801)', () => {
  const fills = { palette: TYPE_COLORS, types: ['rRNA', 'CDS'] };
  const palette = { feat: 'rRNA', qual: 'product', val: 'x', color: TYPE_COLOR_VALUE, cap: 'Shared' };
  const literal = { feat: 'CDS', qual: 'product', val: 'x', color: '#71ee7d', cap: 'Shared' };
  const recolored = { ...literal, color: '#000000' };
  assert.equal(revisesWholeRuleRows([palette, literal], [palette, recolored], [literal], fills), true);
  const other = { feat: 'CDS', qual: 'product', val: 'y', color: '#123456', cap: 'Other' };
  assert.equal(revisesWholeRuleRows([palette, other], [palette, { ...other, color: '#000000' }], [other], fills), true,
    'a rule alone in its row is revised whole');
});
// Bug C (review finding 5) and finding 4: the color "Use existing" shows and
// writes for a feature joining the row of a rule of the caption it is named
// into (color-actions.js `findExistingCaptionColor`, its `useExisting` choice).
test('Use existing gives a palette rule\'s row color, and keeps the palette value for a feature of its type', () => {
  const ribosomal = { feat: 'rRNA', qual: 'product', val: 'x', color: TYPE_COLOR_VALUE, cap: 'Ribosomal' };
  // (a) a CDS feature joins the rRNA rule's row: its color, never the value or the CDS color, and it cannot follow it.
  assert.deepEqual(joinedRuleColor(ribosomal, 'CDS', TYPE_COLORS), { shown: '#71ee7d', written: '#71ee7d' });
  // Finding 4: an rRNA feature keeps the value, so the row stays one row after a palette change.
  assert.deepEqual(joinedRuleColor(ribosomal, 'rRNA', TYPE_COLORS), { shown: '#71ee7d', written: TYPE_COLOR_VALUE });
  // (b) a rule for every type: the joining feature's own type color, and the value.
  assert.deepEqual(joinedRuleColor(everyPalette, 'CDS', TYPE_COLORS), { shown: '#54bcf8', written: TYPE_COLOR_VALUE });
  // (c) after a palette switch, the new rRNA color.
  assert.deepEqual(joinedRuleColor(ribosomal, 'CDS', { ...TYPE_COLORS, rRNA: '#ff8800' }), { shown: '#ff8800', written: '#ff8800' });
  // (d) the `hash` palette rule the caption's finder takes first is read by its own type, not the joining feature's.
  assert.deepEqual(joinedRuleColor({ ...ribosomal, qual: 'hash' }, 'CDS', TYPE_COLORS)?.shown, '#71ee7d');
  // (e) a literal rule gives its literal.
  assert.deepEqual(joinedRuleColor({ ...ribosomal, color: '#123456' }, 'rRNA', TYPE_COLORS), { shown: '#123456', written: '#123456' });
  // Finding 10: a palette without the type or a `default` draws Python's fallback, never the value.
  assert.deepEqual(joinedRuleColor(ribosomal, 'CDS', {})?.shown, '#d3d3d3');
  // No rule of the caption: the caption's Legend row gives the color.
  assert.equal(joinedRuleColor(null, 'CDS', TYPE_COLORS), null);
});
// A join into a type's own row or its "other" row, which no rule draws (the
// random walk's "Use existing" on an unmatched CDS of the "other proteins"
// row), writes the type color value while the row shows the type's color, so
// the joined feature stays in the row after a palette change, and Save -> Load
// gives the rule back as written: Load reads a `hash` rule named like the
// "other" row in the type's hex as a reset rule (`savedSpecificRules`).
test('a join into a type\'s own row or "other" row writes the type color value, and Load reads it back as written', () => {
  const joined = (name, color, type = 'CDS', palette = TYPE_COLORS) => joinedGroupColor([], { name, color }, type, palette);
  assert.equal(joined('other proteins', '#54bcf8'), TYPE_COLOR_VALUE, 'the "other" row in the type color');
  assert.equal(joined('CDS', '#54BCF8'), TYPE_COLOR_VALUE, 'the type\'s own row in the type color');
  assert.equal(joined('other rRNAs', '#ff8800', 'rRNA', { ...TYPE_COLORS, rRNA: '#ff8800' }), TYPE_COLOR_VALUE, 'after a palette switch');
  assert.equal(joined('other proteins', '#123456'), '#123456', 'a row recolored in the Legend keeps its hex');
  assert.equal(joined('other proteins', '#54bcf8', 'rRNA'), '#54bcf8', 'a feature of another type takes the row\'s hex');
  assert.equal(joined('Walk group', '#54bcf8'), '#54bcf8', 'a named row no rule of the value draws keeps its hex');
  const written = [{ feat: 'CDS', qual: 'hash', val: '^fd6a65bce@circular-source-1:2$', color: joined('other proteins', '#54bcf8'), cap: 'other proteins' }];
  assert.deepEqual(savedSpecificRules(written, () => [TYPE_COLORS]), written, 'Save -> Load gives the joined rule back');
});
// A type's own row or "other" row that a rule of a hex color draws is that
// rule's row: it keeps the hex after a palette change, so a join into it
// writes the hex and the row stays one row (OV-3810, review F1).
test('a join into a type\'s own or "other" row that a hex rule draws writes the hex', () => {
  const hexRule = (cap) => ({ feat: 'CDS', qual: 'product', val: 'cytochrome b', color: '#54bcf8', cap });
  const joined = (rules, name, color = '#54bcf8') => joinedGroupColor(rules, { name, color }, 'CDS', TYPE_COLORS);
  assert.equal(joined([hexRule('CDS')], 'CDS'), '#54bcf8', 'the type\'s own row drawn by a hex rule');
  assert.equal(joined([hexRule('other proteins')], 'other proteins'), '#54bcf8', 'the "other" row drawn by a hex rule');
  assert.equal(joined([hexRule('Walk group')], 'CDS'), TYPE_COLOR_VALUE, 'a hex rule of another row');
  assert.equal(joined([{ ...hexRule('CDS'), color: TYPE_COLOR_VALUE }], 'CDS'), TYPE_COLOR_VALUE, 'a rule of the type color value');
  assert.equal(joined([], 'other proteins'), TYPE_COLOR_VALUE, 'a row no rule draws');
});
test('a 0.14.5 palette row is a color a saved reset rule may have been written in (finding 3)', () => {
  assert.deepEqual(savedResetTypeColors({ misc_feature: '#e3cfab' }, 'default'),
    [{ misc_feature: '#e3cfab' }, { misc_feature: '#d3d3d3', default: '#d3d3d3' }]);
  assert.deepEqual(savedResetTypeColors({ CDS: '#54bcf8' }, 'no such palette'), [{ CDS: '#54bcf8' }]);
});
// OV-4523: Load reads a feature's color edit with the rules it was saved with. An older Reset fill color wrote a
// `hash` rule and its edit in the type's "other" row and color; the rule is read as the type color value, which no
// edit goes with (`refreshFeatureOverrides`), so its edit is read away and the feature stays in the row Python draws
// it in. An edit of a kept rule's group, and an edit of a drawing saved without rules of its group, stay.
test('Load reads a saved Reset fill color rule\'s feature edit away with its rule (OV-4523)', () => {
  const reset = { feat: 'rRNA', qual: 'hash', val: '^f1@r1$', color: '#71ee7d', cap: 'other rRNAs' };
  const kept = { feat: 'CDS', qual: 'hash', val: '^f2@r1$', color: '#aa0000', cap: 'Mine' };
  const edits = {
    'r1\u0000f1': { color: '#71ee7d', caption: 'other rRNAs' },
    'r1\u0000f2': { color: '#aa0000', caption: 'Mine' },
    'r1\u0000f3': { color: '#00bb00', caption: 'Own' }
  };
  const typeColors = () => [{ rRNA: '#71ee7d', CDS: '#54bcf8' }];
  assert.deepEqual(Object.keys(savedFeatureColorEdits(edits, { rules: [reset, kept], typeColors })), ['r1\u0000f2', 'r1\u0000f3']);
  assert.deepEqual(savedFeatureColorEdits(edits, { rules: [reset, kept] }), edits, 'an imported file reads no reset rule');
  assert.deepEqual(savedFeatureColorEdits(edits), edits, 'no saved rules: every edit stays');
});

// OV-640 (D-15): a feature's row is read by its key (a rule row's selector id,
// `ruleRowId`). A caption written from that reading is the row's name, taken
// through the Legend owner's port (the cap of the rule the key names, as
// legend/entry-actions.js legendRowName reads it); no rule is captioned with a
// key, and "Reset all" resets the rules of the row, not of the name.
const twoColorPopup=()=>{
  const s=setup();
  s.state.errorLog={value:null};
  s.state.manualSpecificRules.push(...rules.map(rule=>({...rule})));
  const [a,b]=s.state.extractedFeatures.value;
  recordColorMatches(s.request,[a,b],s.state.manualSpecificRules.map(ruleKey),index=>({matched:[index],priorities:[0]}));
  s.setLegendPreparation(async()=>{});
  const popup=popupFor(s,{legendRowName:caption=>(s.state.manualSpecificRules.find(rule=>ruleRowId(rule)===caption)?.cap??caption)});
  const table=()=>s.state.manualSpecificRules.map(rule=>`${rule.qual} ${rule.color} ${rule.cap}`);
  return {s,a,b,popup,table};
};
test('a color for one feature of a keyed row captions its rule with a name, never the row key (OV-640)', () => withDocument(async () => {
  const {s,a,popup,table}=twoColorPopup();
  assert.equal(s.actions.effectiveLegendCaptions()(a),ruleRowId(rules[0]));
  Object.assign(s.state.featureStyleScopeDialog,{show:true,kind:'fill',feat:a,color:'#c83366',legendName:ruleRowId(rules[0]),
    matchingRule:s.state.manualSpecificRules[0],siblingCount:0,ruleMatchCount:2});
  await popup.handleColorScopeChoice('single');
  assert.deepEqual(table().filter(row=>row.includes(' [#')||row.includes(' rule:')),[],'no caption is a row key');
  assert.deepEqual(table().filter(row=>row.startsWith('hash ')).map(row=>row.split(' ')[1]),['#c83366']);
  assert.equal(table().filter(row=>row.endsWith(' Shared')).length,2,'the feature left its rule\'s row: it is named by itself');
}));
test('the existing color of a keyed row and a hollow fill caption the feature with the row\'s name (OV-640)', () => withDocument(async () => {
  const {s,a,popup,table}=twoColorPopup();
  Object.assign(s.state.featureStyleScopeDialog,{show:true,kind:'fill',feat:a,color:'#c83366',legendName:ruleRowId(rules[1]),
    existingCaptionColor:'#445566',matchingRule:null,siblingCount:0,ruleMatchCount:0});
  await popup.handleColorScopeChoice('useExisting');
  assert.deepEqual(table().filter(row=>row.startsWith('hash ')),['hash #445566 Shared']);
  await popup.setFeatureColorValue(a,'none');
  assert.deepEqual(table().filter(row=>row.startsWith('hash ')),['hash none Shared']);
}));
test('Reset all on a keyed row removes the rules of that row only (OV-640)', () => withDocument(async () => {
  const {s,a,popup,table}=twoColorPopup();
  s.state.clickedFeature.value={feat:a,svg_id:a.svg_id};
  await popup.handleResetColorChoice('all');
  assert.deepEqual(table(),['gene #445566 Shared']);
}));

// The compatibility reading of PD-OI-042 scenario revision 2 (accepted residual
// risk): a caption that ends in its own rule's color ID is read without it from
// a saved Session and from a color table file. Python's answer is
// gbdraw/legend/table.py::saved_rule_caption (tests/test_specific_color_captions.py).
const savedCaptions = JSON.parse(
  readFileSync(new URL('../fixtures/saved_rule_captions.json', import.meta.url), 'utf8')
).cases;
for (const { name, caption, color, read } of savedCaptions) {
  test(`saved rule caption: ${name}`, () => {
    assert.equal(savedRuleCaption(caption, color), read);
  });
}
// A saved Session's rule as Load reads it with its drawing's type colors: an
// older Reset fill color rule reads as the type color value (Python's
// `saved_rule_captions`, the same vector); without type colors, as written.
const savedRules = JSON.parse(
  readFileSync(new URL('../fixtures/saved_rule_captions.json', import.meta.url), 'utf8')
).rules;
for (const { name, rule, type_colors: typeColors, palette, draft, read } of savedRules) {
  test(`saved rule: ${name}`, () => {
    const [loaded] = savedSpecificRules([rule], () => savedResetTypeColors(typeColors, palette));
    assert.deepEqual([loaded.color, loaded.cap], [read.color, read.cap]);
    // A queued palette's draft reads no rule: by it the answer would differ.
    if (draft) {
      const [byDraft] = savedSpecificRules([rule], () => savedResetTypeColors(draft.type_colors, draft.palette));
      assert.notDeepEqual([byDraft.color, byDraft.cap], [read.color, read.cap], 'the case tells the applied palette from the draft');
    }
    assert.deepEqual(savedSpecificRules([rule])[0].color, rule.color, 'a file is read without type colors');
  });
}

test('saved rules and an imported color table are read without the color IDs of their own rules', () => {
  const saved = [
    { feat: 'CDS', qual: 'gene', val: '^cox1$', color: '#ffe700', cap: 'Complex IV [#ffe700]', fromFile: true },
    { feat: 'CDS', qual: 'gene', val: '^cox2$', color: '#1f77b4', cap: 'Complex IV [#1f77b4]' },
    { feat: 'CDS', qual: 'gene', val: '^nad1$', color: '#2ca02c', cap: 'Complex I [#ffe700]' }
  ];
  const read = savedSpecificRules(saved);
  assert.deepEqual(read, [
    { ...saved[0], cap: 'Complex IV' }, { ...saved[1], cap: 'Complex IV' }, saved[2]
  ]);
  // A rule row's key is its selector's id, never its caption: reading the saved captions moves no row.
  // (The `Caption [#rrggbb]` keys the older build drew are read by the legacy Session reader, step RI2.)
  assert.deepEqual(read.map((rule) => ruleRowId(rule)), saved.map((rule) => ruleRowId(rule)));
  const text = saved.map((rule) => [rule.feat, rule.qual, rule.val, rule.color, rule.cap].join('\t')).join('\n');
  assert.deepEqual(prepareSpecificColorImport(text).nextRules.map((rule) => rule.cap), ['Complex IV', 'Complex IV', 'Complex I [#ffe700]']);
});

// OV-1100 (R15-19 B, OIC-030): a rule commit writes the drawing it was made
// in, also when the shown drawing changes while its rules are matched, and the
// owner reports the write as pending until it ends, so a switch waits for it.
test('a rule commit writes its own drawing and is pending until it ends', async () => {
  const linear = {
    manualSpecificRules: [], featureColorOverrides: { b: { color: '#abcdef', caption: 'Linear fill' } },
    featureOverrides: {}, addedLegendCaptions: { value: new Set() }, legendEntries: { value: [] },
    legendColorOverrides: {}, newSpecRule: { feat: 'CDS', qual: 'gene', val: 'a', color: '#000000', cap: '' }
  };
  const s = setup(evaluatePythonRules, { linear });
  let release, started;
  const ready = new Promise(resolve => { started = resolve; });
  s.setLegendPreparation(() => new Promise(resolve => { release = resolve; started(); }));
  assert.equal(s.actions.ruleWritePending(), false);
  const pending = s.actions.commitSpecificRules(() => [{ feat: 'CDS', qual: 'gene', val: 'b', color: '#112233', cap: 'B' }]);
  await untilHeld(ready, pending);
  assert.equal(s.actions.ruleWritePending(), true, 'a switch waits for the rule being matched');
  s.state.mode.value = 'linear';
  s.setLegendPreparation(async () => {});
  release();
  await pending;
  assert.equal(s.actions.ruleWritePending(), false);
  assert.deepEqual(s.state.manualSpecificRules.map(rule => rule.cap), ['B'], 'the Circular rules');
  // A catalog feature's fill is keyed by its identity (record key, feature id).
  assert.equal(s.state.featureColorOverrides['record-1\u0000b']?.color, '#112233', 'the Circular fill');
  assert.deepEqual(linear.manualSpecificRules, []);
  assert.deepEqual(linear.featureColorOverrides, { b: { color: '#abcdef', caption: 'Linear fill' } }, 'the Linear fill is kept');
});

// D-21 (Q-ORIGIN-1 = A): preset rows are the user's, as hand-made rows are:
// Remove and a new rules file never take them, in any drawing.
const withPreset = (s, text) => {
  const [feat, qual, val, color, cap] = text.trim().split('\t');
  s.state.specificRulePresets.splice(0, Infinity, { id: 'preset', label: 'Preset', rules: [{ feat, qual, val, color, cap }] });
  s.state.selectedSpecificPreset.value = 'preset';
  return s.actions.applySpecificRulePreset();
};
const presetText = 'CDS\tgene\ta\t#0000ff\tPreset\n';
const fileText = 'CDS\tgene\tb\t#ff0000\tFile\n';
const rows = (s) => s.state.manualSpecificRules.map((rule) => [rule.cap, rule.fromFile === true]);

test('a preset applied after a rules file keeps its rows when the card is removed (D-21)', async () => {
  const s = setup();
  assert.equal(await s.actions.importSpecificRules(fileText), 1);
  assert.deepEqual(rows(s), [['File', true]]);
  await withPreset(s, presetText);
  assert.deepEqual(rows(s), [['Preset', false]]);
  assert.equal(await s.actions.removeImportedSpecificRules(s.state), true);
  assert.deepEqual(rows(s), [['Preset', false]]);
});

// OV-4624 (D-100): Python reads the patterns of a rules file and names the file line of the one it refuses, as the
// command line names it; a row added in the editor has no file line, so its refusal names none. With a Result shown
// the unseen-rule check asks first, with none the commit does: both send the file lines.
for (const results of [[{ name: 'figure', content: 'before' }], []]) {
  test(`a rules file whose pattern Python refuses names its file line (${results.length} Result shown, OV-4624)`, async () => {
    const s = setup(catalogRulesAsWorker);
    s.state.results.value = results;
    const refusal = await s.actions.importSpecificRules(
      '# note\nfeature_type\tqualifier_key\tvalue\tcolor\nCDS\tgene\ta\t#123456\n\nCDS\tgene\t(\t#654321\n').then(
      (outcome) => ({ outcome }), (error) => error);
    assert.deepEqual([refusal.code, refusal.context?.row, s.state.manualSpecificRules], ['REGEX_SYNTAX', 5, []]);
  });
}
test('a pattern added in the editor that Python refuses names no file line (OV-4624)', () => withDocument(async () => {
  const s = setup(catalogRulesAsWorker);
  s.state.manualSpecificRules.push({ feat: 'CDS', qual: 'gene', val: 'a', color: '#112233', cap: '' });
  Object.assign(s.state.newSpecRule, { val: '(' });
  await s.actions.addSpecificRule();
  assert.deepEqual([s.state.errorLog.value?.code, s.state.errorLog.value?.context?.row, s.state.manualSpecificRules.length],
    ['REGEX_SYNTAX', undefined, 1]);
}));
// What Generate makes of the Specific colors text its writer wrote: the number of rules its reader reads (null for no
// table), or the text of its refusal; with `product`, the number of those rules a CDS with that product matches.
/** @param {string} text @param {string | null} [product] @returns {Promise<number | string | null>} */
const generateRead = async (text, product = null) => JSON.parse(await evaluatePython(`
import json, os, tempfile
from types import SimpleNamespace
from gbdraw.features.colors import build_specific_color_rules
from gbdraw.features.selector_values import iter_specific_color_rules
from gbdraw.io.colors import read_color_table
text, product = payload
handle, path = tempfile.mkstemp(suffix='.tsv')
with os.fdopen(handle, 'w', encoding='utf-8') as out:
    out.write(text)
try:
    table = read_color_table(path)
    rules = None if table is None else build_specific_color_rules(table)
    feature = SimpleNamespace(type='CDS', qualifiers={'product': [product]})
    result = json.dumps(None if rules is None else len(rules) if product is None
                        else len(list(iter_specific_color_rules(feature, rules, 'record-1', selector=None, instance=None))))
except Exception as exc:
    result = json.dumps(str(exc))
`, [text, product]));
// OV-4648: Generate writes a rule whose type starts with `#` as a line its reader takes for a comment, so it draws no
// rule from it and refuses nothing; the editor check judges that row the same way, also when its pattern is one Python
// refuses: it colors no feature, so the editor asks whether to add a rule the figure does not show.
test('a rule whose type starts with # is a comment to the editor check, as to Generate (OV-4648)', () => withDocument(async () => {
  const asked = [];
  const s = setup(catalogRulesAsWorker, { askChoice: async (request) => { asked.push(request.title); return 'anyway'; } });
  Object.assign(s.state.newSpecRule, { feat: '#x', qual: 'gene', val: '(', color: '#ff0000', cap: '' });
  await s.actions.addSpecificRule();
  assert.deepEqual([s.state.errorLog.value?.code ?? null, asked, s.state.manualSpecificRules.map((rule) => rule.feat)],
    [null, ['Color Rule Not Shown'], ['#x']], 'the editor check refuses nothing, the rule colors nothing, and the row is added');
  const generated = await generateRead(serializeSpecificRules(s.state.manualSpecificRules));
  assert.ok(generated === null || generated === 0, `Generate draws no rule and refuses nothing either (${generated})`);
}));
// OV-4649: Generate's reader skips a line whose first two cells are `feature_type` and `qualifier_key` as the header,
// so it draws no rule from a rule written as that line and refuses nothing; the editor check judges that row the same
// way, also when its pattern is one Python refuses.
test('a rule written as the header line is no rule to the editor check, as to Generate (OV-4649)', () => withDocument(async () => {
  const asked = [];
  const s = setup(catalogRulesAsWorker, { askChoice: async (request) => { asked.push(request.title); return 'anyway'; } });
  Object.assign(s.state.newSpecRule, { feat: 'feature_type', qual: 'qualifier_key', val: '(', color: '#ff0000', cap: '' });
  await s.actions.addSpecificRule();
  assert.deepEqual([s.state.errorLog.value?.code ?? null, asked, s.state.manualSpecificRules.map((rule) => rule.feat)],
    [null, ['Color Rule Not Shown'], ['feature_type']], 'the editor check refuses nothing, the rule colors nothing, and the row is added');
  const generated = await generateRead(serializeSpecificRules(s.state.manualSpecificRules));
  assert.ok(generated === null || generated === 0, `Generate draws no rule and refuses nothing either (${generated})`);
}));
// OV-4649 with a tab inside a cell (review r6, R6-1): Generate's writer writes the tab as a space, so the line is no
// header line and Generate refuses its pattern; the editor check judges the cells the writer writes, and refuses it too.
for (const [feat, qual] of [['feature_type\tqualifier_key', 'x'], ['feature_type', 'qualifier_key\tx']]) {
  test(`a rule whose cells hold the header cells and a tab is refused by the editor check, as by Generate (${JSON.stringify([feat, qual])})`, () => withDocument(async () => {
    const s = setup(catalogRulesAsWorker);
    const rule = { feat, qual, val: '(', color: '#ff0000', cap: '' };
    Object.assign(s.state.newSpecRule, rule);
    await s.actions.addSpecificRule();
    assert.deepEqual([s.state.errorLog.value?.code, s.state.manualSpecificRules.length], ['REGEX_SYNTAX', 0]);
    const generated = await generateRead(serializeSpecificRules([rule]));
    assert.match(String(generated), /^Invalid regex in specific color table at row 1/);
  }));
}
// OV-4720: Generate's writer writes a tab inside a pattern as a space, so Generate colors a feature whose product holds
// the space; the editor check judges the written pattern, so the rule colors that feature and the editor asks nothing.
test('a pattern with a tab inside matches what Generate matches with the written space (OV-4720)', () => withDocument(async () => {
  const asked = [];
  const s = setup(catalogRulesAsWorker, { askChoice: async (request) => { asked.push(request.title); return 'anyway'; } });
  s.state.extractedFeatures.value = [...s.state.extractedFeatures.value, { type: 'CDS', svg_id: 'c', record_key: 'record-1',
    biological_feature_id: 'c', qualifiers: { product: ['NA DH'] } }];
  Object.assign(s.state.newSpecRule, { feat: 'CDS', qual: 'product', val: 'NA\tDH', color: '#ff0000', cap: '' });
  await s.actions.addSpecificRule();
  assert.deepEqual([s.state.errorLog.value?.code ?? null, asked, s.state.manualSpecificRules.map((rule) => rule.val)],
    [null, [], ['NA\tDH']], 'the editor check matches the feature, so the row is added without a question');
  assert.equal(await generateRead(serializeSpecificRules(s.state.manualSpecificRules), 'NA DH'), 1,
    'Generate colors the same feature');
}));

// OV-4721: a color edit sends the rules with the cells Generate's writer writes, so Python's synthesis sees the rule
// with a tab inside its pattern color the feature whose product holds the written space, as Generate draws it: the
// edited table gives that feature the edit's color in Generate too.
test('a color edit judges a pattern with a tab inside as Generate does, with the written space (OV-4721)', async () => {
  const s = setup();
  const feature = { type: 'CDS', svg_id: 'c', record_key: 'record-1', biological_feature_id: 'c', qualifiers: { product: ['NA DH'], gene: ['cg'] } };
  const other = { type: 'CDS', svg_id: 'd', record_key: 'record-1', biological_feature_id: 'd', qualifiers: { product: ['NA DH'], gene: ['dg'] } };
  s.state.extractedFeatures.value = [...s.state.extractedFeatures.value, feature, other];
  const tabbed = { feat: 'CDS', qual: 'product', val: 'NA\tDH', color: '#aa0000', cap: 'NADH' };
  assert.equal(await s.actions.commitSpecificRules(() => [tabbed]), true);
  assert.equal(await s.actions.commitSpecificRules(s.actions.groupColorRules([feature], '#00bb00', 'Picked', 'group')), true);
  const written = parseSpecificRules(serializeSpecificRules(s.state.manualSpecificRules)).rules;
  const { records: [{ winners }] } = await evaluatePythonRules({ kind: 'color', rules: written });
  assert.deepEqual(written.filter((_, index) => winners[index].includes('c')).map((rule) => rule.color), ['#00bb00'],
    'Generate gives the edited feature the edit\'s color');
  assert.deepEqual(written.filter((_, index) => winners[index].includes('d')).map((rule) => rule.color), ['#aa0000'],
    'the other feature keeps the old rule\'s color');
  assert.equal(s.state.manualSpecificRules.find((rule) => rule.color === '#aa0000')?.val, 'NA\tDH',
    'the old rule keeps the cells the editor holds');
});

test('a rules file after a preset adds its rows after the preset rows, and Remove gives the preset rows back (D-21)', async () => {
  const s = setup();
  await withPreset(s, presetText);
  assert.equal(await s.actions.importSpecificRules(fileText), 1);
  assert.deepEqual(rows(s), [['Preset', false], ['File', true]]);
  assert.equal(await s.actions.removeImportedSpecificRules(s.state), true);
  assert.deepEqual(rows(s), [['Preset', false]]);
});

// watchers.js: a rules file loaded in one mode takes back the card's earlier
// rows in the other drawing; a preset there has none.
test('a rules file loaded in one mode leaves a preset of the drawing not shown as it is (D-21)', async () => {
  const s = setup();
  await withPreset(s, presetText);
  s.state.mode = { value: 'linear' };
  withModeDrawings(s.state, { circular: s.state, linear: { manualSpecificRules: [] } });
  const listed = JSON.stringify([s.state.manualSpecificRules, s.state.legendEntries.value]);
  assert.equal(await s.actions.removeImportedSpecificRules(s.state), true);
  assert.equal(JSON.stringify([s.state.manualSpecificRules, s.state.legendEntries.value]), listed);
});

// Review r1 (OV-244): a group build runs across Python's synthesis; a synthesis
// that waits until the test releases it, so the test can change what it read.
const heldSynthesis = () => {
  /** @type {(() => void) | null} */
  let release = null;
  let calls = 0;
  /** @type {(value?: unknown) => void} */
  let started = () => {};
  const running = new Promise((resolve) => { started = resolve; });
  /** @param {unknown} request */
  const synthesize = async (request) => {
    calls += 1;
    if (calls === 1) {
      started();
      await new Promise((resolve) => { release = () => resolve(undefined); });
    }
    return synthesizePythonColorRules(request);
  };
  return { synthesize, running, release: () => release?.(), calls: () => calls };
};

test('a group edit whose table another owner replaced in place during the synthesis writes nothing', async () => {
  const held = heldSynthesis();
  const s = setup(evaluatePythonRules, { synthesize: held.synthesize });
  assert.equal(await s.actions.commitSpecificRules(() => rules), true);
  const [feature] = s.state.extractedFeatures.value;
  const pending = s.actions.commitSpecificRules(s.actions.groupColorRules([feature], '#ff0000', 'Picked', 'group'));
  await held.running;
  // An Undo or a Session Load installs its table into the same array (`install`).
  const restored = { feat: 'CDS', qual: 'gene', val: 'b', color: '#778899', cap: 'Restored' };
  s.state.manualSpecificRules.splice(0, s.state.manualSpecificRules.length, restored);
  held.release();
  assert.equal(await pending, false);
  assert.deepEqual(JSON.parse(JSON.stringify(s.state.manualSpecificRules)), [restored]);
});

test('a group edit whose catalog changed during the synthesis is synthesized again over the new catalog', async () => {
  const held = heldSynthesis();
  const s = setup(evaluatePythonRules, { synthesize: held.synthesize });
  const [feature, other] = s.state.extractedFeatures.value;
  const pending = s.actions.commitSpecificRules(s.actions.groupColorRules([feature], '#ff0000', 'Picked', 'group'));
  await held.running;
  // A source-replacing Generate adds a feature that the exact gene rule would also color.
  const added = { type: 'CDS', svg_id: 'c', record_key: 'record-1', biological_feature_id: 'c', qualifiers: { gene: ['a'] } };
  s.state.extractedFeatures.value = [feature, other, added];
  held.release();
  assert.equal(await pending, true);
  assert.equal(held.calls(), 2);
  assert.deepEqual(s.state.manualSpecificRules.map((rule) => [rule.qual, rule.color]), [['hash', '#ff0000']]);
  const [{ winners }] = (await evaluatePythonRules({ kind: 'color', rules: s.state.manualSpecificRules })).records;
  assert.deepEqual(winners, [['a']]);
});

test('a group edit whose rows a Generate reinstalled as equal clones during the synthesis is synthesized again and written', async () => {
  const held = heldSynthesis();
  const s = setup(evaluatePythonRules, { synthesize: held.synthesize });
  const kept = { feat: 'CDS', qual: 'gene', val: 'zzz', color: '#778899', cap: 'Kept' };
  assert.equal(await s.actions.commitSpecificRules(() => [kept]), true);
  const [feature, other] = s.state.extractedFeatures.value;
  const pending = s.actions.commitSpecificRules(s.actions.groupColorRules([feature], '#ff0000', 'Picked', 'group'));
  await held.running;
  // A Generate's activation installs cloned rows of the same content and replaces the catalog.
  const clones = JSON.parse(JSON.stringify(s.state.manualSpecificRules));
  s.state.manualSpecificRules.splice(0, s.state.manualSpecificRules.length, ...clones);
  s.state.extractedFeatures.value = [feature, other, { type: 'CDS', svg_id: 'c', record_key: 'record-1', biological_feature_id: 'c', qualifiers: { gene: ['a'] } }];
  held.release();
  assert.equal(await pending, true);
  assert.equal(held.calls(), 2);
  assert.deepEqual(s.state.manualSpecificRules.map((rule) => [rule.val, rule.color]).filter(([val]) => val === 'zzz'), [['zzz', '#778899']]);
  assert.ok(s.state.manualSpecificRules.some((rule) => rule.color === '#ff0000'));
});

// OV-2435: Python files a rule under its qualifier and visits only the
// qualifiers a feature has, so a rule without one colors nothing; the CLI
// color table refuses it. One check decides it for the Add form, a row edit,
// and the hint of a row that has none.
test('a specific color rule needs a qualifier; blank or spaces is none (OV-2435)', () => {
  for (const qual of ['', '   ', undefined, null]) assert.equal(specificRuleHasQualifier({ feat: 'CDS', qual, val: 'a' }), false, String(qual));
  assert.equal(specificRuleHasQualifier(null), false);
  for (const qual of ['product', ' gene ', 'hash']) assert.equal(specificRuleHasQualifier({ qual }), true, qual);
});
for (const qual of ['', '  ']) {
  test(`Add with the qualifier ${JSON.stringify(qual)} adds no rule and keeps the typed pattern (OV-2435)`, () => withDocument(async () => {
    const s=setup();
    s.state.errorLog={value:null};
    Object.assign(s.state.newSpecRule,{qual,val:'dehydrogenase'});
    await s.actions.addSpecificRule();
    assert.deepEqual([s.state.manualSpecificRules,s.transactions,s.state.newSpecRule.val],[[],[],'dehydrogenase']);
  }));
  // The field's `v-committed-value` shows the rule's qualifier again once the refused change has settled
  // (tests/web/committed-value.test.mjs); the action leaves the field to it.
  test(`a row edit that clears the qualifier (${JSON.stringify(qual)}) is refused and the rule keeps its qualifier (OV-2435)`, async () => {
    const s=setup();
    s.state.errorLog={value:null};
    s.state.manualSpecificRules.push({feat:'CDS',qual:'gene',val:'a',color:'#112233',cap:''});
    const input={value:qual,isConnected:true};
    assert.equal(await s.actions.setSpecificRuleField(0,'qual',qual,input),false);
    assert.deepEqual([s.state.manualSpecificRules[0].qual,input.value,s.transactions],['gene',qual,[]]);
  });
}
test('a row edit that gives a rule without a qualifier one is applied (OV-2435)', async () => {
  const s=setup();
  s.state.errorLog={value:null};
  s.state.manualSpecificRules.push({feat:'CDS',qual:'',val:'a',color:'#112233',cap:''});
  assert.equal(await s.actions.setSpecificRuleField(0,'qual','gene'),true);
  assert.deepEqual([s.state.manualSpecificRules[0].qual,s.transactions],['gene',['Edit specific color rule']]);
});

// OV-3461: a feature of no captioned rule is in the row Generate draws for it:
// its type's "other" row while a captioned rule of its type is used, no row
// for a feature of an uncaptioned rule then, and its type's row otherwise.
test('the popup reads a feature of no captioned rule in the row Generate draws for it (OV-3461)', () => {
  const s=setup();
  s.state.manualSpecificRules.push({feat:'CDS',qual:'gene',val:'a',color:'#112233',cap:'Alpha'});
  const [a,b]=s.state.extractedFeatures.value;
  recordColorMatches(s.request,[a,b],s.state.manualSpecificRules.map(ruleKey),index=>({matched:index===0?[0]:[],priorities:index===0?[0]:[]}));
  const captionOf=s.actions.effectiveLegendCaptions();
  assert.equal(captionOf(a),ruleRowId(s.state.manualSpecificRules[0]),'the feature is in its rule\'s row');
  assert.equal(captionOf(b),'other proteins','the default CDS is in the "other proteins" row');
  s.state.manualSpecificRules.push({feat:'CDS',qual:'gene',val:'b',color:'#445566',cap:''});
  recordColorMatches(s.request,[a,b],s.state.manualSpecificRules.map(ruleKey),index=>({matched:[index],priorities:[0]}));
  assert.equal(s.actions.effectiveLegendCaptions()(b),'','a feature of an uncaptioned rule is in no row');
  s.state.manualSpecificRules.splice(0,1);
  assert.equal(s.actions.effectiveLegendCaptions()(b),'CDS','without a used captioned rule the type keeps its row');
});

// A rule whose match the displayed features decline (a `location` rule on features drawn without a location) leaves
// their matches unknown until the rerender it asks for. Until then the commit reads such a feature by its best known
// match, so a shown rule row it still draws keeps its rename and stroke; Generate draws "foo" when the location rule
// does not match. The row's key is its rule's selector id.
test('a rule commit keeps a shown rule row while another rule\'s match is not known', async () => {
  const s = setup();
  const ref = (value) => ({ value });
  const unknown = { drawnSelector: null, selector: { hash: 'zz' } };
  const foo = { feat: 'CDS', qual: 'gene', val: '^a$', color: '#ff0000', cap: 'foo' };
  const FOO = ruleRowId(foo);
  const rows = [[FOO, '#ff0000'], ['other proteins', '#54bcf8']];
  s.state.extractedFeatures.value = [
    { type: 'CDS', svg_id: 'a', fill_color: '#ff0000', qualifiers: { gene: ['a'] }, ...unknown },
    { type: 'CDS', svg_id: 'b', fill_color: '#54bcf8', qualifiers: { gene: ['b'] }, ...unknown }
  ];
  Object.assign(s.state, {
    appliedPaletteColors: ref({ CDS: '#54bcf8', default: '#cccccc' }),
    originalLegendOrder: ref(rows.map(([key]) => key)), deletedLegendEntries: ref([]), dormantLegendEntries: ref([]),
    originalLegendColors: ref(Object.fromEntries(rows)), legendStrokeOverrides: { [FOO]: { ...STROKE } },
    legendColorOverrides: {}, adv: {}, selectedResultIndex: ref(0), svgContainer: mounted(rows), svgContent: ref('<svg/>')
  });
  s.state.manualSpecificRules.push({ ...foo });
  s.state.legendEntries.value = [{ caption: 'Foo renamed', originalCaption: FOO }, { caption: 'other proteins', originalCaption: 'other proteins' }];
  const legend = createLegendManager({
    state: s.view, commitLegendRowRules: () => true, readLegendRowColors: (drawing) => displayedLegendRowColors(s.view, drawing, [])
  });
  let live = null;
  s.setLegendPreparation(async (intents, options) => {
    if (live) return;
    const prepared = await legend.prepareFileLegendEntries(intents, options);
    prepared.apply();
    const drawing = s.view.activeDrawing();
    live = {
      rows: drawing.legendEntries.value.map((entry) => [legendEntryKey(entry), entry.caption]),
      strokes: { ...drawing.legendStrokeOverrides }, dormant: drawing.dormantLegendEntries.value.map(legendEntryKey)
    };
  });
  const located = { feat: 'CDS', qual: 'location', val: 'zzz', color: '#00ff00', cap: 'loc' };
  assert.equal(await s.actions.commitSpecificRules((current) => [located, ...current]), true);
  assert.deepEqual(live.rows, [[FOO, 'Foo renamed'], ['other proteins', 'other proteins']], 'the row "foo" stays live with its rename');
  assert.deepEqual({ ...live.strokes[FOO] }, STROKE);
  assert.deepEqual(live.dormant, []);
});

// OV-4211, OV-4213: a Legend row's color edit recolors every drawer of the row: each type whose default
// color draws the row takes the color as its default color, and each rule of the row is revised, so the row stays
// one row in the new color. The edit goes through the app's History wrappers (app/history-wrappers.js) over the real
// rule owner, Legend preparation and color owner; a type's default color is its applied palette color here. Each
// route is one History step, and Undo restores every drawer.
// The wrappers' module reads Vue from `window` once, when it loads.
const loadFeatureEditHistory = async () => {
  const vue = { computed: (get) => ({ get value() { return get(); } }), reactive: (value) => value, ref: (value) => ({ value }) };
  globalThis.window = { Vue: vue };
  try { return (await import('../../gbdraw/web/js/app/history-wrappers.js')).createFeatureEditHistory; } finally { delete globalThis.window; }
};
const rowDrawerEdit = async (route, fixture) => {
  let outcome = null;
  await withDocument(async () => { outcome = await rowDrawerEditOutcome(route, fixture); });
  return outcome;
};
// The app's color and Legend owners over a drawing of `rows`, and its History wrappers. `userDefaults`: the user
// default colors the user set.
const rowDrawerState = async ({ rows, listed, features, rules = [], palette, key = 'tRNA', userDefaults = {}, deleted = [] }) => {
  const createFeatureEditHistory = await loadFeatureEditHistory();
  let legend = null;
  /** @param {Record<string, any>} state */
  const snapshot = (state) => () => structuredClone({
    rules: state.manualSpecificRules, entries: state.legendEntries.value, colors: state.legendColorOverrides,
    palette: state.appliedPaletteColors.value
  });
  /** @param {Record<string, any>} state */
  const restore = (state) => ({ rules, entries, colors, palette: restored }) => {
    state.manualSpecificRules.splice(0, Infinity, ...structuredClone(rules));
    state.legendEntries.value = structuredClone(entries);
    Object.keys(state.legendColorOverrides).forEach((each) => { delete state.legendColorOverrides[each]; });
    Object.assign(state.legendColorOverrides, structuredClone(colors));
    state.appliedPaletteColors.value = structuredClone(restored);
  };
  const s = setup(undefined, {
    createHistory: (state) => createHistoryManager({
      buildIntent: snapshot(state), applyIntent: restore(state), buildCheckpoint: snapshot(state), applyCheckpoint: restore(state)
    }),
    prepareFileLegendEntries: (...args) => legend.prepareFileLegendEntries(...args)
  });
  // The Legend owner's rule rows commit through the rule owner, as app-setup.js wires them.
  legend = await typeRowState(s, { rows, features, rules, strokeOn: key, palette, deleted, commitLegendRowRules: s.actions.commitSpecificRules });
  s.state.legendEntries.value = listed.map(([caption, originalCaption]) => ({ caption, originalCaption }));
  Object.assign(s.state, { biologicalFeatures: { value: features }, clickedFeature: { value: null }, featureStyleScopeDialog: {},
    resetColorDialog: {}, legendRenameDialog: {}, featureStrokeOverrides: {} });
  const popup = createFeatureColorActions({ state: s.view, ...colorRulePorts(s.actions), otherLegendRowType: s.actions.otherLegendRowType,
    getFeatureElements: () => [], getFeatureFillElements: () => [], readUserDefaultColor: (_drawing, type) => userDefaults[type] ?? null,
    readDrawnTracks: () => [],
    setDefaultColor: (_drawing, type, value) => { s.state.appliedPaletteColors.value = { ...s.state.appliedPaletteColors.value, [type]: value }; },
    writeLegendRowColor: legend.writeLegendRowColor, findLegendRowNamed: legend.findLegendRowNamed });
  const wrappers = createFeatureEditHistory({
    state: s.view, runUndoable: s.history.runUndoable, LEGEND_FILL_DOMAINS: [], STROKE_DOMAINS: [],
    withHistory: (label, handler) => (choice) => s.history.runUndoable(label(), () => handler(choice)),
    editEditorIntent: () => () => assert.fail('no Legend-only color'), showingEditorIntent: (fn) => fn,
    updateLegendEntryColor: legend.updateLegendEntryColor, legendRowHasRules: legend.legendRowHasRules,
    setLegendRowColor: popup.setLegendRowColor, preparedLegendRowDefaultColorTypes: popup.preparedLegendRowDefaultColorTypes,
    handleColorScopeChoice: popup.handleColorScopeChoice, cancelFeatureStyleScope: () => {}
  });
  return { s, popup, wrappers };
};
const rowDrawerEditOutcome = async (route, { clicked, key = 'tRNA', color = '#123456', ...fixture }) => {
  const { s, popup, wrappers } = await rowDrawerState({ key, ...fixture });
  await s.history.initializeIntentBaseline();
  const read = () => ({
    rules: s.state.manualSpecificRules.map(({ val, color: value, cap }) => [val, value, cap]),
    palette: { ...s.state.appliedPaletteColors.value }, colors: { ...s.state.legendColorOverrides },
    keys: s.state.legendEntries.value.map(legendEntryKey)
  });
  const before = read();
  const index = s.state.legendEntries.value.findIndex((entry) => legendEntryKey(entry) === key);
  // app/history-inputs.js: the color input, or the dialog's choice, begins the step the edit runs on.
  await s.history.begin('Change color', { source: 'input-adapter', owner: { tagName: 'INPUT' } });
  if (route === 'popup') await wrappers.updateLegendEntryColorInPopup(index, color);
  else if (route === 'legend') await wrappers.updateLegendEntryColorShown(index, color);
  else {
    Object.assign(s.state.featureStyleScopeDialog, { show: true, kind: 'fill', feat: clicked, color, strokeColor: null, strokeWidth: null,
      legendName: key, matchingRule: null, siblingCount: 1, ruleMatchCount: 0, defaultColorChanges: popup.legendRowDefaultColorChanges(key) });
    await wrappers.handleColorScopeChoiceWithHistory('caption');
  }
  const after = read();
  const steps = s.history.getUndoCount();
  await s.history.undo();
  return { before, after, steps, undone: read() };
};
const trnaF = { type: 'tRNA', svg_id: 't1', record_key: 'record-1', biological_feature_id: 't1', qualifiers: { gene: ['trnF'] } };
const trnaV = { type: 'tRNA', svg_id: 't2', record_key: 'record-1', biological_feature_id: 't2', qualifiers: { gene: ['trnV'] } };
const rnr1 = { type: 'rRNA', svg_id: 'r1', record_key: 'record-1', biological_feature_id: 'r1', qualifiers: { gene: ['RNR1'] } };
const nd1 = { type: 'CDS', svg_id: 'nd1', record_key: 'record-1', biological_feature_id: 'nd1', qualifiers: { gene: ['ND1'] } };
const cox1 = { type: 'CDS', svg_id: 'cox1', record_key: 'record-1', biological_feature_id: 'cox1', qualifiers: { gene: ['COX1'] } };
// OV-4211: the rRNA row merged into the "tRNA" row (D-35: one name, one swatch). Its color edit gives both types the
// new default color and leaves no Legend color on rRNA's key, so the Legend shows the rRNA features' color.
for (const route of ['popup', 'scope']) {
  test(`a Legend row's color edit gives every type the merged row draws the new default color (OV-4211, ${route})`, async () => {
    const { before, after, steps, undone } = await rowDrawerEdit(route, {
      rows: [['tRNA', '#e8b441'], ['rRNA', '#e8b441', { display: 'none', 'data-legend-merged': 'tRNA' }]],
      listed: [['tRNA', 'tRNA'], ['tRNA', 'rRNA']], features: [trnaF, rnr1], palette: { tRNA: '#e8b441', rRNA: '#e8b441' }, clicked: trnaF
    });
    assert.deepEqual(after.palette, { tRNA: '#123456', rRNA: '#123456' }, 'both types\' default colors');
    assert.deepEqual(after.colors, {}, 'no Legend color on either key');
    assert.equal(steps, 1, 'one History step');
    assert.deepEqual(undone, before, 'Undo restores both default colors');
  });
}
// OV-4213: a rule (CDS ND1) captioned "tRNA" in tRNA's color shares the "tRNA" row with the tRNA features: its own
// row (its selector id) is merged into the type row "tRNA" (one name, one swatch). Its color edit writes every row
// the merged row stands for: it gives tRNA the new default color and revises the rule, so `gbdraw circular` draws
// one row "tRNA" (Python probe k_2b: tRNA, rRNA, the rule's row merged into "tRNA", other proteins).
const nd1InTrna = { feat: 'CDS', qual: 'gene', val: '^ND1$', color: '#e8b441', cap: 'tRNA' };
const ND1_IN_TRNA = ruleRowId(nd1InTrna);
for (const route of ['popup', 'scope', 'legend']) {
  test(`a Legend row's color edit of a type row a rule shares recolors the type and the rule (OV-4213, ${route})`, async () => {
    const keys = ['tRNA', 'rRNA', ND1_IN_TRNA, 'other proteins'];
    const { before, after, steps, undone } = await rowDrawerEdit(route, {
      rows: [['tRNA', '#e8b441'], ['rRNA', '#71ee7d'], [ND1_IN_TRNA, '#e8b441', { display: 'none', 'data-legend-merged': 'tRNA' }],
        ['other proteins', '#54bcf8']], listed: keys.map((key) => [key, key]),
      features: [trnaF, trnaV, rnr1, nd1, cox1], rules: [nd1InTrna],
      palette: { tRNA: '#e8b441', rRNA: '#71ee7d', CDS: '#54bcf8' }, clicked: trnaF
    });
    assert.deepEqual(after.rules, [['^ND1$', '#123456', 'tRNA']], 'the rule takes the color');
    assert.equal(after.palette.tRNA, '#123456', 'and tRNA\'s default color');
    assert.deepEqual(after.colors, {}, 'no Legend color');
    assert.deepEqual(after.keys, keys, 'one "tRNA" row, live');
    assert.equal(steps, 1, 'one History step');
    assert.deepEqual(undone, before, 'Undo restores the rule and tRNA\'s default color');
  });
}
// A rule of the type color value without a caption draws its features in their type's own row (PD-OI-2201). A color
// edit of that row sets the type's default color and leaves the rule's value, so its features follow the new color:
// with a feature the default color draws beside it, and with the rule drawing every feature of the row.
const paletteTrnaV = { feat: 'tRNA', qual: 'gene', val: '^trnV$', color: TYPE_COLOR_VALUE, cap: '' };
const paletteTrna = { feat: 'tRNA', qual: 'gene', val: '^trn', color: TYPE_COLOR_VALUE, cap: '' };
for (const [name, rule] of [['beside the default color', paletteTrnaV], ['alone', paletteTrna]]) {
  for (const route of ['popup', 'scope']) {
    test(`a Legend row's color edit of a type row a palette rule draws ${name} keeps the rule's palette value (${route})`, async () => {
      const keys = ['tRNA', 'other proteins'];
      const { before, after, steps, undone } = await rowDrawerEdit(route, {
        rows: [['tRNA', '#e8b441'], ['other proteins', '#54bcf8']], listed: keys.map((key) => [key, key]),
        features: [trnaF, trnaV, nd1], rules: [rule], palette: { tRNA: '#e8b441', CDS: '#54bcf8' }, clicked: trnaV
      });
      assert.deepEqual(after.rules, [[rule.val, TYPE_COLOR_VALUE, '']], 'the rule keeps the type color value');
      assert.equal(after.palette.tRNA, '#123456', 'tRNA\'s default color');
      assert.deepEqual(after.colors, {}, 'no Legend color');
      assert.deepEqual(after.keys, keys, 'one "tRNA" row, live');
      assert.equal(steps, 1, 'one History step');
      assert.deepEqual(undone, before, 'Undo restores tRNA\'s default color');
    });
  }
}
// OIC-029: the scope dialog's "Legend item" choice and the Legend item popup's Color say, for each type whose default
// color the edit sets, that it sets it or replaces the user's default color: the list `setLegendRowColor` sets.
const shownDefaultColors = async (fixture, clicked) => {
  let shown = null;
  await withDocument(async () => {
    const { s, popup } = await rowDrawerState(fixture);
    await popup.requestFeatureColorChange(clicked, '#123456');
    shown = { dialog: s.state.featureStyleScopeDialog.defaultColorChanges, legendItem: popup.legendRowDefaultColorChanges('tRNA') };
  });
  return shown;
};
// OV-4211: rRNA, given tRNA's color as its user default color and renamed "tRNA", merged into the "tRNA" row.
test('the scope dialog and the Legend item popup name every default color a merged row\'s color edit sets (OV-4211)', async () => {
  const shown = await shownDefaultColors({
    rows: [['tRNA', '#e8b441'], ['rRNA', '#e8b441', { display: 'none', 'data-legend-merged': 'tRNA' }]],
    listed: [['tRNA', 'tRNA'], ['tRNA', 'rRNA']], features: [trnaF, trnaV, rnr1], palette: { tRNA: '#e8b441', rRNA: '#e8b441' },
    userDefaults: { rRNA: '#e8b441' }
  }, trnaF);
  const expected = [{ type: 'tRNA', replacedColor: null }, { type: 'rRNA', replacedColor: '#e8b441' }];
  assert.deepEqual(shown, { dialog: expected, legendItem: expected });
});
// OV-4213: the "tRNA" row of tRNA's user default color and a rule captioned "tRNA": the Legend item popup's Color
// replaces that default color too (the popup shows the line beside the rule's, preview-item-popup.test.mjs).
test('the Legend item popup of a type row a rule shares names the default color its Color replaces (OV-4213)', async () => {
  const shown = await shownDefaultColors({
    rows: [['tRNA', '#aa0000'], ['rRNA', '#71ee7d'], ['other proteins', '#54bcf8']],
    listed: ['tRNA', 'rRNA', 'other proteins'].map((key) => [key, key]), features: [trnaF, trnaV, rnr1, nd1, cox1],
    rules: [{ feat: 'CDS', qual: 'gene', val: '^ND1$', color: '#aa0000', cap: 'tRNA' }],
    palette: { tRNA: '#aa0000', rRNA: '#71ee7d', CDS: '#54bcf8' }, userDefaults: { tRNA: '#aa0000' }
  }, trnaF);
  assert.deepEqual(shown, { dialog: [{ type: 'tRNA', replacedColor: '#aa0000' }], legendItem: [{ type: 'tRNA', replacedColor: '#aa0000' }] });
});
// The rows of one drawer keep their result: a type's own row sets the type's default color, a rule row and a row of
// several rules revise their rules; no Legend color, one History step, and Undo restores every drawer. (The Legend
// panel's color of a row without rules stays a Legend color of the row, as before.) The rows are listed in the
// default order, the order Generate draws them in.
// A rule row is keyed by its rule's selector id; a row of several rules is the first rule's row with the others'
// rows merged into it (one name, one swatch), as `gbdraw circular` draws them.
const alphaND1 = { feat: 'CDS', qual: 'gene', val: '^ND1$', color: '#ff0000', cap: 'alpha' };
const alphaCOX1 = { ...alphaND1, val: '^COX1$' };
const ALPHA_ND1 = ruleRowId(alphaND1);
const ONE_DRAWER_ROWS = [
  ['a type\'s own row', { rows: [['tRNA', '#e8b441'], ['other proteins', '#54bcf8']], features: [trnaF, nd1], clicked: trnaF },
    { palette: { tRNA: '#123456', CDS: '#54bcf8' }, rules: [] }],
  ['a rule row', { rows: [['tRNA', '#e8b441'], [ALPHA_ND1, '#ff0000'], ['other proteins', '#54bcf8']], features: [trnaF, nd1, cox1],
    rules: [alphaND1], clicked: nd1, key: ALPHA_ND1 }, { palette: { tRNA: '#e8b441', CDS: '#54bcf8' }, rules: [['^ND1$', '#123456', 'alpha']] }],
  ['a row of several rules', { rows: [['tRNA', '#e8b441'], [ALPHA_ND1, '#ff0000'], [ruleRowId(alphaCOX1), '#ff0000', { display: 'none', 'data-legend-merged': ALPHA_ND1 }]],
    features: [trnaF, nd1, cox1], rules: [alphaND1, alphaCOX1], clicked: nd1, key: ALPHA_ND1 },
  { palette: { tRNA: '#e8b441', CDS: '#54bcf8' }, rules: [['^ND1$', '#123456', 'alpha'], ['^COX1$', '#123456', 'alpha']] }]
];
for (const [name, fixture, expected] of ONE_DRAWER_ROWS) {
  for (const route of fixture.rules ? ['popup', 'scope', 'legend'] : ['popup', 'scope']) {
    test(`a Legend row's color edit of ${name} recolors its one drawer (${route})`, async () => {
      const { before, after, steps, undone } = await rowDrawerEdit(route, {
        listed: fixture.rows.map(([key]) => [key, key]), palette: { tRNA: '#e8b441', CDS: '#54bcf8' }, ...fixture
      });
      assert.deepEqual({ palette: after.palette, rules: after.rules }, expected);
      assert.deepEqual(after.colors, {}, 'no Legend color');
      assert.deepEqual(after.keys, before.keys, 'the row stays one row');
      assert.equal(steps, 1, 'one History step');
      assert.deepEqual(undone, before, 'Undo restores the drawer');
    });
  }
}
// OV-4214: the rule ND1 captioned "tRNA" in tRNA's color only joins the "tRNA" row, which the tRNA type draws first:
// its own row is merged into it. A commit that keeps the rule on that row (here a pattern edit, which moves the
// rule's row to the new selector's id) does not own the row: the Legend keeps "tRNA", as `gbdraw circular` draws it
// for the same rules (tRNA, rRNA, the rule's row merged into "tRNA", other proteins).
test('a rule edit that keeps a rule on the type row it joins keeps that row listed (OV-4214)', async () => {
  const keys = ['tRNA', 'rRNA', ruleRowId({ ...nd1InTrna, val: '^ND[1]$' }), 'other proteins'];
  const live = await typeRowCommit({
    rows: [['tRNA', '#e8b441'], ['rRNA', '#71ee7d'], [ND1_IN_TRNA, '#e8b441', { display: 'none', 'data-legend-merged': 'tRNA' }],
      ['other proteins', '#54bcf8']], features: [trnaF, trnaV, rnr1, nd1, cox1],
    rules: [nd1InTrna], palette: { tRNA: '#e8b441', rRNA: '#71ee7d', CDS: '#54bcf8' },
    edit: (current, revise) => current.map((rule) => revise(rule, { val: '^ND[1]$' })), strokeOn: 'tRNA'
  });
  assert.equal(live.owned.includes('tRNA'), false, 'the type row is not the commit\'s');
  assert.deepEqual(live.keys, keys, 'the Legend keys of `gbdraw circular` for the same rules');
  assert.deepEqual({ ...live.strokes.tRNA }, STROKE, 'the type row keeps its stroke record');
});
// Reset fill color over the app's color and Legend owners: the clicked feature's rule table, the listed rows and the
// deleted ones after the reset.
const resetOutcome = async ({ clicked, ...fixture }) => {
  let outcome = null;
  await withDocument(async () => {
    const { s, popup } = await rowDrawerState(fixture);
    s.state.clickedFeature.value = { feat: clicked, svg_id: clicked.svg_id };
    await popup.resetClickedFeatureFillColor();
    outcome = {
      rules: s.state.manualSpecificRules.map(({ qual, val, color, cap }) => [qual, val, color, cap]),
      listed: s.state.legendEntries.value.map(({ caption, originalCaption }) => [caption, originalCaption]),
      deleted: s.state.deletedLegendEntries.value.map(legendEntryKey)
    };
  });
  return outcome;
};
const smallTrnV = { feat: 'tRNA', qual: 'gene', val: '^trnV$', color: '#ff00ff', cap: 'small' };
const SMALL_TRNV = ruleRowId(smallTrnV);
const trnaVReset = ['hash', '^t2@record-1$', TYPE_COLOR_VALUE, ''];
// Reset fill color writes the type color value without a caption (PD-OI-2201), so the feature joins its type's row as
// a feature of no rule, as removing its rule does. With the type row "tRNA" deleted, the commit reads the same rows
// as that removal: the row "small" goes, and the deletion of "tRNA", a row the commit does not re-key, stays.
test('Reset fill color of a feature whose type row is deleted reads the rows its rule\'s removal reads', async () => {
  const fixture = { rows: [[SMALL_TRNV, '#ff00ff'], ['other proteins', '#54bcf8']], deleted: [['tRNA', '#e8b441']],
    features: [trnaF, trnaV, nd1], rules: [smallTrnV], palette: { tRNA: '#e8b441', CDS: '#54bcf8' }, key: SMALL_TRNV };
  const reset = await resetOutcome({ ...fixture, listed: fixture.rows.map(([key]) => [key, key]), clicked: trnaV });
  assert.deepEqual(reset.rules, [['gene', '^trnV$', '#ff00ff', 'small'], trnaVReset], 'the feature takes the type color value');
  const removal = await typeRowCommit({ ...fixture, edit: () => [], strokeOn: SMALL_TRNV });
  assert.deepEqual(reset.listed.map(([, key]) => key), removal.keys, 'the listed rows of the removal');
  assert.deepEqual(reset.deleted, removal.deleted, 'and its deletions');
  assert.deepEqual(reset.deleted, ['tRNA']);
});
// The Reset color dialog counts the clicked feature's Legend item as the Color Change Scope dialog does: every row
// merged into the drawn row (here COX1's rule row, merged into ND1's). "Reset all" resets each of those rows' rules.
test('the Reset color dialog counts and Reset all resets every row merged into the feature\'s Legend row', () => withDocument(async () => {
  const fixture = ONE_DRAWER_ROWS[2][1];
  const { s, popup } = await rowDrawerState({ ...fixture, listed: fixture.rows.map(([key]) => [key, key]),
    palette: { tRNA: '#e8b441', CDS: '#54bcf8' } });
  s.state.clickedFeature.value = { feat: nd1, svg_id: nd1.svg_id };
  await popup.resetClickedFeatureFillColor();
  const { show, caption, siblingCount } = s.state.resetColorDialog;
  assert.deepEqual({ show, caption, siblingCount }, { show: true, caption: ALPHA_ND1, siblingCount: 1 },
    'the dialog names the drawn row and counts COX1, as the scope dialog does');
  assert.equal(popup.countLegendRowFeatures(ALPHA_ND1), siblingCount + 1, 'the scope dialog\'s count of the row');
  await popup.handleResetColorChoice('all');
  assert.deepEqual(s.state.manualSpecificRules.filter((rule) => rule.cap === 'alpha'), [], 'no rule of the row stays');
}));
// The type row renamed "transfer RNAs" keeps its key "tRNA"; the reset feature joins it, so the Legend lists it once,
// under the user's name, as Generate does for the key "tRNA".
test('Reset fill color of a feature whose type row is renamed lists that row once under its name', async () => {
  const reset = await resetOutcome({
    rows: [['tRNA', '#e8b441'], [SMALL_TRNV, '#ff00ff'], ['other proteins', '#54bcf8']],
    listed: [['transfer RNAs', 'tRNA'], [SMALL_TRNV, SMALL_TRNV], ['other proteins', 'other proteins']],
    features: [trnaF, trnaV, nd1], rules: [smallTrnV], palette: { tRNA: '#e8b441', CDS: '#54bcf8' }, clicked: trnaV, key: SMALL_TRNV
  });
  assert.deepEqual(reset.rules, [['gene', '^trnV$', '#ff00ff', 'small'], trnaVReset]);
  assert.deepEqual(reset.listed, [['transfer RNAs', 'tRNA'], ['other proteins', 'other proteins']]);
  assert.deepEqual(reset.deleted, []);
});
// A rule of the type color value named like the type row "tRNA" draws CDS a in the CDS color, in a row of its own
// (its selector id) beside the type row, drawn "tRNA (1)" beside "tRNA (2)". Adding rule H, which takes every tRNA
// feature, takes the type row "tRNA" (with "tRNA" deleted, its deletion stays), and removing H gives the feature
// back to it; the rule's row keeps its key throughout, and the type row's deletion stays on the type row (no rule
// row takes a type row's key, so no deletion of a type row hides the rule's row). The commit reads the same rows,
// keys, deletions and intents as for the same rule written in the hex it draws, so an intent is never "palette".
const paletteTrnaCaption = { feat: 'CDS', qual: 'gene', val: '^a$', color: TYPE_COLOR_VALUE, cap: 'tRNA' };
const PALETTE_TRNA = ruleRowId(paletteTrnaCaption);
const PALETTE_CASES = [
  ['stands beside the type row, which keeps its own key', { rows: [[PALETTE_TRNA, '#54bcf8'], ['other proteins', '#54bcf8'], ['tRNA', '#e6194b']],
    features: [{ ...fa, fill_color: '#54bcf8' }, fb, ft], rules: [], edit: (current) => [...current, ruleH], strokeOn: PALETTE_TRNA },
  [PALETTE_TRNA, 'other proteins', RULE_H], []],
  ['stands beside a deleted type row, whose deletion stays on it', { rows: [[PALETTE_TRNA, '#54bcf8'], ['other proteins', '#54bcf8']], deleted: [['tRNA', '#e6194b']],
    features: [{ ...fa, fill_color: '#54bcf8' }, fb, ft], rules: [], edit: (current) => [...current, ruleH], strokeOn: PALETTE_TRNA },
  [PALETTE_TRNA, 'other proteins', RULE_H], ['tRNA']],
  ['stands beside a rule of its own, with the type row gone', { rows: [[PALETTE_TRNA, '#54bcf8'], ['other proteins', '#54bcf8'], [RULE_H, '#00aa00']],
    features: [{ ...fa, fill_color: '#54bcf8' }, fb, { ...ft, fill_color: '#00aa00' }], rules: [ruleH],
    edit: (current) => current.filter((rule) => rule.cap !== 'x'), strokeOn: PALETTE_TRNA },
  [PALETTE_TRNA, 'other proteins'], []]
];
for (const [name, { rules, ...fixture }, keys, deleted] of PALETTE_CASES) {
  test(`a rule of the type color value ${name} keeps one row, as the same rule in its hex does`, async () => {
    const read = (color) => typeRowCommit({ ...fixture, rules: [{ ...paletteTrnaCaption, color }, ...rules] });
    const byPalette = await read(TYPE_COLOR_VALUE);
    assert.deepEqual(byPalette, await read('#54bcf8'));
    assert.deepEqual(byPalette.keys, keys, 'the Legend keys of `gbdraw circular`');
    assert.deepEqual(byPalette.deleted, deleted, 'no deletion hides the rule\'s row; a type row\'s deletion stays on it');
    assert.equal(byPalette.deleted.includes(PALETTE_TRNA), false, 'no deletion hides the rule\'s row');
    assert.equal(byPalette.intents.some((intent) => intent.color === TYPE_COLOR_VALUE), false, 'an intent is in the applied color');
  });
}
// A rule of the type color value with a caption draws a row of its own (PD-OI-2201): a color edit of that row is the
// user's choice of a color, so the rule takes the color picked (reviseLegendRowRules), the type's default color stays,
// and the type's "other" row stays listed; for a named `*` rule, the edited type's row gets a rule of its own before
// the `*` rule, which keeps its value (Q5 (i)). The popup, the scope dialog's "Legend item" and the Legend panel.
const highlightedTrnV = { feat: 'tRNA', qual: 'gene', val: '^trnV$', color: TYPE_COLOR_VALUE, cap: 'Highlighted' };
const highlightedEvery = { feat: '*', qual: 'gene', val: '^(trnV|ND1)$', color: TYPE_COLOR_VALUE, cap: 'Highlighted' };
const HIGHLIGHTED_TRNV = ruleRowId(highlightedTrnV);
const HIGHLIGHTED_TRNA = ruleRowId(highlightedEvery, 'tRNA');
const HIGHLIGHTED_CDS = ruleRowId(highlightedEvery, 'CDS');
for (const route of ['popup', 'scope', 'legend']) {
  test(`a Legend row's color edit of a named rule of the type color value gives the rule the color (${route})`, async () => {
    const keys = [HIGHLIGHTED_TRNV, 'other tRNAs', 'other proteins'];
    const { before, after, steps, undone } = await rowDrawerEdit(route, {
      rows: [[HIGHLIGHTED_TRNV, '#e8b441'], ['other tRNAs', '#e8b441'], ['other proteins', '#54bcf8']], listed: keys.map((key) => [key, key]),
      features: [trnaF, trnaV, nd1], rules: [highlightedTrnV], palette: { tRNA: '#e8b441', CDS: '#54bcf8' }, clicked: trnaV, key: HIGHLIGHTED_TRNV
    });
    assert.deepEqual(after.rules, [['^trnV$', '#123456', 'Highlighted']], 'the color picked replaces the type color value');
    assert.deepEqual(after.palette, before.palette, 'no default color changes');
    assert.deepEqual(after.colors, {}, 'no Legend color');
    assert.deepEqual(after.keys, keys, 'one "Highlighted" row; the "other" row stays');
    assert.equal(steps, 1, 'one History step');
    assert.deepEqual(undone, before, 'Undo restores the rule');
  });
  test(`a Legend row's color edit of one type's row of a named \`*\` rule of the type color value gives that type a rule (${route})`, async () => {
    const { before, after, steps, undone } = await rowDrawerEdit(route, {
      rows: [['other tRNAs', '#e8b441'], [HIGHLIGHTED_TRNA, '#e8b441'], [HIGHLIGHTED_CDS, '#54bcf8'], ['other proteins', '#54bcf8']],
      listed: [['other tRNAs', 'other tRNAs'], ['Highlighted', HIGHLIGHTED_TRNA], ['Highlighted', HIGHLIGHTED_CDS], ['other proteins', 'other proteins']],
      features: [trnaF, trnaV, nd1, cox1], rules: [highlightedEvery], palette: { tRNA: '#e8b441', CDS: '#54bcf8' }, clicked: nd1, key: HIGHLIGHTED_CDS
    });
    assert.deepEqual(after.rules, [['^(trnV|ND1)$', '#123456', 'Highlighted'], ['^(trnV|ND1)$', TYPE_COLOR_VALUE, 'Highlighted']],
      'a CDS rule in the color picked, before the `*` rule, which keeps its value');
    assert.deepEqual(after.palette, before.palette, 'no default color changes');
    assert.deepEqual(after.colors, {}, 'no Legend color');
    // The row's place after the commit is the Legend order's (remaining work, OV-4134); its rows are these: the CDS
    // row is the new CDS rule's row.
    assert.deepEqual([...after.keys].sort(), [ruleRowId({ ...highlightedEvery, feat: 'CDS' }), HIGHLIGHTED_TRNA, 'other proteins', 'other tRNAs'].sort());
    assert.equal(steps, 1, 'one History step');
    assert.deepEqual(undone, before, 'Undo restores the rules');
  });
}

// ---- OV-4134, OV-4136, OV-4137: the Legend order a rule commit leaves, and the row order Generate sends ----
// The user's order is the recorded flag the order acts write (`legendOrderEdited`); a commit with no answer from
// Python places its added rows, in the default order, where Python's rows of the next rule table put them.
const { legendEditConfigLeaves } = await import('../../gbdraw/web/js/services/legend-draft-rows.js');
const fr = { type: 'rRNA', svg_id: 'r', fill_color: '#2ca02c', qualifiers: { gene: ['r'] } };
const ORDER_PALETTE = { CDS: '#54bcf8', tRNA: '#e6194b', rRNA: '#2ca02c' };
const ROWS3 = [['tRNA', '#e6194b'], ['rRNA', '#2ca02c'], ['CDS', '#54bcf8']];
const NO_PAD = { top: 0, right: 0, bottom: 0, left: 0 };
// No rules reach the leaves below, so no Result's features are read.
const NO_RESULTS = { renderedFeaturesByResult: [[]], palette: {} };
// The Legend `listed` in the order an order act left (`edited`, the flag it wrote), a rule commit `edit` with no
// answer from Python, and what the commit leaves: the list, the flag, and the row order a request then sends.
const orderCommit = async ({ rows, features, listed, edited, edit, inventory = null, palette = ORDER_PALETTE }) => {
  const s = setup();
  const legend = await typeRowState(s, { rows, features, rules: [], listed, palette, strokeOn: rows[0][0] });
  if (inventory) s.state.originalLegendOrder.value = [...inventory];
  s.view.activeDrawing().legendOrderEdited.value = edited;
  let live = null;
  s.setLegendPreparation(async (intents, options) => {
    if (live) return;
    const prepared = await legend.prepareFileLegendEntries(intents, options);
    prepared.apply();
    const drawing = s.view.activeDrawing();
    const entries = drawing.legendEntries.value;
    const listedAfter = entries.map(legendEntryKey);
    live = {
      listed: listedAfter, edited: drawing.legendOrderEdited.value,
      // The request after the redraw, which draws every listed row: Python's rows are the listed ones.
      rowOrder: legendEditConfigLeaves({
        rules: [], results: NO_RESULTS, canvasPadding: NO_PAD, pythonRowKeys: listedAfter, orderEdited: drawing.legendOrderEdited.value,
        legendEntries: entries, deletedLegendEntries: drawing.deletedLegendEntries.value,
        dormantLegendEntries: drawing.dormantLegendEntries.value, originalLegendOrder: [...s.state.originalLegendOrder.value]
      })['objects.legends.row_order'] ?? null
    };
  });
  assert.equal(await s.actions.commitSpecificRules(edit), true);
  return live;
};
const alphaOnA = { feat: 'CDS', qual: 'gene', val: '^a$', color: '#ff0000', cap: 'alpha' };
const xOnTrna = { feat: 'tRNA', qual: 'gene', val: '^t$', color: '#00aa00', cap: 'x' };
// A rule row is keyed by its rule's row id (`ruleRowId`), never by its caption.
const [ALPHA_ROW, X_ROW] = [alphaOnA, xOnTrna].map((rule) => ruleRowId(rule));
for (const [name, input, expected] of [
  ['P-A (OV-4136): after a Move of CDS to the top, a rule on one CDS keeps the user\'s order',
    { rows: ROWS3, features: [ft, fr, fa, fb], listed: ['CDS', 'tRNA', 'rRNA'], edited: true, edit: (c) => [...c, alphaOnA] },
    { listed: ['tRNA', 'rRNA', ALPHA_ROW], edited: true, rowOrder: ['tRNA', 'rRNA', ALPHA_ROW] }],
  ['P-B (OV-4136): after a Move of tRNA to the bottom, a rule on every tRNA adds its row last, and Generate keeps it there',
    { rows: ROWS3, features: [ft, fr, fa, fb], listed: ['rRNA', 'CDS', 'tRNA'], edited: true, edit: (c) => [...c, xOnTrna] },
    { listed: ['rRNA', 'CDS', X_ROW], edited: true, rowOrder: ['rRNA', 'CDS', X_ROW] }],
  ['P-C (OV-4136): a Sort Z to A stays the user\'s order when a rule takes one of its rows',
    { rows: [['CDS', '#54bcf8'], ['tRNA', '#e6194b']], features: [fa, fb, ft], listed: ['tRNA', 'CDS'], edited: true, edit: (c) => [...c, alphaOnA] },
    { listed: ['tRNA', ALPHA_ROW], edited: true, rowOrder: ['tRNA', ALPHA_ROW] }],
  ['P-D (OV-4137): in the default order a rule\'s row takes the place Generate draws it in',
    { rows: ROWS3, features: [ft, fr, fa, fb], listed: ['tRNA', 'rRNA', 'CDS'], edited: false, edit: (c) => [...c, xOnTrna] },
    { listed: [X_ROW, 'rRNA', 'CDS'], edited: false, rowOrder: null }],
  ['P-E: in the default order a row Generate draws last is added last',
    { rows: ROWS3, features: [ft, fr, fa, fb], listed: ['tRNA', 'rRNA', 'CDS'], edited: false, edit: (c) => [...c, alphaOnA] },
    { listed: ['tRNA', 'rRNA', ALPHA_ROW], edited: false, rowOrder: null }],
  ['OV-4134: a rule committed again after Clear All, with no Move, goes before the GC rows and sends no row order',
    { rows: [...ROWS3, ['GC content', '#888888']], features: [ft, fr, fa, fb], listed: ['tRNA', 'rRNA', 'CDS', 'GC content'],
      inventory: ['tRNA', 'rRNA', 'CDS', ALPHA_ROW, 'GC content'], edited: false, edit: (c) => [...c, alphaOnA] },
    { listed: ['tRNA', 'rRNA', ALPHA_ROW, 'GC content'], edited: false, rowOrder: null }]
]) {
  test(`the Legend order a rule commit leaves: ${name}`, async () => {
    assert.deepEqual(await orderCommit(input), expected);
  });
}
// Owner 2026-10-30: a Keep both row stays right after its target row, the row of its new name. That place is the
// user's order: the commit records it in its History step, so the automatic redraw replays it, Generate sends it as
// the row order, and Undo and Redo keep it. This holds when the target is the last ranked row too (OV-4244), where
// "right after it" is also last in the default order but Python draws a new rule row first.
for (const [name, target] of [
  ['a row Keep both splits off stays right after its target row in the request, after Undo and after Redo', 'rRNA'],
  ['OV-4244: a row Keep both splits off the last ranked row stays right after it in the request, after Undo and after Redo', 'CDS']
]) test(name, () => withDocument(async () => {
  const fu = { type: 'tRNA', svg_id: 'u', fill_color: '#e6194b', qualifiers: { gene: ['u'] } };
  let legend = null;
  /** @param {Record<string, any>} state */
  const snapshot = (state) => () => structuredClone({
    rules: state.manualSpecificRules, entries: state.legendEntries.value, edited: state.legendOrderEdited.value
  });
  /** @param {Record<string, any>} state */
  const restore = (state) => ({ rules, entries, edited }) => {
    state.manualSpecificRules.splice(0, Infinity, ...structuredClone(rules));
    state.legendEntries.value = structuredClone(entries);
    state.legendOrderEdited.value = edited;
  };
  const s = setup(undefined, {
    createHistory: (state) => createHistoryManager({
      buildIntent: snapshot(state), applyIntent: restore(state), buildCheckpoint: snapshot(state), applyCheckpoint: restore(state)
    }),
    prepareFileLegendEntries: (...args) => legend.prepareFileLegendEntries(...args)
  });
  legend = await typeRowState(s, { rows: ROWS3, features: [ft, fu, fr, fa, fb], rules: [], strokeOn: 'tRNA', palette: ORDER_PALETTE });
  await s.history.initializeIntentBaseline();
  const drawing = s.view.activeDrawing();
  // What the Legend name edit of one tRNA feature named `target`, with Keep both, passes (color-actions.js).
  const keepBoth = { feat: 'tRNA', qual: 'gene', val: '^t$', color: '#e6194b', cap: target };
  assert.equal(await s.actions.commitSpecificRules((current) => [...current, keepBoth], 'Rename legend item',
    { legendPlacement: { name: target, color: '#e6194b', at: target } }), true);
  const live = () => {
    const listed = drawing.legendEntries.value.map(legendEntryKey);
    return {
      listed, edited: drawing.legendOrderEdited.value,
      rowOrder: legendEditConfigLeaves({
        rules: [], results: NO_RESULTS, canvasPadding: NO_PAD, pythonRowKeys: listed, orderEdited: drawing.legendOrderEdited.value,
        legendEntries: drawing.legendEntries.value, deletedLegendEntries: drawing.deletedLegendEntries.value,
        dormantLegendEntries: drawing.dormantLegendEntries.value, originalLegendOrder: [...s.state.originalLegendOrder.value]
      })['objects.legends.row_order'] ?? null
    };
  };
  const placed = live();
  assert.equal(placed.listed.indexOf(ruleRowId(keepBoth)), placed.listed.indexOf(target) + 1, `the split row goes right after "${target}"`);
  assert.deepEqual(placed, { listed: placed.listed, edited: true, rowOrder: placed.listed },
    'the commit records the order as the user\'s own, and a request sends it');
  await s.history.undo();
  assert.deepEqual(live(), { listed: ['tRNA', 'rRNA', 'CDS'], edited: false, rowOrder: null }, 'Undo gives back the default order');
  await s.history.redo();
  assert.deepEqual(live(), placed, 'Redo gives back the split row after its target, recorded as the user\'s order');
}));

// OV-4245 (Owner D-429, 2026-12-14): an Add whose rule would color no drawn
// feature asks first (Color Rule Not Shown), through the root's choice dialog
// and the real History manager. Feature a has its own color ("This feature
// only": a `hash` row naming its instance), here twice.
const OWN_A = { feat: 'CDS', qual: 'hash', val: '^a@record-1$', color: '#ff0000', cap: '' };
const OWN_A_AGAIN = { ...OWN_A, val: 'a@record-1', color: '#00ff00' };
/** @param {string[]} answers The dialog's answers, in order; Cancel once they run out. */
// The shown Result was drawn with these feature types (`getCommittedRequest`), whatever Settings now hold.
/** @param {string[]} types */
const committedTypes = (types) => () => ({ diagramOptions: { selectedFeaturesSet: types } });
const unseenAdd = (answers = [], { evaluate = evaluatePythonRules, rules = [OWN_A, OWN_A_AGAIN],
  getCommittedRequest = committedTypes(['CDS', 'tRNA', 'rRNA']), ...options } = {}) => {
  /** @type {import('../../gbdraw/web/js/app/app-messages.js').ChoiceRequest[]} */
  const asked = [];
  /** @param {Record<string, any>} state */
  const sides = (state) => ({
    build: () => structuredClone({ rules: state.manualSpecificRules }),
    apply: ({ rules: restored }) => { state.manualSpecificRules.splice(0, Infinity, ...structuredClone(restored)); }
  });
  const s = setup(evaluate, { askChoice: async (request) => { asked.push(request); return answers.shift() ?? 'cancel'; },
    getCommittedRequest, createHistory: (state) => {
      const { build, apply } = sides(state);
      return createHistoryManager({ buildIntent: build, applyIntent: apply, buildCheckpoint: build, applyCheckpoint: apply });
    }, ...options });
  s.state.errorLog = { value: null };
  s.state.manualSpecificRules.push(...structuredClone(rules));
  // The state after a Generate: its rule table is prepared (`afterGenerate`), so the drawn features are known.
  const ready = async () => {
    await s.preparation.prepare();
    await s.history.initializeIntentBaseline();
  };
  /** @param {string} val @param {string} [qual] */
  const add = async (val, qual = 'gene') => {
    Object.assign(s.state.newSpecRule, { qual, val, cap: 'Shared' });
    await ready();
    return s.actions.addSpecificRule();
  };
  const table = () => s.state.manualSpecificRules.map((rule) => `${rule.qual} ${rule.val}`);
  const steps = () => [s.history.getUndoCount(), s.history.stackEntries('undo').at(-1)?.label];
  const question = (request = asked.at(-1)) => request && [request.title, request.description, request.items,
    request.actions.map(({ id, label, detail, tone }) => [id, label, detail, tone])];
  return { s, asked, add, ready, table, steps, question };
};
const OWN_COLOR_QUESTION = ['Color Rule Not Shown', 'The rule "Shared" colors no drawn feature:',
  ['1 feature has its own color, which wins over every color rule.'],
  [['reset', 'Reset its own color (1)', 'It is then drawn as this rule draws it.', 'primary'], ['anyway', 'Add the rule anyway', 'Nothing changes now.', undefined]]];
const OWN_ROWS = ['hash ^a@record-1$', 'hash a@record-1'];
test('an Add over features with their own colors asks; Cancel writes nothing and keeps the form (OV-4245)', () => withDocument(async () => {
  const u = unseenAdd(['cancel']);
  assert.equal(await u.add('^a$'), false);
  assert.deepEqual(u.question(), OWN_COLOR_QUESTION);
  assert.deepEqual([u.table(), u.steps()[0], u.s.state.newSpecRule.val], [OWN_ROWS, 0, '^a$']);
}));
test('Add the rule anyway writes the rule only, in one step (OV-4245)', () => withDocument(async () => {
  const u = unseenAdd(['anyway']);
  assert.equal(await u.add('^a$'), true);
  assert.deepEqual([u.asked.length, u.table(), u.steps()], [1, [...OWN_ROWS, 'gene ^a$'], [1, 'Add specific color rule']]);
}));
test('Reset its own color writes the rule and removes every own color row of the feature in one step; Undo restores them (OV-4245)', () => withDocument(async () => {
  const u = unseenAdd(['reset'], { rules: [OWN_A, { ...OWN_A, val: '^b@record-1$' }, OWN_A_AGAIN] });
  assert.equal(await u.add('^a$'), true);
  assert.deepEqual([u.table(), u.steps()], [['hash ^b@record-1$', 'gene ^a$'], [1, 'Add specific color rule']]);
  await u.s.history.undo();
  assert.deepEqual(u.table(), ['hash ^a@record-1$', 'hash ^b@record-1$', 'hash a@record-1']);
}));
test('an Add that colors some of its features asks nothing (OV-4245)', () => withDocument(async () => {
  const u = unseenAdd();
  assert.equal(await u.add('.'), true);
  assert.deepEqual([u.asked, u.table()], [[], [...OWN_ROWS, 'gene .']]);
}));
test('an Add that matches no drawn feature asks without Reset (OV-4245)', () => withDocument(async () => {
  const u = unseenAdd(['anyway']);
  assert.equal(await u.add('^z$'), true);
  assert.deepEqual(u.question(), ['Color Rule Not Shown', 'The rule "Shared" colors no drawn feature:',
    ['No drawn feature matches it.'], [['anyway', 'Add the rule anyway', 'Nothing changes now.', undefined]]]);
  assert.deepEqual(u.table(), [...OWN_ROWS, 'gene ^z$']);
}));
test('an Add shadowed by an earlier rule of the same qualifier asks without Reset (OV-4245)', () => withDocument(async () => {
  const u = unseenAdd(['cancel'], { rules: [{ feat: 'CDS', qual: 'gene', val: '^b$', color: '#445566', cap: 'First' }] });
  assert.equal(await u.add('b'), false);
  assert.deepEqual(u.question(), ['Color Rule Not Shown', 'The rule "Shared" colors no drawn feature:',
    ['1 feature is colored first by the rule "First".'], [['anyway', 'Add the rule anyway', 'Nothing changes now.', undefined]]]);
  assert.deepEqual(u.table(), ['gene ^b$']);
}));
// OV-4609: a rule colored first by a rule of the same name is told from it: both names give the values in which the
// two rows differ (feature type, qualifier, pattern, color, in the rules table's order). An earlier rule that draws the
// features as the Add would, the same color and Legend name, shows the rule: nothing asks.
test('an Add shadowed by a rule of its name names both by what differs; one shadowed by a rule that draws alike asks nothing (OV-4609)', () => withDocument(async () => {
  const anyway = [['anyway', 'Add the rule anyway', 'Nothing changes now.', undefined]];
  const u = unseenAdd(['cancel'], { rules: [{ feat: 'CDS', qual: 'gene', val: '^b$', color: '#445566', cap: 'Shared' }] });
  assert.equal(await u.add('b'), false);
  assert.deepEqual(u.question(), ['Color Rule Not Shown', 'The rule "Shared" (b, #112233) colors no drawn feature:',
    ['1 feature is colored first by the rule "Shared" (^b$, #445566).'], anyway]);
  const alike = unseenAdd([], { rules: [{ feat: 'CDS', qual: 'gene', val: '^b$', color: '#112233', cap: 'Shared' }] });
  assert.equal(await alike.add('b'), true);
  assert.deepEqual([alike.asked, alike.table()], [[], ['gene ^b$', 'gene b']]);
  // b is drawn alike, but a's own color wins over the rule drawn alike behind it: the Add asks for a, and Reset makes
  // it look as the rule draws it (D-491).
  const behind = unseenAdd(['cancel'], { rules: [OWN_A, OWN_A_AGAIN,
    { feat: 'CDS', qual: 'gene', val: '^[ab]$', color: '#112233', cap: 'Shared' }] });
  assert.equal(await behind.add('.'), false);
  assert.deepEqual(behind.question(), [OWN_COLOR_QUESTION[0], 'The rule "Shared" (.) colors no drawn feature:',
    ...OWN_COLOR_QUESTION.slice(2)]);
  // A rule that matches nothing is told from a row of its name too.
  const none = unseenAdd(['cancel'], { rules: [{ feat: 'CDS', qual: 'gene', val: '^b$', color: '#112233', cap: 'Shared' }] });
  assert.equal(await none.add('^z$'), false);
  assert.deepEqual(none.question(), ['Color Rule Not Shown', 'The rule "Shared" (^z$) colors no drawn feature:',
    ['No drawn feature matches it.'], anyway]);
}));
test('a failed match shows the Rule error without the question; Retry asks then, and a Retry after an answer does not ask again (OV-4245)', () => withDocument(async () => {
  let failing = true;
  const u = unseenAdd(['anyway'], { evaluate: async (payload) => {
    if (failing && payload.rules.some((rule) => rule.val === '^z$')) throw new Error('worker failed');
    return evaluatePythonRules(payload);
  } });
  assert.equal(await u.add('^z$'), false);
  assert.deepEqual([u.asked.length, u.table(), u.steps()[0], Boolean(u.s.state.errorLog.value)], [0, OWN_ROWS, 0, true]);
  failing = false;
  // The answered question, then a Legend step that fails once.
  let legendFails = true;
  u.s.setLegendPreparation(async () => { if (legendFails) { legendFails = false; throw new Error('legend failed'); } });
  assert.equal(await u.s.actions.retrySpecificRuleFailure(), false);
  assert.deepEqual([u.asked.length, u.table()], [1, OWN_ROWS]);
  assert.equal(await u.s.actions.retrySpecificRuleFailure(), true);
  assert.deepEqual([u.asked.length, u.table(), u.steps()], [1, [...OWN_ROWS, 'gene ^z$'], [1, 'Add specific color rule']]);
}));
// A match Python declines is unknown (`unseenRule` answers null: rule-matching-identity.test.mjs, feature-color-rule-hash.test.mjs);
// Python reads every row of the request, a `location` rule over an undrawn feature included, so only a Result without
// rows declines.
test('no question while no Result is shown, or for a batch of Results (OV-4245)', () => withDocument(async () => {
  for (const results of [[], [{ name: 'one', content: 'a' }, { name: 'two', content: 'b' }]]) {
    const u = unseenAdd();
    u.s.state.results.value = results;
    assert.equal(await u.add('^z$'), true);
    assert.deepEqual([u.asked, u.table()], [[], [...OWN_ROWS, 'gene ^z$']]);
  }
}));
// The shown table's rule matches may not be prepared: right after a Session Load, or after This feature only, whose
// own color row Python has not matched yet (OV-4248). An Add keeps every row of that table, so the request its own
// commit sends prepares them too: it asks then, and sends only that request (OV-4245).
test('an Add while the shown table is not prepared asks once its own request has prepared it, and sends that request only (OV-4245, OV-4248)', () => withDocument(async () => {
  /** @type {string[][]} */
  const sent = [];
  const u = unseenAdd(['anyway'], { evaluate: async (payload) => {
    if (payload.kind === 'color') sent.push(payload.rules.map((rule) => rule.val));
    return evaluatePythonRules(payload);
  } });
  Object.assign(u.s.state.newSpecRule, { qual: 'gene', val: '^a$', cap: 'Shared' });
  await u.s.history.initializeIntentBaseline();
  assert.equal(await u.s.actions.addSpecificRule(), true);
  assert.deepEqual([u.asked.map((request) => u.question(request)), u.table().at(-1), sent.length], [[OWN_COLOR_QUESTION], 'gene ^a$', 1]);
}));
// A rule that matches a feature of a type the drawing does not select draws
// it (Python's should_render_feature): it is seen, so nothing asks, while a
// selected-type feature with its own color still asks (OV-4245, review 1).
const GENE_ND1 = { type: 'gene', svg_id: 'g1', record_key: 'record-1', biological_feature_id: 'g1', qualifiers: { gene: ['ND1'] } };
test('an Add that draws a feature of an unselected type asks nothing; one over an own color still asks (OV-4245)', () => withDocument(async () => {
  const drawsGene = unseenAdd();
  drawsGene.s.state.biologicalFeatures.value = [GENE_ND1];
  drawsGene.s.state.newSpecRule.feat = 'gene';
  assert.equal(await drawsGene.add('^ND1$'), true);
  assert.deepEqual([drawsGene.asked, drawsGene.table().at(-1)], [[], 'gene ^ND1$']);
  const ownColor = unseenAdd(['cancel']);
  ownColor.s.state.biologicalFeatures.value = [GENE_ND1];
  assert.equal(await ownColor.add('^a$'), false);
  assert.deepEqual(ownColor.question(), OWN_COLOR_QUESTION);
}));
// The feature types apply on Generate: while Settings hold `gene` and the shown
// Result was drawn without it, the rerender after the Add draws gene ND1 with the
// rule (the types the shown Result was drawn with decide, as for its Legend rows),
// so nothing asks (OV-4245, review 2).
test('an Add for a type Settings hold but the shown Result was drawn without asks nothing: the rerender draws it (OV-4245)', () => withDocument(async () => {
  const u = unseenAdd();
  Object.assign(u.s.state, { adv: { features: ['CDS', 'tRNA', 'rRNA', 'gene'] } });
  u.s.state.biologicalFeatures.value = [GENE_ND1];
  u.s.state.newSpecRule.feat = 'gene';
  assert.equal(await u.add('^ND1$'), true);
  assert.deepEqual([u.asked, u.table().at(-1)], [[], 'gene ^ND1$']);
}));
// Design cases 5 and 6 (OV-4245): an edit, a pattern edit, and a Move of a
// rule that colors no drawn feature before and after the write ask; Cancel
// leaves the row (and reverts a pattern draft), and each choice is one step.
const COVERED = { feat: 'CDS', qual: 'gene', val: '^a$', color: '#112233', cap: 'Shared' };
const COVERED_TABLE = [OWN_A, OWN_A_AGAIN, COVERED];
const editAnswers = (write) => [...OWN_COLOR_QUESTION.slice(0, 3), [OWN_COLOR_QUESTION[3][0],
  ['anyway', write, 'Nothing changes now.', undefined]]];
test('a color edit of a rule over own colors asks; Cancel leaves the row, Apply the edit anyway writes it in one step (OV-4245)', () => withDocument(async () => {
  const u = unseenAdd(['cancel', 'anyway'], { rules: COVERED_TABLE });
  await u.ready();
  assert.equal(await u.s.actions.setSpecificRuleField(2, 'color', '#445566'), false);
  assert.deepEqual(u.question(), editAnswers('Apply the edit anyway'));
  assert.deepEqual([u.s.state.manualSpecificRules[2].color, u.steps()[0]], ['#112233', 0]);
  assert.equal(await u.s.actions.setSpecificRuleField(2, 'color', '#445566'), true);
  assert.deepEqual([u.asked.length, u.s.state.manualSpecificRules[2].color, u.steps()], [2, '#445566', [1, 'Edit specific color rule']]);
  // A type edit that the user cancels: the select shows the stored type again.
  const select = { isConnected: true, value: 'tRNA' };
  assert.equal(await u.s.actions.setSpecificRuleField(2, 'feat', 'tRNA', select), false);
  assert.deepEqual([u.asked.length, u.s.state.manualSpecificRules[2].feat, select.value, u.steps()[0]], [3, 'CDS', 'CDS', 1]);
}));
test('Reset on a table edit writes the edit and removes the own color rows in one step (OV-4245)', () => withDocument(async () => {
  const u = unseenAdd(['reset'], { rules: COVERED_TABLE });
  await u.ready();
  assert.equal(await u.s.actions.setSpecificRuleField(2, 'cap', 'Renamed'), true);
  assert.deepEqual([u.table(), u.s.state.manualSpecificRules[0].cap, u.steps()], [['gene ^a$'], 'Renamed', [1, 'Edit specific color rule']]);
  await u.s.history.undo();
  assert.deepEqual(u.table(), [...OWN_ROWS, 'gene ^a$']);
}));
test('a pattern edit that leaves a rule unseen asks; Cancel reverts the draft; one that colors a feature asks nothing (OV-4245)', () => withDocument(async () => {
  const u = unseenAdd(['cancel'], { rules: COVERED_TABLE });
  await u.ready();
  const row = u.s.state.manualSpecificRules[2];
  assert.equal(await u.s.actions.setSpecificRuleField(2, 'val', 'a'), false);
  assert.deepEqual(u.question(), editAnswers('Apply the edit anyway'));
  assert.deepEqual([row.val, u.s.actions.specificRulePatternDraft(row), u.steps()[0]], ['^a$', null, 0]);
  assert.equal(await u.s.actions.setSpecificRuleField(2, 'val', '.'), true);
  assert.deepEqual([u.asked.length, u.table().at(-1), u.steps()], [1, 'gene .', [1, 'Edit specific color rule']]);
}));
test('a Move of a rule that colors nothing asks; a Move of a rule that colors a feature does not (OV-4245)', () => withDocument(async () => {
  const u = unseenAdd(['cancel', 'anyway'], { rules: [...COVERED_TABLE, { ...COVERED, val: '^b$', cap: 'B' }] });
  await u.ready();
  assert.equal(await u.s.actions.moveSpecificRuleUp(2), false);
  assert.deepEqual(u.question(), editAnswers('Move the rule anyway'));
  assert.deepEqual([u.table(), u.steps()[0]], [[...OWN_ROWS, 'gene ^a$', 'gene ^b$'], 0]);
  assert.equal(await u.s.actions.moveSpecificRuleUp(3), true);
  assert.deepEqual([u.asked.length, u.table(), u.steps()], [1, [...OWN_ROWS, 'gene ^b$', 'gene ^a$'], [1, 'Move specific color rule']]);
  assert.equal(await u.s.actions.moveSpecificRuleUp(3), true);
  assert.deepEqual([u.asked.length, u.table(), u.steps()[0]], [2, [...OWN_ROWS, 'gene ^a$', 'gene ^b$'], 2]);
}));
test('an edit that takes the color off the features a rule colored is visible and asks nothing (OV-4245)', () => withDocument(async () => {
  const u = unseenAdd([], { rules: [{ ...COVERED, val: '^b$', cap: 'B' }] });
  await u.ready();
  assert.equal(await u.s.actions.setSpecificRuleField(0, 'val', '^z$'), true);
  assert.deepEqual([u.asked, u.table(), u.steps()], [[], ['gene ^z$'], [1, 'Edit specific color rule']]);
}));
// Owner D-429 Q1 = C (OV-4245): a rules TSV import or a preset asks nothing; once it is written, one warning notice
// lists each rule it brought that colors no drawn feature, with the reasons the dialog gives (`unseenRule`).
/** @param {Parameters<typeof unseenAdd>[1]} [options] */
const unseenBulk = (options = {}) => {
  /** @type {import('../../gbdraw/web/js/app/app-messages.js').NoticeRequest[]} */
  const notices = [];
  /** @type {string[][]} */
  const sent = [];
  const u = unseenAdd([], { showNotice: (notice) => { notices.push(notice); }, evaluate: async (payload) => {
    if (payload.kind === 'color') sent.push(payload.rules.map((rule) => rule.val));
    return evaluatePythonRules(payload);
  }, ...options });
  const shown = () => notices.map(({ text, items = [], tone }) => [text(), items.map((item) => item()), tone]);
  return { ...u, notices, sent, shown };
};
const BULK_TSV = 'CDS\tgene\t^a$\t#123456\tOwn\nCDS\tgene\t^z$\t#123456\tTypo\nCDS\tgene\t^b$\t#654321\tSeen\n';
test('a rules TSV import shows one notice listing each imported rule that colors no drawn feature, with its reasons (OV-4245)', () => withDocument(async () => {
  const u = unseenBulk();
  await u.ready();
  const before = u.sent.length;
  assert.equal(await u.s.actions.importSpecificRules(BULK_TSV), 3);
  assert.deepEqual(u.shown(), [['2 new color rules color no drawn feature:', [
    'The rule "Own": 1 feature has its own color, which wins over every color rule.',
    'The rule "Typo": No drawn feature matches it.'
  ], 'warning']]);
  assert.deepEqual([u.asked, u.table(), u.steps(), u.sent.length - before],
    [[], [...OWN_ROWS, 'gene ^a$', 'gene ^z$', 'gene ^b$'], [1, 'Import specific color rules'], 1]);
}));
test('a preset shows the notice for its rules that color no drawn feature, and none when every rule colors one (OV-4245)', () => withDocument(async () => {
  const u = unseenBulk();
  await u.ready();
  await withPreset(u.s, 'CDS\tgene\t^z$\t#123456\tTypo\n');
  assert.deepEqual(u.shown(), [['1 new color rule colors no drawn feature:', ['The rule "Typo": No drawn feature matches it.'], 'warning']]);
  assert.deepEqual([u.asked, u.table(), u.steps()], [[], ['gene ^z$'], [1, 'Apply specific color preset']]);
  await withPreset(u.s, 'CDS\tgene\t^b$\t#123456\tSeen\n');
  assert.equal(u.notices.length, 1);
  assert.equal(await u.s.actions.importSpecificRules('CDS\tgene\t.\t#123456\tAll\n'), 1);
  assert.equal(u.notices.length, 1, 'an import whose rules all color a feature shows no notice');
}));
// OV-4421: a preset may write several rows under one Legend name (COG writes a db_xref, a Dbxref and a note row per
// category). Rows whose line would read the same, the same name and the same reasons, are one line with their count,
// as the Legend draws one row per name; the notice still counts every rule. A row of that name with other reasons
// keeps a line of its own, and each line's rules are told from it (OV-4609), so those lines no longer read the same.
test('rows of one name and the same reasons are one notice line with their count unless the other rows of their name tell them apart; other reasons stay apart (OV-4421)', () => withDocument(async () => {
  const u = unseenBulk();
  await u.ready();
  assert.equal(await u.s.actions.importSpecificRules('CDS\tgene\t^z$\t#123456\tTypo\nCDS\tproduct\t^z$\t#123456\tTypo\n'
    + 'CDS\tnote\t^z$\t#123456\tTypo\nCDS\tgene\t^y$\t#123456\tOther\n'), 4);
  assert.deepEqual(u.shown(), [['4 new color rules color no drawn feature:', [
    'Each of the 3 rules "Typo": No drawn feature matches it.',
    'The rule "Other": No drawn feature matches it.'
  ], 'warning']]);
  const v = unseenBulk();
  await v.ready();
  assert.equal(await v.s.actions.importSpecificRules('CDS\tgene\t^z$\t#123456\tTypo\nCDS\tgene\t^a$\t#123456\tTypo\n'
    + 'CDS\tproduct\t^z$\t#123456\tTypo\nCDS\tnote\t^z$\t#123456\tTypo\nCDS\tgene\t^y$\t#123456\tOther\n'), 5);
  assert.deepEqual(v.shown(), [['5 new color rules color no drawn feature:', [
    'The rule "Typo" (gene, ^z$): No drawn feature matches it.',
    'The rule "Typo" (product, ^z$): No drawn feature matches it.',
    'The rule "Typo" (note, ^z$): No drawn feature matches it.',
    'The rule "Typo" (gene, ^a$): 1 feature has its own color, which wins over every color rule.',
    'The rule "Other": No drawn feature matches it.'
  ], 'warning']]);
}));
// OV-4609: a notice line's rule is told from every row of its name that is not on its line, by the values in which
// they differ; a rule that matches nothing as much as one another rule colors first (the plastid preset's /gene rows
// for "ORFs" and "ribosomal RNAs", whose features its /product rows of those names color).
// The CDS color of the palette the rules table's swatches show (the drawing's colors), in which a rule of the Palette
// color reads; the applied palette, which the shown Result is drawn in, differs from it until the next Generate when
// a palette is chosen with its instant preview off.
const CDS_TYPE_COLOR = '#5b8fd1';
/**
 * @param {string} tsv @param {number} count The rows the import writes.
 * @param {{ swatches?: Record<string, string>, applied?: Record<string, string> }} [palettes]
 */
const noticeOf = async (tsv, count, { swatches = { CDS: CDS_TYPE_COLOR }, applied = { CDS: '#ff0000' } } = {}) => {
  const u = unseenBulk();
  u.s.state.currentColors = { value: swatches };
  u.s.state.appliedPaletteColors = { value: applied };
  await u.ready();
  assert.equal(await u.s.actions.importSpecificRules(tsv), count);
  return u.shown();
};
/** @param {string[]} lines */
const unseenNotice = (lines) => [[lines.length === 1 ? '1 new color rule colors no drawn feature:'
  : `${lines.length} new color rules color no drawn feature:`, lines, 'warning']];
test('the notice tells the rule of a line from every row of its name not on its line, by what differs (OV-4609)', () => withDocument(async () => {
  assert.deepEqual(await noticeOf('CDS\tgene\t^z$\t#123456\tSame\nCDS\tgene\t^b$\t#123456\tSame\n', 2),
    unseenNotice(['The rule "Same" (^z$): No drawn feature matches it.']));
  assert.deepEqual(await noticeOf('CDS\tgene\t^b$\t#123456\tSame\nCDS\tgene\tb$\t#654321\tSame\n', 2),
    unseenNotice(['The rule "Same" (b$, #654321): 1 feature is colored first by the rule "Same" (^b$, #123456).']));
  // Three rows of one name: each detail tells its row from every other row of the name, listed or not.
  assert.deepEqual(await noticeOf('CDS\tgene\t^b$\t#111111\tT\nCDS\tgene\tb\t#222222\tT\nrRNA\tgene\t^b$\t#111111\tT\n', 3),
    unseenNotice(['The rule "T" (CDS, b, #222222): 1 feature is colored first by the rule "T" (CDS, ^b$, #111111).',
      'The rule "T" (rRNA, ^b$, #111111): No drawn feature matches it.']));
  // A line's detail fits no listed row of another line: "(b, #111111)" alone would fit the /product row too. (The
  // first row's color differs, so the /gene b row it colors first does not draw alike and is listed.)
  assert.deepEqual(await noticeOf('CDS\tgene\t^b$\t#222222\tX\nCDS\tgene\tb\t#111111\tX\nCDS\tproduct\tb\t#111111\tX\n', 3),
    unseenNotice(['The rule "X" (gene, b, #111111): 1 feature is colored first by the rule "X" (gene, ^b$, #222222).',
      'The rule "X" (product, b, #111111): No drawn feature matches it.']));
  // Two listed rows of one name, whose only other row is not of the name: each line still names its row.
  assert.deepEqual(await noticeOf('CDS\tgene\t^b$\t#333333\tY\nCDS\tgene\t^z$\t#111111\tX\nCDS\tgene\tb\t#222222\tX\n', 3),
    unseenNotice(['The rule "X" (^z$, #111111): No drawn feature matches it.',
      'The rule "X" (b, #222222): 1 feature is colored first by the rule "Y".']));
  // Rows of one name and reasons that the rows not on their line tell apart differently are told from each other
  // too, each on a line of its own.
  assert.deepEqual(await noticeOf('CDS\tgene\t^x$\t#123456\tA\nrRNA\tgene\t^x$\t#123456\tA\nCDS\tgene\t^b$\t#123456\tA\n', 3),
    unseenNotice(['The rule "A" (CDS, ^x$): No drawn feature matches it.', 'The rule "A" (rRNA, ^x$): No drawn feature matches it.']));
  // Names are read as the Result writes them: a character XML forbids is drawn as a space, so names that differ only
  // by one are one name, and the notice shows them as drawn.
  assert.deepEqual(await noticeOf('CDS\tgene\t^b$\t#123456\tSame\u0001name\nCDS\tgene\tb$\t#654321\tSame\u0002name\n', 2),
    unseenNotice(['The rule "Same name" (b$, #654321): 1 feature is colored first by the rule "Same name" (^b$, #123456).']));
}));
// OV-4609: a color reads as the row's swatch fills: a rule of the Palette color in its type's color in the palette the
// rules table shows, which equals the type's hex as the Legend compares swatches.
test('the notice shows a Palette color rule in its type color and compares it as a swatch (OV-4609)', () => withDocument(async () => {
  assert.deepEqual(await noticeOf('CDS\tgene\t^b$\tpalette\tX\nCDS\tgene\tb\t#0a0b0c\tX\n', 2),
    unseenNotice([`The rule "X" (b, #0a0b0c): 1 feature is colored first by the rule "X" (^b$, ${CDS_TYPE_COLOR}).`]));
  // The swatches are alike, but the figure draws the Palette color rule in the applied palette's red: the rows do not
  // draw alike, so the line stays.
  assert.deepEqual(await noticeOf(`CDS\tgene\t^b$\tpalette\tX\nCDS\tgene\tb\t${CDS_TYPE_COLOR.toUpperCase()}\tX\n`, 2),
    unseenNotice(['The rule "X" (b): 1 feature is colored first by the rule "X" (^b$).']));
  // A palette chosen without its instant preview: the swatches show it, the Result keeps the applied one. Both rows'
  // swatches are red, so the rows are told apart by their row numbers.
  assert.deepEqual(await noticeOf('CDS\tgene\t^b$\tpalette\tX\nCDS\tgene\t^b$\t#ff0000\tX\n', 2,
    { swatches: { CDS: '#ff0000' }, applied: { CDS: CDS_TYPE_COLOR } }), unseenNotice([
    `The rule "X" (row ${OWN_ROWS.length + 2}): 1 feature is colored first by the rule "X" (row ${OWN_ROWS.length + 1}).`
  ]));
}));
// OV-4609: the plastid preset writes a gene row and a product row of one name and color ("transfer RNAs"); the
// product row's features, which the gene row colors first, are drawn as the product row would draw them (the same
// fill, as the Legend compares swatches, and the same Legend name as the Result writes it), so the notice leaves the
// product row out. A rule of the Palette color draws a feature in its type's color in the applied palette, which the
// figure is drawn in, whatever the swatches show.
test('the notice leaves out a rule another rule colors first and draws alike (OV-4609)', () => withDocument(async () => {
  assert.deepEqual(await noticeOf('CDS\tgene\t^b$\t#123456\tSame\nCDS\tgene\tb\t#123456\tSame\n', 2), []);
  assert.deepEqual(await noticeOf('CDS\tgene\t^b$\tred\tSame\u0001name\nCDS\tgene\tb\t#FF0000\tSame\u0002name\n', 2), []);
  assert.deepEqual(await noticeOf(`CDS\tgene\t^b$\tpalette\tX\nCDS\tgene\tb\t${CDS_TYPE_COLOR.toUpperCase()}\tX\n`, 2,
    { swatches: { CDS: '#ff0000' }, applied: { CDS: CDS_TYPE_COLOR } }), []);
  // A row left out as drawn alike is still a row of its name: a listed row of that name is told from it too. The
  // third row differs from the first only in color, from the left-out second in pattern and color.
  assert.deepEqual(await noticeOf('CDS\tgene\t^b$\t#123456\tSame\nCDS\tgene\tb\t#123456\tSame\nCDS\tgene\t^b$\t#654321\tSame\n', 3),
    unseenNotice(['The rule "Same" (^b$, #654321): 1 feature is colored first by the rule "Same" (^b$, #123456).']));
  // The plastid preset over a record whose one tRNA has its own color (D-491): the rule is left out only when every
  // feature it matches is drawn alike; a is not (its own color wins over the rule drawn alike behind it), so the rule
  // is listed for a alone, with its own color as the reason.
  assert.deepEqual(await noticeOf('CDS\tgene\t^[ab]$\t#123456\tSame\nCDS\tgene\t.\t#123456\tSame\n', 2),
    unseenNotice(['The rule "Same" (.): 1 feature has its own color, which wins over every color rule.']));
}));
// OV-4609: two rows alike in feature type, qualifier, pattern and color, one named by its pattern and one by a Legend
// name equal to it, differ in no field the rules table shows: each is told from the other by its row number in the
// rules table (the rows are found by identity; the number is only shown).
test('the notice tells a rule from a shadowing rule alike in every shown field by their row numbers (OV-4609)', () => withDocument(async () => {
  assert.deepEqual(await noticeOf('CDS\tgene\t^b$\t#123456\t\nCDS\tgene\t^b$\t#123456\t^b$\n', 2), unseenNotice([
    `The rule "^b$" (row ${OWN_ROWS.length + 2}): 1 feature is colored first by the rule "^b$" (row ${OWN_ROWS.length + 1}).`
  ]));
}));
test('no notice after an import while no Result is shown, for a batch, or while the shown table is not prepared (OV-4245)', () => withDocument(async () => {
  for (const results of [[], [{ name: 'one', content: 'a' }, { name: 'two', content: 'b' }]]) {
    const u = unseenBulk();
    await u.ready();
    u.s.state.results.value = results;
    assert.equal(await u.s.actions.importSpecificRules(BULK_TSV), 3);
    assert.deepEqual(u.notices, []);
  }
  // A preset replaces a table whose matches are not prepared (a Session just loaded): the drawn features stay unknown,
  // so it shows nothing, and only the commit's request is sent.
  const loaded = unseenBulk();
  await loaded.s.history.initializeIntentBaseline();
  await withPreset(loaded.s, 'CDS\tgene\t^z$\t#123456\tTypo\n');
  assert.deepEqual([loaded.notices, loaded.sent.length, loaded.table()], [[], 1, ['gene ^z$']]);
}));
// An import keeps the rows of a table whose matches are not prepared, so its own request prepares them (OV-4248).
test('an import into a table whose matches are not prepared shows the notice from its own request (OV-4245, OV-4248)', () => withDocument(async () => {
  const u = unseenBulk();
  await u.s.history.initializeIntentBaseline();
  assert.equal(await u.s.actions.importSpecificRules(BULK_TSV), 3);
  assert.deepEqual([u.shown().map(([text]) => text), u.sent.length], [['2 new color rules color no drawn feature:'], 1]);
}));
// The rerender after a write replaces the feature objects, but the shown rows' matches belong to the request they are
// rows of, so they stay known: a preset shows its notice with no request of its own. (Where the shown rows are unknown
// on the committed request, the preset's own request matches them too: the next test.) A shown row Python never
// accepted (a Session-loaded pattern) is not sent: the preset that replaces it is written, and with the drawn features
// unknown it shows nothing (OV-4249).
test('a preset after the rerender of an import shows its notice with no request of its own; a row never accepted is not sent (OV-4245, OV-4249)', () => withDocument(async () => {
  const PRESET = 'CDS\tgene\t^z$\t#123456\tTypo\n';
  const rerendered = async () => {
    const u = unseenBulk();
    await u.ready();
    assert.equal(await u.s.actions.importSpecificRules(BULK_TSV), 3);
    u.s.state.extractedFeatures.value = u.s.state.extractedFeatures.value.map((feature) => ({ ...feature }));
    return u;
  };
  const u = await rerendered();
  const before = u.sent.length;
  await withPreset(u.s, PRESET);
  assert.deepEqual([u.shown().at(-1), u.table(), u.sent.length - before],
    [['1 new color rule colors no drawn feature:', ['The rule "Typo": No drawn feature matches it.'], 'warning'], ['gene ^z$'], 0]);
  const loaded = await rerendered();
  loaded.s.state.manualSpecificRules.push({ feat: 'CDS', qual: 'gene', val: '(', color: '#123456', cap: 'Broken' });
  const notices = loaded.notices.length;
  const sentBefore = loaded.sent.length;
  await withPreset(loaded.s, PRESET);
  assert.deepEqual([loaded.notices.length - notices, loaded.table(), loaded.sent.slice(sentBefore).flat().includes('(')],
    [0, ['gene ^z$'], false]);
}));
// A Load after an import commits a new request, on which the imported rows are unknown, while Python has accepted them
// in this page. The preset that replaces them sends them along with its own rows (`alsoMatch`), so its one request
// also prepares the drawn features the shown rows decide, and its notice shows (OV-4249).
test('a preset after a Load of an imported table matches the shown rows in its own request and shows its notice (OV-4245, OV-4249)', () => withDocument(async () => {
  let request = { renderRequest: {}, resources: {} };
  const u = unseenBulk({ committedRequest: () => request });
  await u.ready();
  assert.equal(await u.s.actions.importSpecificRules(BULK_TSV), 3);
  // The Load: a new committed request and new feature objects.
  request = { renderRequest: {}, resources: {} };
  u.s.state.extractedFeatures.value = u.s.state.extractedFeatures.value.map((feature) => ({ ...feature }));
  const before = u.sent.length;
  await withPreset(u.s, 'CDS\tgene\t^z$\t#123456\tTypo\n');
  const sent = u.sent.slice(before);
  assert.deepEqual([u.shown().at(-1), u.table(), sent.length],
    [['1 new color rule colors no drawn feature:', ['The rule "Typo": No drawn feature matches it.'], 'warning'], ['gene ^z$'], 1]);
  assert.deepEqual(['^a$', '^z$', '^b$'].filter((val) => !sent[0].includes(val)), [], 'the one request matches the shown rows');
}));
