import assert from 'node:assert/strict';
import { test } from 'node:test';
import { createFeatureRuleActions } from '../../gbdraw/web/js/app/feature-editor/rule-actions.js';
import { DiagramGenerationCanceledError } from '../../gbdraw/web/js/services/diagram-generation.js';
import { createRulePreparation } from '../../gbdraw/web/js/app/rule-matching.js';
import { ruleMatchesFeature } from '../../gbdraw/web/js/services/rule-matchers.js';
import { withDrawings } from './helpers/drawing-state.mjs';
import { evaluatePython } from './helpers/python-evaluator.mjs';
import { ruleOwnerPorts } from './helpers/rule-preparation-ports.mjs';

const nativeEvaluate = async payload => {
  const response = await evaluatePython(`
import json
from gbdraw.web_support.rule_matching import evaluate_rules_json
from gbdraw.web_support.error_adapter import serialize_web_error,private_web_execution
p=payload
try:
    with private_web_execution():
        result={'result':json.loads(evaluate_rules_json(json.dumps(p['features']),json.dumps(p['rules']),p['kind']))}
except Exception as e:
    result={'error':serialize_web_error(e,operation='evaluateRules',stage='rule-validation')}
`, payload);
  if (response.error) throw response.error;
  return response.result;
};
const rule = (val = 'NADH') => ({ feat: 'CDS', qual: 'product', val, color: '#f01234', cap: '' });
const setup = ({ features = [{ type: 'CDS', svg_id: 'one', qualifiers: { product: ['NADH'] } }], evaluate = nativeEvaluate, val = 'NADH' } = {}) => {
  const state = {
    manualSpecificRules: [rule(val)], extractedFeatures: { value: features },
    featureColorOverrides: {}, errorLog: { value: null },
    results: { value: [{ name: 'figure', content: '<svg>accepted</svg>' }] },
    svgResultIdentity: { value: 'accepted' }, mode: { value: 'circular' },
    addedLegendCaptions: { value: new Set() },
    legendEntries: { value: [] }, files: { t_color: null }, legendColorOverrides: {},
    svgContainer: { value: null }, originalLegendOrder: { value: [] }, originalLegendColors: { value: {} }, displayedResultMetadata: () => null,
    selectedResultIndex: { value: 0 }, labelReflowProcessing: { value: false },
    biologicalFeatures: { value: [] }, svgContent: { value: null }
  };
  const calls = [], sent = [], history = [];
  let available = true;
  let finalize = async () => {};
  const preparation = createRulePreparation({ state: withDrawings(state), evaluate: payload => { calls.push(payload.kind); sent.push(payload.rules.map((r) => r.val)); return evaluate(payload); } });
  const transact = async (label, commit) => {
    const before = JSON.stringify(state.manualSpecificRules);
    await commit();
    if (before !== JSON.stringify(state.manualSpecificRules)) history.push(label);
    await finalize();
  };
  const view = withDrawings(state);
  const actions = createFeatureRuleActions({ state: view, ref: value => ({ value }), computed: get => ({ get value() { return get(); } }),
    ...ruleOwnerPorts(preparation), isPatternEditAvailable: () => available, nextTick: async () => {},
    ports: { requestAutomaticRerender: () => true },
    runUndoableCheckpoint: transact, runUndoable: transact,
    prepareFileLegendEntries: async (_, { isCurrent }) => isCurrent() && {
      diff: { add: [], remove: [] },
      isCurrent: () => true,
      apply: () => { state.results.value = [{ name: 'figure', content: JSON.stringify(state.manualSpecificRules) }]; }
    }, projectPaletteAndRules: () => true
  });
  const row = state.manualSpecificRules[0];
  const stable = () => ({ canonical: JSON.stringify(state.manualSpecificRules), result: state.results.value, history: history.length });
  return { state, row, actions, preparation, calls, sent, history, stable, setAvailable: value => { available = value; }, setFinalize: fn => { finalize = fn; } };
};

for (const features of [[], [{ type: 'tRNA', svg_id: 'other', qualifiers: { product: ['unrelated'] } }]]) {
  test('native invalid syntax retains display text and classified field cause even without matching features', async () => {
    const s = setup({ features }); const before = s.stable();
    assert.equal(await s.actions.setSpecificRuleField(0, 'val', '😀PRIVATE_PATTERN_SENTINEL['), false);
    assert.equal(s.actions.specificRulePattern(s.row), '😀PRIVATE_PATTERN_SENTINEL[');
    const draft = s.actions.specificRulePatternDraft(s.row);
    assert.equal(draft.pending, false);
    assert.equal(draft.error.code, 'REGEX_SYNTAX');
    assert.equal(draft.error.context.positionUnit, 'python-character');
    assert.equal(draft.error.context.position, [...'😀PRIVATE_PATTERN_SENTINEL'].length);
    assert(!JSON.stringify(draft.error).includes('PRIVATE_PATTERN_SENTINEL'));
    assert.deepEqual(s.stable(), before);
    assert.equal(await s.actions.retrySpecificRulePattern(s.row), false);
    assert.deepEqual(s.stable(), before);
    s.actions.revertSpecificRulePattern(s.row);
    assert.equal(s.actions.specificRulePattern(s.row), 'NADH');
    assert.equal(s.actions.specificRulePatternDraft(s.row), null);
    assert.deepEqual(s.stable(), before);
    assert.deepEqual(s.calls, ['color', 'color'], 'uncaptioned rules send no caption request (OV-238)');
    assert.deepEqual(s.sent, [['😀PRIVATE_PATTERN_SENTINEL['], ['😀PRIVATE_PATTERN_SENTINEL[']]);
  });
}

for (const failure of [
  { code: 'WORKER_INIT', stage: 'initialization' },
  { code: 'RESOURCE_INVALID', stage: 'resource-staging', context: { reason: 'WORKSPACE' } }
]) {
  test(`${failure.stage} failure remains a correctable draft and Retry commits exactly once`, async () => {
    let fail = true;
    const s = setup({ evaluate: payload => fail ? Promise.reject({ ...failure, message: 'PRIVATE_EXCEPTION_SENTINEL', pattern: 'PRIVATE_PATTERN_SENTINEL' }) : nativeEvaluate(payload) });
    const before = s.stable();
    assert.equal(await s.actions.setSpecificRuleField(0, 'val', '(?P<enzyme>NADH)'), false);
    assert.deepEqual(s.stable(), before);
    const error = s.actions.specificRulePatternDraft(s.row).error;
    assert.equal(error.code, failure.code);
    assert.equal(error.stage, failure.stage);
    assert(!JSON.stringify(error).includes('PRIVATE_'));
    assert.equal(await s.actions.retrySpecificRulePattern(s.row), false);
    assert.deepEqual(s.stable(), before);
    fail = false;
    assert.equal(await s.actions.retrySpecificRulePattern(s.row), true);
    assert.equal(s.state.manualSpecificRules[0].val, '(?P<enzyme>NADH)');
    assert.equal(s.actions.specificRulePatternDraft(s.state.manualSpecificRules[0]), null);
    assert.notEqual(s.stable().result, before.result);
    assert.equal(s.history.length, 1);
    assert.deepEqual(s.calls, ['color', 'color', 'color']);
    assert.deepEqual(s.sent, [['(?P<enzyme>NADH)'], ['(?P<enzyme>NADH)'], ['(?P<enzyme>NADH)']]);
  });
}

test('keystrokes never evaluate; failed correction preserves all accepted owners and valid Python correction commits once', async () => {
  const s = setup(); const before = s.stable();
  s.actions.editSpecificRulePattern(s.row, '[');
  assert.equal(s.calls.length, 0);
  assert.equal(s.actions.specificRulePatternDraft(s.row).pending, false);
  await s.actions.setSpecificRuleField(0, 'val', '[');
  await s.actions.setSpecificRuleField(0, 'val', '(?<js>NADH)');
  assert.equal(s.actions.specificRulePattern(s.row), '(?<js>NADH)');
  assert.deepEqual(s.stable(), before);
  assert.equal(await s.actions.setSpecificRuleField(0, 'val', '(?i)NADH'), true);
  assert.equal(s.state.manualSpecificRules[0].val, '(?i)NADH');
  assert.equal(s.history.length, 1);
});

const hold = () => {
  let release, entered;
  const ready = new Promise(resolve => { entered = resolve; });
  let held = true;
  const evaluate = async payload => {
    if (held) {
      held = false;
      await new Promise(resolve => { release = resolve; entered(); });
    }
    return nativeEvaluate(payload);
  };
  return { evaluate, ready, release: () => release() };
};
for (const change of ['new edit', 'new keystroke', 'remove', 'reorder', 'drawer', 'mode cycle', 'document', 'Session pending']) {
  test(`held old edit cannot commit after ${change}`, async () => {
    const gate = hold(); const s = setup({ evaluate: gate.evaluate });
    s.state.manualSpecificRules.push(rule('other'));
    const before = s.stable();
    const pending = s.actions.setSpecificRuleField(0, 'val', '(?i)NADH');
    await gate.ready;
    assert.equal(s.actions.specificRulePatternDraft(s.row).pending, true);
    assert.deepEqual(s.stable(), before);
    if (change === 'new edit') await s.actions.setSpecificRuleField(0, 'val', '(?P<enzyme>NADH)');
    if (change === 'new keystroke') s.actions.editSpecificRulePattern(s.row, '[new');
    if (change === 'remove') await s.actions.removeSpecificRule(0);
    if (change === 'reorder') await s.actions.moveSpecificRuleDown(0);
    if (change === 'drawer') s.actions.suspendSpecificRulePatternDrafts();
    if (change === 'mode cycle') { s.actions.suspendSpecificRulePatternDrafts(); s.state.mode.value = 'linear'; s.state.mode.value = 'circular'; }
    if (change === 'document') s.actions.clearSpecificRulePatternDrafts();
    if (change === 'Session pending') { s.actions.suspendSpecificRulePatternDrafts(); s.setAvailable(false); }
    const current = s.stable();
    gate.release();
    assert.equal(await pending, false);
    assert.deepEqual(s.stable(), current);
    if (['remove', 'document'].includes(change)) assert.equal(s.actions.specificRulePatternDraft(s.row), null);
    if (change === 'reorder') {
      assert.equal(s.state.manualSpecificRules[1], s.row);
      assert.equal(s.actions.specificRulePattern(s.row), '(?i)NADH');
    }
    if (change === 'new edit') assert.equal(s.state.manualSpecificRules[0].val, '(?P<enzyme>NADH)');
    if (change === 'new keystroke') assert.equal(s.actions.specificRulePattern(s.row), '[new');
    if (change === 'drawer') assert.equal(s.actions.specificRulePatternDraft(s.row).pending, false);
  });
}

// OV-1133 (S4-Q5): a catalog or Result that the automatic rerender replaces
// while the edit prepares makes that preparation stale, not the edit: the
// edit prepares again against the new inputs and commits once.
for (const change of ['catalog', 'Result']) {
  test(`held edit prepares again after a ${change} replacement and commits once`, async () => {
    const gate = hold(); const s = setup({ evaluate: gate.evaluate });
    const pending = s.actions.setSpecificRuleField(0, 'val', '(?i)NADH');
    await gate.ready;
    if (change === 'catalog') s.state.extractedFeatures.value = [{ type: 'CDS', svg_id: 'two', qualifiers: { product: ['nadh'] } }];
    if (change === 'Result') s.state.svgResultIdentity.value = 'replaced';
    gate.release();
    assert.equal(await pending, true);
    assert.equal(s.state.manualSpecificRules[0].val, '(?i)NADH');
    assert.equal(s.actions.specificRulePatternDraft(s.row), null);
    assert.equal(s.history.length, 1);
  });
}

test('invisible mode cannot apply; unchanged bulk History and failed Session restore keep draft; target replacement and reset release it', async () => {
  const s = setup(); await s.actions.setSpecificRuleField(0, 'val', '[');
  const before = s.stable();
  s.actions.suspendSpecificRulePatternDrafts(); s.state.mode.value = 'linear';
  assert.equal(await s.actions.retrySpecificRulePattern(s.row), false);
  assert.deepEqual(s.stable(), before);
  s.state.mode.value = 'circular';
  for (const operation of ['unrelated Undo', 'unrelated Redo', 'failed Session rollback']) {
    const saved = s.actions.captureSpecificRulePatternDrafts();
    const id = s.actions.specificRulePatternFieldId(s.state.manualSpecificRules[0]);
    s.state.manualSpecificRules.splice(0, 1, { ...s.state.manualSpecificRules[0] });
    s.actions.restoreSpecificRulePatternDrafts(saved);
    const row = s.state.manualSpecificRules[0];
    assert.equal(s.actions.specificRulePattern(row), '[', operation);
    assert.equal(s.actions.specificRulePatternDraft(row).error.code, 'REGEX_SYNTAX');
    assert.equal(s.actions.specificRulePatternFieldId(row), id);
  }
  const saved = s.actions.captureSpecificRulePatternDrafts();
  s.state.manualSpecificRules[0] = rule('other');
  s.actions.restoreSpecificRulePatternDrafts(saved);
  assert.equal(s.actions.specificRulePatternDraft(s.state.manualSpecificRules[0]), null);
  s.actions.restoreSpecificRulePatternDrafts(saved); // Redo never revives a discarded draft.
  assert.equal(s.actions.specificRulePatternDraft(s.state.manualSpecificRules[0]), null);
  s.actions.editSpecificRulePattern(s.state.manualSpecificRules[0], '[');
  const oldDocument = s.actions.captureSpecificRulePatternDrafts();
  s.actions.clearSpecificRulePatternDrafts();
  s.actions.restoreSpecificRulePatternDrafts(oldDocument);
  assert.equal(s.actions.specificRulePatternDraft(s.state.manualSpecificRules[0]), null);
});

test('duplicate accepted patterns remain bound to the actual row through reorder and removal', async () => {
  const s = setup(); s.state.manualSpecificRules.push(rule());
  const second = s.state.manualSpecificRules[1];
  s.actions.editSpecificRulePattern(s.row, '[first');
  s.actions.editSpecificRulePattern(second, '[second');
  await s.actions.moveSpecificRuleDown(0);
  assert.equal(s.actions.specificRulePattern(s.state.manualSpecificRules[0]), '[second');
  assert.equal(s.actions.specificRulePattern(s.state.manualSpecificRules[1]), '[first');
  await s.actions.removeSpecificRule(0);
  assert.equal(s.actions.specificRulePatternDraft(second), null);
  assert.equal(s.actions.specificRulePattern(s.state.manualSpecificRules[0]), '[first');
});

test('25,000 features use the existing single matching evaluation, cached retry preparation and no keystroke helper', async () => {
  const features = Array.from({ length: 25000 }, (_, i) => ({ type: 'CDS', svg_id: `f${i}`, qualifiers: { product: [i % 2 ? 'other' : 'NADH'] } }));
  const s = setup({ features });
  const start = performance.now();
  await s.actions.setSpecificRuleField(0, 'val', '(?P<enzyme>NADH)');
  assert.equal(s.history.length, 1);
  // The table starts unprepared (the state after a Session Load). A pattern edit reads no rule match before it builds, so the
  // write evaluates only the new pattern, once over the 25,000 features.
  assert.deepEqual(s.sent, [['(?P<enzyme>NADH)']]);
  assert.equal(features.filter(f => ruleMatchesFeature(f, s.state.manualSpecificRules[0])).length, 12500);
  assert.equal(s.preparation.prepare(), true);
  const row = s.state.manualSpecificRules[0];
  s.actions.editSpecificRulePattern(row, '[never evaluated');
  s.actions.revertSpecificRulePattern(row);
  assert.deepEqual(s.calls, ['color']);
  console.log(JSON.stringify({ featureCount: features.length, preparationMs: performance.now() - start, matchingCalls: 1, captionCalls: 0, history: s.history.length }));
});


// A Session Load installs its rule table unchecked, so it can hold a pattern Python rejects (written by hand, or by a Python
// that accepted it). Writes whose build reads no rule match prepare nothing of the old table: the fix, Remove and Clear each
// commit, so the table can be repaired.
for (const [name, write, after] of [
  ['the pattern fix', (s) => s.actions.setSpecificRuleField(0, 'val', 'NADH'), [['NADH']]],
  ['Remove row', (s) => s.actions.removeSpecificRule(0), []],
  ['Clear all', (s) => s.actions.clearAllSpecificRules(), []]
]) {
  test(`${name} commits once on a loaded table whose pattern Python rejects`, async () => {
    const s = setup({ val: 'NADH[' });
    await write(s);
    assert.deepEqual(s.state.manualSpecificRules.map((row) => [row.val]), after);
    assert.equal(s.history.length, 1);
    assert.equal(s.state.errorLog.value, null);
    assert.deepEqual(s.sent, after.length ? [['NADH']] : [], 'the rejected pattern is never sent');
    if (after.length) assert.equal(s.actions.specificRulePatternDraft(s.state.manualSpecificRules[0]), null, 'no error of the old pattern');
  });
}

test('a build that reads the Legend rows of a loaded table whose pattern Python rejects writes nothing', async () => {
  const s = setup({ val: 'NADH[' });
  let builds = 0, afterRead = 0;
  const write = s.actions.commitSpecificRules((current, _revise, _drawn, legendRows) => {
    builds += 1;
    legendRows();
    afterRead += 1;
    return [...current, rule('other')];
  });
  await assert.rejects(write, (error) => error.code === 'REGEX_SYNTAX');
  assert.equal(builds, 1, 'the refused preparation leaves no second build');
  assert.equal(afterRead, 0, 'the build stops at its read of unknown matches');
  assert.deepEqual(s.state.manualSpecificRules.map((row) => row.val), ['NADH[']);
  assert.equal(s.history.length, 0);
  assert.deepEqual(s.sent, [['NADH[']]);
});

test('the first build that reads the Legend rows right after a Load stops at its read, and one preparation evaluates the table once', async () => {
  const s = setup();
  let builds = 0, afterRead = 0;
  await s.actions.commitSpecificRules((current, _revise, _drawn, legendRows) => {
    builds += 1;
    legendRows();
    afterRead += 1;
    return [...current, rule('other')];
  });
  assert.equal(builds, 2, 'one build stopped at its read, one rebuilt on the prepared matches');
  assert.equal(afterRead, 1, 'only the rebuild runs past the read');
  assert.deepEqual(s.state.manualSpecificRules.map((row) => row.val), ['NADH', 'other']);
  assert.equal(s.history.length, 1);
  assert.deepEqual(s.sent, [['NADH'], ['other']], 'the loaded table once, then only the new rule');
});

test('Clear all right after a Load sends no evaluation', async () => {
  const s = setup();
  await s.actions.clearAllSpecificRules();
  assert.deepEqual(s.state.manualSpecificRules, []);
  assert.equal(s.history.length, 1);
  assert.deepEqual(s.sent, []);
});

test('a committed edit finishing History cannot erase a later field draft', async () => {
  const s = setup();
  let release, started;
  const ready = new Promise(resolve => { started = resolve; });
  s.setFinalize(() => new Promise(resolve => { release = resolve; started(); }));
  const applied = s.actions.setSpecificRuleField(0, 'val', '(?P<enzyme>NADH)');
  await ready;
  assert.equal(s.state.manualSpecificRules[0], s.row);
  assert.equal(s.row.val, '(?P<enzyme>NADH)');
  s.actions.editSpecificRulePattern(s.row, '[new correction');
  release();
  assert.equal(await applied, true);
  assert.equal(s.actions.specificRulePattern(s.row), '[new correction');
  assert.equal(s.actions.specificRulePatternDraft(s.row).pending, false);
  assert.equal(s.history.length, 1);
});


test('transport cancellation keeps the field draft without publishing a failure or changing accepted owners', async () => {
  const s = setup({ evaluate: () => Promise.reject(new DiagramGenerationCanceledError()) });
  const before = s.stable();
  assert.equal(await s.actions.setSpecificRuleField(0, 'val', '(?P<enzyme>NADH)'), false);
  assert.equal(s.actions.specificRulePattern(s.row), '(?P<enzyme>NADH)');
  assert.equal(s.actions.specificRulePatternDraft(s.row).pending, false);
  assert.equal(s.actions.specificRulePatternDraft(s.row).error, null);
  assert.equal(s.state.errorLog.value, null);
  assert.deepEqual(s.stable(), before);
});

for (const operation of ['save', 'load']) {
  test(`Session ${operation} leaves corrective pattern drafts and accepted owners unchanged`, async () => {
    const s = setup();
    s.actions.editSpecificRulePattern(s.row, '[');
    const draft = s.actions.specificRulePatternDraft(s.row);
    const before = s.stable();
    const busy = { status: 'busy', operation };
    s.state.sessionOperationAvailability = () => busy;
    assert.deepEqual(s.actions.editSpecificRulePattern(s.row, 'changed'), busy);
    assert.deepEqual(s.actions.revertSpecificRulePattern(s.row), busy);
    assert.deepEqual(await s.actions.retrySpecificRulePattern(s.row), busy);
    assert.deepEqual(await s.actions.setSpecificRuleField(0, 'val', 'changed'), busy);
    assert.deepEqual(s.actions.retrySpecificRuleFailure(), busy);
    assert.equal(s.actions.specificRulePatternDraft(s.row), draft);
    assert.equal(draft.text, '[');
    assert.equal(draft.pending, false);
    assert.equal(s.calls.length, 0);
    assert.deepEqual(s.stable(), before);
    s.state.sessionOperationAvailability = () => null;
    s.actions.revertSpecificRulePattern(s.row);
    assert.equal(s.actions.specificRulePatternDraft(s.row), null);
  });
}

// GX-10: the rule editor's name for an unnamed feature writes its 1-based
// range, as its popup caption does (`formatFeatureRange`).
test('an unnamed feature is named by its 1-based range in the rule editor', () => {
  const { actions } = setup();
  assert.equal(actions.getIndividualFeatureLabel({ type: 'tRNA', start: 576, end: 647 }), 'tRNA at 577..647');
  assert.equal(actions.getIndividualFeatureLabel({
    type: 'CDS', start: 90, end: 400,
    location_parts: [{ start: 90, end: 120 }, { start: 300, end: 400, display: '301..400' }]
  }), 'CDS at 91..120, 301..400');
  assert.equal(actions.getIndividualFeatureLabel({ type: 'CDS', product: 'named', start: 0, end: 9 }), 'named');
});
