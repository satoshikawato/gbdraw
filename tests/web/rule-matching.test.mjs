import assert from 'node:assert/strict';
import { test } from 'node:test';
import { createRulePreparation, runWhenPrepared } from '../../gbdraw/web/js/app/rule-matching.js';
import { ruleMatcher, ruleMatchesFeature } from '../../gbdraw/web/js/services/rule-matchers.js';

const firstMatchingRule = (feature, rules) => ruleMatcher(rules).first(feature);
import { catalogRulesOver, ownCommittedRequest, storedRowRulesOver } from './helpers/python-evaluator.mjs';

// The rows the preparation matches are those of the state `setup` built (identities: record `r`, feature `b<i>`).
let rows = () => [];
const evaluatePythonRules = (payload) => catalogRulesOver(rows)(payload);
import { withDrawings } from './helpers/drawing-state.mjs';

const setup = (evaluate = evaluatePythonRules) => {
  const features = ['NADH', 'β-lactamase', 'ı', 'other'].map((product, i) => ({
    type: 'CDS', svg_id: `f${i}`, record_key: 'r', biological_feature_id: `b${i}`, qualifiers: { product: [product] }
  }));
  const state = { extractedFeatures: { value: features }, files: { t_color: null }, circularSources: [], manualSpecificRules: [], svgResultIdentity: { value: 'one' },
    biologicalFeatures: { value: [] }, mode: { value: 'circular' }, results: { value: [] }, selectedResultIndex: { value: 0 },
    legendEntries: { value: [] }, legendColorOverrides: {}, legendStrokeOverrides: {}, featureColorOverrides: {}, featureOverrides: {} };
  rows = () => [...state.extractedFeatures.value, ...state.biologicalFeatures.value];
  const committed = { request: ownCommittedRequest()() };
  return { state, features, committed, preparation: createRulePreparation({ committedRequest: () => committed.request, state: withDrawings(state), evaluate }) };
};
const rule = val => ({ feat: 'CDS', qual: 'product', val });
// One caption in two colors: Python allocates the captions, so the candidate waits for a request.
const TWO_COLORS = [{ ...rule('NADH'), color: '#112233', cap: 'Shared' }, { ...rule('other'), color: '#445566', cap: 'Shared' }];
const run = (state, preparation, rules, commit) => runWhenPrepared(state, () => [preparation.prepare(rules)], commit);

test('one prepared Python result supplies synchronous membership without JS regex translation', async () => {
  const { state, features, preparation } = setup();
  const rules = ['(?i)NADH', '(?P<enzyme>NADH)', 'NADH\\Z', '\\bβ', 'i'].map(rule);
  assert.equal(ruleMatchesFeature(features[0], rules[0]), null);
  assert.equal(await preparation.prepare(rules), true);
  assert.deepEqual(rules.map(r => features.map(f => ruleMatchesFeature(f, r))), [
    [true, false, false, false], [true, false, false, false], [true, false, false, false],
    [false, true, false, false], [false, false, true, false]
  ]);
  let committed = false;
  run(state, preparation, rules, () => { committed = true; });
  assert.equal(committed, true, 'prepared edits commit before returning');
});

test('invalid syntax with an empty or unrelated catalog cannot reach the commit', async () => {
  const { state, preparation } = setup();
  for (const features of [state.extractedFeatures.value, []]) {
    state.extractedFeatures.value = features;
    await assert.rejects(() => run(state, preparation, [rule('(?<enzyme>NADH)')], () => assert.fail('invalid commit')));
  }
});

// A Result without its request (F4, D-99): its catalog rows go to Python as stored, nothing staged, and the rules are
// matched over them; a rule Generate would refuse is refused. With no rows either, Python still reads the rules, over
// none, and the matches of the others stay unknown until the next Generate.
test('without a committed request, the rules go to Python over the stored rows, or none, and invalid syntax cannot reach the commit', async () => {
  const sent = [];
  const { state, features, committed, preparation } = setup((payload) => {
    sent.push(payload);
    return storedRowRulesOver(payload);
  });
  committed.request = null;
  await assert.rejects(() => run(state, preparation, [rule('(?<enzyme>NADH)')], () => assert.fail('invalid commit')));
  assert.deepEqual(sent.map((payload) => [payload.canonicalRequest, 'resources' in payload, payload.storedRows.length]),
    [[null, false, features.length]]);
  const nadh = rule('(?i)nadh');
  assert.equal(await preparation.prepare([nadh]), true);
  assert.deepEqual(features.map((feature) => ruleMatchesFeature(feature, nadh)), [true, false, false, false]);

  state.extractedFeatures.value = [];
  const valid = rule('(?i)nadh without rows');
  assert.equal(await preparation.prepare([valid]), true);
  assert.equal(sent.length, 3);
  assert.equal('storedRows' in sent[2], false, 'no rows: the rules are only checked');
  assert.equal(preparation.prepare([valid]), true, 'a declined rule is settled');
  assert.equal(sent.length, 3);
});

for (const replace of [s => { s.svgResultIdentity.value = 'two'; }, s => { s.manualSpecificRules.push(rule('other')); }, s => { s.extractedFeatures.value = []; }]) {
  test('late evaluation cannot commit to a replaced artifact, rules or catalog', async () => {
    let release;
    const { state, preparation } = setup(payload => new Promise(resolve => { release = () => evaluatePythonRules(payload).then(resolve); }));
    let commits = 0;
    const pending = run(state, preparation, [rule('NADH')], () => { commits++; });
    replace(state);
    await release();
    await pending;
    assert.equal(commits, 0);
  });
}


test('prepared precedence follows Python even when qualifier and wildcard rules interleave', async () => {
  const { features, preparation } = setup();
  const rules = [
    { feat: '*', qual: 'hash', val: 'f0' },
    { feat: 'CDS', qual: 'product', val: 'NADH' },
    { feat: 'CDS', qual: 'hash', val: 'f0' }
  ];
  await preparation.prepare(rules);
  assert.equal(firstMatchingRule(features[0], rules), rules[2]);
  assert.equal(firstMatchingRule(features[0], rules.slice(0, 2)), rules[1]);
});

test('25,000-feature matching is prepared once and reused synchronously', async () => {
  let calls = 0;
  const { state, preparation } = setup(async payload => { calls++; return evaluatePythonRules(payload); });
  state.extractedFeatures.value = Array.from({ length: 25000 }, (_, i) => ({
    type: 'CDS', svg_id: `f${i}`, record_key: 'r', biological_feature_id: `b${i}`, qualifiers: { product: [i % 2 ? 'other' : 'β-lactamase'] }
  }));
  const rules = [rule('\\bβ'), rule('(?i)lactamase')];
  const start = performance.now();
  await preparation.prepare(rules);
  const preparedMs = performance.now() - start;
  const matchStart = performance.now();
  assert.equal(state.extractedFeatures.value.filter(f => ruleMatchesFeature(f, rules[0])).length, 12500);
  assert.equal(preparation.prepare(rules), true);
  assert.equal(calls, 1);
  console.log(JSON.stringify({ featureCount: 25000, preparedMs, synchronousReuseMs: performance.now() - matchStart }));
});

// PD-OI-042 scenario revision 2: gbdraw never rewrites a rule caption. A
// caption written in several colors stays as written (the Legend numbers the
// names it draws), and no request asks Python for other captions.
test('a candidate keeps every caption as written, asks Python only for matches, and retains provenance', async () => {
  const kinds = [];
  const { state, features } = setup();
  const preparation = createRulePreparation({ committedRequest: ownCommittedRequest(),
    state: withDrawings(state), evaluate: (payload) => { kinds.push(payload.kind); return evaluatePythonRules(payload); }
  });
  const source = [
    { ...rule('NADH'), color: '#112233', cap: 'Shared', fromFile: true },
    { ...rule('other'), color: '#445566', cap: 'Shared' },
    { ...rule('absent'), color: '#778899', cap: 'Shared' }
  ];
  await preparation.prepare(source);
  const candidate = await preparation.prepareCandidate(source);
  assert.deepEqual(candidate.rules.map(r => r.cap), ['Shared', 'Shared', 'Shared']);
  assert.equal(candidate.rules[0].fromFile, true);
  assert.equal(firstMatchingRule(features[0], candidate.rules).color, '#112233');
  assert.equal(preparation.prepare(source), true, 'matching remains synchronous');
  const edited = source.map((r, i) => i === 1 ? { ...r, color: '#112233' } : r);
  const next = await preparation.prepareCandidate(edited);
  assert.equal(next.rules[1].cap, 'Shared');
  const repeated = await preparation.prepareCandidate(next.rules);
  assert.deepEqual(repeated.rules, next.rules);
  assert.deepEqual([...new Set(kinds)], ['color'], 'only the matches are asked');
  assert.deepEqual(Object.keys(candidate).sort(), ['rules', 'snapshot'], 'a candidate reports no caption change');
});

for (const replace of [s => { s.files.t_color = {}; }, s => { s.results.value = [{ name: 'replacement', content: '<svg/>' }]; }, s => { s.legendEntries.value = [{caption:'Manual'}]; }, s => { s.linearSeqs.push({gb:{}}); }, s => { s.linearSeqs[0].gff = {}; }, s => { s.inputType.value='gff'; }]) {
  test('a candidate preparation rejects replaced source, Result and legend snapshots', async () => {
    const { state } = setup();
    state.files = { t_color: null };
    state.linearSeqs = [{gb:null,gff:null,fasta:null}];
    state.inputType = {value:'gbk'};
    state.results = { value: [] };
    state.legendEntries = { value: [] };
    let release;
    const preparation = createRulePreparation({ committedRequest: ownCommittedRequest(), state: withDrawings(state), evaluate: payload => new Promise(resolve => { release = () => evaluatePythonRules(payload).then(resolve); }) });
    const pending = preparation.prepareCandidate([{...rule('NADH'), color:'#112233', cap:'Shared'}]);
    replace(state);
    await release();
    assert.equal(await pending, null);
  });
}


test('a canceled preparation admits no rules', async () => {
  const {state}=setup();
  const preparation=createRulePreparation({ committedRequest: ownCommittedRequest(),state: withDrawings(state),evaluate:async()=>{throw new Error('canceled');}});
  await assert.rejects(()=>preparation.prepareCandidate([{...rule('NADH'),color:'#112233',cap:'Shared'}]),/canceled/);
  assert.deepEqual(state.manualSpecificRules,[]);
});


test('Generate preparation forwards its progress observer through the membership evaluation', async () => {
  const observations = [];
  const options = { onProgress: event => observations.push(event) };
  const kinds = [];
  const { preparation } = setup(async (payload, received) => {
    assert.equal(received.onProgress, options.onProgress);
    kinds.push(payload.kind);
    received.onProgress({ stage: 'preparing-runtime', requestId: 17 });
    return evaluatePythonRules(payload);
  });
  const candidate = await preparation.prepareCandidate([
    { ...rule('NADH'), color: '#112233', cap: 'NADH' }, { ...rule('other'), color: '#445566', cap: 'NADH' }
  ], options);
  assert.deepEqual(kinds, ['color']);
  assert.equal(candidate.rules[0].cap, 'NADH');
  assert.equal(observations.length, 1);
});


test('derived comparison cache invalidation keeps prepared colors current while source replacement rejects them', async () => {
  let release;
  const gate = new Promise(resolve => { release = resolve; });
  const { state, preparation } = setup(async payload => {
    await gate;
    return evaluatePythonRules(payload);
  });
  state.files = { linearCanonicalComparisons: [] };
  state.circularSources = [{ uid: 'card-1', gb: {}, gff: null, fasta: null }];
  const pending = preparation.prepareCandidate([{ ...rule('NADH'), color: '#112233', cap: 'NADH' }]);
  state.files.linearCanonicalComparisons = [];
  release();
  const candidate = await pending;
  assert.ok(candidate, 'invalidating request-owned comparison reuse cannot invalidate color rules');
  assert.equal(preparation.isCurrent(candidate.snapshot), true);
  state.circularSources[0].gb = {};
  assert.equal(preparation.isCurrent(candidate.snapshot), false, 'replaced biological sources remain guarded');
});


for (const replace of [
  state => { state.circularSources[0].gb = new File(['changed bases'], 'same.gb', { lastModified: 123 }); },
  state => { state.linearSeqs[0].gb = new File(['changed bases'], 'same.gb', { lastModified: 123 }); },
  state => { state.files.c_conservation_fastas[0] = new File(['changed bases'], 'same.gb', { lastModified: 123 }); }
]) {
  test('pending preparation rejects same-named biological replacement, including an in-place source list edit', async () => {
    let release;
    const gate = new Promise(resolve => { release = resolve; });
    const original = new File(['original bases'], 'same.gb', { lastModified: 123 });
    const { state, preparation } = setup(async payload => {
      await gate;
      return { rules: payload.rules };
    });
    state.files = { c_conservation_fastas: [original] };
    state.circularSources = [{ uid: 'card-1', gb: original, gff: null, fasta: null }];
    state.linearSeqs = [{ gb: original, gff: null, fasta: null }];
    const catalog = state.extractedFeatures.value;
    const pending = preparation.prepareCandidate(TWO_COLORS);
    replace(state);
    release();
    assert.equal(await pending, null);
    assert.equal(state.extractedFeatures.value, catalog);
    assert.deepEqual(state.manualSpecificRules, []);
  });
}


for (const owner of ['extractedFeatures', 'biologicalFeatures']) {
  test('pending preparation rejects a replaced catalog owner even when its feature members are unchanged', async () => {
    let release;
    const gate = new Promise(resolve => { release = resolve; });
    const { state, preparation } = setup(async payload => {
      await gate;
      return { rules: payload.rules };
    });
    state.biologicalFeatures = { value: state.extractedFeatures.value };
    const pending = preparation.prepareCandidate(TWO_COLORS);
    state[owner].value = [...state[owner].value];
    release();
    assert.equal(await pending, null);
  });
}

test('prepared-rule readiness distinguishes warm config, new predicates, and a new request', async () => {
  let calls = 0;
  const { state, committed, preparation } = setup(async payload => { calls++; return evaluatePythonRules(payload); });
  const first = { ...rule('NADH'), color: '#00662c' };
  state.manualSpecificRules.push(first);
  assert.equal(preparation.isPrepared(), false);
  assert.equal(await preparation.prepare(), true);
  assert.equal(calls, 1);
  assert.equal(preparation.isPrepared(), true);
  first.color = '#ff0000';
  assert.equal(preparation.isPrepared(), true, 'color-only changes reuse the validated match');
  first.val = 'other';
  assert.equal(preparation.isPrepared(), false);
  assert.equal(await preparation.prepare(), true);
  assert.equal(calls, 2);
  // Matches belong to the rows of a request, by identity: new objects of the same rows keep them, and a new request
  // (other rows) needs its own evaluation.
  state.extractedFeatures.value = state.extractedFeatures.value.map(feature => ({ ...feature }));
  assert.equal(preparation.isPrepared(), true);
  committed.request = { renderRequest: {}, resources: {} };
  assert.equal(preparation.isPrepared(), false);
  assert.equal(await preparation.prepare(), true);
  assert.equal(calls, 3);
});

test('retained rules are matched in the next preparation, in one evaluation', async () => {
  let evaluations = 0;
  const { features, preparation } = setup(payload => { evaluations++; return evaluatePythonRules(payload); });
  const [kept, replaced] = [rule('NADH'), rule('other')];
  preparation.retain([replaced]);
  assert.equal(await preparation.prepare([kept]), true);
  assert.equal(evaluations, 1);
  assert.deepEqual(features.map(f => ruleMatchesFeature(f, replaced)), [false, false, false, true]);
  assert.equal(preparation.isPrepared([replaced]), true, 'the replaced rule needs no second evaluation');
  preparation.retain([]);
});


// OV-377: opening a feature popup prepares rule matches only to read them. It
// is not an edit, so it does not hold the lock that keeps Save and Load
// waiting; it still raises `pending`, whose fall refreshes the lists that read
// the matches. Edit preparations keep holding the lock.
test('a view preparation raises pending but not the edit lock (OV-377)', async () => {
  const { state } = setup();
  state.manualSpecificRules = [rule('NADH')];
  const pending = { value: false };
  const blocking = { value: false };
  let release;
  const gate = new Promise((resolve) => { release = resolve; });
  const preparation = createRulePreparation({ committedRequest: ownCommittedRequest(), state: withDrawings(state), pending, blocking,
    evaluate: async (payload) => { await gate; return evaluatePythonRules(payload); } });
  const viewing = preparation.prepareDrawn({ strict: true, view: true });
  assert.equal(pending.value, true);
  assert.equal(blocking.value, false);
  const editing = preparation.prepare([rule('other')]);
  assert.equal(blocking.value, true);
  release();
  assert.equal(await viewing, true);
  assert.equal(await editing, true);
  assert.equal(pending.value, false);
  assert.equal(blocking.value, false);
});

// E6: a group color edit names its rows by identity; Python reads their qualifiers from the committed request, so
// the page sends no qualifier values (a /translation included), and Python's answer is the one over those rows.
test('a group color edit sends the synthesis its rows by identity and no qualifier values', async () => {
  const { synthesisOver } = await import('./helpers/python-evaluator.mjs');
  const cds = (i, qualifiers) => ({ type: 'CDS', svg_id: `g${i}`, record_key: 'r', biological_feature_id: `g${i}`, record_id: 'rec', start: i * 100, end: i * 100 + 60, strand: 1,
    qualifiers: { locus_tag: [`L${i}`], ...qualifiers, translation: [`MK${'V'.repeat(30)}${i}`] } });
  const features = [cds(0, { product: ['kinase'], note: ['first'] }), cds(1, { product: ['kinase'], note: ['second'] }),
    cds(2, { product: ['ligase'], note: ['first'] })];
  const state = { extractedFeatures: { value: features }, biologicalFeatures: { value: [] }, files: { t_color: null }, circularSources: [], manualSpecificRules: [], svgResultIdentity: { value: 'one' },
    legendEntries: { value: [] }, legendColorOverrides: {}, legendStrokeOverrides: {}, featureColorOverrides: {}, featureOverrides: {} };
  const sent = [];
  const synthesize = synthesisOver(() => features);
  const preparation = createRulePreparation({ committedRequest: ownCommittedRequest(), state: withDrawings(state), evaluate: evaluatePythonRules,
    synthesize: (request) => { sent.push(request); return synthesize(request); } });
  const rules = [{ feat: 'CDS', qual: 'locus_tag', val: '^L2$', color: '#00ff00', cap: 'L' }];
  const edit = { scope: 'group', features: [features[0]], labels: [['first']], color: '#ff0000', caption: 'G', joins: null, drawn: [] };
  const answer = await preparation.synthesizeGroup(edit, rules);
  const [request] = sent;
  assert.ok(!JSON.stringify(request).includes('MKVVV'), 'no /translation value is sent');
  assert.ok(!JSON.stringify(request).includes('kinase'), 'no qualifier value is sent');
  assert.deepEqual(request.edit.selected, [{ recordKey: 'r', biologicalFeatureId: 'g0' }]);
  assert.deepEqual(request.edit.labels, [['first']]);
  assert.deepEqual(answer, await synthesize(request));
});

// A rule evaluation and a color edit stage the committed request's resources as every helper run does (OV-4149):
// Python reads each under the name Load gave its file (`committedResourceReadNameMap`), not its stored name, also
// for the rows a render admits (`admitRuleRows`).
test('rule evaluation stages the committed resources under the names Load gave their files', async () => {
  const { committedResourceReadNameMap } = await import('../../gbdraw/web/js/services/loaded-resource-names.js');
  const { admitRuleRows, requestRuleResults } = await import('../../gbdraw/web/js/services/rule-matchers.js');
  const sent = [];
  const { features, committed, preparation } = setup((payload) => { sent.push(payload); return evaluatePythonRules(payload); });
  committed.request = { renderRequest: {}, resources: { first: { name: 'first-stored.bed' } },
    webFiles: { bindings: [{ resourceId: 'first', name: 'depth.bed~' }] } };
  assert.equal(await preparation.prepare([rule('NADH')]), true);
  assert.deepEqual(sent.map((payload) => payload.resourceNames), [{ first: 'depth.bed~' }]);
  assert.deepEqual(sent[0].resourceNames, committedResourceReadNameMap(committed.request));
  const rendered = { ...committed.request, webFiles: { bindings: [{ resourceId: 'first', name: 'other.bed~' }] } };
  const admitted = features.map((feature) => ({ ...feature }));
  admitRuleRows(rendered, admitted, 'resource-names-revision');
  assert.deepEqual(requestRuleResults(rendered, admitted).rows.resourceNames, { first: 'other.bed~' });
});
