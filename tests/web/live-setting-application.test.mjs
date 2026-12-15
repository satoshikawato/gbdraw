// PD-OI-102 (S4-Q1 A LIVE-ON-COMMIT), PD-OI-103 (S4-Q2 A G1-LIVE), R1 (c):
// a committed value of a live setting row (`SETTING_APPLICATION` rows with
// `requestPaths`: the Legend, Plot Title with its Position and Font size, the
// Circular multi-record layout) reaches the Result through the automatic
// rerender. Its request is the committed Session with only those request
// paths replaced, projected by the functions Generate uses (R3, no twin), and
// a successful apply commits only those paths to the committed Session.
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { join } from 'node:path';
import { test } from 'node:test';
import { modeDrawing } from './helpers/drawing-state.mjs';

globalThis.window = {
  Vue: {
    ref: (value) => ({ value }), reactive: (value) => value,
    computed: (getter) => ({ get value() { return getter(); } }),
    nextTick: async () => {}
  },
  DOMPurify: { sanitize: (value) => value }
};

const { state } = await import('../../gbdraw/web/js/state.js');
await (await import('./helpers/drawing-state.mjs')).addStartLinearDrawing();
const config = await import('../../gbdraw/web/js/services/config.js');
const request = await import('../../gbdraw/web/js/services/session-request.js');
const owner = await import('../../gbdraw/web/js/services/setting-application.js');
const { createHistoryManager } = await import('../../gbdraw/web/js/services/history.js');
const { resolveLinearComparisonPlan } = await import('../../gbdraw/web/js/services/linear-comparisons.js');

const record = (id) => `LOCUS       ${id.padEnd(16)}          40 bp    DNA     linear   UNK 01-JAN-1980
DEFINITION  Live setting fixture ${id}.
ACCESSION   ${id}
VERSION     ${id}
FEATURES             Location/Qualifiers
     CDS             1..30
                     /product="test protein"
ORIGIN
        1 atgcatgcat gcatgcatgc atgcatgcat gcatgcatgc
//
`;
const genbank = (ids) => {
  const text = ids.map(record).join('');
  return { name: 'live.gb', type: 'text/plain', size: new TextEncoder().encode(text).byteLength, lastModified: 0, data: btoa(text) };
};

// The request a Generate of `mode` builds from that mode's drawing now.
const generate = (mode) => {
  const drawing = modeDrawing(state, mode);
  config.installShownDrawing(mode);
  modeDrawing(state, 'circular').inputType.value = 'gb';
  modeDrawing(state, 'linear').inputType.value = 'gb';
  const filesData = mode === 'circular'
    ? { circularSources: [{ uid: 'record-1', gb: genbank(['LIVE1', 'LIVE2', 'LIVE3']), gff: null, fasta: null }], linearSeqs: [] }
    : {
        linearSeqs: [{
          uid: 'record-1', gb: genbank(['LIVE1']), depth: null, losat_gencode: 1, region_record_id: '',
          region_start: null, region_end: null, region_reverse: false
        }],
        linearComparisons: []
      };
  const comparisonPlanSnapshot = mode === 'linear'
    ? resolveLinearComparisonPlan({
        plan: drawing.linearComparisonPlan, sequences: filesData.linearSeqs, layout: [],
        losatProgram: drawing.losatProgram.value, blastpMode: drawing.losat.blastp.mode
      })
    : null;
  return request.buildCanonicalRenderRequest({ state, drawing, filesData, comparisonPlanSnapshot });
};
const liveRows = () => owner.SETTING_APPLICATION.filter((row) => row.requestPaths);
// The Linear cards the live projectors read: none here, so no record name applies (the G2 file tests them).
const inputs = request.liveSettingInputsOf({ linearSeqs: [], files: { c_depth: null }, circularRecordList: { value: [] } }, state.inputFiles.fileOf);
const allPaths = () => owner.allLiveSettingRequestPaths();
// The automatic rerender's request from `committed` with the live values of `drawing`.
const liveCandidate = (committed, drawing) => request.projectCommittedEditorIntent({
  committed, state, drawing,
  liveSettingWrites: request.projectLiveSettingWrites({ committed, drawing, requestPaths: allPaths(), inputs })
});
const LEGEND_KEYS = ['objects.legends.color_rect_size', 'objects.legends.font_size']
  .flatMap((path) => [`${path}.short`, `${path}.long`]);
const LOCK_KEY = 'canvas.linear.keep_definition_left_aligned';
const LIVE_LINEAR_KEYS = [...LEGEND_KEYS, LOCK_KEY];
const pick = (object, keys) => Object.fromEntries(keys.filter((key) => Object.hasOwn(object, key)).map((key) => [key, object[key]]));

test('the G1 rows are the live setting rows, and each request path has its projector', () => {
  assert.deepEqual(liveRows().map((row) => row.id), ['legend', 'plot-title', 'multi-record-layout', 'one-circle-layout', 'definition-column',
    'definition-text', 'species', 'dinucleotide-window', 'annotation-style', 'sequence-search', 'comparison-height', 'track-geometry',
    'record-names', 'track-visibility']);
  for (const row of liveRows()) assert.equal(row.application, 'live', row.id);
  for (const id of ['colors', 'feature-visibility', 'legend-editor', 'canvas-padding', 'features-editor', 'feature-appearance']) {
    const row = owner.SETTING_APPLICATION.find((candidate) => candidate.id === id);
    assert.equal(row.application, 'live', id);
    assert.equal(row.requestPaths, undefined, `${id} is editor intent, not a draft setting`);
  }
  assert.deepEqual(allPaths().filter((path) => !request.LIVE_SETTING_REQUEST_PATHS.includes(path)), []);
  assert.deepEqual(request.LIVE_SETTING_REQUEST_PATHS.filter((path) => !allPaths().includes(path)), []);
  // Lock Definition Column is live (PD-OI-103 G1), so its help names no Generate
  // (computation-ownership guard); Strain and Keep Full Definition stay on
  // Generate in their sections (PD-OI-059 rev 3).
  assert.equal(owner.settingApplicationSentence('definition-column'), '');
  assert.equal(owner.settingApplicationNote('layout').application, 'generate');
  assert.equal(owner.settingApplicationNote('titles').application, 'generate');
  assert.equal(owner.settingApplicationNote('species-strain').application, 'generate');
});

test('a History step names the live request paths of the shown drawing it changed', () => {
  // Each drawing has its own History (PD-OI-090): a step's paths are relative to its drawing.
  const step = (...paths) => paths.map((path) => ({ path }));
  assert.deepEqual(owner.liveSettingRequestPaths(step(['config', 'adv', 'legend_font_size'])),
    ['diagramOptions.configOverrides.objects.legends.font_size']);
  // Layout preferences are keyed by mode, and Circular ones by single or
  // multi-record canvas (`createDefaultLayoutPreferences`).
  assert.deepEqual(owner.liveSettingRequestPaths(step(['ui', 'layoutPreferences', 'circular', 'multi', 'plotTitlePosition'])),
    ['diagramOptions.output.plotTitlePosition']);
  assert.deepEqual(owner.liveSettingRequestPaths(step(['ui', 'layoutPreferences', 'circular', 'single', 'legend'])),
    ['diagramOptions.output.legend']);
  assert.deepEqual(owner.liveSettingRequestPaths(step(['ui', 'layoutPreferences', 'linear', 'legend'])),
    ['diagramOptions.output.legend']);
  assert.deepEqual(owner.liveSettingRequestPaths(step(['config', 'adv', 'multi_record_positions', 0, 'row'])),
    ['layout.multiRecordPositions']);
  assert.deepEqual(owner.liveSettingRequestPaths(step(['config', 'form', 'plot_title'])), ['diagramOptions.plotTitle']);
  assert.deepEqual(owner.liveSettingRequestPaths(step(['config', 'form', 'keep_definition_left_aligned'])),
    ['diagramOptions.configOverrides.canvas.linear.keep_definition_left_aligned']);
  // OV-1078: Multi-Record Canvas decides which canvas's positions the draft
  // draws, so its change requests them again.
  assert.deepEqual(owner.liveSettingRequestPaths(step(['config', 'form', 'multi_record_canvas'])),
    ['diagramOptions.output.legend', 'diagramOptions.output.plotTitlePosition']);
  // Settings that apply on Generate name none.
  assert.deepEqual(owner.liveSettingRequestPaths(step(['config', 'form', 'track_type'], ['config', 'adv', 'label_font_size'])), []);
  // A step that replaced the whole drawing config names every live config field.
  assert.ok(owner.liveSettingRequestPaths(step(['config'])).includes('diagramOptions.plotTitle'));
});

test('a Linear live apply draws the G1 values as Generate does and keeps every other committed value', () => {
  const drawing = modeDrawing(state, 'linear');
  const committed = generate('linear');
  drawing.form.legend = 'top';
  Object.assign(drawing.adv, { legend_font_size: 21, legend_box_size: 13, plot_title_font_size: 27, label_font_size: 30 });
  drawing.adv.plot_title_position = 'top';
  drawing.form.plot_title = '  Live title  ';
  drawing.form.align_center = !drawing.form.align_center;
  drawing.form.keep_definition_left_aligned = !drawing.form.keep_definition_left_aligned;
  const draft = generate('linear').renderRequest;
  const candidate = liveCandidate(committed, drawing).renderRequest;
  const options = candidate.diagramOptions;
  assert.deepEqual(options.output, draft.diagramOptions.output);
  assert.equal(options.output.legend, 'top');
  assert.equal(options.plotTitle, 'Live title');
  assert.equal(options.plotTitle, draft.diagramOptions.plotTitle);
  assert.equal(options.plotTitleFontSize, draft.diagramOptions.plotTitleFontSize);
  assert.deepEqual(pick(options.configOverrides, LIVE_LINEAR_KEYS), pick(draft.diagramOptions.configOverrides, LIVE_LINEAR_KEYS));
  assert.notEqual(options.configOverrides[LOCK_KEY], committed.renderRequest.diagramOptions.configOverrides[LOCK_KEY]);
  // The settings that apply on Generate keep their committed values (N-16).
  const notLive = (overrides) => Object.fromEntries(Object.entries(overrides).filter(([key]) => !LIVE_LINEAR_KEYS.includes(key)));
  assert.deepEqual(notLive(options.configOverrides), notLive(committed.renderRequest.diagramOptions.configOverrides));
  assert.notDeepEqual(notLive(draft.diagramOptions.configOverrides), notLive(committed.renderRequest.diagramOptions.configOverrides));
  const { diagramOptions: _candidateOptions, ...candidateRest } = candidate;
  const { diagramOptions: _committedOptions, ...committedRest } = committed.renderRequest;
  assert.deepEqual(candidateRest, committedRest);

  // Blank sends no override, as Generate sends none.
  drawing.adv.legend_font_size = '';
  const blank = liveCandidate({ ...committed, renderRequest: candidate }, drawing).renderRequest;
  assert.deepEqual(pick(blank.diagramOptions.configOverrides, LEGEND_KEYS),
    pick(generate('linear').renderRequest.diagramOptions.configOverrides, LEGEND_KEYS));
  // A value Generate refuses fails the apply.
  drawing.adv.legend_font_size = 'abc';
  assert.throws(() => request.projectLiveSettingWrites({ committed, drawing, requestPaths: allPaths(), inputs }),
    (error) => error.code === 'INPUT_INVALID');
  // Values equal to the committed ones write nothing.
  drawing.adv.legend_font_size = 21;
  const applied = { ...committed, renderRequest: candidate };
  assert.deepEqual(request.projectLiveSettingWrites({ committed: applied, drawing, requestPaths: allPaths(), inputs }), []);
});

test('a Circular live apply writes the plot title font override and the grid layout as Generate does', () => {
  const drawing = modeDrawing(state, 'circular');
  drawing.circularRecordList.value = ['LIVE1', 'LIVE2', 'LIVE3'].map((id, index) => ({
    uid: 'record-1', k: index + 1, identity: `record-1:${index + 1}`, selector: `#${index + 1}`, record_id: id
  }));
  drawing.form.multi_record_canvas = true;
  drawing.recordsOff.splice(0, drawing.recordsOff.length, 'record-1:2');
  drawing.adv.multi_record_positions = [{ selector: 'record-1:1', row: 1 }, { selector: 'record-1:2', row: 1 }, { selector: 'record-1:3', row: 1 }];
  const committed = generate('circular');
  assert.equal(committed.renderRequest.grouping, 'grid');
  assert.deepEqual(committed.renderRequest.layout.multiRecordPositions, ['#1@1', '#2@1']);
  drawing.adv.multi_record_positions = [{ selector: 'record-1:1', row: 1 }, { selector: 'record-1:2', row: 1 }, { selector: 'record-1:3', row: 2 }];
  Object.assign(drawing.adv, { multi_record_column_gap_ratio: 0.3, multi_record_size_mode: 'equal', plot_title_font_size: 40 });
  drawing.adv.plot_title_position = 'bottom';
  const draft = generate('circular').renderRequest;
  const candidate = liveCandidate(committed, drawing).renderRequest;
  assert.deepEqual(candidate.layout, draft.layout);
  assert.deepEqual(candidate.layout.multiRecordPositions, ['#1@1', '#2@2']);
  assert.equal(candidate.diagramOptions.output.plotTitlePosition, 'bottom');
  const titleKey = 'objects.definition.circular.plot_title_font_size';
  assert.equal(candidate.diagramOptions.configOverrides[titleKey], 40);
  assert.equal(candidate.diagramOptions.configOverrides[titleKey], draft.diagramOptions.configOverrides[titleKey]);

  // A pending Multi-Record Canvas change applies on Generate: the layout of a
  // committed request without a grid stays as it is.
  drawing.form.multi_record_canvas = false;
  drawing.recordsOff.splice(0);
  const single = generate('circular');
  assert.notEqual(single.renderRequest.grouping, 'grid');
  drawing.form.multi_record_canvas = true;
  assert.deepEqual(liveCandidate(single, drawing).renderRequest.layout, single.renderRequest.layout);
  drawing.form.multi_record_canvas = false;
  drawing.adv.multi_record_positions = [];
});

test('one circle\'s settings apply live to a one-circle Result only, and the grid\'s to a grid Result only', () => {
  const drawing = modeDrawing(state, 'circular');
  drawing.circularRecordList.value = ['LIVE1', 'LIVE2'].map((id, index) => ({
    uid: 'record-1', k: index + 1, identity: `record-1:${index + 1}`, selector: `#${index + 1}`, record_id: id
  }));
  drawing.form.multi_record_canvas = true;
  const grid = generate('circular');
  Object.assign(drawing.adv, { circular_record_layout: 'one_circle', one_circle_gap_degrees: 3 });
  const oneCircle = generate('circular');
  assert.equal(oneCircle.renderRequest.layout.recordLayout, 'one_circle');
  // A pending switch from the grid to one circle applies on Generate: the grid Result's layout stays.
  assert.deepEqual(liveCandidate(grid, drawing).renderRequest.layout, grid.renderRequest.layout);
  Object.assign(drawing.adv, { one_circle_gap_degrees: 5, one_circle_record_band: false });
  const candidate = liveCandidate(oneCircle, drawing).renderRequest;
  assert.deepEqual(candidate.layout, generate('circular').renderRequest.layout);
  assert.deepEqual([candidate.layout.oneCircleGapDegrees, candidate.layout.oneCircleRecordBand], [5, false]);
  // A grid setting changed on a one-circle Result writes nothing.
  drawing.adv.multi_record_size_mode = 'equal';
  assert.deepEqual(liveCandidate(oneCircle, drawing).renderRequest.layout.multiRecordSizeMode,
    oneCircle.renderRequest.layout.multiRecordSizeMode);
  Object.assign(drawing.adv, {
    circular_record_layout: 'grid', one_circle_gap_degrees: 1, one_circle_record_band: true, multi_record_size_mode: 'auto'
  });
  drawing.form.multi_record_canvas = false;
});

test('Lock Definition Column OFF on a CLI-shaped request that locks yields the request a Generate builds', () => {
  const drawing = modeDrawing(state, 'linear');
  const initialLock = drawing.form.keep_definition_left_aligned;
  drawing.form.keep_definition_left_aligned = true;
  const generated = generate('linear');
  // A CLI Session: no configOverrides, the resolved config carries the lock.
  const renderRequest = structuredClone(generated.renderRequest);
  delete renderRequest.diagramOptions.configOverrides;
  renderRequest.diagramOptions.config = { canvas: { linear: { keep_definition_left_aligned: true } } };
  const committed = { ...generated, renderRequest };
  const lock = `diagramOptions.configOverrides.${LOCK_KEY}`;
  // Draft still locked: nothing differs, nothing is written.
  assert.deepEqual(request.projectLiveSettingWrites({ committed, drawing, requestPaths: [lock], inputs }), []);
  drawing.form.keep_definition_left_aligned = false;
  assert.equal(request.projectLiveSettingWrites({ committed, drawing, requestPaths: [lock], inputs }).length, 1, 'OFF writes false');
  assert.equal(liveCandidate(committed, drawing).renderRequest.diagramOptions.configOverrides[LOCK_KEY], false);
  assert.equal(liveCandidate(committed, drawing).renderRequest.diagramOptions.configOverrides[LOCK_KEY],
    generate('linear').renderRequest.diagramOptions.configOverrides[LOCK_KEY]);
  // A request that draws OFF stays untouched by an OFF draft.
  delete renderRequest.diagramOptions.config;
  assert.deepEqual(request.projectLiveSettingWrites({ committed, drawing, requestPaths: [lock], inputs }), []);
  drawing.form.keep_definition_left_aligned = initialLock;
});

test('Lock Definition Column applies only to a Linear Result', () => {
  const lock = `diagramOptions.configOverrides.${LOCK_KEY}`;
  const circular = modeDrawing(state, 'circular');
  circular.form.multi_record_canvas = false;
  const committed = generate('circular');
  circular.form.keep_definition_left_aligned = !circular.form.keep_definition_left_aligned;
  assert.equal(request.liveSettingApplies(committed.renderRequest, lock, circular), false);
  assert.deepEqual(request.projectLiveSettingWrites({ committed, drawing: circular, requestPaths: [lock], inputs }), []);
  delete circular.form.keep_definition_left_aligned;
});

// OV-1072: a grid of one ON record (others OFF) keeps its file position in
// its request key; a live Row for record maps `#N` as Generate does.
test('a live Row for record of a grid of one maps the record selector as Generate does', () => {
  const drawing = modeDrawing(state, 'circular');
  drawing.circularRecordList.value = ['LIVE1', 'LIVE2', 'LIVE3'].map((id, index) => ({
    uid: 'record-1', k: index + 1, identity: `record-1:${index + 1}`, selector: `#${index + 1}`, record_id: id
  }));
  drawing.form.multi_record_canvas = true;
  drawing.recordsOff.splice(0, drawing.recordsOff.length, 'record-1:1', 'record-1:2');
  drawing.adv.multi_record_positions = [{ selector: 'record-1:3', row: 1 }];
  const committed = generate('circular');
  assert.equal(committed.renderRequest.grouping, 'grid');
  assert.deepEqual(committed.renderRequest.records.map((record) => record.recordKey), ['record-1:3']);
  assert.deepEqual(committed.renderRequest.layout.multiRecordPositions, ['#1@1']);
  drawing.adv.multi_record_positions = [{ selector: 'record-1:3', row: 2 }];
  const draft = generate('circular').renderRequest;
  assert.deepEqual(draft.layout.multiRecordPositions, ['#1@2']);
  assert.deepEqual(liveCandidate(committed, drawing).renderRequest.layout, draft.layout);
  drawing.form.multi_record_canvas = false;
  drawing.recordsOff.splice(0);
  drawing.adv.multi_record_positions = [];
});

// OV-1074, OV-1077: a Circular drawing keeps the Legend and Plot Title
// positions per canvas. Reset Settings turns Multi-Record Canvas on and fills
// the multi-record positions; while that change is pending, the Result keeps
// its positions and any position change applies on Generate.
test('a live position applies only while the draft draws the canvas of the committed request', () => {
  const drawing = modeDrawing(state, 'circular');
  const positions = ['diagramOptions.output.legend', 'diagramOptions.output.plotTitlePosition'];
  drawing.form.multi_record_canvas = false;
  drawing.recordsOff.splice(0);
  const single = generate('circular');
  assert.notEqual(single.renderRequest.grouping, 'grid');
  assert.deepEqual(single.renderRequest.diagramOptions.output, { legend: 'left', plotTitlePosition: 'none' });
  drawing.form.multi_record_canvas = true;
  Object.assign(drawing.layoutPreferences.circular.multi, { legend: 'bottom', plotTitlePosition: 'bottom' });
  assert.equal(drawing.form.legend, 'bottom');
  assert.deepEqual(request.projectLiveSettingWrites({ committed: single, drawing, requestPaths: positions, inputs }), []);
  drawing.layoutPreferences.circular.single.legend = 'right';
  assert.deepEqual(request.projectLiveSettingWrites({ committed: single, drawing, requestPaths: positions, inputs }), [],
    'a change of the committed canvas\'s position applies on Generate while Multi-Record Canvas is pending on');
  drawing.form.multi_record_canvas = false;
  assert.deepEqual(request.projectLiveSettingWrites({ committed: single, drawing, requestPaths: positions, inputs }),
    [[['diagramOptions', 'output', 'legend'], 'right']]);
  drawing.form.multi_record_canvas = true;
  const grid = generate('circular');
  assert.equal(grid.renderRequest.grouping, 'grid');
  drawing.form.multi_record_canvas = false;
  assert.deepEqual(request.projectLiveSettingWrites({ committed: grid, drawing, requestPaths: positions, inputs }), [],
    'a grid keeps the multi-record positions while Multi-Record Canvas is pending off');
  Object.assign(drawing.layoutPreferences.circular.single, { legend: 'left', plotTitlePosition: 'none' });
  Object.assign(drawing.layoutPreferences.circular.multi, { legend: null, plotTitlePosition: null });
});

// Review F1: a loaded Session's request may lack optional containers (Gallery
// `tobacco-chloroplast`, a CLI `--save_session` without overrides); a live
// value creates the object Generate would have sent. The editor intent alone
// never needed it (no OV).
test('a live apply onto a committed request without configOverrides creates them, as a Generate sends them', () => {
  const withoutOverrides = (committed) => {
    const renderRequest = structuredClone(committed.renderRequest);
    delete renderRequest.diagramOptions.configOverrides;
    return { ...committed, renderRequest };
  };
  const linear = modeDrawing(state, 'linear');
  Object.assign(linear.adv, { legend_font_size: '', legend_box_size: '' });
  const linearCommitted = withoutOverrides(generate('linear'));
  assert.equal(request.projectCommittedEditorIntent({ committed: linearCommitted, state, drawing: linear })
    .renderRequest.diagramOptions.configOverrides, undefined, 'editor intent alone writes no override');
  Object.assign(linear.adv, { legend_font_size: 19, legend_box_size: 11 });
  const linearOverrides = liveCandidate(linearCommitted, linear).renderRequest.diagramOptions.configOverrides;
  assert.deepEqual(pick(linearOverrides, LEGEND_KEYS),
    pick(generate('linear').renderRequest.diagramOptions.configOverrides, LEGEND_KEYS));
  assert.equal(linearOverrides['objects.legends.font_size.short'], 19);
  // A blank value removes nothing and creates nothing.
  Object.assign(linear.adv, { legend_font_size: '', legend_box_size: '' });
  assert.deepEqual(request.projectLiveSettingWrites({ committed: linearCommitted, drawing: linear, requestPaths: allPaths(), inputs })
    .filter(([path]) => path.includes('configOverrides')), []);

  const circular = modeDrawing(state, 'circular');
  circular.form.multi_record_canvas = false;
  circular.adv.plot_title_font_size = '';
  const circularCommitted = withoutOverrides(generate('circular'));
  circular.adv.plot_title_font_size = 38;
  const titleKey = 'objects.definition.circular.plot_title_font_size';
  assert.equal(liveCandidate(circularCommitted, circular).renderRequest.diagramOptions.configOverrides[titleKey], 38);
  circular.adv.plot_title_font_size = '';
});

test('a successful apply commits only its paths, as a new committed Session', () => {
  const drawing = modeDrawing(state, 'linear');
  drawing.adv.legend_font_size = 12;
  const committed = generate('linear');
  config.canonicalRenderArtifactOwner.restore({ committedCanonicalSession: committed, activeSessionResourceTable: null });
  const before = structuredClone(committed);
  const revision = config.readCommittedCanonicalRevision();
  drawing.adv.legend_font_size = 18;
  const writes = request.projectLiveSettingWrites({ committed, drawing, requestPaths: allPaths(), inputs });
  assert.deepEqual(writes.map(([path]) => path.join('.')),
    ['diagramOptions.configOverrides.objects.legends.font_size.short', 'diagramOptions.configOverrides.objects.legends.font_size.long']);
  config.commitLiveSettingValues(writes);
  const next = config.getCommittedCanonicalSession();
  assert.notEqual(next, committed, 'a History artifact holding the previous Session keeps it');
  assert.deepEqual(committed, before);
  assert.equal(next.resources, committed.resources);
  assert.equal(config.readCommittedCanonicalRevision(), revision + 1);
  const expected = structuredClone(before.renderRequest);
  expected.diagramOptions.configOverrides['objects.legends.font_size.short'] = 18;
  expected.diagramOptions.configOverrides['objects.legends.font_size.long'] = 18;
  assert.deepEqual(next.renderRequest, expected);
  config.commitLiveSettingValues([]);
  assert.equal(config.readCommittedCanonicalRevision(), revision + 1, 'no write, no replacement');
  config.canonicalRenderArtifactOwner.restore(null);
});

// Review F3: History is the one notifier: a recorded step, a committed
// checkpoint (Reset Settings, the Bakta preset), and the Undo or Redo of each.
test('History reports each step, checkpoint, Undo and Redo with its changes, and a checkpoint restore as any setting', async () => {
  let value = { config: { adv: { legend_font_size: 10 } } };
  const steps = [];
  const history = createHistoryManager({
    buildIntent: () => structuredClone(value),
    applyIntent: (intent) => { value = structuredClone(intent); },
    buildCheckpoint: () => structuredClone(value),
    applyCheckpoint: (checkpoint) => { value = checkpoint; }
  });
  const directions = [];
  history.setSettingsStepListener((changes, direction) => {
    steps.push(changes && changes.map((change) => change.path.join('.')));
    directions.push(direction);
  });
  await history.captureBaseline('initial');
  await history.runUndoable('Legend font size', () => { value.config.adv.legend_font_size = 14; });
  assert.deepEqual(steps, [['config.adv.legend_font_size']]);
  await history.undo();
  await history.redo();
  assert.deepEqual(steps, [['config.adv.legend_font_size'], ['config.adv.legend_font_size'], ['config.adv.legend_font_size']],
    'an Undo and a Redo name the paths of the step they restore');
  assert.deepEqual(directions, [undefined, 'undo', 'redo'], 'only a restore of an intent step says which way it went');
  steps.length = 0;
  await history.runUndoableCheckpoint('Reset', () => { value.config.adv.legend_font_size = 8; });
  assert.deepEqual(steps, [['config.adv.legend_font_size']], 'a committed checkpoint names the settings it changed');
  steps.length = 0;
  await history.undo();
  assert.deepEqual(steps, [null], 'a checkpoint restore names no paths: every live row is asked');
});

// OV-4484: a Generate changes intent fields of its own (the Legend rows it
// extracts from the new Result, the records it reorders) without an intent
// step. The checkpoint step after it names only what that step changed, so it
// asks no live apply and no refit for what the Generate drew already.
test('a checkpoint step after a Generate names only its own changes', async () => {
  let value = {
    config: { form: { species: '' }, rules: [] },
    editorState: { legend: { entries: ['CDS'] } },
    files: { linearSeqs: [{ id: 'a' }, { id: 'b' }] }
  };
  let artifact = { id: 'loaded', identity: { fingerprint: '', compactSignature: 'loaded' }, retainedBytes: 0, fileIds: new Set() };
  const history = createHistoryManager({
    buildIntent: () => structuredClone(value),
    applyIntent: (intent) => { value = structuredClone(intent); },
    buildCheckpoint: () => structuredClone(value),
    applyCheckpoint: (checkpoint) => { value = structuredClone(checkpoint); },
    captureGeneratedArtifactHandle: () => artifact,
    restoreGeneratedArtifactHandle: async (handle) => { artifact = handle; }
  });
  const steps = [];
  history.setSettingsStepListener((changes) => steps.push(changes));
  await history.initializeIntentBaseline('Loaded session');
  await history.runUndoableArtifactReplacement('Generate', async () => {
    artifact = { id: 'generated', identity: { fingerprint: 'g'.repeat(64), compactSignature: 'generated' }, retainedBytes: 0, fileIds: new Set() };
    value.editorState.legend.entries = ['CDS', 'tRNA'];
    value.files.linearSeqs = [{ id: 'b' }, { id: 'a' }];
    return { status: 'ok' };
  }, { shouldCommit: (result) => result.status === 'ok' });
  const generated = structuredClone(value);
  await history.runUndoableCheckpoint('Species', () => { value.config.form.species = 'E. coli'; });
  assert.equal(steps.length, 1);
  const [changes] = steps;
  assert.deepEqual(changes.map(({ path }) => path.join('.')), ['config.form.species']);
  assert.deepEqual(owner.liveSettingRequestPaths(changes), ['diagramOptions.species'], 'no request for the reordered records');
  const current = { legendEntries: value.editorState.legend.entries, deletedLegendEntries: [], dormantLegendEntries: [],
    legendOrderEdited: false, rules: value.config.rules, canvasPadding: 0 };
  assert.equal(owner.refitFieldsBeforeStep(changes, current, false), null, 'no refit for the extracted Legend rows');
  // Undo restores what it restored before: the step, then the Generate.
  await history.undo();
  assert.deepEqual(value, generated);
  await history.undo();
  assert.equal(artifact.id, 'loaded');
});

test('a live setting row the shown Result cannot draw says Applies on Generate', () => {
  assert.equal(owner.settingApplicationNote('multi-record-layout').display, 'none');
  const generateNote = { application: 'generate', text: 'Applies on Generate', display: 'clock' };
  // A single-canvas Result: the layout fields apply on Generate (PD-OI-103).
  const single = { mode: 'circular', grouping: 'single' };
  const draft = (multiRecordCanvas, layout = 'grid') => ({ form: { multi_record_canvas: multiRecordCanvas }, adv: { circular_record_layout: layout } });
  const note = (id, committed, multiRecordCanvas, layout = 'grid') => owner.settingApplicationNote(
    id, (path) => request.liveSettingApplies(committed, path, draft(multiRecordCanvas, layout)),
    request.canvasChangeIsOneCircle(committed, draft(multiRecordCanvas, layout))
  );
  assert.equal(request.liveSettingApplies(single, 'layout.multiRecordColumnGapRatio', draft(true)), false);
  assert.equal(request.liveSettingApplies({ mode: 'circular', grouping: 'grid' }, 'layout.multiRecordColumnGapRatio', draft(true)), true);
  assert.equal(request.liveSettingApplies(single, 'diagramOptions.output.legend', draft(false)), true);
  assert.deepEqual(note('multi-record-layout', single, true), generateNote);
  assert.equal(note('legend', single, false).display, 'none');
  // OV-1077: during a Multi-Record Canvas change the positions apply on
  // Generate; the sizes, font sizes and the title text stay live.
  const partial = { application: 'live', text: 'Live edit; the position applies on Generate after the Multi-Record Canvas change.', display: 'clock' };
  assert.equal(request.liveSettingApplies(single, 'diagramOptions.output.legend', draft(true)), false);
  assert.equal(request.liveSettingApplies(single, 'diagramOptions.plotTitleFontSize', draft(true)), true);
  assert.deepEqual(note('legend', single, true), partial);
  assert.deepEqual(note('plot-title', single, true), partial);
  assert.deepEqual(note('plot-title', { mode: 'circular', grouping: 'grid' }, false), partial);
  assert.equal(note('legend', { mode: 'linear', grouping: 'single' }, false).display, 'none');
  // OV-3168: a change that enters or leaves One circle names One circle, with its own key.
  const oneCirclePartial = { ...partial, text: 'Live edit; the position applies on Generate after the One circle change.' };
  const oneCircle = { mode: 'circular', grouping: 'grid', layout: { recordLayout: 'one_circle' } };
  assert.deepEqual(note('legend', single, true, 'one_circle'), oneCirclePartial);
  assert.deepEqual(note('plot-title', oneCircle, false), oneCirclePartial);
  assert.equal(note('legend', oneCircle, true, 'one_circle').display, 'none');
  assert.equal(note('legend', oneCircle, true).display, 'none', 'one circle to the grid keeps the canvas');
  // A row without request paths keeps its own note.
  assert.equal(owner.settingApplicationNote('depth-sources', () => false).text, owner.SETTING_APPLICATION.find((row) => row.id === 'depth-sources').note);
});

// OV-3490: the grid fields and the One circle fields are two rows. Each is
// live while the committed request draws its layout (PD-OI-103 G1, PD-OI-019
// rev 2), and waits for Generate while the Result draws the other layout or a
// single canvas.
test('the grid row is live on a grid Result and the One circle row on a one-circle Result', () => {
  const generateNote = { application: 'generate', text: 'Applies on Generate', display: 'clock' };
  const single = { mode: 'circular', grouping: 'single' };
  const grid = { mode: 'circular', grouping: 'grid', layout: { recordLayout: 'grid' } };
  const oneCircle = { mode: 'circular', grouping: 'grid', layout: { recordLayout: 'one_circle' } };
  const draft = (layout) => ({ form: { multi_record_canvas: layout !== 'single' }, adv: { circular_record_layout: layout === 'single' ? 'grid' : layout } });
  const note = (id, committed, layout) => owner.settingApplicationNote(
    id, (path) => request.liveSettingApplies(committed, path, draft(layout)), request.canvasChangeIsOneCircle(committed, draft(layout))
  );
  const pathsOf = (id) => Object.values(owner.SETTING_APPLICATION.find((row) => row.id === id).requestPaths).flat();
  assert.ok(pathsOf('multi-record-layout').every((path) => !path.startsWith('layout.oneCircle')), 'the grid row holds no One circle field');
  assert.ok(pathsOf('one-circle-layout').length > 0);
  assert.ok(pathsOf('one-circle-layout').every((path) => path.startsWith('layout.oneCircle')), 'the One circle row holds only its fields');
  assert.equal(note('multi-record-layout', grid, 'grid').display, 'none');
  assert.equal(note('multi-record-layout', grid, 'grid').text, '');
  assert.equal(note('one-circle-layout', oneCircle, 'one_circle').display, 'none');
  assert.equal(note('one-circle-layout', oneCircle, 'one_circle').text, '');
  assert.deepEqual(note('multi-record-layout', oneCircle, 'grid'), generateNote);
  assert.deepEqual(note('one-circle-layout', grid, 'one_circle'), generateNote);
  assert.deepEqual(note('multi-record-layout', single, 'grid'), generateNote);
  assert.deepEqual(note('one-circle-layout', single, 'one_circle'), generateNote);
});

test('no live note text is written outside the owner', async () => {
  const html = await readFile(join(process.cwd(), 'gbdraw', 'web', 'index.html'), 'utf8');
  assert.deepEqual([...html.matchAll(/Live edit:|Updates the current Result/g)].map((match) => match[0]), []);
  // The Legend and Features tab helps and the Canvas Padding panel's help
  // open with their row's sentence; the feature popup's Appearance shows no
  // mark (PD-OI-037 rev 3).
  for (const id of ['legend-editor', 'canvas-padding', 'features-editor']) {
    assert.match(html, new RegExp(`settingApplicationHelp\\('${id}'\\)`), id);
  }
  assert.doesNotMatch(html, /feature-appearance'\)/);
});
