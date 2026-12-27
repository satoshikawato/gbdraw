import assert from 'node:assert/strict';
import test from 'node:test';
import { readFile } from 'node:fs/promises';
import { gunzipSync } from 'node:zlib';
import { FEATURE_EDITS_SLICE } from '../../gbdraw/web/js/services/drawing/feature-edits.js';
import {
  CANONICAL_REQUEST_SCHEMA, buildCanonicalRequestState, buildCanonicalRenderRequest, canonicalFeaturePlacements,
  projectCanonicalSessionRequest, promoteCanonicalRenderRequestToCurrent
} from '../../gbdraw/web/js/services/session-request.js';
import { createDefaultForm, createDefaultAdv } from '../../gbdraw/web/js/services/session-active-config-contract.js';
import {
  buildRecordDisplayRows, requestedRecordDisplay, validateRecordDisplayDrafts
} from '../../gbdraw/web/js/services/record-display-model.js';
import { createFeaturePlacementActions } from '../../gbdraw/web/js/app/feature-editor/placement-actions.js';
import {
  featureIdentityKeyOf, nameFeaturePlacementFailure
} from '../../gbdraw/web/js/services/feature-placement.js';

import { resolveLinearComparisonPlan } from '../../gbdraw/web/js/services/linear-comparisons.js';
import { withDrawings, withModeDrawings } from './helpers/drawing-state.mjs';

const target = (recordKey = 'card', biologicalFeatureId = 'feature') => ({
  recordKey, biologicalFeatureId, placement: { kind: 'main' }
});
// A drawing's record display draft: its mode is the drawing's (PR-1).
const draft = (row, startCoordinate) => ({ sourceUid: row.sourceUid,
  selector: row.selector, recordId: row.recordId, topologyOverride: null, startCoordinate,
  reverseComplementOverride: null, anchorIntent: null });
// One fixture holds the request state and its drawing.
const stateFor = (mode) => {
  const { state, drawing } = buildCanonicalRequestState({
    session: { renderRequest: { records: [] } },
    projection: { mode, inputType: 'gb', files: {}, config: {} },
    config: { form: createDefaultForm(), adv: createDefaultAdv(mode), colors: {} },
    // The drawing has no captioned color rule, so no type color is read.
    paletteDefinitions: {}
  });
  return Object.assign(state, drawing);
};
const text = 'LOCUS       same 100 bp DNA circular\n//\nLOCUS       same 100 bp DNA circular\n//\n';
const file = { name: 'same.gb', size: text.length, type: 'text/plain', lastModified: 0, data: btoa(text) };
// The request of a fresh drawing after `edit` changed its draft.
const requestAfter = (mode, edit) => {
  const state = stateFor(mode);
  edit(state);
  const filesData = { circularSources: [{ uid: 'card', gb: file, gff: null, fasta: null }], linearSeqs: [{ uid: 'card', gb: file }] };
  return buildCanonicalRenderRequest({ state, drawing: state, filesData, comparisonPlanSnapshot: mode === 'linear'
    ? resolveLinearComparisonPlan({ plan: state.linearComparisonPlan, sequences: filesData.linearSeqs, layout: [], losatProgram: 'blastn', blastpMode: 'orthogroup' })
    : null }).renderRequest;
};

test('schema 7 canonical placement uses code-point ordering and rejects transient or invalid wire intent', () => {
  const rows = [target('z'), target('A'), target('a'), target('\u{10000}'), target('\ue000')];
  assert.deepEqual(canonicalFeaturePlacements(rows, 'linear').map((row) => row.recordKey), ['A', 'a', 'z', '\ue000', '\u{10000}']);
  for (const placement of [{ kind: 'auto' }, { kind: 'lane', side: 'above', level: 2 },
    { kind: 'lane', side: 'outward', level: 1 }, { kind: 'main', feature_track_id: 0 }]) {
    assert.throws(() => canonicalFeaturePlacements([{ ...target(), placement }], 'linear'));
  }
  // A malformed row comes only from a Session file: a typed Session-format diagnostic (R6).
  const sessionFormat = (error) => error.code === 'INPUT_INVALID' && error.context.field === 'schema';
  assert.throws(() => canonicalFeaturePlacements([target(), target()], 'linear'), sessionFormat);
  assert.throws(() => canonicalFeaturePlacements({ 'card\0feature': target() }, 'linear'), sessionFormat);
});

test('inactive rotation retains raw intent but cannot emit an invalid effective display', () => {
  const row = buildRecordDisplayRows({ scope: 'linear', sourceUid: 'card', source: {},
    records: [{ recordId: 'same', recordLength: 100, detectedTopology: 'circular' }] })[0];
  const saved = { ...draft(row, 71), topologyOverride: false };
  validateRecordDisplayDrafts([saved]);
  assert.deepEqual(requestedRecordDisplay(row, saved), { isCircular: false, startCoordinate: null });
  assert.equal(requestedRecordDisplay(row, { ...saved, topologyOverride: null }).startCoordinate, 71);
  assert.equal(requestedRecordDisplay(row, draft(row, 1)).startCoordinate, 1);
  assert.equal(requestedRecordDisplay(row, draft(row, null)).startCoordinate, null);
  assert.throws(() => requestedRecordDisplay(row, draft(row, 101)), /between 1 and 100/);
  // A duplicate draft is one fault of the reader Load repairs with (E-OD02); Save refuses it with the typed
  // Session-fields error, which replaced an unclassified plain Error (R6; R2-m8).
  assert.throws(() => validateRecordDisplayDrafts([saved, saved]), /INPUT_INVALID\/FIELDS/);
});

for (const mode of ['circular', 'linear']) {
  test(`${mode} shared writer preserves rotation placement and nondefault tolerance`, () => {
    const state = stateFor(mode);
    const sourceUid = 'card';
    const rows = buildRecordDisplayRows({ scope: mode, sourceUid, source: {},
      records: [1, 2].map(() => ({ recordId: 'same', recordLength: 100, detectedTopology: 'circular' })) });
    state.circularRecordList.value = rows.map((row, index) => ({
      ...row, uid: 'card', k: index + 1, identity: `card:${index + 1}`, selector: `#${index + 1}`, record_id: row.recordId
    }));
    state.recordDisplayDrafts = [draft(rows[0], 1), draft(rows[1], 71)];
    state.adv.feature_overlap_tolerance_bp = 2;
    const recordKey = 'card:2';
    const override = target(recordKey);
    const draftRow = { ...override };
    state.featurePlacementOverrides = { [featureIdentityKeyOf(draftRow)]: draftRow };
    const filesData = { circularSources: [{ uid: 'card', gb: file, gff: null, fasta: null }], linearSeqs: [{ uid: 'card', gb: file }] };
    const result = buildCanonicalRenderRequest({ state, drawing: state, filesData, recordDisplayRows: rows, comparisonPlanSnapshot: mode === 'linear'
      ? resolveLinearComparisonPlan({ plan: state.linearComparisonPlan, sequences: filesData.linearSeqs, layout: [], losatProgram: 'blastn', blastpMode: 'orthogroup' }) : null });
    assert.equal(result.renderRequest.schema, CANONICAL_REQUEST_SCHEMA);
    assert.deepEqual(result.renderRequest.records.map((record) => record.display.startCoordinate), [1, 71]);
    assert.deepEqual(result.renderRequest.diagramOptions.featurePlacements, [override]);
    assert.equal(new Set(result.renderRequest.records.map((record) => record.source.resourceId)).size, 1);
    if (mode === 'linear') {
      // OV-2500 (R17-41): Arrange in rows is off here, so the split members carry no row.
      assert.deepEqual(result.renderRequest.records.map((record) => record.presentation.gridRow), [null, null]);
      assert.deepEqual(result.renderRequest.records.map((record) => record.cardinality), ['exactly_one', 'exactly_one']);
    }
    const projected = projectCanonicalSessionRequest(result);
    assert.equal(projected.config.adv.feature_overlap_tolerance_bp, 2);
    assert.deepEqual(Object.values(projected.config.featurePlacementOverrides), [draftRow]);
    // An older schema carrying the current fields is not a stored form (Load
    // promotes schemas 5 to 8 before projecting).
    const old = structuredClone(result.renderRequest);
    old.schema = 6;
    assert.throws(() => projectCanonicalSessionRequest({ ...result, renderRequest: old }),
      (error) => error.code === 'INPUT_INVALID' && error.context?.reason === 'SESSION_FORMAT');
  });
}

// OV-08, R-1 (R2): a drawing's request carries only the rows of its own
// records; the drawing keeps the rows of records the request does not draw.
// The other mode's rows are the other drawing's (PR-1), so a lane of the
// other mode's side is invalid in this drawing.
test('a request carries only its records\' placement rows and the draft keeps the others', () => {
  const row = (recordKey, biologicalFeatureId, side) => ({ recordKey, biologicalFeatureId,
    placement: side ? { kind: 'lane', side, level: 1 } : { kind: 'main' } });
  const rows = [row('card', 'above', 'above'), row('card', 'main'), row('removed', 'gone', 'below')];
  const overrides = Object.fromEntries(rows.map((entry) => [featureIdentityKeyOf(entry), entry]));
  assert.equal(canonicalFeaturePlacements(overrides, 'linear').length, rows.length);
  // A draft lane is a side of its drawing's mode.
  assert.throws(() => canonicalFeaturePlacements({ ...overrides,
    [featureIdentityKeyOf(row('card', 'wrong'))]: row('card', 'wrong', 'inward') }, 'linear'),
  (error) => error.code === 'INPUT_INVALID' && error.context.field === 'schema');
  const state = stateFor('linear');
  state.featurePlacementOverrides = overrides;
  // Per-feature edits follow the same rule.
  const edit = (featureVisibility) => ({ recordKey: 'card', biologicalFeatureId: 'main',
    featureVisibility, labelVisibility: null, labelText: null, labelSourceText: null });
  state.featureOverrides = { [featureIdentityKeyOf(edit('on'))]: edit('on') };
  const filesData = { linearSeqs: [{ uid: 'card', gb: file }] };
  const { renderRequest } = buildCanonicalRenderRequest({ state, drawing: state, filesData, comparisonPlanSnapshot:
    resolveLinearComparisonPlan({ plan: state.linearComparisonPlan, sequences: filesData.linearSeqs, layout: [], losatProgram: 'blastn', blastpMode: 'orthogroup' }) });
  assert.deepEqual(renderRequest.diagramOptions.featurePlacements, [rows[0], rows[1]]);
  assert.deepEqual(renderRequest.diagramOptions.featureOverrides, [
    { recordKey: 'card', biologicalFeatureId: 'main', featureVisibility: 'on', labelVisibility: null, labelText: null }
  ]);
  assert.equal(Object.keys(state.featurePlacementOverrides).length, rows.length);
  assert.equal(Object.keys(state.featureOverrides).length, 1);
});

test('the Web names the feature of a placement row that Python reports (OV-09)', () => {
  const request = { mode: 'circular', diagramOptions: { featurePlacements: [
    { recordKey: 'record-1', biologicalFeatureId: 'b', placement: { kind: 'lane', side: 'outward', level: 1 } },
    { recordKey: 'record-1', biologicalFeatureId: 'a', placement: { kind: 'main' } }] } };
  const features = [{ record_key: 'record-1', biological_feature_id: 'b', type: 'CDS', product: 'NADH dehydrogenase subunit 1' }];
  const error = { code: 'FEATURE_PLACEMENT', context: { reason: 'SPLIT_LANES', placementIndex: 1 } };
  assert.deepEqual(nameFeaturePlacementFailure(error, request, features).context,
    { reason: 'SPLIT_LANES', placementIndex: 1, featureCaption: 'NADH dehydrogenase subunit 1' });
  for (const unnamed of [{ ...error, context: { placementIndex: 2 } }, { ...error, code: 'RENDER_FAILED' }]) {
    assert.equal(nameFeaturePlacementFailure(unnamed, request, features), unnamed);
  }
  assert.equal(nameFeaturePlacementFailure(error, request, []), error);
});

test('a Generate intent checkpoint restores the placement draft through its owner (R13)', () => {
  const lane = (recordKey, side) => ({
    recordKey, biologicalFeatureId: 'feature', placement: { kind: 'lane', side, level: 1 }
  });
  const kept = lane('record-1', 'outward');
  const key = featureIdentityKeyOf(kept);
  const checkpoint = { [key]: kept };
  const removed = lane('record-2', 'inward');
  const overrides = { [featureIdentityKeyOf(removed)]: removed };
  const edits = FEATURE_EDITS_SLICE.create({ featurePlacementOverrides: overrides }).handle;
  FEATURE_EDITS_SLICE.install(edits, { featurePlacementOverrides: checkpoint });
  assert.deepEqual(overrides, checkpoint);
  // Undo and Redo restore the same checkpoint again, so the draft holds copies.
  overrides[key].placement.side = 'inward';
  assert.equal(checkpoint[key].placement.side, 'outward');
  FEATURE_EDITS_SLICE.install(edits, { featurePlacementOverrides: {} });
  assert.deepEqual(overrides, {});
});

test('Main, resolved side, bulk Auto and history share one draft owner', async () => {
  const features = ['one', 'two'].map((id) => ({ scope: 'linear', record_key: 'card', biological_feature_id: id }));
  const overrides = {};
  const transactions = [];
  const state = { sessionOperationAvailability: () => null, mode: { value: 'linear' }, selectedResultIndex: { value: 0 }, featurePlacementOverrides: overrides,
    form: { linear_track_layout: 'middle', separate_strands: false }, adv: {},
    featureCatalog: { value: { items: [{ recordKeys: ['card'] }] } },
    trackSlotResolvedGeometry: { value: { mode: 'linear', records: [{ recordIndex: 0, resultIndex: 0,
      featurePlacementTargets: [{ kind: 'main' }, { kind: 'lane', side: 'below', level: 1 }] }] } } };
  const actions = createFeaturePlacementActions({ state: withDrawings(state), isCurrentFeature: () => true,
    getCommittedRequest: () => ({ mode: 'linear', records: [{ recordKey: 'card' }], grouping: 'single' }),
    runUndoable: async (label, fn) => { transactions.push({ label, before: structuredClone(overrides) }); fn(); } });
  assert.equal(actions.choices(features).find((choice) => choice.value === 'above').enabled, true);
  await actions.setPlacement(features, 'below');
  assert.equal(Object.keys(overrides).length, 2);
  assert.equal(transactions.length, 1);
  await actions.setPlacement(features, 'auto');
  assert.deepEqual(overrides, {});
  assert.equal(transactions.length, 2);
  assert.equal(Object.keys(transactions[1].before).length, 2);
  state.form.separate_strands = true;
  assert.throws(() => actions.setPlacement(features, 'above'), /no feature track for this placement/);
});

for (const mode of ['circular', 'linear']) {
  test(`${mode} placement admission follows draft slots and preserves artifact geometry`, () => {
    const feature = { scope: mode, record_key: 'record-1', biological_feature_id: 'feature' };
    const state = { sessionOperationAvailability: () => null, mode: { value: mode }, form: createDefaultForm(), adv: createDefaultAdv(mode),
      featurePlacementOverrides: {}, featureCatalog: { value: { items: [{ recordKeys: ['record-1'] }] } },
      trackSlotResolvedGeometry: { value: { mode, records: [] } } };
    const geometry = structuredClone(state.trackSlotResolvedGeometry.value);
    const actions = createFeaturePlacementActions({ state: withDrawings(state), getCommittedRequest: () => ({ mode }),
      isCurrentFeature: (entry) => entry === feature, runUndoable: (_label, fn) => fn() });
    const sides = mode === 'circular' ? ['outward', 'inward'] : ['above', 'below'];
    const check = (enabled) => {
      for (const side of sides) {
        assert.equal(actions.choices([feature]).find((choice) => choice.value === side).enabled, enabled);
        if (enabled) {
          actions.setPlacement([feature], side);
          assert.equal(actions.valueFor(feature), side);
        } else {
          const before = structuredClone(state.featurePlacementOverrides);
          assert.throws(() => actions.setPlacement([feature], side), /no feature track for this placement/);
          assert.deepEqual(state.featurePlacementOverrides, before);
        }
      }
      assert.deepEqual(state.trackSlotResolvedGeometry.value, geometry);
    };
    const layoutField = mode === 'circular' ? 'track_type' : 'linear_track_layout';
    for (const separate of [true, false]) {
      state.form.separate_strands = separate;
      for (const layout of mode === 'circular' ? ['middle', 'tuckin', 'spreadout'] : ['middle', 'above', 'below']) {
        state.form[layoutField] = layout;
        check(layout === 'middle' && (mode === 'circular' || !separate));
      }
    }
    // A custom slot's resolved direction takes precedence over the preset name.
    state.adv[`${mode}_track_slots_enabled`] = true;
    state.form[layoutField] = mode === 'circular' ? 'tuckin' : 'above';
    state.form.separate_strands = false;
    const slot = { id: 'features', renderer: 'features', enabled: true, side: 'overlay',
      params: mode === 'circular' ? { lane_direction: 'split' } : {} };
    state.adv[`${mode}_track_slots`] = [slot];
    state.adv[`${mode}_track_slots_axis_index`] = 0;
    check(true);
    state.form[layoutField] = 'middle';
    slot.side = mode === 'circular' ? 'inside' : 'below';
    slot.params = {};
    check(false);
    // Omitted side uses the same Axis resolution as request projection.
    delete slot.side;
    check(false);
    slot.enabled = false;
    assert.deepEqual(actions.choices([feature]).filter((entry) => entry.enabled).map((entry) => entry.value), ['auto']);
    assert.throws(() => actions.setPlacement([feature], 'main'), /no feature track for this placement/);
    assert.ok(actions.choices([{ ...feature, record_key: 'unknown' }]).every((entry) => !entry.enabled));
  });
}

// Q3 (Owner, 2026-10-04): a layout edit that would leave lane placements
// undrawable asks first. Reset is one step that applies the edit and removes
// exactly those rows; cancel records nothing (OV-09, R10, R11). The stack
// editors' edits use the same transition (tests/web/track-layout-transition.test.mjs).
test('a layout edit that drops lanes asks before it resets those placements', async () => {
  const lane = (recordKey, side) => ({ recordKey, biologicalFeatureId: 'f',
    placement: { kind: 'lane', side, level: 1 } });
  const main = (recordKey) => ({ recordKey, biologicalFeatureId: 'g', placement: { kind: 'main' } });
  // Each mode's drawing holds its own placements (PR-1).
  const circularOverrides = { outward: lane('c', 'outward'), main: main('c') };
  const linearOverrides = { above: lane('l', 'above'), main: main('l') };
  const circular = { form: { ...createDefaultForm(), track_type: 'middle' }, adv: createDefaultAdv('circular'),
    featurePlacementOverrides: circularOverrides };
  const linear = { form: { ...createDefaultForm(), linear_track_layout: 'middle', separate_strands: false },
    adv: createDefaultAdv('linear'), featurePlacementOverrides: linearOverrides };
  const state = withModeDrawings({ sessionOperationAvailability: () => null, mode: { value: 'circular' } }, { circular, linear });
  const steps = [];
  const actions = createFeaturePlacementActions({ state, getCommittedRequest: () => null, isCurrentFeature: () => true,
    runUndoable: async (label, fn) => { steps.push(label); fn(); } });
  const select = (value, label) => ({ target: { type: 'select-one', tagName: 'SELECT', value, labels: [{ textContent: ` ${label} ` }],
    selectedOptions: [{ textContent: `${value[0].toUpperCase()}${value.slice(1)}` }] } });
  const ask = (event, field) => {
    assert.equal(actions.changeLayoutSetting(event, field), false);
    return { ...actions.layoutChange };
  };

  assert.deepEqual(ask(select('spreadout', 'Track Preset'), 'track_type'),
    { open: true, count: 1, setting: 'Track Preset', value: 'Spreadout' });
  assert.equal(await actions.resolveLayoutChange('cancel'), false);
  assert.equal(actions.layoutChange.open, false);
  assert.equal(circular.form.track_type, 'middle');
  assert.deepEqual(Object.keys(circularOverrides), ['outward', 'main']);
  assert.deepEqual(steps, []);

  ask(select('tuckin', 'Track Preset'), 'track_type');
  await actions.resolveLayoutChange('reset');
  assert.equal(circular.form.track_type, 'tuckin');
  // The Main row and the other drawing's lane stay (R2).
  assert.deepEqual(Object.keys(circularOverrides), ['main']);
  assert.deepEqual(Object.keys(linearOverrides), ['above', 'main']);
  assert.deepEqual(steps, ['Change setting and reset Feature placements']);
  // With no drawable lane to lose, the edit applies now and the control's
  // History adapter records it (R11).
  actions.changeLayoutSetting(select('middle', 'Track Preset'), 'track_type');
  assert.equal(actions.layoutChange.open, false);
  assert.equal(circular.form.track_type, 'middle');
  assert.equal(steps.length, 1);

  state.mode.value = 'linear';
  const strands = { target: { type: 'checkbox', checked: true, getAttribute: () => 'Separate Strands' } };
  assert.deepEqual(ask(strands, 'separate_strands'),
    { open: true, count: 1, setting: 'Separate Strands', value: 'On' });
  // The checkbox shows the kept value while the dialog asks.
  assert.equal(strands.target.checked, false);
  await actions.resolveLayoutChange('reset');
  assert.equal(linear.form.separate_strands, true);
  assert.deepEqual(Object.keys(linearOverrides), ['main']);
  assert.equal(circular.form.separate_strands, createDefaultForm().separate_strands);
});

test('historical session 40 schema 6 promotes without Generate and preserves cardinality', async () => {
  const bytes = await readFile('tests/fixtures/sessions/test_linear_cli_sidecar_reuses0.v40-schema6.json.gz');
  const session = JSON.parse(gunzipSync(bytes));
  assert.equal(session.version, 40);
  assert.equal(session.renderRequest.schema, 6);
  const before = structuredClone(session.renderRequest);
  const current = promoteCanonicalRenderRequestToCurrent(session.renderRequest);
  assert.equal(current.schema, CANONICAL_REQUEST_SCHEMA);
  assert.deepEqual(current.records.map((record) => record.cardinality), before.records.map((record) => record.cardinality));
  assert.ok(current.records.every((record) => record.display.isCircular === null && record.display.startCoordinate === null));
  assert.deepEqual(current.diagramOptions.featurePlacements, []);
  assert.deepEqual(session.renderRequest, before);
});

// OV-826 (BA-OD112, R7): a cleared Feature overlap tolerance (the number input
// stores '') is a blank, so the request leaves the key out and Python uses its
// default, as for null; a number is sent as it is.
test('a blank Feature overlap tolerance leaves the request override out', () => {
  for (const mode of ['circular', 'linear']) {
    const overridesFor = (value) => requestAfter(mode, (state) => { state.adv.feature_overlap_tolerance_bp = value; })
      .diagramOptions.configOverrides;
    for (const blank of ['', null]) {
      assert.equal(Object.hasOwn(overridesFor(blank), 'canvas.feature_overlap_tolerance_bp'), false, `${mode} ${JSON.stringify(blank)}`);
    }
    assert.equal(overridesFor(5)['canvas.feature_overlap_tolerance_bp'], 5, mode);
  }
});

// OV-828 (BA-D30), OV-3572: a cleared Linear record gap (the number input
// stores '') or a null one is Auto, null in the request, as R7 reads a blank;
// Python then draws its default gap, narrowed in a long row. Any other value
// is the gap the user set (a negative or a non-number as 0, true as 1).
test('a blank Linear record gap projects Auto (null), and other values as set (OV-828, OV-3572)', () => {
  const gapOf = (value) => requestAfter('linear', (state) => {
    state.linearRecordLayoutEnabled.value = true;
    state.linearRecordGap.value = value;
  }).layout.recordGapPx;
  assert.deepEqual(['', null, 0, 40, -5, 'abc', true].map(gapOf), [null, null, 0, 40, 0, 0, 1]);
});

// The two causes are different: the settings as edited have no such track, or
// the feature is not in the Result, which disables every choice with Auto.
test('a placement choice says which cause disables it', () => {
  const feature = { scope: 'linear', record_key: 'record-1', biological_feature_id: 'feature' };
  const stateOf = () => ({ mode: { value: 'linear' }, form: createDefaultForm(), adv: createDefaultAdv('linear'),
    featurePlacementOverrides: {}, featureCatalog: { value: { items: [{ recordKeys: ['record-1'] }] } },
    trackSlotResolvedGeometry: { value: { mode: 'linear', records: [] } } });
  const reasons = (actions) => Object.fromEntries(actions.choices([feature]).map(({ value, enabled, reason }) => [value, enabled ? '' : reason]));
  const notInResult = 'A selected feature is not in the displayed Result.';
  const stale = createFeaturePlacementActions({ state: withDrawings(stateOf()), getCommittedRequest: () => ({ mode: 'linear' }),
    isCurrentFeature: () => false, runUndoable: (_label, fn) => fn() });
  assert.deepEqual(reasons(stale), { auto: notInResult, main: notInResult, above: notInResult, below: notInResult });
  const uncommitted = createFeaturePlacementActions({ state: withDrawings(stateOf()), getCommittedRequest: () => ({ mode: 'circular' }),
    isCurrentFeature: () => true, runUndoable: (_label, fn) => fn() });
  assert.deepEqual(reasons(uncommitted), { auto: '', main: notInResult, above: notInResult, below: notInResult });
  const state = stateOf();
  state.form.separate_strands = true;
  const noTrack = createFeaturePlacementActions({ state: withDrawings(state), getCommittedRequest: () => ({ mode: 'linear' }),
    isCurrentFeature: () => true, runUndoable: (_label, fn) => fn() });
  assert.equal(reasons(noTrack).auto, '');
  assert.equal(reasons(noTrack).above, 'The current track settings have no feature track for this placement.');
});
