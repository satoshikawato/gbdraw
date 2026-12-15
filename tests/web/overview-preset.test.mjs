// PD-OI-<PR> in docs/internal/OPTION_INTEGRITY_PRODUCT_CONTRACT.md (diagram-generation.overview-preset): the Web's
// Overview button (app/overview-preset.js) writes Overview's settings, its feature density tracks and its track stack
// into the shown drawing as one History step; a press that would change nothing records no step; a stack the user
// changed is replaced only after the receipt's dialog, whose Cancel changes nothing, as does the Cancel of the lane
// question of the feature placement transition (R10); on one circle the values leaving it puts back are Overview's.
import assert from 'node:assert/strict';
import test from 'node:test';
import { createOverviewPresetAction } from '../../gbdraw/web/js/app/overview-preset.js';
import { draftSettingsForConfigValues } from '../../gbdraw/web/js/services/session-request.js';
import { createCircularTrackSlotEditor } from '../../gbdraw/web/js/app/circular-track-slots.js';
import { createFeaturePlacementActions } from '../../gbdraw/web/js/app/feature-editor/placement-actions.js';
import { buildLegendStyleRetirement } from '../../gbdraw/web/js/app/legend/track-data-styles.js';
import { hiddenTrackLegendKeys } from '../../gbdraw/web/js/services/track-legend-rows.js';
import { createDefaultAdv } from '../../gbdraw/web/js/services/session-active-config-contract.js';
import { overviewGcSize, overviewPreset } from '../../gbdraw/web/js/mode-profiles.js';
import { withDrawings } from './helpers/drawing-state.mjs';

const RECEIPT_QUESTION = 'Overview replaces the track stack. Rows you changed are replaced; Region Annotation rows, '
  + 'Depth, similarity rings and other feature density tracks stay.';

/** A drawing of `mode` with its defaults: Use custom stack off, the stack no Session saved. */
const drawingOf = (mode, { conservationFiles = [], trackType = 'tuckin', members = {} } = {}) => withDrawings({
  mode,
  form: {
    track_type: trackType, suppress_gc: false, suppress_skew: false, show_scale: true, separate_strands: true,
    labels_mode: 'out', show_labels_linear: 'all', show_gc: false, show_skew: false, scale_style: 'bar',
    linear_ruler_on_axis: false, linear_track_layout: 'middle'
  },
  adv: createDefaultAdv(mode),
  files: { c_depth: [], c_conservation_blasts: conservationFiles, c_conservation_fastas: [] },
  circularConservation: { enabled: conservationFiles.length > 0, source: 'upload', labels: '', series: [] },
  annotationSets: [],
  linearSeqs: [],
  circularRecordList: { value: [] },
  featurePlacementOverrides: {},
  ...members
});

const snapshot = (drawing) => JSON.stringify({ form: drawing.form, adv: drawing.adv });

/**
 * The action with the real Circular stack editor and fake History, dialog and notice ports; the feature placement
 * transition applies the edit (the drawing has no lane Feature placement).
 */
const setup = (drawing, { answer = 'apply', busy = null } = {}) => {
  const steps = [];
  const asked = [];
  const notices = [];
  const circularEditor = createCircularTrackSlotEditor({ state: drawing });
  const action = createOverviewPresetAction({
    shownDrawing: () => drawing,
    busy: () => busy,
    askChoice: async (question) => { asked.push(question); return answer; },
    runUndoable: async (label, fn) => {
      const before = snapshot(drawing);
      const result = await fn();
      if (snapshot(drawing) !== before) steps.push({ label, before });
      return result;
    },
    draftSettings: draftSettingsForConfigValues,
    showNotice: (notice) => { notices.push({ text: notice.text(), items: (notice.items || []).map((item) => item()), tone: notice.tone }); },
    changeTrackLayout: (apply) => apply(), changeTrackVisibility: (change) => change(),
    rebuildCircularStack: circularEditor.resetSlotsToPreset
  });
  return { action, steps, asked, notices };
};

const SLOTS_KEY = { circular: 'circular_track_slots', linear: 'linear_track_slots' };

// A Result's Legend rows and the drawn tracks of the GC rows, as the Legend port reads them (track-legend-rows.js).
const RESULT_ROWS = ['CDS', 'GC content', 'GC skew (+)', 'GC skew (-)'];
const TRACK_ROWS = new Map(RESULT_ROWS.slice(1).map((key) => [key, { key, slotId: null, kind: key === 'GC content' ? 'content' : 'skew', nt: null }]));
const LANE_SIDE = { circular: 'outward', linear: 'above' };

/**
 * The action with the real feature placement transition and the real Legend port (`buildLegendStyleRetirement`
 * with the real hide answer, `hiddenTrackLegendKeys`), the two ports the composition root passes, over a drawing with a
 * lane Feature placement and a renamed GC skew (+) Legend row. The Legend list owner is a stand-in that lists the
 * Result's rows the draft does not hide, named by the list's rename, else by a dormant one. History records a step
 * when the draft or the Legend list changed.
 */
const laneSetup = (mode) => {
  const drawing = drawingOf(mode, { trackType: 'middle', members: {
    featurePlacementOverrides: { 'rec|CDS|1': { placement: { kind: 'lane', side: LANE_SIDE[mode], level: 1 } } },
    legendEntries: { value: RESULT_ROWS.map((key) => ({ caption: key === 'GC skew (+)' ? 'Skew plus' : key, originalCaption: key })) },
    dormantLegendEntries: { value: [] }, deletedLegendEntries: { value: [] }, legendColorOverrides: {}, legendStrokeOverrides: {},
    featureColorOverrides: {}, featureStrokeOverrides: {}, addedLegendCaptions: { value: [] }
  } });
  // A Linear feature track has lanes on both sides when it does not separate the strands.
  drawing.form.separate_strands = mode === 'circular';
  const request = { mode, diagramOptions: {} };
  const hiddenRows = () => hiddenTrackLegendKeys(TRACK_ROWS, request, drawing);
  const keyOf = (entry) => entry.originalCaption || entry.caption;
  const renameOf = (key, list) => list.find((entry) => keyOf(entry) === key && entry.caption !== key)?.caption;
  const legend = () => structuredClone({ entries: drawing.legendEntries.value, dormant: drawing.dormantLegendEntries.value });
  const retire = buildLegendStyleRetirement({
    drawing, namedCaptions: () => new Set(), hiddenRows,
    relistLegendEntries: () => {
      const hidden = new Set(hiddenRows());
      const listed = drawing.legendEntries.value;
      drawing.legendEntries.value = RESULT_ROWS.filter((key) => !hidden.has(key)).map((key) => ({
        caption: (listed.some((entry) => keyOf(entry) === key) ? renameOf(key, listed) : renameOf(key, drawing.dormantLegendEntries.value)) || key,
        originalCaption: key }));
    },
    projectLegendEntries: () => {}
  });
  const steps = [];
  const recorded = () => JSON.stringify({ draft: snapshot(drawing), legend: legend() });
  const runUndoable = async (label, fn) => {
    const before = recorded();
    const result = await fn();
    if (recorded() !== before) steps.push({ label, before });
    return result;
  };
  const state = { activeDrawing: () => drawing, featureCatalog: { value: null }, mode: { value: mode }, sessionOperationAvailability: () => null };
  const placement = createFeaturePlacementActions({ state, runUndoable, getCommittedRequest: () => null, isCurrentFeature: () => true });
  const notices = [];
  const action = createOverviewPresetAction({
    shownDrawing: () => drawing, busy: () => null, askChoice: async () => 'apply', runUndoable,
    showNotice: (notice) => notices.push(notice),
    changeTrackLayout: placement.changeTrackLayout, changeTrackVisibility: retire,
    rebuildCircularStack: createCircularTrackSlotEditor({ state: drawing }).resetSlotsToPreset,
    draftSettings: draftSettingsForConfigValues
  });
  return { drawing, action, placement, steps, notices, legend };
};
const rowIds = (drawing) => drawing.adv[SLOTS_KEY[drawing.mode]].map(({ id }) => id);
const presetTrackIds = (mode) => overviewPreset(mode).featureDensityTracks.map(({ id }) => id);

/** The settings, tracks and stack the receipt says the press writes in `mode`. */
const assertOverviewWritten = (drawing) => {
  const { mode } = drawing;
  assert.equal(drawing.adv.gc_content_mode, 'percent');
  if (mode === 'circular') {
    assert.deepEqual([drawing.form.labels_mode, drawing.form.suppress_gc, drawing.form.suppress_skew], ['none', false, true]);
  } else {
    assert.deepEqual(
      [drawing.form.show_labels_linear, drawing.form.show_gc, drawing.form.show_skew, drawing.form.scale_style,
        drawing.form.linear_ruler_on_axis, drawing.form.linear_track_layout],
      ['none', true, false, 'ruler', true, 'below']
    );
  }
  assert.deepEqual(drawing.adv.feature_density_tracks.slice(0, 2), overviewPreset(mode).featureDensityTracks);
  assert.equal(drawing.adv[`${SLOTS_KEY[mode]}_enabled`], true);
  const rows = drawing.adv[SLOTS_KEY[mode]];
  assert.equal(rows.some(({ renderer }) => renderer === 'features'), false, 'Overview draws no features row');
  const gc = rows.find(({ id }) => id === 'gc_content');
  if (mode === 'circular') assert.deepEqual(gc.width, overviewGcSize('circular'));
  else assert.equal(Number.parseFloat(String(gc.height)), overviewGcSize('linear', drawing.adv.gc_height).value);
  for (const id of presetTrackIds(mode)) {
    assert.ok(rows.some(({ renderer, params }) => renderer === 'feature_density' && params.track === id), `a row draws ${id}`);
  }
};

for (const mode of ['circular', 'linear']) {
  test(`${mode}: one press writes Overview's settings, tracks and stack as one History step; Undo's step holds them all`, async () => {
    const drawing = drawingOf(mode);
    const before = snapshot(drawing);
    const { action, steps, asked, notices } = setup(drawing);
    await action.applyOverviewPreset();
    assertOverviewWritten(drawing);
    assert.equal(asked.length, 0, 'a stack no Session saved is replaced without asking');
    assert.equal(steps.length, 1);
    assert.equal(steps[0].label, 'Apply Overview');
    assert.equal(steps[0].before, before, 'the one step restores the drawing as it was before the press');
    assert.equal(notices.length, 1);
    assert.match(notices[0].text, /Generate/);
    assert.ok(notices[0].items.length > 0, 'the notice lists what changed');
    // OV-4391: the list says what the press wrote, not a warning; the banner shows a notice with items as a warning
    // unless it is told otherwise.
    assert.equal(notices[0].tone, 'info');
  });

  test(`${mode}: a second press changes nothing, records no step and says so`, async () => {
    const drawing = drawingOf(mode);
    const { action, steps, asked, notices } = setup(drawing);
    await action.applyOverviewPreset();
    const after = snapshot(drawing);
    await action.applyOverviewPreset();
    assert.equal(snapshot(drawing), after);
    assert.equal(steps.length, 1);
    assert.equal(asked.length, 0, 'a stack that is already Overview\'s is not asked about');
    assert.equal(notices.length, 2);
    assert.deepEqual(notices[1].items, []);
  });

  test(`${mode}: tracks of Overview's ids are replaced, other tracks stay after them`, async () => {
    const drawing = drawingOf(mode);
    const [genes] = structuredClone(overviewPreset(mode).featureDensityTracks);
    const mine = { ...structuredClone(genes), id: 'mine', style: 'histogram' };
    drawing.adv.feature_density_tracks.push(mine, { ...structuredClone(genes), style: 'histogram' });
    const { action } = setup(drawing);
    await action.applyOverviewPreset();
    assert.deepEqual(drawing.adv.feature_density_tracks.map(({ id }) => id), [...presetTrackIds(mode), 'mine']);
    assert.deepEqual(drawing.adv.feature_density_tracks[0], overviewPreset(mode).featureDensityTracks[0]);
    assert.equal(drawing.adv.feature_density_tracks[2], mine, 'a kept track is the drawing\'s own');
    assert.ok(drawing.adv[SLOTS_KEY[mode]].some(({ params }) => params?.track === 'mine'), 'the kept track keeps its row');
  });

  test(`${mode}: a stack the user changed is replaced only after the receipt's dialog; its Cancel changes nothing`, async () => {
    const drawing = drawingOf(mode);
    drawing.adv[`${SLOTS_KEY[mode]}_enabled`] = true;
    // A row the user changed (a Linear stack has one row by default, so a removed second row would change nothing).
    drawing.adv[SLOTS_KEY[mode]][0].height = '30';
    drawing.adv[`${SLOTS_KEY[mode]}_axis_index`] = 1;
    const before = snapshot(drawing);
    const cancelled = setup(drawing, { answer: 'cancel' });
    await cancelled.action.applyOverviewPreset();
    assert.equal(cancelled.asked.length, 1);
    assert.equal(cancelled.asked[0].description, RECEIPT_QUESTION);
    assert.deepEqual(cancelled.asked[0].actions.map(({ id, label }) => [id, label]), [['apply', 'Apply Overview']]);
    assert.equal(cancelled.asked[0].cancelLabel, 'Cancel');
    assert.equal(snapshot(drawing), before);
    assert.equal(cancelled.steps.length, 0);
    const applied = setup(drawing);
    await applied.action.applyOverviewPreset();
    assert.equal(applied.asked.length, 1);
    assertOverviewWritten(drawing);
    assert.equal(applied.steps.length, 1);
  });

  test(`${mode}: the lane question's Cancel changes nothing, Legend list and History included`, async () => {
    const { drawing, action, placement, steps, notices, legend } = laneSetup(mode);
    const before = { draft: snapshot(drawing), legend: legend() };
    await action.applyOverviewPreset();
    assert.equal(placement.layoutChange.open, true, 'the press loses a lane Feature placement, so the transition asks');
    await placement.resolveLayoutChange('cancel');
    assert.equal(snapshot(drawing), before.draft, 'the settings and tracks go back with the stack');
    assert.deepEqual(legend(), before.legend, 'the Legend list and its dormant rows are as before the press');
    assert.deepEqual(steps.map(({ label }) => label), [], 'Cancel records no History step');
    assert.equal(notices.length, 0);
  });

  test(`${mode}: the lane question's Reset writes all of Overview as one History step`, async () => {
    const { drawing, action, placement, steps, notices, legend } = laneSetup(mode);
    const before = { draft: snapshot(drawing), legend: legend() };
    await action.applyOverviewPreset();
    await placement.resolveLayoutChange('reset');
    assertOverviewWritten(drawing);
    assert.deepEqual(drawing.featurePlacementOverrides, {}, 'Reset removes the placement that lost its lane');
    assert.equal(steps.length, 1, 'one Undo step');
    assert.equal(steps[0].before, JSON.stringify({ draft: before.draft, legend: before.legend }),
      'its Undo goes back to the drawing and Legend list before the press');
    assert.equal(notices.length, 1, 'the Reset that applies it shows what changed');
  });

  test(`${mode}: a busy session writes nothing`, async () => {
    const drawing = drawingOf(mode);
    const before = snapshot(drawing);
    const { action, steps } = setup(drawing, { busy: 'busy' });
    await action.applyOverviewPreset();
    assert.equal(snapshot(drawing), before);
    assert.equal(steps.length, 0);
  });
}

test('linear: a GC height the drawing\'s field holds is the GC content row\'s height', async () => {
  const drawing = drawingOf('linear');
  drawing.adv.gc_height = 30;
  const { action } = setup(drawing);
  await action.applyOverviewPreset();
  assertOverviewWritten(drawing);
  assert.equal(overviewGcSize('linear', 30).value, 30);
});

test('circular: on one circle, the values leaving one circle puts back become Overview\'s', async () => {
  const drawing = drawingOf('circular');
  drawing.adv.circular_record_layout = 'one_circle';
  drawing.adv.one_circle_left = { layout: 'separate', gc_content_mode: 'deviation', suppress_skew: false };
  const { action } = setup(drawing);
  await action.applyOverviewPreset();
  assertOverviewWritten(drawing);
  assert.deepEqual(drawing.adv.one_circle_left, { layout: 'separate', gc_content_mode: 'percent', suppress_skew: true });
});

test('circular: a second press over a stack with a comparison ring row changes nothing', async () => {
  const drawing = drawingOf('circular', { conservationFiles: [{ name: 'pair.tsv', size: 1, lastModified: 0 }] });
  const { action, steps, asked } = setup(drawing);
  await action.applyOverviewPreset();
  assert.ok(drawing.adv.circular_track_slots.some(({ renderer }) => renderer === 'sequence_conservation'), 'the ring row stays');
  const after = snapshot(drawing);
  await action.applyOverviewPreset();
  assert.equal(snapshot(drawing), after);
  assert.equal(steps.length, 1);
  assert.equal(asked.length, 0);
});

test('the press passes its button to the feature placement transition after the receipt\'s question too', async () => {
  const drawing = drawingOf('circular');
  drawing.adv.circular_track_slots_enabled = true;
  drawing.adv.circular_track_slots[0].width = '30';
  const button = { type: 'button' };
  // A click event names its listener's element only while it is dispatched; the question's await outlives that.
  const event = /** @type {Event} */ (/** @type {unknown} */ ({ currentTarget: button }));
  const controls = [];
  const action = createOverviewPresetAction({
    shownDrawing: () => drawing, busy: () => null, runUndoable: async (_label, fn) => fn(), showNotice: () => {},
    askChoice: async () => { /** @type {{ currentTarget: unknown }} */ (/** @type {unknown} */ (event)).currentTarget = null; return 'apply'; },
    changeTrackLayout: (apply, control) => { controls.push(control); return apply(); }, changeTrackVisibility: (change) => change(),
    rebuildCircularStack: createCircularTrackSlotEditor({ state: drawing }).resetSlotsToPreset, draftSettings: draftSettingsForConfigValues
  });
  await action.applyOverviewPreset(event);
  assert.deepEqual(controls, [button], 'the lane question names the button and returns the focus to it');
});

test('the settings mapping reads a form field as Session load does: a Linear track layout gbdraw does not draw is refused', () => {
  const adv = createDefaultAdv('linear');
  assert.equal(draftSettingsForConfigValues({ 'canvas.linear.track_layout': 'below' }, 'linear', adv).form.linear_track_layout, 'below');
  assert.throws(() => draftSettingsForConfigValues({ 'canvas.linear.track_layout': 'sideways' }, 'linear', adv),
    /Linear track layout must be one of/);
});
