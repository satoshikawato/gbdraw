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
import { restoreTrackLayout, saveTrackLayout } from '../../gbdraw/web/js/app/feature-editor/placement-actions.js';
import { createDefaultAdv } from '../../gbdraw/web/js/services/session-active-config-contract.js';
import { overviewGcSize, overviewPreset } from '../../gbdraw/web/js/mode-profiles.js';
import { withDrawings } from './helpers/drawing-state.mjs';

const RECEIPT_QUESTION = 'Overview replaces the track stack. Rows you changed are replaced; Region Annotation rows, '
  + 'Depth, similarity rings and other feature density tracks stay.';

/** A drawing of `mode` with its defaults: Use custom stack off, the stack no Session saved. */
const drawingOf = (mode, { conservationFiles = [] } = {}) => withDrawings({
  mode,
  form: {
    track_type: 'tuckin', suppress_gc: false, suppress_skew: false, show_scale: true, separate_strands: true,
    labels_mode: 'out', show_labels_linear: 'all', show_gc: false, show_skew: false, scale_style: 'bar',
    linear_ruler_on_axis: false, linear_track_layout: 'middle'
  },
  adv: createDefaultAdv(mode),
  files: { c_depth: [], c_conservation_blasts: conservationFiles, c_conservation_fastas: [] },
  circularConservation: { enabled: conservationFiles.length > 0, source: 'upload', labels: '', series: [] },
  annotationSets: [],
  linearSeqs: [],
  circularRecordList: { value: [] },
  featurePlacementOverrides: {}
});

const snapshot = (drawing) => JSON.stringify({ form: drawing.form, adv: drawing.adv });

/**
 * The action with the real Circular stack editor and fake History, dialog and notice ports. `lane`: the feature
 * placement transition asks (as when a lane Feature placement would be lost) and keeps the edit for its Reset.
 */
const setup = (drawing, { answer = 'apply', lane = false, busy = null } = {}) => {
  const steps = [];
  const asked = [];
  const notices = [];
  const transitions = [];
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
    changeTrackLayout: (apply) => {
      if (!lane) return apply();
      const saved = saveTrackLayout(drawing);
      apply();
      restoreTrackLayout(drawing, saved);
      transitions.push(apply);
      return false;
    },
    rebuildCircularStack: circularEditor.resetSlotsToPreset
  });
  return { action, steps, asked, notices, transitions };
};

const SLOTS_KEY = { circular: 'circular_track_slots', linear: 'linear_track_slots' };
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

  test(`${mode}: the lane question's Cancel changes nothing; its Reset writes all of Overview`, async () => {
    const drawing = drawingOf(mode);
    const before = snapshot(drawing);
    const { action, steps, notices, transitions } = setup(drawing, { lane: true });
    await action.applyOverviewPreset();
    assert.equal(snapshot(drawing), before, 'the settings and tracks go back with the stack');
    assert.equal(steps.length, 0);
    assert.equal(notices.length, 0);
    assert.equal(transitions.length, 1);
    transitions[0]();
    assertOverviewWritten(drawing);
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

test('linear: the GC content row takes Overview\'s share of the drawing\'s own GC height', async () => {
  const drawing = drawingOf('linear');
  drawing.adv.gc_height = 30;
  const { action } = setup(drawing);
  await action.applyOverviewPreset();
  assertOverviewWritten(drawing);
  assert.equal(overviewGcSize('linear', 30).value, 15);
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
