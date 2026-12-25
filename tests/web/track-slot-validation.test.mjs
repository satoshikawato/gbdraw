import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { cp, readFile, writeFile } from 'node:fs/promises';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import test from 'node:test';
import { withDrawings } from './helpers/drawing-state.mjs';
import { makeTempDir } from './helpers/temp-dir.cjs';

const repoRoot = process.cwd();
const tempRoot = await makeTempDir('gbdraw-track-slot-validation-');
await cp(
  join(repoRoot, 'gbdraw', 'web', 'js', 'app'),
  join(tempRoot, 'app'),
  { recursive: true }
);
await cp(
  join(repoRoot, 'gbdraw', 'web', 'js', 'utils'),
  join(tempRoot, 'utils'),
  { recursive: true }
);
// circular-track-slots.js reads the conservation-series row helpers.
await cp(
  join(repoRoot, 'gbdraw', 'web', 'js', 'services', 'conservation-series.js'),
  join(tempRoot, 'services', 'conservation-series.js')
);
// conservation-series.js reads a ring's files through the drawing inputs slice.
for (const file of ['drawing/inputs.js', 'drawing/slice-handle.js', 'history-files.js']) {
  await cp(join(repoRoot, 'gbdraw', 'web', 'js', 'services', file), join(tempRoot, 'services', file));
}
// linear-track-slots.js reads the current option values, which read the
// Linear label visibilities and the comparison settings.
for (const leaf of ['current-option-values.js', 'linear-label-visibility.js', 'losat-normalization.js']) {
  await cp(join(repoRoot, 'gbdraw', 'web', 'js', 'services', leaf), join(tempRoot, 'services', leaf));
}
await cp(
  join(repoRoot, 'gbdraw', 'web', 'js', 'contracts'),
  join(tempRoot, 'contracts'),
  { recursive: true }
);
// The slice editors and svg-serialization resolve a drawing's ID by its mode.
await cp(join(repoRoot, 'gbdraw', 'web', 'js', 'services', 'drawing-view.js'), join(tempRoot, 'services', 'drawing-view.js'));
await writeFile(join(tempRoot, 'package.json'), '{"type":"module"}', 'utf8');
// track-slot-display.js reads the generated size-class boundaries.
await cp(
  join(repoRoot, 'gbdraw', 'web', 'js', 'mode-profiles.generated.js'),
  join(tempRoot, 'mode-profiles.generated.js')
);
// The track-slot leaves the slot editors import.
// one-circle-layout.js, which says whether a drawing draws one circle, reads the mode and Web UX profiles.
for (const file of ['mode-profiles.js', 'web-ux-profile.js']) {
  await cp(join(repoRoot, 'gbdraw', 'web', 'js', file), join(tempRoot, file));
}
for (const leaf of ['depth-track-state.js', 'track-slot-display.js', 'one-circle-layout.js', 'track-slot-validation.js',
  'circular-track-slot-model.js', 'linear-track-slot-model.js', 'track-legend-rows.js',
  'feature-density-tracks.js', 'json-clone.js']) {
  await cp(
    join(repoRoot, 'gbdraw', 'web', 'js', 'services', leaf),
    join(tempRoot, 'services', leaf)
  );
}

const {
  parseOptionalPixel,
  CustomTrackPlanValidationError,
  validateTrackSlotBindingInvariants,
  assertValidCustomTrackPlan,
  stackTrackSlotsBySide,
  validateCustomTrackPlan
} = await import(
  pathToFileURL(join(tempRoot, 'services', 'track-slot-validation.js'))
);
const {
  buildLinearTrackSlotSpec,
  createLinearTrackSlotEditor
} = await import(
  pathToFileURL(join(tempRoot, 'app', 'linear-track-slots.js'))
);
const {
  buildLinearTrackSlotPayload,
  effectiveLinearSlotPlacement,
  normalizeLinearTrackSlots,
  parseLinearTrackSlotSpec
} = await import(
  pathToFileURL(join(tempRoot, 'services', 'linear-track-slot-model.js'))
);
const { buildCircularTrackSlotSpec } = await import(
  pathToFileURL(join(tempRoot, 'app', 'circular-track-slots.js'))
);
const {
  buildCircularTrackSlotPayload, circularTrackAxisIndexOf, effectiveSlotPlacement, normalizeCircularTrackSlot, parseCircularTrackSlotSpec, placeCircularTrackStack
} = await import(
  pathToFileURL(join(tempRoot, 'services', 'circular-track-slot-model.js'))
);

const feature = (id = 'features', overrides = {}) => ({
  id,
  renderer: 'features',
  enabled: true,
  side: 'overlay',
  z: 0,
  params: {},
  ...overrides
});

const depth = (id = 'depth', trackIndex = 0, overrides = {}) => ({
  id,
  renderer: 'depth',
  enabled: true,
  side: 'below',
  z: 0,
  params: { track_index: trackIndex },
  ...overrides
});

const annotation = (id = 'annotations', overrides = {}) => ({
  id,
  renderer: 'annotations',
  enabled: true,
  side: 'above',
  z: 1,
  params: { set_id: 'review', layer: 'foreground' },
  ...overrides
});

const validate = (overrides = {}) => validateCustomTrackPlan({
  mode: 'linear',
  slots: [feature()],
  axisIndex: 0,
  trackType: 'middle',
  depthTrackCount: 0,
  annotationSetIds: [],
  conservationSeries: [],
  ...overrides
});

const rowCodes = (plan, index) => (
  (plan.rowIssues.get(index) || []).map((issue) => issue.code)
);

test('returns enabled projection and rebases the draft Axis boundary', () => {
  const slots = [
    depth('above', 0, { side: 'above' }),
    depth('disabled-before-axis', 0, { enabled: false, side: 'above' }),
    feature(),
    depth('disabled-after-axis', 0, { enabled: false }),
    depth('below', 0)
  ];
  const plan = validate({
    slots,
    axisIndex: 2,
    depthTrackCount: 1
  });

  assert.deepEqual(plan.enabledSlots.map((slot) => slot.id), ['above', 'features', 'below']);
  assert.equal(plan.emittedAxisIndex, 1);
  assert.equal(plan.rowIssues.size, 0);
  assert.deepEqual(plan.globalIssues, []);
  assert.notEqual(plan.draftSlots[0], slots[0], 'validation projection must be detached');
});

test('handles all Axis boundary edge cases after disabled-row filtering', () => {
  const slots = [
    depth('a', 0, { enabled: false, side: 'above' }),
    depth('b', 0, { enabled: false, side: 'above' }),
    depth('c', 0)
  ];
  assert.equal(validate({ slots, axisIndex: 0, depthTrackCount: 1 }).emittedAxisIndex, 0);
  assert.equal(validate({ slots, axisIndex: 2, depthTrackCount: 1 }).emittedAxisIndex, 0);
  assert.equal(validate({ slots, axisIndex: 3, depthTrackCount: 1 }).emittedAxisIndex, 1);
  assert.equal(validate({
    slots: slots.map((slot) => ({ ...slot, enabled: false })),
    axisIndex: 3,
    depthTrackCount: 1
  }).emittedAxisIndex, 0);

  const invalid = validate({ slots, axisIndex: 4, depthTrackCount: 1 });
  assert.deepEqual(invalid.globalIssues.map((issue) => issue.code), ['axis_out_of_range']);
  assert.equal(invalid.emittedAxisIndex, null);
});

test('reports duplicate and empty enabled IDs without rewriting the draft', () => {
  const slots = [feature(''), depth('', 0), feature('same'), depth('same', 0)];
  const plan = validate({ slots, depthTrackCount: 1 });
  assert.ok(rowCodes(plan, 0).includes('id_required'));
  assert.ok(rowCodes(plan, 1).includes('id_required'));
  assert.ok(rowCodes(plan, 2).includes('id_duplicate'));
  assert.ok(rowCodes(plan, 3).includes('id_duplicate'));
  assert.equal(plan.draftSlots[0].id, '');
});

test('limits Linear to one enabled Features row and ignores a disabled duplicate', () => {
  const invalid = validate({ slots: [feature('a'), feature('b')] });
  assert.ok(rowCodes(invalid, 1).includes('features_multiple'));

  const valid = validate({
    slots: [feature('a'), feature('b', { enabled: false })]
  });
  assert.equal(valid.rowIssues.size, 0);
});

// TK-13 (Owner 2026-10-05: match the CLI): the Web plan does not reject a
// stack for the configured underlay types. A stack without a Features row
// draws no underlay; with two Circular Features rows Python reports
// TRACK_INVALID UNDERLAY_FEATURE_SLOTS when the record has underlay features.
test('accepts a stack without one Features row whatever underlay types are configured (TK-13)', () => {
  const ticksOnly = validate({
    mode: 'circular',
    slots: [{ id: 'ticks', renderer: 'ticks', enabled: true, side: 'inside', z: 0, params: {} }],
    axisIndex: 0
  });
  assert.deepEqual(ticksOnly.globalIssues, []);
  const twoCircular = validate({
    mode: 'circular',
    slots: [feature('a', { side: 'inside' }), feature('b', { side: 'outside' })],
    axisIndex: 1
  });
  assert.deepEqual(twoCircular.globalIssues, []);
  const depthOnly = validate({ slots: [depth('depth', 0, { side: 'below' })], axisIndex: 0, depthTrackCount: 1 });
  assert.deepEqual(depthOnly.globalIssues, []);
  // Linear draws one Features row in any case.
  const duplicate = validate({ slots: [feature('features_a'), feature('features_b')], axisIndex: 0 });
  assert.ok(rowCodes(duplicate, 1).includes('features_multiple'));
});

test('Linear editor live validation does not read the configured underlay types (TK-13)', () => {
  const state = {
    mode: 'linear', form: { linear_track_layout: 'middle', show_depth: false },
    adv: {
      linear_track_slots: [{
        id: 'space', renderer: 'spacer', enabled: true,
        side: 'below', z: 0, params: {}
      }],
      linear_track_slots_axis_index: 0,
      depth_tracks: [],
      features: ['repeat_region'],
      feature_shapes: { repeat_region: 'underlay' },
      nt: 'GC'
    },
    files: { linearSeqs: [] },
    annotationSets: []
  };
  const editor = createLinearTrackSlotEditor({ state: withDrawings(state) });
  assert.deepEqual(editor.linearTrackGlobalIssues(), []);
});

test('rejects an empty enabled Linear stack but preserves Circular axis-only drafts', () => {
  for (const slots of [
    [],
    [feature('disabled_features', { enabled: false })]
  ]) {
    const linear = validate({ slots, axisIndex: slots.length });
    assert.ok(
      linear.globalIssues.some((issue) => issue.code === 'linear_slots_empty')
    );

    const circular = validate({
      mode: 'circular',
      slots,
      axisIndex: slots.length
    });
    assert.equal(
      circular.globalIssues.some((issue) => issue.code === 'linear_slots_empty'),
      false
    );
    assert.equal(circular.globalIssues.length, 0);
  }
});

test('validates enabled Linear sides against the emitted Axis and keeps overlay exceptions', () => {
  const conflicting = validate({
    slots: [
      feature(),
      depth('wrong_side', 0, { side: 'above' })
    ],
    axisIndex: 0,
    depthTrackCount: 1
  });
  assert.ok(rowCodes(conflicting, 1).includes('axis_side_conflict'));

  const onAxisFeatures = validate({
    slots: [
      depth('above', 0, { side: 'above' }),
      feature(),
      depth('below', 0, { side: 'below' })
    ],
    axisIndex: 1,
    depthTrackCount: 1
  });
  assert.equal(onAxisFeatures.rowIssues.size, 0);

  const offAxisFeatures = validate({
    slots: [depth('below', 0), feature()],
    axisIndex: 0,
    depthTrackCount: 1
  });
  assert.ok(rowCodes(offAxisFeatures, 1).includes('axis_side_conflict'));

  const overlayAnnotation = validate({
    slots: [
      feature(),
      annotation('review_overlay', {
        side: 'overlay',
        z: 1,
        params: {
          set_id: 'review',
          anchor_slot: 'features',
          layer: 'foreground'
        }
      })
    ],
    axisIndex: 0,
    annotationSetIds: ['review']
  });
  assert.equal(overlayAnnotation.rowIssues.size, 0);

  const disabledConflict = validate({
    slots: [
      feature(),
      depth('disabled_conflict', 0, { enabled: false, side: 'above' })
    ],
    axisIndex: 0,
    depthTrackCount: 1
  });
  assert.equal(rowCodes(disabledConflict, 1).includes('axis_side_conflict'), false);
  assert.equal(disabledConflict.rowIssues.size, 0);
});

test('derives an omitted Linear side from the emitted Axis', () => {
  const sideLessDepth = depth('derived_above', 0);
  delete sideLessDepth.side;
  const plan = validate({
    slots: [sideLessDepth, feature()],
    axisIndex: 1,
    depthTrackCount: 1
  });

  assert.equal(plan.rowIssues.size, 0);
  assert.deepEqual(plan.globalIssues, []);
  assert.equal(plan.enabledSlots[0].side, 'above');
  assert.equal(buildLinearTrackSlotPayload(plan.enabledSlots[0]).side, 'above');
});

test('derives an omitted Circular feature side from lane_direction', () => {
  const plan = validate({
    mode: 'circular',
    slots: [feature('features', {
      side: null,
      params: { lane_direction: 'split' }
    })],
    axisIndex: 0
  });

  assert.equal(plan.rowIssues.size, 0);
  assert.deepEqual(plan.globalIssues, []);
  assert.equal(plan.enabledSlots[0].side, 'overlay');
});

test('validates enabled Circular sides against the emitted Axis and keeps overlay exceptions', () => {
  const circularFeature = feature('features', {
    side: 'overlay',
    params: { lane_direction: 'split' }
  });
  const circularTick = (id, overrides = {}) => ({
    id,
    renderer: 'ticks',
    enabled: true,
    side: 'inside',
    z: 0,
    params: {},
    ...overrides
  });

  const conflicting = validate({
    mode: 'circular',
    slots: [circularFeature, circularTick('wrong_side', { side: 'outside' })],
    axisIndex: 0
  });
  assert.ok(rowCodes(conflicting, 1).includes('axis_side_conflict'));

  const featureLaneConflict = validate({
    mode: 'circular',
    slots: [feature('features', {
      side: 'outside',
      params: { lane_direction: 'inside' }
    })],
    axisIndex: 1
  });
  assert.ok(rowCodes(featureLaneConflict, 0).includes('axis_side_conflict'));

  const overlayExceptions = validate({
    mode: 'circular',
    slots: [
      circularFeature,
      circularTick('axis_ticks', { side: 'overlay' }),
      annotation('review_overlay', {
        side: 'overlay',
        z: 1,
        params: {
          set_id: 'review',
          anchor_slot: 'features',
          layer: 'foreground'
        }
      })
    ],
    axisIndex: 0,
    annotationSetIds: ['review']
  });
  assert.equal(overlayExceptions.rowIssues.size, 0);

  const disabledConflict = validate({
    mode: 'circular',
    slots: [
      circularFeature,
      circularTick('disabled_conflict', { enabled: false, side: 'outside' })
    ],
    axisIndex: 0
  });
  assert.equal(rowCodes(disabledConflict, 1).includes('axis_side_conflict'), false);
  assert.equal(disabledConflict.rowIssues.size, 0);
});

test('derives omitted Circular sides while keeping Feature lanes authoritative', () => {
  const sideLessSpacer = {
    id: 'outer_gap',
    renderer: 'spacer',
    enabled: true,
    z: 0,
    params: {}
  };
  const spacerPlan = validate({
    mode: 'circular',
    slots: [sideLessSpacer],
    axisIndex: 1
  });
  assert.equal(spacerPlan.rowIssues.size, 0);
  assert.deepEqual(spacerPlan.globalIssues, []);
  assert.equal(spacerPlan.enabledSlots[0].side, 'outside');
  assert.equal(
    buildCircularTrackSlotPayload(spacerPlan.enabledSlots[0]).side,
    'outside'
  );

  const splitFeature = feature('lane_only_features', {
    params: { lane_direction: 'split' }
  });
  delete splitFeature.side;
  const featurePlan = validate({
    mode: 'circular',
    slots: [splitFeature],
    axisIndex: 0,
    trackType: 'tuckin'
  });
  assert.equal(featurePlan.rowIssues.size, 0);
  assert.deepEqual(featurePlan.globalIssues, []);
  assert.equal(featurePlan.enabledSlots[0].side, 'overlay');
  assert.equal(
    buildCircularTrackSlotPayload(featurePlan.enabledSlots[0]).side,
    'overlay'
  );
});

// Python owns the side an annotations row with no side is drawn at, in both modes; tools/generate_web_contracts.py
// writes it into AUTOMATIC_ANNOTATION_LANE_SIDES, and the slot models and the binding checks read it there, not from a
// copy. The generated values equal the literals they replace, so only the source shows a copy.
test('an omitted annotations side is the generated default side, with no Web copy', async () => {
  const { AUTOMATIC_ANNOTATION_LANE_SIDES } = await import(
    pathToFileURL(join(tempRoot, 'contracts', 'schema.generated.js'))
  );
  const { defaultSlot } = await import(pathToFileURL(join(tempRoot, 'services', 'linear-track-slot-model.js')));
  const sideLess = annotation('notes', { params: { set_id: 'review' } });
  delete sideLess.side;
  assert.equal(normalizeCircularTrackSlot(sideLess).side, AUTOMATIC_ANNOTATION_LANE_SIDES.circular);
  assert.equal(defaultSlot('annotations').side, AUTOMATIC_ANNOTATION_LANE_SIDES.linear);
  for (const leaf of ['track-slot-validation.js', 'circular-track-slot-model.js', 'linear-track-slot-model.js']) {
    const source = await readFile(join(repoRoot, 'gbdraw', 'web', 'js', 'services', leaf), 'utf8');
    assert.doesNotMatch(source, /'annotations' \? '(?:outside|above)'|side = 'outside'/, leaf);
  }
});

// The slot model reads an unset Axis index from the rows (`circularTrackAxisIndexOf`, as the Load, the editor and
// Generate read it); the checks take that index, and check no row against an Axis without one.
test('infers an omitted Circular Axis from a side-less Feature lane', () => {
  for (const { trackType, lane, expectedSide, expectedAxis } of [
    { trackType: 'spreadout', lane: 'inside', expectedSide: 'inside', expectedAxis: 0 },
    { trackType: 'tuckin', lane: 'outside', expectedSide: 'outside', expectedAxis: 1 },
    { trackType: 'spreadout', lane: 'split', expectedSide: 'overlay', expectedAxis: 0 }
  ]) {
    const laneOnlyFeature = feature(`lane_${lane}`, {
      params: { lane_direction: lane }
    });
    delete laneOnlyFeature.side;
    const plan = validate({
      mode: 'circular',
      slots: [laneOnlyFeature],
      axisIndex: circularTrackAxisIndexOf([laneOnlyFeature], null, trackType),
      trackType
    });
    assert.equal(validate({ mode: 'circular', slots: [laneOnlyFeature], axisIndex: null, trackType }).emittedAxisIndex, null);

    assert.equal(plan.rowIssues.size, 0, `${trackType} + ${lane}`);
    assert.deepEqual(plan.globalIssues, [], `${trackType} + ${lane}`);
    assert.equal(plan.emittedAxisIndex, expectedAxis, `${trackType} + ${lane}`);
    assert.equal(plan.enabledSlots[0].side, expectedSide, `${trackType} + ${lane}`);
    assert.equal(
      buildCircularTrackSlotPayload(plan.enabledSlots[0], 'GC', trackType).side,
      expectedSide,
      `${trackType} + ${lane}`
    );
  }
});

test('rejects nonpositive Circular radius and width before request serialization', () => {
  for (const geometry of [
    { radius: 0 },
    { radius: '-0.5' },
    { width: 0 },
    { width: '-2px' },
    { width: { value: 0, unit: 'px' } }
  ]) {
    const plan = validate({
      mode: 'circular',
      slots: [feature('features', { side: 'inside', ...geometry })],
      axisIndex: 0
    });
    assert.ok(
      rowCodes(plan, 0).includes('geometry_invalid'),
      JSON.stringify(geometry)
    );
  }

  const valid = validate({
    mode: 'circular',
    slots: [feature('features', {
      side: 'inside',
      radius: { value: 0.75, unit: 'factor' },
      width: '12px'
    })],
    axisIndex: 0
  });
  assert.equal(valid.rowIssues.size, 0);
});

test('validates Depth binding and allows disabling an invalid row', () => {
  const missing = validate({ slots: [depth()], depthTrackCount: 0 });
  assert.ok(rowCodes(missing, 0).includes('depth_source_missing'));

  const outOfRange = validate({ slots: [depth('depth', 2)], depthTrackCount: 1 });
  assert.ok(rowCodes(outOfRange, 0).includes('depth_track_index_range'));

  const malformed = validate({
    slots: [depth('depth', 0, { params: { track_index: 1.5 } })],
    depthTrackCount: 2
  });
  assert.ok(rowCodes(malformed, 0).includes('depth_track_index'));

  const disabled = validate({
    slots: [depth('depth', 2, { enabled: false })],
    depthTrackCount: 0
  });
  assert.equal(disabled.rowIssues.size, 0);
});

// PD-OI-083: a logical series inside the count can still lack a source; the
// row issue matches the one for a stack with no Depth series.
test('reports an enabled Depth row on a series without a source in both modes', () => {
  for (const mode of ['circular', 'linear']) {
    const label = mode === 'circular' ? 'Circular' : 'Linear';
    const side = mode === 'circular' ? 'inside' : 'below';
    const plan = validate({
      mode,
      slots: [feature(), depth('depth', 0, { side }), depth('depth_2', 1, { side })],
      depthTrackCount: 2,
      depthSourcedTrackIndexes: [1]
    });
    assert.deepEqual(rowCodes(plan, 1), ['depth_source_missing']);
    assert.deepEqual(rowCodes(plan, 2), []);
    const empty = validate({ mode, slots: [feature(), depth('depth', 0, { side })], depthTrackCount: 0 });
    assert.deepEqual(
      plan.rowIssues.get(1).map((issue) => issue.message),
      [`${label} Depth track 'depth' has no logical Depth source.`]
    );
    assert.deepEqual(
      empty.rowIssues.get(1).map((issue) => issue.message),
      plan.rowIssues.get(1).map((issue) => issue.message)
    );
  }
  const withoutInventory = validate({ slots: [feature(), depth('depth', 0)], depthTrackCount: 2 });
  assert.equal(withoutInventory.rowIssues.size, 0);
});

test('Linear editor shows the row issue after a File clear keeps the series', () => {
  const slots = [feature(), depth('depth_1', 0, { custom: 'manual' }), depth('depth_2', 1)];
  const editor = createLinearTrackSlotEditor({
    state: withDrawings({
      mode: 'linear', form: { linear_track_layout: 'middle', show_depth: true },
      adv: { linear_track_slots: slots, linear_track_slots_axis_index: 0, nt: 'GC', depth_tracks: [] },
      linearSeqs: [{ depth: [null, { name: 'b.depth.tsv' }] }],
      annotationSets: []
    })
  });
  assert.equal(editor.linearTrackSlotIssue(slots[1], 1), 'This row has no Depth source.');
  assert.equal(editor.linearTrackSlotIssue(slots[2], 2), '');
});

// D-51: the slot editor shows each issue as one sentence in the UI language,
// worded for the row it sits in; `message` stays the English that Generate throws.
test('Linear editor shows row and global issues in the UI language (D-51)', async () => {
  const { setUiLocale } = await import(pathToFileURL(join(tempRoot, 'utils', 'i18n.js')));
  const { errorText } = await import(pathToFileURL(join(tempRoot, 'utils', 'error-text.js')));
  // OV-1409: a global issue keeps its identity (its code) for the list's key.
  const shownGlobal = () => editor.linearTrackGlobalIssues().map((issue) => [issue.code, errorText(issue.parts)]);
  const spacer = (id) => ({ id, renderer: 'spacer', enabled: true, side: 'below', z: 0, params: {} });
  const slots = [feature(), spacer('gap'), spacer('gap')];
  const state = withDrawings({
    mode: 'linear', form: { linear_track_layout: 'middle', show_depth: false },
    adv: { linear_track_slots: slots, linear_track_slots_axis_index: 9, nt: 'GC', depth_tracks: [] },
    linearSeqs: [],
    annotationSets: []
  });
  const editor = createLinearTrackSlotEditor({ state });
  const plan = validate({ slots, axisIndex: 9 });
  assert.deepEqual(plan.rowIssues.get(2).map((issue) => issue.message), ["Linear track ID 'gap' is used by more than one enabled row."]);
  assert.deepEqual(plan.globalIssues.map((issue) => issue.message), ['Linear Axis boundary must be an integer from 0 to 3.']);
  assert.equal(editor.linearTrackSlotIssue(slots[2], 2), "Track ID 'gap' is used by more than one enabled row.");
  assert.deepEqual(shownGlobal(), [['axis_out_of_range', 'The Axis boundary must be an integer from 0 to 3.']]);
  await setUiLocale('ja');
  try {
    assert.equal(editor.linearTrackSlotIssue(slots[2], 2), 'トラックID「gap」が、複数の有効な行で使われています。');
    assert.deepEqual(shownGlobal(), [['axis_out_of_range', '軸の境界は0から3までの整数にしてください。']]);
  } finally {
    await setUiLocale('en');
  }
});

test('validates Annotation set inventory and advanced params', () => {
  const plan = validate({
    slots: [
      annotation('blank', { params: { set_id: '' } }),
      annotation('unknown', { params: { set_id: 'missing' } }),
      annotation('options', {
        params: {
          set_id: 'review',
          marks: ['line', 'mystery'],
          lane_gap_px: -1,
          padding_px: 'nan',
          cover_anchor: 'yes'
        }
      })
    ],
    annotationSetIds: ['review']
  });
  assert.ok(rowCodes(plan, 0).includes('annotation_set_required'));
  assert.ok(rowCodes(plan, 1).includes('annotation_set_unknown'));
  assert.ok(rowCodes(plan, 2).includes('annotation_marks'));
  assert.ok(rowCodes(plan, 2).includes('annotation_lane_gap'));
  assert.ok(rowCodes(plan, 2).includes('annotation_padding'));
  assert.ok(rowCodes(plan, 2).includes('annotation_cover_anchor'));
});

test('validates overlay anchors and does not treat Spacer, Ticks, disabled, or Annotation rows as drawable', () => {
  const anchorCases = [
    ['missing', [], 'annotation_anchor_unknown'],
    ['disabled', [feature('disabled', { enabled: false })], 'annotation_anchor_unknown'],
    ['annotation', [annotation('annotation')], 'annotation_anchor_ineligible'],
    ['ticks', [{ id: 'ticks', renderer: 'ticks', enabled: true, side: 'below', z: 0, params: {} }], 'annotation_anchor_ineligible'],
    ['spacer', [{ id: 'spacer', renderer: 'spacer', enabled: true, side: 'below', z: 0, params: {} }], 'annotation_anchor_ineligible']
  ];

  for (const [anchorId, anchors, code] of anchorCases) {
    const plan = validate({
      slots: [
        ...anchors,
        annotation('overlay', {
          side: 'overlay',
          z: 2,
          params: {
            set_id: 'review',
            anchor_slot: anchorId,
            layer: 'foreground'
          }
        })
      ],
      annotationSetIds: ['review']
    });
    assert.ok(
      rowCodes(plan, anchors.length).includes(code),
      `${anchorId} should report ${code}`
    );
  }
});

// Extend to (`to_slot`): the Web reports, before Generate, every slot list
// that Python's track-slot normalization refuses (gbdraw/tracks/parsing.py
// validate_overlay_annotation_anchors), and no other. Both the editor's row
// issues and the Generate/Save binding check are compared with Python.
const SPAN_BINDING = {
  circular: { modeLabel: 'Circular', layoutKind: 'circular',
    supportedRenderers: ['features', 'ticks', 'dinucleotide_content', 'dinucleotide_skew', 'depth', 'annotations', 'spacer'],
    supportedSides: ['inside', 'outside', 'overlay'], anchorlessRenderers: ['ticks', 'spacer'] },
  linear: { modeLabel: 'Linear', layoutKind: 'linear',
    supportedRenderers: ['features', 'dinucleotide_content', 'dinucleotide_skew', 'depth', 'annotations', 'spacer'],
    supportedSides: ['above', 'below', 'overlay'], anchorlessRenderers: ['spacer'] }
};
const spanStack = (mode, overlay) => {
  const off = mode === 'circular' ? 'inside' : 'below';
  const row = (id, renderer, params = {}, extra = {}) => ({ id, renderer, enabled: true, side: off, z: 0, params, ...extra });
  return [
    row('features', 'features', mode === 'circular' ? { lane_direction: 'split' } : {}, { side: 'overlay' }),
    row('gc', 'dinucleotide_content', { nt: 'GC' }),
    row('off', 'dinucleotide_skew', { nt: 'GC' }, { enabled: false }),
    row('space', 'spacer'),
    ...(mode === 'circular' ? [row('ticks', 'ticks')] : []),
    row('notes', 'annotations', { set_id: 'review', layer: 'foreground' }, { z: 1 }),
    row('low', 'dinucleotide_skew', { nt: 'AT' }, { z: -2 }),
    row('high', 'dinucleotide_skew', { nt: 'GC' }, { z: 2 }),
    { id: 'regions', renderer: 'annotations', enabled: true, side: 'overlay', z: -1, ...overlay,
      params: Object.fromEntries(Object.entries({ set_id: 'review', anchor_slot: 'features', layer: 'underlay', ...overlay.params })
        .filter(([, value]) => value !== undefined)) }
  ];
};
const SPAN_CASES = [
  ['valid', { params: { to_slot: 'gc' } }, []],
  ['valid in either order', { params: { anchor_slot: 'gc', to_slot: 'features' } }, []],
  ['unknown', { params: { to_slot: 'missing' } }, ['annotation_to_slot_unknown']],
  ['disabled', { params: { to_slot: 'off' } }, ['annotation_to_slot_unknown']],
  ['spacer', { params: { to_slot: 'space' } }, ['annotation_to_slot_ineligible']],
  ['annotation', { params: { to_slot: 'notes' } }, ['annotation_to_slot_ineligible']],
  ['same as anchor', { params: { to_slot: 'features' } }, ['annotation_to_slot_same']],
  ['underlay z', { params: { to_slot: 'low' } }, ['annotation_underlay_z']],
  ['foreground z', { z: 1, params: { layer: 'foreground', to_slot: 'high' } }, ['annotation_foreground_z']],
  ['ticks', { params: { to_slot: 'ticks' } }, ['annotation_to_slot_ineligible']],
  ['without overlay', { side: null, params: { anchor_slot: undefined, to_slot: 'gc' } }, ['annotation_to_slot_without_overlay']]
];
const pythonSpanFaults = (cases) => {
  const script = `
import json, sys
from gbdraw.tracks import CircularTrackSlot, LinearTrackSlot, normalize_circular_track_slots, normalize_linear_track_slots
out = []
for case in json.load(sys.stdin):
    circular = case["mode"] == "circular"
    slot_type = CircularTrackSlot if circular else LinearTrackSlot
    normalize = normalize_circular_track_slots if circular else normalize_linear_track_slots
    try:
        normalize([slot_type(**row) for row in case["slots"]])
        out.append(None)
    except ValueError as error:
        out.append(str(error))
print(json.dumps(out))
`;
  const result = spawnSync(process.env.PYTHON || 'python', ['-c', script], { input: JSON.stringify(cases), encoding: 'utf8' });
  if (result.error) throw result.error;
  assert.equal(result.status, 0, result.stderr);
  return JSON.parse(result.stdout);
};

test('Extend to (to_slot) faults are the ones Python refuses, in both modes and both Web checks', () => {
  const cases = [];
  for (const mode of ['circular', 'linear']) {
    for (const [name, overlay, codes] of SPAN_CASES) {
      if (name === 'ticks' && mode === 'linear') continue;
      const side = overlay.side === null ? { side: mode === 'circular' ? 'inside' : 'below' } : {};
      cases.push({ mode, name, codes, slots: spanStack(mode, { ...overlay, ...side }) });
    }
  }
  const python = pythonSpanFaults(cases.map(({ mode, slots }) => ({ mode, slots })));
  cases.forEach(({ mode, name, codes, slots }, index) => {
    const label = `${mode} ${name}`;
    assert.equal(python[index] === null, codes.length === 0, `${label}: Python says ${python[index]}`);
    const plan = validate({ mode, slots, axisIndex: 0, annotationSetIds: ['review'] });
    const overlayRow = slots.length - 1;
    assert.deepEqual(rowCodes(plan, overlayRow), codes, `${label}: row issues`);
    assert.deepEqual([...plan.rowIssues.keys()].filter((row) => row !== overlayRow), [], `${label}: other rows`);
    if (codes.length === 0) {
      validateTrackSlotBindingInvariants(slots, SPAN_BINDING[mode]);
    } else {
      assert.throws(() => validateTrackSlotBindingInvariants(slots, SPAN_BINDING[mode]), undefined, `${label}: binding check`);
    }
  });
});

// OV-1302: a disabled or missing slot named by an Overlay row refuses Save, Generate and
// Load with a recognized diagnostic that names the row, not a plain Error.
test('an Overlay row naming a disabled or missing slot throws a named diagnostic', () => {
  for (const mode of ['circular', 'linear']) {
    for (const [overlay, reason, field] of [
      [{ params: { to_slot: 'off' } }, 'OVERLAY_SPAN', 'to_slot'],
      [{ params: { to_slot: 'missing' } }, 'OVERLAY_SPAN', 'to_slot'],
      [{ params: { anchor_slot: 'off' } }, 'OVERLAY_ANCHOR', 'anchor_slot']
    ]) {
      const slots = spanStack(mode, overlay);
      assert.throws(() => validateTrackSlotBindingInvariants(slots, SPAN_BINDING[mode]), (error) => (
        error.code === 'TRACK_INVALID' && error.context.reason === reason
        && error.context.field === field && error.context.slotIndex === slots.length - 1
      ), `${mode} ${field}`);
    }
  }
});

// Every other throw of the same binding loop names the row too (OV-1302 channel).
test('Overlay binding faults other than a missing slot throw a named diagnostic', () => {
  const cases = [
    ['anchor required', { params: { anchor_slot: '' } }, 'OVERLAY_ANCHOR', 'anchor_slot'],
    ['off Overlay', { side: null, params: { to_slot: 'gc' } }, 'OVERLAY_SIDE', 'side'],
    ['bad layer', { params: { layer: 'middle' } }, 'LAYER', 'layer'],
    ['anchor ineligible', { params: { anchor_slot: 'space' } }, 'OVERLAY_ANCHOR', 'anchor_slot'],
    ['to_slot ineligible', { params: { to_slot: 'notes' } }, 'OVERLAY_SPAN', 'to_slot'],
    ['z order', { params: { to_slot: 'low' } }, 'DRAW_ORDER', 'z']
  ];
  for (const mode of ['circular', 'linear']) {
    for (const [name, overlay, reason, field] of cases) {
      const side = overlay.side === null ? { side: mode === 'circular' ? 'inside' : 'below' } : {};
      const slots = spanStack(mode, { ...overlay, ...side });
      assert.throws(() => validateTrackSlotBindingInvariants(slots, SPAN_BINDING[mode]), (error) => (
        error.code === 'TRACK_INVALID' && error.context.reason === reason
        && error.context.field === field && error.context.slotIndex === slots.length - 1
      ), `${mode} ${name}`);
    }
  }
});

test('Extend to (to_slot) is written to the slot text and the payload, and None writes nothing', () => {
  for (const mode of ['circular', 'linear']) {
    const spec = mode === 'linear' ? buildLinearTrackSlotSpec : buildCircularTrackSlotSpec;
    const parseSpec = mode === 'linear' ? parseLinearTrackSlotSpec : parseCircularTrackSlotSpec;
    const payload = mode === 'linear' ? buildLinearTrackSlotPayload : buildCircularTrackSlotPayload;
    const row = (toSlot) => ({ id: 'regions', renderer: 'annotations', enabled: true, side: 'overlay', z: -1,
      params: { set_id: 'review', anchor_slot: 'features', to_slot: toSlot, layer: 'underlay' } });
    const text = spec(row('gc'));
    assert.match(text, /,to_slot=gc(,|$)/, `${mode}: ${text}`);
    assert.equal(payload(parseSpec(text)).params.to_slot, 'gc', `${mode}: the text reads back`);
    assert.equal(payload(row('gc')).params.to_slot, 'gc');
    assert.equal(Object.hasOwn(payload(row('')).params, 'to_slot'), false, `${mode}: None`);
    assert.doesNotMatch(spec(row('')), /to_slot/);
  }
});

test('accepts only source-bound managed Circular conservation rows', () => {
  const unmanaged = validate({
    mode: 'circular',
    slots: [{
      id: 'comparison',
      renderer: 'sequence_conservation',
      enabled: true,
      side: 'inside',
      z: 0,
      params: { source_index: 0, series_key: 'source-a' }
    }],
    axisIndex: 0,
    conservationSeries: [{ sourceKey: 'source-a', sourceIndex: 0 }]
  });
  assert.ok(rowCodes(unmanaged, 0).includes('conservation_unmanaged'));

  const missing = validate({
    mode: 'circular',
    slots: [{
      id: 'comparison',
      renderer: 'sequence_conservation',
      enabled: true,
      side: 'inside',
      z: 0,
      params: {
        managed: 'circular_conservation',
        source_index: 2,
        series_key: 'missing'
      }
    }],
    axisIndex: 0,
    conservationSeries: [{ sourceKey: 'source-a', sourceIndex: 0 }]
  });
  assert.ok(rowCodes(missing, 0).includes('conservation_source_missing'));

  const mismatchedBinding = validate({
    mode: 'circular',
    slots: [{
      id: 'comparison',
      renderer: 'sequence_conservation',
      enabled: true,
      side: 'inside',
      z: 0,
      params: {
        managed: 'circular_conservation',
        source_index: 1,
        series_key: 'source-a'
      }
    }],
    axisIndex: 0,
    conservationSeries: [
      { sourceKey: 'source-a', sourceIndex: 0, orderIndex: 0 },
      { sourceKey: 'source-b', sourceIndex: 1, orderIndex: 1 }
    ]
  });
  assert.ok(rowCodes(mismatchedBinding, 0).includes('conservation_source_missing'));

  const valid = validate({
    mode: 'circular',
    slots: [{
      id: 'comparison',
      renderer: 'sequence_conservation',
      enabled: true,
      side: 'inside',
      z: 0,
      params: {
        managed: 'circular_conservation',
        source_index: 0,
        series_key: 'source-a'
      }
    }],
    axisIndex: 0,
    conservationSeries: [{ sourceKey: 'source-a', sourceIndex: 0 }]
  });
  assert.equal(valid.rowIssues.size, 0);
});

test('reports renderer-specific params invalidated by a renderer change', () => {
  const plan = validate({
    mode: 'circular',
    slots: [
      {
        id: 'changed',
        renderer: 'ticks',
        enabled: true,
        side: 'inside',
        z: 0,
        params: { anchor_slot: 'features', axis: true }
      },
      {
        id: 'changed_skew',
        renderer: 'spacer',
        enabled: true,
        side: 'inside',
        z: 0,
        params: { nt: 'GC', positive_color: '#112233' }
      }
    ],
    axisIndex: 0
  });
  assert.ok(rowCodes(plan, 0).includes('ticks_obsolete_param'));
  assert.ok(rowCodes(plan, 0).includes('renderer_param_mismatch'));
  assert.ok(rowCodes(plan, 1).includes('renderer_param_mismatch'));
});

test('throws the typed summary only at an explicit boundary', () => {
  const plan = validate({ slots: [depth()], depthTrackCount: 0 });
  assert.throws(
    () => assertValidCustomTrackPlan(plan),
    (error) => (
      error instanceof CustomTrackPlanValidationError &&
      error.issues.some((issue) => issue.field === 'params.track_index') &&
      /Depth/.test(error.message)
    )
  );
});

const pixelCorpus = JSON.parse(await readFile(join(repoRoot, 'tests/fixtures/pixel-track-inputs.json'), 'utf8'));
for (const [index, entry] of pixelCorpus.entries()) {
  for (const [mode, field, allowZero] of [
    ['linear', 'height', false], ['linear', 'spacing', true],
    ['circular', 'inner_gap_px', true], ['circular', 'outer_gap_px', true]
  ]) {
    test(`shared pixel corpus ${index}: ${mode} ${field} raw/draft/payload/text parity`, () => {
      const value = entry.numberToken ? Number(entry.numberToken) : entry.value;
      const expected = entry[allowZero ? 'gap' : 'height'];
      const slot = { id: 'gc', renderer: 'dinucleotide_content', side: mode === 'linear' ? 'below' : 'inside', enabled: true, params: {}, z: 0, [field]: value };
      const normalize = mode === 'linear' ? row => normalizeLinearTrackSlots([row])[0] : row => normalizeCircularTrackSlot(row);
      const payload = mode === 'linear' ? buildLinearTrackSlotPayload : buildCircularTrackSlotPayload;
      const spec = mode === 'linear' ? buildLinearTrackSlotSpec : buildCircularTrackSlotSpec;
      const parseSpec = mode === 'linear' ? parseLinearTrackSlotSpec : parseCircularTrackSlotSpec;
      const plan = validate({ mode, slots: [slot], axisIndex: 0 });
      const normalized = normalize(slot);
      const normalizedPlan = validate({ mode, slots: [normalized], axisIndex: 0 });
      if (expected === 'invalid') {
        const error = new RegExp(`${field} must be ${allowZero ? 'nonnegative' : 'positive'} finite`);
        assert.throws(() => parseOptionalPixel(value, field, { allowZero }), error);
        assert.ok(plan.rowIssues.get(0)?.some(issue => issue.code === 'geometry_invalid'));
        assert.ok(normalizedPlan.rowIssues.get(0)?.some(issue => issue.code === 'geometry_invalid'));
        assert.deepEqual(normalized[field], value, 'invalid draft must survive normalization');
        assert.throws(() => payload(normalized), error);
        assert.throws(() => spec(normalized), error);
      } else {
        assert.equal(parseOptionalPixel(value, field, { allowZero }), expected);
        assert.equal(plan.rowIssues.size, 0);
        assert.equal(normalizedPlan.rowIssues.size, 0);
        const outputField = field === 'inner_gap_px' ? 'innerGapPx' : field === 'outer_gap_px' ? 'outerGapPx' : field;
        const canonicalValue = expected === null ? null : mode === 'linear' ? { value: expected, unit: 'px' } : expected;
        assert.deepEqual(payload(normalized)[outputField], canonicalValue);
        assert.deepEqual(payload(parseSpec(spec(normalized)))[outputField], canonicalValue);
      }
      if (typeof value === 'string') {
        const text = `gc:dinucleotide_content@side=${slot.side},${field}=${value}`;
        if (expected === 'invalid') assert.throws(() => parseSpec(text));
        else assert.deepEqual(payload(parseSpec(text)), payload(normalized));
      }
    });
  }
}

test('omitted pixel fields remain auto and disabled valid drafts retain geometry', () => {
  assert.equal(parseOptionalPixel(undefined, 'height', { allowZero: false }), null);
  const linear = normalizeLinearTrackSlots([{ ...feature(), enabled: false, height: '10PX', spacing: '0px' }])[0];
  const circular = normalizeCircularTrackSlot({ ...feature(), side: 'inside', enabled: false, inner_gap_px: '10PX', outer_gap_px: '0px' });
  assert.deepEqual(buildLinearTrackSlotPayload(linear).height, { value: 10, unit: 'px' });
  assert.equal(buildCircularTrackSlotPayload(circular).innerGapPx, 10);
  assert.equal(buildCircularTrackSlotPayload(circular).enabled, false);
});

test('invalid depth height remains editable without overwriting its last valid config', () => {
  const slot = depth('depth', 0, { height: '10px' });
  const state = { mode: 'linear', form: { linear_track_layout: 'middle' }, adv: { linear_track_slots: [slot], depth_tracks: [{ height: 10 }] }, files: { linearSeqs: [] }, annotationSets: [] };
  const editor = createLinearTrackSlotEditor({ state: withDrawings(state) });
  editor.setLinearTrackSlotHeight(slot, 'px');
  assert.equal(slot.height, 'px');
  assert.equal(editor.linearTrackSlotHeightValue(slot), 'px');
  assert.equal(state.adv.depth_tracks[0].height, 10);
  assert.throws(() => buildLinearTrackSlotPayload(slot), /height must be positive finite/);
  editor.setLinearTrackSlotHeight(slot, '1e1PX');
  assert.equal(state.adv.depth_tracks[0].height, 10);
  assert.deepEqual(buildLinearTrackSlotPayload(slot).height, { value: 10, unit: 'px' });
});

// OV-3079, OV-3155: a request without an Axis index draws each row on its own side (a set's row without a side
// outside or above, as Python reads it), in the stack's order on each side; the Web stack places the rows of the outer
// side before the Axis.
test('a stack without an Axis index places each row on its own side in both modes (OV-3079, OV-3155)', () => {
  const row = (id, renderer, side = null, params = {}) => ({ id, renderer, enabled: true, side, z: 0, params });
  const ids = ({ slots, axisIndex }) => ({ axisIndex, ids: slots.map((slot) => slot.id) });
  const circular = (slots, preset) => ids(stackTrackSlotsBySide(slots, (slot) => effectiveSlotPlacement(slot, preset), 'outside'));
  // `features:features regions:annotations@set_id=regions ticks:ticks out:content@side=outside`
  assert.deepEqual(circular([
    row('features', 'features'), row('regions', 'annotations', null, { set_id: 'regions' }), row('ticks', 'ticks'),
    row('out', 'dinucleotide_content', 'outside')
  ], 'tuckin'), { axisIndex: 2, ids: ['regions', 'out', 'features', 'ticks'] });
  // A stack whose sides already follow its order keeps it, with the index Load inferred before.
  assert.deepEqual(circular([row('features', 'features'), row('gc', 'dinucleotide_content'), row('skew', 'dinucleotide_skew')], 'tuckin'),
    { axisIndex: 0, ids: ['features', 'gc', 'skew'] });
  assert.deepEqual(circular([row('features', 'features'), row('gc', 'dinucleotide_content')], 'spreadout'),
    { axisIndex: 1, ids: ['features', 'gc'] });
  // The row on the Axis follows the rows outside. Region labels keep off the labels of the slots before theirs,
  // so an Overlay set row stays before an Annotations row written after it.
  assert.deepEqual(circular([
    row('gc', 'dinucleotide_content'), row('hl', 'annotations', 'overlay', { set_id: 'r', anchor_slot: 'features' }),
    row('features', 'features'), row('regions', 'annotations', 'outside', { set_id: 'r' })
  ], 'middle'), { axisIndex: 2, ids: ['hl', 'regions', 'features', 'gc'] });
  // A stack whose sides follow its order, Overlay set rows included, comes back unchanged.
  const highlight = row('hl', 'annotations', 'overlay', { set_id: 'r', anchor_slot: 'features' });
  assert.deepEqual(circular([highlight, row('features', 'features'), row('gc', 'dinucleotide_content')], 'middle'),
    { axisIndex: 1, ids: ['hl', 'features', 'gc'] });
  assert.deepEqual(circular([row('features', 'features'), row('gc', 'dinucleotide_content'), highlight], 'tuckin'),
    { axisIndex: 0, ids: ['features', 'gc', 'hl'] });
  assert.deepEqual(circular([row('regions', 'annotations', null, { set_id: 'r' }), highlight, row('features', 'features')], 'tuckin'),
    { axisIndex: 2, ids: ['regions', 'hl', 'features'] });
  // Python paints an overlay on its layer's side of every row of its z (`slots_in_paint_order`), so of the paint only
  // the overlays' own order is left; region labels read the order of Annotations rows, so an overlay also
  // keeps its order against the other Annotations rows (OV-3184, OV-3185).
  const overlay = (id, z = 1, toSlot = null) => ({
    ...row(id, 'annotations', 'overlay', { set_id: id, anchor_slot: 'features', ...(toSlot ? { to_slot: toSlot } : {}) }), z
  });
  const gc = (z) => ({ ...row('gc', 'dinucleotide_content'), z });
  const outer = (z) => ({ ...row('r', 'annotations', 'outside', { set_id: 'r' }), z });
  assert.deepEqual(circular([row('features', 'features'), overlay('a'), gc(0), outer(0), overlay('b')], 'tuckin'),
    { axisIndex: 2, ids: ['a', 'r', 'features', 'gc', 'b'] });
  // `a` spans features to `sk` and covers `gc` of its z: it still paints over `gc` from before `r`.
  assert.deepEqual(circular([row('features', 'features'), gc(1), overlay('a', 1, 'sk'), outer(1), row('sk', 'dinucleotide_skew')], 'tuckin'),
    { axisIndex: 2, ids: ['a', 'r', 'features', 'gc', 'sk'] });
  // A span over the Axis that covers rows of its z on both sides (`y` inside before it, `x` outside after it).
  const content = (id, side, z) => ({ ...row(id, 'dinucleotide_content', side), z });
  assert.deepEqual(circular([row('features', 'features'), content('y', null, 1),
    { ...row('a', 'annotations', 'overlay', { set_id: 'a', anchor_slot: 'oc', to_slot: 't' }), z: 1 },
    content('oc', 'outside', 0), content('x', 'outside', 1), content('t', null, 0)], 'tuckin'),
  { axisIndex: 3, ids: ['a', 'oc', 'x', 'features', 'y', 't'] });
  // Overlays keep their order, and both stay before `r`, written after them.
  assert.deepEqual(circular([row('features', 'features'), overlay('a'), gc(1), overlay('b'), outer(1)], 'tuckin'),
    { axisIndex: 3, ids: ['a', 'b', 'r', 'features', 'gc'] });
  // Linear, read as a request is (`parseLinearTrackSlotSpec`): a features row without a side draws below.
  const linear = (specs) => ids(stackTrackSlotsBySide(specs.map((spec) => parseLinearTrackSlotSpec(spec)), effectiveLinearSlotPlacement, 'above'));
  assert.deepEqual(linear(['features:features', 'regions:annotations@set_id=regions', 'gc:content', 'up:skew@side=above']),
    { axisIndex: 2, ids: ['regions', 'up', 'features', 'gc'] });
  assert.deepEqual(linear(['gc:content', 'features:features@side=overlay', 'regions:annotations@set_id=r,side=above']),
    { axisIndex: 1, ids: ['regions', 'features', 'gc'] });
  // An Annotations row written before an overlay stays before it (`b` below, then the span `a`).
  assert.deepEqual(linear(['features:features', 'b:annotations@set_id=b,side=below,z=1',
    'a:annotations@set_id=a,side=overlay,anchor_slot=features,to_slot=sk,z=1', 'up:skew@side=above', 'sk:skew@side=below']),
  { axisIndex: 1, ids: ['up', 'features', 'b', 'a', 'sk'] });
});

// OV-1263: Generate stores the Axis index the rows' sides were set from, so an Overlay
// Annotations row neither moves the Axis under the other rows nor leaves a row between it and
// the split Features row in conflict with the index.
test('Generate places a Circular stack and keeps the Axis index its sides follow (OV-1263)', () => {
  const annotations = (anchor) => ({
    id: 'annotations', renderer: 'annotations', enabled: true, side: 'overlay', z: 1, params: { set_id: 'r', anchor_slot: anchor }
  });
  const row = (id, renderer, side = 'inside', params = {}) => ({ id, renderer, enabled: true, side, z: 0, params });
  for (const [label, slots, expectedAxis] of [
    ['an Overlay Annotations row above a row and the split Features row', [
      annotations('features'), row('gc_content', 'dinucleotide_content'),
      row('features', 'features', 'overlay', { lane_direction: 'split' }), row('gc_skew', 'dinucleotide_skew')
    ], 0],
    ['an Overlay Annotations row after rows inside the Axis', [
      row('features', 'features', 'inside', { lane_direction: 'inside' }), row('gc_content', 'dinucleotide_content'),
      row('gc_skew', 'dinucleotide_skew'), annotations('gc_skew')
    ], 0]
  ]) {
    const placed = placeCircularTrackStack(slots, 'GC', 'tuckin', 0);
    assert.equal(placed.axisIndex, expectedAxis, label);
    const plan = validateCustomTrackPlan({
      mode: 'circular', slots: placed.slots, axisIndex: placed.axisIndex, trackType: 'tuckin',
      depthTrackCount: 0, annotationSetIds: ['r'], conservationSeries: []
    });
    const codes = [...plan.rowIssues.values()].flat().map((issue) => issue.code);
    assert.deepEqual(codes.filter((code) => code === 'axis_side_conflict'), [], label);
  }
});
