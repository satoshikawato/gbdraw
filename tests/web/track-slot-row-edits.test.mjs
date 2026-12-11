// Custom stack row edits through the Circular and Linear editors (TK-04,
// TK-07, TK-09, TK-10, GX-01): a renderer change keeps only the params the new
// renderer accepts, an invalid Depth track index is not replaced silently,
// Hide GC Skew reaches only the GC rows, Reset follows the loaded Depth
// series, and Duplicate is unavailable while a Session operation runs.
import assert from 'node:assert/strict';
import { cp, readFile, writeFile } from 'node:fs/promises';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import test from 'node:test';
import { withDrawings } from './helpers/drawing-state.mjs';
import { loadPageVue } from './helpers/vue-runtime.mjs';
import { makeTempDir } from './helpers/temp-dir.cjs';

const repoRoot = process.cwd();
const tempRoot = await makeTempDir('gbdraw-track-slot-row-edits-');
for (const directory of ['app', 'utils', 'contracts']) {
  await cp(join(repoRoot, 'gbdraw', 'web', 'js', directory), join(tempRoot, directory), { recursive: true });
}
// The slice editors and svg-serialization resolve a drawing's ID by its mode.
await cp(join(repoRoot, 'gbdraw', 'web', 'js', 'services', 'drawing-view.js'), join(tempRoot, 'services', 'drawing-view.js'));
await writeFile(join(tempRoot, 'package.json'), '{"type":"module"}', 'utf8');
// track-slot-display.js reads the generated size-class boundaries.
await cp(join(repoRoot, 'gbdraw', 'web', 'js', 'mode-profiles.generated.js'), join(tempRoot, 'mode-profiles.generated.js'));
// The services the slot editors import.
// one-circle-layout.js, which says whether a drawing draws one circle, reads the mode and Web UX profiles.
for (const file of ['mode-profiles.js', 'web-ux-profile.js']) {
  await cp(join(repoRoot, 'gbdraw', 'web', 'js', file), join(tempRoot, file));
}
for (const leaf of ['conservation-series.js', 'current-option-values.js', 'depth-track-state.js', 'linear-label-visibility.js', 'losat-normalization.js',
  'track-slot-display.js', 'one-circle-layout.js', 'track-slot-validation.js', 'circular-track-slot-model.js', 'linear-track-slot-model.js', 'track-legend-rows.js',
  'feature-density-tracks.js', 'json-clone.js']) {
  await cp(join(repoRoot, 'gbdraw', 'web', 'js', 'services', leaf), join(tempRoot, 'services', leaf));
}
// conservation-series.js reads a ring's files through the drawing inputs slice.
for (const file of ['drawing/inputs.js', 'drawing/slice-handle.js', 'history-files.js']) {
  await cp(join(repoRoot, 'gbdraw', 'web', 'js', 'services', file), join(tempRoot, 'services', file));
}

const { createCircularTrackSlotEditor } = await import(pathToFileURL(join(tempRoot, 'app', 'circular-track-slots.js')));
const { createLinearTrackSlotEditor } = await import(pathToFileURL(join(tempRoot, 'app', 'linear-track-slots.js')));
const { paramsKeptOnRendererChange } = await import(pathToFileURL(join(tempRoot, 'services', 'track-slot-validation.js')));
const { askTrackSourceRemoval, askingAnnotationTrackAdd, askingTrackRowRemoval, askingTrackRowSwitch } = await import(pathToFileURL(join(tempRoot, 'app', 'track-slot-edits.js')));
const { depthSeriesRemovalLoss, depthSourceLoss, dropInvalidManagedDepthSlots, isDefaultManagedDepthSlot, reconcileManagedDepthSlots } = await import(pathToFileURL(join(tempRoot, 'services', 'depth-track-state.js')));
const { applyLinearTrackOrderPlacements, normalizeLinearTrackSlots, placeLinearStackForGenerate, resolveLinearTrackAxisIndex } = await import(pathToFileURL(join(tempRoot, 'services', 'linear-track-slot-model.js')));
const { placeCircularStackForGenerate, placeCircularTrackStack } = await import(pathToFileURL(join(tempRoot, 'services', 'circular-track-slot-model.js')));
const { createDefaultAdv } = await import('../../gbdraw/web/js/services/session-active-config-contract.js');

const depthFile = { name: 'a.depth.tsv', size: 1, lastModified: 1 };

const circularState = (slots, { showDepth = false, depthFiles = [] } = {}) => withDrawings({
  mode: 'circular',
  form: { track_type: 'tuckin', show_depth: showDepth, suppress_gc: false, suppress_skew: false, show_scale: true, separate_strands: true },
  adv: {
    circular_track_slots_enabled: true,
    circular_track_slots_axis_index: 1,
    circular_track_slots: structuredClone(slots),
    nt: 'GC',
    features: ['CDS'],
    feature_shapes: { CDS: 'arrow' },
    depth_tracks: [],
    feature_density_tracks: [],
    feature_width_circular: null,
    depth_width_circular: null,
    gc_content_width_circular: null,
    gc_content_radius_circular: null,
    gc_skew_width_circular: null,
    gc_skew_radius_circular: null
  },
  files: { c_depth: depthFiles, c_conservation_blasts: [], c_conservation_fastas: [] },
  circularConservation: { enabled: false, source: 'upload', labels: '', series: [] },
  annotationSets: [],
  circularRecordList: { value: [] }
});

const linearState = (slots, { showDepth = false, depthFiles = [] } = {}) => withDrawings({
  mode: 'linear', form: { linear_track_layout: 'middle', show_depth: showDepth, show_gc: true, show_skew: true },
  adv: {
    nt: 'GC',
    linear_track_slots_enabled: true,
    linear_track_slots_axis_index: 0,
    linear_track_slots: structuredClone(slots),
    depth_tracks: [],
    feature_density_tracks: [],
    depth_height: null,
    gc_height: null
  },
  linearSeqs: [{ depth: depthFiles }],
  annotationSets: []
});

const circularRow = (id, renderer, params = {}, side = 'inside') => ({ id, renderer, enabled: true, side, z: 0, params });
const linearRow = (id, renderer, params = {}, side = 'below') => ({ id, renderer, enabled: true, side, height: '', spacing: '', z: 0, params });

const MODES = {
  circular: (slots, options, askChoice = async () => 'hide') => {
    const state = circularState(slots, options);
    const editor = createCircularTrackSlotEditor({ state, askChoice });
    return {
      state,
      editor,
      slots: () => state.adv.circular_track_slots,
      setRenderer: (slot, renderer) => editor.updateCircularTrackSlotRenderer(slot, renderer),
      issue: (index) => editor.circularTrackSlotIssue(state.adv.circular_track_slots[index], index),
      reset: () => editor.resetCircularTrackSlotsFromSimpleControls(),
      turnOn: (enabled) => editor.setCircularTrackSlotsEnabled(enabled),
      axisRowId: () => state.adv.circular_track_slots[state.adv.circular_track_slots_axis_index]?.id,
      canDuplicate: (slot) => editor.canDuplicateCircularTrackSlot(slot),
      duplicate: (index) => editor.duplicateCircularTrackSlot(index),
      setPlacement: (slot, placement) => editor.updateCircularTrackSlotPlacement(slot, placement),
      setOverlayParam: (slot, key, value) => editor.setCircularOverlayAnnotationParam(slot, key, value),
      // The composition root's switch: it asks before turning off a row other rows reach.
      setEnabled: askingTrackRowSwitch({ askChoice, runUndoable: (_label, fn) => fn(), busy: () => null,
        rows: () => state.adv.circular_track_slots, mode: 'circular' }, editor.setCircularTrackSlotEnabled),
      offAxis: 'outside',
      referenceOptions: (slot, key) => editor.circularAnnotationAnchorOptions(slot, key).map((option) => option.id),
      referenceKnown: (slot, key) => editor.circularAnnotationAnchorIsKnown(slot, key)
    };
  },
  linear: (slots, options, askChoice = async () => 'hide') => {
    const state = linearState(slots, options);
    const editor = createLinearTrackSlotEditor({ state });
    return {
      state,
      editor,
      slots: () => state.adv.linear_track_slots,
      setRenderer: (slot, renderer) => editor.updateLinearTrackSlotRenderer(slot, renderer),
      issue: (index) => editor.linearTrackSlotIssue(state.adv.linear_track_slots[index], index),
      reset: () => editor.resetLinearTrackSlotsFromSimpleControls(),
      turnOn: (enabled) => editor.setLinearTrackSlotsEnabled(enabled),
      axisRowId: () => state.adv.linear_track_slots[state.adv.linear_track_slots_axis_index]?.id,
      canDuplicate: (slot) => editor.canDuplicateLinearTrackSlot(slot),
      duplicate: (index) => editor.duplicateLinearTrackSlot(index),
      setPlacement: (slot, placement) => editor.updateLinearTrackSlotPlacement(slot, placement),
      setOverlayParam: (slot, key, value) => editor.setLinearOverlayAnnotationParam(slot, key, value),
      setEnabled: askingTrackRowSwitch({ askChoice, runUndoable: (_label, fn) => fn(), busy: () => null,
        rows: () => state.adv.linear_track_slots, mode: 'linear' }, editor.setLinearTrackSlotEnabled),
      offAxis: 'above',
      referenceOptions: (slot, key) => editor.linearAnnotationAnchorOptions(slot, key).map((option) => option.id),
      referenceKnown: (slot, key) => editor.linearAnnotationAnchorIsKnown(slot, key)
    };
  }
};

const ROWS = {
  circular: () => [
    circularRow('features', 'features', { lane_direction: 'outside' }, 'outside'),
    circularRow('ticks', 'ticks', { tick_label_layout: 'label_out_tick_in' }),
    circularRow('gc_skew', 'dinucleotide_skew', { nt: 'GC', positive_color: '#ff0000' })
  ],
  linear: () => [
    linearRow('features', 'features', {}, 'overlay'),
    linearRow('gc_skew', 'dinucleotide_skew', { nt: 'GC', positive_color: '#ff0000' })
  ]
};

for (const [mode, create] of Object.entries(MODES)) {
  // TK-04: the params of the previous renderer made the row invalid, also
  // after switching back.
  test(`${mode}: a renderer change keeps only the params the new renderer accepts`, () => {
    const editor = create(ROWS[mode](), { depthFiles: [depthFile] });
    const index = editor.slots().findIndex((slot) => slot.id === 'gc_skew');
    const slot = editor.slots()[index];

    editor.setRenderer(slot, 'depth');
    // Circular leaves an unset index (series 0); Linear writes 0.
    assert.equal(editor.slots()[index].params.track_index ?? 0, 0);
    assert.deepEqual(Object.keys(editor.slots()[index].params).filter((key) => key !== 'track_index'), []);
    assert.equal(editor.issue(index), '');

    // A Depth row's legend label is its series title (syncDepthSlotLabels).
    editor.slots()[index].params.legend_label = 'hmmt_depth_a';
    editor.setRenderer(editor.slots()[index], 'dinucleotide_content');
    assert.deepEqual({ ...editor.slots()[index].params }, { nt: 'GC' });
    assert.equal(editor.issue(index), '');

    editor.slots()[index].params.nt = 'AT';
    editor.setRenderer(editor.slots()[index], 'dinucleotide_skew');
    assert.deepEqual({ ...editor.slots()[index].params }, { nt: 'AT' }, 'nt belongs to both dinucleotide renderers');
    assert.equal(editor.issue(index), '');
  });

  // OV-1186 (LP-D70 b): a comparison-ring row's label, color and fileName
  // describe its ring, as a legend_label names its track; a renderer change
  // drops them with the ring's other keys.
  test(`${mode}: a renderer change drops the ring keys of a comparison row`, () => {
    const ring = {
      managed: 'circular_conservation', series_key: 'k1', source_index: '0', track_index: '1',
      label: 'Query A', color: '#ff0000', fileName: 'a.fa', legend_label: 'Ring A'
    };
    const renderers = mode === 'circular'
      ? ['spacer', 'features', 'depth', 'dinucleotide_content', 'dinucleotide_skew', 'ticks', 'annotations']
      : ['spacer', 'features', 'depth', 'dinucleotide_content', 'dinucleotide_skew', 'annotations'];
    for (const renderer of renderers) {
      const kept = paramsKeptOnRendererChange(ring, renderer);
      assert.deepEqual(['label', 'color', 'fileName', 'legend_label'].filter((key) => Object.hasOwn(kept, key)), [], renderer);
    }
  });

  // PR 2 of the underlay span (LP-D17, LP-D65): Extend to offers the slots the
  // anchor select offers except the anchor itself (SAME-REJECT, LP-D21), and
  // to_slot leaves the row with Overlay and with the annotations renderer.
  test(`${mode}: Extend to offers the anchor's slots without the anchor and is cleared off Overlay`, () => {
    const overlayRow = { ...(mode === 'circular' ? circularRow : linearRow)('regions', 'annotations',
      { set_id: 'review', anchor_slot: 'features', to_slot: 'gc_skew', layer: 'underlay' }, 'overlay'), z: -1 };
    const editor = create([...ROWS[mode](), overlayRow]);
    const regions = () => editor.slots().find((slot) => slot.id === 'regions');
    assert.deepEqual(editor.referenceOptions(regions()), ['features', 'gc_skew']);
    assert.deepEqual(editor.referenceOptions(regions(), 'to_slot'), ['gc_skew']);
    assert.equal(editor.referenceKnown(regions(), 'to_slot'), true);
    regions().params.to_slot = 'features';
    assert.equal(editor.referenceKnown(regions(), 'to_slot'), false, 'the anchor is not a valid Extend to slot');
    regions().params.to_slot = 'gc_skew';
    editor.setPlacement(regions(), editor.offAxis);
    assert.equal(Object.hasOwn(regions().params, 'to_slot'), false);
    assert.equal(Object.hasOwn(regions().params, 'anchor_slot'), false);
    editor.setPlacement(regions(), 'overlay');
    regions().params.to_slot = 'gc_skew';
    editor.setRenderer(regions(), 'spacer');
    assert.equal(Object.hasOwn(regions().params, 'to_slot'), false);
  });
  // OV-1297 (LP-D91): the GUI has no z control, so Placement Overlay, Layer,
  // the anchor and Extend to give an Overlay annotation row the z its layer
  // needs: one below the lowest (Underlay) or one above the highest
  // (Foreground) z of the slots it names; a z that already meets it is kept.
  test(`${mode}: Overlay annotation edits give the row the z its layer needs`, () => {
    const make = mode === 'circular' ? circularRow : linearRow;
    const rows = ROWS[mode]();
    rows.find((slot) => slot.id === 'gc_skew').z = -2;
    const editor = create([...rows, make('regions', 'annotations', { set_id: 'review', layer: 'foreground' }, mode === 'circular' ? 'outside' : 'above')]);
    editor.state.annotationSets.push({ id: 'review', name: 'review', annotations: [] });
    const index = () => editor.slots().findIndex((slot) => slot.id === 'regions');
    const regions = () => editor.slots()[index()];

    editor.setPlacement(regions(), 'overlay');
    editor.setOverlayParam(regions(), 'anchor_slot', 'features');
    assert.deepEqual([regions().params.layer, regions().z], ['foreground', 1]);
    assert.equal(editor.issue(index()), '', 'Overlay / Foreground draws above its anchor');

    editor.setOverlayParam(regions(), 'layer', 'underlay');
    assert.equal(regions().z, -1);
    assert.equal(editor.issue(index()), '', 'Overlay / Underlay draws below its anchor');

    editor.setOverlayParam(regions(), 'to_slot', 'gc_skew');
    assert.equal(regions().z, -3, 'below the lowest of the anchor and the Extend to slot');
    assert.equal(editor.issue(index()), '');

    editor.setOverlayParam(regions(), 'layer', 'foreground');
    assert.equal(regions().z, 1, 'above the highest of the anchor and the Extend to slot');
    assert.equal(editor.issue(index()), '');

    regions().z = 5;
    editor.setOverlayParam(regions(), 'to_slot', '');
    assert.equal(Object.hasOwn(regions().params, 'to_slot'), false, 'None leaves to_slot unset');
    assert.equal(regions().z, 5, 'a z that meets the layer rule is kept');
  });

  // OV-1297: Placement Overlay alone binds the only anchor offered and gives
  // the row its z, so the row is valid before any other edit.
  test(`${mode}: Placement Overlay with one offered anchor leaves a valid row`, () => {
    const make = mode === 'circular' ? circularRow : linearRow;
    const rows = ROWS[mode]().filter((slot) => slot.id !== 'gc_skew');
    const editor = create([...rows, make('regions', 'annotations', { set_id: 'review', layer: 'foreground' }, mode === 'circular' ? 'outside' : 'above')]);
    editor.state.annotationSets.push({ id: 'review', name: 'review', annotations: [] });
    const index = () => editor.slots().findIndex((slot) => slot.id === 'regions');
    const regions = () => editor.slots()[index()];

    editor.setPlacement(regions(), 'overlay');
    assert.deepEqual([regions().params.anchor_slot, regions().z], ['features', 1]);
    assert.equal(editor.issue(index()), '');
  });

  // OV-1297 review F1: a disabled anchor still counts, so a Layer change made
  // while it is off leaves a row that is valid once it is on again.
  test(`${mode}: a Layer change while the anchor is disabled keeps the row valid when it is enabled again`, () => {
    const make = mode === 'circular' ? circularRow : linearRow;
    const editor = create([...ROWS[mode](), make('regions', 'annotations', { set_id: 'review', layer: 'foreground' }, mode === 'circular' ? 'outside' : 'above')]);
    editor.state.annotationSets.push({ id: 'review', name: 'review', annotations: [] });
    const index = () => editor.slots().findIndex((slot) => slot.id === 'regions');
    const regions = () => editor.slots()[index()];
    const gcSkew = () => editor.slots().find((slot) => slot.id === 'gc_skew');

    editor.setPlacement(regions(), 'overlay');
    editor.setOverlayParam(regions(), 'anchor_slot', 'gc_skew');
    assert.equal(regions().z, 1);
    editor.setEnabled(gcSkew(), false);
    editor.setOverlayParam(regions(), 'layer', 'underlay');
    assert.equal(regions().z, -1);
    editor.setEnabled(gcSkew(), true);
    assert.equal(gcSkew().enabled, true);
    assert.equal(editor.issue(index()), '');
  });

  // GX-01: Duplicate uses the availability term of the other row controls.
  test(`${mode}: Duplicate is unavailable while a Session operation runs`, () => {
    const editor = create(ROWS[mode]());
    const slot = editor.slots().find((candidate) => candidate.id === 'gc_skew');
    assert.equal(editor.canDuplicate(slot), true);
    editor.state.sessionOperationAvailability = () => ({ code: 'SESSION_BUSY' });
    assert.equal(editor.canDuplicate(slot), false);
  });

  // OV-1099 (Owner decision 2026-10-18): both modes name a copy from the source
  // row's own ID, without one trailing number, and the first unused number from
  // 2, so a copy of a copy is numbered on, not suffixed again.
  test(`${mode}: Duplicate names the copy from the source row's ID with the next unused number`, () => {
    const editor = create(ROWS[mode]());
    const ids = () => editor.slots().map((slot) => slot.id);
    editor.duplicate(ids().indexOf('gc_skew'));
    assert.deepEqual(ids().slice(-2), ['gc_skew', 'gc_skew_2']);
    editor.duplicate(ids().indexOf('gc_skew_2'));
    assert.deepEqual(ids().slice(-3), ['gc_skew', 'gc_skew_2', 'gc_skew_3']);
    const copy = editor.slots().at(-1);
    assert.equal(copy.params.positive_color, '#ff0000', 'the copy keeps the source params');
  });

  test(`${mode}: Duplicate of a row with its own ID keeps that ID as the base`, () => {
    const rows = ROWS[mode]();
    rows.at(-1).id = 'my_skew';
    const editor = create(rows);
    const ids = () => editor.slots().map((slot) => slot.id);
    editor.duplicate(ids().indexOf('my_skew'));
    assert.deepEqual(ids().slice(-2), ['my_skew', 'my_skew_2']);
    editor.duplicate(ids().indexOf('my_skew'));
    assert.deepEqual(ids().slice(-3), ['my_skew', 'my_skew_3', 'my_skew_2'], 'a second copy of the source takes the next free number');
    editor.duplicate(ids().indexOf('my_skew_2'));
    assert.deepEqual(ids().slice(-4), ['my_skew', 'my_skew_3', 'my_skew_2', 'my_skew_4'], 'a copy of a copy is numbered on');
  });

  test(`${mode}: a copy never takes the bare base ID, even when it is free`, () => {
    const rows = ROWS[mode]();
    rows.at(-1).id = 'my_skew_2';
    const editor = create(rows);
    const ids = () => editor.slots().map((slot) => slot.id);
    editor.duplicate(ids().indexOf('my_skew_2'));
    assert.deepEqual(ids().slice(-2), ['my_skew_2', 'my_skew_3']);
  });

  // TK-10: Reset rebuilds from the loaded Depth series; Show Depth is not an
  // input (docs/REFERENCE/web-app.md, Custom Track Slots).
  test(`${mode}: Reset keeps one Depth row per loaded series while Show Depth is off`, () => {
    for (const showDepth of [false, true]) {
      const editor = create(ROWS[mode](), { showDepth, depthFiles: [depthFile] });
      editor.reset();
      const depthRows = editor.slots().filter((slot) => slot.renderer === 'depth');
      assert.deepEqual(depthRows.map((slot) => slot.params.track_index ?? 0), [0], `Show Depth ${showDepth}`);
    }
    const withoutDepth = create(ROWS[mode](), { showDepth: false, depthFiles: [] });
    withoutDepth.reset();
    assert.equal(withoutDepth.slots().some((slot) => slot.renderer === 'depth'), false);
  });

  // OV-3007 option A (Owner D-35, 2026-11-09): the stack that Use custom stack
  // turns on, and Reset, hold the rows Python's automatic placement draws for
  // the Region Annotation sets (`prepare_annotation_track_slots` without a
  // stack), so turning the stack on does not change the figure. A sequence
  // search's set gets no row (PD-OI-117), nor does a set without annotations.
  test(`${mode}: turning the stack on and Reset give each Region Annotation set its automatic rows`, () => {
    const regionSets = () => [
      { id: 'islands', annotations: [{ mark: 'band' }, { mark: 'highlight' }, { mark: 'band' }] },
      { id: 'tint', annotations: [{ mark: 'highlight' }] },
      { id: 'Search 1', keepHighlightOverlay: true, annotations: [{ mark: 'highlight' }] },
      { id: 'empty', annotations: [] }
    ];
    const laneSide = mode === 'circular' ? 'outside' : 'above';
    // The editor writes the defaults of Python's slot parser (overflow, show_labels, layer) into the row.
    const defaults = { overflow: 'error', show_labels: true };
    const overlay = (id, setId) => ({ id, side: 'overlay', z: -1, params: {
      set_id: setId, marks: ['highlight'], anchor_slot: 'features', layer: 'underlay', cover_anchor: true, padding_px: 0, ...defaults
    } });
    const expected = [
      { id: 'annotations_1', side: laneSide, z: 0, params: { set_id: 'islands', marks: ['band'], layer: 'foreground', ...defaults } },
      overlay('annotations_1_highlight', 'islands'),
      overlay('annotations_2', 'tint')
    ];
    const annotationRows = (editor) => editor.slots().filter((slot) => slot.renderer === 'annotations')
      .map(({ id, side, z, params }) => ({ id, side, z, params }));

    const editor = create(ROWS[mode]());
    editor.state.annotationSets = regionSets();
    const axisRow = editor.axisRowId();
    editor.turnOn(false);
    editor.turnOn(true);
    assert.deepEqual(annotationRows(editor), expected, 'turned on');
    assert.deepEqual(editor.slots().slice(0, 3).map((slot) => slot.id), expected.map((row) => row.id));
    assert.equal(editor.axisRowId(), axisRow, 'the Axis stays on its row');

    // A set the stack names, also in a row turned off, gets no other row.
    editor.slots()[0].enabled = false;
    editor.turnOn(false);
    editor.turnOn(true);
    assert.deepEqual(annotationRows(editor), expected, 'turned on again');
    assert.equal(editor.slots()[0].enabled, false);

    const reset = create(ROWS[mode]());
    reset.state.annotationSets = regionSets();
    reset.reset();
    assert.deepEqual(annotationRows(reset), expected, 'Reset');
    assert.deepEqual(reset.slots().slice(0, 3).map((slot) => slot.id), expected.map((row) => row.id));
  });
}

// OV-3153 (Owner D-60 of 2026-11-10): Add track with the Annotations renderer
// gives the new row the first set no row names (an Overlay row and a row turned
// off name theirs too), by set id; when every set has a row it asks what the
// row draws, and the choice is one History step; Cancel adds nothing.
for (const mode of ['circular', 'linear']) {
  const make = mode === 'circular' ? circularRow : linearRow;
  const laneSide = mode === 'circular' ? 'outside' : 'above';
  const twoSets = () => [{ id: 'regions', name: 'Plastome regions', annotations: [{ mark: 'bracket' }] }, { id: 'tint', name: 'Tint', annotations: [{ mark: 'highlight' }] }];
  /** The editor with the root's asking Add track, a recorded question, and recorded History steps. */
  const asking = (rows, sets, answer = 'cancel') => {
    const asked = [];
    const steps = [];
    const askChoice = async (request) => { asked.push(request); return typeof answer === 'function' ? answer(request) : answer; };
    const editor = MODES[mode](rows, {}, askChoice);
    editor.state.annotationSets = sets;
    const add = mode === 'circular' ? editor.editor.addCircularTrackSlot : editor.editor.addLinearTrackSlot;
    const addTrack = askingAnnotationTrackAdd({ askChoice, runUndoable: (label, fn) => { steps.push(label); return fn(); }, busy: () => null,
      rows: editor.slots, mode, annotationSets: () => editor.state.annotationSets }, add);
    const annotationRows = () => editor.slots().filter((slot) => slot.renderer === 'annotations').map((slot) => [slot.id, slot.params.set_id]);
    return { ...editor, asked, steps, addTrack, annotationRows };
  };

  test(`${mode}: Add track Annotations binds the first set no row names, without asking`, async () => {
    const editor = asking([...ROWS[mode](), make('annotations_1', 'annotations', { set_id: 'regions' }, laneSide)], twoSets());
    await editor.addTrack('annotations');
    assert.equal(editor.asked.length, 0);
    assert.deepEqual(editor.annotationRows().map(([, setId]) => setId).sort(), ['regions', 'tint']);

    // An Overlay row names its set, and so does a row turned off.
    const overlay = asking([...ROWS[mode](), make('annotations_1', 'annotations', { set_id: 'regions', anchor_slot: 'features', layer: 'underlay' }, 'overlay')], twoSets());
    overlay.slots().find((slot) => slot.id === 'annotations_1').enabled = false;
    await overlay.addTrack('annotations');
    assert.equal(overlay.asked.length, 0);
    assert.deepEqual(overlay.annotationRows().map(([, setId]) => setId).sort(), ['regions', 'tint']);
  });

  test(`${mode}: Add track Annotations asks when every set has a row; each choice is one History step and Cancel adds nothing`, async () => {
    const rows = () => [...ROWS[mode](), make('annotations_1', 'annotations', { set_id: 'regions' }, laneSide),
      make('annotations_2', 'annotations', { set_id: 'tint', anchor_slot: 'features', layer: 'underlay' }, 'overlay')];
    const cancel = asking(rows(), twoSets(), 'cancel');
    const before = structuredClone(cancel.slots());
    assert.equal(await cancel.addTrack('annotations'), false);
    assert.deepEqual(cancel.slots(), before, 'Cancel adds nothing');
    assert.deepEqual(cancel.steps, [], 'Cancel records no History step');
    const [request] = cancel.asked;
    const rowNumber = (id) => before.findIndex((slot) => slot.id === id) + 1;
    assert.equal(request.title, 'Every annotation set already has a row');
    assert.equal(request.description, `Track row ${rowNumber('annotations_1')} (annotations_1) draws regions. `
      + `Track row ${rowNumber('annotations_2')} (annotations_2) draws tint. Choose what the new Annotations row draws.`);
    assert.deepEqual(request.actions.map(({ id, label, detail }) => [id, label, detail]), [
      ['again:regions', 'Draw regions again', 'A second row draws regions; the figure shows it twice.'],
      ['again:tint', 'Draw tint again', 'A second row draws tint; the figure shows it twice.'],
      ['unset', 'Add a row without a set', 'Choose the set later in the new row.']
    ]);

    const again = asking(rows(), twoSets(), 'again:tint');
    await again.addTrack('annotations');
    assert.deepEqual(again.steps, ['Add track']);
    assert.deepEqual(again.annotationRows().map(([, setId]) => setId).sort(), ['regions', 'tint', 'tint']);

    const unset = asking(rows(), twoSets(), 'unset');
    await unset.addTrack('annotations');
    assert.deepEqual(unset.steps, ['Add track']);
    const added = unset.slots().findIndex((slot) => slot.renderer === 'annotations' && slot.params.set_id === '');
    assert.notEqual(added, -1);
    assert.match(unset.issue(added), /This row needs an annotation set\./);

    // An answer to sets or a stack that changed while the dialog was open adds nothing.
    const stale = asking(rows(), twoSets(), () => { stale.state.annotationSets.push({ id: 'late', annotations: [] }); return 'again:regions'; });
    assert.equal(await stale.addTrack('annotations'), false);
    assert.deepEqual(stale.steps, []);
    const moved = asking(rows(), twoSets(), () => { moved.slots().push(make('spacer_x', 'spacer', {}, laneSide)); return 'again:regions'; });
    const rowCount = moved.slots().length;
    assert.equal(await moved.addTrack('annotations'), false);
    assert.equal(moved.slots().length, rowCount + 1, 'only the row added meanwhile');
    assert.deepEqual(moved.steps, []);
    // Another renderer never asks.
    const other = asking(rows(), twoSets());
    await other.addTrack('spacer');
    assert.equal(other.asked.length, 0);
  });

  // A row turned off names its set (it draws it once turned on), and every
  // sentence of the question stays true: it says the row is off and claims no
  // second drawing of a set whose rows are all off.
  test(`${mode}: the question names a turned-off row as off and claims no second drawing of its set`, async () => {
    const editor = asking([...ROWS[mode](), make('annotations_1', 'annotations', { set_id: 'regions' }, laneSide),
      make('annotations_2', 'annotations', { set_id: 'tint' }, laneSide)], twoSets());
    editor.slots().find((slot) => slot.id === 'annotations_1').enabled = false;
    await editor.addTrack('annotations');
    const [request] = editor.asked;
    const number = (id) => editor.slots().findIndex((slot) => slot.id === id) + 1;
    assert.equal(request.description, `Track row ${number('annotations_1')} (annotations_1) names regions but is turned off. `
      + `Track row ${number('annotations_2')} (annotations_2) draws tint. Choose what the new Annotations row draws.`);
    assert.deepEqual(request.actions.map(({ id, detail }) => [id, detail]), [
      ['again:regions', 'A second row draws regions.'],
      ['again:tint', 'A second row draws tint; the figure shows it twice.'],
      ['unset', 'Choose the set later in the new row.']
    ]);
  });

  // A row whose set was removed (removeAnnotationSet leaves the row) draws
  // nothing: the question describes only the rows of the current sets.
  test(`${mode}: the question describes no row whose set no longer exists`, async () => {
    const editor = asking([...ROWS[mode](), make('annotations_1', 'annotations', { set_id: 'regions' }, laneSide),
      make('annotations_2', 'annotations', { set_id: 'removed_set' }, laneSide)], [twoSets()[0]]);
    await editor.addTrack('annotations');
    const [request] = editor.asked;
    const number = editor.slots().findIndex((slot) => slot.id === 'annotations_1') + 1;
    assert.equal(request.description, `Track row ${number} (annotations_1) draws regions. Choose what the new Annotations row draws.`);
    assert.deepEqual(request.actions.map(({ id }) => id), ['again:regions', 'unset']);
  });

  // A sequence search's set (PD-OI-117) with no row is a set without a row:
  // the new row draws it, which is how it leaves its automatic overlay.
  test(`${mode}: Add track Annotations gives a sequence search's set without a row to the new row, without asking`, async () => {
    const sets = [twoSets()[0], { id: 'search_hits', annotations: [{ mark: 'highlight' }], keepHighlightOverlay: true }];
    const editor = asking([...ROWS[mode](), make('annotations_1', 'annotations', { set_id: 'regions' }, laneSide)], sets);
    await editor.addTrack('annotations');
    assert.equal(editor.asked.length, 0);
    assert.deepEqual(editor.annotationRows().map(([, setId]) => setId).sort(), ['regions', 'search_hits']);
  });

  test(`${mode}: a row whose renderer becomes Annotations takes the first set no other row names, or none`, () => {
    const editor = asking([...ROWS[mode](), make('annotations_1', 'annotations', { set_id: 'regions' }, laneSide)], twoSets());
    const gcSkew = () => editor.slots().find((slot) => slot.id === 'gc_skew');
    editor.setRenderer(gcSkew(), 'annotations');
    assert.equal(gcSkew().params.set_id, 'tint');
    const full = asking([...ROWS[mode](), make('annotations_1', 'annotations', { set_id: 'regions' }, laneSide),
      make('annotations_2', 'annotations', { set_id: 'tint' }, laneSide)], twoSets());
    const skew = () => full.slots().find((slot) => slot.id === 'gc_skew');
    full.setRenderer(skew(), 'annotations');
    assert.equal(skew().params.set_id, '', 'no set is drawn twice without a choice');
  });
}

test('circular: Reset to preset keeps the Depth row while Show Depth is off', () => {
  const editor = MODES.circular(ROWS.circular(), { showDepth: false, depthFiles: [depthFile] });
  editor.editor.resetCircularTrackSlotsToPreset('middle');
  assert.equal(editor.slots().filter((slot) => slot.renderer === 'depth').length, 1);
});

test('circular: putting the features on the Axis keeps an Overlay Annotations row on them as it is', () => {
  // The tint row Use custom stack gives a set of highlights is listed just above the features it covers.
  const tint = circularRow('annotations_2', 'annotations', { set_id: 'tint', marks: ['highlight'], anchor_slot: 'features',
    layer: 'underlay', cover_anchor: true, padding_px: 0 }, 'overlay');
  tint.z = -1;
  const { state, editor, slots } = MODES.circular([
    circularRow('annotations_1', 'annotations', { set_id: 'regions', marks: ['line'] }, 'outside'),
    tint,
    circularRow('features', 'features'),
    circularRow('gc_content', 'dinucleotide_content')
  ]);
  state.adv.circular_track_slots_axis_index = 2;
  state.annotationSets = [{ id: 'regions', annotations: [{ mark: 'line' }] }, { id: 'tint', annotations: [{ mark: 'highlight' }] }];
  editor.updateCircularTrackFeatureLane(slots().find((slot) => slot.id === 'features'), 'split');
  const byId = Object.fromEntries(slots().map((slot) => [slot.id, slot]));
  assert.equal(byId.features.side, 'overlay');
  assert.equal(byId.features.params.lane_direction, 'split');
  assert.equal(byId.annotations_2.side, 'overlay');
  assert.equal(byId.annotations_2.params.anchor_slot, 'features');
  assert.equal(byId.annotations_1.side, 'outside');
  assert.equal(slots()[state.adv.circular_track_slots_axis_index].id, 'features');
  assert.deepEqual(slots().map((slot, index) => editor.circularTrackSlotIssue(slot, index)).filter(Boolean), []);
  // The editor marks one row as the Axis: the features, not the Overlay row on them.
  assert.deepEqual(editor.circularTrackStackEntries().filter((entry) => entry.kind !== 'slot' || entry.onAxis)
    .map((entry) => entry.slot?.id ?? entry.kind), ['features']);
});

test('circular: a renderer change back to Ticks leaves a valid Ticks row', () => {
  const editor = MODES.circular(ROWS.circular());
  const index = editor.slots().findIndex((slot) => slot.id === 'ticks');
  editor.setRenderer(editor.slots()[index], 'dinucleotide_content');
  assert.deepEqual({ ...editor.slots()[index].params }, { nt: 'GC' });
  assert.equal(editor.issue(index), '');
  editor.setRenderer(editor.slots()[index], 'ticks');
  assert.equal(editor.slots()[index].params.nt, undefined);
  assert.equal(editor.issue(index), '');
});

// TK-09: Hide GC Skew draws no GC skew in the simple path; in the custom stack
// it disables only the rows of the drawing's dinucleotide.
test('circular: Hide GC Skew disables only the GC skew rows and names them in the right number', async () => {
  // The app's choice dialog asks; the stub records the question and hides.
  const questions = [];
  const editor = MODES.circular([
    ...ROWS.circular(),
    circularRow('gc_skew_2', 'dinucleotide_skew', { nt: 'AT' })
  ], undefined, async (request) => { questions.push(request); return 'hide'; });
  await editor.editor.setCircularSkewSuppressed(true);
  const rows = Object.fromEntries(editor.slots().map((slot) => [slot.id, slot.enabled]));
  assert.equal(rows.gc_skew, false);
  assert.equal(rows.gc_skew_2, true, 'the AT skew row stays enabled');
  assert.equal(editor.editor.circularTrackSlotSuppressMessage(editor.slots().find((slot) => slot.id === 'gc_skew_2')), '');
  assert.equal(questions.length, 1);
  assert.equal(questions[0].title, 'Hide GC skew?');
  assert.match(questions[0].description, /has 1 GC skew track\. Hiding GC skew turns that track off\./);
  assert.deepEqual(questions[0].actions.map((action) => action.label), ['Hide GC skew']);

  await editor.editor.setCircularSkewSuppressed(false);
  assert.equal(editor.slots().every((slot) => slot.enabled), true);

  editor.editor.duplicateCircularTrackSlot(editor.slots().findIndex((slot) => slot.id === 'gc_skew'));
  await editor.editor.setCircularSkewSuppressed(true);
  assert.match(questions[1].description, /has 2 GC skew tracks\. Hiding GC skew turns those tracks off\./);

  // Keep leaves the setting and the rows unchanged.
  const kept = MODES.circular(ROWS.circular(), undefined, async () => 'cancel');
  assert.equal(await kept.editor.setCircularSkewSuppressed(true), false);
  assert.equal(kept.state.form.suppress_skew, false);
  assert.equal(kept.slots().every((slot) => slot.enabled), true);
});

// The question is asked before any History step (app-setup.js gives the editor
// History's `runUndoable` and the app's one choice prompt): the chosen hide is
// one step recorded at the answer, and Keep records none. A hide chosen while
// another action is still running applies at once as its own step, and what
// that action writes afterwards is a step under its name (OV-460).
test('circular: a hide that asks is one History step recorded at the answer, also while another action runs', async () => {
  const { createChoicePrompt } = await import(pathToFileURL(join(tempRoot, 'app', 'app-messages.js')));
  const { createHistoryManager } = await import('../../gbdraw/web/js/services/history.js');
  const state = Object.assign(circularState(ROWS.circular()), { loaded: 0 });
  const { ask, resolve } = createChoicePrompt({ reactive: (value) => value });
  const history = createHistoryManager({
    buildIntent: () => structuredClone({ hide: state.form.suppress_skew, slots: state.adv.circular_track_slots, loaded: state.loaded }),
    applyIntent: (intent) => {
      state.form.suppress_skew = intent.hide;
      state.adv.circular_track_slots.splice(0, Infinity, ...structuredClone(intent.slots));
      state.loaded = intent.loaded;
    },
    buildCheckpoint: () => ({}), applyCheckpoint: () => {}
  });
  const editor = createCircularTrackSlotEditor({ state, askChoice: ask, runUndoable: history.runUndoable });
  const read = () => [state.form.suppress_skew, state.adv.circular_track_slots.find((slot) => slot.id === 'gc_skew').enabled, state.loaded];
  const steps = () => [history.getUndoCount(), history.stackEntries('undo').at(-1)?.label];
  const tick = () => new Promise((settle) => setImmediate(settle));
  await history.initializeIntentBaseline();
  /** @param {string} choice */
  const hide = async (choice) => {
    const asked = editor.setCircularSkewSuppressed(true);
    await tick();
    assert.deepEqual(read().slice(0, 2), [false, true], 'nothing is written before the answer');
    resolve(choice);
    return asked;
  };

  const asking = editor.setCircularSkewSuppressed(true);
  await tick();
  assert.equal(history.mutationPending(), false, 'no step is open while the question is asked');
  resolve('cancel');
  assert.equal(await asking, false);
  assert.deepEqual([read(), history.getUndoCount()], [[false, true, 0], 0]);

  await hide('hide');
  assert.deepEqual([read(), steps()], [[true, false, 0], [1, 'Hide GC Skew']]);
  await history.undo();
  assert.deepEqual(read(), [false, true, 0]);
  await history.redo();
  assert.deepEqual(read(), [true, false, 0]);
  await history.undo();

  let release;
  const held = new Promise((settle) => { release = settle; });
  const load = history.runUndoable('Load label edits', async () => { await held; state.loaded = 1; });
  await tick();
  await hide('hide');
  assert.deepEqual([read(), steps(), history.mutationPending()], [[true, false, 0], [1, 'Hide GC Skew'], false]);
  release();
  await load;
  assert.deepEqual([read(), steps()], [[true, false, 1], [2, 'Load label edits']]);
  await history.undo();
  await history.undo();
  assert.deepEqual(read(), [false, true, 0]);
  await history.redo();
  await history.redo();
  assert.deepEqual(read(), [true, false, 1]);
});

// TK-07: `1.5` or `-1` became track index 1 without a message.
test('circular: an invalid Depth track index stays visible with a field error and the row keeps its index', async () => {
  const Vue = loadPageVue();
  globalThis.window = { Vue };
  const { reactive, nextTick } = Vue;
  const { DepthTrackIndexInput } = await import(pathToFileURL(join(tempRoot, 'app', 'circular-track-slots', 'track-index-input.js')));
  const props = reactive({ modelValue: 1, slotId: 'depth_2', controlId: 'slot-track-index', helpId: 'help-index', disabled: false });
  const emissions = [];
  const field = DepthTrackIndexInput.setup(props, { emit: (event, value) => {
    emissions.push(value);
    props.modelValue = value;
  } });

  for (const entry of ['1.5', '-1', '']) {
    field.commit(entry);
    assert.equal(field.text.value, entry);
    assert.equal(field.error.value, 'Enter a whole number of 0 or more. The row keeps track index 1.');
    assert.equal(field.describedBy.value, 'help-index slot-track-index-error');
  }
  assert.deepEqual(emissions, [], 'the row keeps its last valid index');

  field.commit('2');
  assert.deepEqual(emissions, [2]);
  assert.equal(field.text.value, '2');
  assert.equal(field.error.value, '');
  assert.equal(field.describedBy.value, 'help-index');

  field.commit('-1');
  props.modelValue = 0; // Undo restores another index and drops the rejected entry.
  await nextTick();
  assert.equal(field.text.value, '0');
  assert.equal(field.error.value, '');
});

// TK-09 review: the Dinucleotide setting and a row's dinucleotide are inputs of
// the Hide GC projection, so their edits run it; the editor state equals what
// Generate projects (run-analysis applies the same projection to the request).
test('circular: Dinucleotide and row dinucleotide edits re-run the Hide GC Skew projection', async () => {
  const { applyCircularSuppressControlsToSlots, applyCircularTrackOrderPlacements } = await import(
    pathToFileURL(join(tempRoot, 'services', 'circular-track-slot-model.js'))
  );
  {
    const editor = MODES.circular(ROWS.circular());
    const { state } = editor;
    const requestSlots = () => applyCircularSuppressControlsToSlots(
      applyCircularTrackOrderPlacements(state.adv.circular_track_slots, state.adv.nt, state.form.track_type, state.adv.circular_track_slots_axis_index),
      state.form,
      state.adv.nt
    );
    const enabled = () => editor.slots().find((slot) => slot.id === 'gc_skew').enabled;
    await editor.editor.setCircularSkewSuppressed(true);
    assert.equal(enabled(), false);

    editor.editor.setCircularDinucleotide('AT');
    assert.equal(state.adv.nt, 'AT');
    assert.equal(enabled(), true, 'the GC row no longer uses the Dinucleotide setting');
    assert.deepEqual(JSON.parse(JSON.stringify(editor.slots())), JSON.parse(JSON.stringify(requestSlots())));

    const row = editor.slots().find((slot) => slot.id === 'gc_skew');
    editor.editor.setCircularTrackSlotNt(row, ' AT ');
    assert.equal(row.params.nt, 'AT');
    assert.equal(enabled(), false, 'the row now uses the Dinucleotide setting');
    assert.deepEqual(JSON.parse(JSON.stringify(editor.slots())), JSON.parse(JSON.stringify(requestSlots())));
  }
});

// PD-OI-104 scenario revision 6 (D-217, D-219): hiding a drawn track row that
// another row starts at or extends to (an Overlay row's anchor or Extend to
// slot) asks; the question names those rows as a refused Generate does
// ("Track row N", with the slot id) and offers to turn them off with the hide
// as one History step; Cancel changes nothing.
const REACH_ROWS = {
  circular: () => [
    circularRow('features', 'features', { lane_direction: 'outside' }, 'outside'),
    circularRow('gc_content', 'dinucleotide_content', { nt: 'GC' }),
    circularRow('depth', 'depth', { track_index: 0 }),
    { ...circularRow('tint', 'annotations', { set_id: 'tint_set', anchor_slot: 'features', to_slot: 'gc_content', layer: 'underlay' }, 'overlay'), z: -1 },
    { ...circularRow('mark', 'annotations', { set_id: 'tint_set', anchor_slot: 'depth', layer: 'foreground' }, 'overlay'), z: 1 }
  ],
  linear: () => [
    linearRow('features', 'features', {}, 'overlay'),
    linearRow('gc_content', 'dinucleotide_content', { nt: 'GC' }),
    linearRow('depth', 'depth', { track_index: 0 }),
    { ...linearRow('tint', 'annotations', { set_id: 'tint_set', anchor_slot: 'features', to_slot: 'gc_content', layer: 'underlay' }, 'overlay'), z: -1 },
    { ...linearRow('mark', 'annotations', { set_id: 'tint_set', anchor_slot: 'depth', layer: 'foreground' }, 'overlay'), z: 1 }
  ]
};
const enabledOf = (editor) => Object.fromEntries(editor.slots().map((slot) => [slot.id, slot.enabled]));
const REACH_SENTENCE = 'This row starts at or extends to a track that this change removes or turns off. It is turned off too, as it cannot be drawn without that track.';

// Each question names the rows in its own sentence key with a form per count, so that a language writes "Track row" in
// the case and number the sentence needs: Arabic writes the dual for two rows (no phrase is inserted into the sentence).
const isolated = (text) => text.replaceAll('⟨', '\u2068').replaceAll('⟪', '\u2067').replaceAll('⟩', '\u2069'); // dev's isolates of an inserted value (i18n.js)
// Arabic writes و apart before a digit (I18N_STYLE 21.4).
test('a track row question is one sentence of the UI language, with the Arabic dual for two rows', async () => {
  const { SOURCE_LOCALE, setUiLocale } = await import(pathToFileURL(join(tempRoot, 'utils', 'i18n.js')));
  try {
    await setUiLocale('ar', async () => ({ default: {
      'Turn off Track row {row}?': 'هل تريد إيقاف صف المسار {row}؟',
      'Turn off Track row {rows}': 'إيقاف صف المسار {rows}',
      'Turn off Track rows {rows}': { other: 'إيقاف صفوف المسار {rows}', two: 'إيقاف صفَّي المسار {rows}' },
      'Hide GC content and turn off Track rows {rows}': { other: 'إخفاء محتوى GC وإيقاف صفوف المسار {rows}', two: 'إخفاء محتوى GC وإيقاف صفَّي المسار {rows}' }
    } }));
    const questions = [];
    const editor = MODES.circular(REACH_ROWS.circular(), { showDepth: true, depthFiles: [depthFile] }, async (request) => { questions.push(request); return 'hide'; });
    const row = editor.slots().find((slot) => slot.id === 'gc_content');
    await editor.setEnabled(row, false, { target: { checked: false } });
    const rowNumber = editor.slots().indexOf(row) + 1;
    assert.equal(questions[0].title, isolated(`هل تريد إيقاف صف المسار ⟨${rowNumber}⟩؟`));
    assert.deepEqual(questions[0].actions.map((action) => action.label), [isolated(`إيقاف صفَّي المسار ⟨⟪⟨${rowNumber}⟩ و ⟨4⟩⟩⟩`)]);
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

for (const mode of ['circular', 'linear']) {
  test(`${mode}: turning off a GC or Depth row that another row reaches asks, names that row, and turns it off too`, async () => {
    for (const [rowId, reachId, number] of [['gc_content', 'tint', 4], ['depth', 'mark', 5]]) {
      const questions = [];
      const editor = MODES[mode](REACH_ROWS[mode](), { showDepth: true, depthFiles: [depthFile] }, async (request) => { questions.push(request); return 'hide'; });
      const row = editor.slots().find((slot) => slot.id === rowId);
      const box = { checked: false };
      const asked = editor.setEnabled(row, false, { target: box });
      assert.ok(asked instanceof Promise, `${rowId}: it asks`);
      assert.equal(box.checked, true, `${rowId}: the checkbox shows the row on until the answer`);
      await asked;
      const rowNumber = editor.slots().indexOf(row) + 1;
      assert.equal(questions.length, 1);
      assert.equal(questions[0].title, `Turn off Track row ${rowNumber}?`);
      assert.deepEqual(questions[0].items, [`Track row ${number} (${reachId})`]);
      assert.equal(questions[0].description, REACH_SENTENCE);
      assert.deepEqual(questions[0].actions.map((action) => action.label), [`Turn off Track rows ${rowNumber} and ${number}`]);
      const enabled = enabledOf(editor);
      assert.equal(enabled[rowId], false, `${rowId}: the row is off`);
      assert.equal(enabled[reachId], false, `${rowId}: the row that reaches it is off`);
      assert.equal(Object.entries(enabled).filter(([, on]) => !on).length, 2, `${rowId}: no other row changes`);
    }
    // Cancel changes nothing; a row no other row reaches turns off without a question.
    const kept = MODES[mode](REACH_ROWS[mode](), { showDepth: true, depthFiles: [depthFile] }, async () => 'cancel');
    assert.equal(await kept.setEnabled(kept.slots().find((slot) => slot.id === 'gc_content'), false), false);
    assert.ok(Object.values(enabledOf(kept)).every(Boolean), 'Cancel keeps every row on');
    const quiet = MODES[mode](REACH_ROWS[mode](), { showDepth: true, depthFiles: [depthFile] }, async () => assert.fail('no question'));
    quiet.setEnabled(quiet.slots().find((slot) => slot.id === 'tint'), false);
    assert.equal(enabledOf(quiet).tint, false);
  });

  test(`${mode}: the chosen turning off is one History step whose Undo turns both rows on again`, async () => {
    const { createChoicePrompt } = await import(pathToFileURL(join(tempRoot, 'app', 'app-messages.js')));
    const { createHistoryManager } = await import('../../gbdraw/web/js/services/history.js');
    const state = mode === 'circular' ? circularState(REACH_ROWS.circular()) : linearState(REACH_ROWS.linear());
    const slots = () => (mode === 'circular' ? state.adv.circular_track_slots : state.adv.linear_track_slots);
    const { ask, resolve } = createChoicePrompt({ reactive: (value) => value });
    const history = createHistoryManager({
      buildIntent: () => structuredClone({ slots: slots() }),
      applyIntent: (intent) => { slots().splice(0, Infinity, ...structuredClone(intent.slots)); },
      buildCheckpoint: () => ({}), applyCheckpoint: () => {}
    });
    const editor = mode === 'circular' ? createCircularTrackSlotEditor({ state }) : createLinearTrackSlotEditor({ state });
    const setEnabled = askingTrackRowSwitch({ askChoice: ask, runUndoable: history.runUndoable, busy: () => null, rows: slots, mode },
      mode === 'circular' ? editor.setCircularTrackSlotEnabled : editor.setLinearTrackSlotEnabled);
    const read = () => slots().filter((slot) => ['gc_content', 'tint'].includes(slot.id)).map((slot) => slot.enabled);
    await history.initializeIntentBaseline();
    const asking = setEnabled(slots().find((slot) => slot.id === 'gc_content'), false);
    await new Promise((settle) => setImmediate(settle));
    assert.deepEqual(read(), [true, true], 'nothing is written before the answer');
    resolve('hide');
    await asking;
    assert.deepEqual([read(), history.getUndoCount(), history.stackEntries('undo').at(-1)?.label], [[false, false], 1, 'Turn off track rows']);
    await history.undo();
    assert.deepEqual(read(), [true, true]);
  });
}

test('circular: Hide GC Content names the rows that reach the GC content track and turns them off with it', async () => {
  const questions = [];
  const editor = MODES.circular(REACH_ROWS.circular(), { showDepth: true, depthFiles: [depthFile] }, async (request) => { questions.push(request); return 'hide'; });
  await editor.editor.setCircularGcSuppressed(true);
  assert.equal(questions[0].title, 'Hide GC content?');
  assert.ok(questions[0].description.endsWith(`has 1 GC content track. Hiding GC content turns that track off. ${REACH_SENTENCE}`), questions[0].description);
  assert.deepEqual(questions[0].items, ['Track row 4 (tint)']);
  assert.deepEqual(questions[0].actions.map((action) => action.label), ['Hide GC content and turn off Track row 4']);
  assert.equal(editor.state.form.suppress_gc, true);
  const enabled = enabledOf(editor);
  assert.deepEqual([enabled.gc_content, enabled.tint, enabled.mark, enabled.depth], [false, false, true, true]);
  // Keep changes nothing.
  const kept = MODES.circular(REACH_ROWS.circular(), undefined, async () => 'cancel');
  assert.equal(await kept.editor.setCircularGcSuppressed(true), false);
  assert.equal(kept.state.form.suppress_gc, false);
  assert.ok(Object.values(enabledOf(kept)).every(Boolean));
});

// The hide button is one whole sentence per hide (a translation never joins a
// control name into a sentence).
test('circular: the Hide GC Content button with the rows it turns off is one translated sentence', async () => {
  const { setUiLocale } = await import(pathToFileURL(join(tempRoot, 'utils', 'i18n.js')));
  await setUiLocale('ja', async () => ({ default: {
    'Hide GC content and turn off Track rows {rows}': 'トラック行 {rows} をオフにして GC content を隠す'
  } }));
  try {
    const questions = [];
    const editor = MODES.circular(REACH_ROWS.circular(), { showDepth: true, depthFiles: [depthFile] }, async (request) => { questions.push(request); return 'cancel'; });
    await editor.editor.setCircularGcSuppressed(true);
    assert.deepEqual(questions[0].actions.map((action) => action.label), ['トラック行 4 をオフにして GC content を隠す']);
  } finally {
    await setUiLocale('en');
  }
});

// PD-OI-104 scenario revision 7 (D-223, D-224, D-225): a removal that leaves a
// row naming what it removed asks with the same dialog, before any write; the
// choice is one step, and Cancel changes nothing.
const askingRemoval = (editor, mode, { askChoice, runUndoable = (_label, fn) => fn(), busy = () => null, rows = editor.slots }) => askingTrackRowRemoval(
  { askChoice, runUndoable, busy, rows, mode },
  mode === 'circular' ? editor.editor.removeCircularTrackSlot : editor.editor.removeLinearTrackSlot
);
const neverAsked = async () => assert.fail('no question');
const idsOf = (editor) => editor.slots().map((slot) => slot.id);

for (const mode of ['circular', 'linear']) {
  test(`${mode}: removing a row another row reaches asks first, and the choice removes it and turns that row off`, async () => {
    for (const [rowId, reachId, number] of [['gc_content', 'tint', 4], ['depth', 'mark', 5]]) {
      const questions = [];
      const steps = [];
      const editor = MODES[mode](REACH_ROWS[mode](), { showDepth: true, depthFiles: [depthFile] });
      const remove = askingRemoval(editor, mode, {
        askChoice: async (request) => { questions.push(request); assert.ok(idsOf(editor).includes(rowId), 'asks before any write'); return 'hide'; },
        runUndoable: (label, fn) => { steps.push(label); return fn(); }
      });
      const rowNumber = idsOf(editor).indexOf(rowId) + 1;
      await remove(rowNumber - 1);
      assert.equal(questions[0].title, `Remove Track row ${rowNumber} and turn off Track row ${number}?`);
      assert.equal(questions[0].description, REACH_SENTENCE);
      assert.deepEqual(questions[0].items, [`Track row ${number} (${reachId})`]);
      assert.deepEqual(questions[0].actions.map((action) => action.label), [`Remove Track row ${rowNumber} and turn off Track row ${number}`]);
      assert.equal(questions[0].cancelLabel, 'Cancel');
      assert.deepEqual(steps, ['Remove track row'], 'one step');
      assert.ok(!idsOf(editor).includes(rowId), `${rowId} is removed`);
      assert.equal(enabledOf(editor)[reachId], false, `${reachId} is off`);
      assert.equal(Object.values(enabledOf(editor)).filter((on) => !on).length, 1, 'no other row changes');
    }
  });

  test(`${mode}: Cancel of a row removal changes nothing; a row no other row reaches goes without a question; busy does not ask`, async () => {
    const rows = REACH_ROWS[mode]();
    const kept = MODES[mode](rows, { showDepth: true, depthFiles: [depthFile] });
    const before = structuredClone(kept.slots());
    const axisKey = `${mode}_track_slots_axis_index`;
    const axis = kept.state.adv[axisKey];
    const steps = [];
    const cancelled = await askingRemoval(kept, mode, { askChoice: async () => 'cancel', runUndoable: (label, fn) => { steps.push(label); return fn(); } })(1);
    assert.equal(cancelled, false);
    assert.deepEqual([structuredClone(kept.slots()), kept.state.adv[axisKey], steps], [before, axis, []]);

    const quiet = MODES[mode](rows, { showDepth: true, depthFiles: [depthFile] });
    const result = askingRemoval(quiet, mode, { askChoice: neverAsked })(idsOf(quiet).indexOf('tint'));
    assert.ok(!(result instanceof Promise), 'the removal runs at once');
    assert.ok(!idsOf(quiet).includes('tint'));

    const busy = MODES[mode](rows);
    busy.state.sessionOperationAvailability = () => 'busy';
    assert.equal(askingRemoval(busy, mode, { askChoice: neverAsked, busy: () => 'busy' })(1), 'busy');
    assert.equal(busy.slots().length, rows.length);
  });

  test(`${mode}: a row removal does nothing when the draft changed while it asked`, async () => {
    const changes = {
      'a drawing switch': (editor, shown) => { shown.value = structuredClone(REACH_ROWS[mode]()); },
      'a Load': (editor) => { editor.slots().splice(0, Infinity, ...structuredClone(REACH_ROWS[mode]())); },
      'a row removed by another route': (editor) => { editor.slots().splice(editor.slots().findIndex((slot) => slot.id === 'features'), 1); },
      'the reference changed': (editor) => { delete editor.slots().find((slot) => slot.id === 'tint').params.to_slot; }
    };
    for (const [label, change] of Object.entries(changes)) {
      const editor = MODES[mode](REACH_ROWS[mode](), { showDepth: true, depthFiles: [depthFile] });
      const shown = { value: null };
      let answer;
      const remove = askingRemoval(editor, mode, {
        askChoice: () => new Promise((resolve) => { answer = resolve; }),
        rows: () => shown.value ?? editor.slots()
      });
      const asking = remove(idsOf(editor).indexOf('gc_content'));
      assert.ok(asking instanceof Promise, label);
      change(editor, shown);
      const after = structuredClone(editor.slots());
      answer('hide');
      assert.equal(await asking, false, label);
      assert.deepEqual(structuredClone(editor.slots()), after, `${label}: nothing is written`);
    }
  });

  test(`${mode}: the chosen row removal writes only its own fields, with other pending values in the draft`, async () => {
    const editor = MODES[mode](REACH_ROWS[mode](), { showDepth: true, depthFiles: [depthFile] });
    const form = mode === 'circular' ? 'track_type' : 'linear_track_layout';
    const depth = editor.slots().find((slot) => slot.id === 'depth');
    depth.z = 7;
    depth.params.legend_label = 'pending';
    editor.editor[mode === 'circular' ? 'normalizeCircularTrackSlots' : 'normalizeLinearTrackSlots'](editor.state);
    editor.state.form[form] = 'middle';
    editor.state.adv.nt = 'AT';
    const others = () => structuredClone({ form: editor.state.form, nt: editor.state.adv.nt,
      depth: editor.slots().find((slot) => slot.id === 'depth') });
    const before = others();
    await askingRemoval(editor, mode, { askChoice: async () => 'hide' })(idsOf(editor).indexOf('gc_content'));
    assert.deepEqual(others(), before);
  });

  test(`${mode}: a stack with the switch off asks on a row removal too`, async () => {
    const editor = MODES[mode](REACH_ROWS[mode](), { showDepth: true, depthFiles: [depthFile] });
    editor.state.adv[`${mode}_track_slots_enabled`] = false;
    await askingRemoval(editor, mode, { askChoice: async () => 'hide' })(idsOf(editor).indexOf('depth'));
    assert.equal(enabledOf(editor).mark, false);
    assert.ok(!idsOf(editor).includes('depth'));
  });
}

test('circular: Hide GC Content with Use custom stack off asks when it turns off a row another row reaches, and only then', async () => {
  const questions = [];
  const off = (rows, askChoice) => {
    const editor = MODES.circular(rows, { showDepth: true, depthFiles: [depthFile] }, askChoice);
    editor.state.adv.circular_track_slots_enabled = false;
    return editor;
  };
  const editor = off(REACH_ROWS.circular(), async (request) => {
    questions.push(request);
    assert.equal(editor.state.form.suppress_gc, false, 'asks before any write');
    return 'hide';
  });
  const box = { checked: true };
  const asked = editor.editor.setCircularGcSuppressed(true, { target: box });
  assert.ok(asked instanceof Promise);
  assert.equal(box.checked, false, 'the checkbox shows the kept value until the answer');
  await asked;
  assert.equal(questions[0].title, 'Hide GC content?');
  assert.deepEqual(questions[0].items, ['Track row 4 (tint)']);
  assert.doesNotMatch(questions[0].description, /Generate/, 'with the stack off, Generate draws no stack row');
  assert.doesNotMatch(questions[0].description, /custom track stack/, 'the stack is not in use, so the dialog does not describe it');
  assert.deepEqual(questions[0].actions.map((action) => action.label), ['Hide GC content and turn off Track row 4']);
  assert.equal(editor.state.form.suppress_gc, true);
  assert.deepEqual([enabledOf(editor).gc_content, enabledOf(editor).tint, enabledOf(editor).mark], [false, false, true]);

  // Cancel changes nothing.
  const kept = off(REACH_ROWS.circular(), async () => 'cancel');
  assert.equal(await kept.editor.setCircularGcSuppressed(true), false);
  assert.equal(kept.state.form.suppress_gc, false);
  assert.ok(Object.values(enabledOf(kept)).every(Boolean));

  // No row reaches it: the hide applies at once, as with the stack off before.
  const quiet = off(REACH_ROWS.circular().filter((row) => row.id !== 'tint'), neverAsked);
  const box2 = { checked: false };
  assert.equal(quiet.editor.setCircularGcSuppressed(true, { target: box2 }), undefined);
  assert.equal(box2.checked, true);
  assert.equal(enabledOf(quiet).gc_content, false);

  // The stack on still asks with no row reaching it.
  let onAsked = 0;
  const on = MODES.circular(REACH_ROWS.circular().filter((row) => row.id !== 'tint'), undefined, async (request) => {
    onAsked += 1;
    assert.equal(request.title, 'Hide GC content?');
    assert.deepEqual(request.actions.map((action) => action.label), ['Hide GC content']);
    return 'hide';
  });
  await on.editor.setCircularGcSuppressed(true);
  assert.equal(onAsked, 1);
});

test('the rows a Depth series removal takes out of the stack: its managed row and a manual row, never a row of another series', () => {
  const managed = (id, track_index) => ({ id, renderer: 'depth', enabled: true, params: { track_index } });
  const slots = [managed('depth_1', 0), managed('depth_2', 1),
    { id: 'cov', renderer: 'depth', enabled: true, width: '9', params: { track_index: 0 } },
    { id: 'gc_content', renderer: 'dinucleotide_content', enabled: true, params: {} }];
  assert.deepEqual([...depthSeriesRemovalLoss(slots, 0, 1).leaving].sort(), ['cov', 'depth_1']);
  assert.deepEqual([...depthSeriesRemovalLoss(slots, 1, 1).leaving], ['depth_2']);
  assert.deepEqual([...depthSeriesRemovalLoss(slots.slice(3), 0, 0).leaving], []);
  // A row already off, with nothing changing for it, does not leave.
  assert.deepEqual([...depthSeriesRemovalLoss([{ ...managed('depth_1', 0), width: '9', enabled: false }, managed('depth_2', 1)], 1, 1).leaving], ['depth_2']);
});

const depthRemovalPorts = (editor, mode, askChoice, steps = []) => ({
  askChoice, runUndoable: (label, fn) => { steps.push(label); return fn(); }, busy: () => null, rows: editor.slots, mode
});
const lossOf = (leaving, { stayingOn = [], emptySeries = [] } = {}) => ({ leaving: new Set(leaving), stayingOn: new Set(stayingOn), emptySeries: () => emptySeries });
const twoSeries = { showDepth: true, depthFiles: [depthFile, { ...depthFile, name: 'b.depth.tsv' }] };

for (const mode of ['circular', 'linear']) {
  test(`${mode}: the question of a Depth removal says what happens to the source and the rows, and asks before any write`, async () => {
    for (const [kind, title] of [['depth-file', 'Remove the Depth file and turn off Track row 5?'], ['depth-series', 'Remove Depth series #1 and turn off Track row 5?'], ['linear-file', 'Remove the File and turn off Track row 5?'], ['comparison', 'Remove the comparison source and turn off Track row 5?']]) {
      const questions = [];
      const steps = [];
      const editor = MODES[mode](REACH_ROWS[mode](), twoSeries);
      const sources = ['s'];
      let turned = null;
      const asked = askTrackSourceRemoval(depthRemovalPorts(editor, mode, async (request) => { questions.push(request); return 'hide'; }, steps), {
        kind, series: 0, loss: lossOf(['depth']), sources: () => sources, label: 'Label', apply: (turnOffReaching) => { turned = turnOffReaching; return 'applied'; }
      });
      assert.ok(asked instanceof Promise);
      assert.equal(turned, null, 'nothing is written before the answer');
      assert.equal(await asked, 'applied');
      assert.equal(questions[0].title, title);
      assert.equal(questions[0].description, REACH_SENTENCE);
      assert.deepEqual(questions[0].items, ['Track row 5 (mark)']);
      assert.deepEqual(questions[0].actions.map((action) => action.label), [title.slice(0, -1)]);
      assert.equal(questions[0].cancelLabel, 'Cancel');
      assert.deepEqual(steps, ['Label']);
      turned();
      assert.equal(enabledOf(editor).mark, false);
    }
  });

  test(`${mode}: a Depth removal asks nothing when no row reaches what leaves, and does nothing on Cancel or a changed draft`, async () => {
    const editor = MODES[mode](REACH_ROWS[mode](), twoSeries);
    const never = () => assert.fail('no write');
    const request = { kind: 'depth-series', series: 1, loss: lossOf(['depth_2']), sources: () => ['s'], label: 'Label', apply: never };
    assert.equal(askTrackSourceRemoval(depthRemovalPorts(editor, mode, neverAsked), request), null, 'the caller removes at once');
    const reaching = { ...request, series: 0, loss: lossOf(['depth']) };
    assert.equal(await askTrackSourceRemoval(depthRemovalPorts(editor, mode, async () => 'cancel'), reaching), false);
    // A file removed by another route while it asked.
    let current = ['a'];
    let answer;
    const asking = askTrackSourceRemoval(depthRemovalPorts(editor, mode, () => new Promise((resolve) => { answer = resolve; })), { ...reaching, sources: () => current });
    current = ['b'];
    answer('hide');
    assert.equal(await asking, false);
    // Busy at the answer.
    let isBusy = false;
    const busyAsking = askTrackSourceRemoval({ ...depthRemovalPorts(editor, mode, () => new Promise((resolve) => { answer = resolve; })), busy: () => isBusy }, reaching);
    isBusy = true;
    answer('hide');
    assert.equal(await busyAsking, false);
    assert.ok(Object.values(enabledOf(editor)).every(Boolean));
  });
}

test('the rows a Depth file removal takes out: the series managed row while no file is left, in both editors', () => {
  const circular = MODES.circular(REACH_ROWS.circular(), { showDepth: true, depthFiles: [depthFile] });
  assert.deepEqual([...circular.editor.circularDepthSourceLoss(circular.state.activeDrawing(), [[null]]).leaving], ['depth']);
  assert.deepEqual([...circular.editor.circularDepthSourceLoss(circular.state.activeDrawing(), [[depthFile]]).leaving], []);
  const linear = MODES.linear(REACH_ROWS.linear(), { showDepth: true, depthFiles: [depthFile] });
  linear.state.linearSeqs.push({ depth: [depthFile] });
  const drawing = linear.state.activeDrawing();
  // Another File still holds the series.
  assert.deepEqual([...linear.editor.linearDepthSourceLoss(drawing, [[null], [depthFile]]).leaving], []);
  assert.deepEqual([...linear.editor.linearDepthSourceLoss(drawing, [[null], [null]]).leaving], ['depth']);
});

test('what a Depth source change does to a stack: off rows stay off, manual rows stay on, and a series stays empty only beside a sourced one while Depth is asked for', () => {
  const managed = (id, track_index, extra = {}) => ({ id, renderer: 'depth', enabled: true, params: { track_index }, ...extra });
  const off = managed('depth', 0, { enabled: false });
  const cov = managed('cov', 0);
  const other = managed('depth_2', 1);
  const on = managed('depth_1', 0);
  // Generate asks for Depth while a Depth row is on, as with the stack on.
  const anyDepthOn = (rows) => rows.some((row) => row.renderer === 'depth' && row.enabled !== false);
  const lose0 = depthSourceLoss([on, cov, other], [0, 1], [1], anyDepthOn);
  assert.deepEqual([...lose0.leaving], ['depth_1']);
  assert.deepEqual([...lose0.stayingOn], ['cov']);
  assert.deepEqual(lose0.emptySeries(new Set()), [0]);
  assert.deepEqual(lose0.emptySeries(new Set(['cov', 'depth_2'])), [], 'the choice turns off every Depth row, so Generate draws no Depth');
  assert.deepEqual(depthSourceLoss([on, cov, other], [0, 1], [1], () => false).emptySeries(new Set()), [], 'no Depth asked for: nothing refuses');
  const loseAll = depthSourceLoss([on, other], [0, 1], [], anyDepthOn);
  assert.deepEqual([...loseAll.leaving].sort(), ['depth_1', 'depth_2']);
  assert.deepEqual(loseAll.emptySeries(new Set()), [], 'with no source left the drawing draws no Depth, so nothing refuses');
  const offLoss = depthSourceLoss([off, other], [0, 1], [1], anyDepthOn);
  assert.deepEqual([...offLoss.leaving], [], 'a row turned off stays');
  assert.deepEqual([...offLoss.stayingOn], []);
  // A manual row of a series that already had no file is not this removal's.
  assert.deepEqual([...depthSourceLoss([managed('cov', 2), other], [1], [], anyDepthOn).stayingOn], []);
  const { slots, additions } = reconcileManagedDepthSlots({ slots: [off], previousSourced: [0], sourced: [] });
  assert.deepEqual(slots, [off]);
  assert.deepEqual(additions, []);
  assert.deepEqual(reconcileManagedDepthSlots({ slots: [off], previousSourced: [], sourced: [0] }), { slots: [off], additions: [] }, 'a file added again adds no row and does not turn it on');
  assert.equal(off.enabled, false);
  assert.deepEqual(dropInvalidManagedDepthSlots({ slots: [off, on], activeCount: 1, sourced: [] }).map((slot) => slot.id), ['depth'], 'Load keeps it by the same rule');
});

for (const mode of ['circular', 'linear']) {
  test(`${mode}: a manual Depth row another row reaches turns off with the removal, and the question says so and that the series stays empty`, async () => {
    const rows = REACH_ROWS[mode]();
    rows.find((row) => row.id === 'depth').id = 'cov';
    rows.find((row) => row.id === 'mark').params.anchor_slot = 'cov';
    const editor = MODES[mode](rows, twoSeries);
    const questions = [];
    let applied = false;
    const answer = await askTrackSourceRemoval(depthRemovalPorts(editor, mode, async (request) => { questions.push(request); return 'hide'; }), {
      kind: 'depth-file', loss: lossOf([], { stayingOn: ['cov'], emptySeries: [0] }), sources: () => [], label: 'Label',
      apply: (turnOffReaching) => { applied = true; turnOffReaching(); return 'applied'; }
    });
    assert.equal(answer, 'applied');
    assert.equal(applied, true);
    assert.equal(questions[0].title, 'Remove the Depth file and turn off Track rows 3 and 5?');
    assert.deepEqual(questions[0].items, ['Track row 5 (mark)']);
    assert.equal(questions[0].description, `Depth series #1 stays empty, and Generate will ask for a file or its removal. Track row 3 (cov) has no Depth file left. It stays in the stack, turned off. ${REACH_SENTENCE}`);
    assert.equal(enabledOf(editor).cov, false);
    assert.equal(enabledOf(editor).mark, false);
  });

  test(`${mode}: a manual Depth row no row reaches asks nothing and stays on`, () => {
    const rows = REACH_ROWS[mode]().filter((row) => row.id !== 'mark');
    rows.find((row) => row.id === 'depth').id = 'cov';
    const editor = MODES[mode](rows, twoSeries);
    assert.equal(askTrackSourceRemoval(depthRemovalPorts(editor, mode, neverAsked), {
      kind: 'depth-file', loss: lossOf([], { stayingOn: ['cov'], emptySeries: [0] }), sources: () => [], label: 'Label', apply: () => assert.fail('no write')
    }), null);
    assert.equal(enabledOf(editor).cov, true);
  });
}

// Generate refuses a series without a file only while it asks for Depth
// (`draftDrawsDepth`): Show Depth with the stack off, an enabled Depth row with
// it on, read for the stack the removal and its choice leave.
const secondDepthFile = { ...depthFile, name: 'b.depth.tsv' };
const firstFileRemovalQuestion = async (mode, { stackOn, showDepth, rows = REACH_ROWS[mode]() }) => {
  const harness = MODES[mode](rows, { showDepth, depthFiles: [depthFile, secondDepthFile] });
  const drawing = harness.state.activeDrawing();
  drawing.adv[`${mode}_track_slots_enabled`] = stackOn;
  const loss = mode === 'circular'
    ? harness.editor.circularDepthSourceLoss(drawing, [null, secondDepthFile])
    : harness.editor.linearDepthSourceLoss(drawing, [[null, secondDepthFile]]);
  const questions = [];
  assert.equal(await askTrackSourceRemoval(depthRemovalPorts(harness, mode, async (request) => { questions.push(request); return 'cancel'; }), {
    kind: 'depth-file', loss, sources: () => [], label: 'Label', apply: () => assert.fail('no write')
  }), false);
  return questions[0].description;
};
const EMPTY_SERIES_SENTENCE = 'Depth series #1 stays empty, and Generate will ask for a file or its removal.';
const offSecondRow = (mode) => [...REACH_ROWS[mode](), { ...(mode === 'circular' ? circularRow : linearRow)('depth_2', 'depth', { track_index: 1 }), enabled: false }];
const onSecondRow = (mode) => [...REACH_ROWS[mode](), (mode === 'circular' ? circularRow : linearRow)('depth_2', 'depth', { track_index: 1 })];

for (const mode of ['circular', 'linear']) {
  test(`${mode}: the question says a series stays empty only when Generate will ask for Depth after the change`, async () => {
    assert.ok(!(await firstFileRemovalQuestion(mode, { stackOn: false, showDepth: false })).includes('stays empty'), 'stack off, Show Depth off: Generate draws');
    assert.ok((await firstFileRemovalQuestion(mode, { stackOn: false, showDepth: true })).startsWith(EMPTY_SERIES_SENTENCE), 'stack off, Show Depth on');
    assert.ok(!(await firstFileRemovalQuestion(mode, { stackOn: true, showDepth: true, rows: offSecondRow(mode) })).includes('stays empty'),
      'stack on, the other series row off: no Depth row is left on');
    assert.ok((await firstFileRemovalQuestion(mode, { stackOn: true, showDepth: true, rows: onSecondRow(mode) })).startsWith(EMPTY_SERIES_SENTENCE), 'stack on, the other series row on');
    // A manual row of the series stays, and the choice turns it off with the row that reaches it.
    const manual = offSecondRow(mode);
    manual.find((row) => row.id === 'depth').id = 'cov';
    manual.find((row) => row.id === 'mark').params.anchor_slot = 'cov';
    const description = await firstFileRemovalQuestion(mode, { stackOn: true, showDepth: true, rows: manual });
    assert.ok(description.includes('has no Depth file left. It stays in the stack, turned off.'));
    assert.ok(!description.includes('stays empty'), 'the choice turns off the last Depth row that is on');
  });
}

// Remove Depth file names the series it leaves with no file through the one owner of the ordinal (depthSeriesOrdinal),
// grouped as every shown number is: "#1,000", as a File card's Replace names it (circular-replace-question.test.mjs).
for (const mode of ['circular', 'linear']) {
  test(`${mode}: Remove Depth file that leaves Depth series 1,000 with no file says "Depth series #1,000 stays empty"`, async () => {
    const files = Array.from({ length: 1000 }, (_, index) => ({ ...depthFile, name: `${index + 1}.depth.tsv` }));
    const rows = REACH_ROWS[mode]();
    rows.find((row) => row.id === 'depth').params.track_index = 999;
    const harness = MODES[mode](rows, { showDepth: true, depthFiles: files });
    const drawing = harness.state.activeDrawing();
    drawing.adv[`${mode}_track_slots_enabled`] = false;
    const kept = [...files.slice(0, 999), null];
    const loss = mode === 'circular'
      ? harness.editor.circularDepthSourceLoss(drawing, kept)
      : harness.editor.linearDepthSourceLoss(drawing, [kept]);
    const questions = [];
    assert.equal(await askTrackSourceRemoval(depthRemovalPorts(harness, mode, async (request) => { questions.push(request); return 'cancel'; }), {
      kind: 'depth-file', loss, sources: () => [], label: 'Label', apply: () => assert.fail('no write')
    }), false);
    assert.ok(questions[0].description.startsWith('Depth series #1,000 stays empty, and Generate will ask for a file or its removal.'), questions[0].description);
  });
}

test('circular: the managed ring rows a comparison change takes out, read by the question and the sync, only while the stack is in use', () => {
  const ring = (id, key) => ({ id, renderer: 'sequence_conservation', enabled: true, side: 'inside', params: { managed: 'circular_conservation', series_key: key } });
  const rows = [...REACH_ROWS.circular(), ring('ring_a', 'a'), ring('ring_b', 'b'), ring('ring_dup', 'a')];
  const { editor, state } = MODES.circular(rows, { showDepth: true, depthFiles: [depthFile] });
  const drawing = state.activeDrawing();
  drawing.adv.circular_track_slots_enabled = false;
  assert.deepEqual([...editor.circularConservationRowsLeaving(drawing, [{ sourceKey: 'b' }])], []);
  drawing.adv.circular_track_slots_enabled = true;
  assert.deepEqual([...editor.circularConservationRowsLeaving(drawing, [{ sourceKey: 'b' }])].sort(), ['ring_a', 'ring_dup']);
  assert.deepEqual([...editor.circularConservationRowsLeaving(drawing, [{ sourceKey: 'a' }, { sourceKey: 'b' }])], ['ring_dup'], 'a second row of one source goes, as the sync takes it');
  assert.deepEqual([...editor.circularConservationRowsLeaving(drawing, [])].sort(), ['ring_a', 'ring_b', 'ring_dup']);
});

// Generate's placement as run-analysis.js writes it into the draft.
const generateLinearDraft = (drawing, depthTracks) => {
  const placed = placeLinearStackForGenerate({ slots: drawing.adv.linear_track_slots, nt: 'GC', trackLayout: 'middle', axisIndex: 0, depthTracks, depthSeriesCount: depthTracks.length });
  drawing.adv.linear_track_slots.splice(0, drawing.adv.linear_track_slots.length, ...placed.slots);
};

test('linear: a Generate writes the series height into a blank Depth row, as a request and Session hold it, and the row stays managed', () => {
  const linear = MODES.linear(REACH_ROWS.linear(), { showDepth: true, depthFiles: [depthFile] });
  const drawing = linear.state.activeDrawing();
  const row = () => drawing.adv.linear_track_slots.find((slot) => slot.id === 'depth');
  drawing.adv.depth_tracks = [{ label: 's1', height: 10 }];
  generateLinearDraft(drawing, drawing.adv.depth_tracks);
  assert.equal(row().height, '10px');
  assert.equal(isDefaultManagedDepthSlot(row()), true, 'a row height is also written to its series, so it says nothing about the row');
  assert.deepEqual([...linear.editor.linearDepthSourceLoss(drawing, [[null]]).leaving], ['depth']);
  assert.deepEqual([...depthSeriesRemovalLoss(drawing.adv.linear_track_slots, 0, 0).leaving], ['depth']);
});

test('linear: a Depth row with a typed height leaves with its last file, and its series keeps the height', () => {
  const linear = MODES.linear(REACH_ROWS.linear(), { showDepth: true, depthFiles: [depthFile] });
  const drawing = linear.state.activeDrawing();
  const row = () => drawing.adv.linear_track_slots.find((slot) => slot.id === 'depth');
  linear.editor.setLinearTrackSlotHeight(row(), '40');
  assert.equal(drawing.adv.depth_tracks[0].height, 40);
  assert.equal(isDefaultManagedDepthSlot(row()), true);
  assert.deepEqual([...linear.editor.linearDepthSourceLoss(drawing, [[null]]).leaving], ['depth']);
  linear.editor.changeLinearDepthSources(drawing, () => { linear.state.linearSeqs[0].depth = [null]; });
  assert.equal(row(), undefined);
  assert.equal(drawing.adv.depth_tracks[0].height, 40);
  linear.editor.changeLinearDepthSources(drawing, () => { linear.state.linearSeqs[0].depth = [depthFile]; });
  assert.equal(row().height, '', 'the file coming back makes a managed row');
  assert.equal(isDefaultManagedDepthSlot(row()), true);
  assert.equal(drawing.adv.depth_tracks[0].height, 40);
  assert.equal(linear.editor.linearTrackSlotHeightValue(row()), '40', 'the Height field reads the series');
  generateLinearDraft(drawing, drawing.adv.depth_tracks);
  assert.equal(row().height, '40px');
});

test('linear: after a series removal each Depth row takes its series height, with or without one before', () => {
  const rows = [linearRow('depth_1', 'depth', { track_index: 0 }), { ...linearRow('cov', 'depth', { track_index: 1 }), height: '30' }];
  const linear = MODES.linear(rows, { showDepth: true, depthFiles: [depthFile, depthFile] });
  const drawing = linear.state.activeDrawing();
  drawing.adv.depth_tracks = [{ label: 'a', height: 10 }, { label: 'b', height: 44 }];
  linear.editor.syncLinearDepthSlotHeightsFromDepthTracks();
  const heights = Object.fromEntries(drawing.adv.linear_track_slots.map((slot) => [slot.id, slot.height]));
  assert.deepEqual(heights, { depth_1: '10', cov: '44' });
});

// One predicate answers "managed" for a Depth row on a file removal and on a
// series removal. Each row here is one the removed Linear-only predicate
// answered differently, or one both must keep answering the same way.
const depthRow = (fields = {}, params = {}) => ({ ...linearRow('depth', 'depth', { track_index: 0, ...params }), ...fields });
const LEAVES_WITH_FILE = [
  ['blank', depthRow(), true],
  ['a height', depthRow({ height: '40px' }), true],
  ['a legend label', depthRow({}, { legend_label: 'cov' }), true],
  ['a blank unknown param', depthRow({}, { other: '' }), true],
  ['a numbered id', depthRow({ id: 'depth_2' }), true],
  ['spacing', depthRow({ spacing: '4px' }), false],
  ['z', depthRow({ z: 2 }), false],
  ['an unknown param', depthRow({}, { other: 'x' }), false],
  ['its own id', depthRow({ id: 'cov' }), false]
];
for (const [name, row, leaves] of LEAVES_WITH_FILE) {
  test(`one answer to "managed": a Linear Depth row with ${name} ${leaves ? 'leaves with' : 'stays without'} its last file, and its series removal agrees`, () => {
    const linear = MODES.linear([linearRow('features', 'features', {}, 'overlay'), row], { showDepth: true, depthFiles: [depthFile] });
    const drawing = linear.state.activeDrawing();
    assert.equal(isDefaultManagedDepthSlot(row), leaves);
    assert.deepEqual([...linear.editor.linearDepthSourceLoss(drawing, [[null]]).leaving], leaves ? [row.id] : []);
    const { slots } = reconcileManagedDepthSlots({ slots: drawing.adv.linear_track_slots, previousSourced: [0], sourced: [] });
    assert.equal(slots.some((slot) => slot.id === row.id), !leaves);
  });
}

test('a Linear Depth row holds no Circular geometry and no other renderer spelling once normalized, so the predicates cannot differ on them', () => {
  const [normalized] = normalizeLinearTrackSlots([{ ...depthRow(), renderer: ' Depth ', width: '10', radius: '5', inner_gap_px: '1', outer_gap_px: '1' }]);
  assert.equal(normalized.renderer, 'depth');
  assert.deepEqual(['width', 'radius', 'inner_gap_px', 'outer_gap_px'].filter((key) => key in normalized), []);
  assert.equal(isDefaultManagedDepthSlot(normalized), true);
});

for (const stackOn of [true, false]) {
  test(`circular: the Hide answer does nothing after a drawing switch, stack ${stackOn ? 'on' : 'off'}`, async () => {
    let answer;
    const editor = MODES.circular(REACH_ROWS.circular(), { showDepth: true, depthFiles: [depthFile] }, () => new Promise((resolve) => { answer = resolve; }));
    editor.state.adv.circular_track_slots_enabled = stackOn;
    const asking = editor.editor.setCircularGcSuppressed(true);
    const shown = editor.state.activeDrawing;
    Object.defineProperty(editor.state, 'activeDrawing', { value: () => ({ id: 'linear' }), configurable: true });
    answer('hide');
    assert.equal(await asking, false);
    assert.equal(editor.state.form.suppress_gc, false);
    assert.ok(Object.values(enabledOf(editor)).every(Boolean), 'no row turned off in the drawing no longer shown');
    Object.defineProperty(editor.state, 'activeDrawing', { value: shown, configurable: true });
  });

  test(`circular: Hide GC Skew and Hide GC Content write only their own fields, with other pending values, stack ${stackOn ? 'on' : 'off'}`, async () => {
    const editor = MODES.circular(REACH_ROWS.circular(), { showDepth: true, depthFiles: [depthFile] }, async () => 'hide');
    editor.state.adv.circular_track_slots_enabled = stackOn;
    Object.assign(editor.state.form, { track_type: 'middle', pending_marker: 'kept' });
    Object.assign(editor.state.adv, { gc_content_width_circular: '13', pending_marker: 'kept' });
    const row = editor.slots().find((slot) => slot.id === 'depth');
    row.width = '17';
    const before = structuredClone({ form: editor.state.form, adv: editor.state.adv });
    await editor.editor.setCircularGcSuppressed(true);
    assert.deepEqual({ ...editor.state.form, suppress_gc: false }, before.form);
    assert.deepEqual(enabledOf(editor).gc_content, false);
    assert.equal(row.width, '17');
    assert.equal(editor.state.adv.gc_content_width_circular, '13');
    assert.equal(editor.state.adv.pending_marker, 'kept');
  });
}

// #1836 review r1 finding 1: a row changed away from Feature density drops `track` (Python refuses it on any other
// renderer), and a row changed to Feature density draws the first track no row draws yet, as Add does.
test('a row changed from or to Feature density drops or picks its track, in both modes', () => {
  for (const [mode, open] of Object.entries(MODES)) {
    const row = mode === 'circular' ? circularRow : linearRow;
    const { state, slots, setRenderer, issue } = open([
      row('features', 'features', {}, mode === 'circular' ? 'inside' : 'overlay'),
      row('density_genes', 'feature_density', { track: 'genes' }), row('sp', 'spacer')
    ]);
    state.adv.feature_density_tracks = [{ id: 'genes' }, { id: 'ltr' }];
    setRenderer(slots()[1], 'spacer');
    assert.deepEqual(slots()[1].params, {}, `${mode}: density -> spacer`);
    assert.equal(issue(1), '', `${mode}: the former density row has no issue`);
    setRenderer(slots()[2], 'feature_density');
    assert.equal(slots()[2].params.track, 'genes', `${mode}: spacer -> density picks the first undrawn track`);
    setRenderer(slots()[1], 'feature_density');
    assert.equal(slots()[1].params.track, 'ltr', `${mode}: the next one picks the next undrawn track`);
  }
});

// #1836 review r1 finding 4: Use custom stack builds a stack nobody placed (here the mode's stack of an empty list) from
// the simple controls, with a row per feature density track; it adds no row to a stack the user changed (an edit placed
// it), so density rows the user deleted do not come back (as PD-OI-058 decides for Depth rows).
test('Use custom stack adds feature density rows only to the stack no Session saved, in both modes', () => {
  for (const [mode, open] of Object.entries(MODES)) {
    const row = mode === 'circular' ? circularRow : linearRow;
    const own = [row('features', 'features', {}, mode === 'circular' ? 'inside' : 'overlay'), row('sp', 'spacer')];
    const edited = open(own);
    edited.state.adv.feature_density_tracks = [{ id: 'genes' }];
    edited.turnOn(false);
    edited.turnOn(true);
    assert.deepEqual(edited.slots().map(({ id }) => id), ['features', 'sp'], `${mode}: a stack the user changed keeps its rows`);

    const unsaved = open([]);
    unsaved.state.adv.feature_density_tracks = [{ id: 'genes' }];
    unsaved.editor[mode === 'circular' ? 'normalizeCircularTrackSlots' : 'normalizeLinearTrackSlots'](unsaved.state.activeDrawing());
    unsaved.turnOn(false);
    unsaved.turnOn(true);
    const ids = unsaved.slots().map(({ id }) => id);
    assert.equal(ids[ids.indexOf('features') + 1], 'density_genes', `${mode}: ${JSON.stringify(ids)}`);
  }
});

// #1836 CI round 3: a new Linear drawing holds the stack its contract default gives (no GC rows), not the stack a
// Load reads from an empty list; Use custom stack builds that stack too from the simple controls, so the rows match
// what the simple stack draws (here GC content and skew on) and a feature density row follows the features row.
test('Use custom stack builds a new Linear drawing\'s stack from the simple controls, with the feature density rows', () => {
  for (const normalizeFirst of [false, true]) {
    const fresh = MODES.linear(createDefaultAdv('linear').linear_track_slots);
    fresh.state.adv.feature_density_tracks = [{ id: 'genes' }];
    if (normalizeFirst) fresh.editor.normalizeLinearTrackSlots(fresh.state.activeDrawing());
    fresh.turnOn(false);
    fresh.turnOn(true);
    const ids = fresh.slots().map(({ id }) => id);
    assert.deepEqual(ids, ['features', 'density_genes', 'gc_content', 'gc_skew'], `normalized first: ${normalizeFirst}`);
  }
});

// OV-3696: only an edit of a custom stack places it (pins its Axis index and the sides that index gives). Hide GC
// Content, a Depth file, the stack editor's reads and the normalizer the other sections call leave a stack nobody
// placed as a new drawing holds it, so the Load, which places only a stack the drawing draws or an edit placed, gives
// it back as the page held it. An edit in the stack editor, such as Duplicate, places it.
for (const mode of ['circular', 'linear']) {
  test(`${mode}: what is no edit of the stack leaves a stack nobody placed unplaced (OV-3696)`, async () => {
    const opened = MODES[mode](createDefaultAdv(mode)[`${mode}_track_slots`]);
    const drawing = opened.state.activeDrawing();
    drawing.adv[`${mode}_track_slots_enabled`] = false;
    drawing.adv[`${mode}_track_slots_axis_index`] = null;
    const placements = () => ({
      axis: drawing.adv[`${mode}_track_slots_axis_index`],
      rows: opened.slots().filter(({ renderer }) => renderer !== 'depth')
        .map(({ id, side, params }) => [id, side ?? null, params?.lane_direction ?? null])
    });
    const unplaced = placements();
    if (mode === 'circular') {
      await opened.editor.setCircularGcSuppressed(true);
      opened.editor.circularTrackStackEntries();
      opened.editor.canMoveCircularTrackSlotOutside(0);
      opened.editor.canMoveCircularTrackSlot(0, 1);
      opened.editor.normalizeCircularTrackSlots(drawing);
      opened.editor.changeCircularDepthSources(drawing, () => { drawing.files.c_depth = [depthFile]; });
    } else {
      opened.editor.linearTrackStackEntries();
      opened.editor.canMoveLinearTrackSlotAbove(0);
      opened.editor.canMoveLinearTrackSlot(0, 1);
      opened.editor.normalizeLinearTrackSlots(drawing);
      opened.editor.changeLinearDepthSources(drawing, () => { opened.state.linearSeqs[0].depth = [depthFile]; });
    }
    assert.equal(opened.slots().some(({ renderer }) => renderer === 'depth'), true, `${mode}: the Depth file adds its row`);
    assert.deepEqual(placements(), unplaced, `${mode}: nothing placed the stack`);
    opened.duplicate(0);
    assert.notEqual(drawing.adv[`${mode}_track_slots_axis_index`], null, `${mode}: a Duplicate places the stack`);
  });
}

// Remove Depth series in a placed stack: the Axis index is lowered by the rows that leave before it and by no other row,
// so the rows that stay keep their sides (R10). A manual Depth row of the removed series (its own geometry, color or z)
// stays, turned off and renamed `disabled_depth_N`; it still counts as staying, and the features row keeps the Axis. A
// managed Depth row of the removed series leaves, and the Axis moves down by one. In both modes.
const REMOVAL_ROWS = {
  circular: { row: circularRow, offAxis: 'outside', features: () => circularRow('features', 'features', {}, 'inside'),
    after: () => circularRow('gc_skew', 'dinucleotide_skew', { nt: 'GC' }, 'inside'), geometry: { width: '6' } },
  linear: { row: linearRow, offAxis: 'above', features: () => linearRow('features', 'features', {}, 'overlay'),
    after: () => linearRow('gc_skew', 'dinucleotide_skew', { nt: 'GC' }, 'below'), geometry: { spacing: '6' } }
};
for (const mode of ['circular', 'linear']) {
  const { row, offAxis, features, after, geometry } = REMOVAL_ROWS[mode];
  const manual = { geometry, color: { params: { color: '#123456' } }, z: { z: 1 } };
  for (const [kind, extra] of Object.entries(manual)) {
    test(`${mode}: Remove Depth series keeps a placed Axis where a manual row of the series stays (${kind})`, () => {
      const second = { ...row('depth_2', 'depth', { track_index: 1, ...(extra.params ?? {}) }, offAxis), ...extra, params: { track_index: 1, ...(extra.params ?? {}) } };
      assert.equal(isDefaultManagedDepthSlot(second), false, `${kind}: the row is manual`);
      const opened = MODES[mode]([row('depth_1', 'depth', { track_index: 0 }, offAxis), second, features(), after()]);
      const drawing = opened.state.activeDrawing();
      drawing.adv[`${mode}_track_slots_axis_index`] = 2;
      drawing.adv.depth_tracks = [{}, {}];
      const remove = mode === 'circular' ? opened.editor.removeCircularDepthSeriesRows : opened.editor.removeLinearDepthSeriesRows;
      remove(drawing, 1, 1);
      if (mode === 'circular') opened.editor.normalizeCircularTrackSlots(drawing);
      else opened.editor.normalizeLinearTrackSlots(drawing);
      assert.deepEqual(opened.slots().map(({ id, enabled }) => [id, enabled]),
        [['depth_1', true], ['disabled_depth_2', false], ['features', true], ['gc_skew', true]]);
      assert.equal(drawing.adv[`${mode}_track_slots_axis_index`], 2, `${kind}: the Axis stays below the rows that stay`);
      assert.equal(opened.slots()[2].side, features().side, `${kind}: the features row keeps its side`);
    });
  }
  test(`${mode}: Remove Depth series lowers a placed Axis by the managed row that leaves`, () => {
    const opened = MODES[mode]([row('depth_1', 'depth', { track_index: 0 }, offAxis), row('depth_2', 'depth', { track_index: 1 }, offAxis),
      features(), after()]);
    const drawing = opened.state.activeDrawing();
    drawing.adv[`${mode}_track_slots_axis_index`] = 2;
    drawing.adv.depth_tracks = [{}, {}];
    (mode === 'circular' ? opened.editor.removeCircularDepthSeriesRows : opened.editor.removeLinearDepthSeriesRows)(drawing, 1, 1);
    assert.deepEqual(opened.slots().map(({ id }) => id), ['depth_1', 'features', 'gc_skew']);
    assert.equal(drawing.adv[`${mode}_track_slots_axis_index`], 1);
  });
  // A managed row of a series beyond the count that stays (a stale third row with two series) leaves with the removal
  // too, so it lowers the Axis as well.
  test(`${mode}: Remove Depth series lowers a placed Axis by a managed row of a series beyond the kept count`, () => {
    const opened = MODES[mode]([row('depth_1', 'depth', { track_index: 0 }, offAxis), row('depth_2', 'depth', { track_index: 1 }, offAxis),
      row('depth_3', 'depth', { track_index: 2 }, offAxis), features(), after()]);
    const drawing = opened.state.activeDrawing();
    drawing.adv[`${mode}_track_slots_axis_index`] = 3;
    drawing.adv.depth_tracks = [{}, {}];
    (mode === 'circular' ? opened.editor.removeCircularDepthSeriesRows : opened.editor.removeLinearDepthSeriesRows)(drawing, 0, 1);
    const ids = opened.slots().map(({ id }) => id);
    assert.equal(ids.filter((id) => id.startsWith('depth_')).length, 1, `${mode}: one Depth row stays`);
    assert.equal(drawing.adv[`${mode}_track_slots_axis_index`], 1);
    assert.equal(ids.indexOf('features'), 1, `${mode}: the features row keeps the Axis`);
    assert.equal(opened.slots()[1].side, features().side);
  });
}

// A drawn stack whose Axis index is unset (a Session that saved none; the Load keeps it unset) is checked about the
// index Generate places it about, read from its features row as the slot model reads it: the stack panel shows the
// issues it shows with that index pinned, and none here. A disabled features row before the drawn one is where a
// second reading of the unset index (one that skips disabled rows) placed the Axis elsewhere, in both modes.
test('the stack panel checks a drawn stack with an unset Axis index about the index Generate places it about', () => {
  const placedAxis = {
    circular: () => placeCircularTrackStack([
      { id: 'old_features', renderer: 'features', enabled: false, params: { lane_direction: 'split' } },
      { id: 'gc_content', renderer: 'gc_content', enabled: true, params: {} },
      { id: 'features', renderer: 'features', enabled: true, params: { lane_direction: 'inside' } },
      { id: 'gc_skew', renderer: 'gc_skew', enabled: true, params: {} }
    ], 'GC', 'tuckin', null),
    linear: () => {
      const slots = applyLinearTrackOrderPlacements([
        { ...linearRow('old_features', 'features', {}, 'below'), enabled: false },
        linearRow('gc_content', 'gc_content', {}, 'above'),
        linearRow('features', 'features', {}, 'overlay'),
        linearRow('gc_skew', 'gc_skew', {}, 'below')
      ], null, 'GC', 'middle');
      return { slots, axisIndex: resolveLinearTrackAxisIndex(slots, null) };
    }
  };
  const differences = [];
  for (const mode of ['circular', 'linear']) {
    const { slots, axisIndex } = placedAxis[mode]();
    const issuesWith = (axis) => {
      const editor = MODES[mode](slots);
      editor.state.adv[`${mode}_track_slots_axis_index`] = axis;
      return editor.slots().map((_slot, index) => editor.issue(index));
    };
    const pinned = issuesWith(axisIndex);
    assert.deepEqual(pinned.filter(Boolean), [], `${mode}: no issue about the placed index ${axisIndex}`);
    const unset = issuesWith(null);
    if (JSON.stringify(unset) !== JSON.stringify(pinned)) differences.push(`${mode}: ${JSON.stringify(unset.filter(Boolean))}`);
  }
  assert.deepEqual(differences, []);
});

// OV-3926: Use custom stack builds a stack nobody placed (`placesTrackStack` false) from the simple controls, so the
// custom stack draws what the simple layout drew, also after a Depth file added its row to the stack: the features row
// where the Track layout draws it (Linear), the GC rows the simple controls draw, and a row per feature density track
// (here one added before the Depth file, when the stack still was a new drawing's). Its rows, order and sides are those
// Reset builds. A stack an edit placed keeps its rows and sides. In both modes.
const PRESETS = { circular: ['tuckin', 'middle', 'spreadout'], linear: ['above', 'middle', 'below'] };
const presetOf = (mode, preset) => (mode === 'circular' ? { track_type: preset } : { linear_track_layout: preset });
const addDepthFile = (opened, mode) => {
  const drawing = opened.state.activeDrawing();
  if (mode === 'circular') opened.editor.changeCircularDepthSources(drawing, () => { drawing.files.c_depth = [depthFile]; });
  else opened.editor.changeLinearDepthSources(drawing, () => { opened.state.linearSeqs[0].depth = [depthFile]; });
};
const stackShape = (opened, mode) => ({
  axis: opened.state.activeDrawing().adv[`${mode}_track_slots_axis_index`],
  rows: opened.slots().map(({ id, renderer, enabled, side, params }) => [id, renderer, enabled, side ?? null, params?.lane_direction ?? null])
});
/** A new drawing's stack in `preset`, Use custom stack off, with a feature density track and then a Depth file. */
const unplacedWithDepth = (mode, preset) => {
  const opened = MODES[mode](createDefaultAdv(mode)[`${mode}_track_slots`]);
  const drawing = opened.state.activeDrawing();
  Object.assign(drawing.form, presetOf(mode, preset));
  drawing.adv[`${mode}_track_slots_enabled`] = false;
  drawing.adv[`${mode}_track_slots_axis_index`] = null;
  drawing.adv.feature_density_tracks = [{ id: 'genes' }];
  addDepthFile(opened, mode);
  return opened;
};
for (const mode of ['circular', 'linear']) {
  for (const preset of PRESETS[mode]) {
    test(`${mode} ${preset}: Use custom stack builds a stack nobody placed from the simple controls, with its Depth row (OV-3926)`, () => {
      const opened = unplacedWithDepth(mode, preset);
      assert.equal(opened.state.activeDrawing().adv[`${mode}_track_slots_axis_index`], null, 'the Depth file places no stack');
      const depthParams = () => opened.slots().find(({ renderer }) => renderer === 'depth')?.params;
      assert.deepEqual(depthParams(), { track_index: 0 }, 'the Depth file adds its row');
      opened.turnOn(true);
      assert.deepEqual(depthParams(), { track_index: 0 }, 'the built Depth row stores the series it draws, as the row the file added');
      const turnedOn = stackShape(opened, mode);
      const renderers = turnedOn.rows.map(([, renderer]) => renderer);
      if (mode === 'linear') {
        const features = turnedOn.rows.find(([, renderer]) => renderer === 'features');
        assert.equal(features[3], preset === 'middle' ? 'overlay' : preset, 'the features row is where the Track layout draws it');
        assert.deepEqual(renderers.filter((renderer) => renderer.startsWith('dinucleotide')), ['dinucleotide_content', 'dinucleotide_skew'],
          'the GC rows Show GC content and skew draw');
      }
      assert.equal(renderers.includes('depth'), true, 'the Depth row stays');
      assert.equal(renderers.includes('feature_density'), true, 'the feature density track the simple stack drew');
      opened.reset();
      assert.deepEqual(turnedOn, stackShape(opened, mode), 'the stack Reset builds from the simple controls');
    });
  }
  test(`${mode}: Use custom stack keeps a placed stack as it is (OV-3926)`, () => {
    const opened = unplacedWithDepth(mode, PRESETS[mode][0]);
    opened.duplicate(0);
    opened.turnOn(false);
    const placed = stackShape(opened, mode);
    assert.notEqual(placed.axis, null, 'the Duplicate placed the stack');
    opened.turnOn(true);
    assert.deepEqual(stackShape(opened, mode), placed);
  });
  // A stack the request drew with an unset Axis index (a Load keeps it unset) holds the user's rows; turned off, it
  // stays placed, so turned on again it keeps them instead of being built from the simple controls.
  test(`${mode}: Use custom stack off and on keeps a drawn stack whose Axis index is unset (OV-3926)`, () => {
    const opened = MODES[mode](ROWS[mode]());
    const drawing = opened.state.activeDrawing();
    drawing.adv[`${mode}_track_slots_axis_index`] = null;
    const drawn = stackShape(opened, mode);
    opened.turnOn(false);
    // Circular: the features row lies outside, so the Axis follows it; Linear: the features row is on the Axis.
    const readsAs = { circular: 1, linear: 0 }[mode];
    assert.equal(drawing.adv[`${mode}_track_slots_axis_index`], readsAs, 'turned off, the stack keeps the index its rows read as');
    opened.turnOn(true);
    assert.deepEqual(stackShape(opened, mode).rows, drawn.rows);
  });
}
// OV-3926: the stack Use custom stack builds stores the series of its one Depth row, so the readers that give a row
// with no series one by its place (Generate's placement, Add Depth) read the row as the editor shows it.
const depthRowsOf = (opened) => opened.slots().filter(({ renderer }) => renderer === 'depth');
const twoDepthFiles = (opened) => {
  const drawing = opened.state.activeDrawing();
  opened.editor.changeCircularDepthSources(drawing, () => {
    drawing.files.c_depth = [depthFile, { name: 'b.depth.tsv', size: 1, lastModified: 2 }];
  });
};
test('circular: a second Depth file whose row is moved above the built Depth row draws both series (OV-3926)', () => {
  const opened = unplacedWithDepth('circular', 'tuckin');
  opened.turnOn(true);
  twoDepthFiles(opened);
  const ids = opened.slots().map(({ id }) => id);
  const [first, second] = depthRowsOf(opened);
  opened.editor.moveCircularTrackSlot(ids.indexOf(second.id), ids.indexOf(first.id));
  const drawing = opened.state.activeDrawing();
  const placed = placeCircularStackForGenerate({ slots: opened.slots(), nt: drawing.adv.nt, trackType: drawing.form.track_type,
    axisIndex: drawing.adv.circular_track_slots_axis_index, form: drawing.form });
  const drawnSeries = placed.slots.filter(({ renderer, enabled }) => renderer === 'depth' && enabled !== false)
    .map(({ params }) => params?.track_index);
  assert.deepEqual(drawnSeries, [1, 0]);
});
test('circular: Add Depth beside the built Depth row takes the series no row draws (OV-3926)', () => {
  const opened = unplacedWithDepth('circular', 'tuckin');
  opened.turnOn(true);
  twoDepthFiles(opened);
  const secondSeries = depthRowsOf(opened).find(({ params }) => params?.track_index === 1);
  secondSeries.enabled = false;
  opened.editor.addCircularTrackSlot('depth');
  assert.deepEqual(depthRowsOf(opened).map(({ params }) => params?.track_index), [0, 1, 1]);
});

// OV-3926: an edit of a row of a stack nobody placed places it (`trackStackPlacedByRowEdit`): its Axis index is set to
// the index the rows read as, so Use custom stack turned on keeps the edit instead of building the stack again from
// the simple controls. A field of a row places it through the row group's listener (`<mode>TrackRowGroupEvent`,
// index.html) when the edit changed the rows, whether the template writes the field (`v-model`) or a row setter does; a
// write no `change` follows (a clear-color button) places it from its setter. A placed stack is left as it is.
const offAndUnplaced = (mode) => {
  const opened = MODES[mode](createDefaultAdv(mode)[`${mode}_track_slots`]);
  const drawing = opened.state.activeDrawing();
  drawing.adv[`${mode}_track_slots_enabled`] = false;
  drawing.adv[`${mode}_track_slots_axis_index`] = null;
  return opened;
};
const rowOf = (opened, renderer) => opened.slots().find((slot) => slot.renderer === renderer);
/** A stack of `rows` with Use custom stack off that nobody placed. */
const offWith = (mode, rows) => {
  const opened = MODES[mode](rows);
  const adv = opened.state.activeDrawing().adv;
  adv[`${mode}_track_slots_enabled`] = false;
  adv[`${mode}_track_slots_axis_index`] = null;
  return opened;
};
/**
 * A field whose own handler writes the row on each `input` (a row setter): focus, one `input` per value, the `change`
 * the browser fires only when the value differs from the one at focus (`changed`), then the focus leaves.
 */
const typeInto = async (fire, values, write, changed) => {
  const field = controlElement('INPUT', 'text');
  fire('focusin', field);
  await settle();
  for (const value of values) fire('input', field, () => write(value));
  if (changed) fire('change', field);
  fire('focusout', field);
};
/** The Legend label setter of a Depth row, as the composition root builds it (app/depth-tracks.js). */
const depthLegendLabel = async (opened, mode) => {
  globalThis.window ??= { Vue: loadPageVue() };
  const { createDepthSeriesEdits } = await import(pathToFileURL(join(repoRoot, 'gbdraw', 'web', 'js', 'app', 'depth-tracks.js')));
  const { setDepthTrackLegendLabelForSlot } = createDepthSeriesEdits({
    state: opened.state, mode: { value: mode }, sessionOperationAvailability: () => null,
    retireLegendStylesOfUnnamedCaptions: (_drawing, change) => change()
  });
  return (value) => setDepthTrackLegendLabelForSlot(rowOf(opened, 'depth'), value);
};
const withDepthFile = (mode) => {
  const opened = offAndUnplaced(mode);
  addDepthFile(opened, mode);
  return opened;
};
const indexHtml = await readFile(join(repoRoot, 'gbdraw', 'web', 'index.html'), 'utf8');
/**
 * The row group of a mode's stack panel in index.html: where its element starts and ends, and the listeners its open
 * tag declares (`@type[.capture]="name($event)"`), each calling the editor function of that name as Vue would.
 */
const rowGroupOf = (mode) => {
  const at = indexHtml.indexOf(`v-for="entry in ${mode}TrackStackEntries()"`);
  assert.notEqual(at, -1, `${mode}: the row group`);
  const start = indexHtml.lastIndexOf('<div', at);
  const openTag = indexHtml.slice(start, indexHtml.indexOf('>', at) + 1);
  const listeners = [...openTag.matchAll(/@([a-z]+)((?:\.[a-z]+)*)="([A-Za-z]+)\(\$event\)"/g)]
    .map(([, type, modifiers, name]) => ({ type, capture: modifiers.split('.').includes('capture'), name }));
  const tags = /<div\b|<\/div>/g;
  tags.lastIndex = start;
  let depth = 0;
  for (let tag = tags.exec(indexHtml); tag; tag = tags.exec(indexHtml)) {
    depth += tag[0] === '</div>' ? -1 : 1;
    if (depth === 0) return { start, end: tags.lastIndex, listeners };
  }
  return assert.fail(`${mode}: the row group is not closed`);
};
/** A control element as the History input adapter reads it: its tag, type and name; `closest` finds only itself. */
const controlElement = (tagName, type = '') => {
  const element = {
    tagName, type, disabled: false, checked: false, value: '', ownerDocument: { activeElement: null },
    getAttribute: (name) => (name === 'aria-label' ? `${tagName} ${type}`.trim() : null),
    closest: (selector) => (selector.split(',').map((part) => part.trim()).includes(tagName.toLowerCase()) ? element : null)
  };
  return element;
};
/**
 * One row group of the shown stack under the app root. `fire` dispatches an event at a control inside it as a browser
 * does: the root's and the group's capture listeners, the control's own handler (`act`: what the template binds on the
 * control), then the group's and the root's bubbling listeners. `history` attaches the History input adapter to the
 * root (app/history-inputs.js), as the page does.
 */
const rowPage = async (opened, mode, history = null) => {
  const { setupHistoryInputs } = await import(pathToFileURL(join(tempRoot, 'app', 'history-inputs.js')));
  const root = { tagName: 'DIV', listeners: [] };
  root.addEventListener = (type, run, capture = false) => root.listeners.push({ type, capture, run });
  root.removeEventListener = () => {};
  if (history) setupHistoryInputs({ root, history, nextTick: () => Promise.resolve() });
  const group = { tagName: 'DIV' };
  const listeners = rowGroupOf(mode).listeners.map(({ type, capture, name }) => ({ type, capture, run: (event) => opened.editor[name](event) }));
  const fire = (type, control, act = () => {}) => {
    const event = { type, target: control, currentTarget: null, eventPhase: 0 };
    const call = (list, capture, currentTarget, phase) => list.filter((listener) => listener.type === type && listener.capture === capture)
      .forEach((listener) => { Object.assign(event, { currentTarget, eventPhase: phase }); listener.run(event); });
    call(root.listeners, true, root, 1);
    call(listeners, true, group, 1);
    Object.assign(event, { currentTarget: control, eventPhase: 2 });
    act(event);
    call(listeners, false, group, 3);
    call(root.listeners, false, root, 3);
  };
  return { fire };
};
const settle = () => new Promise((resolve) => setTimeout(resolve, 5));
/** A write of a row field in the `change` the row group hears: the template's own (`v-model` on a select or checkbox) or a row setter's. */
const templateWrite = async (opened, mode, renderer, write) => {
  const { fire } = await rowPage(opened, mode);
  fire('change', controlElement('SELECT'), () => write(rowOf(opened, renderer)));
};
const ROW_EDITS = [
  ['circular', 'the GC skew row\'s positive color', (opened) => templateWrite(opened, 'circular', 'dinucleotide_skew', (row) => opened.editor.setCircularTrackSlotSkewColor(row, 'positive_color', '#123456')),
    (opened) => rowOf(opened, 'dinucleotide_skew')?.params?.positive_color, '#123456'],
  ['circular', 'the GC content row\'s Legend label', (opened) => templateWrite(opened, 'circular', 'dinucleotide_content', (row) => { row.params = { ...row.params, legend_label: 'My GC' }; }),
    (opened) => rowOf(opened, 'dinucleotide_content')?.params?.legend_label, 'My GC'],
  ['circular', 'the GC skew row\'s ID', (opened) => templateWrite(opened, 'circular', 'dinucleotide_skew', (row) => { row.id = 'my_skew'; }),
    (opened) => rowOf(opened, 'dinucleotide_skew')?.id, 'my_skew'],
  ['linear', 'the features row\'s Show labels', (opened) => templateWrite(opened, 'linear', 'features', (row) => { row.params = { ...row.params, show_labels: false }; }),
    (opened) => rowOf(opened, 'features')?.params?.show_labels, false],
  ['linear', 'the features row\'s ID', (opened) => templateWrite(opened, 'linear', 'features', (row) => { row.id = 'genes'; }),
    (opened) => rowOf(opened, 'features')?.id, 'genes'],
  // A size field is the row's only change from the stack a new drawing holds (OV-4065).
  ['circular', 'the features row\'s Width', (opened) => templateWrite(opened, 'circular', 'features', (row) => opened.editor.updateCircularTrackSlotMeasure(row, 'width', 30)),
    (opened) => rowOf(opened, 'features')?.width, 30],
  ['circular', 'the GC content row\'s Inner gap', (opened) => templateWrite(opened, 'circular', 'dinucleotide_content', (row) => opened.editor.updateCircularTrackSlotGap(row, 'inner_gap_px', '4')),
    (opened) => rowOf(opened, 'dinucleotide_content')?.inner_gap_px, '4'],
  ['linear', 'the features row\'s Height', (opened) => templateWrite(opened, 'linear', 'features', (row) => opened.editor.setLinearTrackSlotHeight(row, '30')),
    (opened) => rowOf(opened, 'features')?.height, '30'],
  ['linear', 'the features row\'s Spacing', (opened) => templateWrite(opened, 'linear', 'features', (row) => { row.spacing = '6'; }),
    (opened) => rowOf(opened, 'features')?.spacing, '6']
];
for (const [mode, field, edit, read, expected] of ROW_EDITS) {
  test(`${mode}: an edit of ${field} while Use custom stack is off places the stack, and Use custom stack keeps it (OV-3926)`, async () => {
    const opened = offAndUnplaced(mode);
    await edit(opened);
    const axis = opened.state.activeDrawing().adv[`${mode}_track_slots_axis_index`];
    assert.equal(Number.isInteger(axis), true, `the edit sets the Axis index the rows read as: ${axis}`);
    opened.turnOn(true);
    assert.deepEqual(read(opened), expected);
  });
}
for (const mode of ['circular', 'linear']) {
  test(`${mode}: the Legend label of a Depth row a Depth file added places the stack; Use custom stack keeps it (OV-3926)`, async () => {
    const opened = withDepthFile(mode);
    assert.equal(opened.state.activeDrawing().adv[`${mode}_track_slots_axis_index`], null, 'the Depth file places no stack');
    const write = await depthLegendLabel(opened, mode);
    await templateWrite(opened, mode, 'depth', () => write('Reads'));
    assert.equal(Number.isInteger(opened.state.activeDrawing().adv[`${mode}_track_slots_axis_index`]), true, 'the edit places the stack');
    opened.turnOn(true);
    assert.equal(rowOf(opened, 'depth')?.params?.legend_label, 'Reads');
  });
  test(`${mode}: an edit of a row leaves a placed stack as it is (OV-3926)`, async () => {
    const opened = MODES[mode](ROWS[mode]());
    const drawing = opened.state.activeDrawing();
    drawing.adv[`${mode}_track_slots_axis_index`] = null;
    await templateWrite(opened, mode, 'dinucleotide_skew', (row) => { row.params = { ...row.params, nt: 'AT' }; });
    opened.editor[mode === 'circular' ? 'clearCircularTrackSlotSkewColor' : 'clearLinearTrackSlotSkewColor'](rowOf(opened, 'dinucleotide_skew'), 'positive_color');
    assert.deepEqual([rowOf(opened, 'dinucleotide_skew')?.params, drawing.adv[`${mode}_track_slots_axis_index`]], [{ nt: 'AT' }, null],
      'a drawn stack keeps its unset index');
  });
  test(`${mode}: Feature density Add after a row edit while Use custom stack is off puts its row; Use custom stack keeps both (OV-3926)`, async () => {
    const { createFeatureDensityTrackEditor } = await import(pathToFileURL(join(tempRoot, 'app', 'feature-density-tracks.js')));
    const { createAskingStackPorts } = await import(pathToFileURL(join(tempRoot, 'app', 'track-slot-edits.js')));
    const opened = offAndUnplaced(mode);
    const drawing = opened.state.activeDrawing();
    drawing.adv.features = ['CDS'];
    await templateWrite(opened, mode, 'features', (row) => { row.params = { ...row.params, show_labels: false }; });
    const { askingStackPorts } = createAskingStackPorts({
      askChoice: async () => 'hide', runUndoable: (_label, fn) => fn(), busy: () => null, shownDrawing: () => drawing
    });
    const densityEditor = createFeatureDensityTrackEditor({
      shownDrawing: () => drawing, busy: () => null, askingStackPorts, changeTrackLayout: (apply) => apply(),
      normalizeStack: (each) => (mode === 'circular' ? opened.editor.normalizeCircularTrackSlots(each) : opened.editor.normalizeLinearTrackSlots())
    });
    densityEditor.addFeatureDensityTrack();
    assert.equal(rowOf(opened, 'feature_density')?.params?.track, 'track', 'the edited stack gets the track\'s row');
    opened.turnOn(true);
    assert.equal(rowOf(opened, 'features')?.params?.show_labels, false, 'the edit is kept');
    assert.equal(rowOf(opened, 'feature_density')?.params?.track, 'track');
  });
}
// Every field of a stack row that the template writes itself (`v-model` on `entry.slot`) sits inside the row group,
// whose listener places the stack when such a field changed the rows (`stackRowEdits`; OV-3926).
test('index.html: every v-model of a stack row lies inside a row group whose listener places the stack (OV-3926)', () => {
  const groups = ['linear', 'circular'].map((mode) => {
    const group = rowGroupOf(mode);
    const listener = `${mode}TrackRowGroupEvent`;
    assert.deepEqual(group.listeners, [
      { type: 'input', capture: true, name: listener }, { type: 'change', capture: true, name: listener },
      { type: 'change', capture: false, name: listener }, { type: 'focusout', capture: false, name: listener }
    ], `${mode}: the row group's listeners`);
    return group;
  });
  const writes = [...indexHtml.matchAll(/v-model(?:\.[a-z]+)*="entry\.slot\b[^"]*"/g)];
  assert.ok(writes.length >= 2, 'the row fields the template writes');
  const outside = writes.filter(({ index }) => !groups.some(({ start, end }) => index > start && index < end)).map(([write]) => write);
  assert.deepEqual(outside, []);
});

// OV-3926: the row group places a stack nobody placed only when an edit changed the stack's rows: an entry the field
// refuses, a typed value that writes the row as it was, and a row switch that asks first place nothing at their
// change. A confirmed asked switch places the stack inside its own History step; Cancel changes nothing.
/** A History over the shown stack's rows and its Axis index, at its baseline. */
const stackHistory = async (opened, mode) => {
  const { createHistoryManager } = await import('../../gbdraw/web/js/services/history.js');
  const adv = () => opened.state.activeDrawing().adv;
  const history = createHistoryManager({
    buildIntent: () => structuredClone({ slots: opened.slots(), axis: adv()[`${mode}_track_slots_axis_index`] }),
    applyIntent: (intent) => {
      opened.slots().splice(0, Infinity, ...structuredClone(intent.slots));
      adv()[`${mode}_track_slots_axis_index`] = intent.axis;
    },
    buildCheckpoint: () => ({}), applyCheckpoint: () => {}
  });
  await history.initializeIntentBaseline();
  return history;
};
const axisOf = (opened, mode) => opened.state.activeDrawing().adv[`${mode}_track_slots_axis_index`];
/** A stack whose GC content row another row reaches, Use custom stack off and nobody placed it, with History. */
const unplacedReaching = async (mode) => {
  const opened = MODES[mode](REACH_ROWS[mode](), { showDepth: true, depthFiles: [depthFile] });
  const adv = opened.state.activeDrawing().adv;
  adv[`${mode}_track_slots_enabled`] = false;
  adv[`${mode}_track_slots_axis_index`] = null;
  return { opened, history: await stackHistory(opened, mode) };
};
/** The row switch of the GC content row turned off through the row group, as the composition root wraps it. */
const askedSwitchOff = async (opened, mode, history) => {
  const { createChoicePrompt } = await import(pathToFileURL(join(tempRoot, 'app', 'app-messages.js')));
  const { ask, resolve } = createChoicePrompt({ reactive: (value) => value });
  const setEnabled = askingTrackRowSwitch({ askChoice: ask, runUndoable: history.runUndoable, busy: () => null, rows: opened.slots, mode },
    opened.editor[mode === 'circular' ? 'setCircularTrackSlotEnabled' : 'setLinearTrackSlotEnabled']);
  const { fire } = await rowPage(opened, mode, history);
  let pending = null;
  fire('change', controlElement('INPUT', 'checkbox'), (event) => { pending = setEnabled(opened.slots().find((slot) => slot.id === 'gc_content'), false, event); });
  await settle();
  return async (choice) => {
    resolve(choice);
    await pending;
    await settle();
  };
};
const switched = (opened) => opened.slots().filter((slot) => ['gc_content', 'tint'].includes(slot.id)).map((slot) => slot.enabled);
for (const mode of ['circular', 'linear']) {
  test(`${mode}: Cancel of an asked row switch while Use custom stack is off changes nothing, not the Axis index either (OV-3926)`, async () => {
    const { opened, history } = await unplacedReaching(mode);
    const answer = await askedSwitchOff(opened, mode, history);
    await answer('cancel');
    assert.deepEqual([switched(opened), axisOf(opened, mode), history.getUndoCount()], [[true, true], null, 0]);
  });
  test(`${mode}: a confirmed asked row switch while Use custom stack is off is one History step with the Axis index it places (OV-3926)`, async () => {
    const { opened, history } = await unplacedReaching(mode);
    const answer = await askedSwitchOff(opened, mode, history);
    assert.deepEqual([axisOf(opened, mode), history.getUndoCount()], [null, 0], 'nothing is written before the answer');
    await answer('hide');
    const placed = axisOf(opened, mode);
    assert.deepEqual([switched(opened), Number.isInteger(placed), history.getUndoCount()], [[false, false], true, 1]);
    await history.undo();
    assert.deepEqual([switched(opened), axisOf(opened, mode)], [[true, true], null], 'one Undo turns both rows on and unplaces the stack');
    await history.redo();
    assert.deepEqual([switched(opened), axisOf(opened, mode)], [[false, false], placed], 'Redo applies both again');
  });
}
test('circular: a refused Depth track index or size entry while Use custom stack is off places nothing; Use custom stack keeps the feature density row (OV-3926)', async () => {
  const opened = unplacedWithDepth('circular', 'tuckin');
  const { fire } = await rowPage(opened, 'circular');
  // "abc" in the Depth row's track index: the field keeps the row as it was, the native events still bubble.
  const trackIndex = controlElement('INPUT', 'text');
  for (const type of ['focusin', 'input', 'change', 'focusout']) fire(type, trackIndex);
  // A size field refuses its entry the same way.
  const width = controlElement('INPUT', 'text');
  for (const type of ['focusin', 'input', 'change', 'focusout']) fire(type, width);
  assert.equal(axisOf(opened, 'circular'), null, 'the refused entries place no stack');
  opened.turnOn(true);
  assert.equal(opened.slots().some(({ renderer }) => renderer === 'feature_density'), true, 'the stack is built from the simple controls');
});
test('linear: an ID typed with a trailing space while Use custom stack is off places nothing; Use custom stack builds the stack (OV-3926)', async () => {
  const opened = unplacedWithDepth('linear', 'above');
  const { fire } = await rowPage(opened, 'linear');
  const id = controlElement('INPUT', 'text');
  fire('focusin', id);
  // v-model.trim writes the ID the row already has.
  fire('input', id, () => { rowOf(opened, 'features').id = 'features '.trim(); });
  fire('change', id);
  fire('focusout', id);
  assert.equal(axisOf(opened, 'linear'), null, 'the row is as it was, so the stack stays unplaced');
  opened.turnOn(true);
  assert.equal(opened.slots().some(({ renderer }) => renderer === 'feature_density'), true, 'the stack is built from the simple controls');
});

/**
 * The fields whose handler is a row setter called on `input` (index.html): the mode, the field, the stack it edits, its
 * writer, a typed value and the value the field showed, and the reader of the field.
 */
const SETTER_FIELDS = [
  ['linear', 'the features row\'s Height', () => offAndUnplaced('linear'),
    async (opened) => (value) => opened.editor.setLinearTrackSlotHeight(rowOf(opened, 'features'), value), ['30', ''],
    (opened) => rowOf(opened, 'features')?.height],
  ...['circular', 'linear'].map((mode) => [mode, 'the GC skew row\'s positive color', () => offWith(mode, ROWS[mode]()),
    async (opened) => (value) => opened.editor[mode === 'circular' ? 'setCircularTrackSlotSkewColor' : 'setLinearTrackSlotSkewColor'](
      rowOf(opened, 'dinucleotide_skew'), 'positive_color', value), ['#123456', '#ff0000'],
    (opened) => rowOf(opened, 'dinucleotide_skew')?.params?.positive_color]),
  ['circular', 'the features row\'s Width', () => offAndUnplaced('circular'),
    async (opened) => (value) => opened.editor.updateCircularTrackSlotMeasure(rowOf(opened, 'features'), 'width', value), [30, null],
    (opened) => rowOf(opened, 'features')?.width],
  ['circular', 'the GC skew row\'s dinucleotide', () => offWith('circular', ROWS.circular()),
    async (opened) => (value) => opened.editor.setCircularTrackSlotNt(rowOf(opened, 'dinucleotide_skew'), value), ['AT', 'GC'],
    (opened) => rowOf(opened, 'dinucleotide_skew')?.params?.nt],
  ['linear', 'the annotations row\'s Lane gap', () => offWith('linear', [...ROWS.linear(), linearRow('annotations_1', 'annotations')]),
    async (opened) => (value) => opened.editor.setLinearAnnotationLaneGap(rowOf(opened, 'annotations'), value), ['5', ''],
    (opened) => rowOf(opened, 'annotations')?.params?.lane_gap_px],
  ...['circular', 'linear'].map((mode) => [mode, 'a Depth row\'s Legend label', () => withDepthFile(mode),
    (opened) => depthLegendLabel(opened, mode), ['Reads', ''], (opened) => rowOf(opened, 'depth')?.params?.legend_label])
];
for (const [mode, field, open, writer, [typed, shown]] of SETTER_FIELDS) {
  test(`${mode}: ${field} typed and typed back while Use custom stack is off leaves the rows, the Axis index and History as they were (OV-3926)`, async () => {
    const opened = open();
    const history = await stackHistory(opened, mode);
    const rows = JSON.stringify(opened.slots());
    const write = await writer(opened);
    const { fire } = await rowPage(opened, mode, history);
    await typeInto(fire, [typed, shown], write, false);
    await settle();
    await settle();
    assert.deepEqual([JSON.stringify(opened.slots()), axisOf(opened, mode), history.getUndoCount()], [rows, null, 0]);
  });
}

/** An edit of a row of a stack nobody placed, through the row group with History attached; `read` reads the field. */
const ONE_STEP_EDITS = [
  // A field whose handler is a row setter, typed and kept.
  ...SETTER_FIELDS.map(([mode, field, open, writer, [typed], read]) => [mode, `${field} (typed)`, open,
    async (opened, fire) => typeInto(fire, [typed], await writer(opened), true), read]),
  // A field whose handler is a row setter on `change` (the gap fields write on commit).
  ['circular', 'the GC content row\'s Inner gap', () => offAndUnplaced('circular'), async (opened, fire) => {
    const field = controlElement('INPUT', 'text');
    fire('focusin', field);
    await settle();
    fire('input', field);
    fire('change', field, () => opened.editor.updateCircularTrackSlotGap(rowOf(opened, 'dinucleotide_content'), 'inner_gap_px', '4'));
    fire('focusout', field);
  }, (opened) => rowOf(opened, 'dinucleotide_content')?.inner_gap_px],
  ['circular', 'a text field (the GC skew row\'s ID)', () => offAndUnplaced('circular'), async (opened, fire) => {
    const field = controlElement('INPUT', 'text');
    fire('focusin', field);
    await settle();
    fire('input', field, () => { rowOf(opened, 'dinucleotide_skew').id = 'my_skew'; });
    fire('change', field);
    fire('focusout', field);
  }, (opened) => rowOf(opened, 'dinucleotide_skew')?.id],
  ['linear', 'a text field (the features row\'s Spacing)', () => offAndUnplaced('linear'), async (opened, fire) => {
    const field = controlElement('INPUT', 'text');
    fire('focusin', field);
    await settle();
    fire('input', field, () => { rowOf(opened, 'features').spacing = '6'; });
    fire('change', field);
    fire('focusout', field);
  }, (opened) => rowOf(opened, 'features')?.spacing],
  ['circular', 'a select (the ticks row\'s label layout)', () => offAndUnplaced('circular'), async (opened, fire) => {
    fire('change', controlElement('SELECT'), () => { rowOf(opened, 'ticks').params.tick_label_layout = 'label_out_tick_in'; });
  }, (opened) => rowOf(opened, 'ticks')?.params?.tick_label_layout],
  ['linear', 'a checkbox (the features row\'s Show labels)', () => offAndUnplaced('linear'), async (opened, fire) => {
    fire('change', controlElement('INPUT', 'checkbox'), () => { const row = rowOf(opened, 'features'); row.params = { ...row.params, show_labels: false }; });
  }, (opened) => rowOf(opened, 'features')?.params?.show_labels],
  ...['circular', 'linear'].map((mode) => [mode, 'a clear-color button (the GC skew row\'s positive color)', () => offWith(mode, ROWS[mode]()), async (opened, fire) => {
    const clear = opened.editor[mode === 'circular' ? 'clearCircularTrackSlotSkewColor' : 'clearLinearTrackSlotSkewColor'];
    fire('click', controlElement('BUTTON'), () => clear(rowOf(opened, 'dinucleotide_skew'), 'positive_color'));
  }, (opened) => rowOf(opened, 'dinucleotide_skew')?.params?.positive_color])
];
for (const [mode, control, open, edit, read] of ONE_STEP_EDITS) {
  test(`${mode}: one Undo reverts ${control} edited while Use custom stack is off together with the Axis index it placed; Redo applies both (OV-3926)`, async () => {
    const opened = open();
    const history = await stackHistory(opened, mode);
    const before = read(opened);
    const { fire } = await rowPage(opened, mode, history);
    await edit(opened, fire);
    await settle();
    await settle();
    const edited = read(opened);
    const placed = axisOf(opened, mode);
    assert.notDeepEqual(edited, before, 'the edit changed the field');
    assert.deepEqual([Number.isInteger(placed), history.getUndoCount()], [true, 1], 'one step holds the edit and the Axis index');
    await history.undo();
    assert.deepEqual([read(opened), axisOf(opened, mode)], [before, null]);
    await history.redo();
    assert.deepEqual([read(opened), axisOf(opened, mode)], [edited, placed]);
  });
}

// OV-3926: a picker in a window of its own takes the focus from the page while the field keeps it, so the field hears
// a `focusout` between its `input` and its `change`. The rows kept at the first `input` still decide the `change`.
for (const mode of ['circular', 'linear']) {
  const setColor = (opened, value) => opened.editor[mode === 'circular' ? 'setCircularTrackSlotSkewColor' : 'setLinearTrackSlotSkewColor'](
    rowOf(opened, 'dinucleotide_skew'), 'positive_color', value);
  const readColor = (opened) => rowOf(opened, 'dinucleotide_skew')?.params?.positive_color;
  /** A color field and its page, the field focused; the window losing focus leaves the field the page's focus. */
  const colorField = () => {
    const field = controlElement('INPUT', 'color');
    const page = { activeElement: field };
    field.ownerDocument = page;
    return { field, page };
  };
  const pickWith = async (opened, steps) => {
    const history = await stackHistory(opened, mode);
    const { fire } = await rowPage(opened, mode, history);
    const { field, page } = colorField();
    fire('focusin', field);
    await settle();
    steps({ fire, field, page });
    await settle();
    await settle();
    return history;
  };
  test(`${mode}: a color picked while the picker's window holds the focus places the stack in one step, and Use custom stack keeps it (OV-3926)`, async () => {
    const opened = offWith(mode, ROWS[mode]());
    const history = await pickWith(opened, ({ fire, field }) => {
      fire('input', field, () => setColor(opened, '#123456'));
      fire('focusout', field);
      fire('change', field);
    });
    assert.deepEqual([Number.isInteger(axisOf(opened, mode)), history.getUndoCount()], [true, 1]);
    opened.turnOn(true);
    assert.equal(readColor(opened), '#123456');
  });
  test(`${mode}: a color picked back while the picker's window holds the focus leaves the rows, the Axis index and History as they were (OV-3926)`, async () => {
    const opened = offWith(mode, ROWS[mode]());
    const rows = JSON.stringify(opened.slots());
    const original = readColor(opened);
    const history = await pickWith(opened, ({ fire, field }) => {
      fire('input', field, () => setColor(opened, '#123456'));
      fire('focusout', field);
      fire('input', field, () => setColor(opened, original));
      fire('change', field);
    });
    assert.deepEqual([JSON.stringify(opened.slots()), axisOf(opened, mode), history.getUndoCount()], [rows, null, 0]);
  });
  test(`${mode}: a color picked after the focus left the field places the stack in one step (OV-3926)`, async () => {
    const opened = offWith(mode, ROWS[mode]());
    const history = await pickWith(opened, ({ fire, field, page }) => {
      page.activeElement = null;
      fire('focusout', field);
      fire('input', field, () => setColor(opened, '#111111'));
      fire('input', field, () => setColor(opened, '#123456'));
      fire('change', field);
    });
    assert.deepEqual([readColor(opened), Number.isInteger(axisOf(opened, mode)), history.getUndoCount()], ['#123456', true, 1]);
  });
}
