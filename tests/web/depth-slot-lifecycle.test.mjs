// Managed Depth row lifecycle (PD-OI-058, TR-02/TR-03, rule R10): one table
// runs through the Circular and the Linear editor. A Depth source change is the
// only transition that adds or removes managed rows; manual rows are never
// changed and report a row issue when their series has no source (PD-OI-083).
import assert from 'node:assert/strict';
import { cp, writeFile } from 'node:fs/promises';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import test from 'node:test';
import { withDrawings } from './helpers/drawing-state.mjs';
import { makeTempDir } from './helpers/temp-dir.cjs';

const repoRoot = process.cwd();
const tempRoot = await makeTempDir('gbdraw-depth-slot-lifecycle-');
for (const directory of ['app', 'utils', 'contracts']) {
  await cp(join(repoRoot, 'gbdraw', 'web', 'js', directory), join(tempRoot, directory), { recursive: true });
}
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

const { createCircularTrackSlotEditor } = await import(pathToFileURL(join(tempRoot, 'app', 'circular-track-slots.js')));
const { createLinearTrackSlotEditor } = await import(pathToFileURL(join(tempRoot, 'app', 'linear-track-slots.js')));
const { depthSlotTrackIndex } = await import(pathToFileURL(join(tempRoot, 'services', 'depth-track-state.js')));
const { placeCircularStackForGenerate } = await import(pathToFileURL(join(tempRoot, 'services', 'circular-track-slot-model.js')));
const { placeLinearStackForGenerate } = await import(pathToFileURL(join(tempRoot, 'services', 'linear-track-slot-model.js')));

const file = (trackIndex) => ({ name: `series-${trackIndex}.depth.tsv`, size: 1, lastModified: trackIndex });
// One record; `sourced` lists the logical series indexes that have a file.
const sourceRow = (sourced, width = Math.max(0, ...sourced.map((index) => index + 1))) => (
  Array.from({ length: width }, (_, index) => (sourced.includes(index) ? file(index) : null))
);
// `manual` rows carry a user parameter, so they are not default managed rows.
const depthRow = (side, { id, track, enabled = true, manual = false }) => ({
  id,
  renderer: 'depth',
  enabled,
  side,
  z: 0,
  params: { track_index: track, ...(manual ? { custom: 'keep' } : {}) }
});

const MODES = {
  circular: {
    create: (rows, sourced, width) => {
      const state = {
        mode: 'circular',
        form: { track_type: 'tuckin', show_depth: true, suppress_gc: false, suppress_skew: true, show_scale: true, separate_strands: true },
        adv: {
          circular_track_slots_enabled: true,
          circular_track_slots_axis_index: 1,
          circular_track_slots: [
            { id: 'features', renderer: 'features', enabled: true, side: 'outside', z: 0, params: { lane_direction: 'outside' } },
            { id: 'ticks', renderer: 'ticks', enabled: true, side: 'inside', z: 0, params: { tick_label_layout: 'label_out_tick_in' } },
            ...rows.map((row) => depthRow('inside', row)),
            { id: 'gc_content', renderer: 'dinucleotide_content', enabled: true, side: 'inside', z: 0, params: { nt: 'GC' } }
          ],
          nt: 'GC',
          features: ['CDS'],
          feature_shapes: { CDS: 'arrow' },
          depth_tracks: [],
          feature_width_circular: null,
          depth_width_circular: null,
          gc_content_width_circular: null,
          gc_content_radius_circular: null,
          gc_skew_width_circular: null,
          gc_skew_radius_circular: null
        },
        files: { c_depth: sourceRow(sourced, width), c_conservation_blasts: [], c_conservation_fastas: [] },
        circularConservation: { enabled: false, source: 'upload', labels: '', series: [] },
        annotationSets: [],
        circularRecordList: { value: [] }
      };
      const editor = createCircularTrackSlotEditor({ state: withDrawings(state) });
      editor.normalizeCircularTrackSlots(state);
      return {
        state,
        slots: () => state.adv.circular_track_slots,
        change: (nextSourced, nextWidth, change) => editor.changeCircularDepthSources(state, () => {
          state.files.c_depth = sourceRow(nextSourced, nextWidth);
        }, change),
        issue: (index) => editor.circularTrackSlotIssue(state.adv.circular_track_slots[index], index),
        duplicate: (index) => editor.duplicateCircularTrackSlot(index),
        editor
      };
    }
  },
  linear: {
    create: (rows, sourced, width) => {
      const state = {
        mode: 'linear', form: { linear_track_layout: 'middle', show_depth: true, show_gc: true, show_skew: false },
        adv: {
          nt: 'GC',
          linear_track_slots_enabled: true,
          linear_track_slots_axis_index: 0,
          linear_track_slots: [
            { id: 'features', renderer: 'features', enabled: true, side: 'overlay', height: '', spacing: '', z: 0, params: {} },
            ...rows.map((row) => ({ ...depthRow('below', row), height: '', spacing: '' })),
            { id: 'gc_content', renderer: 'dinucleotide_content', enabled: true, side: 'below', height: '', spacing: '', z: 0, params: { nt: 'GC' } }
          ],
          depth_tracks: [],
          depth_height: null,
          gc_height: null
        },
        linearSeqs: [{ depth: sourceRow(sourced, width) }],
        annotationSets: []
      };
      const editor = createLinearTrackSlotEditor({ state: withDrawings(state) });
      editor.normalizeLinearTrackSlots();
      return {
        state,
        slots: () => state.adv.linear_track_slots,
        change: (nextSourced, nextWidth, change) => editor.changeLinearDepthSources(state, () => {
          // PD-OI-025: clearing a source keeps the logical series width.
          state.linearSeqs[0].depth = sourceRow(nextSourced, nextWidth);
        }, change),
        issue: (index) => editor.linearTrackSlotIssue(state.adv.linear_track_slots[index], index),
        duplicate: (index) => editor.duplicateLinearTrackSlot(index)
      };
    }
  }
};

const depthRows = (slots) => slots
  .filter((slot) => slot.renderer === 'depth')
  .map((slot) => `${slot.id}:${slot.params.track_index}:${slot.enabled === false ? 'off' : 'on'}${slot.params.custom ? ':manual' : ''}`);
const otherRows = (slots) => slots.filter((slot) => slot.renderer !== 'depth').map((slot) => JSON.stringify(slot));

const CASES = [
  {
    name: 'a series that gains its first source gets one managed row',
    rows: [], before: [], after: [0],
    expected: ['depth:0:on']
  },
  {
    name: 'a disabled row on the series blocks the managed row and stays disabled',
    rows: [{ id: 'depth', track: 0, enabled: false }], before: [], after: [0],
    expected: ['depth:0:off']
  },
  {
    name: 'a manual row on the series blocks the managed row',
    rows: [{ id: 'my_depth', track: 0, manual: true }], before: [], after: [0],
    expected: ['my_depth:0:on:manual']
  },
  {
    name: 'replacing a source does not restore a deleted row',
    rows: [], before: [0], after: [0],
    expected: []
  },
  {
    name: 'a series that loses its last source loses its managed rows only',
    rows: [{ id: 'depth', track: 0 }, { id: 'my_depth', track: 0, manual: true }], before: [0], after: [], width: 1,
    expected: ['my_depth:0:on:manual'],
    issueFor: 'my_depth'
  },
  {
    name: 'only a gained series without a referencing row gets a row',
    rows: [{ id: 'depth_1', track: 0 }, { id: 'depth_3', track: 2, enabled: false }], before: [0], after: [0, 1, 2],
    expected: ['depth_1:0:on', 'depth_3:2:off', 'depth_2:1:on']
  },
  {
    name: 'only the series that loses its last source loses its managed row',
    rows: [{ id: 'depth_1', track: 0 }, { id: 'depth_2', track: 1 }], before: [0, 1], after: [1], width: 2,
    expected: ['depth_2:1:on']
  },
  {
    // A new managed row takes its preferred ID, then that ID numbered with the
    // first unused number, as Add track and Duplicate do.
    name: 'a gained series whose preferred ID is taken takes the first unused number',
    rows: [{ id: 'depth_2', track: 0, manual: true }, { id: 'depth_2_2', track: 0, manual: true }], before: [0], after: [0, 1],
    expected: ['depth_2:0:on:manual', 'depth_2_2:0:on:manual', 'depth_2_3:1:on']
  },
  {
    // Circular gives the first series `depth` when `depth_1` is taken; Linear numbers `depth_1`.
    name: 'the first series whose preferred ID is taken',
    rows: [{ id: 'depth_1', track: 1, manual: true }], before: [1], after: [0, 1],
    expected: {
      circular: ['depth_1:1:on:manual', 'depth:0:on'],
      linear: ['depth_1:1:on:manual', 'depth_1_2:0:on']
    }
  }
];

for (const [mode, adapter] of Object.entries(MODES)) {
  for (const testCase of CASES) {
    test(`${mode}: ${testCase.name}`, () => {
      const width = testCase.width ?? null;
      const editor = adapter.create(testCase.rows, testCase.before, width ?? undefined);
      const before = otherRows(editor.slots());
      editor.change(testCase.after, width ?? undefined);
      const expected = Array.isArray(testCase.expected) ? testCase.expected : testCase.expected[mode];
      assert.deepEqual(depthRows(editor.slots()), expected);
      assert.deepEqual(otherRows(editor.slots()), before, 'non-Depth rows keep their order and contents');
      if (testCase.issueFor) {
        const index = editor.slots().findIndex((slot) => slot.id === testCase.issueFor);
        assert.equal(editor.issue(index), 'This row has no Depth source.');
      }
    });
  }
}

// PD-OI-090 (D-15-183): Show Depth turns On when the first Depth file enters
// the drawing, in the transition every Depth source write runs; a file that
// replaces one (the replacement port's swap) keeps Show Depth as it is, also Off.
for (const [mode, adapter] of Object.entries(MODES)) {
  test(`${mode}: the first Depth file turns Show Depth on, and a replaced file keeps it off`, () => {
    const first = adapter.create([], [], undefined);
    first.state.form.show_depth = false;
    first.change([0]);
    assert.equal(first.state.form.show_depth, true);

    const replaced = adapter.create([{ id: 'depth', track: 0 }], [0], 1);
    replaced.state.form.show_depth = false;
    replaced.change([0], 1);
    assert.equal(replaced.state.form.show_depth, false);
  });

  // D-15-183 (2026-10-29 reading): a Depth file the user sets in the shown
  // drawing turns Show Depth on, first file or not, as on dev; the write the
  // "Every drawing that uses this file" replacement makes in another drawing
  // ("C copy", not shown) keeps that drawing's Show Depth Off.
  test(`${mode}: a Depth file set in the shown drawing turns Show Depth on; another drawing keeps it off`, () => {
    const shown = adapter.create([{ id: 'depth', track: 0 }], [0], 1);
    shown.state.form.show_depth = false;
    shown.change([0], 1, { setsFile: true, series: 'same' });
    assert.equal(shown.state.form.show_depth, true, 'the shown drawing\'s own upload into slot 0 again');

    const copy = adapter.create([{ id: 'depth', track: 0 }], [0], 1);
    copy.state.form.show_depth = false;
    Object.defineProperty(copy.state, 'activeDrawing', { value: () => ({ id: 'circular-c', mode }), configurable: true });
    copy.change([0], 1, { setsFile: true, series: 'same' });
    assert.equal(copy.state.form.show_depth, false, '"C copy" written by the replacement from C');
  });
}

// Adding or removing a series states `series` in the change; the Depth source
// change owner alone sets Show Depth from it (no writer outside the owners).
for (const [mode, adapter] of Object.entries(MODES)) {
  test(`${mode}: adding a series while files exist turns Show Depth on; with none it stays off`, () => {
    const withFile = adapter.create([{ id: 'depth', track: 0 }], [0], 1);
    withFile.state.form.show_depth = false;
    withFile.change([0], 1, { setsFile: false, series: 'added' });
    assert.equal(withFile.state.form.show_depth, true);

    const none = adapter.create([], [], 1);
    none.state.form.show_depth = false;
    none.change([], 2, { setsFile: false, series: 'added' });
    assert.equal(none.state.form.show_depth, false);
  });

  test(`${mode}: removing a series turns Show Depth off when no file is left, and keeps it with files`, () => {
    const emptied = adapter.create([], [], 1);
    emptied.state.form.show_depth = true;
    emptied.change([], 1, { setsFile: false, series: 'removed' });
    assert.equal(emptied.state.form.show_depth, false, 'no file left, with or without a transition');

    const kept = adapter.create([{ id: 'depth', track: 0 }], [0, 1], 2);
    kept.state.form.show_depth = true;
    kept.change([0], 1, { setsFile: false, series: 'removed' });
    assert.equal(kept.state.form.show_depth, true);
    kept.state.form.show_depth = false;
    kept.change([0], 1, { setsFile: false, series: 'removed' });
    assert.equal(kept.state.form.show_depth, false, 'a removal does not turn it on');
  });
}

// OV-1099: a Linear copy of an unedited Depth row is named `depth_2`, so it is
// a managed row like its source and leaves with the last Depth source, as a
// Circular copy does. (On the base it was `depth_copy`, a manual row that
// stayed with a row issue.) Flip this case if the Owner keeps copies manual.
test('linear: a Duplicate of an unedited Depth row is managed and leaves with the last source', () => {
  const editor = MODES.linear.create([{ id: 'depth', track: 0 }], [0], 1);
  editor.duplicate(editor.slots().findIndex((slot) => slot.id === 'depth'));
  assert.deepEqual(depthRows(editor.slots()), ['depth:0:on', 'depth_2:0:on']);
  editor.change([], 1);
  assert.deepEqual(depthRows(editor.slots()), []);
});

// OV-1099 (Owner decision 2026-10-18): a copy is named from the source row's
// ID, so a copy of a Depth row with its own ID is a manual row like its source:
// it stays, with its row issue, when the last Depth source goes, while the
// managed row leaves. (Before, the copy took a managed `depth_<n>` ID.)
for (const [mode, adapter] of Object.entries(MODES)) {
  test(`${mode}: a Duplicate of a Depth row with its own ID is manual and stays without a source`, () => {
    const editor = adapter.create([{ id: 'depth', track: 0 }, { id: 'my_depth', track: 0 }], [0], 1);
    editor.duplicate(editor.slots().findIndex((slot) => slot.id === 'my_depth'));
    assert.deepEqual(depthRows(editor.slots()), ['depth:0:on', 'my_depth:0:on', 'my_depth_2:0:on']);
    editor.change([], 1);
    assert.deepEqual(depthRows(editor.slots()), ['my_depth:0:on', 'my_depth_2:0:on']);
    const index = editor.slots().findIndex((slot) => slot.id === 'my_depth_2');
    assert.equal(editor.issue(index), 'This row has no Depth source.');
  });
}

// TK-08: a row's Depth legend label is the series name (setDepthTrackLegendLabelForSlot
// renames the series), so its help and the series card's say so and give the
// default a blank produces (Depth, or Depth N with several series, as
// gbdraw/analysis/depth_tracks.py names them).
test('Depth legend label help says it renames the series and what a blank gives (TK-08)', async () => {
  const { readFile } = await import('node:fs/promises');
  const html = await readFile(join(repoRoot, 'gbdraw', 'web', 'index.html'), 'utf8');
  const tips = [...html.matchAll(/<help-tip :id="`help-(?:circular|linear)-(?:slot-depth-legend-label|depth-legend-title)-\$\{[a-z.]+\}`" :text="t\('((?:[^'\\]|\\.)*)'\)"/g)]
    .map((match) => match[1]);
  assert.equal(tips.length, 4);
  for (const text of tips) {
    assert.match(text, /Leave blank for the default name: Depth, or Depth N when there are several series\.$/);
    assert.doesNotMatch(text, /this enabled Depth slot|logical series title/);
  }
  assert.equal(tips.filter((text) => text.includes('renames the series everywhere')).length, 2);
});

// OV-1510: a Linear Depth row's height edit writes its series' settings
// through the series owner (`depthTrackConfigForEdit`, TK-03): a row whose
// series the drawing does not have writes no series and does not grow
// `depth_tracks`, a series without stored settings gets the owner's defaults
// (no name, the series color), and reading a row's height writes nothing.
test('linear: a Depth row height edit writes only a series the drawing has, with its defaults (OV-1510)', () => {
  const editor = MODES.linear.create([{ id: 'depth', track: 0 }, { id: 'my_depth', track: 3, manual: true }], [0], 1);
  const linear = createLinearTrackSlotEditor({ state: withDrawings(editor.state) });
  const row = (id) => editor.slots().find((slot) => slot.id === id);
  assert.equal(linear.linearTrackSlotHeightValue(row('my_depth')), '');
  assert.deepEqual(editor.state.adv.depth_tracks, []);
  linear.setLinearTrackSlotHeight(row('my_depth'), '40');
  assert.equal(row('my_depth').height, '40');
  assert.deepEqual(editor.state.adv.depth_tracks, []);
});

test('linear: a Depth row height edit gives a series without settings the owner defaults (OV-1510)', () => {
  const editor = MODES.linear.create([{ id: 'depth', track: 0 }, { id: 'depth_2', track: 1 }], [0, 1], 2);
  const linear = createLinearTrackSlotEditor({ state: withDrawings(editor.state) });
  linear.setLinearTrackSlotHeight(editor.slots().find((slot) => slot.id === 'depth_2'), '40');
  assert.deepEqual(
    editor.state.adv.depth_tracks.map(({ label, color, height }) => ({ label, color, height })),
    [{ label: '', color: '#4A90E2', height: null }, { label: '', color: '#E45756', height: 40 }]
  );
});

// OV-4250: a Depth row that stores no track_index (a row switched to Depth in the stack's renderer menu, a copy of one,
// or a `depth_<n>` row the command line wrote) draws series 0, as Python reads it, in the editor, at Add Depth and at
// Generate (`depthSlotTrackIndex`); neither its position nor its ID selects a series. On the base, Generate gave it its
// ordinal among the enabled Depth rows, so with a second series' row moved above it both rows drew the second series,
// and Add Depth read it as claiming no series and added a second row of series 0.
const seriesOf = (slots) => slots.filter((slot) => slot.renderer === 'depth' && slot.enabled !== false)
  .map((slot) => [slot.id, depthSlotTrackIndex(slot)]);
const twoSeriesFromRowWithoutSeries = () => {
  const opened = MODES.circular.create([{ id: 'depth' }], [0]);
  assert.deepEqual(opened.slots().filter((slot) => slot.renderer === 'depth').map(({ params }) => params), [{}]);
  opened.change([0, 1]);
  return opened;
};
test('circular: Generate keeps the series the editor shows for a Depth row without track_index moved below another (OV-4250)', () => {
  const opened = twoSeriesFromRowWithoutSeries();
  const ids = opened.slots().map(({ id }) => id);
  opened.editor.moveCircularTrackSlot(ids.indexOf('depth_2'), ids.indexOf('depth'));
  const shown = seriesOf(opened.slots());
  assert.deepEqual(shown, [['depth_2', 1], ['depth', 0]]);
  const { state } = opened;
  const placed = placeCircularStackForGenerate({ slots: opened.slots(), nt: state.adv.nt, trackType: state.form.track_type,
    axisIndex: state.adv.circular_track_slots_axis_index, form: state.form });
  assert.deepEqual(seriesOf(placed.slots), shown);
});
test('circular: Add Depth counts a Depth row without track_index as drawing series 0 (OV-4250)', () => {
  const opened = twoSeriesFromRowWithoutSeries();
  opened.state.adv.feature_density_tracks = []; // Add track reads them.
  opened.slots().find((slot) => slot.id === 'depth_2').enabled = false;
  opened.editor.addCircularTrackSlot('depth');
  assert.deepEqual(seriesOf(opened.slots()), [['depth', 0], ['depth_3', 1]]);
});
test('a Depth row without track_index names series 0 whatever its ID, as the command reads it (OV-4250)', () => {
  const opened = MODES.circular.create([{ id: 'depth_2' }, { id: 'depth_3', track: 1 }], [0, 1]);
  assert.deepEqual(seriesOf(opened.slots()), [['depth_2', 0], ['depth_3', 1]]);
  assert.equal(depthSlotTrackIndex({ id: 'depth_5', renderer: 'depth', params: {} }), 0);
});
test('linear: Generate reads a turned-off Depth row without track_index as series 0, not the previous row\'s + 1 (OV-4250)', () => {
  const placed = placeLinearStackForGenerate({
    slots: [
      { id: 'features', renderer: 'features', enabled: true, side: 'overlay', params: {} },
      { id: 'depth', renderer: 'depth', enabled: true, side: 'below', params: { track_index: 1 } },
      { id: 'my_depth', renderer: 'depth', enabled: false, side: 'below', params: {} }
    ],
    nt: 'GC', trackLayout: 'middle', axisIndex: 0, depthTracks: [], depthSeriesCount: 2
  });
  assert.deepEqual(placed.slots.filter((slot) => slot.renderer === 'depth').map((slot) => [slot.id, depthSlotTrackIndex(slot)]),
    [['depth', 1], ['my_depth', 0]]);
});
// OV-4250: the stack's renderer menu switches a row to Depth without a track_index, and Circular Generate places the
// rows before its label sync, so the placement alone decides the row's series. The editor, the Legend and Add Depth
// read the row as series 0; on the base, Generate gave it its ordinal among the enabled Depth rows (series 1 next to
// an enabled `depth` row, which with one Depth file names no series).
for (const sourced of [[0, 1], [0]]) {
  test(`circular: a row switched to Depth in the renderer menu draws series 0 at Generate, with ${sourced.length} Depth file(s) (OV-4250)`, () => {
    const rows = [{ id: 'depth', track: 0 }, ...(sourced.length > 1 ? [{ id: 'depth_2', track: 1, enabled: false }] : [])];
    const opened = MODES.circular.create(rows, sourced);
    opened.editor.updateCircularTrackSlotRenderer(opened.slots().find((slot) => slot.id === 'gc_content'), 'depth');
    const shown = seriesOf(opened.slots());
    assert.deepEqual(shown, [['depth', 0], ['gc_content', 0]]);
    const { state } = opened;
    const placed = placeCircularStackForGenerate({ slots: opened.slots(), nt: state.adv.nt, trackType: state.form.track_type,
      axisIndex: state.adv.circular_track_slots_axis_index, form: state.form });
    assert.deepEqual(seriesOf(placed.slots), shown);
  });
}
// OV-4251: a comparison ring's `track_index` counts rings from 1 and a Depth row's counts series from 0, so the renderer
// menu keeps none when a ring row becomes a Depth row: it draws the first series, as any row switched to Depth does. On
// the base it kept the ring's place 2 and drew the third Depth series (index 2).
test('circular: a comparison ring row switched to Depth in the renderer menu draws series 0 (OV-4251)', () => {
  const opened = MODES.circular.create([{ id: 'depth', track: 0 }], [0, 1, 2]);
  opened.slots().push({ id: 'ring_2', renderer: 'sequence_conservation', enabled: true, side: 'inside', z: 0, params: { track_index: 2 } });
  opened.editor.updateCircularTrackSlotRenderer(opened.slots().find((slot) => slot.id === 'ring_2'), 'depth');
  assert.deepEqual(seriesOf(opened.slots()).filter(([id]) => id === 'ring_2'), [['ring_2', 0]]);
});
