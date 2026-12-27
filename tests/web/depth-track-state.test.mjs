import assert from 'node:assert/strict';
import { cp, mkdir, readFile, writeFile } from 'node:fs/promises';
import { join } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { makeTempDir } from './helpers/temp-dir.cjs';

const sourceUrl = new URL('../../gbdraw/web/js/services/depth-track-state.js', import.meta.url);
const displaySourceUrl = new URL('../../gbdraw/web/js/services/track-slot-display.js', import.meta.url);
const tempDir = await makeTempDir('gbdraw-depth-track-state-');
const tempModulePath = join(tempDir, 'services', 'depth-track-state.mjs');
await mkdir(join(tempDir, 'services'));
await writeFile(join(tempDir, 'package.json'), '{"type":"module"}\n');
await writeFile(tempModulePath, await readFile(sourceUrl, 'utf8'));
await writeFile(join(tempDir, 'services', 'track-slot-display.js'), await readFile(displaySourceUrl, 'utf8'));
// The series reader reads colors and numbers with the shared leaves.
await cp(new URL('../../gbdraw/web/js/utils', import.meta.url), join(tempDir, 'utils'), { recursive: true });
// color-utils.js reads the generated palette name aliases.
await cp(new URL('../../gbdraw/web/js/contracts/schema.generated.js', import.meta.url), join(tempDir, 'contracts', 'schema.generated.js'));
// The series settings' names, values and defaults are the request description's; track-slot-display.js reads the
// annotation marks from it.
await cp(new URL('../../gbdraw/web/js/contracts/request-shape.generated.js', import.meta.url), join(tempDir, 'contracts', 'request-shape.generated.js'));
// track-slot-display.js reads the generated size-class boundaries.
await writeFile(
  join(tempDir, 'mode-profiles.generated.js'),
  await readFile(new URL('../../gbdraw/web/js/mode-profiles.generated.js', import.meta.url), 'utf8')
);

const { CANONICAL_REQUEST_DESCRIPTION } = await import(pathToFileURL(join(tempDir, 'contracts', 'request-shape.generated.js')));
const {
  activeDepthTrackIndices,
  DEPTH_SERIES_DEFAULTS,
  depthSeriesSettings,
  depthSeriesValueFits,
  depthSeriesWords,
  SERIES_SETTINGS,
  clearDepthTrackSourceAt,
  depthSeriesLegendCaptions,
  depthTrackConfigForEdit,
  depthTrackEditDefaults,
  depthTrackCoverageCount,
  depthFileSlotsFromValue,
  depthSlotTrackIndex,
  depthTrackMatrixWidth,
  depthTrackSessionWidth,
  dropInvalidManagedDepthSlots,
  isRecordMajorDepthFileMatrix,
  normalizeDepthTrackConfig,
  readDepthTrackConfig,
  readDepthTracks,
  seriesTicksOfOlderWriter,
  normalizeRecordMajorDepthFileRows,
  padDepthFileSlots,
  representativeDepthFiles,
  reindexDepthSlots,
  reconcileDepthTracksToFiles,
  reconcileManagedDepthSlots,
  removeDepthTrackColumnAt
} = await import(pathToFileURL(tempModulePath));

const file = (name) => ({ name });
const labels = (tracks) => tracks.map((track) => track.label);
const depthIndexes = (slots) => slots
  .filter((slot) => slot.renderer === 'depth' && slot.enabled !== false)
  .map((slot) => slot.params.track_index);

{
  assert.equal(
    normalizeDepthTrackConfig(
      { tick_interval: 5 },
      0,
      { largeTickInterval: 25 }
    ).large_tick_interval,
    25,
    'fresh depth-track normalization must not read the obsolete tick_interval field'
  );
}

{
  // One reader for a stored series and a new one: a color name reads as its
  // hex, and a value it cannot use is a loss named by its place (B45, BA-OD89).
  assert.deepEqual(readDepthTrackConfig({ label: 'A', color: 'red', height: -1 }, 1), {
    value: { label: 'A', color: '#FF0000', height: null },
    lost: true,
    leaves: [{ at: '.height', stored: -1, used: null }]
  });
  assert.deepEqual(readDepthTracks([{ label: 'A' }, 5, { height: 'x' }]).leaves.map(({ at, stored }) => [at, stored]),
    [['[1]', 5], ['[2].height', 'x']]);
  // A drawing's single-series settings belong to its first series; every series takes the height.
  const legacy = { depth_color: '#111111', depth_height: 30, depth_large_tick_interval: 100 };
  assert.deepEqual(readDepthTracks([{}, {}], legacy).value.map(({ color, height, large_tick_interval }) => [color, height, large_tick_interval]),
    [['#111111', 30, 100], ['#E45756', 30, undefined]]);
}

{
  // A tick the series never set is absent (it takes the drawing's tick); a
  // cleared one is null, Auto, and stays null, also after a reading (OV-3462).
  const read = (series) => readDepthTrackConfig({ label: 'A', ...series }, 1).value;
  assert.equal(Object.hasOwn(read({}), 'large_tick_interval'), false);
  assert.equal(read({ large_tick_interval: null }).large_tick_interval, null);
  assert.equal(read({ small_tick_interval: '' }).small_tick_interval, null);
  assert.equal(read({ tick_font_size: 9 }).tick_font_size, 9);
  assert.deepEqual(read(read({ large_tick_interval: null })), read({ large_tick_interval: null }));
  // An older writer (a Session 50 and earlier) stored a never-set tick as null
  // and a cleared one as '': its null is left out, its '' stays (and reads as
  // Auto), under the retired name of the large tick too.
  assert.deepEqual(seriesTicksOfOlderWriter([
    { label: 'A', large_tick_interval: null, small_tick_interval: '', tick_font_size: 8, height: null },
    { tick_interval: null },
    5
  ]), [{ label: 'A', small_tick_interval: '', tick_font_size: 8, height: null }, {}, 5]);
  assert.equal(seriesTicksOfOlderWriter(null), null);
}

{
  // One rule for the default color of a series without settings (OV-1510): the
  // first series takes the drawing's Depth color and a later one the palette,
  // for an edit (`depthTrackEditDefaults`) as for the reader.
  const adv = { depth_color: '#AA0000' };
  const edited = [];
  depthTrackConfigForEdit(edited, 1, 2, depthTrackEditDefaults(adv));
  assert.deepEqual(edited.map(({ color }) => color), ['#AA0000', '#E45756']);
  assert.deepEqual(edited.map(({ color }) => color), readDepthTracks([{}, {}], adv).value.map(({ color }) => color));
  // Without a Depth color the first series takes the palette's first color.
  assert.equal(depthTrackConfigForEdit([], 0, 1, depthTrackEditDefaults({})).color, '#4A90E2');
}

{
  const shared = file('shared.tsv');
  const replicated = normalizeRecordMajorDepthFileRows([shared, null], 2);
  assert.equal(isRecordMajorDepthFileMatrix([shared, null]), false);
  assert.deepEqual(replicated, [[shared, null], [shared, null]]);
  assert.notEqual(replicated[0], replicated[1], 'record rows must not share array identity');

  const first = file('record-1-track-1.tsv');
  const second = file('record-2-track-2.tsv');
  const diagonal = normalizeRecordMajorDepthFileRows([
    [first],
    [null, second]
  ], 2);
  assert.equal(isRecordMajorDepthFileMatrix(diagonal), true);
  assert.deepEqual(diagonal, [[first, null], [null, second]]);
  assert.deepEqual(representativeDepthFiles(diagonal), [first, second]);
}

{
  const first = file('record-1-track-1.tsv');
  const second = file('record-2-track-2.tsv');
  const rows = [
    [first, null],
    [null, second]
  ];

  assert.equal(depthTrackMatrixWidth(rows), 2);
  assert.deepEqual(activeDepthTrackIndices(rows), [0, 1]);
  assert.equal(depthTrackCoverageCount(rows, 0), 1);
  assert.equal(depthTrackCoverageCount(rows, 1), 1);

  const cleared = clearDepthTrackSourceAt(rows[0], 0, 2);
  assert.deepEqual(cleared, [null, null]);
  assert.equal(cleared.length, 2, 'clearing one record must preserve logical row width');
  assert.equal(rows[1][1], second, 'clearing one record must not move another record source');

  const addedWidth = depthTrackMatrixWidth(rows) + 1;
  const addedRows = rows.map((row) => padDepthFileSlots(row, addedWidth));
  assert.deepEqual(addedRows.map((row) => row.length), [3, 3]);
  assert.deepEqual(addedRows.map((row) => row[2]), [null, null]);

  const removedRows = removeDepthTrackColumnAt(rows, 0);
  assert.deepEqual(removedRows, [[null], [second]]);
  assert.equal(removedRows[1][0], second, 'series removal must reindex the same column in every record');
}

{
  assert.equal(depthTrackSessionWidth({
    rows: [[file('only-source.tsv')], []],
    depthTracks: [{ label: 'A' }, { label: 'B' }],
    slots: [{ id: 'custom-depth', renderer: 'depth', params: { track_index: 3 } }]
  }), 4);
}

{
  const slots = reindexDepthSlots({
    slots: [
      { id: 'depth_1', renderer: 'depth', params: { track_index: 0 } },
      { id: 'custom_removed', renderer: 'depth', width: '10px', params: { track_index: 1 } },
      { id: 'depth_3', renderer: 'depth', params: { track_index: 2 } }
    ],
    removedIndex: 1,
    activeCount: 2
  });

  const custom = slots.find((slot) => slot.id === 'custom_removed');
  assert.equal(custom.enabled, false);
  assert.equal(Object.hasOwn(custom.params, 'track_index'), false);
  assert.match(custom.depth_binding_error, /logical track index 1/);
  assert.equal(depthSlotTrackIndex(custom), null, 'invalid manual slots must not regain an ordinal fallback');
  assert.deepEqual(depthIndexes(slots), [0, 1]);
  custom.params.track_index = 0;
  assert.equal(depthSlotTrackIndex(custom), 0, 'an explicit replacement selection must take precedence');
}

{
  const reconciled = reconcileDepthTracksToFiles({
    files: [
      file('UAZ00-173B.SRR14027705.minimap2.depth.tsv'),
      file('UAZ00-173B.SRR14027721.minimap2.depth.tsv')
    ],
    depthTracks: [
      { label: '24 hpi SRR14027705)' },
      { label: '6 hpi (SRR14027712)' },
      { label: '6 hpi (SRR14027721)' }
    ],
    targetCount: 2
  });

  assert.deepEqual(labels(reconciled.tracks), ['24 hpi SRR14027705)', '6 hpi (SRR14027721)']);
  // A series whose config another series took takes the first config no
  // series took, so no config is lost (BA-OD94).
  const swapped = reconcileDepthTracksToFiles({
    files: [file('b.depth.tsv'), file('a.depth.tsv')],
    depthTracks: [{ label: 'a' }, { label: 'b' }],
    targetCount: 2
  });
  assert.deepEqual([labels(swapped.tracks), swapped.sources], [['b', 'a'], [1, 0]]);
}

{
  // A series' settings are the optional fields of a request's depthTracks[] in either mode, under their draft
  // (snake_case) names, with Python's defaults (DepthTrackInput) and words.
  const types = CANONICAL_REQUEST_DESCRIPTION.types;
  assert.deepEqual(types.CanonicalLinearDepthTrack.optional, types.CanonicalCircularDepthTrack.optional);
  assert.deepEqual(SERIES_SETTINGS, [
    ['agg', 'agg'], ['baseline', 'baseline'], ['format', 'format'], ['max_value', 'maxValue'], ['min_value', 'minValue'],
    ['negative_color', 'negativeColor'], ['style', 'style'], ['unit', 'unit']
  ]);
  assert.deepEqual(DEPTH_SERIES_DEFAULTS, {
    agg: 'mean', baseline: 'auto', format: 'auto', maxValue: null, minValue: null, negativeColor: null, style: 'area', unit: 'x'
  });
  assert.deepEqual(depthSeriesWords('format'), ['auto', 'samtools', 'bedgraph', 'bed', 'position_value']);
  assert.deepEqual(depthSeriesWords('agg'), ['mean', 'max', 'sum']);
  assert.deepEqual(depthSeriesWords('style'), ['area', 'line']);
  assert.deepEqual(depthSeriesWords('baseline'), ['auto', 'mean']);
  assert.equal(depthSeriesValueFits('baseline', -0.5), true);
  assert.equal(depthSeriesValueFits('baseline', ''), false);
  assert.equal(depthSeriesValueFits('minValue', 'auto'), true);
  assert.equal(depthSeriesValueFits('format', 'bigwig'), false);
  assert.equal(depthSeriesValueFits('unit', ''), true);

  // The reader keeps each setting a series holds when it is one of the setting's values and leaves one it never
  // set absent, so a series of defaults keeps the draft's bytes; a value it cannot use is a loss named by its place
  // and reads as the default.
  const every = {
    format: 'bedgraph', agg: 'max', style: 'line', negative_color: '#D62728', baseline: 0.5, min_value: -2,
    max_value: 'auto', unit: ''
  };
  assert.deepEqual(readDepthTrackConfig({ label: 'A', color: '#111111', ...every }, 0).value,
    { label: 'A', color: '#111111', height: null, ...every });
  const plain = readDepthTrackConfig({ label: 'A', color: '#111111' }, 0).value;
  assert.deepEqual(Object.keys(plain), ['label', 'color', 'height']);
  assert.deepEqual(depthSeriesSettings(plain), {
    agg: 'mean', baseline: 'auto', format: 'auto', max_value: null, min_value: null, negative_color: null, style: 'area', unit: 'x'
  });
  assert.deepEqual(depthSeriesSettings({ ...every, style: 'bar' }), { ...every, style: 'area' });
  const lost = readDepthTrackConfig({ label: 'A', color: '#111111', format: 'bigwig', baseline: '', unit: 3 }, 0);
  assert.equal(lost.lost, true);
  assert.deepEqual(lost.leaves, [
    { at: '.baseline', stored: '', used: 'auto' }, { at: '.format', stored: 'bigwig', used: 'auto' }, { at: '.unit', stored: 3, used: 'x' }
  ]);
  assert.equal(['format', 'baseline', 'unit'].some((field) => Object.hasOwn(lost.value, field)), false);
  // A series list keeps the settings of each series through a reading.
  assert.deepEqual(readDepthTracks([{ style: 'line' }, { unit: 'kb' }]).value.map((series) => [series.style, series.unit]),
    [['line', undefined], [undefined, 'kb']]);
}

console.log(`depth-track-state tests passed (${fileURLToPath(sourceUrl)})`);

{
  // A row without track_index references series 0 (the Python default); its
  // position in the stack never selects a series (TR-02).
  const resetRow = { id: 'depth', renderer: 'depth', enabled: false, params: {} };
  const stack = [
    { id: 'features', renderer: 'features', params: {} },
    { id: 'ticks', renderer: 'ticks', params: {} },
    { id: 'gc_content', renderer: 'dinucleotide_content', params: {} },
    resetRow
  ];
  assert.equal(depthSlotTrackIndex(resetRow), 0);
  const loaded = dropInvalidManagedDepthSlots({ slots: stack, activeCount: 1 });
  assert.deepEqual(loaded.map((slot) => slot.id), ['features', 'ticks', 'gc_content', 'depth']);
  assert.equal(loaded[3].enabled, false);
  // BA-OD94: a row of a series without a source keeps it as the source
  // change does (reconcileManagedDepthSlots): a managed row goes, a manual
  // row stays; a row that names no series is dropped (managed) or turned off.
  const managed = { id: 'depth', renderer: 'depth', params: { track_index: 0 } };
  const manual = { id: 'mine', renderer: 'depth', width: '10px', params: { track_index: 1 } };
  const named = { id: 'gone', renderer: 'depth', width: '10px', params: { track_index: 3 } };
  const fitted = dropInvalidManagedDepthSlots({ slots: [managed, manual, named], activeCount: 2, sourced: [] });
  assert.deepEqual(fitted.map(({ id, enabled, params }) => [id, enabled ?? true, params.track_index ?? null]),
    [['mine', true, 1], ['gone', false, null]]);
  assert.deepEqual(reconcileManagedDepthSlots({ slots: [managed, manual], previousSourced: [0, 1], sourced: [] }).slots, [manual]);
}

{
  const managed = { id: 'depth_1', renderer: 'depth', params: { track_index: 0 } };
  const manual = { id: 'mine', renderer: 'depth', width: '10px', params: { track_index: 0 } };
  const removed = { id: 'disabled_depth_2', renderer: 'depth', enabled: false, depth_binding_error: 'gone', params: {} };
  const lost = reconcileManagedDepthSlots({ slots: [managed, manual, removed], previousSourced: [0], sourced: [] });
  assert.deepEqual(lost, { slots: [manual, removed], additions: [] });
  assert.equal(lost.slots[0], manual, 'kept rows keep their identity');
  const gained = reconcileManagedDepthSlots({ slots: [manual, removed], previousSourced: [], sourced: [2, 0, 1] });
  assert.deepEqual(gained.additions, [1, 2], 'a removed-series row references no series');
}

{
  // OV-81: the captions a Depth series draws: its label (the default name of a
  // series without one, OV-1508) and the legend label of its rows.
  const tracks = [{ label: ' depth ' }, { label: 'Depth 2' }, { label: '' }, null];
  const slots = [
    { renderer: 'depth', params: { legend_label: 'Coverage' } },
    { renderer: 'depth', enabled: false, params: { legend_label: 'depth' } },
    { renderer: 'gc_content', params: { legend_label: 'GC content' } }
  ];
  assert.deepEqual(depthSeriesLegendCaptions({ depthTracks: tracks, slots }), ['depth', 'Depth 2', 'Depth 3', 'Depth 4', 'Coverage']);
  assert.deepEqual(depthSeriesLegendCaptions(), []);
}

{
  // TK-03: an edit writes a series the mode has; an index past the mode's
  // series names none, so nothing is written and the series list does not grow.
  const tracks = [{ label: 'a', color: '#111111' }, { label: 'b', color: '#222222' }];
  const second = depthTrackConfigForEdit(tracks, 1, 2);
  assert.equal(second, tracks[1]);
  assert.equal(depthTrackConfigForEdit(tracks, 2, 2), null, 'index 2 of two series');
  assert.equal(depthTrackConfigForEdit(tracks, 5, 2), null, 'index 5 of two series');
  assert.equal(tracks.length, 2, 'the series list does not grow');
  // A series the mode has but the list does not hold yet gets its defaults.
  const short = [{ label: 'a', color: '#111111' }];
  const added = depthTrackConfigForEdit(short, 1, 2, { color: '#4A90E2' });
  assert.equal(short.length, 2);
  assert.equal(added, short[1]);
  // A mode without series still edits its first (default) series.
  assert.notEqual(depthTrackConfigForEdit([], 0, 0), null);
  assert.equal(depthTrackConfigForEdit([], 1, 0), null);
}

{
  // Review r1 H1: the global Depth Min and Max may be negative (a signed series, Python's `check_depth_range`), so a
  // Load, an Undo or an import keeps them; a Max below the Min is still unset.
  const { defaultSettingsContainers, installStoredSettings } = await import('../../gbdraw/web/js/services/config-field-readers.js');
  for (const mode of /** @type {const} */ (['circular', 'linear'])) {
    const read = (adv) => {
      const targets = defaultSettingsContainers(mode);
      const { losses } = installStoredSettings(targets, { adv }, mode);
      return [targets.adv.depth_min, targets.adv.depth_max, losses.filter(({ at }) => at.startsWith('adv.depth_m')).map(({ at }) => at)];
    };
    assert.deepEqual(read({ depth_min: -3, depth_max: 2 }), [-3, 2, []], mode);
    assert.deepEqual(read({ depth_min: -3, depth_max: -0.5 }), [-3, -0.5, []], `${mode}: an all-negative range`);
    assert.deepEqual(read({ depth_min: 2, depth_max: -3 }), [2, null, ['adv.depth_max']], `${mode}: a Max below the Min`);
    assert.deepEqual(read({ depth_min: 'x', depth_max: 'auto' }), [null, null, ['adv.depth_min']], `${mode}: no number`);
  }
}
