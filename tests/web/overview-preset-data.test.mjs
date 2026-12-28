// The Overview preset's data reaches the Web from Python (MODE_PROFILE_DATA.overviewPresets,
// gbdraw/web_support/mode_profile_data.py): its config values and feature density tracks are what Python's
// Overview request draws with (gbdraw/api/overview.py `overview_options`), and the stack the Web's default slot
// builders make from them is Python's Overview stack, the GC content track at its share of the usual size.
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';
import test from 'node:test';

import { overviewGcSize, overviewPreset } from '../../gbdraw/web/js/mode-profiles.js';
import { buildCircularTrackSlotPayload, createDefaultCircularTrackSlots } from '../../gbdraw/web/js/services/circular-track-slot-model.js';
import { buildLinearTrackSlotPayload, createDefaultLinearTrackSlots } from '../../gbdraw/web/js/services/linear-track-slot-model.js';

const REPO = new URL('../../', import.meta.url);
const LINEAR_GC_HEIGHT = 30;

// Python's Overview request, by mode: its config values, its tracks as a Session writes them, its stack
// (id, renderer, GC content size), and the Linear GC content height when the request writes a GC height.
const PYTHON = JSON.parse(execFileSync('python', ['-c', [
  'import json',
  'from gbdraw.api.options import CircularDiagramOptions, LinearDiagramOptions',
  'from gbdraw.api.overview import overview_options',
  'from gbdraw.session_request_codec import _encode_feature_density_tracks',
  'def slots(options):',
  '    tracks = options.tracks',
  '    stack = tracks.circular_track_slots if isinstance(options, CircularDiagramOptions) else tracks.linear_track_slots',
  '    size = lambda slot: getattr(slot, "width", None) or getattr(slot, "height", None)',
  '    return [{"id": slot.id, "renderer": slot.renderer, "size": None if size(slot) is None else {"value": size(slot).value, "unit": size(slot).unit}} for slot in stack]',
  'out = {}',
  'for mode, make in (("circular", CircularDiagramOptions), ("linear", LinearDiagramOptions)):',
  '    options = overview_options(make())',
  '    out[mode] = {"configOverrides": options.config_overrides, "featureDensityTracks": _encode_feature_density_tracks(options.feature_density_tracks), "slots": slots(options)}',
  `given = overview_options(LinearDiagramOptions(config_overrides={"canvas.linear.default_gc_height": ${LINEAR_GC_HEIGHT}}))`,
  'out["linearGivenGcHeight"] = next(s["size"] for s in slots(given) if s["id"] == "gc_content")',
  'print(json.dumps(out))'
].join('\n')], { cwd: fileURLToPath(REPO), encoding: 'utf8' }));

const pythonGcSize = (mode) => PYTHON[mode].slots.find(({ id }) => id === 'gc_content').size;

test('the Overview data of each mode is the config values and tracks Python draws Overview with', () => {
  for (const mode of ['circular', 'linear']) {
    const preset = overviewPreset(mode);
    assert.deepEqual(preset.configOverrides, PYTHON[mode].configOverrides, mode);
    assert.deepEqual(preset.featureDensityTracks, PYTHON[mode].featureDensityTracks, mode);
  }
});

test('the Overview GC content size is Python\'s: the share of the usual size, or the Linear GC height written', () => {
  assert.deepEqual(overviewGcSize('circular'), pythonGcSize('circular'));
  assert.deepEqual(overviewGcSize('linear'), pythonGcSize('linear'));
  assert.deepEqual(overviewGcSize('linear', LINEAR_GC_HEIGHT), PYTHON.linearGivenGcHeight);
});

test('the Web\'s default builders make, from the Overview data, the stack Python\'s Overview request sends', () => {
  const trackIds = (mode) => overviewPreset(mode).featureDensityTracks.map(({ id }) => id);
  const circular = createDefaultCircularTrackSlots({
    showFeatures: false, showSkew: false, gcWidth: overviewGcSize('circular'), featureDensityTrackIds: trackIds('circular')
  }).map((slot) => buildCircularTrackSlotPayload(slot));
  const linear = createDefaultLinearTrackSlots({
    showFeatures: false, showGc: true, gcHeight: overviewGcSize('linear').value, featureDensityTrackIds: trackIds('linear')
  }).map(buildLinearTrackSlotPayload);
  const rows = (slots, sizeField) => slots.map((slot) => ({
    id: slot.id, renderer: slot.renderer, size: slot[sizeField] ?? null
  }));
  assert.deepEqual(rows(circular, 'width'), PYTHON.circular.slots);
  assert.deepEqual(rows(linear, 'height'), PYTHON.linear.slots);
});
