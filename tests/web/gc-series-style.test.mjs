// D-26, D-70, D-71: the GC content and GC skew tracks' style, the GC content colour below its baseline, and each
// track's baseline are drawing settings of both modes (`adv`). Load reads them with the words and the default
// Python owns (generated contracts); a stored value Python would refuse reads as the default, with a row.
import assert from 'node:assert/strict';
import test from 'node:test';

const { defaultSettingsContainers, installStoredSettings } = await import('../../gbdraw/web/js/services/config-field-readers.js');
const { DEFAULT_SERIES_BASELINE, SERIES_BASELINE_WORDS, SERIES_STYLES } = await import('../../gbdraw/web/js/contracts/schema.generated.js');
const { MODE_SCOPED_SETTINGS } = await import('../../gbdraw/web/js/mode-scoped-settings.generated.js');

const KEYS = ['gc_content_style', 'gc_content_negative_color', 'gc_content_baseline', 'gc_skew_style', 'gc_skew_baseline'];
const DEFAULTS = { gc_content_style: 'area', gc_content_negative_color: null, gc_content_baseline: 'auto', gc_skew_style: 'area', gc_skew_baseline: 'auto' };
const MODES = /** @type {const} */ (['circular', 'linear']);

/** @param {'circular' | 'linear'} mode @param {Record<string, unknown>} adv */
const install = (mode, adv) => {
  const targets = defaultSettingsContainers(mode);
  const { losses } = installStoredSettings(targets, { adv }, mode);
  const read = Object.fromEntries(KEYS.map((key) => [key, targets.adv[key]]));
  return { read, lost: losses.map(({ at }) => at).filter((at) => KEYS.some((key) => at === `adv.${key}`)).sort() };
};

test('the words and defaults come from Python', () => {
  assert.deepEqual([...SERIES_STYLES.values], ['area', 'line']);
  assert.equal(SERIES_STYLES.default, 'area');
  assert.deepEqual([...SERIES_BASELINE_WORDS], ['auto', 'mean']);
  assert.equal(DEFAULT_SERIES_BASELINE, 'auto');
});

test('a new drawing of either mode holds the defaults, and each key is a setting of both modes', () => {
  for (const mode of MODES) {
    const { adv } = defaultSettingsContainers(mode);
    assert.deepEqual(Object.fromEntries(KEYS.map((key) => [key, adv[key]])), DEFAULTS, mode);
  }
  for (const key of KEYS) {
    const row = MODE_SCOPED_SETTINGS.rows.find((each) => each.domain === 'config.adv' && each.path === key);
    assert.ok(row, key);
    assert.deepEqual([row.modes, row.migrate, row.since], ['both', 'copy', 51], key);
  }
});

test('Load reads each valid value as Python does: a word in any case, a colour as hex, a number or its text', () => {
  for (const mode of MODES) {
    assert.deepEqual(install(mode, {
      gc_content_style: 'Line', gc_content_negative_color: 'red', gc_content_baseline: '45.5',
      gc_skew_style: ' line ', gc_skew_baseline: -0.02
    }), {
      read: { gc_content_style: 'line', gc_content_negative_color: '#ff0000', gc_content_baseline: 45.5, gc_skew_style: 'line', gc_skew_baseline: -0.02 },
      lost: []
    }, mode);
    assert.deepEqual(install(mode, { gc_content_baseline: 'MEAN', gc_skew_baseline: 0, gc_content_negative_color: '#AbC' }).read, {
      ...DEFAULTS, gc_content_baseline: 'mean', gc_skew_baseline: 0, gc_content_negative_color: '#aabbcc'
    }, mode);
  }
});

test('Load reads a value Python refuses as the default, with a row; an empty one as the default, without one', () => {
  for (const mode of MODES) {
    assert.deepEqual(install(mode, {
      gc_content_style: 'bars', gc_content_negative_color: 'not a colour', gc_content_baseline: 'median',
      gc_skew_style: 3, gc_skew_baseline: 'Infinity'
    }), { read: DEFAULTS, lost: KEYS.map((key) => `adv.${key}`).sort() }, mode);
    for (const baseline of [true, '0x10', [], {}, Number.NaN]) {
      assert.deepEqual(install(mode, { gc_skew_baseline: baseline }), { read: DEFAULTS, lost: ['adv.gc_skew_baseline'] }, String(baseline));
    }
    assert.deepEqual(install(mode, Object.fromEntries(KEYS.map((key) => [key, '']))), { read: DEFAULTS, lost: [] }, mode);
    assert.deepEqual(install(mode, Object.fromEntries(KEYS.map((key) => [key, null]))), { read: DEFAULTS, lost: [] }, mode);
  }
});

test('a Session saved before the settings reads as the defaults, with no row', () => {
  for (const mode of MODES) {
    assert.deepEqual(install(mode, { gc_content_mode: 'percent' }), { read: DEFAULTS, lost: [] }, mode);
  }
});

test('a baseline control stores a word, a number, or Value keeping the number it holds', async () => {
  // The app module reads Vue from the page; none of its reactive parts runs here.
  globalThis.window = { Vue: { computed: (read) => ({ get value() { return read(); } }), ref: (value) => ({ value }), reactive: (value) => value, watch: () => {} } };
  const { seriesBaselineFromControl } = await import('../../gbdraw/web/js/app/depth-tracks.js');
  assert.equal(seriesBaselineFromControl('value', 42), 42, 'Value keeps the number');
  assert.equal(seriesBaselineFromControl('value', 'auto'), 0, 'Value with no number yet');
  assert.equal(seriesBaselineFromControl('mean', 42), 'mean');
  assert.equal(seriesBaselineFromControl('45.5', 'auto'), 45.5, 'a number field');
  assert.equal(seriesBaselineFromControl('', 42), DEFAULT_SERIES_BASELINE, 'a blank field is unset');
});
