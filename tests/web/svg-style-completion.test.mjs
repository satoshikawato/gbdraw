import assert from 'node:assert/strict';
import { test } from 'node:test';
import { fixture } from './helpers/svg-style-fixture.mjs';
import { modeDrawing, withModeDrawings } from './helpers/drawing-state.mjs';

// OV-4083: the palette colors the GC content area only; the band background, the border arcs of a record on a
// shared circle and the range label's path are drawn unfilled and stay so (a filled one covered the circle).
test('a palette leaves the unfilled paths of a GC content track unfilled (OV-4083)', () => {
  const { actions, contentPaths } = fixture({ default: '#d3d3d3', gc_content: '#123456' }, []);
  actions.applyPaletteToSvg();
  assert.equal(contentPaths.main.fill, '#123456');
  for (const name of ['background', 'border', 'label']) assert.equal(contentPaths[name].fill, 'none', name);
});

// OV-4543, OV-4800: a palette edit paints a GC content track as the next Generate draws it: the series path in the
// palette colour (an area's fill, a line's stroke), its copy below the baseline still in the negative colour, the
// clip path's shape white, and the band, border and axis paths as drawn; also in a wrapped Linear track's rows.
for (const style of ['area', 'line']) {
  for (const wrapped of [false, true]) {
    test(`a palette paints a ${style} GC content track as Generate draws it${wrapped ? ', in wrapped rows' : ''} (OV-4543)`, () => {
      const { actions, contentPaths } = fixture({ default: '#d3d3d3', gc_content: '#123456' }, [], { style, wrapped });
      actions.applyPaletteToSvg();
      const [paint, other] = style === 'line' ? ['stroke', 'fill'] : ['fill', 'stroke'];
      assert.deepEqual([contentPaths.main[paint], contentPaths.main[other]], ['#123456', 'none']);
      assert.deepEqual([contentPaths.below[paint], contentPaths.below[other]], ['#ff0000', 'none']);
      assert.deepEqual([contentPaths.clip.fill, contentPaths.clip.stroke], ['white', 'none']);
      assert.deepEqual(['background', 'border', 'label'].map(name => [contentPaths[name].fill, contentPaths[name].stroke]),
        [['none', '#f0f0f0'], ['none', '#000000'], ['none', '#808080']]);
    });
  }
}

// A colour set after None paints the attribute the track's style paints, which the request that drew the Result
// states, not the attribute a None colour left (an area's `fill="none"`): an area is filled again, as Generate draws it.
for (const style of ['area', 'line']) {
  test(`a palette colour after None paints a ${style} GC content and GC skew track as Generate draws it`, () => {
    const none = { default: '#d3d3d3', gc_content: 'none', skew_high: '#abcdef', skew_low: 'none' };
    const { actions, state, contentPaths, skewFills } = fixture(none, [], { style });
    actions.applyPaletteToSvg();
    state.appliedPaletteColors.value = { ...none, gc_content: '#123456', skew_low: '#fedcba' };
    actions.applyPaletteToSvg();
    const [paint, other] = style === 'line' ? ['stroke', 'fill'] : ['fill', 'stroke'];
    assert.deepEqual([contentPaths.main[paint], contentPaths.main[other]], ['#123456', 'none']);
    assert.deepEqual(skewFills, ['#abcdef', '#fedcba']);
  });
}

// OV-4800: the skew colours paint a line's stroke, the positive one on the series path and the negative one on its
// copy clipped below the baseline (found by its `clip-path`, not by its place).
test('a palette paints the strokes of a line GC skew track in its two colours (OV-4800)', () => {
  const { actions, skewFills } = fixture({ default: '#d3d3d3', skew_high: '#abcdef', skew_low: '#fedcba' }, [],
    { style: 'line', wrapped: true });
  actions.applyPaletteToSvg();
  assert.deepEqual(skewFills, ['#abcdef', '#fedcba']);
});

// OV-108 (PD-OI-090), OV-488: the palette styles a Result with the skew slot
// colors of the request that drew it, whichever mode is shown; the track slots
// of neither drawing reach it before Generate (R1).
test('a palette keeps the skew slot colors of the request that drew the displayed Result (OV-108)', () => {
  const { actions, state, skewFills } = fixture({ default: '#d3d3d3', skew_high: '#abcdef', skew_low: '#fedcba' }, [], { slots: [
    { id: 'gc_skew', renderer: 'dinucleotide_skew', enabled: true, params: { positive_color: '#112233', negative_color: '#445566' } }
  ] });
  const draft = (mode, colors) => ({ ...modeDrawing(state, 'circular'), adv: {
    [`${mode}_track_slots_enabled`]: true,
    [`${mode}_track_slots`]: [{ id: 'gc_skew', renderer: 'dinucleotide_skew', params: colors }]
  } });
  const circular = draft('circular', { positive_color: '#00aa00' });
  const linear = draft('linear', { negative_color: '#0000aa' });
  withModeDrawings(state, { circular, linear });
  state.generatedDrawingId = { value: 'circular' };
  state.mode.value = 'linear';
  actions.applyPaletteToSvg();
  assert.deepEqual(skewFills, ['#112233', '#445566']);
});
