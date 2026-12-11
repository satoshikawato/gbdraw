import assert from 'node:assert/strict';
import {
  buildDefaultColorOverrideTsv,
  buildPaletteColorOverrideRows,
  colorSwatchView,
  colorValueForMode,
  colorValueMode,
  interpolateColor,
  normalizePaletteColors,
  resolveCollinearMatchColor,
  resolvePairwiseLegendGradientColorKeys,
  ruleFill,
  samePaint,
  toNativeColorInputValue
} from '../../gbdraw/web/js/utils/color-utils.js';

assert.equal(colorValueMode(null), 'auto');
assert.equal(colorValueMode(''), 'auto');
assert.equal(colorValueMode('none'), 'none');
assert.equal(colorValueMode('red'), 'color');

assert.equal(toNativeColorInputValue(null, '#aabbcc'), '#aabbcc');
assert.equal(toNativeColorInputValue('none', '#aabbcc'), '#aabbcc');
assert.equal(toNativeColorInputValue('#AbC'), '#aabbcc');
assert.equal(toNativeColorInputValue('invalid', 'invalid'), '#000000');

// OV-3951: two spellings of one color are the same paint: a name and its hex,
// any letter case, #RGB and #RRGGBB.
assert.equal(samePaint('gray', '#808080'), true);
assert.equal(samePaint('#FFF', '#ffffff'), true);
assert.equal(samePaint(' Black ', '#000'), true);
assert.equal(samePaint('none', 'NONE'), true);
assert.equal(samePaint('#fff', '#fffffe'), false);
assert.equal(samePaint('none', '#000000'), false);

// OV-1386: a color of none shows an empty swatch and None, never a stale fill or a
// black picker; its picker starts at the fallback. Any other color shows itself.
assert.deepEqual(colorSwatchView('none', '#54bcf8'), { none: true, fill: 'transparent', picker: '#54bcf8', label: 'None' });
assert.deepEqual(colorSwatchView(' None '), { none: true, fill: 'transparent', picker: '#000000', label: 'None' });
assert.deepEqual(colorSwatchView('#54BCF8', '#000000'), { none: false, fill: '#54BCF8', picker: '#54bcf8', label: '#54BCF8' });
assert.deepEqual(colorSwatchView('red'), { none: false, fill: 'red', picker: '#ff0000', label: 'red' });

assert.equal(colorValueForMode('auto', '#123456'), null);
assert.equal(colorValueForMode('none', '#123456'), 'none');
assert.equal(colorValueForMode('color', '#000080'), '#000080');

const colors = {
  pairwise_match_min: '#ffffff',
  pairwise_match_max: '#000000',
  collinear_block_plus_min: '#eeeeee',
  collinear_block_plus: '#808080',
  collinear_block_minus_min: '#ffeeee',
  collinear_block_minus: '#ff0000'
};
assert.equal(resolveCollinearMatchColor({
  blockId: 'block_1',
  colorMode: 'orientation_identity',
  orientation: 'minus',
  identityFactor: 0.5,
  colors
}), interpolateColor('#ffeeee', '#ff0000', 0.5));
assert.equal(resolveCollinearMatchColor({
  blockId: 'block_1',
  colorMode: 'orientation',
  orientation: 'minus',
  identityFactor: 0.5,
  colors
}), '#ff0000');
assert.equal(resolveCollinearMatchColor({
  blockId: 'block_1',
  colorMode: 'average_identity',
  orientation: 'minus',
  identityFactor: 0.5,
  colors
}), null);
// Only plus and minus are orientations; an inherited property name is not one (OV-321).
for (const orientation of ['constructor', '__proto__', 'toString', 'unknown', '']) {
  for (const colorMode of ['orientation', 'orientation_identity']) {
    assert.equal(resolveCollinearMatchColor({
      blockId: 'block_1',
      colorMode,
      orientation,
      identityFactor: 0.5,
      colors
    }), null, `${colorMode} ${orientation}`);
  }
}
assert.deepEqual(resolvePairwiseLegendGradientColorKeys('Collinear'), {
  minKey: 'collinear_block_plus_min',
  maxKey: 'collinear_block_plus'
});
assert.deepEqual(resolvePairwiseLegendGradientColorKeys('Inverted'), {
  minKey: 'collinear_block_minus_min',
  maxKey: 'collinear_block_minus'
});

assert.equal(
  normalizePaletteColors({ collinear_block_plus_max: '#123456' })
    .collinear_block_plus,
  '#123456'
);
const paletteColors = normalizePaletteColors({
  CDS: '#54bcf8',
  rRNA: '#71ee7d',
  pairwise_match_min: '#FFE7E7',
  pairwise_match_max: '#FF7272'
});
assert.deepEqual(buildPaletteColorOverrideRows({
  colors: {
    CDS: '#54bcf8',
    rRNA: '#71EE7D',
    pairwise_match_min: '#ffe7e7',
    pairwise_match_max: '#ff7272'
  },
  paletteColors
}), []);
assert.equal(buildDefaultColorOverrideTsv({
  colors: { CDS: '#000000', rRNA: '#71ee7d', custom_feature: '#abcdef' },
  paletteColors
}), 'CDS\t#000000\ncustom_feature\t#abcdef');
// D-15: one comparator decides the -d rows and the user default colors. `#rgb`
// and `#rrggbb` name one color; Auto (empty) is no row; `none` is one.
assert.deepEqual(buildPaletteColorOverrideRows({
  colors: { CDS: '#ABC', rRNA: ' #71ee7d ', tRNA: null, misc_feature: '', repeat_region: 'none' },
  paletteColors: { CDS: '#aabbcc', rRNA: '#71EE7D', tRNA: '#123456', misc_feature: '#123456', repeat_region: '#123456' }
}), [['repeat_region', 'none']]);
// OV-2393: the live recolour of comparison matches interpolates as Python's
// `gbdraw.core.color.interpolate_color` does, truncating each channel, so live
// equals Generate. Expected values computed once with that Python function; the
// first is identity 25.556 on a [20, 90] scale (`data-identity-factor` 0.0793714).
for (const [low, high, factor, expected] of [
  ['#FFE7E7', '#FF7272', 0.0793714, '#ffdddd'],
  ['#f0f1f5', '#8b9cc1', 0.333333, '#ced4e3'],
  ['#FFE7E7', '#E15759', 0.777778, '#e77678'],
  ['#ffffff', '#000000', 0.5, '#7f7f7f'],
  ['#FFE7E7', '#FF7272', 0, '#ffe7e7'],
  ['#FFE7E7', '#FF7272', 1, '#ff7272']
]) {
  assert.equal(interpolateColor(low, high, factor), expected, `${low} to ${high} at ${factor}`);
}

// Review finding 10: a rule of the type color value draws its type's color,
// else the palette's `default`, else Python's fallback (gbdraw/features/colors.py
// `feature_type_color`); never the value itself, which is no paint.
assert.equal(ruleFill('palette', 'CDS', { CDS: '#54bcf8', default: '#d3d3d3' }), '#54bcf8');
assert.equal(ruleFill('Palette', 'gap', { CDS: '#54bcf8', default: '#aaaaaa' }), '#aaaaaa');
assert.equal(ruleFill('palette', 'gap', { CDS: '#54bcf8' }), '#d3d3d3');
assert.equal(ruleFill('palette', 'constructor', {}), '#d3d3d3');
assert.equal(ruleFill('#123456', 'gap', {}), '#123456');
