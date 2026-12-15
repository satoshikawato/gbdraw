import assert from 'node:assert/strict';
import {
  browserColorSpelling,
  buildDefaultColorOverrideTsv,
  buildPaletteColorOverrideRows,
  colorSwatchView,
  colorValueForMode,
  colorValueMode,
  interpolateColor,
  normalizeDefaultColor,
  normalizePaletteColors,
  normalizeSpecificRuleColor,
  opaqueColorHex,
  readCommittedPaint,
  resolveCollinearMatchColor,
  resolveColorToHex,
  resolvePairwiseLegendGradientColorKeys,
  ruleFill,
  samePaint,
  toNativeColorInputValue
} from '../../gbdraw/web/js/utils/color-utils.js';
import { DECIMAL_DIGIT_ZEROS } from '../../gbdraw/web/js/contracts/schema.generated.js';
import { readColorRules } from '../../gbdraw/web/js/services/config-field-readers.js';
import { serializeSpecificRules } from '../../gbdraw/web/js/services/file-imports.js';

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

// OV-4038: an opaque CSS color function, and #RGBA or #RRGGBBAA with full
// alpha, are the #rrggbb they name; a color with alpha below 1 names none.
assert.equal(samePaint('rgb(128, 128, 128)', '#808080'), true);
assert.equal(samePaint('rgb(50% 50% 50%)', '#808080'), true);
assert.equal(samePaint('rgba(128, 128, 128, 1)', 'gray'), true);
assert.equal(samePaint('rgb(128 128 128 / 100%)', '#808080'), true);
assert.equal(samePaint('hsl(0 0% 50%)', 'gray'), true);
assert.equal(samePaint('hsla(120deg, 100%, 25%, 1)', 'green'), true);
assert.equal(samePaint('hsl(0.5turn 100% 50%)', 'cyan'), true);
assert.equal(samePaint('#808080ff', '#808080'), true);
assert.equal(samePaint('#FFFF', 'white'), true);
assert.equal(samePaint('rgb(128 128 128 / 0.5)', '#808080'), false);
assert.equal(samePaint('#80808080', '#808080'), false);
assert.equal(samePaint('#000a', '#000'), false);
assert.equal(samePaint('rgb(128 128 128 / 0.5)', 'rgba(128, 128, 128, 0.5)'), false);
assert.equal(samePaint('rgb(128 128 128 / 0.5)', 'RGB(128 128 128 / 0.5)'), true);
assert.equal(samePaint('rgb(1, 2)', '#010200'), false);

// OV-4170: a color picker shows the color an opaque function or alpha spelling
// names, not black; a color with alpha below 1 shows the fallback.
assert.equal(toNativeColorInputValue('rgb(128, 128, 128)'), '#808080');
assert.equal(toNativeColorInputValue('rgba(255, 0, 0, 100%)'), '#ff0000');
assert.equal(toNativeColorInputValue('hsl(0 0% 50%)'), '#808080');
assert.equal(toNativeColorInputValue('HSL(240, 100%, 50%)'), '#0000ff');
assert.equal(toNativeColorInputValue('#808080FF'), '#808080');
assert.equal(toNativeColorInputValue('#abcf'), '#aabbcc');
assert.equal(toNativeColorInputValue('rgb(128 128 128 / 0.5)', '#aabbcc'), '#aabbcc');
assert.equal(toNativeColorInputValue('#80808080', '#aabbcc'), '#aabbcc');
assert.equal(toNativeColorInputValue('nonsense', 'rgb(128, 128, 128)'), '#808080');
assert.equal(toNativeColorInputValue('hsl(-120 100% 50%)'), '#0000ff');
assert.equal(toNativeColorInputValue('hsl(400grad 100% 50%)'), '#ff0000');
assert.equal(toNativeColorInputValue('hsl(3.14159265rad 100% 50%)'), '#00ffff');
assert.equal(toNativeColorInputValue('rgb(300 -5 127.5)'), '#ff0080');
assert.equal(toNativeColorInputValue('rgba(0, 0, 255, 2)'), '#0000ff');

// CSS reads a comma-separated rgb() only with channels all numbers or all
// percentages, and a comma-separated hsl() only with saturation and lightness
// in percent. CairoSVG draws the first, so Python writes it in a spelling a
// browser draws too: it is the color its numbers name. No output draws
// the second: it names no color, and a picker falls back.
assert.equal(samePaint('rgb(50%, 128, 128)', '#808080'), true);
assert.equal(samePaint('hsl(0, 0, 50)', 'gray'), false);
assert.equal(toNativeColorInputValue('rgb(50%, 128, 128)', '#aabbcc'), '#808080');
assert.equal(toNativeColorInputValue('hsl(0, 0, 50)', '#aabbcc'), '#aabbcc');
// Default colors keep the first, which CairoSVG (the PNG and PDF export)
// draws, and refuse the second, which no output draws (the shared
// vectors of tests/fixtures/default_color_domain.json hold the rest).
assert.equal(normalizeDefaultColor('rgb(50%, 128, 128)'), 'rgb(50%, 128, 128)');
assert.equal(normalizeDefaultColor('hsl(0, 0, 50)'), null);
// Python's str.strip() takes no U+FEFF around a value; the Web's table
// reader trims a cell before, so the shared table vectors cannot hold this.
assert.equal(normalizeDefaultColor('\ufeff#808080'), null);
assert.equal(normalizeDefaultColor('\u0085#808080\u001f'), '#808080');
// Each spelling with the color Chromium 159 paints for it as an SVG fill and on
// a canvas: the reader answers that color. Without commas CSS reads channels
// of both kinds, and hsl() saturation and lightness without %.
for (const [spelling, painted] of Object.entries({
  'rgb(50% 128 128)': '#808080', 'rgb(128 50% 128)': '#808080', 'hsl(0 0 50)': '#808080', 'hsl(0 0% 50)': '#808080',
  'hsl(0 0 50%)': '#808080', 'hsl(0 0% 50%)': '#808080', 'rgb(128 128 128)': '#808080', 'rgb(128, 128, 128)': '#808080',
  'rgb(50%, 50%, 50%)': '#808080', 'rgb(50%, 50%, 50%, 1)': '#808080', 'rgba(128, 128, 128, 1)': '#808080',
  'rgba(128, 128, 128, 100%)': '#808080', 'rgb(128 128 128 / 100%)': '#808080', 'hsl(0deg, 0%, 50%)': '#808080',
  'hsl(0grad, 0%, 50%)': '#808080', 'hsl(0turn 0% 50%)': '#808080', 'hsl(0, 0%, 50%, 100%)': '#808080',
  'rgb(128.4, 128.5, 128.6)': '#808181', 'RGB(128,128,128)': '#808080', 'rgb(128, 128, 128 , 1)': '#808080',
  'rgb(+128, 128, 128)': '#808080', 'rgb(1.28e2, 128, 128)': '#808080', 'rgb(.5e3, 0, 0)': '#ff0000',
  'hsl(1e1 0% 50%)': '#808080', 'hsl(0E0 0% 50%)': '#808080', 'hsl(0 -10% 50%)': '#808080', 'hsl(0 150% 50%)': '#ff0000',
  // CSS whitespace (space, tab, line feed, carriage return, form feed) separates arguments and surrounds a value.
  'rgb(128\n128\t128)': '#808080', 'rgb(128\r128\f128)': '#808080', 'rgb(\n128,128,128\t)': '#808080',
  '\t#808080\n': '#808080', ' gray\r': '#808080', '\frgb(128 128 128) ': '#808080', 'rgb(128.0, 128, 128)': '#808080',
  // Spellings only CairoSVG reads as written: Python writes them in one Chromium
  // paints, so the reader answers the color of that one.
  'rgb(50%, 128, 128)': '#808080', 'rgb(128, 50%, 128)': '#808080', 'rgb(128, 128, 50%)': '#808080',
  'rgb(50%, 50%, 128)': '#808080', 'rgb(128., 128, 128)': '#808080', 'rgb(128.e0, 128, 128)': '#808080',
  'rgb(128,\u00a0128,\u00a0128)': '#808080', 'rgb(128,\u3000128,\u3000128)': '#808080', 'rgb(1e400, 0, 50%)': '#ff0080'
})) assert.equal(opaqueColorHex(spelling), painted, JSON.stringify(spelling));
// Chromium ignores these (the element keeps its inherited fill): no color. The
// reader also answers none for an alpha below 1, `none` and an infinite
// channel, which Chromium paints, so no two such paints compare as one color.
for (const spelling of [
  'hsl(0, 0, 50)', 'hsl(0, 0%, 50)', 'hsl(0, 0, 50%)', 'rgb(128, 128, 128 / 1)', 'rgb(128 128, 128)', 'rgb(128,128,128,)',
  'rgb(,128,128,128)', 'rgb(128,128,128,0.999)', 'rgb(none 128 128)', 'hsl(none 0% 50%)', 'rgb(1e400, 0, 0)',
  // A number that ends in "." is no CSS number, and only CSS whitespace
  // separates arguments or surrounds a value (not U+00A0, U+3000 the
  // full-width space, U+2003, U+000B, U+FEFF or U+2028, which JavaScript's
  // trim() and \s read as spaces).
  'rgb(128 128. 128)', 'hsl(0. 0% 50%)', 'hsl(0, 0%, 50.%)',
  'rgb(128 128 128 / 1.)', 'hsl(0.deg 0% 50%)', 'rgb(128\u00a0128\u00a0128)',
  'rgb(128\u3000128\u3000128)', 'rgb(128\u2003128\u2003128)',
  'rgb(128\u000b128\u000b128)', 'rgb(128\ufeff128\ufeff128)', 'rgb(128\u2028128\u2028128)',
  'rgb(\u3000128 128 128)', '\u00a0#808080', '#808080\u00a0', '\u3000#808080', '\u00a0gray', 'gray\u3000',
  '\u3000rgb(128,128,128)', 'rgb(128,128,128)\u3000', '\u00a0rgb(128 128 128)', '\ufeff#808080', ' \u00a0#808080'
]) {
  assert.equal(opaqueColorHex(spelling), null, JSON.stringify(spelling));
  assert.equal(samePaint(spelling, '#808080'), false, JSON.stringify(spelling));
}
// A value that is saved or sent keeps its spelling: the reader only compares and shows.
assert.equal(colorSwatchView('rgb(128, 128, 128)', '#54bcf8').fill, 'rgb(128, 128, 128)');
assert.equal(colorSwatchView('rgb(128, 128, 128)', '#54bcf8').picker, '#808080');

// OV-1386: a color of none shows an empty swatch and None, never a stale fill or a
// black picker; its picker starts at the fallback. Any other color shows itself.
assert.deepEqual(colorSwatchView('none', '#54bcf8'), { none: true, fill: 'transparent', picker: '#54bcf8', label: 'None' });
assert.deepEqual(colorSwatchView(' None '), { none: true, fill: 'transparent', picker: '#000000', label: 'None' });
assert.deepEqual(colorSwatchView('#54BCF8', '#000000'), { none: false, fill: '#54BCF8', picker: '#54bcf8', label: '#54BCF8' });
assert.deepEqual(colorSwatchView('red'), { none: false, fill: 'red', picker: '#ff0000', label: 'red' });

assert.equal(colorValueForMode('auto', '#123456'), null);
assert.equal(colorValueForMode('none', '#123456'), 'none');
assert.equal(colorValueForMode('color', '#000080'), '#000080');
// OV-4170: a control switched from Auto or None to Color writes the color of
// its fallback, also of a fallback written as a function (the feature popup's
// stroke control falls back to the stroke Python drew), where it wrote black
// before; a fallback with alpha below 1 still gives black.
assert.equal(colorValueForMode('color', null, 'rgb(128, 128, 128)'), '#808080');
assert.equal(colorValueForMode('color', 'none', 'rgb(128, 128, 128)'), '#808080');
assert.equal(colorValueForMode('color', null, 'rgb(128 128 128 / 0.5)'), '#000000');
// A value already in mode Color is read as itself, as the picker shows it.
assert.equal(colorValueForMode('color', 'rgb(128, 128, 128)', '#54bcf8'), '#808080');
assert.equal(colorValueForMode('color', 'rgb(128 128 128 / 0.5)', '#54bcf8'), '#54bcf8');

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

// Python writes a Default color only CairoSVG reads as written
// in a spelling a browser draws too (`drawn` of the shared vectors), and every
// other value as written. The Web writes the same spelling in the live preview
// and compares the value as that paint, so the live preview keeps the fill
// Python drew and draws an edit at once.
const { readFileSync } = await import('node:fs');
const defaultColorDomain = JSON.parse(readFileSync(new URL('../fixtures/default_color_domain.json', import.meta.url), 'utf8'));
/** @type {{ value: string, normalized: string, drawn?: string }[]} */
const validColors = defaultColorDomain.valid;
assert.ok(validColors.some(({ drawn }) => drawn && opaqueColorHex(drawn) === null), 'a translucent drawn spelling');
validColors.forEach(({ value, normalized, drawn }) => {
  assert.equal(browserColorSpelling(normalized), drawn ?? normalized, JSON.stringify(value));
  assert.equal(samePaint(normalized, drawn ?? normalized), true, JSON.stringify(value));
  if (drawn) assert.equal(browserColorSpelling(drawn), drawn, drawn);
  // Python reads the value without the spaces str.strip() takes around it.
  if (drawn) assert.equal(browserColorSpelling(value), drawn, JSON.stringify(value));
});
// A color stored in a Session is read with JavaScript's trim and then the
// check, as every Session paint is (`readCommittedPaint`); Load reads a value
// JavaScript calls false as no color (config.js `normalizeColorMap`), and ''
// keeps the palette color. Generate writes the color Load stored into the
// Default colors table, one line per type, and Python's check reads its cell.
// The CLI replay of a Session 27-30 reads the same vectors
// (tests/test_selector_color_shared_vectors.py).
/** @type {{ value: unknown, reads: string | null }[]} */
const sessionColors = defaultColorDomain.session;
sessionColors.forEach(({ value, reads }) => {
  assert.equal(
    readCommittedPaint(String(value || '')),
    reads === null || reads === '' ? reads : normalizeDefaultColor(reads),
    JSON.stringify(value)
  );
  const table = buildDefaultColorOverrideTsv({ colors: { CDS: resolveColorToHex(String(value || '').trim()) } });
  if (reads === '') {
    assert.equal(table, '', JSON.stringify(value));
    return;
  }
  const lines = table.split(/\r\n|\r|\n/);
  assert.equal(lines.length, 1, JSON.stringify(value));
  assert.equal(
    normalizeDefaultColor(lines[0].split('\t')[1]),
    reads === null ? null : normalizeDefaultColor(reads),
    JSON.stringify(value)
  );
});
// A rule color of a Session: Load reads it (`readColorRules`), Generate writes
// it into the Specific colors table (`serializeSpecificRules`), and Python's
// table check reads that cell, as `normalizeSpecificRuleColor` does; a rule
// whose color cell Python reads as empty gets no row, and Load reads a color
// JavaScript calls false as black.
const specificColorDomain = JSON.parse(readFileSync(new URL('../fixtures/specific_color_domain.json', import.meta.url), 'utf8'));
/** @type {{ value: unknown, reads: string | null }[]} */
const sessionRuleColors = specificColorDomain.session;
sessionRuleColors.forEach(({ value, reads }) => {
  const table = serializeSpecificRules(readColorRules([{ feat: 'CDS', qual: 'product', val: 'x', color: value, cap: '' }]).value);
  if (reads === '') {
    assert.equal(table, '', JSON.stringify(value));
    return;
  }
  assert.equal(
    normalizeSpecificRuleColor(table.split('\t')[3]),
    reads === null ? null : normalizeSpecificRuleColor(reads),
    JSON.stringify(value)
  );
});
// The Web reads the digits of Python's check (DECIMAL_DIGIT_ZEROS, runs of ten
// from each zero), not the engine's: they hold every decimal digit the engine
// knows, and the engine knows each run whole or not at all.
{
  /** @param {number} point */
  const isDigit = (point) => /^\p{Nd}$/u.test(String.fromCodePoint(point));
  for (let point = 0; point < 0x110000; point += 1) {
    if (isDigit(point)) assert.ok(DECIMAL_DIGIT_ZEROS.some((zero) => zero <= point && point <= zero + 9), point.toString(16));
  }
  DECIMAL_DIGIT_ZEROS.forEach((zero) => {
    const known = Array.from({ length: 10 }, (_, value) => isDigit(zero + value));
    assert.ok(known.every((each) => each === known[0]), zero.toString(16));
  });
}
// The swatch a view draws is the paint the figure draws.
assert.equal(colorSwatchView('rgba(50%, 128, 128, 50%)').fill, 'rgba(127.5, 128, 128, 0.5)');
assert.equal(colorSwatchView('rgba(50%, 128, 128, 50%)').label, 'rgba(50%, 128, 128, 50%)');
