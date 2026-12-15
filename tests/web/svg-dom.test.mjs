// tools/svg-dom.mjs reads an SVG text as Chromium's DOMParser does: each text of tests/web/fixtures/svg-dom-cases.mjs
// gives the root, the `parsererror`, the attribute values, the inline `display` and the Python Legend row keys that
// Chromium gave for it. Well-formed texts read their rows (references decoded, comments, CDATA and processing
// instructions holding no ghost rows, attribute values normalized, CSS names in any letter case, a byte order mark
// skipped); a text that XML or its namespaces refuse (white space other than XML's, names, the XML declaration,
// processing instruction targets, the DOCTYPE, namespace declarations) gives no rows, as in Chromium, instead of rows
// Chromium never reads. A DOCTYPE with an internal subset that is not blank throws instead of giving rows without
// its declarations.
import assert from 'node:assert/strict';
import test from 'node:test';

import { installSvgDom } from '../../tools/svg-dom.mjs';
import { SVG_DOM_CASES, svgDomFacts } from './fixtures/svg-dom-cases.mjs';

installSvgDom();
const reader = await import('../../gbdraw/web/js/services/legend-draft-rows.js');

const INTERNAL_SUBSET = /does not read a DOCTYPE's internal subset/;
for (const { name, text, svgDomThrows, chromium } of SVG_DOM_CASES) {
  test(`svg-dom reads as Chromium: ${name}`, () => {
    if (svgDomThrows) assert.throws(() => svgDomFacts(reader, text), INTERNAL_SUBSET);
    else assert.deepEqual(svgDomFacts(reader, text), chromium);
  });
}

// A malformed text fails at its first error in one pass: about 1 MB of openers that never close (comments, CDATA,
// processing instructions, quoted attribute values) is refused at once, not rescanned from every opener, and so is a
// DOCTYPE that runs 1 MB of white space without its `>` or after its internal subset opens. A namespace declaration
// costs the same at any depth: about 1 MB of children that each declare a prefix, under a root that declares many,
// reads at once, not with the root's declarations copied at every child.
test('svg-dom reads in linear time: unclosed openers and namespace declarations', () => {
  const unclosed = ['<!--', '<![CDATA[', '<?probe ', '<g data-x="'].map((opener) => [
    opener, `<svg xmlns="http://www.w3.org/2000/svg">${opener.repeat(Math.ceil(1_000_000 / opener.length))}</svg>`, true
  ]);
  const declarations = 24_000;
  const prefixes = Array.from({ length: declarations }, (_, index) => ` xmlns:p${index}="urn:${index}"`).join('');
  const namespaces = `<svg xmlns="http://www.w3.org/2000/svg"${prefixes}>${'<g xmlns:q="urn:q"/>'.repeat(declarations)}</svg>`;
  for (const [opener, text, refused] of [
    ...unclosed,
    ['<!DOCTYPE', `<!DOCTYPE${' '.repeat(1_000_000)}`, true],
    ['<!DOCTYPE svg [', `<!DOCTYPE svg [${' '.repeat(1_000_000)}`, true],
    ['namespace declarations', namespaces, false]
  ]) {
    const started = performance.now();
    const document = new DOMParser().parseFromString(text, 'image/svg+xml');
    const elapsed = performance.now() - started;
    assert.equal(Boolean(document.querySelector('parsererror')), refused, opener);
    assert.ok(elapsed < 2000, `${opener}: ${elapsed.toFixed(0)} ms`);
  }
});

// The textContent setter replaces the children with one text, read back as written.
test('svg-dom textContent reads mixed content in document order and writes plain text', () => {
  const svg = new DOMParser().parseFromString(
    '<svg xmlns="http://www.w3.org/2000/svg"><text>a<tspan>b</tspan>c&amp;d<![CDATA[<e>]]></text></svg>', 'image/svg+xml'
  ).documentElement;
  const text = svg.querySelector('text');
  assert.equal(text.textContent, 'abc&d<e>');
  text.textContent = 'x<y &amp;';
  assert.equal(text.textContent, 'x<y &amp;');
  assert.equal(text.children.length, 0);
});
