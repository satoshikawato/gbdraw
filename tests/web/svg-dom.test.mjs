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

const { admitLegacyImportedResults, createLegacyImportResultSource } = await import(
  '../../gbdraw/web/js/services/svg-result-ingestion.js'
);
const { htmlWrittenAsXml } = await import('../../gbdraw/web/js/services/svg-sanitization.js');
const SVG_NAMESPACE = 'http://www.w3.org/2000/svg';
// Admission and the Legend reader take the same texts as a Result: an `svg` root in the SVG namespace with no
// `parsererror` (OV-4562). Admission took an `svg` root outside the namespace and an `SVG` root, which the Legend
// helpers then read as a plain element (no getElementById in Chromium). Admission parses the sanitizer's text, which
// writes what DOMPurify writes as HTML in XML's spelling, and stores what it parsed; the Legend reader reads that
// stored text. So each case is judged by what Chromium reads from the text admission parses: a case whose text the
// sanitizer rewrites is judged by the case whose text is the rewritten one, and fails when the table has none. The
// texts tools/svg-dom.mjs throws on are left out: the Node parser cannot stand in for Chromium there.
for (const { name, text } of SVG_DOM_CASES.filter((item) => !item.svgDomThrows)) {
  test(`Result admission takes the svg roots the Legend reader takes: ${name}`, () => {
    const parsed = SVG_DOM_CASES.find((item) => item.text === htmlWrittenAsXml(text));
    assert.ok(parsed, `no case holds the text admission parses for ${name}`);
    const { chromium } = parsed;
    const isResult = chromium.root === 'svg' && chromium.namespace === SVG_NAMESPACE && !chromium.parsererror;
    const admit = () => admitLegacyImportedResults(createLegacyImportResultSource([{ name: 'r.svg', content: text }]), {
      sanitizer: { sanitize: (value) => value }, parser: DOMParser, displayChecks: null
    });
    if (isResult) admit();
    else assert.throws(admit, /malformed SVG/);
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
