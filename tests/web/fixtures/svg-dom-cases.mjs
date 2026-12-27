// SVG texts that test tools/svg-dom.mjs against Chromium's DOMParser, with what Chromium read from each
// (`chromium`): the document's root element and its namespace, whether it holds a `parsererror`, and the Python
// Legend row keys the Web app's reader (`pythonLegendRowKeys`) gives. A Result is read only when
// its root is `svg` and it has no `parsererror`, so a malformed text gives no rows. The expectations come from one
// Chromium run of these texts through `svgDomFacts` (Python Playwright, HeadlessChrome 159.0.8154.6 of this
// repository's Playwright pin); rerun it when a text, `svgDomFacts` or the reader changes.

const XML_DECLARATION = '<?xml version="1.0" encoding="utf-8" ?>\n';
const SVG_OPEN = '<svg baseProfile="full" height="200" version="1.1" width="400" xmlns="http://www.w3.org/2000/svg" '
  + 'xmlns:ev="http://www.w3.org/2001/xml-events" xmlns:xlink="http://www.w3.org/1999/xlink">';

/** @param {string} key As written in the attribute. @param {string} fill @param {number} y */
const row = (key, fill, y) => `<g data-legend-key="${key}"><path d="M 0,-10 L 20,-10 L 20,10 L 0,10 z" fill="${fill}" `
  + `stroke="black" stroke-width="1.0" transform="translate(0.0,${y})" /><text dominant-baseline="central" font-size="16.0" `
  + `text-anchor="start" transform="translate(31.4,${y})" x="0" y="0">${key}</text></g>`;

/** @param {string} suffix A Linear Legend's two layouts, horizontal shown; the vertical rows' keys end in `suffix`. */
const linearLegend = (suffix) => '<g data-gbdraw-composition-role="legend" id="legend" transform="translate(10,10)">'
  + `<g id="legend_horizontal"><g id="feature_legend_h">${row('ORFs', '#d03535', 0)}${row('tRNA', '#f787a9', 34)}</g></g>`
  + `<g display="none" id="legend_vertical"><g id="feature_legend_v">${row(`ORFs${suffix}`, '#d03535', 0)}`
  + `${row(`tRNA${suffix}`, '#f787a9', 34)}</g></g></g>`;

// A Result as Python writes it, with a Circular Legend of three rows.
export const BASE_SVG = `${XML_DECLARATION}${SVG_OPEN}<defs />`
  + '<g data-gbdraw-composition-role="legend" id="legend" transform="translate(16.5,26.5)">'
  + `${row('photosystem I', '#2c6d3e', 0)}${row('ORFs', '#53924d', 34)}${row('tRNA', '#869542', 68)}</g></svg>`;
// A Result with a Linear Legend whose vertical layout (hidden) has other keys.
export const LINEAR_SVG = `${XML_DECLARATION}${SVG_OPEN}<defs />${linearLegend(' V')}</svg>`;

/** @param {string} text @param {string} from @param {string} to */
const replaceOnce = (text, from, to) => {
  if (!from || !text.includes(from)) throw new Error(`case text lacks ${from}`);
  return text.replace(from, () => to);
};
const withKey = (/** @type {string} */ key) => replaceOnce(BASE_SVG, 'data-legend-key="ORFs"', `data-legend-key="${key}"`);
const horizontalStyle = (/** @type {string} */ style) => replaceOnce(
  LINEAR_SVG, '<g id="legend_horizontal">', `<g id="legend_horizontal" style="${style}">`
);
const ROW = '<g data-legend-key="ORFs">';
/** @param {string} attributes Written into the start tag of the ORFs row. */
const rowAttributes = (attributes) => replaceOnce(BASE_SVG, ROW, `<g data-legend-key="ORFs" ${attributes}>`);
/** @param {string} markup Written before the ORFs row. */
const beforeRow = (markup) => replaceOnce(BASE_SVG, ROW, `${markup}${ROW}`);
/** @param {string} prolog Written between the XML declaration and the root. */
const prolog = (prolog) => replaceOnce(BASE_SVG, '\n<svg ', `\n${prolog}<svg `);
/** @param {string} declaration Written in place of the XML declaration. */
const declaration = (declaration) => replaceOnce(BASE_SVG, XML_DECLARATION, `${declaration}\n`);
const nested = (/** @type {number} */ depth) => replaceOnce(BASE_SVG, '<defs />', `<defs />${'<g>'.repeat(depth)}${'</g>'.repeat(depth)}`);

/**
 * @type {readonly { name: string, text: string, svgDomThrows?: boolean }[]} The texts; `SVG_DOM_CASES` adds what
 *   Chromium read. `svgDomThrows` marks a text tools/svg-dom.mjs refuses to read with an error.
 */
export const SVG_DOM_TEXTS = Object.freeze([
  // Well-formed: what Python writes, and the risks of a hand-made reader.
  { name: 'circular', text: BASE_SVG },
  { name: 'linear', text: LINEAR_SVG },
  { name: 'entities', text: withKey('ORFs &amp; R&#x26;D &#38; &lt;i&gt; &quot;q&quot; &apos;a&apos; &#x1F600;') },
  // The sanitizer writes a no-break space as `&#160;` (`htmlWrittenAsXml` in gbdraw/web/js/services/svg-sanitization.js),
  // not as `&nbsp;`, which XML does not declare (case 'undeclared entity').
  { name: 'no-break space as a character reference', text: withKey('A&#160;B') },
  {
    name: 'comment and processing instruction',
    text: replaceOnce(BASE_SVG, '<g data-legend-key="ORFs">', '<!-- <g data-legend-key="ghost-comment"><path fill="#000000"/></g> -->'
      + '<?probe <g data-legend-key="ghost-pi"><path fill="#000001"/></g> ?><g data-legend-key="ORFs">')
  },
  {
    name: 'CDATA',
    text: replaceOnce(BASE_SVG, 'x="0" y="0">ORFs', 'x="0" y="0"><![CDATA[<g data-legend-key="ghost-cdata"><path fill="#000002"/></g> & ]]>ORFs')
  },
  { name: 'inline style display', text: horizontalStyle('opacity: 1; display: none') },
  {
    name: 'greater-than and newline in attributes',
    text: replaceOnce(BASE_SVG, '<g data-legend-key="ORFs">', '<g data-note="a>b" data-x="line1\nline2" data-legend-key="ORFs">')
  },
  { name: 'CRLF line ends', text: BASE_SVG.replace(/\n/g, '\r\n').replace('<defs />', '<defs />\r\n') },
  // Well-formed, but no writer of gbdraw writes them: attribute-value normalization and CSS letter case.
  { name: 'tab in an attribute value', text: withKey('other\tgenes') },
  { name: 'newline in an attribute value', text: withKey('other\ngenes') },
  { name: 'CRLF in an attribute value', text: withKey('other\r\ngenes') },
  { name: 'character reference to a tab in an attribute value', text: withKey('other&#9;genes') },
  { name: 'upper-case style property', text: horizontalStyle('opacity: 1; DISPLAY: NONE') },
  { name: 'upper-case style value', text: horizontalStyle('display: NONE') },
  { name: 'html root', text: `${XML_DECLARATION}<html>${BASE_SVG.slice(XML_DECLARATION.length)}</html>` },
  // An `svg` root outside the SVG namespace is a plain element (no `getElementById` in Chromium): no Result, no rows.
  { name: 'svg root without a namespace', text: replaceOnce(BASE_SVG, ' xmlns="http://www.w3.org/2000/svg"', '') },
  // Malformed: Chromium refuses each.
  { name: 'raw ampersand in an attribute', text: withKey('other & genes') },
  { name: 'raw U+000B in an attribute', text: withKey('other\u000bgenes') },
  { name: 'raw U+0001 in text', text: replaceOnce(BASE_SVG, 'y="0">tRNA', 'y="0">t\u0001RNA') },
  { name: 'upper-case entity name', text: withKey('A &AMP; B') },
  { name: 'undeclared entity', text: withKey('A&nbsp;B') },
  { name: 'upper-case X in a character reference', text: withKey('&#X41;') },
  { name: 'character reference to U+000B', text: withKey('A&#xB;B') },
  { name: 'character reference to U+0000', text: withKey('A&#0;B') },
  { name: 'less-than in an attribute', text: withKey('a<b') },
  { name: 'text before the root', text: replaceOnce(BASE_SVG, '<svg ', 'junk<svg ') },
  { name: 'upper-case SVG root', text: replaceOnce(BASE_SVG, '<svg ', '<SVG ').replace(/<\/svg>$/, '</SVG>') },
  { name: 'mismatched close tag', text: replaceOnce(BASE_SVG, 'ORFs</text>', 'ORFs</tspan>') },
  { name: 'unclosed element', text: replaceOnce(BASE_SVG, '</svg>', '<g></svg>') },
  { name: 'missing root close tag', text: BASE_SVG.replace(/<\/svg>$/, '') },
  { name: 'element after the root', text: `${BASE_SVG}<g/>` },
  { name: 'text after the root', text: `${BASE_SVG}junk` },
  { name: 'unclosed comment', text: replaceOnce(BASE_SVG, '<defs />', '<defs /><!-- open') },
  { name: 'double hyphen in a comment', text: replaceOnce(BASE_SVG, '<defs />', '<defs /><!-- a -- b -->') },
  { name: 'XML declaration after whitespace', text: ` ${BASE_SVG}` },
  { name: 'unquoted attribute', text: replaceOnce(BASE_SVG, 'width="400"', 'width=400') },
  { name: 'repeated attribute', text: replaceOnce(BASE_SVG, 'width="400"', 'width="400" width="401"') },
  { name: 'unbound namespace prefix', text: replaceOnce(replaceOnce(BASE_SVG, ' xmlns:xlink="http://www.w3.org/1999/xlink"', ''),
    '<g data-legend-key="ORFs">', '<g data-legend-key="ORFs" xlink:title="ORFs">') },
  // Chromium reads 5000 levels of elements and refuses a 5001st.
  { name: 'nesting 5000 levels', text: nested(4999) },
  { name: 'nesting 5001 levels', text: nested(5000) },
  // XML's white space is space, tab and line end only; names take XML's name characters and at most one colon.
  { name: 'no-break space between attributes', text: replaceOnce(BASE_SVG, ROW, '<g\u00a0data-legend-key="ORFs">') },
  { name: 'no-break space before >', text: replaceOnce(BASE_SVG, ROW, '<g data-legend-key="ORFs"\u00a0>') },
  { name: 'no-break space around =', text: replaceOnce(BASE_SVG, ROW, '<g data-legend-key\u00a0=\u00a0"ORFs">') },
  { name: 'no-break space in an end tag', text: replaceOnce(BASE_SVG, 'ORFs</text>', 'ORFs</text\u00a0>') },
  { name: 'ideographic space between attributes', text: replaceOnce(BASE_SVG, ROW, '<g\u3000data-legend-key="ORFs">') },
  { name: 'U+00D7 as an attribute name', text: rowAttributes('\u00d7="1"') },
  { name: 'two colons in a name', text: beforeRow('<a:b:c xmlns:a="urn:a"/>') },
  { name: 'colon at the start of a name', text: beforeRow('<:a/>') },
  // The XML declaration: only at the start, with a version 1.x, then encoding and standalone in that order.
  { name: 'XML declaration without a version', text: declaration('<?xml?>') },
  { name: 'upper-case XML declaration', text: declaration('<?XML version="1.0"?>') },
  { name: 'XML declaration with standalone', text: declaration('<?xml version="1.0" encoding="utf-8" standalone="yes"?>') },
  { name: 'XML declaration with an unknown pseudo-attribute', text: declaration('<?xml version="1.0" foo="x"?>') },
  { name: 'XML declaration of version 2.0', text: declaration('<?xml version="2.0"?>') },
  { name: 'XML declaration with standalone before encoding', text: declaration('<?xml version="1.0" standalone="no" encoding="utf-8"?>') },
  { name: 'XML declaration with an encoding that starts with a digit', text: declaration('<?xml version="1.0" encoding="1utf"?>') },
  { name: 'XML declaration with standalone maybe', text: declaration('<?xml version="1.0" standalone="maybe"?>') },
  { name: 'byte order mark', text: `\uFEFF${BASE_SVG}` },
  // Processing instruction targets: no colon, and `xml` in any letter case is reserved.
  { name: 'processing instruction xml-stylesheet', text: beforeRow('<?xml-stylesheet href="a"?>') },
  { name: 'processing instruction target with a colon', text: beforeRow('<?a:b x?>') },
  { name: 'processing instruction Xml inside the root', text: beforeRow('<?Xml x?>') },
  // The DOCTYPE: one, before the root, with a name and an optional external identifier.
  {
    name: 'DOCTYPE with a public identifier',
    text: prolog('<!DOCTYPE svg PUBLIC "-//W3C//DTD SVG 1.1//EN" "http://www.w3.org/Graphics/SVG/1.1/DTD/svg11.dtd">')
  },
  { name: 'DOCTYPE with < in its system literal', text: prolog('<!DOCTYPE svg SYSTEM "a<b>">') },
  { name: 'DOCTYPE with an empty internal subset', text: prolog('<!DOCTYPE svg [ ]>') },
  { name: 'DOCTYPE with <', text: prolog('<!DOCTYPE svg <x>') },
  { name: 'DOCTYPE with { in its public identifier', text: prolog('<!DOCTYPE svg PUBLIC "a{b" "x">') },
  { name: 'DOCTYPE with a public identifier and no system literal', text: prolog('<!DOCTYPE svg PUBLIC "a">') },
  { name: 'two DOCTYPEs', text: prolog('<!DOCTYPE svg><!DOCTYPE svg>') },
  // tools/svg-dom.mjs throws on an internal subset that is not blank; Chromium reads its declarations.
  {
    name: 'DOCTYPE declaring an entity',
    text: replaceOnce(prolog('<!DOCTYPE svg [<!ENTITY e "ENT">]>'), 'data-legend-key="ORFs"', 'data-legend-key="A&e;B"'),
    svgDomThrows: true
  },
  { name: 'DOCTYPE declaring an attribute default', text: prolog('<!DOCTYPE svg [<!ATTLIST g data-x CDATA "d">]>'), svgDomThrows: true },
  // Namespace declarations: a URI reference, not the xml or xmlns namespace; two attributes of one expanded name.
  { name: 'relative namespace name', text: rowAttributes('xmlns:p="rel/path"') },
  { name: 'xml prefix bound to its namespace', text: rowAttributes('xmlns:xml="http://www.w3.org/XML/1998/namespace"') },
  { name: 'empty namespace name for a prefix', text: rowAttributes('xmlns:xlink=""') },
  { name: 'xml prefix bound to another namespace', text: rowAttributes('xmlns:xml="urn:x"') },
  { name: 'xmlns prefix declared', text: rowAttributes('xmlns:xmlns="urn:x"') },
  { name: 'prefix bound to the xml namespace', text: rowAttributes('xmlns:p="http://www.w3.org/XML/1998/namespace"') },
  { name: 'default namespace bound to the xml namespace', text: beforeRow('<g xmlns="http://www.w3.org/XML/1998/namespace"/>') },
  { name: 'prefix bound to the xmlns namespace', text: rowAttributes('xmlns:p="http://www.w3.org/2000/xmlns/"') },
  { name: 'namespace name with the largest port', text: rowAttributes('xmlns:p="http://h:2147483647/"') },
  { name: 'namespace name with a port above the largest', text: rowAttributes('xmlns:p="http://h:2147483648/"') },
  { name: 'namespace name with an empty port', text: rowAttributes('xmlns:p="http://h:/"') },
  { name: 'namespace name with brackets in its fragment', text: rowAttributes('xmlns:p="http://h/#[]"') },
  { name: 'namespace name with a space', text: rowAttributes('xmlns:p="a b"') },
  { name: 'namespace name with a bad percent escape', text: rowAttributes('xmlns:p="a%zz"') },
  { name: 'namespace name with a non-ASCII letter', text: rowAttributes('xmlns:p="urn:\u00fc"') },
  {
    name: 'two attributes of one expanded name',
    text: rowAttributes('xmlns:x="http://www.w3.org/1999/xlink" xlink:href="#a" x:href="#b"')
  },
  // A declaration ends when its element closes: the prefix is not bound after it.
  { name: 'prefix of a closed element', text: beforeRow('<g xmlns:p="urn:p"></g><p:g/>') },
  { name: 'prefix of an empty-element tag', text: beforeRow('<g xmlns:p="urn:p"/><p:g/>') }
]);

/**
 * @typedef {object} SvgDomFacts What a DOMParser and the Web app's Legend reader make of one text.
 * @property {string} root The root element's local name.
 * @property {string | null} namespace The root element's namespace.
 * @property {boolean} parsererror Whether the document holds a `parsererror`.
 * @property {string[]} keys The Python Legend row keys `pythonLegendRowKeys` reads.
 * @property {(string | null)[]} attributeKeys Every `data-legend-key` value under an `svg` root, in document order.
 * @property {string | null} horizontalDisplay The inline `display` of `#legend_horizontal`, when the text has one.
 */

/**
 * @param {{ pythonLegendRowKeys: (inventory: string[], results: { content: string }[]) => string[] }} reader
 *   gbdraw/web/js/services/legend-draft-rows.js
 * @param {string} text
 * @returns {SvgDomFacts} What the global DOMParser (Chromium's, or tools/svg-dom.mjs) and `reader` read from `text`.
 */
export const svgDomFacts = (reader, text) => {
  const document = new DOMParser().parseFromString(text, 'image/svg+xml');
  const root = document.documentElement;
  const svg = root.localName === 'svg' ? root : null;
  const horizontal = svg?.querySelector('#legend_horizontal');
  return {
    root: root.localName,
    namespace: root.namespaceURI,
    parsererror: Boolean(document.querySelector('parsererror')),
    keys: [...reader.pythonLegendRowKeys([], [{ content: text }])],
    attributeKeys: svg ? Array.from(svg.querySelectorAll('[data-legend-key]'), (row) => row.getAttribute('data-legend-key')) : [],
    horizontalDisplay: horizontal ? /** @type {SVGElement} */ (horizontal).style.display : null
  };
};

// What Chromium read from each text (HeadlessChrome/159.0.8154.6; probe chromium-final.py): a refused text gives
// `REFUSED`: an empty `html` root with a `parsererror`, so no rows.
/** @type {SvgDomFacts} */
const REFUSED = Object.freeze({
  root: 'html', namespace: 'http://www.w3.org/1999/xhtml', parsererror: true, keys: [],
  attributeKeys: [], horizontalDisplay: null
});
// What Chromium read from a well-formed variant of the Circular Result: its three rows.
/** @type {SvgDomFacts} */
const CIRCULAR_ROWS = Object.freeze({
  root: 'svg', namespace: 'http://www.w3.org/2000/svg', parsererror: false,
  keys: ['photosystem I', 'ORFs', 'tRNA'],
  attributeKeys: ['photosystem I', 'ORFs', 'tRNA'],
  horizontalDisplay: null
});
/** @type {Readonly<Record<string, SvgDomFacts>>} */
const CHROMIUM = {
  'circular': {
    root: 'svg', namespace: 'http://www.w3.org/2000/svg', parsererror: false,
    keys: ['photosystem I', 'ORFs', 'tRNA'],
    attributeKeys: ['photosystem I', 'ORFs', 'tRNA'],
    horizontalDisplay: null
  },
  'linear': {
    root: 'svg', namespace: 'http://www.w3.org/2000/svg', parsererror: false,
    keys: ['ORFs', 'tRNA'],
    attributeKeys: ['ORFs', 'tRNA', 'ORFs V', 'tRNA V'],
    horizontalDisplay: ''
  },
  'entities': {
    root: 'svg', namespace: 'http://www.w3.org/2000/svg', parsererror: false,
    keys: ['photosystem I', 'ORFs & R&D & <i> "q" \'a\' 😀', 'tRNA'],
    attributeKeys: ['photosystem I', 'ORFs & R&D & <i> "q" \'a\' 😀', 'tRNA'],
    horizontalDisplay: null
  },
  'no-break space as a character reference': {
    root: 'svg', namespace: 'http://www.w3.org/2000/svg', parsererror: false,
    keys: ['photosystem I', 'A\u00a0B', 'tRNA'],
    attributeKeys: ['photosystem I', 'A\u00a0B', 'tRNA'],
    horizontalDisplay: null
  },
  'comment and processing instruction': {
    root: 'svg', namespace: 'http://www.w3.org/2000/svg', parsererror: false,
    keys: ['photosystem I', 'ORFs', 'tRNA'],
    attributeKeys: ['photosystem I', 'ORFs', 'tRNA'],
    horizontalDisplay: null
  },
  'CDATA': {
    root: 'svg', namespace: 'http://www.w3.org/2000/svg', parsererror: false,
    keys: ['photosystem I', 'ORFs', 'tRNA'],
    attributeKeys: ['photosystem I', 'ORFs', 'tRNA'],
    horizontalDisplay: null
  },
  'inline style display': {
    root: 'svg', namespace: 'http://www.w3.org/2000/svg', parsererror: false,
    keys: ['ORFs V', 'tRNA V'],
    attributeKeys: ['ORFs', 'tRNA', 'ORFs V', 'tRNA V'],
    horizontalDisplay: 'none'
  },
  'greater-than and newline in attributes': {
    root: 'svg', namespace: 'http://www.w3.org/2000/svg', parsererror: false,
    keys: ['photosystem I', 'ORFs', 'tRNA'],
    attributeKeys: ['photosystem I', 'ORFs', 'tRNA'],
    horizontalDisplay: null
  },
  'CRLF line ends': {
    root: 'svg', namespace: 'http://www.w3.org/2000/svg', parsererror: false,
    keys: ['photosystem I', 'ORFs', 'tRNA'],
    attributeKeys: ['photosystem I', 'ORFs', 'tRNA'],
    horizontalDisplay: null
  },
  'tab in an attribute value': {
    root: 'svg', namespace: 'http://www.w3.org/2000/svg', parsererror: false,
    keys: ['photosystem I', 'other genes', 'tRNA'],
    attributeKeys: ['photosystem I', 'other genes', 'tRNA'],
    horizontalDisplay: null
  },
  'newline in an attribute value': {
    root: 'svg', namespace: 'http://www.w3.org/2000/svg', parsererror: false,
    keys: ['photosystem I', 'other genes', 'tRNA'],
    attributeKeys: ['photosystem I', 'other genes', 'tRNA'],
    horizontalDisplay: null
  },
  'CRLF in an attribute value': {
    root: 'svg', namespace: 'http://www.w3.org/2000/svg', parsererror: false,
    keys: ['photosystem I', 'other genes', 'tRNA'],
    attributeKeys: ['photosystem I', 'other genes', 'tRNA'],
    horizontalDisplay: null
  },
  'character reference to a tab in an attribute value': {
    root: 'svg', namespace: 'http://www.w3.org/2000/svg', parsererror: false,
    keys: ['photosystem I', 'other\tgenes', 'tRNA'],
    attributeKeys: ['photosystem I', 'other\tgenes', 'tRNA'],
    horizontalDisplay: null
  },
  'upper-case style property': {
    root: 'svg', namespace: 'http://www.w3.org/2000/svg', parsererror: false,
    keys: ['ORFs V', 'tRNA V'],
    attributeKeys: ['ORFs', 'tRNA', 'ORFs V', 'tRNA V'],
    horizontalDisplay: 'none'
  },
  'upper-case style value': {
    root: 'svg', namespace: 'http://www.w3.org/2000/svg', parsererror: false,
    keys: ['ORFs V', 'tRNA V'],
    attributeKeys: ['ORFs', 'tRNA', 'ORFs V', 'tRNA V'],
    horizontalDisplay: 'none'
  },
  'html root': {
    root: 'html', namespace: null, parsererror: false,
    keys: [],
    attributeKeys: [],
    horizontalDisplay: null
  },
  'svg root without a namespace': {
    root: 'svg', namespace: null, parsererror: false,
    keys: [],
    attributeKeys: ['photosystem I', 'ORFs', 'tRNA'],
    horizontalDisplay: null
  },
  'raw ampersand in an attribute': REFUSED,
  'raw U+000B in an attribute': REFUSED,
  'raw U+0001 in text': REFUSED,
  'upper-case entity name': REFUSED,
  'undeclared entity': REFUSED,
  'upper-case X in a character reference': REFUSED,
  'character reference to U+000B': REFUSED,
  'character reference to U+0000': REFUSED,
  'less-than in an attribute': REFUSED,
  'text before the root': REFUSED,
  'upper-case SVG root': {
    root: 'SVG', namespace: 'http://www.w3.org/2000/svg', parsererror: false,
    keys: [],
    attributeKeys: [],
    horizontalDisplay: null
  },
  'mismatched close tag': REFUSED,
  'unclosed element': REFUSED,
  'missing root close tag': REFUSED,
  'element after the root': REFUSED,
  'text after the root': REFUSED,
  'unclosed comment': REFUSED,
  'double hyphen in a comment': REFUSED,
  'XML declaration after whitespace': REFUSED,
  'unquoted attribute': REFUSED,
  'repeated attribute': REFUSED,
  'unbound namespace prefix': REFUSED,
  'nesting 5000 levels': {
    root: 'svg', namespace: 'http://www.w3.org/2000/svg', parsererror: false,
    keys: ['photosystem I', 'ORFs', 'tRNA'],
    attributeKeys: ['photosystem I', 'ORFs', 'tRNA'],
    horizontalDisplay: null
  },
  'nesting 5001 levels': REFUSED,
  'no-break space between attributes': REFUSED,
  'no-break space before >': REFUSED,
  'no-break space around =': REFUSED,
  'no-break space in an end tag': REFUSED,
  'ideographic space between attributes': REFUSED,
  'U+00D7 as an attribute name': REFUSED,
  'two colons in a name': REFUSED,
  'colon at the start of a name': REFUSED,
  'XML declaration without a version': REFUSED,
  'upper-case XML declaration': REFUSED,
  'XML declaration with standalone': CIRCULAR_ROWS,
  'XML declaration with an unknown pseudo-attribute': REFUSED,
  'XML declaration of version 2.0': REFUSED,
  'XML declaration with standalone before encoding': REFUSED,
  'XML declaration with an encoding that starts with a digit': REFUSED,
  'XML declaration with standalone maybe': REFUSED,
  'byte order mark': CIRCULAR_ROWS,
  'processing instruction xml-stylesheet': CIRCULAR_ROWS,
  'processing instruction target with a colon': REFUSED,
  'processing instruction Xml inside the root': REFUSED,
  'DOCTYPE with a public identifier': CIRCULAR_ROWS,
  'DOCTYPE with < in its system literal': CIRCULAR_ROWS,
  'DOCTYPE with an empty internal subset': CIRCULAR_ROWS,
  'DOCTYPE with <': REFUSED,
  'DOCTYPE with { in its public identifier': REFUSED,
  'DOCTYPE with a public identifier and no system literal': REFUSED,
  'two DOCTYPEs': REFUSED,
  'DOCTYPE declaring an entity': {
    root: 'svg', namespace: 'http://www.w3.org/2000/svg', parsererror: false,
    keys: ['photosystem I', 'AENTB', 'tRNA'],
    attributeKeys: ['photosystem I', 'AENTB', 'tRNA'],
    horizontalDisplay: null
  },
  'DOCTYPE declaring an attribute default': CIRCULAR_ROWS,
  'relative namespace name': CIRCULAR_ROWS,
  'xml prefix bound to its namespace': CIRCULAR_ROWS,
  'empty namespace name for a prefix': REFUSED,
  'xml prefix bound to another namespace': REFUSED,
  'xmlns prefix declared': REFUSED,
  'prefix bound to the xml namespace': REFUSED,
  'default namespace bound to the xml namespace': REFUSED,
  'prefix bound to the xmlns namespace': REFUSED,
  'namespace name with the largest port': CIRCULAR_ROWS,
  'namespace name with a port above the largest': REFUSED,
  'namespace name with an empty port': REFUSED,
  'namespace name with brackets in its fragment': CIRCULAR_ROWS,
  'namespace name with a space': REFUSED,
  'namespace name with a bad percent escape': REFUSED,
  'namespace name with a non-ASCII letter': REFUSED,
  'two attributes of one expanded name': REFUSED,
  'prefix of a closed element': REFUSED,
  'prefix of an empty-element tag': REFUSED
};

/** @type {readonly { name: string, text: string, svgDomThrows: boolean, chromium: SvgDomFacts }[]} */
export const SVG_DOM_CASES = Object.freeze(SVG_DOM_TEXTS.map(({ name, text, svgDomThrows = false }) => {
  if (!Object.hasOwn(CHROMIUM, name)) throw new Error(`no Chromium facts for ${name}`);
  return { name, text, svgDomThrows, chromium: CHROMIUM[name] };
}));
