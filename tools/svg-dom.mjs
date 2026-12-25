// An SVG DOM for Node: the subset of the browser's DOMParser and Element that the Web app's readers of a Result's
// SVG text use (Legend rows, feature paths, labels), so the same readers run in Node. The Gallery publication bridge
// (tools/publish_gallery_session.mjs) installs it to key a Session's Legend rows from its Results' SVG, as Generate
// keys them in the browser; the node tests install it too. It reads an SVG text as Chromium's DOMParser
// (`image/svg+xml`) does for what those readers ask: element names (letter case kept, as in an XML document), their
// namespaces and nesting, attribute values normalized and text with XML's character references decoded, CDATA as
// text, comments, processing instructions and the declarations skipped, and an inline `style` read for its
// declarations. A text that is not well-formed XML, or not namespace-well-formed as libxml2 checks it (names with at
// most one colon, bound prefixes, namespace names that are URI references), gives what Chromium gives: an empty
// `html` root and a `parsererror`, so no reader finds rows in it. tests/web/svg-dom.test.mjs holds the texts and what
// Chromium read from each. Two differences are kept on purpose. A DOCTYPE with an internal subset that is not blank
// throws: Chromium reads its entity and attribute declarations, which this reader does not model, and no writer of
// gbdraw writes one. And `getElementById` is on every element (see there).

// The namespace of the `html` root Chromium gives a text it refuses.
const XHTML_NAMESPACE = 'http://www.w3.org/1999/xhtml';
const XML_NAMESPACE = 'http://www.w3.org/XML/1998/namespace';
/** The deepest nesting of elements Chromium reads; it refuses a text with one more level. */
const MAX_DEPTH = 5000;
// What XML 1.0 allows in a document (Char), carriage returns already normalized away.
const NOT_XML_CHAR = /[^\t\n\x20-\uD7FF\uE000-\uFFFD\u{10000}-\u{10FFFF}]/u;
/** @param {number} code */
const isXmlChar = (code) => code === 0x9 || code === 0xA || code === 0xD || (code >= 0x20 && code <= 0xD7FF)
  || (code >= 0xE000 && code <= 0xFFFD) || (code >= 0x10000 && code <= 0x10FFFF);
/** @type {Readonly<Record<string, string>>} */
const PREDEFINED_ENTITIES = { lt: '<', gt: '>', amp: '&', quot: '"', apos: "'" };
// A predefined entity, a character reference, or an `&` that starts neither (which XML refuses).
const REFERENCE = /&(?:(lt|gt|amp|quot|apos)|#([0-9]+)|#x([0-9A-Fa-f]+));|&/g;

/**
 * @param {string} raw Text or an attribute value as written.
 * @returns {string | null} It with its references decoded; null when one is not XML's.
 */
const decodeReferences = (raw) => {
  if (!raw.includes('&')) return raw;
  let wellFormed = true;
  const text = raw.replace(REFERENCE, (_match, name, decimal, hex) => {
    if (name) return PREDEFINED_ENTITIES[name];
    const code = decimal || hex ? Number.parseInt(decimal ?? hex, decimal ? 10 : 16) : Number.NaN;
    if (isXmlChar(code)) return String.fromCodePoint(code);
    wellFormed = false;
    return '';
  });
  return wellFormed ? text : null;
};

// XML's white space (S), carriage returns already normalized to line feeds; JavaScript's `\s` takes more.
const S = '[ \\t\\n]';
// XML's name characters (NameStartChar, NameChar) without the colon, which Namespaces in XML gives its own place.
const NAME_START = String.raw`A-Z_a-z\u00C0-\u00D6\u00D8-\u00F6\u00F8-\u02FF\u0370-\u037D\u037F-\u1FFF\u200C\u200D`
  + String.raw`\u2070-\u218F\u2C00-\u2FEF\u3001-\uD7FF\uF900-\uFDCF\uFDF0-\uFFFD\u{10000}-\u{EFFFF}`;
const NC_NAME = String.raw`[${NAME_START}][${NAME_START}\-.0-9\u00B7\u0300-\u036F\u203F\u2040]*`;
// A qualified name: at most one colon, with a name on each side of it.
const NAME = String.raw`${NC_NAME}(?::${NC_NAME})?`;
const ATTRIBUTE = new RegExp(String.raw`(${NAME})${S}*=${S}*(?:"([^"<]*)"|'([^'<]*)')`, 'gu');
const START_TAG = new RegExp(String.raw`<(${NAME})((?:${S}+${NAME}${S}*=${S}*(?:"[^"<]*"|'[^'<]*'))*)${S}*(/?)>`, 'yu');
const END_TAG = new RegExp(String.raw`</(${NAME})${S}*>`, 'yu');
// A processing instruction's target has no colon; `xml` in any letter case is reserved for the XML declaration.
const PROCESSING_TARGET = new RegExp(String.raw`^<\?(${NC_NAME})(?:${S}|\?>)`, 'u');
const RESERVED_TARGET = /^xml$/i;
/** @param {string} value */
const quoted = (value) => `(?:"${value}"|'${value}')`;
const XML_DECLARATION = new RegExp(String.raw`^<\?xml${S}+version${S}*=${S}*${quoted(String.raw`1\.[0-9]*`)}`
  + String.raw`(?:${S}+encoding${S}*=${S}*${quoted(String.raw`[A-Za-z][\w.\-]*`)})?`
  + String.raw`(?:${S}+standalone${S}*=${S}*${quoted('(?:yes|no)')})?${S}*\?>`);
// The DOCTYPE up to its internal subset: a name (colons allowed) and an optional external identifier.
const SYSTEM_LITERAL = `(?:"[^"]*"|'[^']*')`;
const PUBID_LITERAL = String.raw`(?:"[ \na-zA-Z0-9\-'()+,./:=?;!*#@$_%]*"|'[ \na-zA-Z0-9\-()+,./:=?;!*#@$_%]*')`;
const DOCTYPE = new RegExp(String.raw`<!DOCTYPE${S}+[${NAME_START}:][${NAME_START}:\-.0-9\u00B7\u0300-\u036F\u203F\u2040]*`
  + String.raw`(?:${S}+(?:SYSTEM${S}+${SYSTEM_LITERAL}|PUBLIC${S}+${PUBID_LITERAL}${S}+${SYSTEM_LITERAL}))?${S}*`
  + String.raw`(?:\[${S}*\]${S}*)?(\[?)`, 'yu');
const AFTER_WHITE_SPACE = /[^ \t\n]/g;

// A URI reference as libxml2's xmlParseURISafe takes it (RFC 3986 in ASCII; `[` and `]` also in a fragment): Chromium
// refuses a namespace declaration whose name is not one.
const URI_CHAR = String.raw`(?:[A-Za-z0-9\-._~!$&'()*+,;=]|%[0-9A-Fa-f]{2})`;
const PCHAR = String.raw`(?:[A-Za-z0-9\-._~!$&'()*+,;=:@]|%[0-9A-Fa-f]{2})`;
const AUTHORITY = String.raw`//(?:(?:${URI_CHAR}|:)*@)?(?:\[[^\]]*\]|${URI_CHAR}*)(?::([0-9]+))?(?:/${PCHAR}*)*`;
const PATH_ABSOLUTE = String.raw`/(?:${PCHAR}+(?:/${PCHAR}*)*)?`;
const URI_REFERENCE = new RegExp(String.raw`^(?:[A-Za-z][A-Za-z0-9+\-.]*:(?:${AUTHORITY}|${PATH_ABSOLUTE}|${PCHAR}+(?:/${PCHAR}*)*)?`
  + String.raw`|(?:${AUTHORITY}|${PATH_ABSOLUTE}|(?:${URI_CHAR}|@)+(?:/${PCHAR}*)*)?)`
  + String.raw`(?:\?(?:${PCHAR}|[/?])*)?(?:#(?:${PCHAR}|[/?[\]])*)?$`);
/** The largest port libxml2 reads (INT_MAX). */
const MAX_PORT = 2 ** 31 - 1;
/** @param {string} name A namespace name. @returns {boolean} Whether libxml2 reads it as a URI reference. */
const isUriReference = (name) => {
  const match = URI_REFERENCE.exec(name);
  return Boolean(match) && match.slice(1).every((port) => port === undefined || Number(port) <= MAX_PORT);
};
const XMLNS_NAMESPACE = 'http://www.w3.org/2000/xmlns/';

/**
 * @param {string} source A start tag's attributes, as written.
 * @returns {Map<string, string> | null} Their values normalized (a literal tab or line end reads as a space) and
 *   decoded; null when a name repeats or a value is not XML's.
 */
const attributesOf = (source) => {
  /** @type {Map<string, string>} */
  const attributes = new Map();
  for (const [, name, double, single] of source.matchAll(ATTRIBUTE)) {
    const value = decodeReferences((double ?? single).replace(/[\t\n]/g, ' '));
    if (value === null || attributes.has(name)) return null;
    attributes.set(name, value);
  }
  return attributes;
};

/** @param {string} name A qualified name. @returns {string} Its prefix, or '' without one. */
const prefixOf = (name) => (name.includes(':') ? name.slice(0, name.indexOf(':')) : '');

/**
 * The namespaces in scope on the element being read, kept with the open elements as libxml2 keeps them: for each
 * prefix ('' for the default namespace) the names the open elements declare for it, innermost last, so a declaration
 * and a lookup cost the same at any depth and a declaration ends when its element closes.
 */
class NamespaceScope {
  /** @type {Map<string, string[]>} */
  #names = new Map();

  /** @param {string} prefix @returns {string} The namespace it names; '' when none does (an empty name undeclares). */
  get(prefix) {
    return this.#names.get(prefix)?.at(-1) ?? '';
  }

  /** @param {string} prefix @param {string} name */
  declare(prefix, name) {
    const names = this.#names.get(prefix);
    if (names) names.push(name);
    else this.#names.set(prefix, [name]);
  }

  /** @param {readonly string[]} prefixes What a closing element declared. */
  undeclare(prefixes) {
    for (const prefix of prefixes) /** @type {string[]} */ (this.#names.get(prefix)).pop();
  }
}

/**
 * Declares an element's namespaces in `scope` and checks the names it uses.
 * @param {string} name A qualified element name.
 * @param {ReadonlyMap<string, string>} attributes
 * @param {NamespaceScope} scope The scope of the element's parent; it becomes the element's own.
 * @returns {string[] | null} The prefixes the element declares, to undeclare when it closes; null when it declares a
 *   namespace Namespaces in XML refuses or uses a prefix nobody declares (the text is then refused).
 */
const declareNamespaces = (name, attributes, scope) => {
  /** @type {string[]} */
  const declared = [];
  const used = [prefixOf(name)];
  for (const [attribute, value] of attributes) {
    if (attribute !== 'xmlns' && !attribute.startsWith('xmlns:')) {
      used.push(prefixOf(attribute));
      continue;
    }
    const prefix = attribute === 'xmlns' ? '' : attribute.slice(6);
    if (prefix === 'xml' ? value !== XML_NAMESPACE : !isDeclarable(prefix, value)) return null;
    if (prefix === 'xml') continue;
    scope.declare(prefix, value);
    declared.push(prefix);
  }
  if (!used.every((prefix) => !prefix || prefix === 'xml' || scope.get(prefix))) return null;
  // Two attributes may not share a namespace and a local name (`xlink:href` and `x:href` bound to one namespace).
  const expanded = new Set();
  for (const attribute of attributes.keys()) {
    if (!attribute.includes(':') || attribute.startsWith('xmlns:')) continue;
    const key = `${namespaceOf(attribute, scope)} ${attribute.slice(attribute.indexOf(':') + 1)}`;
    if (expanded.has(key)) return null;
    expanded.add(key);
  }
  return declared;
};

/**
 * @param {string} prefix A prefix being declared ('' for the default namespace), not `xml`.
 * @param {string} value Its namespace name.
 * @returns {boolean} Whether Namespaces in XML and libxml2 allow the declaration: a URI reference that is not the
 *   `xml` or `xmlns` namespace, for a prefix that is not `xmlns`; only the default namespace may be undeclared ('').
 */
const isDeclarable = (prefix, value) => (value === ''
  ? prefix === ''
  : prefix !== 'xmlns' && value !== XML_NAMESPACE && value !== XMLNS_NAMESPACE && isUriReference(value));

/**
 * @param {string} name A qualified element name.
 * @param {NamespaceScope} scope
 * @returns {string | null} The element's namespace.
 */
const namespaceOf = (name, scope) => {
  const prefix = prefixOf(name);
  return prefix === 'xml' ? XML_NAMESPACE : scope.get(prefix) || null;
};

/**
 * @typedef {object} StyleDeclaration
 * @property {string} text The declaration as written.
 * @property {string} property Its property name, in lower case (CSS names are ASCII case-insensitive).
 * @property {string} value Its value without `!important`; a keyword in lower case, as CSS serializes it.
 */

/** @param {string | null} style An inline `style` value. @returns {StyleDeclaration[]} Its declarations, in order. */
const styleDeclarations = (style) => String(style || '')
  .split(';')
  .map((text) => text.trim())
  .filter(Boolean)
  .map((text) => {
    const colon = text.indexOf(':');
    const property = (colon < 0 ? text : text.slice(0, colon)).trim().toLowerCase();
    const value = colon < 0 ? '' : text.slice(colon + 1).trim().replace(/\s*!important$/i, '');
    return { text, property, value: /^[A-Za-z-]+$/.test(value) ? value.toLowerCase() : value };
  });

const selectorParts = (selector) => String(selector || '')
  .split(/\s*,\s*/)
  .map((part) => part.trim())
  .filter(Boolean);

const matchesSelectorPart = (element, selector) => {
  let source = String(selector || '').trim();
  if (!source) return false;
  const exclusions = Array.from(source.matchAll(/:not\(([^)]+)\)/g), (match) => match[1]);
  source = source.replace(/:not\([^)]+\)/g, '');

  const tag = source.match(/^([\w:-]+)/)?.[1] || '';
  if (tag && element.localName !== tag) return false;
  const id = source.match(/#([\w:-]+)/)?.[1] || '';
  if (id && element.id !== id) return false;
  const className = source.match(/\.([\w-]+)/)?.[1] || '';
  if (className) {
    const classes = String(element.getAttribute('class') || '').split(/\s+/).filter(Boolean);
    if (!classes.includes(className)) return false;
  }

  for (const match of source.matchAll(/\[([\w:-]+)(?:\s*(\^?=)\s*(["'])(.*?)\3)?\]/g)) {
    const [, name, operator, , expected = ''] = match;
    const actual = element.getAttribute(name);
    if (actual === null) return false;
    if (operator === '=' && actual !== expected) return false;
    if (operator === '^=' && !actual.startsWith(expected)) return false;
  }
  return exclusions.every((excluded) => !matchesSelectorPart(element, excluded));
};

// A selector part as compound selectors and the combinators between them
// (' ' descendant, '>' child), split outside brackets and parentheses.
const selectorChain = (selector) => {
  const chain = [];
  let current = '';
  let depth = 0;
  let combinator = '';
  const push = () => {
    if (!current) return;
    if (chain.length) chain.push(combinator || ' ');
    chain.push(current);
    current = '';
    combinator = '';
  };
  for (const character of String(selector || '').trim()) {
    if (character === '[' || character === '(') depth += 1;
    if (character === ']' || character === ')') depth -= 1;
    if (depth === 0 && (character === '>' || /\s/.test(character))) {
      push();
      if (character === '>') combinator = '>';
      continue;
    }
    current += character;
  }
  push();
  return chain;
};

// Whether `element` matches the compound at `index` of `chain` and its ancestors match the rest.
const matchesChain = (element, chain, index = chain.length - 1) => {
  if (!element || !matchesSelectorPart(element, chain[index])) return false;
  if (index === 0) return true;
  if (chain[index - 1] === '>') return matchesChain(element.parentElement, chain, index - 2);
  for (let node = element.parentElement; node; node = node.parentElement) {
    if (matchesChain(node, chain, index - 2)) return true;
  }
  return false;
};

const matchesSelector = (element, selector) => matchesChain(element, selectorChain(selector));

class SvgElement {
  /**
   * @param {string} tagName The qualified name as written.
   * @param {Map<string, string>} [attributes] Decoded values.
   * @param {string | null} [namespaceURI]
   */
  constructor(tagName, attributes = new Map(), namespaceURI = null) {
    this.tagName = tagName;
    this.localName = tagName.replace(/^.*:/, '');
    this.namespaceURI = namespaceURI;
    this.attributes = attributes;
    /** @type {SvgElement[]} */
    this.children = [];
    /** @type {(SvgElement | string)[]} Element children and decoded text runs, in document order. */
    this.childNodes = [];
    /** @type {SvgElement | null} */
    this.parentElement = null;
    const element = this;
    // The inline style: `display` reads and writes its declaration in the `style` attribute, as the browser's does.
    this.style = {
      /** @param {string} name */
      getPropertyValue: (name) => styleDeclarations(element.getAttribute('style'))
        .filter((declaration) => declaration.property === name.toLowerCase()).map(({ value }) => value).pop() ?? '',
      /** @param {string} name @param {string} value An empty value removes the declaration. */
      setProperty: (name, value) => {
        const declarations = [
          ...styleDeclarations(element.getAttribute('style'))
            .filter(({ property }) => property !== name.toLowerCase()).map(({ text }) => text),
          ...(value ? [`${name}: ${value}`] : [])
        ];
        if (declarations.length > 0) element.setAttribute('style', declarations.join('; '));
        else element.removeAttribute('style');
      },
      /** @param {string} name */
      removeProperty: (name) => element.style.setProperty(name, ''),
      get display() { return element.style.getPropertyValue('display'); },
      set display(value) { element.style.setProperty('display', String(value ?? '')); }
    };
  }

  get id() {
    return this.getAttribute('id') || '';
  }

  // Creates elements of this DOM (a Legend caption's tspans).
  get ownerDocument() {
    return {
      createElementNS: (/** @type {string} */ namespace, /** @type {string} */ tagName) => (
        new SvgElement(tagName, new Map(), namespace)
      )
    };
  }

  /** The element's descendants in document order, walked without recursion (5000 levels deep at most). */
  * descendants() {
    const pending = [...this.children].reverse();
    while (pending.length > 0) {
      const node = /** @type {SvgElement} */ (pending.pop());
      yield node;
      for (let index = node.children.length - 1; index >= 0; index -= 1) pending.push(node.children[index]);
    }
  }

  // The text the element and its descendants hold, in document order; setting it replaces the children, as the
  // DOM does.
  get textContent() {
    const parts = [];
    const pending = [...this.childNodes].reverse();
    while (pending.length > 0) {
      const node = /** @type {SvgElement | string} */ (pending.pop());
      if (typeof node === 'string') parts.push(node);
      else for (let index = node.childNodes.length - 1; index >= 0; index -= 1) pending.push(node.childNodes[index]);
    }
    return parts.join('');
  }

  set textContent(value) {
    this.children.forEach((child) => { child.parentElement = null; });
    this.children = [];
    this.childNodes = [String(value ?? '')];
  }

  /** @param {string} name */
  getAttribute(name) {
    return this.attributes.get(name) ?? null;
  }

  /** @param {string} name */
  hasAttribute(name) {
    return this.attributes.has(name);
  }

  /** @param {string} name @param {unknown} value */
  setAttribute(name, value) {
    this.attributes.set(name, String(value));
  }

  /** @param {string} name */
  removeAttribute(name) {
    this.attributes.delete(name);
  }

  /** @param {SvgElement} child */
  appendChild(child) {
    const parent = child.parentElement;
    if (parent) {
      parent.children = parent.children.filter((item) => item !== child);
      parent.childNodes = parent.childNodes.filter((item) => item !== child);
    }
    child.parentElement = this;
    this.children.push(child);
    this.childNodes.push(child);
    return child;
  }

  /**
   * Places `child` before `reference` (at the end when it is null), as the DOM does.
   * @param {SvgElement} child @param {SvgElement | null} reference
   */
  insertBefore(child, reference) {
    if (reference === null) return this.appendChild(child);
    this.appendChild(child);
    for (const list of [this.children, this.childNodes]) {
      list.pop();
      list.splice(list.indexOf(reference), 0, child);
    }
    return child;
  }

  /**
   * A copy of the element (name, namespace, attributes), with copies of its children and text runs when `deep`, as
   * the DOM's.
   * @param {boolean} [deep]
   * @returns {SvgElement}
   */
  cloneNode(deep = false) {
    const copy = new SvgElement(this.tagName, new Map(this.attributes), this.namespaceURI);
    if (deep) {
      for (const node of this.childNodes) {
        if (typeof node === 'string') copy.childNodes.push(node);
        else copy.appendChild(node.cloneNode(true));
      }
    }
    return copy;
  }

  /** Takes the element out of its parent, as the DOM does. */
  remove() {
    const parent = this.parentElement;
    if (!parent) return;
    parent.children = parent.children.filter((item) => item !== this);
    parent.childNodes = parent.childNodes.filter((item) => item !== this);
    this.parentElement = null;
  }

  /** @param {string} selector */
  querySelectorAll(selector) {
    const selectors = selectorParts(selector);
    return [...this.descendants()].filter((node) => selectors.some((part) => matchesSelector(node, part)));
  }

  /** @param {string} selector */
  querySelector(selector) {
    return this.querySelectorAll(selector)[0] || null;
  }

  /** @param {string} selector */
  closest(selector) {
    const selectors = selectorParts(selector);
    for (let node = /** @type {SvgElement | null} */ (this); node; node = node.parentElement) {
      if (selectors.some((part) => matchesSelector(node, part))) return node;
    }
    return null;
  }

  /**
   * Every element has it here; in Chromium only an `svg` element of the SVG namespace does (SVGSVGElement). The node
   * tests write `<svg>` without `xmlns`, and gbdraw's writers always declare it.
   * @param {string} id
   */
  getElementById(id) {
    if (this.id === id) return this;
    for (const node of this.descendants()) if (node.id === id) return node;
    return null;
  }

  getBBox() {
    const explicit = String(this.getAttribute('data-fake-bbox') || '')
      .trim()
      .split(/[\s,]+/)
      .map(Number);
    if (explicit.length === 4 && explicit.every(Number.isFinite)) {
      return { x: explicit[0], y: explicit[1], width: explicit[2], height: explicit[3] };
    }
    const viewBox = String(this.getAttribute('viewBox') || '')
      .trim()
      .split(/[\s,]+/)
      .map(Number);
    if (viewBox.length === 4 && viewBox.every(Number.isFinite)) {
      return { x: viewBox[0], y: viewBox[1], width: viewBox[2], height: viewBox[3] };
    }
    return { x: 0, y: 0, width: 100, height: 100 };
  }
}

/**
 * @typedef {object} OpenElement
 * @property {SvgElement} element
 * @property {string[]} declared The prefixes it declares.
 */

class SvgRoot extends SvgElement {
  /** @param {unknown} content An SVG text. */
  constructor(content) {
    super('html', new Map(), XHTML_NAMESPACE);
    this.content = String(content ?? '');
    /** Whether the text is not well-formed XML (Chromium's DOMParser then gives a `parsererror`). */
    // One leading byte order mark is not part of the document, as in Chromium.
    this.malformed = !this.#parse(this.content.replace(/^\uFEFF/, '').replace(/\r\n?/g, '\n'));
    if (this.malformed) {
      this.tagName = 'html';
      this.localName = 'html';
      this.namespaceURI = XHTML_NAMESPACE;
      this.attributes = new Map();
      this.children = [];
      this.childNodes = [];
    }
  }

  /**
   * A deep copy is the root itself (its serialization is the parsed text); a shallow one is an element of its name,
   * namespace and attributes.
   * @param {boolean} [deep]
   * @returns {SvgElement}
   */
  cloneNode(deep = false) {
    return deep ? this : super.cloneNode(false);
  }

  /**
   * Reads the root element into this one and the rest under it, in one pass that stops at the first thing XML
   * refuses, so a malformed text costs no more than reading it once.
   * @param {string} text The text with its line ends normalized.
   * @returns {boolean} Whether the text is well-formed.
   */
  #parse(text) {
    if (NOT_XML_CHAR.test(text)) return false;
    /** @type {OpenElement[]} */
    const stack = [];
    const scope = new NamespaceScope();
    let rooted = false;
    let doctyped = false;
    let index = 0;
    while (index < text.length) {
      const open = text.indexOf('<', index);
      const run = text.slice(index, open < 0 ? text.length : open);
      const parent = stack.at(-1)?.element;
      if (run && parent) {
        const decoded = run.includes(']]>') ? null : decodeReferences(run);
        if (decoded === null) return false;
        parent.childNodes.push(decoded);
      } else if (/[^ \t\n]/.test(run)) {
        return false;
      }
      if (open < 0) break;
      index = open;
      if (text.startsWith('<!--', index)) {
        const close = text.indexOf('-->', index + 4);
        const body = close < 0 ? '' : text.slice(index + 4, close);
        if (close < 0 || body.includes('--') || body.endsWith('-')) return false;
        index = close + 3;
      } else if (text.startsWith('<![CDATA[', index)) {
        const close = text.indexOf(']]>', index + 9);
        if (close < 0 || !parent) return false;
        if (close > index + 9) parent.childNodes.push(text.slice(index + 9, close));
        index = close + 3;
      } else if (text.startsWith('<?', index)) {
        const close = text.indexOf('?>', index + 2);
        const target = close < 0 ? undefined : PROCESSING_TARGET.exec(text.slice(index, close + 2))?.[1];
        if (target === undefined || (RESERVED_TARGET.test(target) && (index !== 0 || !XML_DECLARATION.test(text)))) {
          return false;
        }
        index = close + 2;
      } else if (text.startsWith('<!DOCTYPE', index)) {
        DOCTYPE.lastIndex = index;
        const doctype = rooted || doctyped ? null : DOCTYPE.exec(text);
        if (doctype?.[1]) {
          // An internal subset that is not blank: declarations Chromium reads (entities, attribute defaults) or that it
          // refuses. Neither is modelled here, so fail loudly unless the text simply ends in white space.
          AFTER_WHITE_SPACE.lastIndex = DOCTYPE.lastIndex;
          if (!AFTER_WHITE_SPACE.test(text)) return false;
          throw new Error("svg-dom does not read a DOCTYPE's internal subset; Chromium reads its declarations");
        }
        if (!doctype || text[DOCTYPE.lastIndex] !== '>') return false;
        doctyped = true;
        index = DOCTYPE.lastIndex + 1;
      } else if (text.startsWith('</', index)) {
        END_TAG.lastIndex = index;
        const name = END_TAG.exec(text)?.[1];
        const closed = stack.pop();
        if (name === undefined || closed?.element.tagName !== name) return false;
        scope.undeclare(closed.declared);
        index = END_TAG.lastIndex;
      } else {
        START_TAG.lastIndex = index;
        const tag = START_TAG.exec(text);
        if (!tag || (rooted && !parent) || stack.length >= MAX_DEPTH) return false;
        const [, name, source, selfClosing] = tag;
        const attributes = attributesOf(source);
        const declared = attributes && declareNamespaces(name, attributes, scope);
        if (!attributes || !declared) return false;
        let element = /** @type {SvgElement} */ (this);
        if (parent) {
          element = parent.appendChild(new SvgElement(name, attributes, namespaceOf(name, scope)));
        } else {
          rooted = true;
          this.tagName = name;
          this.localName = name.replace(/^.*:/, '');
          this.namespaceURI = namespaceOf(name, scope);
          this.attributes = attributes;
        }
        if (selfClosing) scope.undeclare(declared);
        else stack.push({ element, declared });
        index = START_TAG.lastIndex;
      }
    }
    return rooted && stack.length === 0;
  }
}

/** @param {string} value An attribute value, held decoded. @returns {string} It written for a double-quoted value. */
const quoteAttribute = (value) => String(value).replace(/&/g, '&amp;').replace(/"/g, '&quot;').replace(/</g, '&lt;');
/** @param {string} value A text run, held decoded. @returns {string} It written as XML character data. */
const escapeText = (value) => value.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');

/**
 * The element and its descendants as markup written from the tree, with the changes made to it since it was parsed.
 * The `XMLSerializer` that `installSvgDom` installs gives the parsed text back unchanged; a test that reads what an
 * admission changed in a Result serializes with this one. Attribute values and text runs are held decoded (as
 * DOMParser gives them), so they are encoded again here.
 * @param {SvgElement | string} node
 * @returns {string}
 */
export const serializeSvgTree = (node) => {
  if (typeof node === 'string') return escapeText(node);
  const attributes = [...node.attributes].map(([name, value]) => ` ${name}="${quoteAttribute(value)}"`).join('');
  return `<${node.tagName}${attributes}>${node.childNodes.map(serializeSvgTree).join('')}</${node.tagName}>`;
};

/** Installs this DOM as `globalThis.DOMParser` (and an `XMLSerializer` that gives a parsed text back). */
export const installSvgDom = () => {
  globalThis.DOMParser = class {
    /** @param {string} content */
    parseFromString(content) {
      const root = new SvgRoot(content);
      return {
        documentElement: root,
        querySelector: (/** @type {string} */ selector) => (selector === 'parsererror' && root.malformed
          ? { textContent: 'parse error' }
          : null)
      };
    }
  };
  globalThis.XMLSerializer = class {
    serializeToString(node) {
      return String(node?.content || '');
    }
  };
};
