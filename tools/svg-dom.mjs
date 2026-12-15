// An SVG DOM for Node: the subset of the browser's DOMParser and Element that the Web app's readers of a Result's
// SVG text use (Legend rows, feature paths, labels), so the same readers run in Node. The Gallery publication bridge
// (tools/publish_gallery_session.mjs) installs it to key a Session's Legend rows from its Results' SVG, as Generate
// keys them in the browser; the node tests install it too. It reads an SVG text as Chromium's DOMParser does for what
// those readers ask: element names and nesting, attribute values and text with XML entities decoded, CDATA as text,
// comments, processing instructions and the declaration skipped, and an inline `style` read for `display`. An element
// name keeps no letter case (`localName` is lower case and a type selector matches either case), unlike an XML
// document; no reader compares a mixed-case name.

/** @param {unknown} value The text as written, with XML's predefined and numeric character references. */
const decodeEntities = (value) => String(value ?? '').replace(
  /&(?:#x([0-9a-f]+)|#(\d+)|(lt|gt|quot|apos|amp));/gi,
  (match, hex, decimal, name) => {
    if (hex || decimal) return String.fromCodePoint(Number.parseInt(hex || decimal, hex ? 16 : 10));
    return { lt: '<', gt: '>', quot: '"', apos: "'", amp: '&' }[name.toLowerCase()] ?? match;
  }
);

/** @param {string} value Text to keep as written, so that `decodeEntities` gives it back. */
const encodeText = (value) => value.replace(/&/g, '&amp;').replace(/</g, '&lt;');

/** @param {string} source A start tag. @returns {Map<string, string>} Its attributes, values decoded. */
const parseAttributes = (source) => {
  const attributes = new Map();
  for (const match of String(source || '').matchAll(/([\w:.-]+)\s*=\s*(?:"([^"]*)"|'([^']*)')/g)) {
    attributes.set(match[1], decodeEntities(match[2] ?? match[3]));
  }
  return attributes;
};

/**
 * @param {string | null} style An inline `style` value.
 * @returns {{ text: string, property: string, value: string }[]} Its declarations as written, in order.
 */
const styleDeclarations = (style) => String(style || '')
  .split(';')
  .map((text) => text.trim())
  .filter(Boolean)
  .map((text) => {
    const colon = text.indexOf(':');
    const property = (colon < 0 ? text : text.slice(0, colon)).trim();
    return { text, property, value: colon < 0 ? '' : text.slice(colon + 1).trim().replace(/\s*!important$/i, '') };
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
  if (tag && element.localName !== tag.toLowerCase()) return false;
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
  constructor(source) {
    const tagName = String(source || '').match(/^<\s*([\w:-]+)/)?.[1] || '';
    this.tagName = tagName;
    this.localName = tagName.toLowerCase().replace(/^.*:/, '');
    this.attributes = parseAttributes(source);
    this.children = [];
    // Element children and text runs (strings, as written), in document order.
    this.childNodes = [];
    this.parentElement = null;
    const element = this;
    // The inline style: `display` reads and writes its declaration in the `style` attribute, as the browser's does.
    this.style = {
      /** @param {string} name */
      getPropertyValue: (name) => styleDeclarations(element.getAttribute('style'))
        .filter((declaration) => declaration.property === name).map(({ value }) => value).pop() ?? '',
      /** @param {string} name @param {string} value An empty value removes the declaration. */
      setProperty: (name, value) => {
        const declarations = [
          ...styleDeclarations(element.getAttribute('style')).filter(({ property }) => property !== name).map(({ text }) => text),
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

  // Creates elements of the fake (a Legend caption's tspans).
  get ownerDocument() {
    return { createElementNS: (_namespace, tagName) => new SvgElement(`<${tagName}>`) };
  }

  // The text the element and its descendants hold, in document order,
  // entities decoded; setting it replaces the children, as the DOM does.
  get textContent() {
    return this.childNodes
      .map((node) => (typeof node === 'string' ? decodeEntities(node) : node.textContent))
      .join('');
  }

  set textContent(value) {
    this.children.forEach((child) => { child.parentElement = null; });
    this.children = [];
    this.childNodes = [encodeText(String(value ?? ''))];
  }

  getAttribute(name) {
    return this.attributes.has(name) ? this.attributes.get(name) : null;
  }

  hasAttribute(name) {
    return this.attributes.has(name);
  }

  setAttribute(name, value) {
    this.attributes.set(name, String(value));
  }

  removeAttribute(name) {
    this.attributes.delete(name);
  }

  appendChild(child) {
    if (child.parentElement) {
      child.parentElement.children = child.parentElement.children.filter((item) => item !== child);
      child.parentElement.childNodes = child.parentElement.childNodes.filter((item) => item !== child);
    }
    child.parentElement = this;
    this.children.push(child);
    this.childNodes.push(child);
    return child;
  }

  querySelectorAll(selector) {
    const selectors = selectorParts(selector);
    const matches = [];
    const visit = (node) => {
      node.children.forEach((child) => {
        if (selectors.some((part) => matchesSelector(child, part))) matches.push(child);
        visit(child);
      });
    };
    visit(this);
    return matches;
  }

  querySelector(selector) {
    return this.querySelectorAll(selector)[0] || null;
  }

  closest(selector) {
    const selectors = selectorParts(selector);
    for (let node = this; node; node = node.parentElement) {
      if (selectors.some((part) => matchesSelector(node, part))) return node;
    }
    return null;
  }

  getElementById(id) {
    if (this.id === id) return this;
    for (const child of this.children) {
      const found = child.getElementById(id);
      if (found) return found;
    }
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

// The tokens of an SVG text: a comment, CDATA, a processing instruction (the XML declaration among them), a
// document type declaration, or a tag (whose quoted attribute values may hold '>').
const TOKEN_PATTERN = /<!--[\s\S]*?-->|<!\[CDATA\[([\s\S]*?)\]\]>|<\?[\s\S]*?\?>|<!DOCTYPE[^[>]*(?:\[[\s\S]*?\])?\s*>|<\/?([\w:.-]+)(?:[^>"']|"[^"]*"|'[^']*')*>/g;

class SvgRoot extends SvgElement {
  constructor(content) {
    super('<svg>');
    this.content = String(content || '');
    this.#parse();
  }

  cloneNode() {
    return this;
  }

  // The elements under the first `svg` element, in document order; without one the document is not SVG ('html',
  // which `parseFromString` reports as a parser error).
  #parse() {
    const stack = [];
    let found = false;
    let textStart = 0;
    for (const match of this.content.matchAll(TOKEN_PATTERN)) {
      const [token, cdata, name] = match;
      const text = this.content.slice(textStart, match.index);
      textStart = match.index + token.length;
      const parent = stack[stack.length - 1];
      if (text && parent) parent.childNodes.push(text);
      if (cdata !== undefined) {
        if (parent && cdata) parent.childNodes.push(encodeText(cdata));
        continue;
      }
      if (name === undefined) continue;
      if (token.startsWith('</')) {
        stack.pop();
        if (stack.length === 0 && found) break;
        continue;
      }
      const selfClosing = /\/\s*>$/.test(token);
      if (!found) {
        if (name.toLowerCase().replace(/^.*:/, '') !== 'svg') continue;
        found = true;
        this.tagName = name;
        this.attributes = parseAttributes(token);
        if (selfClosing) break;
        stack.push(this);
        continue;
      }
      const element = new SvgElement(token);
      parent.appendChild(element);
      if (!selfClosing) stack.push(element);
    }
    this.localName = found ? 'svg' : 'html';
  }
}

/** Installs this DOM as `globalThis.DOMParser` (and an `XMLSerializer` that gives a parsed text back). */
export const installSvgDom = () => {
  globalThis.DOMParser = class {
    parseFromString(content) {
      const root = new SvgRoot(content);
      return {
        documentElement: root,
        querySelector: (selector) => (selector === 'parsererror' && root.localName !== 'svg'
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
