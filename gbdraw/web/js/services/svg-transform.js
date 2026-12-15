// @ts-check
const SVG_NUMBER = '[+-]?(?:\\d+(?:\\.\\d*)?|\\.\\d+)(?:[eE][+-]?\\d+)?';
const LEADING_TRANSLATE = new RegExp(
  `^(\\s*)translate\\(\\s*(${SVG_NUMBER})(?:\\s*,\\s*|\\s+)(${SVG_NUMBER})?\\s*\\)`
);
const ANY_TRANSLATE = new RegExp(
  `translate\\(\\s*(${SVG_NUMBER})(?:\\s*,\\s*|\\s+)(${SVG_NUMBER})?\\s*\\)`
);

/**
 * @param {unknown} value
 * @param {number} [fallback]
 */
const finiteNumber = (value, fallback = 0) => {
  const number = Number(value);
  return Number.isFinite(number) ? number : fallback;
};

/** @param {unknown} transformStr */
export const readLeadingTranslate = (transformStr) => {
  const source = String(transformStr || '');
  const match = source.match(LEADING_TRANSLATE);
  if (!match) {
    return { found: false, x: 0, y: 0, prefix: '', tail: source };
  }
  return {
    found: true,
    x: finiteNumber(match[2]),
    y: finiteNumber(match[3]),
    prefix: match[1] || '',
    tail: source.slice(match[0].length)
  };
};

/**
 * @param {unknown} transformStr
 * @param {unknown} x
 * @param {unknown} y
 */
export const replaceLeadingTranslate = (transformStr, x, y) => {
  const source = String(transformStr || '');
  const leading = readLeadingTranslate(source);
  const translation = `translate(${finiteNumber(x)},${finiteNumber(y)})`;
  if (!leading.found) {
    return `${translation}${source.trim() ? ` ${source}` : ''}`;
  }
  return `${leading.prefix}${translation}${leading.tail}`;
};

/**
 * @param {unknown} transformStr
 * @param {unknown} x
 * @param {unknown} y
 */
export const prependTranslate = (transformStr, x, y) => {
  const source = String(transformStr || '');
  const translation = `translate(${finiteNumber(x)},${finiteNumber(y)})`;
  return `${translation}${source.trim() ? ` ${source}` : ''}`;
};

/** @param {unknown} transformStr */
export const parseTransform = (transformStr) => {
  const source = String(transformStr || '');
  const leading = readLeadingTranslate(source);
  if (leading.found) return { x: leading.x, y: leading.y };
  const match = source.match(ANY_TRANSLATE);
  return match
    ? { x: finiteNumber(match[1]), y: finiteNumber(match[2]) }
    : { x: 0, y: 0 };
};

/**
 * Ends a press on a drag target: true when its translate is no longer the
 * pressed one. A target that did not move gets its `transform` attribute back
 * as it was written, so a press that moves nothing changes nothing.
 * @param {Element} element
 * @param {string | null} pressedTransform The attribute when the press began.
 */
export const releasePressedTransform = (element, pressedTransform) => {
  const pressed = parseTransform(pressedTransform);
  const released = parseTransform(element.getAttribute('transform'));
  if (pressed.x !== released.x || pressed.y !== released.y) return true;
  if (pressedTransform === null) {
    element.removeAttribute('transform');
  } else {
    element.setAttribute('transform', pressedTransform);
  }
  return false;
};

/** @type {Record<string, string>} */
const XML_ENTITIES = { quot: '"', apos: "'", amp: '&', lt: '<', gt: '>' };
/**
 * An SVG attribute value as written in the Result's text, read as the DOM
 * reads it (XML attribute-value normalization): each literal tab, line feed
 * or carriage return (a CRLF as one) a space, then its character and entity
 * references replaced by their characters.
 * @param {string} text
 */
export const decodeAttributeText = (text) => text.replace(/\r\n?|[\t\n]/g, ' ').replace(
  /&(?:#x([0-9a-f]+)|#([0-9]+)|(quot|apos|amp|lt|gt));/gi,
  (_entity, hex, decimal, name) => (hex !== undefined
    ? String.fromCodePoint(parseInt(hex, 16))
    : decimal !== undefined ? String.fromCodePoint(Number(decimal)) : XML_ENTITIES[name.toLowerCase()])
);
