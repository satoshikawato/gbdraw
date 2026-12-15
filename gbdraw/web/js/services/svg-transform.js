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
// The characters the HTML parser reads for the references 0x80 to 0x9F
// (Windows-1252; the five it leaves undefined stay).
const C1_REFERENCES = '\u20ac\x81\u201a\u0192\u201e\u2026\u2020\u2021\u02c6\u2030\u0160\u2039\u0152\x8d\u017d\x8f'
  + '\x90\u2018\u2019\u201c\u201d\u2022\u2013\u2014\u02dc\u2122\u0161\u203a\u0153\x9d\u017e\u0178';
/**
 * The character the HTML parser reads for a numeric character reference: U+FFFD
 * for one that names no character (0, a surrogate, above U+10FFFF).
 * @param {number} codePoint
 */
const referencedCharacter = (codePoint) => {
  if (codePoint === 0 || codePoint > 0x10ffff || (codePoint >= 0xd800 && codePoint <= 0xdfff)) return '\ufffd';
  return codePoint >= 0x80 && codePoint <= 0x9f ? C1_REFERENCES[codePoint - 0x80] : String.fromCodePoint(codePoint);
};
/**
 * An SVG attribute value as written in a Result's text, read as the DOM Load
 * builds holds it: each literal tab, line feed or carriage return (a CRLF as
 * one) a space, as the XML parse reads it, then its numeric references closed
 * by `;` and the five XML entities replaced by the characters the sanitizer's
 * HTML parser reads for them. Other reference forms (a numeric reference
 * without `;`, an entity name in another case) are kept as written: no gbdraw
 * writer writes them.
 * @param {string} text
 */
export const decodeAttributeText = (text) => text.replace(/\r\n?|[\t\n]/g, ' ').replace(
  /&(?:#x([0-9a-f]+)|#([0-9]+)|(quot|apos|amp|lt|gt));/gi,
  (_entity, hex, decimal, name) => (hex !== undefined
    ? referencedCharacter(parseInt(hex, 16))
    : decimal !== undefined ? referencedCharacter(Number(decimal)) : XML_ENTITIES[name.toLowerCase()])
);
