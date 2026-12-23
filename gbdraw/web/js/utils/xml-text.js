// @ts-check
// Python's `xml_safe_text` (gbdraw/core/text.py), the one rule for text gbdraw draws (OV-4561): each character
// XML 1.0 forbids reads as a space, in a drawn text, in its measurement and in a Legend key derived from it. The
// pattern comes from Python through the generated contracts.
import { XML_FORBIDDEN_CHARACTER_PATTERN } from '../contracts/schema.generated.js';

const XML_FORBIDDEN_CHARACTERS = new RegExp(XML_FORBIDDEN_CHARACTER_PATTERN, 'gu');

/**
 * `text` with each character XML 1.0 forbids read as a space.
 * @param {string} text
 * @returns {string}
 */
export const xmlSafeText = (text) => text.replace(XML_FORBIDDEN_CHARACTERS, ' ');

/**
 * A JSON text with each character XML forbids written as its JSON escape `\uXXXX`: Python's `xml_safe_json`, for
 * data a Result embeds (the exported item), not text it draws. The value it reads as stays exact. `JSON.stringify`
 * escapes the C0 controls and a lone surrogate itself, but writes U+FFFE and U+FFFF as they are.
 * @param {string} jsonText
 * @returns {string}
 */
export const xmlSafeJson = (jsonText) => jsonText.replace(
  XML_FORBIDDEN_CHARACTERS, (character) => `\\u${character.charCodeAt(0).toString(16).padStart(4, '0')}`
);
