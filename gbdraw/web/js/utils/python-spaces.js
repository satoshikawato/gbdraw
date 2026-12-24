// @ts-check
// Python's str.strip, str.rstrip and str.split for the readers that follow a
// Python reader (R4), with the spaces Python's `\s` names (`PYTHON_SPACE_PATTERN`,
// generated from gbdraw/layout/record_placement.py): String.trim also removes
// U+FEFF, which Python keeps, and keeps U+001C-U+001F and U+0085, which Python
// removes.
import { PYTHON_SPACE_PATTERN } from '../contracts/schema.generated.js';

/**
 * A text read whole (every text is one) up to its end: the text up to its last character that
 * `space` (one character's pattern) does not match (group 1), then the run of `space`s after it.
 * The first part runs to the end and steps back to that character, so a reading takes time in
 * proportion to the text's length; a search for the trailing run would start at each space of
 * every inner run (OV-4700).
 * @param {string} space
 */
const keptThenTrailing = (space) => `((?:[\\s\\S]*(?!${space})[\\s\\S])?)${space}*$`;

/**
 * `text` without the characters `space` matches at its ends, as Python's `str.strip(chars)`.
 * @param {string} space one character's pattern
 * @returns {(text: string) => string}
 */
export const stripperOf = (space) => {
  const whole = new RegExp(`^${space}*${keptThenTrailing(space)}`);
  return (text) => text.replace(whole, '$1');
};

const STRIP_END = new RegExp(`^${keptThenTrailing(PYTHON_SPACE_PATTERN)}`);
/** A run of the spaces str.split() splits at. */
export const PYTHON_SPACES = new RegExp(`${PYTHON_SPACE_PATTERN}+`);
export const pythonStrip = stripperOf(PYTHON_SPACE_PATTERN);
/** @param {string} text */
export const pythonStripEnd = (text) => text.replace(STRIP_END, '$1');
