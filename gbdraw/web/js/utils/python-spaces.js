// @ts-check
// Python's str.strip, str.rstrip and str.split for the readers that follow a
// Python reader (R4), with the spaces Python's `\s` names (`PYTHON_SPACE_PATTERN`,
// generated from gbdraw/layout/record_placement.py): String.trim also removes
// U+FEFF, which Python keeps, and keeps U+001C-U+001F and U+0085, which Python
// removes (OV-3760).
import { PYTHON_SPACE_PATTERN } from '../contracts/schema.generated.js';

const AROUND = new RegExp(`^${PYTHON_SPACE_PATTERN}+|${PYTHON_SPACE_PATTERN}+$`, 'g');
const TRAILING = new RegExp(`${PYTHON_SPACE_PATTERN}+$`);
/** A run of the spaces str.split() splits at. */
export const PYTHON_SPACES = new RegExp(`${PYTHON_SPACE_PATTERN}+`);
/** @param {string} text */
export const pythonStrip = (text) => text.replace(AROUND, '');
/** @param {string} text */
export const pythonStripEnd = (text) => text.replace(TRAILING, '');
