// @ts-check
// Python's str.strip, str.rstrip and str.split, and the lines of a text table,
// for the readers that follow a Python reader (R4), with the spaces Python's
// `\s` names (`PYTHON_SPACE_PATTERN`, generated from
// gbdraw/core/typed_list.py): String.trim also removes U+FEFF, which Python
// keeps, and keeps U+001C-U+001F and U+0085, which Python removes.
import { PYTHON_SPACE_PATTERN, TYPED_LIST_TRIMMED_PATTERN } from '../contracts/schema.generated.js';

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
/**
 * A key cell of a text table as both sides read it (gbdraw/io/table_text.py::strip_table_cell): without the spaces
 * str.strip takes and the U+FEFF around it, in any order. Python owns the characters, those an item of a typed list
 * loses (`TYPED_LIST_TRIMMED_PATTERN`, generated from gbdraw/core/typed_list.py).
 */
export const stripTableCell = stripperOf(TYPED_LIST_TRIMMED_PATTERN);

/**
 * A line of a text table that has a row: its 1-based line in the file and its text without the line end.
 * @typedef {{ line: number, text: string }} TableLine
 */
/**
 * The lines with a row of a text table, as Python reads them for every table
 * (gbdraw/io/table_text.py::read_table_lines): every U+FEFF at the start of the
 * text goes (a file saved again may hold two), a line ends at \r\n, \r or \n
 * (universal newlines), and a line has no row when it is empty once the spaces
 * str.strip takes and the U+FEFF at both ends are gone (`stripTableCell`), or
 * when its first character then is `#` (a comment, also after a U+FEFF). Line
 * numbers count every line.
 * @param {unknown} text
 * @returns {TableLine[]}
 */
export const pythonTableLines = (text) => String(text ?? '').replace(/^\uFEFF+/, '').split(/\r\n|\r|\n/)
  .map((line, index) => ({ line: index + 1, text: line }))
  .filter(({ text: line }) => {
    const content = stripTableCell(line);
    return content !== '' && !content.startsWith('#');
  });
