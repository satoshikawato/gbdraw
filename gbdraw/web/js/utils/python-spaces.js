// @ts-check
// Python's str.strip, str.rstrip and str.split, and the lines of a text table,
// for the readers that follow a Python reader (R4), with the spaces Python's
// `\s` names (`PYTHON_SPACE_PATTERN`, generated from
// gbdraw/layout/record_placement.py): String.trim also removes U+FEFF, which
// Python keeps, and keeps U+001C-U+001F and U+0085, which Python removes.
import { PYTHON_SPACE_PATTERN } from '../contracts/schema.generated.js';

const AROUND = new RegExp(`^${PYTHON_SPACE_PATTERN}+|${PYTHON_SPACE_PATTERN}+$`, 'g');
const TRAILING = new RegExp(`${PYTHON_SPACE_PATTERN}+$`);
/** A run of the spaces str.split() splits at. */
export const PYTHON_SPACES = new RegExp(`${PYTHON_SPACE_PATTERN}+`);
/** @param {string} text */
export const pythonStrip = (text) => text.replace(AROUND, '');
/** @param {string} text */
export const pythonStripEnd = (text) => text.replace(TRAILING, '');
const CELL_EDGE = `(?:${PYTHON_SPACE_PATTERN}|\uFEFF)`;
const CELL_EDGES = new RegExp(`^${CELL_EDGE}+|${CELL_EDGE}+$`, 'g');
/**
 * A key cell of a text table as both sides read it (gbdraw/io/table_text.py::strip_table_cell): without the spaces
 * str.strip takes and the U+FEFF around it, in any order.
 * @param {string} cell
 */
export const stripTableCell = (cell) => cell.replace(CELL_EDGES, '');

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
