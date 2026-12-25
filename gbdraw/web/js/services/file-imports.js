// @ts-check
import { normalizeDefaultColor, normalizeSpecificRuleColor } from '../utils/color-utils.js';
import { diagnosticError } from '../utils/error-normalization.js';
import { normalizeTsvCell } from '../utils/tsv-cell.js';
import { BLANK_CAPTION_PATTERN } from '../contracts/schema.generated.js';
import {
  endsWithTypedListSeparator, splitTypedList, splitTypedListKeepingSeparators, trimTypedListItem, trimTypedListStart
} from '../utils/typed-list.js';
import { pythonStrip, pythonTableLines, stripTableCell } from '../utils/python-spaces.js';
import { CARD_ROW_MARKS } from './card-row-marks.js';
/** @import { CardRowMarks } from './card-row-marks.js' */

/**
 * A row of a pre-normalization table (Sessions 31-39) that was repaired or dropped.
 * @typedef {{ row: number, repair: 'joined' | 'dropped' | 'invalid' }} TableRepair
 */
/** @typedef {{ feat: string, qual: string, val: string, color: string, cap: string }} ParsedSpecificRule */
/**
 * What the serializers read of a row; a row that is not an object writes nothing.
 * @typedef {{ feat?: unknown, qual?: unknown, val?: unknown, color?: unknown, cap?: unknown, key?: unknown, order?: unknown }} EditorTableRow
 */

const SPECIFIC_RULE_COLUMNS = Object.freeze(['feature_type', 'qualifier', 'pattern', 'color']);

// A blank caption: one that draws nothing (`BLANK_CAPTION_PATTERN` of gbdraw/features/colors.py: Python's spaces, not
// JavaScript's `trim`, characters XML forbids, and characters a renderer draws as nothing; OV-4561, OV-4615).
const BLANK_CAPTION = new RegExp(`^${BLANK_CAPTION_PATTERN}$`, 'u');
/**
 * A color rule's caption as gbdraw reads it: stripped as Python strips (`pythonStrip`), '' when it is blank, so a
 * caption of U+0001 or U+200B is no caption, as an empty one. Python's `rule_caption` (gbdraw/features/colors.py);
 * both answer the `color_table_file` of tests/fixtures/saved_rule_captions.json and tests/fixtures/legend_generated_rows.json.
 * @param {unknown} value
 */
export const readRuleCaption = (value) => {
  const caption = String(value ?? '');
  return BLANK_CAPTION.test(caption) ? '' : pythonStrip(caption);
};

// The request fields of each editor table: the Web writes the `File` form, and
// the CLI and the Python API write the canonical `Table` form. Python reads the
// `Table` form first.
export const EDITOR_TABLE_OPTIONS = Object.freeze({
  visibility: ['featureVisibilityTable', 'featureVisibilityTableFile'],
  whitelist: ['labelWhitelistTable', 'labelWhitelistFile'],
  priority: ['qualifierPriorityTable', 'qualifierPriorityFile'],
  labelOverrides: ['labelOverrideTable', 'labelOverrideFile']
});
/**
 * The resource reference of one editor table in request `diagramOptions`.
 * @param {Record<string, any> | null | undefined} options
 * @param {keyof typeof EDITOR_TABLE_OPTIONS} table
 * @returns {{ resourceId: string, representation?: string } | null}
 */
export const editorTableRef = (options, table) => EDITOR_TABLE_OPTIONS[table]
  .map((key) => options?.[key]).find((ref) => ref?.resourceId) || null;

// Python reads these tables with a fixed column count and rejects any other row
// (gbdraw/io/table_text.py::read_literal_table), so the import does too (R4). The
// diagnostic is the one the Label override parser uses.
/**
 * @param {string[]} parts
 * @param {number} columnCount
 * @param {number} row
 */
const requireColumnCount = (parts, columnCount, row) => {
  if (parts.length !== columnCount) {
    throw diagnosticError('TABLE_INVALID', { row, columnCount, reason: 'FIELDS' });
  }
};

// Sessions 31–39 stored these tables as their Web writer wrote them, before cell
// values were normalized (normalizeTsvCell): a tab in a value made extra cells and
// a line break a short row. For them (`repairs`), a row is read as the current
// writer writes it: the extra cells join the last field with one space, and a row
// without its required fields (`complete`) is dropped; `repairs` lists each one.
// A cell loses the spaces around it that Python's str.strip takes, as Python
// reads the Default colors cell and a repaired row's cells
// (gbdraw/io/table_text.py::repair_legacy_table_text): String.trim would also
// take a U+FEFF that Python keeps, and pass a color Python refuses.
// Outside a repair, a leading cell named in `required` that is left empty stops the
// import at its line, as Python refuses a missing value (refuse_missing_values); a
// cell of only spaces is not empty there.
/**
 * @param {string} line
 * @param {number} columnCount
 * @param {number} row
 * @param {TableRepair[] | null} repairs
 * @param {(cells: string[]) => unknown} complete
 * @param {readonly string[]} [required]
 * @returns {string[] | null}
 */
const tableCells = (line, columnCount, row, repairs, complete, required = []) => {
  const parts = line.split('\t');
  if (!repairs) {
    requireColumnCount(parts, columnCount, row);
    const missingIndex = required.findIndex((_field, index) => parts[index] === '');
    if (missingIndex >= 0) {
      throw diagnosticError('TABLE_INVALID', { row, field: required[missingIndex], reason: 'REQUIRED' });
    }
    return parts.map(pythonStrip);
  }
  const cells = [...parts.slice(0, columnCount - 1), parts.slice(columnCount - 1).join('\t')]
    .map((cell) => pythonStrip(cell.replace(/[\t\r\n]+/g, ' ')));
  if (parts.length < columnCount || !complete(cells)) {
    repairs.push({ row, repair: 'dropped' });
    return null;
  }
  if (parts.length > columnCount) repairs.push({ row, repair: 'joined' });
  return cells;
};
/**
 * @param {string} key
 * @param {string} color
 */
const isColorHeader = (key, color) => key.toLowerCase() === 'feature_type' && color.toLowerCase() === 'color';

// A color outside the Default colors domain stops the import at its line, as
// Python stops (OV-272); a row without a color cell, or with a blank one, keeps
// the palette color, as Python keeps the built-in one. A `[` line is a row, also in
// a Session 31-39 repair (OV-4639).
/**
 * @param {string} text
 * @param {{ legacyRows?: boolean }} [options]
 */
export const parseColorTable = (text, { legacyRows = false } = {}) => {
  /** @type {Record<string, string>} */
  const colors = {};
  let count = 0;
  /** @type {TableRepair[] | null} */
  const repairs = legacyRows ? [] : null;

  for (const { line: row, text: line } of pythonTableLines(text)) {
    if (!repairs && !line.includes('\t')) continue;
    const cells = tableCells(line, 2, row, repairs, ([key, color]) => key && color);
    if (!cells) continue;
    // The type loses the U+FEFF around it too, as Python reads it (strip_table_cell).
    const key = stripTableCell(cells[0]);
    const color = cells[1];
    if (isColorHeader(key, color) || !color) continue;
    // Python checks the color of every row, one without a type too (`check_default_colors`).
    const normalized = normalizeDefaultColor(color);
    if (!normalized) {
      // A Sessions 31-39 table (`repairs`) lists the row instead of failing Load.
      if (repairs) { repairs.push({ row, repair: 'invalid' }); continue; }
      throw diagnosticError('TABLE_INVALID', { row, field: 'color', reason: 'COLOR' });
    }
    // A row without a type colors no feature; Python drops it too, after the color check (OV-4636).
    if (!key) continue;
    colors[key] = normalized;
    count++;
  }

  return { colors, count, repairs: repairs || [] };
};

/** @param {string | null | undefined} text */
export const parseSpecificRules = (text) => {
  /** @type {ParsedSpecificRule[]} */
  const rules = [];
  // The file line of each rule, which Python names when it refuses the rule's pattern (OV-4624).
  /** @type {number[]} */
  const lines = [];
  /** @type {Set<string>} */
  const identities = new Set();

  for (const { line: lineNo, text: line } of pythonTableLines(text)) {
    const parts = line.split('\t');
    // The `feature_type<TAB>qualifier_key...` header line; Python skips it too (gbdraw/io/colors.py::read_color_table).
    if (
      parts.length >= 2 &&
      stripTableCell(parts[0]).toLowerCase() === 'feature_type' &&
      stripTableCell(parts[1]).toLowerCase() === 'qualifier_key'
    ) continue;

    if (parts.length < 4 || parts.length > 5) {
      throw diagnosticError('TABLE_INVALID', { row: lineNo, reason: 'SPECIFIC_COLUMNS' });
    }

    // The key cells and the color cell are read as Python reads them (str.strip; the color through
    // normalizeSpecificRuleColor).
    const [feat, qual, val] = parts.slice(0, 3).map(stripTableCell);
    const colorRaw = pythonStrip(parts[3]);
    const required = [feat, qual, val, colorRaw];
    const missingIndex = required.findIndex((value) => !value);
    if (missingIndex >= 0) {
      throw diagnosticError('TABLE_INVALID', { row: lineNo, field: SPECIFIC_RULE_COLUMNS[missingIndex], reason: 'REQUIRED' });
    }
    const color = normalizeSpecificRuleColor(colorRaw);
    if (!color) {
      throw diagnosticError('TABLE_INVALID', { row: lineNo, field: 'color', reason: 'COLOR' });
    }

    /** @type {ParsedSpecificRule} */
    const rule = {
      feat,
      qual,
      val,
      color,
      cap: readRuleCaption(parts[4])
    };
    const identity = JSON.stringify([rule.feat, rule.qual, rule.val, rule.color, rule.cap]);
    if (identities.has(identity)) continue;
    identities.add(identity);
    rules.push(rule);
    lines.push(lineNo);
  }

  return { rules, count: rules.length, lines };
};

// The cells Generate's writer writes for one rule: a tab or line break inside a cell is a space, a missing field is
// empty. The editor's color checks and color edits send these cells, so Python judges the line Generate reads
// (OV-4720, OV-4721).
/**
 * @param {EditorTableRow | null | undefined} rule
 * @returns {ParsedSpecificRule}
 */
export const writtenSpecificRuleCells = (rule) => ({
  feat: normalizeTsvCell(rule?.feat),
  qual: normalizeTsvCell(rule?.qual),
  val: normalizeTsvCell(rule?.val),
  // As Python reads the color cell (`parseSpecificRules`): a rule whose color
  // only holds spaces gets no row, as in the CLI replay of a Session.
  color: pythonStrip(normalizeTsvCell(rule?.color)),
  cap: normalizeTsvCell(rule?.cap)
});

/** @param {ReadonlyArray<EditorTableRow | null | undefined> | null | undefined} rules */
export const serializeSpecificRules = (rules) => {
  const rows = (Array.isArray(rules) ? rules : [])
    .map((rule) => {
      const { feat, qual, val, color, cap } = writtenSpecificRuleCells(rule);
      return [feat, qual, val, color, cap];
    })
    .filter((fields) => fields.slice(0, 4).every(Boolean))
    .map((fields) => fields.join('\t'));

  return rows.length > 0 ? `${rows.join('\n')}\n` : '';
};

// A row without a type or qualifier names no rule and is left out, but keeps
// its line as a blank line, which Python skips and counts: file line N is
// table row N, so Generate's refusal names the row the editor check names
// (`createWhitelistEdit`). Rows left out after the last kept row add no line.
/** @param {ReadonlyArray<EditorTableRow | null | undefined> | null | undefined} rules */
export const serializeLabelWhitelistRules = (rules) => {
  const lines = (Array.isArray(rules) ? rules : [])
    .map((rule) => [rule?.feat, rule?.qual, rule?.key].map(normalizeTsvCell))
    .map((fields) => (fields[0] && fields[1] ? fields.join('\t') : ''));
  const end = lines.findLastIndex(Boolean) + 1;

  return end > 0 ? `${lines.slice(0, end).join('\n')}\n` : '';
};

/** @param {ReadonlyArray<EditorTableRow | null | undefined> | null | undefined} rules */
export const serializeQualifierPriorityRules = (rules) => {
  const rows = (Array.isArray(rules) ? rules : [])
    .map((rule) => [rule?.feat, rule?.order].map(normalizeTsvCell))
    .filter((fields) => fields.every(Boolean))
    .map((fields) => fields.join('\t'));

  return rows.length > 0 ? `${rows.join('\n')}\n` : '';
};

/**
 * @param {string} text
 * @param {{ legacyRows?: boolean }} [options]
 */
export const parsePriorityRules = (text, { legacyRows = false } = {}) => {
  /** @type {{ feat: string, order: string }[]} */
  const rules = [];
  /** @type {TableRepair[] | null} */
  const repairs = legacyRows ? [] : null;

  for (const { line: row, text: line } of pythonTableLines(text)) {
    // The priorities cell lists qualifiers.
    const cells = tableCells(line, 2, row, repairs, ([feat, order]) => feat && order, ['feature_type', 'qualifier']);
    if (!cells) continue;
    const feat = stripTableCell(cells[0]);
    const order = cells[1];
    if (feat.toLowerCase() === 'feature_type' && order.toLowerCase() === 'priorities') continue;
    rules.push({ feat, order });
  }

  return { rules, count: rules.length, repairs: repairs || [] };
};

/**
 * The rows of a Whitelist file (the import sends the file's text to Python's
 * check of the keyword regexes).
 * @param {string} text
 * @param {{ legacyRows?: boolean }} [options]
 */
export const parseWhitelistRules = (text, { legacyRows = false } = {}) => {
  /** @type {{ feat: string, qual: string, key: string }[]} */
  const rules = [];
  /** @type {TableRepair[] | null} */
  const repairs = legacyRows ? [] : null;

  for (const { line: row, text: line } of pythonTableLines(text)) {
    // An empty keyword cell is the empty pattern, which matches every value (OV-350).
    const cells = tableCells(line, 3, row, repairs, ([feat, qual]) => feat && qual, ['feature_type', 'qualifier']);
    if (!cells) continue;
    const [feat, qual, key] = cells.map(stripTableCell);
    // A type or qualifier left blank once stripped (spaces, U+FEFF) names no rule; Python drops the row too
    // (gbdraw/labels/filtering.py::_build_whitelist_map).
    if (!feat || !qual) continue;
    // The CLI and Python store the table with this header.
    if (feat.toLowerCase() === 'feature_type' && qual.toLowerCase() === 'qualifier'
      && String(key).toLowerCase() === 'keyword') continue;
    rules.push({ feat, qual, key });
  }

  return { rules, count: rules.length, repairs: repairs || [] };
};

/**
 * The words of a Blacklist file, read as the Blacklist text is (a typed list, `splitTypedList`).
 * @param {string} text
 */
export const parseBlacklistWords = (text) => {
  const words = splitTypedList(text);
  return { words, count: words.length };
};

// OV-1280 (D-19): what a file card's file put into a drawing, so Remove on the
// card takes it back and leaves the drawing as if the file had never been
// loaded. A card is named by its `files` slot. A row a file adds to a list
// carries its card's mark (`cardRowMark`): a Specific rules row `fromFile`
// (on main since 2026-01-14; D-ORIGIN-1), a Whitelist or Qualifier priority row
// `importedFrom: <card>`. A priority row whose order the file replaced keeps
// the order it had as `handOrder`. The drawing's `fileImports` keeps what a
// file set in the Default colors (each type's color and the user color it
// replaced, `null` for the palette's) and in the Blacklist text (its words and
// the text before). An edit of a row makes it the user's (the mark goes), and
// so does a later change of a value the file set: Remove keeps both. A
// Whitelist or priority row without a mark (Sessions before 48, hand rows) is
// the user's.
/** @typedef {'d_color' | 't_color' | 'blacklist' | 'whitelist' | 'qualifier_priority'} FileImportCard */
/** The table cards; each binds one input file (`state.files[card]`). @type {readonly FileImportCard[]} */
export const FILE_IMPORT_CARDS = Object.freeze(/** @type {FileImportCard[]} */ (['d_color', 't_color', 'blacklist', 'whitelist', 'qualifier_priority']));
/** @typedef {'t_color' | 'whitelist' | 'qualifier_priority'} RowFileCard A card whose file adds rows. */
/** @typedef {{ fromFile?: boolean, importedFrom?: string }} CardMarkedRow */
/** @typedef {{ color: string, handColor: string | null }} ImportedDefaultColor */
/** @typedef {{ words: string[], before: string }} ImportedBlacklist */
/**
 * What a drawing's Default colors and Blacklist files set (`fileImports`).
 * @typedef {{ d_color?: Record<string, ImportedDefaultColor>, blacklist?: ImportedBlacklist }} FileImports
 */
/** @typedef {{ feat: string, order: string, importedFrom?: 'qualifier_priority', handOrder?: string }} PriorityRuleRow */
/** @typedef {{ feat: string, qual: string, key: string, importedFrom?: 'whitelist' }} WhitelistRuleRow */

/**
 * Whether `row` is a row `card`'s file added.
 * @param {Readonly<CardMarkedRow>} row
 * @param {RowFileCard} card
 */
export const isCardRow = (row, card) => card === 't_color'
  ? row.fromFile === true
  : row.importedFrom === CARD_ROW_MARKS[card].importedFrom;

/**
 * `rows` marked as rows of `card`'s file.
 * @template {object} T
 * @template {RowFileCard} C
 * @param {readonly T[]} rows
 * @param {C} card
 * @returns {(T & CardRowMarks[C])[]}
 */
export const markedRows = (rows, card) => rows.map((row) => ({ ...row, ...CARD_ROW_MARKS[card] }));

/** @param {unknown} left @param {unknown} right */
const sameColor = (left, right) => String(left ?? '').toLowerCase() === String(right ?? '').toLowerCase();

/**
 * What a Default colors file set: each type's color and the user color it replaced.
 * @param {Readonly<Record<string, string>>} colors The file's colors by feature type.
 * @param {(type: string) => string | null} userColorOf The user color a type has now (`null`: the palette's).
 * @returns {Record<string, ImportedDefaultColor>}
 */
export const importedDefaultColors = (colors, userColorOf) => Object.fromEntries(Object.entries(colors)
  .map(([type, color]) => [type, { color, handColor: userColorOf(type) }]));

/**
 * The Default colors without what a file set: each type that still has the
 * file's color takes back its user color, else the palette's (none: no entry).
 * @param {Readonly<Record<string, string>>} current
 * @param {Readonly<Record<string, ImportedDefaultColor>>} imported
 * @param {Readonly<Record<string, string>>} paletteColors
 * @returns {Record<string, string>}
 */
export const withoutImportedDefaultColors = (current, imported, paletteColors) => {
  const colors = { ...current };
  Object.entries(imported).forEach(([type, { color, handColor }]) => {
    if (!sameColor(colors[type], color)) return;
    const restored = handColor ?? paletteColors[type];
    if (restored === undefined) delete colors[type];
    else colors[type] = restored;
  });
  return colors;
};

/**
 * The Blacklist text after a file's words: the words follow the text.
 * @param {string} before
 * @param {readonly string[]} words
 */
const blacklistWithWords = (before, words) => {
  const existing = before ? trimTypedListItem(before) : '';
  const separator = existing && !endsWithTypedListSeparator(existing) ? ', ' : '';
  return existing + separator + words.join(', ');
};

/**
 * @param {string} text
 * @param {readonly string[]} words The file's words (none: no change).
 * @returns {{ text: string, imported: ImportedBlacklist | null }}
 */
export const withImportedBlacklistWords = (text, words) => (words.length > 0
  ? { text: blacklistWithWords(text, words), imported: { words: [...words], before: text } }
  : { text, imported: null });

/**
 * The Blacklist text without a file's words: the text before when it is
 * unchanged since, else the text with each of the words (its last occurrence
 * and the separator before it) taken out. The words are read as the text is
 * (`splitTypedList`), so a word an older Session stored under an earlier rule
 * (OV-2792: 'a،b' was one word) is taken out item by item.
 * @param {string} text
 * @param {Readonly<ImportedBlacklist>} imported
 */
export const withoutImportedBlacklistWords = (text, { words, before }) => {
  if (text === blacklistWithWords(before, words)) return before;
  const parts = splitTypedListKeepingSeparators(text);
  words.flatMap(splitTypedList).reverse().forEach((word) => {
    let at = -1;
    for (let index = parts.length - 1; index >= 0 && at < 0; index -= 2) {
      if (trimTypedListItem(parts[index]) === word) at = index;
    }
    if (at > 0) parts.splice(at - 1, 2);
    else if (at === 0 && parts.length > 1) {
      parts.splice(0, 2);
      parts[0] = trimTypedListStart(parts[0]);
    } else if (at === 0) parts[0] = '';
  });
  return parts.join('');
};

/**
 * Adds a Qualifier priority file's rules: a rule replaces the order of its
 * feature type's row, which keeps the user order it had (`handOrder`).
 * @param {PriorityRuleRow[]} rows The drawing's rows, changed in place.
 * @param {readonly { feat: string, order: string }[]} rules
 */
export const importPriorityRows = (rows, rules) => {
  rules.forEach(({ feat, order }) => {
    const row = rows.find((entry) => entry.feat === feat);
    if (!row) {
      rows.push(...markedRows([{ feat, order }], 'qualifier_priority'));
      return;
    }
    if (!isCardRow(row, 'qualifier_priority')) Object.assign(row, { handOrder: row.order }, CARD_ROW_MARKS.qualifier_priority);
    row.order = order;
  });
};

/**
 * Takes back a Qualifier priority file's rules: a row it added goes, a row
 * whose order it replaced takes back its user order.
 * @param {PriorityRuleRow[]} rows Changed in place.
 */
export const removeImportedPriorityRows = (rows) => {
  for (let index = rows.length - 1; index >= 0; index -= 1) {
    const { feat, handOrder } = rows[index];
    if (!isCardRow(rows[index], 'qualifier_priority')) continue;
    if (handOrder === undefined) rows.splice(index, 1);
    else rows.splice(index, 1, { feat, order: handOrder });
  }
};

/**
 * The rows of a list without those `card`'s file added.
 * @template {CardMarkedRow} T
 * @param {readonly T[]} rows
 * @param {RowFileCard} card
 * @returns {T[]}
 */
export const withoutImportedRows = (rows, card) => rows.filter((row) => !isCardRow(row, card));

/**
 * The five card tables of a drawing's draft (`buildConfigData`) and what its
 * Default colors and Blacklist files set.
 * @typedef {{ colors: Readonly<Record<string, string>>, rules: readonly CardMarkedRow[],
 *   qualifierPriorityRules: readonly PriorityRuleRow[], whitelist: readonly WhitelistRuleRow[], blacklistText: string,
 *   fileImports: Readonly<FileImports> }} CardTables
 */
/**
 * The five tables with only the rows the user entered (R17-4): without what
 * each card's file put in, taken back as Remove on the card takes it back.
 * @param {Readonly<CardTables>} tables
 * @param {Readonly<Record<string, string>>} paletteColors The colors of the drawing's palette.
 * @returns {Omit<CardTables, 'fileImports'>}
 */
export const userTableRows = ({ colors, rules, qualifierPriorityRules, whitelist, blacklistText, fileImports }, paletteColors) => {
  const priority = qualifierPriorityRules.map((row) => ({ ...row }));
  removeImportedPriorityRows(priority);
  return {
    colors: fileImports.d_color ? withoutImportedDefaultColors(colors, fileImports.d_color, paletteColors) : { ...colors },
    rules: withoutImportedRows(rules, 't_color'),
    qualifierPriorityRules: priority,
    whitelist: withoutImportedRows(whitelist, 'whitelist'),
    blacklistText: fileImports.blacklist ? withoutImportedBlacklistWords(blacklistText, fileImports.blacklist) : blacklistText
  };
};
