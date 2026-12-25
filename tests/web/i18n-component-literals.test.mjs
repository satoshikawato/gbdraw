// OV-4416: a Vue component module shows what its setup() returns, so an English
// sentence written there as a plain string reaches the page untranslated in
// every UI language (the Depth track index error was a template literal). In
// every module of the Web app that defines a component (a `template:` option),
// a literal that reads as English text (a capitalised word, a space, and
// another word) is the literal key of a text call (t, tn, tx, msg, tm, tmx).
// Not text: markup (an inline template), and the message of a `new …Error()`,
// which no component shows. The rule has no exception list.
import assert from 'node:assert/strict';
import { readdirSync, readFileSync } from 'node:fs';
import { join, relative } from 'node:path';
import test from 'node:test';
import { fileURLToPath } from 'node:url';

const ROOT = fileURLToPath(new URL('../../', import.meta.url));
const JS_ROOT = join(ROOT, 'gbdraw', 'web', 'js');
const TEXT_CALLS = new Set(['t', 'tn', 'tx', 'msg', 'tm', 'tmx']);
const ENGLISH = /^\s*[A-Z][a-z]*[  ]+[A-Za-z{]/;
const MARKUP = /<[a-zA-Z/]/;
const REGEX_START = /^$|[(,=:[!&|?{};+\-*%<>~^]$/;

/**
 * The string and template literals of a module, outside comments and regular
 * expressions, each with the call it is a direct argument of: `text` (a text
 * call), `error` (`new …Error(`), or none.
 * @param {string} source
 * @returns {{ index: number, value: string, argumentOf: 'text' | 'error' | null }[]}
 */
const literalsOf = (source) => {
  /** @type {{ index: number, value: string, argumentOf: 'text' | 'error' | null }[]} */
  const found = [];
  /** @type {('text' | 'error' | null)[]} */
  const open = [];
  let previous = '';
  /** @type {(at: number, untilBrace: boolean) => number} */
  let scanCode;
  /** @param {number} start @returns {number} */
  const scanTemplate = (start) => {
    let value = '';
    let at = start + 1;
    while (at < source.length && source[at] !== '`') {
      if (source[at] === '\\') {
        value += source[at + 1];
        at += 2;
      } else if (source[at] === '$' && source[at + 1] === '{') {
        value += '{…}';
        at = scanCode(at + 2, true);
      } else {
        value += source[at];
        at += 1;
      }
    }
    found.push({ index: start, value, argumentOf: open[open.length - 1] ?? null });
    return at + 1;
  };
  scanCode = (from, untilBrace) => {
    let depth = 0;
    let at = from;
    while (at < source.length) {
      const char = source[at];
      if (char === '/' && source[at + 1] === '/') {
        const end = source.indexOf('\n', at);
        at = end < 0 ? source.length : end;
        continue;
      }
      if (char === '/' && source[at + 1] === '*') {
        at = source.indexOf('*/', at + 2) + 2;
        continue;
      }
      if (char === '/' && REGEX_START.test(previous)) {
        let end = at + 1;
        let inClass = false;
        while (end < source.length && (source[end] !== '/' || inClass)) {
          if (source[end] === '\\') end += 1;
          else if (source[end] === '[') inClass = true;
          else if (source[end] === ']') inClass = false;
          end += 1;
        }
        at = end + 1;
        while (/[a-z]/.test(source[at] ?? '')) at += 1;
        previous = 'regex';
        continue;
      }
      if (char === '\'' || char === '"') {
        let end = at + 1;
        let value = '';
        while (end < source.length && source[end] !== char) {
          value += source[end] === '\\' ? source[end + 1] : source[end];
          end += source[end] === '\\' ? 2 : 1;
        }
        found.push({ index: at, value, argumentOf: open[open.length - 1] ?? null });
        at = end + 1;
        previous = 'literal';
        continue;
      }
      if (char === '`') {
        at = scanTemplate(at);
        previous = 'literal';
        continue;
      }
      if ('([{'.includes(char)) {
        const before = source.slice(Math.max(0, at - 60), at);
        const callee = char === '(' ? /(?<![\w$.])([\w$]+)\s*$/.exec(before)?.[1] ?? '' : '';
        open.push(TEXT_CALLS.has(callee) ? 'text' : char === '(' && /\bnew\s+\w*Error\s*$/.test(before) ? 'error' : null);
        depth += 1;
      } else if (')]}'.includes(char)) {
        if (untilBrace && char === '}' && depth === 0) return at + 1;
        open.pop();
        depth -= 1;
      }
      if (!/\s/.test(char)) previous = char;
      at += 1;
    }
    return at;
  };
  scanCode(0, false);
  return found;
};

/**
 * The English literals of a component module that no text call translates.
 * @param {string} source
 * @returns {string[]}
 */
const untranslatedEnglish = (source) => literalsOf(source)
  .filter(({ value, argumentOf }) => argumentOf === null && ENGLISH.test(value) && !MARKUP.test(value))
  .map(({ index, value }) => `line ${source.slice(0, index).split('\n').length}: ${JSON.stringify(value)}`);

/** @param {string} directory @returns {string[]} */
const modules = (directory) => readdirSync(directory, { withFileTypes: true }).flatMap((entry) => {
  const path = join(directory, entry.name);
  if (entry.isDirectory()) return entry.name === 'vendor' ? [] : modules(path);
  return entry.name.endsWith('.js') ? [path] : [];
});

test('the English literal check finds a sentence outside a text call and leaves keys, markup, errors, comments and regular expressions alone', () => {
  assert.deepEqual(untranslatedEnglish('const e = `Enter a whole number. The row keeps track index ${index}.`;'),
    ['line 1: "Enter a whole number. The row keeps track index {…}."']);
  assert.deepEqual(untranslatedEnglish("const a = on ? 'Show all' : t('Hide');\nconst b = { label: 'Depth TSV' };"),
    ['line 1: "Show all"', 'line 2: "Depth TSV"']);
  assert.deepEqual(untranslatedEnglish("t('Enter a whole number.', { index: n ?? 0 }); tn(n, 'One row.', '{count} rows.');"), []);
  assert.deepEqual(untranslatedEnglish("const x = t(`Remove ${'{name}'}?`);"), []);
  assert.deepEqual(untranslatedEnglish("template: `<span class=\"note\">{{ t('Some text') }}</span>`,"), []);
  assert.deepEqual(untranslatedEnglish("throw new Error('Clipboard unavailable');\nthrow new TypeError(`Bad value ${v}`);"), []);
  assert.deepEqual(untranslatedEnglish("// It's 'Not shown'\n/* The 'Row keeps' */ const r = /'A b'/g; const k = 'text-xs font-bold';"), []);
});

test('no component module of the Web app shows an English literal that bypasses the text calls (OV-4416)', () => {
  const components = modules(JS_ROOT).filter((path) => /^\s*template:\s*['"`]/m.test(readFileSync(path, 'utf8')));
  assert.ok(components.length >= 4, `the component modules (${components.length})`);
  const misses = components.flatMap((path) => untranslatedEnglish(readFileSync(path, 'utf8'))
    .map((miss) => `${relative(ROOT, path)}: ${miss}`));
  assert.deepEqual(misses, []);
});
