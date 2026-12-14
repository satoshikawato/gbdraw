// The Web UI translation runtime (gbdraw/web/js/utils/i18n.js) and its
// catalogs (gbdraw/web/js/utils/i18n-catalogs/<locale>.js). The keys of the
// sources are read by tools/i18n/source-keys.mjs, which lists what a key is.
// This test fails on a call whose key is not a literal, on a `tm()` given a
// literal (that is a `t()` call), on a `tmx()` given a literal text (that is
// a `tx()` call), on a catalog key that no call produces, on a translation
// whose placeholders differ from the English, and on a value that is not a
// string, or, for a form of a `tn()` pair only, an object of plural forms
// (`PluralForms` in utils/i18n.js). It prints the coverage of each locale without failing: a new key
// ships in English until the batch translation before a release, and the
// release tier requires every key (`node tools/i18n/sync.mjs status
// --require-complete`, .claude/skills/translate-web-ui/SKILL.md).
import assert from 'node:assert/strict';
import { readFileSync, readdirSync, writeFileSync } from 'node:fs';
import { join, sep } from 'node:path';
import test from 'node:test';
import { pathToFileURL } from 'node:url';

import { makeTempDirSync, removeTempDir } from './helpers/temp-dir.cjs';
import {
  CODE_TEXT, CONTEXT_SEPARATOR, SOURCE_LOCALE, UI_LOCALES, codeText, itemListText, joinSentences, listText, msg, numberText, pluralTranslation, sentenceBody, sentenceSeparator, setUiLocale, t, textParts, thenText, tm, tn, tx, uiLocale,
  uiLocaleOf
} from '../../gbdraw/web/js/utils/i18n.js';
import { COLLINEAR_COLOR_MODE_TEXT, memberValueLabelKeys } from '../../gbdraw/web/js/services/pairwise-match-popup.js';
import { COLLINEARITY_COLOR_MODES } from '../../tools/i18n/collinearity-words.generated.mjs';
import { detectedTopologyNote } from '../../gbdraw/web/js/services/record-display-model.js';
import { CATALOG_LOCALES, CATALOG_ROOT, catalogProblems, catalogStatus } from '../../tools/i18n/catalogs.mjs';
import { classSourcePaths } from '../../tools/generate_web_tailwind_css.mjs';
import {
  PLACEHOLDER, VOID_TAGS, WEB_ROOT as webRoot, compiledHtml, compiledLines, elementEnd, extractCalls, readSource, skipExpression, sourceCalls, sourceFiles,
  sourceKeys, webPath
} from '../../tools/i18n/source-keys.mjs';

const jsRoot = join(webRoot, 'js');
const catalogFiles = () => CATALOG_LOCALES.map((locale) => `${locale}.js`).sort();

const TRANSLATED = /(?<![\w$.])(?:tn|tx|t)\(|<i18n-text\b/;

/**
 * The elements with a `v-memo` whose subtree shows UI text (a t(), tn() or
 * tx() call, or an <i18n-text>) and whose dependency list lacks
 * `uiLocale.value`: a locale switch would not update the memoized subtree.
 * @returns {string[]} one `file:line: ...` problem per element
 */
const vMemoProblems = (source, file) => {
  const problems = [];
  for (const start of source.matchAll(/<([A-Za-z][\w-]*)\b(?:"[^"]*"|'[^']*'|[^'">])*?\sv-memo=(?:"([^"]*)"|'([^']*)')(?:"[^"]*"|'[^']*'|[^'">])*>/g)) {
    const tag = start[1].toLowerCase();
    const deps = start[2] ?? start[3];
    const body = source.slice(start.index, elementEnd(source, tag, start.index + start[0].length));
    if (TRANSLATED.test(body) && !deps.includes('uiLocale.value')) {
      problems.push(`${file}:${source.slice(0, start.index).split('\n').length}: v-memo="${deps}" shows UI text but does not list uiLocale.value`);
    }
  }
  return problems;
};

/**
 * The start tags of `html` that break on a raw `"` inside a double-quoted
 * attribute value and that hold a t(), tn() or tx() call. Such a quote ends
 * the value early (write `&quot;` in index.html outside x-templates).
 * @returns {string[]} one `file:line: ...` problem per tag
 */
const rawQuoteProblems = (html, file) => {
  const problems = [];
  const tags = /<[A-Za-z][^\s/>]*(?:"[^"]*"|'[^']*'|[^'">])*>?/g;
  for (const tag of html.matchAll(tags)) {
    const text = tag[0];
    if (!/(?<![\w$.])(?:tn|tx|t)\(/.test(text)) continue;
    // Walk the attributes the way an HTML parser does.
    let at = text.search(/\s/);
    let broken = false;
    while (at >= 0 && at < text.length && !broken) {
      while (/\s/.test(text[at] ?? '')) at += 1;
      if (at >= text.length || text[at] === '>' || text[at] === '/') break;
      const name = /^[^\s=>/]+/.exec(text.slice(at))?.[0] ?? '';
      if (!name || /["'()<]/.test(name)) { broken = true; break; }
      at += name.length;
      while (/\s/.test(text[at] ?? '')) at += 1;
      if (text[at] !== '=') continue;
      at += 1;
      while (/\s/.test(text[at] ?? '')) at += 1;
      const quote = text[at];
      if (quote === '"' || quote === '\'') {
        const close = text.indexOf(quote, at + 1);
        if (close < 0) { broken = true; break; }
        at = close + 1;
        if (at < text.length && !/[\s>/]/.test(text[at])) broken = true;
      } else at += (/^[^\s>]*/.exec(text.slice(at))?.[0] ?? '').length;
    }
    if (broken) {
      const line = html.slice(0, tag.index).split('\n').length;
      problems.push(`${file}:${line}: a double-quoted attribute holds a raw "; write &quot; (${text.slice(0, 60).replace(/\s+/g, ' ')}...)`);
    }
  }
  return problems;
};

test('extraction reads the quoting forms of templates and modules', () => {
  const source = [
    '<button :title="t(\'Undo\')" aria-hidden="true">{{ t(\'Don\\\'t save\') }}</button>',
    '{{ t("Say \\"hi\\"") }} {{ t(`Plain`) }} {{ t(\'Rows {from}–{to}\', { from: a, to: b }) }}',
    'const label = tn(rows.filter((row) => row.on).length, \'{count} row\', \'{count} rows\');',
    'tx(\'Linear (size scaling)\', \'Linear\'); foo.t(notAKey); split(\'x\');'
  ].join('\n');
  assert.deepEqual(extractCalls(source, 'sample').map((call) => call.key ?? call.problem), [
    'Undo', 'Don\'t save', 'Say "hi"', 'Plain', 'Rows {from}–{to}', '{count} row', '{count} rows',
    `Linear (size scaling)${CONTEXT_SEPARATOR}Linear`
  ]);
});

test('extraction refuses a key that is not a literal', () => {
  const source = 't(entry.title); t(`Go to ${name}`); t(\'Help: \' + name); tn(count, one, \'{count} rows\'); t(\'A &amp; B\'); msg(title)';
  assert.deepEqual(extractCalls(source, 'sample').map((call) => call.problem), [
    'sample:1: argument 1 of t() is not a string literal',
    'sample:1: argument 1 of t() is not a string literal',
    'sample:1: argument 1 of t() is not a string literal',
    'sample:1: argument 2 of tn() is not a string literal',
    'sample:1: t() key holds an HTML entity; write the character',
    'sample:1: argument 1 of msg() is not a string literal'
  ]);
});

test('msg() literals are keys; tm() reads a marked value and refuses a literal', () => {
  const source = [
    'const TITLES = { canvas: msg(\'Canvas\'), font: msg("Font") };',
    '{{ tm(section.title) }} {{ tm(note.text, { n: 2 }) }} item.msg(\'not a key\'); notmsg(\'x\');',
    'const shown = tm(\'Canvas\') + tm(`Font`);'
  ].join('\n');
  assert.deepEqual(extractCalls(source, 'sample').map((call) => call.key ?? call.problem), [
    'Canvas', 'Font',
    'sample:3: tm() takes a value that msg() marked; write t() for a literal',
    'sample:3: tm() takes a value that msg() marked; write t() for a literal'
  ]);
});

test('tmx() reads a derived text in a context and refuses a literal text', () => {
  const source = 'tmx(context, english); tmx(\'member role\', label); tmx(\'member role\', \'anchor\'); tmx("a\\"b", `x`);';
  assert.deepEqual(extractCalls(source, 'sample').map((call) => call.key ?? call.problem), [
    'sample:1: tmx() takes a derived text; write tx() for a literal',
    'sample:1: tmx() takes a derived text; write tx() for a literal'
  ]);
});

test('OV-1390: the member value labels are the generated Python values, each under its field context', () => {
  assert.deepEqual(memberValueLabelKeys().map(({ context, english }) => `${context}: ${english}`), [
    'member role: anchor', 'member role: coortholog', 'member role: inparalog', 'member role: low confidence',
    'member role: local paralog', 'member confidence: high', 'member confidence: medium', 'member confidence: low'
  ]);
});

test('index.html keys are read after Vue decodes entities, in the root and in x-templates', () => {
  const html = [
    '<div :title="t(\'Change &quot;{from}&quot; to {to} &amp; &#x41; &#66;\')"></div>',
    '<script type="text/x-template" id="a">{{ t(\'Keep &quot;{name}&quot; &amp; "{other}"\') }}</script>',
    '<p>{{ t(\'Fish &amp; chips\') }} {{ t(\'Wait&nbsp;now &copy;\') }}</p>'
  ].join('\n');
  assert.deepEqual(extractCalls(compiledHtml(html), 'sample').map((call) => call.key ?? call.problem), [
    'Change "{from}" to {to} & A B',
    'Keep "{name}" & "{other}"',
    'Fish & chips',
    'sample:3: t() key holds an HTML entity; write the character'
  ]);
  // A module's key is read as written: an entity there is refused.
  assert.deepEqual(extractCalls('t(\'A &amp; B\')', 'module.js').map((call) => call.problem), [
    'module.js:1: t() key holds an HTML entity; write the character'
  ]);
});

test('OV-3123: an index.html site is numbered by the lines of the file, also after an entity that decodes to a newline', async () => {
  const fileLines = readFileSync(join(webRoot, 'index.html'), 'utf8').split('\n');
  assert.ok(fileLines.some((line) => line.includes('&#10;')), 'index.html has an entity that decodes to a newline');
  const { keys } = await sourceKeys();
  const wrong = [...keys.values()].flatMap((entry) => entry.sites)
    .filter((site) => site.file === 'index.html')
    .filter((site) => site.snippet !== compiledHtml(fileLines[site.line - 1]).trim().slice(0, 220)
      || !/(?<![\w$.])(?:msg|tn|tx|t)\(/.test(fileLines[site.line - 1]))
    .map((site) => `${site.line}: ${site.snippet.slice(0, 60)}`);
  assert.deepEqual(wrong, []);
  // A problem is reported at the line of the file too.
  const lines = compiledLines('<textarea placeholder="Ring A&#10;Ring B"></textarea>\n<p>{{ t(label) }}</p>');
  assert.deepEqual(extractCalls(lines.join('\n'), 'sample', lines).map((call) => call.problem), [
    'sample:2: argument 1 of t() is not a string literal'
  ]);
});

test('a v-memo that shows UI text lists uiLocale.value in its dependencies', () => {
  const html = [
    '<li v-for="r in rows" v-memo="[r.id]"><b>{{ t(\'Edited\') }}</b><i>x</i></li>',
    '<li v-for="r in rows" v-memo="[r.id, uiLocale.value]"><b>{{ t(\'Edited\') }}</b></li>',
    '<li v-for="r in rows" v-memo="[r.id]"><b>{{ r.name }}</b></li>',
    '<ul v-memo="[x]"><li><i18n-text :text="t(\'a {b}\')"></i18n-text></li></ul><p>{{ t(\'Outside\') }}</p>',
    "<script>const template = `<div v-memo='[a]'><span>${'{{ t(\\'In JS\\') }}'}</span></div>`;</script>"
  ].join('\n');
  assert.deepEqual(vMemoProblems(html, 'sample').map((problem) => problem.split(' shows')[0]), [
    'sample:1: v-memo="[r.id]"',
    'sample:4: v-memo="[x]"',
    'sample:5: v-memo="[a]"'
  ]);
});

/**
 * Vue drops a whitespace-only text node that is the first or last child of an
 * element, so a space written before a leading `{{` or after a trailing `}}`
 * would vanish from the page (the English it replaced showed it). Write
 * `{{ ' ' }}` there.
 * @returns {string[]} one `file:line: ...` problem per place
 */
const edgeSpaceProblems = (html, file) => {
  const problems = [];
  const edges = /<([A-Za-z][\w-]*)(?:"[^"]*"|'[^']*'|[^'">])*(?<!\/)>[ \t]+\{\{|\}\}[ \t]+<\//g;
  for (const match of html.matchAll(edges)) {
    if (match[1] && VOID_TAGS.has(match[1].toLowerCase())) continue;
    problems.push(`${file}:${html.slice(0, match.index).split('\n').length}: a space at the start or end of an element beside {{ }} is dropped; write {{ ' ' }}`);
  }
  return problems;
};

test('a space at the edge of an element beside a mustache is written as {{ \' \' }}', () => {
  const html = '<span> {{ t(\'A\') }}</span><i></i> {{ t(\'B\') }}<input> {{ t(\'C\') }}<b>{{ t(\'D\') }} </b>';
  assert.deepEqual(edgeSpaceProblems(html, 'sample').map((problem) => problem.slice(0, 9)), ['sample:1:', 'sample:1:']);
  assert.deepEqual(edgeSpaceProblems(readFileSync(join(webRoot, 'index.html'), 'utf8'), 'index.html'), []);
});

test('every v-memo in the Web UI that shows UI text lists uiLocale.value', () => {
  const problems = sourceFiles().flatMap((path) => vMemoProblems(readFileSync(path, 'utf8'), webPath(path)));
  assert.deepEqual(problems, []);
});

test('a raw double quote inside a double-quoted attribute with a translation call is refused', () => {
  const html = [
    '<i18n-text :text="t(\'Change &quot;{from}&quot; to\')"></i18n-text>',
    '<i18n-text :text="t(\'Change "{from}" to\')"></i18n-text>',
    '<span :title="t(\'Say " now\')">x</span>',
    '<span title="plain" :aria-label="t(\'Fine\')">{{ t(\'Say "hi"\') }}</span>',
    '<span title="Say "hi"">no call</span>'
  ].join('\n');
  assert.deepEqual(rawQuoteProblems(html, 'sample').map((problem) => problem.slice(0, 56)), [
    'sample:2: a double-quoted attribute holds a raw "; write',
    'sample:3: a double-quoted attribute holds a raw "; write'
  ]);
});

test('index.html has no raw double quote inside a double-quoted translated attribute', () => {
  assert.deepEqual(rawQuoteProblems(readFileSync(join(webRoot, 'index.html'), 'utf8'), 'index.html'), []);
});

// OV-1535: an aria-label, title, placeholder, alt or label is UI text that t()
// translates, so a selector comparing its value matches only in English. A
// stylesheet or a module styles and finds an element by a class or data
// attribute that its template owns. A presence test such as [title] is fine.
const TRANSLATED_ATTRIBUTE_SELECTOR = /\[\s*(?:aria-label|aria-description|aria-roledescription|aria-valuetext|title|placeholder|alt|label)\s*[~|^$*]?=/;
/** @param {string} source @param {string} file @returns {string[]} one `file:line: selector` problem per line */
const translatedSelectorProblems = (source, file) => source.split('\n').flatMap((line, index) => (
  TRANSLATED_ATTRIBUTE_SELECTOR.test(line) ? [`${file}:${index + 1}: ${line.trim()}`] : []
));
const webStylesheets = () => readdirSync(webRoot, { recursive: true }).map((path) => String(path).split(sep).join('/'))
  .filter((path) => path.endsWith('.css') && !path.startsWith('vendor/')).map((path) => join(webRoot, path));

test('a selector that compares a translated attribute is refused; a class, data attribute or presence test is not', () => {
  const css = [
    '.result-pane > [aria-label="Result Preview"] { flex: none; }',
    ".preview-controls [aria-label='Reset zoom'] { width: 3rem; }",
    'input[placeholder^="Search"], img[ alt *= "logo" ], [title|=x] {}',
    'abbr:where([title]) {} button[aria-pressed="true"] {} [data-result-preview] {} .preview-zoom-reset {}',
    "document.querySelector('[aria-label]').getAttribute('aria-label');"
  ].join('\n');
  assert.deepEqual(translatedSelectorProblems(css, 'sample').map((problem) => problem.split(':').slice(0, 2).join(':')), [
    'sample:1', 'sample:2', 'sample:3'
  ]);
});

test('no stylesheet, template or module of the Web UI selects by a translated attribute value', () => {
  const files = [...sourceFiles(), ...webStylesheets()];
  assert.ok(files.some((path) => path.endsWith(join('css', 'tailwind.input.css'))), 'the Tailwind input is read');
  const problems = files.flatMap((path) => translatedSelectorProblems(readFileSync(path, 'utf8'), webPath(path)));
  assert.deepEqual(problems, []);
});

// A static placeholder shows in every language as written, so it holds only a
// code value (slot_id, product,gene,locus_tag); an example sentence goes
// through t('e.g., {example}', …) like its siblings (OV-2329: "e.g. K-12").
test('index.html has no static placeholder that is an English example', () => {
  const html = readFileSync(join(webRoot, 'index.html'), 'utf8');
  const problems = html.split('\n').flatMap((line, index) => (
    /(?:^|\s)placeholder="(?:e\.g\.|for example)/i.test(line) ? [`index.html:${index + 1}: ${line.trim()}`] : []
  ));
  assert.deepEqual(problems, []);
});

test('every t(), tn() and tx() call in the Web UI has a literal key', () => {
  const problems = sourceCalls().filter((call) => call.problem).map((call) => call.problem);
  assert.deepEqual(problems, []);
});

/**
 * Source keys for the catalog check, each its own English: `[key]` for a
 * plain key, `[one, other]` for the two forms of a tn() pair.
 * @param {...string[]} groups
 */
const keysOf = (...groups) => new Map(groups.flatMap((group) => {
  const plural = group.length === 2 ? { one: group[0], other: group[1] } : null;
  return group.map((key) => [key, { key, english: key, plural }]);
}));

test('catalog check: placeholder sets and non-string or empty values; a stale key is no problem', () => {
  const english = keysOf(['Save Session'], ['{count} rows']);
  assert.deepEqual(catalogProblems(english, {
    'Save Session': 'セッションを保存',
    '{count} rows': '{n} 行',
    'Load Session': 'セッションを読み込む',
    'Undo': 1,
    'Empty': 1
  }), [
    '"{count} rows": placeholders {n} differ from the English {count}'
  ]);
  const withUndo = new Map([...english, ...keysOf(['Undo'], ['Blank'], ['Café'], ['Arrow'])]);
  assert.deepEqual(catalogProblems(withUndo, { Undo: 1, Blank: ' \n', 'Café': 'Cafe\u0301', Arrow: '\u200F→' }), [
    '"Undo": the value is not a string',
    '"Blank": the translation is empty',
    '"Café": the text is not in Unicode NFC',
    '"Arrow": the text holds a bidirectional control character'
  ]);
  for (const control of ['\u061C', '\u200E', '\u202A', '\u202E', '\u2066', '\u2069']) {
    assert.equal(catalogProblems(withUndo, { Arrow: `a${control}b` }).length, 1, control.codePointAt(0).toString(16));
  }
  assert.deepEqual(catalogStatus(english.keys(), { 'Save Session': 'x', 'Load Session': 'y' }).stale, ['Load Session']);
});

test('catalog check: plural forms only on the `other` form of a tn() pair, with `other`, each form checked like a string', () => {
  const english = keysOf(['{count} row', '{count} rows'], ['Save Session'], ['{count} file', '{count} files'], ['{count} item', '{count} items']);
  assert.deepEqual(catalogProblems(english, {
    '{count} row': '{count} запись',
    '{count} rows': { one: '{count} запись', few: '{count} записи', many: '{count} записей', other: '{count} записи' }
  }), [], 'an object of plural forms on the `other` form');
  assert.deepEqual(catalogProblems(english, {
    'Save Session': { one: 'Sitzung speichern', other: 'Sitzungen speichern' },
    '{count} row': { one: '{count} запись', other: '{count} записи' },
    '{count} rows': { few: '{count} записи', many: '{count} записей' },
    '{count} items': { other: '{count} штуки', dual: '{count}', 0: 'x' },
    '{count} files': { one: 7, few: '{n} файла', many: '  ', other: '{count} файла' }
  }), [
    '"Save Session": plural forms are allowed only for the other form of a tn() pair',
    '"{count} row": plural forms are allowed only for the other form of a tn() pair',
    '"{count} rows": the plural forms lack "other"',
    '"{count} items": 0, dual are not plural categories',
    '"{count} files" one: the value is not a string',
    '"{count} files" few: placeholders {n} differ from the English {count}',
    '"{count} files" many: the translation is empty'
  ]);
  assert.deepEqual(catalogProblems(english, { '{count} rows': ['{count} записи'], '{count} row': null }), [
    '"{count} rows": the value is not a string',
    '"{count} row": the value is not a string'
  ], 'an array or null is no object of plural forms');
});

// A module that marks keys with msg() imports it from utils/i18n.js, or, when
// a test loads it without utils/i18n.js (copied alone or with a fixed set of
// its imports), declares the same identity.
const LOCAL_MARKER = 'const msg = (text) => text;';
// A module in utils/ imports it as './i18n.js'.
const MSG_IMPORT = /^import \{[^}]*\bmsg\b[^}]*\} from '(?:(?:\.\.\/|\.\/)+utils\/|\.\/)i18n\.js';$/m;
const markerProblems = (source, file) => {
  if (!/(?<![\w$.])msg\(/.test(source)) return [];
  const local = source.split('\n').filter((line) => /^\s*(?:const|let|var|function)\s+msg\b/.test(line));
  if (MSG_IMPORT.test(source) && !local.length) return [];
  if (!MSG_IMPORT.test(source) && local.length === 1 && local[0].trim() === LOCAL_MARKER) return [];
  return [`${file}: msg() comes from utils/i18n.js, or, in a module a test loads without it, from \`${LOCAL_MARKER}\``];
};

test('msg() is the marker of utils/i18n.js or its identity where a test loads the module without it', () => {
  assert.deepEqual(markerProblems('import { msg } from \'../utils/i18n.js\';\nconst a = msg(\'A\');', 'a.js'), []);
  assert.deepEqual(markerProblems('const msg = (text) => text;\nconst a = msg(\'A\');', 'b.js'), []);
  assert.deepEqual(markerProblems('import x from \'./x.js\';\nconst msg = (text) => text;\nmsg(\'A\');', 'c.js'), []);
  assert.equal(markerProblems('import { msg } from \'../utils/i18n.js\';\nconst msg = (text) => text;\nmsg(\'A\');', 'e.js').length, 1);
  assert.equal(markerProblems('const msg = (text) => text.trim();\nmsg(\'A\');', 'd.js').length, 1);
  assert.deepEqual(sourceFiles().filter((path) => path.endsWith('.js'))
    .flatMap((path) => markerProblems(readFileSync(path, 'utf8'), webPath(path))), []);
});

test('every catalog matches the keys and placeholders of the sources', async () => {
  const { keys: english } = await sourceKeys();
  assert.deepEqual(readdirSync(CATALOG_ROOT).sort(), catalogFiles(), 'one catalog per UI language except English');
  for (const file of catalogFiles()) {
    const { default: catalog } = await import(pathToFileURL(join(CATALOG_ROOT, file)).href);
    assert.ok(Object.isFrozen(catalog), `${file} exports a frozen object`);
    assert.deepEqual(catalogProblems(english, catalog), [], file);
    // Stale keys wait for the translation batch (sync.mjs apply drops them);
    // only the release tier fails on them.
    const { translated, stale } = catalogStatus(english.keys(), catalog);
    console.log(`${file}: ${translated.length} of ${english.size} keys translated, ${stale.length} stale`);
  }
  // The keys a module derives rather than writes as literals.
  assert.ok(english.has(`member role${CONTEXT_SEPARATOR}anchor`), 'the member value labels (OV-1390)');
  assert.ok(english.has(`rail${CONTEXT_SEPARATOR}Features`), 'the rail short names with a context (OV-1417)');
  console.log(`${english.size} keys in the sources; catalogs: ${catalogFiles().join(', ')}`);
});

// A locale's lint list (tests/web/i18n-lint/<locale>.tsv, docs/internal/I18N_STYLE.md):
// patterns of its style and glossary rules that a translation must not match.
const lintRoot = join(process.cwd(), 'tests', 'web', 'i18n-lint');
const LINT_COLUMNS = 'id\tregex\tflags\tmessage\tseverity';

/**
 * One row of a lint list: an `error` match fails the catalog test, a `warn` match is printed.
 * @typedef {object} LintRule
 * @property {string} id
 * @property {RegExp} pattern the `regex` and `flags` columns
 * @property {string} message
 * @property {'error' | 'warn'} severity
 */
/**
 * A value of a catalog that a lint rule matches.
 * @typedef {object} LintMatch
 * @property {LintRule} rule
 * @property {string} key
 * @property {string} value
 */

/**
 * @param {string} text the TSV: the header row, then one rule per row
 * @returns {LintRule[]}
 */
const parseLintRules = (text) => {
  const [header, ...rows] = text.split('\n').filter((line) => line !== '');
  assert.equal(header, LINT_COLUMNS);
  return rows.map((row) => {
    const cells = row.split('\t');
    assert.equal(cells.length, 5, row);
    const [id, regex, flags, message, severity] = cells;
    assert.ok(severity === 'error' || severity === 'warn', `${id}: severity ${severity}`);
    return { id, pattern: new RegExp(regex, flags), message, severity };
  });
};

/**
 * Every text of a catalog that a rule matches, each plural form on its own,
 * with each `{name}` placeholder masked as `{X}` first: a rule reads the
 * translation, never the placeholder names.
 * @param {readonly LintRule[]} rules
 * @param {import('../../gbdraw/web/js/utils/i18n.js').TranslationCatalog} catalog
 * @returns {LintMatch[]}
 */
const lintMatches = (rules, catalog) => Object.entries(catalog).flatMap(([key, entry]) => (
  (typeof entry === 'string' ? [entry] : Object.values(entry)).flatMap((value) => {
    const masked = value.replace(PLACEHOLDER, '{X}');
    return rules.filter((rule) => rule.pattern.test(masked)).map((rule) => ({ rule, key, value }));
  })
));

test('lint check: placeholder names are masked; a match reports its rule and key', () => {
  const rules = parseLintRules(`${LINT_COLUMNS}\nx-upload\t\\bupload\\b\tui\tWrite Unggah.\terror\nx-dots\t\\.\\.\\.\tu\tWrite one ….\twarn\n`);
  assert.deepEqual(lintMatches(rules, { 'Upload {upload}': 'Unggah {upload}', 'Upload': 'Upload', 'Wait...': 'Tunggu...' })
    .map(({ rule, key }) => [rule.id, rule.severity, key]), [['x-upload', 'error', 'Upload'], ['x-dots', 'warn', 'Wait...']]);
  assert.deepEqual(lintMatches(rules, { '{count} uploads': { few: '{count} upload', many: 'Tunggu...', other: 'x' } })
    .map(({ rule, value }) => [rule.id, value]), [['x-upload', '{count} upload'], ['x-dots', 'Tunggu...']], 'every plural form is read');
  assert.throws(() => parseLintRules('id\tregex\n'));
  assert.throws(() => parseLintRules(`${LINT_COLUMNS}\nx\ta\tu\tm\tinfo\n`));
});

test('every catalog has a lint list and matches none of its error rules', async () => {
  const lists = readdirSync(lintRoot).filter((name) => name.endsWith('.tsv')).sort();
  assert.deepEqual(lists, CATALOG_LOCALES.map((locale) => `${locale}.tsv`).sort());
  for (const list of lists) {
    const locale = list.slice(0, -'.tsv'.length);
    const rules = parseLintRules(readFileSync(join(lintRoot, list), 'utf8'));
    assert.equal(new Set(rules.map(({ id }) => id)).size, rules.length, `${list}: rule ids are unique`);
    const { default: catalog } = await import(pathToFileURL(join(CATALOG_ROOT, `${locale}.js`)).href);
    const matches = lintMatches(rules, catalog);
    const format = ({ rule, key, value }) => `${locale} ${rule.id} ${JSON.stringify(key)} -> ${JSON.stringify(value)}: ${rule.message}`;
    for (const match of matches.filter(({ rule }) => rule.severity === 'warn')) console.log(`warn: ${format(match)}`);
    assert.deepEqual(matches.filter(({ rule }) => rule.severity === 'error').map(format), [], list);
  }
});

test('English passes through with its placeholders filled', () => {
  assert.equal(uiLocale.value, SOURCE_LOCALE);
  assert.equal(t('Save Session'), 'Save Session');
  assert.equal(t('Rows {from}–{to}', { from: 3, to: 4 }), 'Rows 3–4');
  assert.equal(t('Help: {name}'), 'Help: {name}', 'a placeholder without a value stays');
  assert.equal(t('{a} and {b}', { a: '{b}', b: 'x' }), '{b} and x', 'a value is not substituted again');
  assert.equal(tn(1, '{count} row', '{count} rows'), '1 row');
  assert.equal(tn(2, '{count} row', '{count} rows'), '2 rows');
  assert.equal(tn(0, 'one record', '{count} records of {file}', { file: 'a.gb' }), '0 records of a.gb');
  // OV-3839: {count} is the count as numberText writes it, unless the caller gives its own {count}.
  assert.equal(tn(1234, '{count} row', '{count} rows'), '1,234 rows');
  assert.equal(tn(1.5, '{count} second', '{count} seconds'), '1.5 seconds');
  assert.equal(tn(1234, '{count} row', '{count} rows', { count: '{count}' }), '{count} rows', 'a caller may keep the placeholder');
  assert.equal(tn(1234, '{count} row', '{count} rows', { count: '99' }), '1,234 rows', 'any other {count} a caller gives is not shown');
  // Every number a text inserts reads like its {count}: numberText writes each, in every call shape.
  assert.equal(tn(4321, '{current} of {count} match', '{current} of {count} matches', { current: 1234 }), '1,234 of 4,321 matches');
  assert.equal(t('Rows {from}–{to}', { from: 1200, to: 1500.5 }), 'Rows 1,200–1,500.5');
  assert.equal(tx('annotation mark', '{n} rows', { n: 2000 }), '2,000 rows');
  assert.equal(tm('Step {n}', { n: 10000 }), 'Step 10,000');
  assert.deepEqual(textParts('{a} of {b}', ['b'], { a: 1234 }), [{ text: '1,234 of ' }, { slot: 'b' }]);
  assert.equal(t('{id}', { id: '1234' }), '1234', 'a text value keeps its characters');
  assert.equal(tx('Linear (size scaling)', 'Linear'), 'Linear');
  assert.equal(msg('Canvas'), 'Canvas', 'msg() keeps the English, so comparisons keep working');
  assert.equal(tm(msg('Canvas')), 'Canvas');
  assert.equal(tm('Step {n}', { n: 2 }), 'Step 2');
  assert.equal(tm('a.gbk'), 'a.gbk', 'a value that is no key shows as written');
});

// OV-3839: tn() shows its own count as {count}, written by numberText, the one owner of number text; a {count} a caller
// passes is never shown. Only a kept placeholder (`{ count: '{count}' }`, for a slot) may be passed: any other is dead
// code that reads as if it were shown. The params are an object literal (a `count:` key or the shorthand `count`) or a
// variable that the same file declares with an object literal; a function's parameter is left to tn's run-time rule.
// String literals are blanked first, so the kept `'{count}'` is no shorthand.
const COUNT_PARAM = /(?:^|[{,])\s*count\s*(?::(?!\s*''\s*[,}])|(?=[,}]))/;
const blankStrings = (text) => text.replace(/'(?:[^'\\]|\\.)*'|"(?:[^"\\]|\\.)*"/g, (literal) => (literal === "'{count}'" ? "''" : "'x'"));
/** The object literal at the start of `text`, its strings blanked. @param {string} text */
const declaredObject = (text) => {
  let depth = 0;
  for (let at = 0; at < text.length; at += 1) {
    depth += text[at] === '{' ? 1 : text[at] === '}' ? -1 : 0;
    if (depth === 0) return text.slice(0, at + 1);
  }
  return text;
};
/**
 * The tn() calls of one source whose params give {count}.
 * @param {string} text @param {string} file @param {string[]} [lines]
 */
const tnCountParamProblems = (text, file, lines) => {
  const problems = [];
  for (const call of extractCalls(text, file, lines)) {
    if (call.name !== 'tn' || call.key !== call.plural?.other) continue;
    // The fourth argument, after the count and the two forms.
    let end = text.indexOf('(', call.index);
    for (let index = 0; index < 3 && text[end] !== ')'; index += 1) end = skipExpression(text, end + 1);
    if (text[end] === ')') continue;
    const params = text.slice(end + 1, skipExpression(text, end + 1)).trim();
    const variable = /^[A-Za-z_$][\w$]*$/.test(params)
      && new RegExp(String.raw`(?:const|let|var)\s+${params.replace('$', '\\$')}\s*=\s*(?=\{)`).exec(text);
    const object = variable ? declaredObject(blankStrings(text.slice(variable.index + variable[0].length))) : blankStrings(params);
    if (COUNT_PARAM.test(object)) problems.push(`${call.where}: ${params}`);
  }
  return problems;
};
test('OV-3839: the {count} guard finds a count key, the shorthand and a variable declared with one', () => {
  const planted = [
    "tn(n, '{count} row', '{count} rows', { count: numberText(n) });",
    "tn(n, '{count} row', '{count} rows', { count, id });",
    "const texts = { id: 1, count: n };\ntn(n, '{count} row', '{count} rows', texts);",
    "tn(n, '{count} row', '{count} rows', { count: '{count}' });",
    "tn(n, '{count} row', '{count} rows', { counted: 2, recount: 3 });",
    "const other = { id: 1 };\ntn(n, '{count} row', '{count} rows', other);",
    "const f = (params) => tn(n, '{count} row', '{count} rows', params);"
  ].join('\n');
  assert.deepEqual(tnCountParamProblems(planted, 'planted.js'), [
    "planted.js:1: { count: numberText(n) }", 'planted.js:2: { count, id }', 'planted.js:4: texts'
  ]);
});
test('OV-3839: no tn() call passes its count as {count}', () => {
  const problems = sourceFiles().flatMap((path) => {
    const { text, lines } = readSource(path);
    return tnCountParamProblems(text, webPath(path), lines);
  });
  assert.deepEqual(problems, []);
});

// A count a template writes outside a text (a chip's `(12)`, a badge, an <i18n-text> slot) reads like every count of
// a text: numberText writes it, so 1,234 is grouped there too. `row.length` of the window rows is already its text
// ("1,234 bp", services/record-options.js).
// A number a text shows is written by numberText: t(), tn(), tx() and tm() write a number value through it, and so
// does an error text part (`{ text, params }`, utils/error-normalization.js). A value that formats its number itself
// passes text that misses the grouping of every other number ("1500.5 MB" next to "1,234 files"): toFixed,
// toPrecision or toLocaleString, String(n), or a template literal that writes a value other than a numberText call
// (`+${distance}`). Pass the number, or numberText(value, digits) for fixed decimals. The guard reads the params
// object written at the call; a helper that formats before the call is not seen.
const SELF_FORMATTED_NUMBER = /\.(?:toFixed|toPrecision|toLocaleString)\(|(?<![\w$.])String\(|\$\{(?!\s*numberText\()/;
// Values written as a template literal that are texts, not numbers: each composes texts, so it needs the template.
// Each is the whole property as the source writes it (spaces folded), with its file. A value typed as text is passed
// as it is, never through String().
const TEXT_VALUES = new Set([
  // The selector syntax a table row writes, with its placeholders.
  "js/app/annotations.js: recordSelector: `record=${recordIndexSelector('<position>')}`",
  "js/app/annotations.js: featureSelector: `feature_selector=${hashSelector('<feature hash>')}`"
]);
/** The properties of the object literal whose `{` is at `open`. @param {string} text @param {number} open */
const objectProperties = (text, open) => {
  const properties = [];
  let at = open;
  do {
    const end = skipExpression(text, at + 1);
    if (end < 0 || end >= text.length) break;
    properties.push(text.slice(at + 1, end).replace(/\s+/g, ' ').trim());
    at = end;
  } while (text[at] === ',');
  return properties.filter(Boolean);
};
/** The params objects a text call or an error text part writes at `match`: their `{` offsets. @param {string} text @param {RegExpMatchArray & { index: number }} match */
const paramsObjects = (text, match) => {
  if (!match[0].endsWith('(')) return [match.index + match[0].length - 1];
  const objects = [];
  let end = match.index + match[0].length - 1;
  do {
    const start = end + 1 + (text.slice(end + 1).match(/^\s*/)?.[0].length ?? 0);
    end = skipExpression(text, end + 1);
    if (text[start] === '{') objects.push(start);
  } while (text[end] === ',');
  return objects;
};
/** The params of one source that format a number themselves. @param {string} text @param {string} file */
const selfFormattedNumberCalls = (text, file) => [...text.matchAll(/(?<![\w$.])(?:tn|tx|tm|t)\(|(?<![\w$.])params:\s*\{/g)]
  .flatMap((match) => paramsObjects(text, match).flatMap((open) => objectProperties(text, open)
    .filter((property) => SELF_FORMATTED_NUMBER.test(property) && !TEXT_VALUES.has(`${file}: ${property}`))
    .map((property) => `${file}:${text.slice(0, match.index).split('\n').length}: ${property.slice(0, 160)}`)));
test('the self-formatted number guard finds a number a text call or an error text part formats itself', () => {
  const planted = [
    "t('{size} MB', { size: (bytes / 1e6).toFixed(1) });",
    "tn(n, '{count} file', '{count} files', { size: x.toLocaleString() });",
    "t('{a}', { a: tm('{b}', { b: y.toPrecision(3) }) });",
    "t('{size} MB', { size: numberText(bytes / 1e6, 1) });",
    "addRow(rows, msg('Average identity'), `${identity.toFixed(2)}%`);",
    "t('{record} starts at base {start}', { record: name, start: String(record.startCoordinate) });",
    "t('{record} moves {distance} px', { record: name, distance: distance > 0 ? `+${distance}` : String(distance) });",
    "const part = { text: PHRASES.storageNotSaved, params: { need: (bytes / 1048576).toFixed(1) } };",
    "t('{series}', { series: listText(rows.map((index) => `#${numberText(index + 1)}`)) });",
    "tm(String(issue.message));",
    "t('{id}', { id: String(id) });"
  ].join('\n');
  assert.deepEqual(selfFormattedNumberCalls(planted, 'planted.js').map((problem) => problem.split(': ')[0]),
    ['planted.js:1', 'planted.js:2', 'planted.js:3', 'planted.js:3', 'planted.js:6', 'planted.js:7', 'planted.js:8',
      'planted.js:11']);
  assert.deepEqual(selfFormattedNumberCalls("t('{recordSelector}', { recordSelector: `record=${recordIndexSelector('<position>')}` });",
    'js/app/annotations.js'), [], 'a listed text value');
});
test('no text call formats its number itself', () => {
  const problems = sourceFiles().flatMap((path) => selfFormattedNumberCalls(readSource(path).text, webPath(path)));
  assert.deepEqual(problems, []);
  const listed = new Set(sourceFiles().flatMap((path) => {
    const { text } = readSource(path);
    return [...TEXT_VALUES].filter((entry) => entry.startsWith(`${webPath(path)}: `)
      && text.replace(/\s+/g, ' ').includes(entry.slice(webPath(path).length + 2)));
  }));
  assert.deepEqual([...TEXT_VALUES].filter((entry) => !listed.has(entry)), [], 'a listed text value the source no longer writes');
});

// The same rule before a text call: a helper that turns a number into text a person reads (an Auto value's
// "1,500 bp", a popup's "1,234.6 kb", a size line's "1,400 × 1,450 px") writes it with numberText too. So
// toFixed, toPrecision and toLocaleString stay only where their text is not read as a number of the UI: a number
// rounded and read back (`Number(x.toFixed(2))`, unless String() or a template literal writes it at once), an SVG
// attribute (`setAttribute(name, x.toFixed(1))`) or SVG markup and path data a template writes (`M${…}`, `x1="${…}"`),
// and the numberText of the exported viewer (services/standalone-interactivity-assets.js), which cannot import
// numberText. The guard cannot see a helper that writes a number without these calls: String(n), `${n} bp` or
// n + ' bp' outside a text call.
const NUMBER_FORMAT_CALL = /\.(?:toFixed|toPrecision|toLocaleString)\(/g;
/** The callee of the call whose argument list holds `index`, on its line: `Number`, `setAttribute`, or ''. @param {string} line @param {number} index */
const enclosingCallee = (line, index) => {
  let depth = 0;
  for (let at = index - 1; at >= 0; at -= 1) {
    const char = line[at];
    if (char === ')' || char === ']') depth += 1;
    else if (char === '(' || char === '[') {
      if (depth === 0) return char === '(' ? { name: /[\w$.]*$/.exec(line.slice(0, at))?.[0] ?? '', at } : { name: '', at };
      depth -= 1;
    }
  }
  return { name: '', at: -1 };
};
/** The number format calls of one source whose text a person reads. @param {string[]} lines @param {string} file */
const numberFormatProblems = (lines, file) => lines.flatMap((line, row) => [...line.matchAll(NUMBER_FORMAT_CALL)]
  .filter((match) => {
    const callee = enclosingCallee(line, match.index);
    if (callee.name === 'Number') {
      const before = line.slice(0, callee.at - 'Number'.length).trimEnd();
      return /(?:(?<![\w$.])String\(|\$\{)$/.test(before);
    }
    if (callee.name.endsWith('setAttribute')) return false;
    if (/`M\$\{|="\$\{/.test(line)) return false;
    return !lines.slice(Math.max(0, row - 3), row).some((previous) => /\bfunction numberText\(/.test(previous));
  })
  .map(() => `${file}:${row + 1}: ${line.trim().slice(0, 160)}`));
test('the number format guard finds a helper that writes a shown number itself', () => {
  const planted = [
    "const lengthText = `${(length / 1000).toFixed(1)} kb`;",
    "export const formatDuration = (ms) => `${(ms / 1000).toFixed(2)}s`;",
    "const size = (px, unit) => String(Number((px / PER[unit]).toFixed(2)));",
    "const label = `${Number(value.toFixed(1))} px`;",
    "const text = count.toLocaleString();",
    "const fixed = (value) => Number(value.toFixed(3));",
    "const shown = numberText(Number(numeric.toFixed(digits)));",
    "shown.line.setAttribute(name, value.toFixed(1));",
    "const shaft = `M${box.x.toFixed(1)},${y.toFixed(1)}`;",
    "const line = `x1=\"${x.toFixed(1)}\" y1=\"${y.toFixed(1)}\"`;",
    '  function numberText(value) {',
    "    return value.toLocaleString('en-US', { maximumFractionDigits: 20 });"
  ];
  assert.deepEqual(numberFormatProblems(planted, 'planted.js').map((problem) => problem.split(': ')[0]),
    ['planted.js:1', 'planted.js:2', 'planted.js:3', 'planted.js:4', 'planted.js:5']);
});
test('no helper writes a shown number without numberText', () => {
  assert.deepEqual(sourceFiles().flatMap((path) => numberFormatProblems(readSource(path).lines, webPath(path))), []);
});

// A count index.html shows is picked by its name (`.length`, `count`, `total`). A field with such a name that a
// typedef of the Web declares as anything but a number (`@property {string} count`, "N windows in M files") is
// text: numberText(text) writes "NaN". The guards below refuse both ways of showing it, numberText(field) and
// `{{ field }}`, so such a field is renamed (`countText`) and shown as it is.
const COUNT_NAME = /(?:\.length|[cC]ount|[tT]otal)$/;
const FIELD_DECLARATION = /@property\s+\{([^{}]*(?:\{[^{}]*\}[^{}]*)*)\}\s+\[?([A-Za-z_$][\w$]*)/g;
/** The count-named fields some typedef declares as not a number. @param {readonly string[]} sources @returns {Set<string>} */
const countNamedTextFields = (sources) => new Set(sources.flatMap((source) => [...source.matchAll(FIELD_DECLARATION)]
  .filter(([, type, name]) => COUNT_NAME.test(name) && !/^\s*number\s*(?:\|\s*null\s*)?$/.test(type)).map(([, , name]) => name)));
/** The member paths index.html passes to numberText. @param {string} html */
const numberTextFields = (html) => [...html.matchAll(/(?<![\w$.])numberText\(\s*([A-Za-z_$][\w$.]*)\s*[,)]/g)]
  .map(([, path]) => path);
const webTextFields = () => countNamedTextFields(sourceFiles().filter((path) => path.endsWith('.js'))
  .map((path) => readFileSync(path, 'utf8')));
/** @param {string} path @param {Set<string>} text */
const isTextField = (path, text) => text.has(path.split('.').at(-1) ?? '');
test('a count-named field a typedef declares as text is never passed to numberText', () => {
  const fields = countNamedTextFields(['/** @typedef {object} Planted\n * @property {string} count "N windows in M files".\n'
    + ' * @property {number} total\n * @property {number | null} [siblingCount]\n * @property {string | number} [rowCount]\n'
    + ' * @property {string} label\n */']);
  assert.deepEqual([...fields], ['count', 'rowCount']);
  assert.deepEqual(numberTextFields('{{ numberText(dialog.count) }} {{ numberText(row.total, 1) }} {{ numberText(Number(a)) }}'),
    ['dialog.count', 'row.total']);
  const text = webTextFields();
  const html = compiledHtml(readFileSync(join(webRoot, 'index.html'), 'utf8'));
  assert.deepEqual(numberTextFields(html).filter((path) => isTextField(path, text)), [],
    'a text field named like a count: rename it (countText) and show it without numberText');
});

test('index.html writes every count it shows outside a text through numberText', () => {
  const html = compiledHtml(readFileSync(join(webRoot, 'index.html'), 'utf8'));
  const raw = [...html.matchAll(/\{\{\s*([A-Za-z_$][\w$.()]*?(?:\.length|[cC]ount|[tT]otal))\s*\}\}/g)]
    .map(([, expression]) => expression).filter((expression) => expression !== 'row.length');
  assert.deepEqual(raw, [], 'a count: numberText(count); a text field named like a count: rename it (countText)');
});

test('a locale shows its catalog and falls back to English', async () => {
  const catalog = Object.freeze({
    'Save Session': 'セッションを保存',
    'Rows {from}–{to}': '{from}–{to} 行',
    '{count} rows': '{count} 行',
    [`Linear (size scaling)${CONTEXT_SEPARATOR}Linear`]: '線形（サイズ比例）'
  });
  const loaded = [];
  try {
    await setUiLocale('ja', async (locale) => {
      loaded.push(locale);
      return { default: catalog };
    });
    assert.deepEqual(loaded, ['ja']);
    assert.equal(uiLocale.value, 'ja');
    assert.equal(t('Save Session'), 'セッションを保存');
    assert.equal(t('Rows {from}–{to}', { from: 3, to: 4 }), '3–4 行');
    assert.equal(tn(1, '{count} row', '{count} rows'), '1 行');
    assert.equal(tx('Linear (size scaling)', 'Linear'), '線形（サイズ比例）');
    assert.equal(t('Linear'), 'Linear', 'tx context keys are not t keys');
    assert.equal(t('Load Session'), 'Load Session', 'a missing translation shows the English');
    assert.equal(tn(1, 'one record', '{count} records'), 'one record');
    const title = msg('Save Session');
    assert.equal(title, 'Save Session', 'a marked value stays English in every locale');
    assert.equal(tm(title), 'セッションを保存', 'tm() translates a marked value where it is shown');
    assert.equal(tm('Rows {from}–{to}', { from: 1, to: 2 }), '1–2 行');
    assert.equal(tm('a.gbk'), 'a.gbk');
    await assert.rejects(setUiLocale('../x'), /Unknown UI locale/);
    assert.equal(uiLocale.value, 'ja', 'a refused locale changes nothing');
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
  assert.equal(t('Save Session'), 'Save Session');
});

test('a sentence with elements splits at the placeholders that have slots', () => {
  assert.deepEqual(textParts('Replaces your {type} default color {color}.', ['color'], { type: 'CDS' }), [
    { text: 'Replaces your CDS default color ' }, { slot: 'color' }, { text: '.' }
  ]);
  assert.deepEqual(textParts('{a} and {b}', ['a', 'b']), [{ slot: 'a' }, { text: ' and ' }, { slot: 'b' }]);
  assert.deepEqual(textParts('Line up with {reference}', ['reference']), [{ text: 'Line up with ' }, { slot: 'reference' }]);
  assert.deepEqual(textParts('Keep {missing} and {color}', ['color']), [{ text: 'Keep {missing} and ' }, { slot: 'color' }],
    'a placeholder without a slot or a value stays as written');
  assert.deepEqual(textParts('{type} is {color}', ['color'], { type: '{color}' }), [{ text: '{color} is ' }, { slot: 'color' }],
    'a value is filled after the split, so it never becomes a slot');
  assert.deepEqual(textParts('No placeholders', ['color']), [{ text: 'No placeholders' }]);
});

test('when setUiLocale calls overlap, only the latest one applies', async () => {
  /** A loader whose catalogs arrive when the test releases them. */
  const deferredLoader = () => {
    const pending = new Map();
    return {
      load: (locale) => new Promise((resolve) => pending.set(locale, () => resolve({ default: { 'Save Session': `${locale}: save` } }))),
      release: (locale) => pending.get(locale)()
    };
  };
  try {
    // The earlier call's catalog arrives last.
    let loader = deferredLoader();
    const first = setUiLocale('ja', loader.load);
    const second = setUiLocale('zh-Hans', loader.load);
    loader.release('zh-Hans');
    assert.equal(await second, true);
    loader.release('ja');
    assert.equal(await first, false);
    assert.equal(uiLocale.value, 'zh-Hans');
    assert.equal(t('Save Session'), 'zh-Hans: save');
    // The earlier call's catalog arrives first; English as the latest call needs no catalog.
    loader = deferredLoader();
    const third = setUiLocale('ja', loader.load);
    const fourth = setUiLocale(SOURCE_LOCALE, loader.load);
    assert.equal(await fourth, true);
    loader.release('ja');
    assert.equal(await third, false);
    assert.equal(uiLocale.value, SOURCE_LOCALE);
    assert.equal(t('Save Session'), 'Save Session');
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

test('the hosted analytics notice of the About section is in the key list', () => {
  const keys = new Set(sourceCalls().map((call) => call.key));
  for (const key of [
    'Hosted Site Analytics',
    'The hosted {site} deployment uses Google Analytics 4 for aggregate page-usage metrics.',
    'Uploaded genome files and generated diagrams are still processed locally in your browser and are not sent to Google Analytics by gbdraw.'
  ]) assert.ok(keys.has(key), key);
});

// services/linear-comparisons.js marks each unplaced-draft issue with msg(); the list shows it with tm().
test('OV-1407: an unplaced comparison draft shows its issues in the UI language', () => {
  const html = readFileSync(join(webRoot, 'index.html'), 'utf8');
  assert.match(html, /<li v-for="issue in unplaced\.issues"[^>]*>\{\{ tm\(issue\.message\) \}\}<\/li>/);
});

test('OV-1387: the Record Size Mode option Linear is its own key; the diagram mode keeps Linear', () => {
  const html = readFileSync(join(webRoot, 'index.html'), 'utf8');
  const select = html.slice(html.indexOf('v-model="adv.multi_record_size_mode"'));
  assert.match(select.slice(0, select.indexOf('</select>')), /<option value="linear">\{\{ tx\('size scaling', 'Linear'\) \}\}<\/option>/);
  // The drawing bar shows a default drawing name in the UI language through the mode's key.
  const bar = readFileSync(join(webRoot, 'js', 'app', 'drawing-list.js'), 'utf8');
  assert.match(bar, /MODE_LABELS = Object\.freeze\(\{ circular: msg\('Circular'\), linear: msg\('Linear'\) \}\)/);
});

test('OV-1465: the Circular record selector has its own key; the topology checkbox keeps Circular record', () => {
  const html = readFileSync(join(webRoot, 'index.html'), 'utf8');
  const select = html.slice(html.indexOf(':value="form.circular_record_selector"'));
  assert.match(select.slice(0, select.indexOf('>')), /:aria-label="tx\('record selector', 'Circular record'\)"/);
  assert.match(html, /controller\.setTopology\(row, \$event\.target\.checked\)[^\n]*> \{\{ t\('Circular record'\) \}\}<\/label>/);
});

test('OV-1447: a stroke-width placeholder has its own key; the Circular track slot Width label keeps Width', () => {
  const html = readFileSync(join(webRoot, 'index.html'), 'utf8');
  const placeholders = [...html.matchAll(/:placeholder="([^"]*Width[^"]*)"/g)].map((match) => match[1]);
  assert.deepEqual(placeholders, ["tx('stroke width', 'Width')", "tx('stroke width', 'Width')"]);
  assert.match(readFileSync(join(jsRoot, 'app', 'circular-track-slots', 'measure-input.js'), 'utf8'), /label: msg\('Width'\)/);
});

// OV-1475: a sentence that counts goes through tn(), so each locale words one
// and many apart; a plain t() key never writes the plural as "(s)", and the
// counted sentences below have a `one` and an `other` form.
test('OV-1475: a counted sentence is a tn() call, never a plain key with (s)', () => {
  const plain = sourceCalls().filter((call) => call.key && call.name !== 'tn');
  assert.deepEqual(plain.filter(({ key }) => /\{count\}/.test(key) && /\((?:s|es)\)/.test(key)).map(({ where, key }) => `${where} ${key}`), []);
  const plainKeys = new Set(plain.map(({ key }) => key));
  for (const key of [
    'Remove {count} unmatched feature edits', '{count} similarity groups', '{drawn} of {total} records drawn',
    '{drawn} of {count} records (separate diagrams)', 'There are {count} other features with the legend name "{name}".'
  ]) assert.ok(!plainKeys.has(key), key);
  const keys = new Set(sourceCalls().map((call) => call.key));
  for (const key of [
    'Remove {count} unmatched feature edit', '{count} similarity group', '{drawn} of {count} record drawn',
    'There is {count} other feature with the legend name "{name}".', 'Loaded {count} row.', 'Applied to {count} label.'
  ]) assert.ok(keys.has(key), key);
  // A count written into a template literal bypasses the catalogs; only an
  // Error message (read by error-normalization.js) may still say "(s)".
  const counted = /`[^`]*\$\{[^}]+\}[^`]*?\w\((?:s|es)\)[^`]*`/g;
  const literals = sourceFiles().flatMap((path) => {
    const text = readFileSync(path, 'utf8');
    return [...text.matchAll(counted)]
      .filter((match) => !/Error\(\s*$/.test(text.slice(Math.max(0, match.index - 40), match.index)))
      .map((match) => `${webPath(path)} ${match[0].slice(0, 80)}`);
  });
  assert.deepEqual(literals, []);
});

// OV-1476: the English names only what the UI shows.
test('OV-1476: no key names a control, row or syntax the UI does not have', async () => {
  const keys = [...(await sourceKeys()).keys.keys()];
  const stale = [/All adjacent LOSAT/, /the GC (?:content|skew) row/, /\(\?i\)/, /style size/, /TLOSATX code/, /from file \{n\}/, /#index/, /^\{count\} needs? a choice$/];
  assert.deepEqual(keys.filter((key) => stale.some((pattern) => pattern.test(key))), []);
  for (const key of [
    'Selected LOSAT comparisons require LOSATP Pairwise mode. For Similarity groups or Collinear blocks, choose Run LOSAT for all adjacent pairs.',
    '{label} font size', '{count} record awaiting a choice', 'Use {selector} to distinguish records with the same ID.'
  ]) assert.ok(keys.includes(key), key);
});

// OV-1477: a capitalised label or a control name is not dropped into a
// sentence; each case is a whole sentence of its own.
test('OV-1477: track, mode, control and setting names are not placeholders inside sentences', () => {
  const keys = sourceCalls().map((call) => call.key).filter(Boolean);
  const inserted = [/\{track\}/, /\{control\}/, /No \{mode\} Result/, /^\{setting\} removes/, /\{mode\} track/, /\{topology\}/];
  assert.deepEqual(keys.filter((key) => inserted.some((pattern) => pattern.test(key))), []);
  for (const key of [
    'Hide GC content?', 'Keep GC skew', 'Hidden by Hide GC Content',
    'Choosing "{setting}" removes the lane for {count} feature you placed manually.', 'This change removes the lane for {count} features you placed manually.'
  ]) assert.ok(keys.includes(key), key);
});

// OV-2790: code text (a CLI option, a selector, a <word> token, a regex group,
// a mapping arrow, a file extension, a closing sign, a `#` before a letter, a
// function form) is never written into a key: a right-to-left UI would move a
// leading `--`, `.` or `#`, a closing `>`, `]` or `)`, or the `()` of `rgb()`,
// onto the other side of the code. The key names it by a
// placeholder and the call passes the code as a value, which t() and tn()
// insert as one isolated run (D-05). Upper-case notation (KEY=VALUE), a code
// word of letters only (none, transparent), and English prose are no code; so
// is a `#` before a placeholder (`#{n}`, masked as X), a numero sign that shows
// before the number in every script, isolated or not.
// OV-4220: so is a token that begins or ends with a sign of no direction of its
// own: a short CLI option (`-t`), a unit after `×` (`×R`), a sequence end (`3′`),
// a program name ending in `+` (`BLAST+`), a qualifier name (`/locus_tag`) and a
// bracketed range label (`[0–80x]`); a right-to-left line shows them as `t-`,
// `R×`, `′3`, `+BLAST`, `locus_tag/` and `[100%–0]`. A hyphen inside a word
// (`0-based`, `non-coding`), a sign before a number (`-1`), a size between two
// values (`{width} × {height}`), a range in a sentence (`1–9`), `and/or` and
// `Ctrl+Click` are no code.
const CODE_TEXT_PATTERNS = [
  ['a CLI option', /(?<![\w-])--[A-Za-z]/],
  ['a name=value selector', /(?<![\w=])\/?[a-z_][a-z0-9_]*=/],
  ['a <word> token', /<[A-Za-z][\w ]*>/],
  ['a regex group', /\(\?P</],
  ['a mapping arrow', /->/],
  ['a file extension', /(?<![\w.])\.[a-z][a-z0-9]{1,5}\b/],
  ['a closing sign', /(?:^|\s)[\])](?=[.,;:]?(?:\s|$))|["“„«‘「][\])<>]["”“»’」]/],
  ['a list of signs', /(?:^|\s)(?:[\\/:*?"<>|]\s+){3,}/],
  ['a # before a letter', /#\s?(?!X\b)[A-Za-z]/],
  ['a function form', /\b[A-Za-z_]\w*\(\)/],
  ['a short CLI option', /(?<![\w-])-[A-Za-z](?![\w-])/],
  ['a unit after a times sign', /\u00D7[A-Za-z]/],
  ['a sequence end', /\d[\u2032']/],
  ['a name ending in a plus sign', /[A-Za-z]\+(?![\w+])/],
  ['a qualifier name', /(?<![\w/.])\/[a-z_][a-z0-9_]*\b(?!=)/],
  ['a bracketed range label', /\[[^\]]*\d\s?[\u2013-]\s?\d[^\]]*\]/]
];
/** @param {string} english @returns {string[]} the kinds of code text the English writes outside its placeholders */
const codeTextIn = (english) => {
  const prose = english.replace(PLACEHOLDER, 'X');
  return CODE_TEXT_PATTERNS.filter(([, pattern]) => pattern.test(prose)).map(([kind]) => kind);
};

test('OV-2790: the code text check finds code outside placeholders and leaves prose and notation alone', () => {
  for (const [text, kinds] of [
    ['the rule of --auto_orient: checked', ['a CLI option']],
    ['such as gene=COX1 or locus_tag=<tag>.', ['a name=value selector', 'a <word> token']],
    ['Copy every qualifier as /key="value" lines', ['a name=value selector']],
    ['Use #<number> or a record ID.', ['a <word> token']],
    ['Examples: NADH|ATPase and (?P<name>NADH).', ['a <word> token', 'a regex group']],
    ['(e.g. CDS -> product,gene,locus_tag)', ['a mapping arrow']],
    ['save the Session (a .gbdraw file)', ['a file extension']],
    ['Close the group with ).', ['a closing sign']],
    ['no line starts with ">".', ['a closing sign']],
    ['the rule of {option}: checked', []],
    ['Type a KEY=VALUE selector, such as {example} or {selector}.', []],
    ['Close the character set with {sign}.', []],
    ['no line starts with "{sign}".', []],
    ['Rows {from}–{to} (1-based, inclusive), e.g. 1..20 or Node.js; a so-called "band" (px optional).', []],
    ['Add Depth TSV series to all files (file {n})', []],
    ['Manual scale interval (in bp; must be > 0).', []],
    ['no / \\ : * ? " < > | or control characters', ['a list of signs']],
    ['no {signs} or control characters', []],
    ['Pair: #{query} to #{subject}.', []],
    ['Bakta also sets the CDS default color to #cccccc and the Legend box size', ['a # before a letter']],
    ['comparison gradient colors take #RGB or #RRGGBB.', ['a # before a letter']],
    ['in the "# Fields:" line', ['a # before a letter']],
    ['also accept transparent, rgb(), and hsl();', ['a function form']],
    ['Feature parts joined with order() do not define an exact path.', ['a function form']],
    ['Use none, a supported named color, or a hex color; also accept transparent, {rgbForm}, and {hslForm}.', []],
    ['The actual reservation is max(measured, configured); Record #{position}. Remove Depth series #{series}?', []],
    ['a track slot contains text (",", ":", "@", or " #") that the CLI slot grammar cannot carry.', []],
    ['matching the -t color table semantics, or write the file with samtools depth -H.', ['a short CLI option']],
    ['Width and Radius in px or ×R; Paste 20px or 65% (0.65 ×R).', ['a unit after a times sign']],
    ['Biological 5′ and 3′ ends; toward the 3\' end', ['a sequence end']],
    ['Install LOSAT or NCBI BLAST+, or select a runtime executable.', ['a name ending in a plus sign']],
    ['requires a locus identifier, such as /locus_tag, on every CDS.', ['a qualifier name']],
    ['one range label such as [0–80x] or [0–100%].', ['a bracketed range label']],
    ['0-based start, non-coding, a negative offset (-1), {width} × {height}, rows 1–9, and/or, Ctrl+Click, 20px or 65%.', []],
    ['px or {unit}, ({example}); Biological {fivePrime} ends; the {option} table; NCBI {program}; such as {qualifier}; label such as {label}.', []]
  ]) assert.deepEqual(codeTextIn(text), kinds, text);
});

test('OV-2790: no English key writes code text outside a placeholder', async () => {
  const { keys } = await sourceKeys();
  const problems = [...keys.values()].flatMap(({ english, sites }) => {
    const kinds = codeTextIn(english);
    return kinds.length ? [`${sites.map((site) => `${site.file}:${site.line}`).join(' ')}: ${kinds.join(', ')}: ${english.slice(0, 120)}`] : [];
  });
  assert.deepEqual(problems, []);
});

// OV-2790: each key that now names its code text by a placeholder shows, with the value its call passes, the
// English it showed before, byte for byte; the error wording owner's keys are checked in error-normalization.test.mjs.
test('OV-2790: a key with its code text as a value shows the English it showed before', async () => {
  const { SELECTOR_TEXT } = await import('../../gbdraw/web/js/utils/selector-syntax.js');
  const { ANNOTATION_TARGET_MIGRATION_NOTICE } = await import('../../gbdraw/web/js/services/feature-edit-migration.js');
  const { describeLoadRepairs } = await import('../../gbdraw/web/js/utils/load-repairs.js');
  const { DEPTH_FORMAT_HELP_NAMES } = await import('../../gbdraw/web/js/services/depth-track-state.js');
  const { keys } = await sourceKeys();
  const selectors = { recordSelector: 'record=#<position>', featureSelector: 'feature_selector=hash=<feature hash>' };
  for (const [key, params, english] of [
    ['Show only a sub-region (1-based, inclusive). For multi-record files, specify the record ID or {selector}. A region that reaches past the record end is drawn to the record end.',
      { selector: SELECTOR_TEXT.recordNumber },
      'Show only a sub-region (1-based, inclusive). For multi-record files, specify the record ID or #<number>. A region that reaches past the record end is drawn to the record end.'],
    ['Rotate each complete circular record so that the named feature starts at its left end, and move the other records sideways so that the feature starts below it. Type a KEY=VALUE selector, such as {example} or {selector}. Records without the feature keep their start and place. Apply writes the starts and positions once; later changes do not align again.',
      { example: SELECTOR_TEXT.featureSelectorExample, selector: SELECTOR_TEXT.featureSelectorForm },
      'Rotate each complete circular record so that the named feature starts at its left end, and move the other records sideways so that the feature starts below it. Type a KEY=VALUE selector, such as gene=COX1 or locus_tag=<tag>. Records without the feature keep their start and place. Apply writes the starts and positions once; later changes do not align again.'],
    ['Raw LOSATP search limit per query protein ({option}). In a within-record search the query protein itself counts as one target. Leave blank for an unbounded search, the default. Changing this value requires matching raw search results. Each mode remembers its own hit limits.',
      { option: '--max-target-seqs' },
      'Raw LOSATP search limit per query protein (--max-target-seqs). In a within-record search the query protein itself counts as one target. Leave blank for an unbounded search, the default. Changing this value requires matching raw search results. Each mode remembers its own hit limits.'],
    ['Minimum reserved height for the measured feature band, in pixels (px optional; positive). The actual reservation is max(measured, configured); this does not change feature glyph thickness, which is controlled by Feature Height ({option}). Auto values vary by record.',
      { option: '--feature_height' },
      'Minimum reserved height for the measured feature band, in pixels (px optional; positive). The actual reservation is max(measured, configured); this does not change feature glyph thickness, which is controlled by Feature Height (--feature_height). Auto values vary by record.'],
    ['Define label priority order (e.g. {example}).', { example: 'CDS -> product,gene,locus_tag' }, 'Define label priority order (e.g. CDS -> product,gene,locus_tag).'],
    ['Copy every qualifier as {form} lines', { form: '/key="value"' }, 'Copy every qualifier as /key="value" lines'],
    ['It repeats a group, as in {example}, which can make the page stop responding.', { example: '(a+)+' },
      'It repeats a group, as in (a+)+, which can make the page stop responding.'],
    ['Label TSV value patterns use case-insensitive Python regex. Examples: {example} and {otherExample}.', { example: 'NADH|ATPase', otherExample: '(?P<name>NADH)' },
      'Label TSV value patterns use case-insensitive Python regex. Examples: NADH|ATPase and (?P<name>NADH).'],
    ['the Legend row edits cannot be written as a {option} table.', { option: '--legend_rows' }, 'the Legend row edits cannot be written as a --legend_rows table.'],
    ['the CLI ruler labels follow {option}, while this render keeps the default ruler-label font sizes.', { option: '--scale_font_size' },
      'the CLI ruler labels follow --scale_font_size, while this render keeps the default ruler-label font sizes.'],
    ['To get the uploaded inputs, results, and LOSAT cache back in the web app, save the Session (a {extension} file) and load it again; you do not need to keep these TSV files for that.',
      { extension: '.gbdraw' },
      'To get the uploaded inputs, results, and LOSAT cache back in the web app, save the Session (a .gbdraw file) and load it again; you do not need to keep these TSV files for that.'],
    ['Bakta also sets the CDS default color to {color} and the Legend box size and font size to 12.', { color: '#cccccc' },
      'Bakta also sets the CDS default color to #cccccc and the Legend box size and font size to 12.'],
    ['Replaces the specific rules with the preset\'s rules. The palette is unchanged. Bakta also sets the CDS default color to {color} and the Legend box size and font size to 12.', { color: '#cccccc' },
      'Replaces the specific rules with the preset\'s rules. The palette is unchanged. Bakta also sets the CDS default color to #cccccc and the Legend box size and font size to 12.'],
    ['Feature parts joined with {operator} do not define an exact path.', { operator: 'order()' }, 'Feature parts joined with order() do not define an exact path.'],
    ['How this series\' file is read. Auto reads a file named {name} or {compressedName} as BED and tells samtools depth, bedGraph, and position and value files apart by their columns. Choose BED for a BED file named otherwise, and samtools depth for a samtools depth file of several samples (its first sample is drawn).',
      DEPTH_FORMAT_HELP_NAMES,
      'How this series\' file is read. Auto reads a file named .bed or .bed.gz as BED and tells samtools depth, bedGraph, and position and value files apart by their columns. Choose BED for a BED file named otherwise, and samtools depth for a samtools depth file of several samples (its first sample is drawn).']
  ]) {
    assert.ok(keys.has(key), key);
    assert.equal(t(key, params), english);
  }
  assert.ok([...keys.keys()].some((key) => key.includes('with the rule of {option}: checked')));
  assert.ok([...keys.keys()].some((key) => key.includes('in the {option} format of the CLI and Python API')));
  assert.equal(tn(1, '{count} annotation of a selected feature was written as {recordSelector} and {featureSelector}. It names the same feature only while the record order stays as drawn.',
    '{count} annotations of selected features were written as {recordSelector} and {featureSelector}. They name the same features only while the record order stays as drawn.', selectors),
  '1 annotation of a selected feature was written as record=#<position> and feature_selector=hash=<feature hash>. It names the same feature only while the record order stays as drawn.');
  // A wording (dev d6aa4e069): the notice is worded where it shows, so a language change rewords it.
  assert.equal(ANNOTATION_TARGET_MIGRATION_NOTICE(2)(),
    '2 annotations from an older Session named a feature by hash=. Each now names that feature by its source, so it stays on the feature when the crop or orientation changes.');
  assert.ok(describeLoadRepairs([{ code: 'hash-selector-unmapped', path: 'config.rules', effect: 'changed', count: 1 }])?.items.includes(
    '1 hash= value from an older Session could not be renamed to the hash of a feature in its source record: the saved diagram drew a cropped or reverse-complemented record, and the value names features of several source hashes there, or the sources were not read again. hash= now names a feature by its hash in the source record, so the value may now match another feature or none.'));
});

// OV-4220: a code text that begins or ends with a sign of no direction (`×R`, `5′`) reads in its own order right to
// left only as an isolate: t() inserts a value as one, and codeText() makes one of a token shown on its own (the unit
// menu's `×R`). index.html shows a CODE_TEXT entry only through them, never bare or as a literal, which an Arabic or
// Persian page shows as `R×`.
test('OV-4220: code text is isolated right to left, in a sentence and on its own', async () => {
  const unit = CODE_TEXT.radiusFactorUnit;
  try {
    await setUiLocale('fa', async () => ({ default: {} }));
    assert.ok(t('Width and Radius in px or {unit}', { unit }).includes(`\u2068${unit}\u2069`));
    assert.equal(codeText(unit), `\u2068${unit}\u2069`);
  } finally {
    await setUiLocale('en');
  }
  assert.equal(codeText(unit), unit);
  // The isolate is the first-strong one (FSI U+2068 ... PDI U+2069), in the real fa and ar sentences too. A code
  // text holds no right-to-left letter, so its isolate resolves left to right (UAX #9 X5c: an FSI with no strong
  // character in it is an LRI): `5′`, `3′`, `[0–100%]` and `-t`, which have no letter or start with none, read in
  // their own order, as a 48 px glyph measurement in fa and ar pages showed.
  const loadCatalog = async (/** @type {string} */ locale) => import(pathToFileURL(join(CATALOG_ROOT, `${locale}.js`)).href);
  const codeTexts = [...Object.values(CODE_TEXT), '[0–100%]', '-t'];
  for (const value of codeTexts) assert.doesNotMatch(value, /[\p{Script=Arabic}\p{Script=Hebrew}]/u, value);
  for (const locale of ['fa', 'ar']) {
    try {
      await setUiLocale(locale, loadCatalog);
      const shown = [
        [t('Biological {fivePrime} and {threePrime} ends require a known strand.', { fivePrime: CODE_TEXT.fivePrimeEnd, threePrime: CODE_TEXT.threePrimeEnd }), [CODE_TEXT.fivePrimeEnd, CODE_TEXT.threePrimeEnd]],
        [t('Print a number on each large percent tick instead of one range label such as {label}.', { label: '[0–100%]' }), ['[0–100%]']],
        [t('Control which feature labels are displayed using Blacklist or Whitelist. Whitelist patterns use case-insensitive Python regex search, matching the {option} color table semantics.', { option: '-t' }), ['-t']],
        [t('{program}: {name}, version not recorded', { program: 'blastn', name: CODE_TEXT.ncbiBlast }), [CODE_TEXT.ncbiBlast]],
        [codeText(unit), [unit]]
      ];
      for (const [text, values] of shown) {
        for (const value of values) assert.ok(text.includes(`\u2068${value}\u2069`), `${locale}: ${value} in ${text}`);
      }
    } finally {
      await setUiLocale('en');
    }
  }
  const html = readFileSync(join(webRoot, 'index.html'), 'utf8');
  // index.html writes no CODE_TEXT value as literal text (the unit menu wrote `×R`).
  for (const value of Object.values(CODE_TEXT)) assert.ok(!html.includes(value), value);
  const uses = [...html.matchAll(/(.{0,12})\bCODE_TEXT\.\w+/g)].map(([use, before]) => [use, before]);
  assert.ok(uses.length >= 5, 'the CODE_TEXT uses');
  for (const [use, before] of uses) assert.match(before, /(?:codeText\(|\b\w+: )$/, use);
});

// The cross-locale check (i18n-crossfix-20261022): the English names the
// control, option or value the UI shows and says what happens.
test('the English cites the controls the UI has and names what each text describes', async () => {
  const keys = [...(await sourceKeys()).keys.keys()];
  const stale = [
    /Export (?:outputs|uses) the current Result/, /^File order is unavailable/, /cannot use Overlay\.$/, /^Search field$/,
    /^Orient forward/, /direction changes(?: restored)?\.?$/, /comparison endpoints/i, /was not found in the current input/,
    /Zipped/, /Use Move outside or Move inside/, /'First' shows/, /name no record or feature here/, /per-record blanks/,
    /blank TSV cell/, /^Tick Font$/, /^Annotation feature value$/, /^No features selected$/, /^Color for \{file\}$/,
    /^Upload BLAST$/, /^Advanced similarity groups$/, /^Set on individual features$/, /member hits per protein/i, /^Depth \{n\}$/
  ];
  assert.deepEqual(keys.filter((key) => stale.some((pattern) => pattern.test(key))), []);
  for (const key of [
    'Field to search', 'Tick Font Size', 'Annotation qualifier value', 'Comparison ring color for {file}',
    'Max hits per protein for groups', 'Color set on individual features',
    'Upload BLAST TSV', 'Advanced similarity group settings'
  ]) assert.ok(keys.includes(key), key);
});

// OV-1446: the legend-name field of a Depth series shows, as its placeholder,
// the default name the figure draws, which is English in every locale.
test('OV-1446: a Depth legend-name placeholder is the English default name of the figure', async () => {
  const html = readFileSync(join(webRoot, 'index.html'), 'utf8');
  assert.deepEqual([...html.matchAll(/:placeholder="[^"]*\bt\('Depth/g)].map((match) => match[0]), []);
  // The series cards' Legend title fields, then the Depth rows' legend-label fields (OV-1508).
  assert.deepEqual([...html.matchAll(/:placeholder="(depthSeriesDefaultName\([^"]*)"/g)].map((match) => match[1]), [
    'depthSeriesDefaultName(track.index)', 'depthSeriesDefaultName(track.index)',
    'depthSeriesDefaultName(normalizeDepthSlotTrackIndex(entry.slot))', 'depthSeriesDefaultName(normalizeDepthSlotTrackIndex(entry.slot))'
  ]);
  const { defaultDepthSeriesLabel } = await import('../../gbdraw/web/js/services/depth-track-state.js');
  try {
    await setUiLocale('ja', async () => ({ default: Object.freeze({ Depth: '深度', 'Depth {n}': '深度{n}' }) }));
    assert.deepEqual([defaultDepthSeriesLabel(0, 1), defaultDepthSeriesLabel(0, 2), defaultDepthSeriesLabel(1, 2)], ['Depth', 'Depth 1', 'Depth 2'],
      'one series: Depth; several: Depth N from 1, as gbdraw/analysis/depth_tracks.py names them');
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

// The Depth panels head each series with its ordinal from the one owner the questions read (depthSeriesOrdinal in
// app/track-slot-edits.js, which groups it: "#1,000"), never with a number the template writes itself ("#1000").
test('the Depth panels write a series ordinal through depthSeriesOrdinal, as the questions do', () => {
  const html = readFileSync(join(webRoot, 'index.html'), 'utf8');
  assert.deepEqual([...html.matchAll(/#\{\{\s*track\.index\b[^}]*\}\}/g)].map((match) => match[0]), []);
  // The Circular series cards, the Linear File cards' series rows, then the Linear series settings.
  assert.equal([...html.matchAll(/\{\{ depthSeriesOrdinal\(track\.index\) \}\} \{\{ depthSeriesName\(track\.index\) \}\}/g)].length, 3);
  const setup = readFileSync(join(webRoot, 'js', 'app', 'app-setup.js'), 'utf8');
  assert.match(setup, /import \{[^}]*\bdepthSeriesOrdinal\b[^}]*\} from '\.\/track-slot-edits\.js';/);
  assert.match(setup, /^ {4}depthSeriesOrdinal,$/m, 'the template reads it from the setup return');
});

// OV-4048: a list ordinal the page shows (a feature density track's or a visibility rule's "#3", a Linear record's
// "#3") groups through numberText, as every other count does ("#1,000"); the template never writes the number after
// "#" itself. A Linear record's "#n" (its card badge, its Record Layout cell, the comparison pair rows, their pair
// labels and window pair sides, and the rows of Generate's dialog of missing BLAST files) comes from one owner,
// linearRecordNumber (services/linear-comparisons.js). Three forms are exempt, by site: the record selector of
// "Edit Species / Strain…" (`#<number>`, the form an annotation's record field takes, annotationRecordSelectorValue),
// which stays as typed (I18N_STYLE.md, Identifiers); the loading logo's SVG mask references (`url(#…)`); and an
// annotation warning's record ("record #{n}"), the index Python reports in either mode, which names no card.
test('OV-4048: index.html writes no "#" ordinal itself, and a Linear record\'s "#n" comes from linearRecordNumber', () => {
  const html = readFileSync(join(webRoot, 'index.html'), 'utf8');
  // Every `#{{ … }}` by site, exactly: the Linear card badge (the owner), the feature density track's and the
  // visibility rule's list ordinals (numberText), and the record selector. A badge written with numberText would be a
  // second producer of a record's number, so the list is pinned rather than matched by prefix.
  const mustaches = [...html.matchAll(/#\{\{\s*(.*?)\s*\}\}/g)].map((match) => match[1]);
  assert.deepEqual(mustaches, ['linearRecordNumber(idx)', 'numberText(i + 1)', 'numberText(i + 1)', 'record.recordIndex + 1'],
    'the card badge, the list ordinals and the record selector');
  // `#${…}` inside a binding's template literal: a Linear record's prefix.
  const literals = [...html.matchAll(/#\$\{\s*([^}]*?)\s*\}/g)].map((match) => match[1]);
  assert.deepEqual(literals.filter((expression) => !expression.startsWith('linearRecordNumber(')), ['ids.a', 'ids.b'],
    'the loading logo\'s mask references');
  // The pair labels and the window pair sides (passed to "… #{from} to #{to}") read the owner too.
  const comparisons = readFileSync(join(webRoot, 'js', 'services', 'linear-comparisons.js'), 'utf8');
  assert.deepEqual([...comparisons.matchAll(/#\$\{([^}]*)\}/g)].map((match) => match[1]), ['query', 'subject'],
    'linear-comparisons.js writes "#" only in comparisonPairLabel');
  const sources = [html, comparisons, readFileSync(join(webRoot, 'js', 'app', 'comparison-ui.js'), 'utf8')];
  const pairCalls = sources.flatMap((source) => [...source.matchAll(/comparisonPairLabel\(([^)]*\)?)[^,]*,\s*([^)]*)/g)]);
  assert.ok(pairCalls.length >= 4, 'the pair label calls');
  for (const [call, query, subject] of pairCalls) {
    assert.ok(query.startsWith('linearRecordNumber(') && subject.startsWith('linearRecordNumber('), call);
  }
  // A text whose key holds "#{…}" takes that value from the owner ("Save Raw LOSAT TSV for #{from} to #{to}", "From
  // #{n}"), except an annotation warning's record: the index Python reports in either mode, which names no card.
  const keyed = [...html.matchAll(/\bt\('([^']*#\{[^']*)', \{ ([^}]*) \}/g)].flatMap(([, key, params]) => [...key.matchAll(/#\{(\w+)\}/g)]
    .map(([, name]) => [key, params.match(new RegExp(`(?:^|, )${name}: (.*?)(?:, \\w+: |$)`))?.[1] ?? '']));
  assert.ok(keyed.length >= 20, 'the keyed record ordinals');
  assert.deepEqual(keyed.filter(([, value]) => !value.startsWith('linearRecordNumber(')),
    [['{set}/{annotation} · record #{n} ({record}): {message}', 'warning.recordIndex + 1']], 'the annotation warning');
});

// OV-1506: a rail name too wide for its entry has a rail key of its own.
test('OV-1506: Layout, Labels and Features have rail keys of their own', async () => {
  const rail = [...(await sourceKeys()).keys.values()].filter(({ context }) => context === 'rail');
  assert.deepEqual(rail.map(({ context, english }) => `${context}:${english}`), ['rail:Layout', 'rail:Features', 'rail:Labels']);
});

test('the UI languages are the nineteen of the Language menu, Latin script first, then Cyrillic, Arabic, Persian, Thai, each named in itself', () => {
  assert.deepEqual(UI_LOCALES.map(({ tag, name }) => [tag, name]), [
    ['en', 'English'], ['id', 'Bahasa Indonesia'], ['de', 'Deutsch'], ['es', 'Español'], ['fr', 'Français'], ['it', 'Italiano'],
    ['pl', 'Polski'], ['pt', 'Português'], ['vi', 'Tiếng Việt'], ['tr', 'Türkçe'],
    ['ru', 'Русский'], ['uk', 'Українська'], ['ar', 'العربية'], ['fa', 'فارسی'], ['th', 'ไทย'], ['ja', '日本語'], ['zh-Hans', '简体中文'], ['zh-Hant', '繁體中文'], ['ko', '한국어']
  ]);
  // Upper-casing and tracking stay only in the cased scripts; Arabic, Persian and Thai also get the 12 px floor (index.html).
  const tagsOf = (style) => UI_LOCALES.filter(({ textStyle }) => textStyle === style).map(({ tag }) => tag);
  assert.deepEqual(['cased', 'no-caps', 'tall-marks'].map(tagsOf), [
    ['en', 'id', 'de', 'es', 'fr', 'it', 'pl', 'pt', 'tr', 'ru', 'uk'], ['vi', 'ja', 'zh-Hans', 'zh-Hant', 'ko'], ['ar', 'fa', 'th']
  ]);
  assert.equal(tagsOf('cased').length + tagsOf('no-caps').length + tagsOf('tall-marks').length, UI_LOCALES.length);
  assert.ok(Object.isFrozen(UI_LOCALES) && UI_LOCALES.every(Object.isFrozen));
  for (const { tag } of UI_LOCALES) assert.equal(uiLocaleOf(tag), tag);
  for (const value of ['', 'EN', 'ja-JP', 'zh', 'zh-CN', 'pt-BR', 'pt-PT', 'es-ES', 'fr-FR', 'ko-KR', 'id-ID', 'in', 'vi-VN', 'th-TH', 'de-DE', 'DE', 'it-IT', 'pl-PL', 'tr-TR', 'ru-RU', 'uk-UA', 'ua', 'ar-SA', 'fa-IR', 'xx', null, undefined, 3, '../x']) {
    assert.equal(uiLocaleOf(value), null, JSON.stringify(value));
  }
});

// OV-3669: a text style's floor is one custom property, --ui-text-floor, that
// the figure resets to 0. The case reads the CSS the browser gets: the generated
// css/tailwind.css (tests/web/tailwind-stylesheet.test.mjs pins it to its
// sources, so a utility or an @apply of any source is in it) and the <style> of
// index.html. Per selector the last font-size or font declaration wins (an
// @apply of a floored utility writes the core size, then the floored one).
// Each is readable: 13px or more, max(<size>, var(--ui-text-floor, 0px)), the
// parent's size (inherit, 100%, 1em), or one of the named exceptions below; a
// `font:` shorthand only as inherit. Any other form (a smaller size, em, %,
// calc(), clamp(), a keyword, another var()) fails it. No class source sets a
// size inline (a style attribute or binding, or a style write of a module), and
// a module's CSS text takes the same rule.
const FONT_SIZE_EXCEPTIONS = new Map([
  // Hides the text of a header button that shows its icon alone.
  ['0 !important', 'no text shown'],
  // The rail entry's icon size (17-20px); its name has its own floored size.
  ['var(--rail-icon)', 'icon size of a rail entry']
]);
// text-[9px] and text-[10px] are 11px in every locale, by one rule of index.html that takes the floor (asserted below);
// it floors an element that carries the class, so only these utility selectors count as floored, not an @apply of them.
const FLOORED_BY_CLASS = new Set(['.text-\\[9px\\]', '.text-\\[10px\\]']);
// Preflight's sizes for elements no class source writes (asserted below).
const UNWRITTEN_ELEMENT_SIZES = new Map([['small', '80%'], ['sub', '75%'], ['sup', '75%']]);
// The exported Interactive SVG's own stylesheet: it is written into the exported file, not into the page.
const NOT_THE_PAGE = new Set(['gbdraw/web/js/services/standalone-interactivity-assets.js']);

/** The parts of a selector list separated by commas outside parentheses and brackets. */
const selectorParts = (text) => {
  const parts = [''];
  let depth = 0;
  for (const character of text) {
    if ('(['.includes(character)) depth += 1;
    if (')]'.includes(character)) depth -= 1;
    if (character === ',' && depth === 0) parts.push('');
    else parts[parts.length - 1] += character;
  }
  return parts.map((part) => part.trim().replace(/\s+/g, ' ')).filter(Boolean);
};

/**
 * The font size each selector of a stylesheet ends with: the last font-size or font declaration of the selector, in
 * the context of its at-rules. Keyed by `<at-rules> <selector>`; the value keeps its `!important`.
 * @param {string} css
 * @returns {Map<string, { property: string, value: string }>}
 */
const finalFontSizes = (css) => {
  const sizes = new Map();
  const walk = (text, context) => {
    let at = 0;
    while (at < text.length) {
      const open = text.indexOf('{', at);
      if (open < 0) return;
      let depth = 1;
      let close = open + 1;
      for (; close < text.length && depth > 0; close += 1) {
        if (text[close] === '{') depth += 1;
        if (text[close] === '}') depth -= 1;
      }
      const prelude = text.slice(at, open).split(/[;}]/).pop().trim();
      const body = text.slice(open + 1, close - 1);
      at = close;
      if (prelude.startsWith('@')) {
        if (/^@(media|supports|layer|container)\b/.test(prelude)) walk(body, `${context}${prelude.replace(/\s+/g, ' ')} `);
        continue;
      }
      if (body.includes('{')) {
        walk(body, `${context}${prelude} `);
        continue;
      }
      for (const declaration of body.split(';')) {
        const match = /^\s*(font-size|font)\s*:\s*([\s\S]+?)\s*$/.exec(declaration);
        if (match) for (const selector of selectorParts(prelude)) sizes.set(`${context}${selector}`, { property: match[1], value: match[2] });
      }
    }
  };
  walk(css.replace(/\/\*[\s\S]*?\*\//g, ''), '');
  return sizes;
};

const FLOORED_SIZE = /^max\([\d.]+(px|rem), ?var\(--ui-text-floor, ?0px\)\)$/;
/** Whether a selector's final font size reads the floor or is large enough. */
const readableSize = (selector, { property, value }) => {
  const size = value.replace(/\s*!important$/, '');
  if (property === 'font') return size === 'inherit';
  if (FONT_SIZE_EXCEPTIONS.has(value) || UNWRITTEN_ELEMENT_SIZES.get(selector) === value || FLOORED_BY_CLASS.has(selector)) return true;
  if (['inherit', '100%', '1em'].includes(size) || FLOORED_SIZE.test(size)) return true;
  const plain = /^([\d.]+)(px|rem)$/.exec(size);
  return plain !== null && Number(plain[1]) * (plain[2] === 'rem' ? 16 : 1) >= 13;
};

/** The font sizes of the page's CSS that are not readable, as `<file>: <selector> { <property>: <value> }`. */
const unreadableFontSizes = (sheets) => sheets.flatMap(([file, css]) => [...finalFontSizes(css)]
  .filter(([selector, size]) => !readableSize(selector, size))
  .map(([selector, { property, value }]) => `${file}: ${selector} { ${property}: ${value} }`));

// An inline size: a style attribute or binding that sets font-size or font, a style write of a module.
const INLINE_FONT_SIZE = [
  /\sstyle="[^"]*\bfont(-size)?\s*:/g,
  /:style="[^"]*\bfont(Size|-size)?['"]?\s*:/g,
  /\.style\.font(Size)?\s*=(?!=)/g,
  /setProperty\(\s*['"`]font(-size)?['"`]/g,
  /\.style,\s*\{[^}]*\bfont(Size)?\s*:/g,
  /\.style\.cssText\s*=\s*[`'"][^`'"]*\bfont(-size)?\s*:/g
];
const inlineFontSizes = (source) => INLINE_FONT_SIZE.flatMap((pattern) => [...source.matchAll(pattern)].map((match) => match[0]));
/** The CSS text a module writes (each `font-size:` in a string), as a stylesheet of one rule per declaration. */
const moduleCss = (source) => [...source.matchAll(/(?:^|[{;\s`'"])font-size\s*:\s*[^;}`'"\n]+/g)]
  .map((match, index) => `.css-${index} { ${match[0].replace(/^[{;\s`'"]/, '')} }`).join('\n');

/** The page's stylesheets and class sources as [path, text]. */
const pageSources = () => {
  const repository = join(webRoot, '..', '..');
  const html = readFileSync(join(webRoot, 'index.html'), 'utf8');
  return {
    html,
    sheets: [
      ['gbdraw/web/css/tailwind.css', readFileSync(join(webRoot, 'css', 'tailwind.css'), 'utf8')],
      ['gbdraw/web/index.html <style>', html.slice(html.indexOf('<style>'), html.indexOf('</style>'))]
    ],
    sources: classSourcePaths().filter((file) => !NOT_THE_PAGE.has(file)).map((file) => [file, readFileSync(join(repository, file), 'utf8')])
  };
};

test('OV-3669: every small font size of the page reads the text style floor', () => {
  const { html, sheets, sources } = pageSources();
  assert.match(html, /:root\[data-ui-text-style="tall-marks"\] \{ --ui-text-floor: 12px; \}/);
  assert.match(html, /:root svg \{ --ui-text-floor: 0px; \}/);
  assert.match(html, /\[class~="text-\[9px\]"\],\s*\[class~="text-\[10px\]"\] \{\s*font-size: max\(0\.6875rem, var\(--ui-text-floor, 0px\)\) !important;/);
  assert.deepEqual(unreadableFontSizes(sheets), []);
  assert.deepEqual(sources.flatMap(([file, text]) => inlineFontSizes(text).map((found) => `${file}: ${found}`)), []);
  assert.deepEqual(unreadableFontSizes(sources.filter(([file]) => file.endsWith('.js')).map(([file, text]) => [file, moduleCss(text)])), []);
  // Preflight's small, sub and sup sizes stay unread only while no class source writes those elements.
  assert.deepEqual(sources.filter(([, text]) => /<(small|sub|sup)[\s>]|createElement\(\s*['"`](small|sub|sup)['"`]/.test(text)).map(([file]) => file), []);
  assert.deepEqual([...UNWRITTEN_ELEMENT_SIZES].filter(([selector, value]) => finalFontSizes(sheets[0][1]).get(selector)?.value !== value), [],
    'an exception names a Preflight size the stylesheet no longer has');
});

test('OV-3669: the font size reader sees the forms that miss the floor', () => {
  const unread = (css) => unreadableFontSizes([['x.css', css]]);
  assert.deepEqual(unread('.text-xs{font-size:0.75rem;line-height:1rem}\n.text-xs { font-size: max(0.75rem, var(--ui-text-floor, 0px)) }'), []);
  assert.deepEqual(unread('.a{font-size:max(0.75rem, var(--ui-text-floor, 0px));font-size:11px}'), ['x.css: .a { font-size: 11px }']);
  assert.deepEqual(unread('.text-\\[80\\%\\]{font-size:80%}'), ['x.css: .text-\\[80\\%\\] { font-size: 80% }']);
  assert.deepEqual(unread('.b{font-size:calc(10px + 1px)} .c{font-size:var(--x)} .d{font-size:smaller} .e{font-size:0.7em}').length, 4);
  assert.deepEqual(unread('.foo{font-size:10px}'), ['x.css: .foo { font-size: 10px }'], 'an @apply of text-[10px] is not floored by the class rule');
  assert.deepEqual(unread('.text-\\[10px\\]{font-size:10px}'), []);
  assert.deepEqual(unread('.f{font:10px sans-serif} .g{font:inherit}'), ['x.css: .f { font: 10px sans-serif }']);
  assert.deepEqual(unread('@media (min-width: 640px){.sm\\:text-xs{font-size:0.75rem}}'), ['x.css: @media (min-width: 640px) .sm\\:text-xs { font-size: 0.75rem }']);
  assert.deepEqual(unread('h1,h2{font-size:inherit} code,kbd{font-size:1em} button,input{font-size:100%} .h{font-size:13px} .i{font-size:1rem}'), []);
  assert.deepEqual(inlineFontSizes('<b style="font-size: 9px"></b> <b :style="{ fontSize: s }"></b> <b :style="{ fontFamily: f }"></b>').length, 2);
  assert.deepEqual(inlineFontSizes("el.style.fontSize = '10px'; el.style.font = x; el.style.setProperty('font-size', '9px'); Object.assign(el.style, { fontSize: '9px' }); if (el.style.fontSize == y) {}").length, 4);
  assert.deepEqual(inlineFontSizes("const label = { fontSize: record.fontSize, font: msg('x') };"), []);
  assert.deepEqual(unreadableFontSizes([['m.js', moduleCss("const css = `.x { font-size: 10px; } .y { font-size: max(10px, var(--ui-text-floor, 0px)); }`;")]]), ['m.js: .css-0 { font-size: 10px }']);
});

// A copy of utils/i18n.js with one more language read right to left, `qaa`
// (a language tag reserved for local use): a test fixture, not a UI language.
const loadWithRightToLeftFixture = async () => {
  const source = readFileSync(join(jsRoot, 'utils/i18n.js'), 'utf8');
  const opening = 'export const UI_LOCALES = Object.freeze([\n';
  assert.equal(source.split(opening).length, 2, 'the fixture inserts its language at the start of UI_LOCALES');
  const directory = makeTempDirSync('i18n-rtl-');
  const path = join(directory, 'i18n.js');
  writeFileSync(path, source.replace(opening, `${opening}  Object.freeze({ tag: 'qaa', name: 'qaa', sentenceSeparator: ' ', textStyle: 'cased', dir: 'rtl', listSeparator: ', ' }),\n`));
  try {
    return await import(pathToFileURL(path).href);
  } finally {
    removeTempDir(directory);
  }
};

// The pseudo right-to-left catalog writes its words in Persian letters, as fa does.
const RIGHT_TO_LEFT_CATALOG = {
  'Rows {from}–{to}': 'ردیف {from} تا {to}',
  'Rows {upper}–{lower}': 'ردیف‌های {upper}–{lower}',
  '{record} {start}–{end}': 'رکورد {record} {start}–{end}',
  '{value} (auto)': '{value} (خودکار)',
  'Circular record {record} {selector}': 'رکورد حلقوی {record} {selector}',
  '{pair}: {text}.': '{pair}: {text}.',
  '{name} copy': '{name} کپی',
  '{nt} skew': 'ترک {nt} skew',
  'Depth series #{series}': 'سری عمق #{series}',
  '{value}% identity': '{value}% همسانی',
  '{completed}/{total} jobs': '{completed}/{total} کار',
  '"{label}" (deleted)': '«{label}» (حذف)',
  'Length {length} bp.': 'طول {length} bp.',
  'Column {column}, line {line}.': 'ستون {column}، خط {line}.',
  'Close the group with {sign}.': 'گروه را با {sign} ببندید.'
};
// ⟨ FSI, ⟦ LRI, ⟪ RLI, ⟩ PDI.
const ISOLATED = (text) => text.replaceAll('⟨', '⁨').replaceAll('⟦', '⁦').replaceAll('⟪', '⁧').replaceAll('⟩', '⁩');

test('in a right-to-left language each left-to-right run with a value is isolated whole; a left-to-right language keeps the bytes', async () => {
  const i18n = await loadWithRightToLeftFixture();
  const { renderErrorText } = await import('../../gbdraw/web/js/utils/error-normalization.js');
  const attributes = new Map();
  const previous = Object.getOwnPropertyDescriptor(globalThis, 'document');
  globalThis.document = { documentElement: { setAttribute: (name, value) => attributes.set(name, value) } };
  const errorParts = [{ text: 'Close the group with {sign}.', params: { sign: ')' } }, { text: 'Column {column}, line {line}.', params: { column: 3, line: { text: '{n}', params: { n: 7 } } } }];
  const shown = () => [
    i18n.t('Rows {from}–{to}', { from: 3, to: 9 }),
    i18n.t('{nt} skew', { nt: 'GC' }),
    i18n.t('Depth series #{series}', { series: 2 }),
    i18n.t('{value}% identity', { value: 80 }),
    i18n.t('{completed}/{total} jobs', { completed: 1, total: 3 }),
    i18n.t('"{label}" (deleted)', { label: 'gene (x)' }),
    i18n.t('Length {length} bp.', { length: '1,234' }),
    i18n.tn(2, '{count} row', '{count} rows'),
    i18n.tx('Linear (size scaling)', '{name} is linear', { name: 'NC_1' }),
    i18n.t('Help: {name}'),
    i18n.textParts('Replaces your {type} default color {color}.', ['color'], { type: 'CDS' }),
    i18n.listText(['GenBank', 'x (y)']),
    i18n.thenArrow(),
    renderErrorText(errorParts, i18n.tm, ' '),
    i18n.t('Rows {upper}–{lower}', { upper: 1, lower: 9 }),
    i18n.t('{record} {start}–{end}', { record: 'NC_1', start: '1', end: '9' }),
    i18n.t('{value} (auto)', { value: '5 px' }),
    i18n.t('Circular record {record} {selector}', { record: 'NC_1', selector: 'نمونه' }),
    i18n.t('{w} × {h}', { w: 10, h: 20 }),
    i18n.t('{a}..{b}', { a: 1, b: 9 }),
    i18n.t("The record's {n} rows", { n: 3 }),
    i18n.t('{nt} skew', { nt: 'ج' }),
    i18n.thenText('#1', '#2'),
    i18n.t('{pair}: {text}.', { pair: i18n.thenText('#1', '#2'), text: 'متن' }),
    i18n.listText([i18n.thenText('#1', '#2'), i18n.thenText('#3', '#4')]),
    i18n.t('{name} copy', { name: 'دایره' }),
    i18n.fillText(i18n.t('{name} copy'), { name: 'دایره' })
  ];
  const english = shown();
  try {
    await i18n.setUiLocale('qaa', async () => ({ default: RIGHT_TO_LEFT_CATALOG }));
    assert.deepEqual(Object.fromEntries(attributes), { lang: 'qaa', dir: 'rtl', 'data-ui-text-style': 'cased' });
    assert.deepEqual(shown(), [
      'ردیف ⟨3⟩ تا ⟨9⟩',
      'ترک ⟦⟨GC⟩ skew⟩',
      'سری عمق ⟦#⟨2⟩⟩',
      '⟦⟨80⟩%⟩ همسانی',
      '⟦⟨1⟩/⟨3⟩⟩ کار',
      '«⟨gene (x)⟩» (حذف)',
      'طول ⟦⟨1,234⟩ bp⟩.',
      '⟦⟨2⟩ rows⟩',
      '⟦⟨NC_1⟩ is linear⟩',
      'Help: {name}',
      [{ text: '⟦Replaces your ⟨CDS⟩ default color⟩ ' }, { slot: 'color' }, { text: '.' }],
      '⟪⟨GenBank⟩ and ⟨x (y)⟩⟩',
      '←',
      // A text of values only ('{n}', '{w} × {h}', '{pair}: {text}.') is one right-to-left isolate (OV-4401).
      'گروه را با ⟨)⟩ ببندید. ستون ⟨3⟩، خط ⟨⟪⟨7⟩⟩⟩.',
      // A range and a value with its unit read left to right; two values a space apart keep the translator's order.
      'ردیف‌های ⟦⟨1⟩–⟨9⟩⟩',
      'رکورد ⟨NC_1⟩ ⟦⟨1⟩–⟨9⟩⟩',
      '⟨5 px⟩ (خودکار)',
      'رکورد حلقوی ⟨NC_1⟩ ⟨نمونه⟩',
      '⟪⟦⟨10⟩ × ⟨20⟩⟩⟩',
      '⟪⟦⟨1⟩..⟨9⟩⟩⟩',
      "⟦The record's ⟨3⟩ rows⟩",
      'ترک ⟦⟨ج⟩ skew⟩',
      // "a, then b" reads right to left also inside a value's isolate and a list item.
      '⟪⟨#1⟩ ← ⟨#2⟩⟩',
      '⟪⟨⟪⟨#1⟩ ← ⟨#2⟩⟩⟩: ⟨متن⟩.⟩',
      '⟪⟨⟪⟨#1⟩ ← ⟨#2⟩⟩⟩ and ⟨⟪⟨#3⟩ ← ⟨#4⟩⟩⟩⟩',
      '⟨دایره⟩ کپی',
      // A stored text (a copied drawing's name) has no isolate.
      'دایره کپی'
    ].map((value) => (Array.isArray(value) ? value.map((part) => (part.text ? { text: ISOLATED(part.text) } : part)) : ISOLATED(value))));
    assert.equal(i18n.t('Rows {from}–{to}', { from: 1200, to: 9 }), ISOLATED('ردیف ⟨1,200⟩ تا ⟨9⟩'), 'a number is numberText text inside its isolate');
    assert.equal(renderErrorText(errorParts), 'Close the group with ). Column 3, line 7.', 'the English text of an error has no isolate');
    await i18n.setUiLocale('en');
    assert.deepEqual(Object.fromEntries(attributes), { lang: 'en', dir: 'ltr', 'data-ui-text-style': 'cased' });
    assert.deepEqual(shown(), english);
    assert.deepEqual(english.slice(0, 9), ['Rows 3–9', 'GC skew', 'Depth series #2', '80% identity', '1/3 jobs', '"gene (x)" (deleted)', 'Length 1,234 bp.', '2 rows', 'NC_1 is linear']);
    assert.deepEqual(english.slice(11), ['GenBank and x (y)', '→', 'Close the group with ). Column 3, line 7.', 'Rows 1–9', 'NC_1 1–9', '5 px (auto)',
      'Circular record NC_1 نمونه', '10 × 20', '1..9', "The record's 3 rows", 'ج skew', '#1 → #2', '#1 → #2: متن.', '#1 → #2 and #3 → #4', 'دایره copy', 'دایره copy']);
  } finally {
    if (previous) Object.defineProperty(globalThis, 'document', previous); else delete globalThis.document;
  }
});

// OV-4401: a translated text with no letter outside its placeholders ('{path} ({names})', '{file}: {message}', ar
// '{first}، {second}') has no direction of its own: each value is an isolate, and an isolate's letters do not count for
// the isolate around it (UAX #9 P2). Nested in another isolate (a list item, a value of another text), the first-strong
// isolate around it then resolves left to right and a right-to-left reader meets the last value first. t() makes such
// a text one right-to-left isolate (RLI ... PDI), the UI's direction, with each value isolated inside it.
test('OV-4401: a right-to-left text of values only is one right-to-left isolate, so it reads right to left nested in another isolate', async () => {
  const i18n = await loadWithRightToLeftFixture();
  const previous = Object.getOwnPropertyDescriptor(globalThis, 'document');
  globalThis.document = { documentElement: { setAttribute: () => {} } };
  const catalog = {
    '{path} ({names})': '{path} ({names})',
    '{first}, {second}': '{first}، {second}',
    'Session file: the field {items} could not be read and was left out.': 'فیلد {items} خوانده نشد.'
  };
  const held = () => i18n.t('{path} ({names})', { path: 'files', names: i18n.listText(['a.gb', 'b.gb']) });
  try {
    await i18n.setUiLocale('qaa', async () => ({ default: catalog }));
    const item = held();
    assert.equal(item, ISOLATED('⟪⟨files⟩ (⟨⟪⟨a.gb⟩ and ⟨b.gb⟩⟩⟩)⟩'));
    // As a list item (listText's item isolate) and as a value of another text (t()'s value isolate).
    assert.equal(i18n.listText([item, 'c.gb']), ISOLATED('⟪⟨⟪⟨files⟩ (⟨⟪⟨a.gb⟩ and ⟨b.gb⟩⟩⟩)⟩⟩ and ⟨c.gb⟩⟩'));
    assert.equal(i18n.t('Session file: the field {items} could not be read and was left out.', { items: item }),
      ISOLATED('فیلد ⟨⟪⟨files⟩ (⟨⟪⟨a.gb⟩ and ⟨b.gb⟩⟩⟩)⟩⟩ خوانده نشد.'));
    assert.equal(i18n.t('{first}, {second}', { first: 'A', second: 'B' }), ISOLATED('⟪⟨A⟩، ⟨B⟩⟩'));
    // A text the shown locale has not translated is shown in its English text, read the same way.
    assert.equal(i18n.tn(2, '{count} · {first}', '{count} · {first}', { first: 'x' }), ISOLATED('⟪⟨2⟩ · ⟨x⟩⟩'));
    // A text with a letter of its own, a text with no value and a stored text keep their bytes.
    assert.equal(i18n.t('{name} copy', { name: 'NC_1' }), ISOLATED('⟦⟨NC_1⟩ copy⟩'));
    assert.equal(i18n.t('{path} ({names})'), '{path} ({names})');
    assert.equal(i18n.fillText(i18n.t('{path} ({names})'), { path: 'files', names: 'a.gb' }), 'files (a.gb)');
    await i18n.setUiLocale('en');
    assert.equal(held(), 'files (a.gb and b.gb)', 'a left-to-right language keeps the bytes');
  } finally {
    if (previous) Object.defineProperty(globalThis, 'document', previous); else delete globalThis.document;
  }
});

test('a locale outside the UI languages is refused', async () => {
  await assert.rejects(setUiLocale('xx', async () => ({ default: {} })), /Unknown UI locale/);
  assert.equal(uiLocale.value, SOURCE_LOCALE);
});

test('two sentences are joined with a space in English, the other Latin-script languages, Arabic, Persian, Thai and Korean and with nothing in Japanese and Chinese', async () => {
  assert.equal(sentenceSeparator(), ' ');
  assert.equal(joinSentences('Exported a.svg.', 'Find it in your browser\'s downloads.'), 'Exported a.svg. Find it in your browser\'s downloads.');
  try {
    for (const tag of ['id', 'de', 'es', 'fr', 'it', 'pl', 'pt', 'vi', 'tr', 'ru', 'uk', 'ar', 'fa', 'th', 'ko']) {
      await setUiLocale(tag, async () => ({ default: {} }));
      assert.equal(sentenceSeparator(), ' ', tag);
      assert.equal(joinSentences('A.', 'B.'), 'A. B.', tag);
    }
    for (const tag of ['ja', 'zh-Hans', 'zh-Hant']) {
      await setUiLocale(tag, async () => ({ default: {} }));
      assert.equal(sentenceSeparator(), '', tag);
      assert.equal(joinSentences('保存しました。', 'ダウンロードを確認してください。'), '保存しました。ダウンロードを確認してください。', tag);
    }
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

// OV-2782: a sentence set inside a template that ends it loses its own full stop first.
test('OV-2782: a sentence body drops one final full stop of any UI script and keeps every other end', () => {
  assert.deepEqual(['Done.', '完了しました。', 'Готово.', 'Wait...', 'Done', 'Done?', 'Done!', 'Loading…', 'เสร็จแล้ว', '。', '']
    .map(sentenceBody), ['Done', '完了しました', 'Готово', 'Wait..', 'Done', 'Done?', 'Done!', 'Loading…', 'เสร็จแล้ว', '', '']);
});

test('a list keeps today\'s English and uses the locale\'s list pattern in every other locale', async () => {
  assert.equal(listText([]), '');
  assert.equal(listText(['A']), 'A');
  assert.equal(listText(['A', 'B']), 'A and B');
  assert.equal(listText(['A', 'B', 'C']), 'A, B, and C');
  assert.equal(listText(['A', 'B', 'C', '2 more']), 'A, B, C, and 2 more');
  try {
    for (const tag of CATALOG_LOCALES) {
      await setUiLocale(tag, async () => ({ default: {} }));
      const expected = new Intl.ListFormat(tag, { type: 'conjunction' });
      if (UI_LOCALES.find((row) => row.tag === tag)?.dir === 'rtl') {
        // A right-to-left language isolates the list whole and each item in it; without the isolates and the
        // direction marks the text is the locale's own pattern, with the Arabic و set apart before a Latin item.
        const plain = (items) => listText(items).replace(/[\u2066-\u2069]/g, '');
        const pattern = (items) => expected.format(items).replace(/[\u061C\u200E\u200F]/g, '').replace(/ و(?=[A-Z])/g, ' و ');
        assert.equal(listText(['A']), ISOLATED('⟪⟨A⟩⟩'), tag);
        assert.equal(listText([]), '', tag);
        assert.equal(plain(['A', 'B']), pattern(['A', 'B']), tag);
        assert.equal(plain(['A', 'B', 'C']), pattern(['A', 'B', 'C']), tag);
        continue;
      }
      assert.equal(listText(['A']), 'A', tag);
      assert.equal(listText(['A', 'B']), expected.format(['A', 'B']), tag);
      assert.equal(listText(['A', 'B', 'C']), expected.format(['A', 'B', 'C']), tag);
      assert.doesNotMatch(listText(['A', 'B', 'C']), /\band\b/, tag);
    }
    // Thai separates the items with spaces and no comma, and writes และ against the last one (STYLE 11.3).
    for (const [tag, two, three] of [['id', 'A dan B', 'A, B, dan C'], ['vi', 'A và B', 'A, B và C'], ['th', 'AและB', 'A B และC']]) {
      await setUiLocale(tag, async () => ({ default: {} }));
      assert.deepEqual([listText(['A', 'B']), listText(['A', 'B', 'C'])], [two, three], tag);
    }
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

// I18N_STYLE 21.4: Arabic writes the conjunction و apart, with a space, before an item that begins with a digit or a Latin
// letter (و GenBank, و 5) and against an item that begins with an Arabic letter (وملف); Intl.ListFormat glues it to every
// item. Persian writes و apart before every item, as its pattern does.
test('an Arabic list sets و apart before an item that does not begin with an Arabic letter; Persian keeps its pattern', async () => {
  try {
    await setUiLocale('ar', async () => ({ default: {} }));
    assert.equal(listText(['ملف', 'سجل']), ISOLATED('⟪⟨ملف⟩ و⟨سجل⟩⟩'));
    assert.equal(listText(['ملف', 'GenBank']), ISOLATED('⟪⟨ملف⟩ و ⟨GenBank⟩⟩'));
    assert.equal(listText(['NC_1', '5 ملفات', 'سجل', 'gene (x)']), ISOLATED('⟪⟨NC_1⟩ و ⟨5 ملفات⟩ و⟨سجل⟩ و ⟨gene (x)⟩⟩'));
    // An item that begins with an isolate is read from its first letter: `#1 ← #2` begins with #.
    assert.equal(listText(['سجل', thenText('#1', '#2')]), ISOLATED('⟪⟨سجل⟩ و ⟨⟪⟨#1⟩ ← ⟨#2⟩⟩⟩⟩'));
    assert.equal(listText(['سجل', '⁨ملف⁩']), ISOLATED('⟪⟨سجل⟩ و⟨⟨ملف⟩⟩⟩'));
    await setUiLocale('fa', async () => ({ default: {} }));
    assert.equal(listText(['فایل', 'رکورد']), ISOLATED('⟪⟨فایل⟩ و ⟨رکورد⟩⟩'));
    assert.equal(listText(['فایل', 'GenBank', 'رکورد']), ISOLATED('⟪⟨فایل⟩، ⟨GenBank⟩، و ⟨رکورد⟩⟩'));
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

// Shown items one after the other with no conjunction (record ids, gene names, file names): each UI language's
// separator (`listSeparator`); a left-to-right language keeps the bytes of `join(', ')`, Persian and Arabic write ،
// with each item isolated and the list read right to left.
test('a list of items without a conjunction takes the separator of the UI language', async () => {
  assert.deepEqual(UI_LOCALES.filter(({ listSeparator }) => listSeparator !== ', ').map(({ tag, listSeparator }) => [tag, listSeparator]),
    [['ar', '، '], ['fa', '، ']]);
  for (const items of [[], ['NC_000913'], ['NC_000913', 'NC_002695'], ['contig start', 'contig end', 'x']]) {
    assert.equal(itemListText(items), items.join(', '), JSON.stringify(items));
  }
  try {
    for (const { tag, dir } of UI_LOCALES) {
      await setUiLocale(tag, async () => ({ default: {} }));
      const shown = itemListText(['NC_1', 'gene (x)', 'شروع کانتیگ']);
      if (dir === 'rtl') {
        assert.equal(shown, ISOLATED('⟪⟨NC_1⟩، ⟨gene (x)⟩، ⟨شروع کانتیگ⟩⟩'), tag);
        assert.equal(itemListText([]), '', tag);
        assert.equal(itemListText(['NC_1']), ISOLATED('⟪⟨NC_1⟩⟩'), tag);
      } else {
        assert.equal(shown, 'NC_1, gene (x), شروع کانتیگ', tag);
      }
    }
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

// A track slot's Marks row and the accessible name of each checkbox name a mark by its UI word (annotationMarkName in
// services/track-slot-display.js), never by its identifier (line, bracket, band, highlight) inside a translated sentence.
test('a mark is named by its UI word in the Marks row and inside its checkbox sentence', async () => {
  const { ANNOTATION_MARKS, annotationMarkName } = await import('../../gbdraw/web/js/services/track-slot-display.js');
  assert.deepEqual(ANNOTATION_MARKS.map(annotationMarkName), ['Line', 'Bracket', 'Band', 'Highlight']);
  const html = compiledHtml(readFileSync(join(webRoot, 'index.html'), 'utf8'));
  for (const side of ['Linear', 'Circular']) {
    const row = html.slice(html.indexOf(`t('${side} track slot {id} mark {mark}'`) - 400, html.indexOf(`t('${side} track slot {id} mark {mark}'`) + 400);
    assert.match(row, new RegExp(`t\\('${side} track slot \\{id\\} mark \\{mark\\}', \\{ id: entry\\.slot\\.id, mark: annotationMarkName\\(mark\\) \\}\\)`), side);
    assert.match(row, /\{\{ annotationMarkName\(mark\) \}\}/, side);
  }
  try {
    await setUiLocale('fa', async () => ({ default: { [`annotation mark${CONTEXT_SEPARATOR}Band`]: 'نوار', Line: 'خط' } }));
    assert.deepEqual(ANNOTATION_MARKS.map(annotationMarkName), ['خط', 'Bracket', 'نوار', 'Highlight']);
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

// The marks are Python's Literal, carried by the generated request description: the Marks row, the Mark menu, the
// table import and the slot validator read that one list, so a mark Python adds reaches each of them with no hand edit.
test('the annotation marks are the generated request values, and no Web source keeps a copy of them', async () => {
  const { ANNOTATION_MARKS, annotationMarkChoice, isAnnotationMark } = await import('../../gbdraw/web/js/services/track-slot-display.js');
  const { CANONICAL_REQUEST_DESCRIPTION } = await import('../../gbdraw/web/js/contracts/request-shape.generated.js');
  const generated = CANONICAL_REQUEST_DESCRIPTION.types.CanonicalRegionAnnotation.fields.mark.values;
  assert.equal(ANNOTATION_MARKS, generated, 'the very list the generator writes');
  assert.ok(generated.every(isAnnotationMark) && !isAnnotationMark('arrow'));
  assert.deepEqual(ANNOTATION_MARKS.map(annotationMarkChoice), ['Line', 'Bracket', 'Band (annotation lane)', 'Highlight (behind features)']);
  const html = compiledHtml(readFileSync(join(webRoot, 'index.html'), 'utf8'));
  assert.match(html, /<option v-for="mark in annotationTrackMarkOptions" :key="mark" :value="mark">\{\{ annotationMarkChoice\(mark\) \}\}<\/option>/);
  const copies = [];
  for (const path of sourceFiles().filter((file) => !file.includes(`${sep}contracts${sep}`))) {
    const { text } = readSource(path);
    // A mark list written out: two or more mark identifiers as neighbouring literals, or an <option> per mark.
    if (/(['"])(?:line|bracket|band|highlight)\1\s*,\s*(['"])(?:line|bracket|band|highlight)\2/.test(text)
      || /<option value="(?:line|bracket|band|highlight)"/.test(text)) copies.push(webPath(path));
  }
  assert.deepEqual(copies, []);
});

test('the shown locale sets the page language, direction and text style, and only a switch that applies does', async () => {
  assert.deepEqual(UI_LOCALES.filter(({ dir }) => dir !== 'ltr').map(({ tag }) => tag), ['ar', 'fa'], 'Arabic and Persian read right to left, every other UI language left to right');
  const root = { lang: 'en', dir: 'ltr', textStyle: 'cased', setAttribute(name, value) { this[{ lang: 'lang', dir: 'dir', 'data-ui-text-style': 'textStyle' }[name]] = value; } };
  const previous = globalThis.document;
  globalThis.document = { documentElement: root };
  try {
    await setUiLocale('zh-Hant', async () => ({ default: {} }));
    assert.deepEqual([root.lang, root.dir, root.textStyle], ['zh-Hant', 'ltr', 'no-caps']);
    await setUiLocale('th', async () => ({ default: {} }));
    assert.deepEqual([root.lang, root.dir, root.textStyle], ['th', 'ltr', 'tall-marks']);
    await setUiLocale('ar', async () => ({ default: {} }));
    assert.deepEqual([root.lang, root.dir, root.textStyle], ['ar', 'rtl', 'tall-marks']);
    await setUiLocale('fa', async () => ({ default: {} }));
    assert.deepEqual([root.lang, root.dir, root.textStyle], ['fa', 'rtl', 'tall-marks']);
    await setUiLocale('zh-Hant', async () => ({ default: {} }));
    await assert.rejects(setUiLocale('ja', async () => { throw new Error('offline'); }), /offline/);
    assert.deepEqual([root.lang, root.dir, root.textStyle], ['zh-Hant', 'ltr', 'no-caps'], 'a catalog that fails to load changes nothing');
    assert.equal(uiLocale.value, 'zh-Hant');
    await setUiLocale(SOURCE_LOCALE);
    assert.deepEqual([root.lang, root.dir, root.textStyle], ['en', 'ltr', 'cased']);
  } finally {
    await setUiLocale(SOURCE_LOCALE);
    globalThis.document = previous;
  }
});

test('the shown locale\'s plural rules pick the form, and the English text of that form is the key', async () => {
  const catalog = Object.freeze({ '{count} row': 'one:{count}', '{count} rows': 'other:{count}' });
  const forms = (counts) => counts.map((count) => tn(count, '{count} row', '{count} rows'));
  assert.deepEqual(forms([0, 1, 2]), ['0 rows', '1 row', '2 rows'], 'English is unchanged');
  try {
    for (const [tag, expected] of [
      // fr and pt take `one` for 0 too; es only for 1.
      ['fr', ['one:0', 'one:1', 'other:2', 'other:1,000,000']],
      ['pt', ['one:0', 'one:1', 'other:2', 'other:1,000,000']],
      // es and fr select `many` for 1000000, which takes `other`.
      ['es', ['other:0', 'one:1', 'other:2', 'other:1,000,000']],
      // de and tr take `one` for 1 only; it selects `many` for 1000000, pl, ru and uk `few` for 2 and `many` for 0
      // and 1000000, and a string value shows its `other` text for those.
      ['de', ['other:0', 'one:1', 'other:2', 'other:1,000,000']],
      ['it', ['other:0', 'one:1', 'other:2', 'other:1,000,000']],
      ['pl', ['other:0', 'one:1', 'other:2', 'other:1,000,000']],
      ['tr', ['other:0', 'one:1', 'other:2', 'other:1,000,000']],
      ['ru', ['other:0', 'one:1', 'other:2', 'other:1,000,000']],
      ['uk', ['other:0', 'one:1', 'other:2', 'other:1,000,000']],
      // fa takes `one` for 0 too; ar has its own `zero` and `two`, which take `other`.
      // A right-to-left language isolates each text whole, and the count in it.
      ['fa', ['⟦one:⟨0⟩⟩', '⟦one:⟨1⟩⟩', '⟦other:⟨2⟩⟩', '⟦other:⟨1,000,000⟩⟩'].map(ISOLATED)],
      ['ar', ['⟦other:⟨0⟩⟩', '⟦one:⟨1⟩⟩', '⟦other:⟨2⟩⟩', '⟦other:⟨1,000,000⟩⟩'].map(ISOLATED)],
      ['ja', ['other:0', 'other:1', 'other:2', 'other:1,000,000']],
      ['zh-Hans', ['other:0', 'other:1', 'other:2', 'other:1,000,000']],
      ['zh-Hant', ['other:0', 'other:1', 'other:2', 'other:1,000,000']],
      ['ko', ['other:0', 'other:1', 'other:2', 'other:1,000,000']],
      // Indonesian, Vietnamese and Thai have no plural forms; their `one` rows repeat the `other` text.
      ['id', ['other:0', 'other:1', 'other:2', 'other:1,000,000']],
      ['vi', ['other:0', 'other:1', 'other:2', 'other:1,000,000']],
      ['th', ['other:0', 'other:1', 'other:2', 'other:1,000,000']]
    ]) {
      await setUiLocale(tag, async () => ({ default: catalog }));
      assert.deepEqual(forms([0, 1, 2, 1000000]), expected, tag);
    }
    // A missing translation shows the form English picks.
    await setUiLocale('fr', async () => ({ default: { '{count} rows': 'other:{count}' } }));
    assert.deepEqual(forms([0, 1, 2]), ['0 rows', '1 row', 'other:2']);
    // With an object on the `other` form, the `one` form is the text for exactly 1 and every other count takes the
    // object's text of its category, else its `other`: fr selects `one` for 0 and `many` for 1000000.
    await setUiLocale('fr', async () => ({ default: { '{count} row': 'one:{count}', '{count} rows': { many: 'many:{count}', other: 'other:{count}' } } }));
    assert.deepEqual(forms([0, 1, 2, 1000000]), ['other:0', 'one:1', 'other:2', 'many:1,000,000']);
    await setUiLocale(SOURCE_LOCALE);
    assert.deepEqual(forms([0, 1]), ['0 rows', '1 row'], 'English again after a switch back');
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

test('a language with few and many forms: the `one` form is the text for exactly 1, the object on the `other` form gives every other count', () => {
  // Russian (Intl.PluralRules('ru')): one for 1, 21 and 31, few for 2-4 and 22, many for 0, 5, 11 and 25. A `one`
  // text without {count} ("From this color rule:") must not show for 21, so 21 takes the object's `one`.
  const russian = new Intl.PluralRules('ru');
  const catalog = Object.freeze({
    '{count} row': 'exactly-one:{count}',
    '{count} rows': Object.freeze({ one: 'one:{count}', few: 'few:{count}', many: 'many:{count}', other: 'other:{count}' })
  });
  const shown = (entries, counts) => counts.map((count) => pluralTranslation(russian, entries, count, '{count} row', '{count} rows'));
  assert.deepEqual(shown(catalog, [1, 21, 31, 2, 3, 4, 22, 0, 5, 11, 25]), [
    'exactly-one:{count}', 'one:{count}', 'one:{count}', 'few:{count}', 'few:{count}', 'few:{count}', 'few:{count}',
    'many:{count}', 'many:{count}', 'many:{count}', 'many:{count}'
  ]);
  assert.equal(pluralTranslation(russian, catalog, 1.5, '{count} row', '{count} rows'), 'other:{count}', 'a fraction takes `other`');
  assert.deepEqual(shown({ '{count} row': 'exactly-one', '{count} rows': { few: 'few', many: 'many', other: 'other' } }, [1, 21, 2]),
    ['exactly-one', 'other', 'few'], 'a category the object leaves out takes `other`; the `one` form shows only for 1');
  assert.deepEqual(shown({ '{count} rows': { one: 'one', other: 'other' } }, [1, 21]), [null, 'one'], 'a missing `one` form leaves 1 to the English');
  // String values keep the category rule: the `one` form for every count the rules call `one`.
  assert.deepEqual(shown({ '{count} row': 'one:{count}', '{count} rows': 'rows:{count}' }, [1, 21, 2, 5]), ['one:{count}', 'one:{count}', 'rows:{count}', 'rows:{count}']);
  assert.deepEqual(shown({ '{count} rows': 'rows:{count}' }, [1, 2, 5]), [null, 'rows:{count}', 'rows:{count}'],
    'a string value shows for few and many; a missing key is null, and tn() shows the English');
});

// The plural forms a catalog must give the `other` form of a tn() pair. A
// string value shows the `one` text for every count the locale's rule calls
// `one` and the `other` text for every other count; plural forms (an object)
// give each category its text for every count but exactly 1.
// - PLURAL_FORMS_NEEDED: the categories, besides `other`, of each locale whose
//   object holds them for every pair.
// - `many` in es, fr, it and pt (exact multiples of a million) shows the
//   `other` text: Owner decision of 2026-11-08.
// - A pair whose English `one` text has no {count} is a sentence about exactly
//   one; where the locale's rule calls another count `one` (0 and fractions in
//   fr and pt), the value is an object, so that count shows a plural text
//   (OV-2779).
const PLURAL_FORMS_NEEDED = Object.freeze({ ar: ['zero', 'two', 'few', 'many'], pl: ['few', 'many'], ru: ['one', 'few', 'many'], uk: ['one', 'few', 'many'] });
const MANY_SHOWS_OTHER = Object.freeze(['es', 'fr', 'it', 'pt']);
// Counts other than exactly 1 that reach every category of the UI languages' rules.
const PLURAL_SAMPLE = [0, 0.5, 1.5, ...Array.from({ length: 119 }, (_, index) => index + 2), 1000, 1000000, 1000001, 2000000];
const otherThanOneCategories = (locale) => {
  const rules = new Intl.PluralRules(locale);
  return new Set(PLURAL_SAMPLE.map((count) => rules.select(count)));
};

/**
 * The plural-form problems of one locale's catalog for the tn() pairs of the sources.
 * @param {string} locale
 * @param {Iterable<{ one: string, other: string }>} pairs
 * @param {Readonly<Record<string, unknown>>} catalog
 * @returns {string[]}
 */
const pluralFormProblems = (locale, pairs, catalog) => {
  const needed = PLURAL_FORMS_NEEDED[locale] ?? [];
  const categories = new Set(new Intl.PluralRules(locale).resolvedOptions().pluralCategories);
  const oneBeyondOne = otherThanOneCategories(locale).has('one');
  return [...pairs].flatMap(({ one, other }) => {
    if (!Object.hasOwn(catalog, other)) return [];
    const value = catalog[other];
    const countless = oneBeyondOne && !one.includes('{count}');
    if (typeof value !== 'object' || value === null) {
      if (needed.length) return [`${JSON.stringify(other)}: ${locale} needs plural forms ${[...needed, 'other'].join(', ')}`];
      return countless ? [`${JSON.stringify(other)}: ${locale} calls 0 or a fraction \`one\` and the \`one\` text has no {count}; give plural forms`] : [];
    }
    const missing = needed.filter((category) => !Object.hasOwn(value, category));
    const foreign = Object.keys(value).filter((category) => !categories.has(category));
    return [
      ...(missing.length ? [`${JSON.stringify(other)}: ${locale} plural forms lack ${missing.join(', ')}`] : []),
      ...(foreign.length ? [`${JSON.stringify(other)}: ${foreign.join(', ')} are not plural categories of ${locale}`] : [])
    ];
  });
};

test('plural form check: a locale needs the forms its rule selects for counts other than 1, each pair whose `one` has no {count} needs an object where 0 is `one`', () => {
  const pairs = [{ one: '{count} row', other: '{count} rows' }, { one: 'one more', other: '{count} more' }];
  assert.deepEqual(pluralFormProblems('de', pairs, { '{count} rows': 'x', '{count} more': 'y' }), []);
  assert.deepEqual(pluralFormProblems('fr', pairs, { '{count} rows': 'x', '{count} more': 'y' }),
    ['"{count} more": fr calls 0 or a fraction `one` and the `one` text has no {count}; give plural forms']);
  assert.deepEqual(pluralFormProblems('fr', pairs, { '{count} rows': 'x', '{count} more': { other: 'y' } }), []);
  assert.deepEqual(pluralFormProblems('pl', pairs, { '{count} rows': 'x', '{count} more': { other: 'y' } }), [
    '"{count} rows": pl needs plural forms few, many, other',
    '"{count} more": pl plural forms lack few, many'
  ]);
  assert.deepEqual(pluralFormProblems('ru', pairs, { '{count} rows': { one: 'a', few: 'b', many: 'c', other: 'd' }, '{count} more': { few: 'b', other: 'd', two: 'e' } }), [
    '"{count} more": ru plural forms lack one, many',
    '"{count} more": two are not plural categories of ru'
  ]);
  assert.deepEqual(pluralFormProblems('ja', pairs, {}), [], 'an empty catalog passes');
});

test('every locale\'s plural rule is covered by the plural form table, and every catalog gives the forms its locale needs', async () => {
  for (const locale of CATALOG_LOCALES) {
    const uncovered = [...otherThanOneCategories(locale)].filter((category) => category !== 'other' && category !== 'one'
      && !(PLURAL_FORMS_NEEDED[locale] ?? []).includes(category) && !(category === 'many' && MANY_SHOWS_OTHER.includes(locale)));
    assert.deepEqual(uncovered, [], `${locale}: add its categories to PLURAL_FORMS_NEEDED`);
  }
  const pairs = new Map(sourceCalls().filter((call) => call.plural).map(({ plural }) => [plural.other, plural]));
  for (const locale of CATALOG_LOCALES) {
    const { default: catalog } = await import(pathToFileURL(join(CATALOG_ROOT, `${locale}.js`)).href);
    assert.deepEqual(pluralFormProblems(locale, pairs.values(), catalog), [], locale);
  }
});

test('every `one` text of a tn() call is a catalog key', () => {
  const keys = new Set(sourceCalls().map((call) => call.key));
  for (const key of ['{count} color rule', 'The chosen feature already points left.', '({count} record)']) assert.ok(keys.has(key), key);
});

// OV-1415, I18N_STYLE 1.3: a declined label table names what changed inside one whole sentence, never a phrase key
// inserted into another key.
test('OV-1415: the sentences that decline a table for changed rule inputs are whole keys', async () => {
  const keys = new Set(sourceCalls().map((call) => call.key));
  assert.ok(keys.has("Not applied: colors, color rules, the Legend, or the diagram's inputs changed while the table loaded. Load the table again."));
  assert.ok(!keys.has("colors, color rules, the Legend, or the diagram's inputs"), 'no phrase key to insert');
  assert.ok(!keys.has('Not applied: {inputs} changed while the table loaded. Load the table again.'));
  assert.equal(Object.hasOwn(await import('../../gbdraw/web/js/utils/error-normalization.js'), 'RULE_INPUT_CHANGE_WORDS'), false);
});

// "a, then b" between two values is written by code (thenText in utils/i18n.js), which points the arrow along the
// reading order and isolates both sides; a key that writes → between two placeholders would point backwards in a
// right-to-left language.
test('no English key writes an arrow between two inserted values', async () => {
  const { keys } = await sourceKeys();
  assert.deepEqual([...keys.keys()].filter((key) => /\}\s*[→←]\s*\{/.test(key)), []);
});

test('a path of several steps reads along the reading order, each step isolated in a right-to-left language', async () => {
  assert.equal(thenText('5,000', '9,000', '1', '200'), '5,000 → 9,000 → 1 → 200');
  try {
    await setUiLocale('fa', async () => ({ default: {} }));
    assert.equal(thenText('5,000', '9,000', '1', '200'), ISOLATED('⟪⟨5,000⟩ ← ⟨9,000⟩ ← ⟨1⟩ ← ⟨200⟩⟩'));
    assert.equal(t('{path}: {length} bp across the origin.', { path: thenText('9', '10', '1', '2'), length: '4' }),
      ISOLATED('⟨⟪⟨9⟩ ← ⟨10⟩ ← ⟨1⟩ ← ⟨2⟩⟩⟩: ⟦⟨4⟩ bp across the origin⟩.'));
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

// I18N_STYLE 1.3: a group label, option or status tag reads whole; no key is completed by the text after it.
test('the fragment keys of the hit chips and the slot options summary are gone', () => {
  const keys = new Set(sourceCalls().map((call) => call.key));
  for (const fragment of ['Show the hits of', '· gaps set', '· custom colors']) assert.ok(!keys.has(fragment), fragment);
  for (const whole of ['Query whose hits are shown', 'custom gaps', 'custom colors']) assert.ok(keys.has(whole), whole);
});

// OV-1690: the record list status is one key, so a locale writes its own
// separator; its timing is the clock of the Input Genomes row (PD-OI-037 rev 3),
// not a sentence joined to it.
test('OV-1690: the record list status is one key, followed by the timing clock', () => {
  const html = readFileSync(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  const start = html.indexOf('<p id="record-list-description"');
  const block = html.slice(start, html.indexOf('</p>', start));
  assert.match(block, /<i18n-text :text="t\('\{file\} · \{records\}'\)">/);
  assert.match(block, /<\/i18n-text> <span data-setting="inputs"><setting-note setting="inputs"><\/setting-note><\/span>/);
  assert.doesNotMatch(block, /<\/span>\.|<\/strong>:|settingApplicationSentence/);
});

// A literal with words as a branch of a shown expression is English in every
// locale: `{{ on ? 'reverse' : 'forward' }}`. A literal inside a call
// (`t('…')`, `settingApplicationText(on ? 'live' : 'generate')`) and the right
// side of a comparison are not branches.
/**
 * The word literals an expression can show: its whole value, or a branch of its
 * outermost conditional.
 * @param {string} expression
 * @returns {string[]}
 */
const bareEnglishBranches = (expression) => {
  /** @type {string[]} */
  const found = [];
  let depth = 0;
  let afterBranch = true;
  for (let at = 0; at < expression.length; at += 1) {
    const char = expression[at];
    if (char === '\'' || char === '"' || char === '`') {
      let end = at + 1;
      while (end < expression.length && expression[end] !== char) end += expression[end] === '\\' ? 2 : 1;
      const literal = expression.slice(at, end + 1);
      if (depth === 0 && afterBranch && /[A-Za-z]/.test(literal.replace(/\$\{[^}]*\}/g, ''))) found.push(literal);
      afterBranch = false;
      at = end;
    } else if (/\s/.test(char)) {
      continue;
    } else {
      if ('([{'.includes(char)) depth += 1;
      if (')]}'.includes(char)) depth -= 1;
      afterBranch = depth === 0 && (char === ':' || (char === '?' && expression[at + 1] !== '.' && expression[at + 1] !== '?' && expression[at - 1] !== '?'));
    }
  }
  return found;
};
const SHOWN_BINDING = /\s:(aria-label|title|placeholder|label|alt|data-input-aria-label)="([^"]*)"/g;

test('the bare English branch check finds a literal branch and leaves calls and comparisons alone', () => {
  assert.deepEqual(bareEnglishBranches("on ? 'reverse' : 'forward'"), ["'reverse'", "'forward'"]);
  assert.deepEqual(bareEnglishBranches("a ? t('A') : b === 'ready' ? t('B') : 'Align…'"), ["'Align…'"]);
  assert.deepEqual(bareEnglishBranches('`Depth TSV for sequence ${index + 1}`'), ['`Depth TSV for sequence ${index + 1}`']);
  assert.deepEqual(bareEnglishBranches("label(on ? 'live' : 'generate')"), []);
  assert.deepEqual(bareEnglishBranches("a ? t('A') : t('B')"), []);
  assert.deepEqual(bareEnglishBranches("index ? ', ' : ''"), []);
  assert.deepEqual(bareEnglishBranches('unit ? ` ${unit}` : \'\''), []);
  assert.deepEqual(bareEnglishBranches("a?.b ?? c"), []);
});

test('no mustache or shown attribute of index.html has a bare English literal as a branch', () => {
  const html = readFileSync(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  const lineOf = (/** @type {number} */ index) => html.slice(0, index).split('\n').length;
  const found = [
    ...[...html.matchAll(/\{\{([\s\S]*?)\}\}/g)].map((match) => [match.index, match[1]]),
    ...[...html.matchAll(SHOWN_BINDING)].map((match) => [match.index, match[2]])
  ].flatMap(([index, expression]) => bareEnglishBranches(String(expression)).map((literal) => `index.html:${lineOf(Number(index))}: ${literal}`));
  assert.deepEqual(found, []);
});

test('the record row names the topology its file declares through one key per value', () => {
  assert.deepEqual(['circular', 'linear', 'unknown', undefined].map(detectedTopologyNote),
    ['(file: circular)', '(file: linear)', '(file: topology unknown)', '(file: topology unknown)']);
});

// A "Choose" sentence names the options as their controls show them: a label of
// the page, or of the two option tables the page lists (comparison-ui, pairwise-match-popup).
test('each name in a Choose sentence of an error is a control label', () => {
  const read = (path) => readFileSync(new URL(`../../gbdraw/web/${path}`, import.meta.url), 'utf8');
  const labels = [read('index.html'), read('js/app/comparison-ui.js'), read('js/services/pairwise-match-popup.js')].join('\n');
  const sentences = [...read('js/utils/error-normalization.js').matchAll(/: '(Choose [A-Z][^']*)\.'/g)].map((match) => match[1])
    .filter((sentence) => !sentence.includes(' for '));
  assert.ok(sentences.length >= 11, String(sentences.length));
  const isLabel = (name) => labels.includes(`'${name}')`) || labels.includes(`>${name}</option>`);
  const missing = sentences.flatMap((sentence) => sentence.slice('Choose '.length).split(/, or |, | or /)
    .filter((name) => !isLabel(name)).map((name) => `${sentence}: ${name}`));
  assert.deepEqual(missing, []);
});

// Python's color modes reach the shared table through the generator, so a new mode fails here.
test('the Collinear color mode table lists the modes Python writes', () => {
  assert.deepEqual(Object.keys(COLLINEAR_COLOR_MODE_TEXT), [...COLLINEARITY_COLOR_MODES]);
  const page = readFileSync(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  assert.match(page, /v-for="\[value, label\] in collinearColorModeOptions"/);
  assert.doesNotMatch(page, /<option value="orientation_identity">/);
});

// The copied summary uses the keys of the popup that shows it.
test('the copied Collinear block summary holds no English of its own', () => {
  const source = readFileSync(new URL('../../gbdraw/web/js/services/pairwise-match-popup.js', import.meta.url), 'utf8');
  assert.doesNotMatch(source, /summaryText: `Collinear block:/);
});

// The sentences of the Source recipe name no mode: the recipe is of one diagram.
test('the record topology a file declares and the option values of an error are whole keys', async () => {
  const keys = [...(await sourceKeys()).keys.keys()];
  for (const key of [
    '(file: circular)', '(file: linear)', '(file: topology unknown)',
    'Choose Error on overflow, Compress, or Clip.', 'Choose Foreground or Underlay.', 'Choose Auto (Default), Linear, or Equal.',
    'Choose Above, Features on axis, or Below.', 'Choose Auto or Above Feature.',
    'Choose Pairwise matches, Similarity groups, or Collinear blocks.', 'Choose Adjacent pairs or All records.',
    'Choose Auto, CDS, or Locus.', 'Choose All hits or Reciprocal best hits.', 'Choose Strand or Gene order.',
    'Choose Average identity, Orientation, or Orientation + identity.',
    'Numeric series {series} for file {file}', 'Numeric series {series} for sequence {sequence}',
    'BLAST TSV for #{from} to #{to}',
    'vs {record}', 'Not moved: {reason}', 'Not moved', 'Session file: {path} could not be read and is left out.',
    'record direction\u0004forward', 'record direction\u0004reverse', 'collinearity block kind\u0004syntenic'
  ]) assert.ok(keys.includes(key), key);
  const stale = [
    /^Choose error, compress/, /^Choose foreground or/, /^Choose auto,/, /^Choose above, middle/, /^Choose auto or above_feature/,
    /^Choose pairwise,/, /^Choose adjacent or all/, /^Choose all or rbh/, /^Choose strand or order/, /^Choose average_identity/,
    /^vs$/, /^Not moved \(/, /^skipped$/, /\{name\} \(\{path\}\)/,
    // OV-4224: a fragment in place of the file names, and a "more" pair of its own beside the shared one.
    /^generated helper files$/, /^\{names\}, and /,
    // OV-4222: a field's name that does not hold the label it shows; OV-4223: a next step that names only a set.
    /^Track \{id\} (minimum|maximum) feature length$/, /^Track \{id\} (window|step)$/, /^Turn off One circle to add a set\.$/
  ];
  assert.deepEqual(keys.filter((key) => stale.some((pattern) => pattern.test(key))), []);
});

// A sentence reads whole in each case: no fragment takes its place, and a count is a tn() pair.
test('sentences with a count or a qualifier are whole keys, and none is built from a translated fragment', async () => {
  const { keys } = await sourceKeys();
  const pairOf = (key) => keys.get(key)?.plural;
  for (const [one, other] of [
    ['The label reading "{text}"', 'All {count} labels reading "{text}"'],
    ['The "{name}" feature', 'All {count} "{name}" features'],
    ['one more', '{count} more'],
    ['and one more', 'and {count} more'],
    ['Running LOSAT: {completed}/{total} search complete', 'Running LOSAT: {completed}/{total} searches complete'],
    ['Running {program} comparisons for the circular diagram: {completed}/{total} job complete', 'Running {program} comparisons for the circular diagram: {completed}/{total} jobs complete'],
    ['Importing it removes the annotation set.', 'Importing it removes the {count} annotation sets.'],
    ['The chosen feature already points left.', 'The {count} chosen features already point left.'],
    ['The chosen feature already points right.', 'The {count} chosen features already point right.'],
    ['Reverses {records} so the chosen feature points left.', 'Reverses {records} so the {count} chosen features point left.'],
    ['Reverses {records} so the chosen feature points right.', 'Reverses {records} so the {count} chosen features point right.']
  ]) assert.deepEqual(pairOf(other), { one, other }, other);
  for (const key of [
    'The Source recipe references a browser-generated file: {files}. Use "Download reproducibility files" to save it next to the uploaded inputs before running the command in a terminal.',
    'The Source recipe references browser-generated files: {files}. Use "Download reproducibility files" to save them next to the uploaded inputs before running the command in a terminal.',
    'Exact replay references {files}, which is included in "Download reproducibility files".',
    'Exact replay references {files}, which are included in "Download reproducibility files".',
    'Your files never leave this device',
    'All features that share one of these',
    'Room kept toward the center for the inside tracks: {px} px.',
    'Room kept toward the center for the inside tracks (among them GC content, GC skew, and the scale): {px} px.',
    'number of groups in a block\u0004Similarity groups'
  ]) assert.ok(keys.has(key), key);
  for (const key of [
    '{first} and {second}', 'the scale', 'a qualifier', 'entirely in your browser', 'This tool runs {where} using WebAssembly (Pyodide).', 'All features with the same', 'All features sharing',
    // OV-2435: a color rule needs a qualifier, so no sentence names a rule without one.
    '{feature} where a qualifier matches “{pattern}”', 'Any feature where a qualifier matches “{pattern}”'
  ]) assert.ok(!keys.has(key), key);
  assert.deepEqual([...keys.keys()].filter((key) => /file\(s\)/.test(key)), []);
});

// OV-2777: numberText (utils/i18n.js) is the one owner of number text. A number reads alike in every UI language
// and whatever the browser's language (PD-OI-106): Western digits, the English decimal point and grouping.
test('numberText writes English digits and grouping whatever the UI or browser language', async () => {
  assert.equal(numberText(4641652), '4,641,652');
  assert.equal(numberText(1234567.5), '1,234,567.5');
  assert.equal(numberText(0.125), '0.125');
  assert.equal(numberText(-1234), '-1,234');
  assert.equal(numberText(72.25, 1), '72.3');
  assert.equal(numberText(100, 1), '100.0');
  try {
    await setUiLocale('de', async () => ({ default: {} }));
    assert.equal(numberText(4641652), '4,641,652');
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

// Every other place that writes a number calls numberText: a `toLocaleString()` without a locale follows the
// browser's language (4.641.652 in a German browser, ৪৬,৪১,৬৫২ in a Bengali one), and a second formatter is a
// second owner. The viewer script of an exported interactive file cannot import modules and keeps one copy,
// `function numberText` in services/standalone-interactivity-assets.js, pinned to the owner by
// tests/web/feature-search-scope.test.mjs.
const NUMBER_FORMATTER = /\.toLocaleString\(|\bIntl\.NumberFormat\(/g;
const NUMBER_TEXT_OWNER = 'js/utils/i18n.js';
const VIEWER_COPY = 'js/services/standalone-interactivity-assets.js';

/**
 * `path:line: text` of each number formatter call in a Web source outside the owner and the viewer's copy.
 * @param {string} source
 * @param {string} path under gbdraw/web
 */
const numberFormatterProblems = (source, path) => {
  if (path === NUMBER_TEXT_OWNER) return [];
  let text = source;
  if (path === VIEWER_COPY) {
    const start = text.indexOf('function numberText(');
    const end = text.indexOf('\n  }\n', start);
    if (start !== -1 && end !== -1) text = text.slice(0, start) + text.slice(end);
  }
  return text.split('\n').flatMap((line, index) => (line.match(NUMBER_FORMATTER)
    ? [`${path}:${index + 1}: ${line.trim().slice(0, 160)} (write numbers with numberText from utils/i18n.js)`] : []));
};

/** The Web sources: index.html and the scripts of gbdraw/web, without the Gallery, vendored and generated files. */
const webNumberSources = () => [
  'index.html',
  ...readdirSync(webRoot, { recursive: true }).map((path) => String(path).split(sep).join('/'))
    .filter((path) => path.endsWith('.js') && !path.endsWith('.generated.js'))
    .filter((path) => !/^(gallery|vendor|node_modules)\//.test(path) && !path.startsWith('js/utils/i18n-catalogs/'))
];

test('numberText is the only number formatter of the Web app', () => {
  assert.equal(numberFormatterProblems('const a = (1).toLocaleString();', 'js/x.js').length, 1);
  assert.equal(numberFormatterProblems("const f = new Intl.NumberFormat('en-US');", 'js/x.js').length, 1);
  assert.deepEqual(numberFormatterProblems("const f = new Intl.NumberFormat('en-US');", NUMBER_TEXT_OWNER), []);
  const viewer = readFileSync(join(webRoot, VIEWER_COPY), 'utf8');
  assert.equal(viewer.match(NUMBER_FORMATTER)?.length, 1, 'the viewer keeps exactly one copy, its numberText');
  assert.deepEqual(numberFormatterProblems(viewer, VIEWER_COPY), []);
  assert.equal(numberFormatterProblems(`${viewer}\nx.toLocaleString();`, VIEWER_COPY).length, 1);
  const sources = webNumberSources();
  assert.ok(sources.includes('index.html') && sources.includes('js/state.js') && sources.includes(VIEWER_COPY));
  assert.deepEqual(sources.flatMap((path) => numberFormatterProblems(readFileSync(join(webRoot, path), 'utf8'), path)), []);
});
