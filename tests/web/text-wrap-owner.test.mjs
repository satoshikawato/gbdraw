// OV-4417: text that names the user's own things (a file, a record, a feature)
// breaks inside a word only when the word is wider than its line, so a name
// that fits a line moves to the next line whole. The rule has one owner, the
// class `long-word-wrap` of css/tailwind.input.css. No source that writes
// classes into the page copies it as an arbitrary property class, and
// break-all, which splits any word to fill a line, stays on code and sequences:
// an element in monospace (<code>, <pre>, <kbd>, <samp>, or `font-mono`). No
// stylesheet rule writes `word-break: break-all`. The rule has no exception list.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import test from 'node:test';

import { classSourcePaths, extractClassCandidates, TAILWIND_INPUT_PATH } from '../../tools/generate_web_tailwind_css.mjs';

const ROOT = new URL('../../', import.meta.url);
const read = (/** @type {string} */ path) => readFileSync(new URL(path, ROOT), 'utf8');

const ARBITRARY_WRAP = /^\[(?:overflow-wrap|word-break):/;
const CLASS_ATTRIBUTE = /(?<![\w:-])(?::class|v-bind:class|class)\s*=\s*"([^"]*)"/g;
const BREAK_ALL = /(?<![\w-])break-all(?![\w-])/;
const MONOSPACE_TAGS = new Set(['code', 'pre', 'kbd', 'samp']);
const CSS_BREAK_ALL = /word-break\s*:\s*break-all/g;

/**
 * Where a source breaks words against the rule: an arbitrary wrap class, a
 * break-all class on an element that is not monospace, or a break-all rule.
 * @param {string} source
 * @returns {string[]} one entry per site: its 1-based line and what it is
 */
const wrapRuleMisses = (source) => {
  const lineOf = (/** @type {number} */ index) => source.slice(0, index).split('\n').length;
  /** @type {string[]} */
  const misses = [...extractClassCandidates(source)].filter((token) => ARBITRARY_WRAP.test(token))
    .map((token) => `arbitrary class ${token}`);
  for (const match of source.matchAll(CLASS_ATTRIBUTE)) {
    if (!BREAK_ALL.test(match[1])) continue;
    let start = match.index;
    while (start > 0 && !(source[start] === '<' && /[a-zA-Z]/.test(source[start + 1] ?? ''))) start -= 1;
    const tag = /^<([a-zA-Z][\w-]*)/.exec(source.slice(start))?.[1]?.toLowerCase() ?? '';
    const end = source.indexOf('>', match.index + match[0].length);
    const opening = source.slice(start, end < 0 ? source.length : end);
    if (MONOSPACE_TAGS.has(tag) || /(?<![\w-])font-mono(?![\w-])/.test(opening)) continue;
    misses.push(`line ${lineOf(match.index)}: break-all on <${tag}> that is not monospace`);
  }
  for (const match of source.matchAll(CSS_BREAK_ALL)) misses.push(`line ${lineOf(match.index)}: a rule writes word-break: break-all`);
  return misses;
};

test('the wrap rule check finds a copied wrap class, break-all on a name and a break-all rule; code and sequences pass', () => {
  assert.deepEqual(wrapRuleMisses('<h2 class="[overflow-wrap:anywhere] text-base">{{ name }}</h2>'), ['arbitrary class [overflow-wrap:anywhere]']);
  assert.deepEqual(wrapRuleMisses('<p>\n<strong class="break-all text-slate-800">{{ name }}</strong></p>'), ['line 2: break-all on <strong> that is not monospace']);
  assert.deepEqual(wrapRuleMisses('<div :class="{ \'break-all\': long }">{{ name }}</div>'), ['line 1: break-all on <div> that is not monospace']);
  assert.deepEqual(wrapRuleMisses('.name { word-break: break-all; }'), ['line 1: a rule writes word-break: break-all']);
  assert.deepEqual(wrapRuleMisses('<code class="block break-all">{{ path }}</code>'), []);
  assert.deepEqual(wrapRuleMisses('<pre\n  class="font-mono whitespace-pre-wrap break-all">{{ fasta }}</pre>'), []);
  assert.deepEqual(wrapRuleMisses('<div dir="ltr" v-if="a" class="text-xs font-mono break-all">{{ ids }}</div>'), []);
  assert.deepEqual(wrapRuleMisses('<h2 class="long-word-wrap text-base">{{ name }}</h2>'), []);
});

test('every source that writes classes into the page breaks a name only through long-word-wrap (OV-4417)', () => {
  const misses = [...classSourcePaths(), TAILWIND_INPUT_PATH]
    .flatMap((path) => wrapRuleMisses(read(path)).map((miss) => `${path}: ${miss}`));
  assert.deepEqual(misses, []);
  assert.match(read(TAILWIND_INPUT_PATH), /\.long-word-wrap \{ overflow-wrap: anywhere; \}/, 'the owner rule');
  const uses = (read('gbdraw/web/index.html').match(/(?<![\w-])long-word-wrap(?![\w-])/g) ?? []).length;
  assert.ok(uses >= 10, `index.html names its user-name sites with the class (${uses})`);
});
