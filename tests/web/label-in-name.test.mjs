// WCAG 2.5.3 label in name (OV-4403, OV-4415, OV-4433, OV-4510, OV-4605): an element named with
// aria-label or :aria-label keeps the text it shows in that name, so a speech-input user who
// says what they see reaches it. What it shows is, in this order, the first that exists:
// - for a button, a link, a summary or an element with such a role: its own text, where a
//   <settings-section-title> shows its section's catalog title;
// - for a control of a form (an input, a select, a textarea or a component that passes the
//   name to one): the <label> that wraps it, the one whose `for` names its id, or, for a
//   control no <label> wraps, the caption just before it: a <label> or an element of a
//   caption class (`input-label`, `linear-primary-label`, `track-slot-field-label`)
//   written above its field;
// - for such a control with none of these: the caption of its row, the caption that is the
//   first child of the nearest element holding the control in a later child (the Stroke row
//   of the feature editor: one caption, then the color and the width);
// - for such a control with none of these: the legend of the nearest <fieldset> around it
//   that has one shown (not `sr-only`), the only caption a speech-input user sees for it
//   (the From and To selects of an unplaced comparison draft under 'Unplaced draft'). The
//   legend is the one owner of its text: such a control's name references the legend with
//   aria-labelledby, the legend's id first and its own after it ('Label', then 'Text'), and
//   no own aria-label of it holds the legend's text as whole words in any form ('Label
//   text', 'Copy to: ...', '... to copy to'), a copy that a translation could word
//   otherwise than the legend;
// - for such a control with none of these: its placeholder, the only text a speech-input
//   user sees on it (W3C, Understanding 2.5.3: placeholder text may be a candidate for
//   label in name), unless the page offers that text as a value of a field, as the text of
//   an <option> ('Auto', 'None'): then it shows the value a blank field takes, not a name.
// Its texts are the static texts of that element and of its descendants (not a control, a
// help tip, a setting note or an element shown only under a lone v-if or a v-show), every
// text it may show: each {{ t('...') }} key, with its params or not; both keys of
// {{ condition ? t('...') : t('...') }}; one text per branch of a v-if / v-else-if / v-else
// chain; either of a short and a long caption of one place (`X-short`, `X-long`); and each
// word written outside an interpolation (an untranslated caption such as 'DPI', a <label for>
// beside its select). The rule reads both ways: each text it may show is in a t('...') key of
// the name, or in a static name, and each key of the name holds one of those texts (case and
// the names of placeholders aside; a closing ellipsis or a closing parenthesis of the shown
// text need not be said; an '&' is said 'and'). A name given by aria-labelledby is the text
// of the elements it references, in its order, and a reference to the element itself gives
// its own aria-label (the gradient Start and End inputs: 'Color', then 'Start'). Text that shows a value (a record name, a <select>'s chosen
// option, a summary's current setting) is not static and not read here; nor are symbols
// without a word ('<' and '>' of the match buttons). A name built in a module, for an element
// whose shown text the template binds (the settings rail), is checked by that module's own
// test, and a summary that shows a module's text (the Linear File card's Depth tracks summary)
// by the last test of this file. The rule has no exception list.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import test from 'node:test';
import { loadPageVue } from './helpers/vue-runtime.mjs';
import { SETTINGS_SECTIONS } from '../../gbdraw/web/js/services/settings-sections.js';

const html = readFileSync(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
const lineOf = (offset) => html.slice(0, offset).split('\n').length;

/**
 * An element of index.html: its tag, attributes, children and offset; a text
 * node is `{ text }`. Vue interpolations stay in the text; a script that is
 * not a Vue template is skipped.
 * @typedef {{ tag: string, attrs: Record<string, string>, children: Array<HtmlNode | { text: string }>, parent: HtmlNode | null, at: number }} HtmlNode
 */
/** Whether an element is a component's template, a <script type="text/x-template">. @param {{ tag: string, attrs: Record<string, string> }} node */
const isXTemplate = (node) => node.tag === 'script' && node.attrs.type === 'text/x-template';
const VOID = new Set(['input', 'br', 'img', 'hr', 'meta', 'link', 'source', 'col', 'wbr', 'area', 'base', 'embed', 'param', 'track']);
const parse = (src) => {
  /** @type {HtmlNode} */
  const root = { tag: '#root', attrs: {}, children: [], parent: null, at: 0 };
  let current = root;
  let textStart = 0;
  const pushText = (end) => { if (end > textStart) current.children.push({ text: src.slice(textStart, end) }); };
  let i = 0;
  while (i < src.length) {
    if (src.startsWith('{{', i)) { i = src.indexOf('}}', i) + 2; continue; }
    if (src.startsWith('<!--', i)) { pushText(i); i = src.indexOf('-->', i) + 3; textStart = i; continue; }
    if (src[i] !== '<' || !/[a-zA-Z/!]/.test(src[i + 1] || '')) { i += 1; continue; }
    pushText(i);
    const start = i;
    if (src[i + 1] === '!') { i = src.indexOf('>', i) + 1; textStart = i; continue; }
    const closing = src[i + 1] === '/';
    let j = i + (closing ? 2 : 1);
    const tag = /^[a-zA-Z][\w-]*/.exec(src.slice(j, j + 64))[0];
    j += tag.length;
    /** @type {Record<string, string>} */
    const attrs = {};
    let selfClosing = false;
    while (j < src.length && src[j] !== '>') {
      if (src[j] === '/' && src[j + 1] === '>') { selfClosing = true; j += 1; break; }
      const attr = /^\s*([^\s=>/]+)(?:\s*=\s*("([^"]*)"|'([^']*)'|[^\s>]+))?/.exec(src.slice(j, j + 20000));
      if (!attr || attr[0].length === 0) { j += 1; continue; }
      attrs[attr[1]] = attr[3] ?? attr[4] ?? attr[2] ?? '';
      j += attr[0].length;
    }
    i = j + 1;
    textStart = i;
    const name = tag.toLowerCase();
    if (closing) {
      let open = current;
      while (open && open.tag !== name) open = open.parent;
      if (open?.parent) current = open.parent;
      continue;
    }
    /** @type {HtmlNode} */
    const element = { tag: name, attrs, children: [], parent: current, at: start };
    current.children.push(element);
    if (name === 'script' && !isXTemplate(element)) {
      i = src.indexOf('</script>', i);
      textStart = i;
      current = element;
    } else if (!VOID.has(name) && !selfClosing) {
      current = element;
    }
  }
  pushText(i);
  return root;
};

// A catalog key of a name: t('...'), or the text of tx('context', '...').
const KEY = /\b(?:t\(|tx\('(?:[^'\\]|\\.)*',\s*)'((?:[^'\\]|\\.)*)'/g;
const SECTION_TITLES = new Map(SETTINGS_SECTIONS.flatMap((section) => (section.title ? [[section.key, section.title]] : [])));
/** @param {HtmlNode} node */
const elements = (node) => /** @type {HtmlNode[]} */ (node.children.filter((child) => !('text' in child)));
/** @param {HtmlNode} node */
const hasText = (node) => node.children.some((child) => 'text' in child && child.text.trim());
// Inside a caption, the elements whose text is not the caption: the controls (a <select>'s options), a help tip, a
// setting note, and an element shown only under a condition (a chip such as 'Auto').
const NOT_CAPTION = new Set(['input', 'select', 'textarea', 'option', 'button', 'help-tip', 'setting-note']);
/** @param {HtmlNode} node */
const conditional = (node) => ['v-if', 'v-else-if', 'v-else', 'v-show'].some((name) => name in node.attrs);
// The parts of a text node in their order, each a list of the texts it may show: each {{ t('...') }} key (with its
// params or not), both keys of {{ condition ? t('...') : t('...') }}, and each run of static text outside an
// interpolation that holds a letter or a digit (an untranslated caption such as 'DPI'). An interpolation of a value
// (a record name) is not static and adds nothing.
const INTERPOLATION = /\{\{[\s\S]*?\}\}/g;
const QUOTED_KEY = String.raw`t\('((?:[^'\\]|\\.)*)'(?:\s*,\s*\{[^{}]*\})?\)`;
const KEY_INTERPOLATION = /^\{\{\s*t\('((?:[^'\\]|\\.)*)'(?:\s*,[\s\S]*)?\)\s*\}\}$/;
const TERNARY_INTERPOLATION = new RegExp(String.raw`^\{\{\s*[^?{}]+\?\s*${QUOTED_KEY}\s*:\s*${QUOTED_KEY}\s*\}\}$`);
// A character reference (&lt;, &#10;) is a sign, not a word.
const ENTITY = /&(?:[a-zA-Z]+|#\d+|#x[\da-fA-F]+);/g;
/** @param {string} text @returns {string[][]} */
const captionParts = (text) => {
  /** @type {(string | string[])[]} */
  const parts = [];
  let last = 0;
  for (const match of text.matchAll(INTERPOLATION)) {
    parts.push(text.slice(last, match.index));
    const key = KEY_INTERPOLATION.exec(match[0]);
    const branches = TERNARY_INTERPOLATION.exec(match[0]);
    if (key) parts.push([key[1]]);
    else if (branches) parts.push([branches[1], branches[2]]);
    last = match.index + match[0].length;
  }
  parts.push(text.slice(last));
  return parts.flatMap((part) => (typeof part === 'string' ? (/[\p{L}\p{N}]/u.test(part.replace(ENTITY, '')) ? [[part.trim()]] : []) : [part]));
};
// At most this many texts of one caption are checked (each combination of its branches).
const MAX_CAPTIONS = 16;
/** Every text a list of parts may show: one text of each part, joined. @param {string[][]} parts @returns {string[]} */
const combinations = (parts) => parts.reduce(
  (texts, part) => texts.flatMap((text) => part.map((option) => (text ? `${text} ${option}` : option))).slice(0, MAX_CAPTIONS),
  ['']
);
/**
 * The static captions a caption element may show, from its text and that of its descendants: one text per branch of a
 * v-if / v-else-if / v-else chain and of a ternary key. An element shown only under a condition with no v-else (a chip
 * such as 'Auto') is no part of the caption. Empty when it shows none.
 * @param {HtmlNode} label
 * @returns {string[]}
 */
const labelCaptions = (label) => {
  /** @param {HtmlNode} node @returns {string[][]} */
  const partsOf = (node) => {
    /** @type {string[][]} */
    const parts = [];
    const children = node.children;
    for (let index = 0; index < children.length; index += 1) {
      const child = children[index];
      if ('text' in child) { parts.push(...captionParts(child.text)); continue; }
      if (NOT_CAPTION.has(child.tag)) continue;
      // A section's title (`<settings-section-title section="...">`): the catalog title of that section.
      if (child.tag === 'settings-section-title') { parts.push([SECTION_TITLES.get(child.attrs.section) ?? assert.fail(`line ${lineOf(child.at)}: no section ${child.attrs.section}`)]); continue; }
      // A short and a long caption of one place (`generate-bar-short`, `generate-bar-long`): a width shows one of them.
      const short = /(?:^|\s)(\S+)-short(?:\s|$)/.exec(child.attrs.class ?? '');
      const long = short && elements(node).find((sibling) => (sibling.attrs.class ?? '').split(/\s+/).includes(`${short[1]}-long`));
      if (short && long) {
        parts.push([...combinations(partsOf(child)), ...combinations(partsOf(long))].filter(Boolean));
        index = children.indexOf(long);
        continue;
      }
      if (!('v-if' in child.attrs)) {
        if (!conditional(child)) parts.push(...partsOf(child));
        continue;
      }
      // A v-if chain: the elements that follow it with v-else-if or v-else, text between them aside.
      const chain = [child];
      for (let next = index + 1; next < children.length; next += 1) {
        const sibling = children[next];
        if ('text' in sibling) { if (sibling.text.trim()) break; continue; }
        if (!('v-else-if' in sibling.attrs) && !('v-else' in sibling.attrs)) break;
        chain.push(sibling);
        index = next;
      }
      if (chain.length === 1) continue;
      const branches = chain.flatMap((branch) => combinations(partsOf(branch)).filter(Boolean));
      if (branches.length) parts.push(branches);
    }
    return parts;
  };
  return combinations(partsOf(label)).filter(Boolean);
};
/** @param {HtmlNode} node @returns {HtmlNode[]} */
const descendants = (node) => elements(node).flatMap((child) => [child, ...descendants(child)]);

const root = parse(html);
const all = descendants(root);
/** A control of a form: a native one, or a component (a tag with a hyphen) that passes its name to one. @param {HtmlNode} node */
const isControl = (node) => ['input', 'select', 'textarea'].includes(node.tag) || node.tag.includes('-');
const PRESSABLE_ROLES = new Set(['button', 'link', 'tab', 'menuitem', 'menuitemradio', 'menuitemcheckbox', 'option', 'switch', 'checkbox', 'radio']);
/** An element named by its own text: a button, a link, a summary or an element with such a role. @param {HtmlNode} node */
const isPressable = (node) => ['button', 'a', 'summary'].includes(node.tag) || PRESSABLE_ROLES.has(node.attrs.role ?? '');
/**
 * A caption element: a <label>, or an element whose class is a caption class of the type scale. A <label> that wraps
 * a control or names one with `for` is that control's caption, never the caption of the control after it.
 * @param {HtmlNode | undefined} node
 */
const isCaption = (node) => Boolean(node && (node.tag === 'label'
  ? !descendants(node).some(isControl) && !('for' in node.attrs) && !(':for' in node.attrs)
  : /(?:^|\s)(?:input-label|linear-primary-label|track-slot-field-label)(?:\s|$)/.test(node.attrs.class ?? '')));
/** The caption just before a control: the nearest earlier shown sibling, climbing out of wrappers that hold no text. @param {HtmlNode} control */
const labelBefore = (control) => {
  for (let node = control; node.parent && node.parent !== root; node = node.parent) {
    const siblings = elements(node.parent);
    const previous = siblings.slice(0, siblings.indexOf(node)).reverse().find((sibling) => !(sibling.attrs['aria-hidden'] === 'true' && !hasText(sibling)));
    if (previous) return [previous, elements(previous)[0]].find(isCaption) ?? null;
    if (hasText(node.parent)) return null;
  }
  return null;
};
/**
 * The template an element is written in: the x-template of a component that holds it, or else the root of its parse
 * (the page outside every x-template). Each is its own scope of ids, since each instance of a component renders its
 * own elements: circular-measure-input and depth-track-index-input both write `:id="controlId"`, and in each the
 * `controlId` its caller passes names its own input. Whether two instances of one component get two ids (each caller
 * passing its own `controlId`) is not read here.
 * @param {HtmlNode} node @returns {HtmlNode}
 */
const scopeOf = (node) => {
  let outer = node.parent;
  while (outer?.parent && !isXTemplate(outer)) outer = outer.parent;
  return outer ?? node;
};
/** The captions of a control: the <label> around it, the one of its own template (`scopeOf`) whose `for` names its id, and, when no <label> wraps it, the caption just before it. @param {HtmlNode} control */
const labelsOf = (control) => {
  const labels = [];
  for (let node = control.parent; node; node = node.parent) if (node.tag === 'label') { labels.push(node); break; }
  const wrapped = labels.length > 0;
  const id = control.attrs.id ?? null;
  const boundId = control.attrs[':id'] ?? null;
  const scope = scopeOf(control);
  labels.push(...all.filter((label) => label.tag === 'label' && scopeOf(label) === scope
    && ((id !== null && label.attrs.for === id) || (boundId !== null && label.attrs[':for'] === boundId))));
  const before = wrapped ? null : labelBefore(control);
  if (before) labels.push(before);
  return [...new Set(labels)];
};

/**
 * The caption of a control's row. A row is an element of two children: a caption, then one box of controls that
 * holds no caption of its own (the Stroke row: its caption, then the color, the width and Reset). A heading over
 * fields that have their own captions is a group's name, not a row caption.
 * @param {HtmlNode} control
 */
const rowCaptionOf = (control) => {
  for (let node = control; node.parent && node.parent !== root; node = node.parent) {
    const siblings = elements(node.parent);
    if (siblings.length === 2 && siblings[1] === node && isCaption(siblings[0])) {
      return descendants(node).some((inner) => inner.tag === 'label' || isCaption(inner)) ? null : siblings[0];
    }
    if (hasText(node.parent)) return null;
  }
  return null;
};
// The texts the page offers as values of a field (the text of each <option>): a placeholder that is one of them
// ('Auto', 'None') shows the value a blank field takes, not a name of the field.
const OPTION_TEXTS = new Set(all.filter((node) => node.tag === 'option').flatMap(labelCaptions));
/**
 * The placeholder that names a control: the catalog key of its placeholder, without a closing ellipsis or a closing
 * parenthesis (W3C: parenthetical text may be left out of the name as a description), or null. A literal placeholder
 * is an example of a value (slot_id, Ring A), not a name.
 * @param {HtmlNode} control
 */
const placeholderOf = (control) => {
  const key = /^\s*t\('((?:[^'\\]|\\.)*)'\)\s*$/.exec(control.attrs[':placeholder'] ?? '');
  if (!key || OPTION_TEXTS.has(key[1])) return null;
  return key[1].replace(/(?:\.\.\.|\u2026)$/u, '').replace(/\s*\([^()]*\)$/u, '');
};
/** The shown legend of the nearest <fieldset> around a control that has one, or null. @param {HtmlNode} control */
const legendOf = (control) => {
  for (let node = control.parent; node && node !== root; node = node.parent) {
    if (node.tag !== 'fieldset') continue;
    const legend = elements(node).find((child) => child.tag === 'legend' && !/(?:^|\s)sr-only(?:\s|$)/.test(child.attrs.class ?? ''));
    if (legend) return legend;
  }
  return null;
};
/** Whether a control's only shown caption is the legend around it: no <label> or caption of its own, no row caption. @param {HtmlNode} node */
const captionedByLegend = (node) => {
  if (isPressable(node) || !isControl(node) || labelsOf(node).length || rowCaptionOf(node)) return false;
  const legend = legendOf(node);
  return Boolean(legend && labelCaptions(legend).length);
};
/** The static texts an element shows, by the order of the rule above. @param {HtmlNode} node @returns {string[]} */
const shownTexts = (node) => {
  if (isPressable(node)) return labelCaptions(node);
  if (!isControl(node)) return [];
  const captions = labelsOf(node);
  if (captions.length) return captions.flatMap(labelCaptions);
  const row = rowCaptionOf(node);
  if (row) return labelCaptions(row);
  if (captionedByLegend(node)) return labelCaptions(/** @type {HtmlNode} */ (legendOf(node)));
  const placeholder = placeholderOf(node);
  return placeholder === null ? [] : [placeholder];
};

/** The catalog keys (or the static text) of an element's own aria-label. @param {HtmlNode} node @returns {string[]} */
const ownNameKeys = (node) => (node.attrs[':aria-label']
  ? [...node.attrs[':aria-label'].matchAll(KEY)].map((match) => match[1])
  : (node.attrs['aria-label'] ? [node.attrs['aria-label']] : []));
/** The variables an element's v-for loops and those around it declare (`{ seq, idx } in ...` declares seq and idx). @param {HtmlNode} node */
const loopVariables = (node) => {
  const names = new Set();
  for (let outer = node; outer; outer = outer.parent) {
    const alias = outer.attrs['v-for']?.split(/\s(?:in|of)\s/)[0].replace(/[\w$]+\s*:/g, '').replace(/=[^,})\]]*/g, '');
    for (const name of alias?.match(/[A-Za-z_$][\w$]*/g) ?? []) names.add(name);
  }
  return names;
};
/** The names an expression reads, outside the text of its string literals (`row-${cell.key}` reads cell). @param {string} expression */
const namesRead = (expression) => expression
  .replace(/`((?:[^`\\]|\\.)*)`/g, (_, body) => ` ${[...body.matchAll(/\$\{([^{}]*)\}/g)].map((part) => part[1]).join(' ')} `)
  .replace(/'(?:[^'\\]|\\.)*'|"(?:[^"\\]|\\.)*"/g, ' ')
  .match(/(?<![\w$.])[A-Za-z_$][\w$]*/g) ?? [];
/**
 * Whether an element written once in the template, whose attribute `name` ('id' or ':id') is `value`, has that id once
 * in the page. An element in a v-for is shown once per row: its id is one element's only when it is an `:id` whose
 * expression reads a variable of one of its loops; a static id, or a constant `:id`, is every row's.
 * @param {HtmlNode} node @param {string} name @param {string} value
 */
const shownOnce = (node, name, value) => {
  const loop = loopVariables(node);
  return loop.size === 0 || (name === ':id' && namesRead(value).some((read) => loop.has(read)));
};
/**
 * The elements an aria-labelledby references, in its order, or null without one. Each id is written as `id="..."` or
 * as the template of a v-for instance's `:id` (`annotation-color-caption-${setIndex}-${itemIndex}`), and names
 * exactly one element of the page (`shownOnce`: inside a v-for, only an `:id` that reads a loop variable does).
 * @param {HtmlNode} node
 * @returns {HtmlNode[] | null}
 */
const labelledByOf = (node) => {
  const bound = node.attrs[':aria-labelledby'];
  const list = bound === undefined
    ? node.attrs['aria-labelledby']
    : (/^\s*`([^`]*)`\s*$/.exec(bound) ?? assert.fail(`line ${lineOf(node.at)}: :aria-labelledby is not a template of ids`))[1];
  if (list === undefined) return null;
  return list.trim().split(/\s+/).map((id) => {
    const found = all.filter((other) => other.attrs.id === id || other.attrs[':id'] === `\`${id}\``);
    assert.equal(found.length, 1, `line ${lineOf(node.at)}: its aria-labelledby id "${id}" names ${found.length} elements`);
    const [name, value] = found[0].attrs.id === id ? ['id', id] : [':id', `\`${id}\``];
    assert.ok(shownOnce(found[0], name, value), `line ${lineOf(node.at)}: its aria-labelledby id "${id}" is every row's of a v-for`);
    return found[0];
  });
};
/**
 * The texts an element's name may be: with aria-labelledby, one text of each element it references joined in its
 * order (the element itself giving its own aria-label); else its own aria-label.
 * @param {HtmlNode} node
 * @returns {string[]}
 */
const nameTexts = (node) => {
  const labelledBy = labelledByOf(node);
  if (!labelledBy) return ownNameKeys(node);
  return combinations(labelledBy.map((element) => (element === node ? ownNameKeys(node) : labelCaptions(element))).filter((part) => part.length));
};

// A text as the check compares it: case aside, and each placeholder the same ({count} and {n} are both a value).
/** @param {string} text */
const comparable = (text) => text.toLowerCase().replace(/\{[^{}]*\}/g, '{}').replace(/ & /g, ' and ');
// A shown text as a name must hold it: without a closing ellipsis ("Choose file…" is said "Choose file") or a closing
// parenthesis ("Record gap ({unit})"; W3C: parenthetical text may be left out of the name), as `placeholderOf` reads one.
/** @param {string} caption */
const spoken = (caption) => comparable(caption).replace(/(?:\.\.\.|\u2026)$/u, '').replace(/\s*\([^()]*\)$/u, '');
/** Whether a key holds a shown text as whole words, anywhere in it. @param {string} key @param {string} caption */
const holdsWords = (key, caption) => {
  const words = spoken(caption).replace(/[.*+?^${}()|[\]\\]/g, '\\$&');
  return new RegExp(`(?<![\\p{L}\\p{N}])${words}(?![\\p{L}\\p{N}])`, 'u').test(comparable(key));
};

test('every element named with aria-label, :aria-label or aria-labelledby keeps each static text it may show in its name (label in name)', () => {
  const controls = all.filter((node) => node.attrs[':aria-label'] || node.attrs['aria-label']
    || ((':aria-labelledby' in node.attrs || 'aria-labelledby' in node.attrs) && (isControl(node) || isPressable(node))));
  const misses = [];
  let pairs = 0;
  for (const control of controls) {
    // A control whose only shown caption is its legend: the legend is the one owner of that text. The name references
    // it, first, and the control itself after it; an own aria-label that holds the legend's text as whole words
    // ('Label text' under 'Label') is a second copy, which a translation can word otherwise than the legend.
    const legend = captionedByLegend(control) ? legendOf(control) : null;
    if (legend) {
      const labelledBy = labelledByOf(control);
      if (!labelledBy || labelledBy[0] !== legend || !labelledBy.slice(1).includes(control)) {
        misses.push(`line ${lineOf(control.at)}: its only shown caption is its legend; name it with aria-labelledby on the legend's id, then its own`);
      }
      for (const legendText of labelCaptions(legend)) {
        for (const key of ownNameKeys(control)) {
          if (holdsWords(key, legendText)) misses.push(`line ${lineOf(control.at)}: "${key}" repeats its legend "${legendText}"; its name takes the legend by aria-labelledby`);
        }
      }
    }
    const captions = shownTexts(control);
    if (!captions.length) continue;
    const keys = nameTexts(control);
    if (!keys.length) continue;
    pairs += captions.length;
    // Each text it may show is in a key of its name, and each key of its name holds a text it may show: a name that
    // is a condition's two keys pairs with a caption that is the same condition's two texts.
    for (const caption of captions) {
      if (!keys.some((key) => comparable(key).includes(spoken(caption)))) misses.push(`line ${lineOf(control.at)}: no key of its name holds its shown text "${caption}"`);
    }
    for (const key of keys) {
      if (!captions.some((caption) => comparable(key).includes(spoken(caption)))) misses.push(`line ${lineOf(control.at)}: "${key}" holds none of its shown texts (${captions.join(' | ')})`);
    }
  }
  assert.ok(pairs > 160, `the scan pairs the captioned controls of index.html (${pairs})`);
  assert.deepEqual(misses, []);
});

// Linked captions (OV-4567): in an area that the table below names, every control of a form is linked to its caption,
// so that clicking the caption reaches its field and, where the control has no aria-label, its name is the caption; the
// first test of this file holds an aria-label to the caption, so a name kept beside a caption still says it. A control
// (an input that is not hidden, a select, a textarea, or a component that passes its name to one: a tag with a hyphen
// that carries aria-label, :aria-label, aria-labelledby or :aria-labelledby) is linked only by a link a browser makes:
// - a <label> with no `for` or `:for` wraps it, it is the first labelable element in that label (no button, input,
//   meter, output, progress, select or textarea before it), and the label shows text;
// - exactly one element of its own template (`scopeOf`) has its `id` (or its `:id` expression), and a <label> of that
//   template whose `for` is that id (or whose `:for` is that expression) shows text and is not shown apart from it: no v-if, v-else-if, v-else or v-show on
//   the label or on an element around it that does not also hold the control;
// - its aria-labelledby (or :aria-labelledby), read by `labelledByOf` as the first test reads it, names elements each the
//   only one of the page with its id, none of which is shown apart from it and one of which shows a static text.
// In a row that a v-for repeats, an id is one element's only when it is an `:id` whose expression reads a variable of
// one of its loops: a static id, or a constant `:id`, is every row's, and a browser links every row to the first row.
// An `:id` that reads a loop variable but has one value in several rows (`${idx}` in Record Layout, which the windows
// of one record share) is not seen.
// A label shows text when it shows a static caption, read as the first test reads one (one text per branch of a v-if
// chain; an element under a lone v-if or a v-show left out), or a value ({{ ... }}) or a component whose template shows
// one, outside every element shown under a v-if, v-else-if, v-else or v-show (the window badge of a Record Layout row).
// So a label whose value or component is shown only in the branches of a v-if / v-else chain (`{{ a }}` under v-if,
// `{{ b }}` under v-else) is refused although it always shows one: the safe side, and no such label exists. A
// component is read through the `template` of its js/components.js export, found by Vue's rule from tag to name, which
// may be an x-template of index.html or a string. A component exported by another module (file-card,
// circular-measure-input, depth-track-index-input) or built by a render function (i18n-text) is not found: it counts as
// labelable (the safe side of the first rule) and shows only what index.html writes inside it (a file-card's content,
// an <i18n-text>'s slots), not the text its attributes give: a label whose only caption is an <i18n-text> without a
// slot is refused; none exists.
// An area is found by identity: the `data-setting` value of the control's nearest element that carries one, and, for a
// card that serves both modes, the mode of the nearest element shown under `mode === 'circular'` or `mode === 'linear'`
// (mode null: every control of that setting). Only controls that index.html writes in the area are checked: a
// component's template is read for its text, but the controls inside it are in no row of this table, and a component
// that passes no name is not a control here (file-uploader's Session select in the Circular inputs card has no caption
// and is not seen). Nor is a control built by a module. A row that a v-for repeats is read once, from its template.
// Coverage grows by one row per area that is fixed; there is no exception list.
const LINKED_AREAS = [
  { setting: 'inputs', mode: 'circular' },
  { setting: 'record-names', mode: 'circular' },
  { setting: 'species-strain', mode: 'circular' },
  { setting: 'advanced-comparison', mode: 'linear' },
  { setting: 'legend', mode: null },
  { setting: 'plot-title', mode: null },
  { setting: 'track-geometry', mode: null },
  { setting: 'one-circle-layout', mode: null },
  { setting: 'multi-record-layout', mode: null },
  { setting: 'titles', mode: null },
  { setting: 'dinucleotide-window', mode: null },
];
/** @typedef {{ setting: string, mode: 'circular' | 'linear' | null }} LinkedArea */
const MODE_CONDITION = /\bmode === '(circular|linear)'/;
/** The area of a control: its nearest `data-setting` value and the mode it is shown in. @param {HtmlNode} control @returns {LinkedArea | null} */
const areaOf = (control) => {
  let setting = null;
  /** @type {'circular' | 'linear' | null} */
  let mode = null;
  for (let node = control.parent; node; node = node.parent) {
    if (setting === null && 'data-setting' in node.attrs) setting = node.attrs['data-setting'];
    const condition = MODE_CONDITION.exec(node.attrs['v-if'] ?? node.attrs['v-else-if'] ?? '');
    if (mode === null && condition) mode = /** @type {'circular' | 'linear'} */ (condition[1]);
  }
  return setting === null ? null : { setting, mode };
};
const NAME_ATTRIBUTES = ['aria-label', ':aria-label', 'aria-labelledby', ':aria-labelledby'];
/** A control of a form for the linked check. @param {HtmlNode} node */
const isLinkableControl = (node) => (node.tag === 'input' ? node.attrs.type !== 'hidden'
  : ['select', 'textarea'].includes(node.tag) || (node.tag.includes('-') && NAME_ATTRIBUTES.some((name) => name in node.attrs)));
// The template of each component, by its tag: Vue renders <record-name> with the component registered as RecordName.
const Vue = loadPageVue();
globalThis.window = { Vue, setTimeout, clearTimeout, innerWidth: 1440 };
const componentExports = await import('../../gbdraw/web/js/components.js');
/** @type {Map<string, HtmlNode | undefined>} */
const templates = new Map(Object.entries(componentExports)
  .flatMap(([name, value]) => (typeof value?.template === 'string' ? [[name, value.template]] : []))
  .map(([name, template]) => [name.replace(/\B([A-Z])/g, '-$1').toLowerCase(),
    template.startsWith('#') ? all.find((node) => node.tag === 'script' && node.attrs.id === template.slice(1)) : parse(template)]));
/** @param {HtmlNode} node */
const templateOf = (node) => (node.tag.includes('-') ? templates.get(node.tag) : undefined);
const LABELABLE = new Set(['button', 'meter', 'output', 'progress', 'select', 'textarea']);
/** An element a <label> can label (HTML: labelable elements); a component whose template holds one, or is not found. @param {HtmlNode} node @returns {boolean} */
const isLabelable = (node) => {
  if (node.tag === 'input') return node.attrs.type !== 'hidden';
  if (!node.tag.includes('-')) return LABELABLE.has(node.tag);
  const template = templateOf(node);
  return template === undefined || descendants(template).some(isLabelable);
};
/** Whether an element shows text: a static caption, or a value or a component's text outside every condition. @param {HtmlNode} node @returns {boolean} */
const showsText = (node) => {
  const template = templateOf(node);
  if (template) return showsText(template);
  return labelCaptions(node).length > 0 || node.children.some((child) => ('text' in child
    ? /\{\{[\s\S]*?\}\}/.test(child.text)
    : !NOT_CAPTION.has(child.tag) && !conditional(child) && showsText(child)));
};
/** Whether an element is shown apart from a control: it, or an element around it, that is neither the control nor holds it has a v-if or a v-show. @param {HtmlNode} node @param {HtmlNode} control */
const shownApart = (node, control) => {
  const around = new Set();
  for (let outer = control; outer; outer = outer.parent) around.add(outer);
  for (let inner = node; inner && !around.has(inner); inner = inner.parent) if (conditional(inner)) return true;
  return false;
};
/** The elements written in each template, by the template. @type {WeakMap<HtmlNode, HtmlNode[]>} */
const scopeElements = new WeakMap();
/** @param {HtmlNode} scope @returns {HtmlNode[]} */
const elementsOf = (scope) => scopeElements.get(scope)
  ?? scopeElements.set(scope, descendants(scope).filter((node) => scopeOf(node) === scope)).get(scope) ?? [];
/**
 * The only element of a template whose attribute is this value, written once (`shownOnce`), or null when none or
 * several have it.
 * @param {string} name @param {string} value @param {HtmlNode} scope
 */
const onlyElementWith = (name, value, scope) => {
  const found = elementsOf(scope).filter((node) => node.attrs[name]?.trim() === value);
  return found.length === 1 && shownOnce(found[0], name, value) ? found[0] : null;
};
/**
 * The <label>s of a parsed page whose `for` names no element of their own template (`scopeOf`), several, every row
 * of a v-for (`onlyElementWith`), or an element no <label> can label (`isLabelable`): a `for` is matched with an `id`,
 * a `:for` with an `:id` written alike.
 * @param {HtmlNode} page @returns {HtmlNode[]}
 */
const labelsNamingNotOne = (page) => descendants(page).filter((label) => {
  if (label.tag !== 'label' || !('for' in label.attrs || ':for' in label.attrs)) return false;
  const [attribute, name] = 'for' in label.attrs ? ['for', 'id'] : [':for', ':id'];
  const named = onlyElementWith(name, label.attrs[attribute].trim(), scopeOf(label));
  return named === null || !isLabelable(named);
});
/**
 * The <label>s of a control's own template (`scopeOf`) whose `for` names its `id`, or whose `:for` names its `:id`,
 * where that id is written on this control only (`onlyElementWith`).
 * @param {HtmlNode} control @returns {HtmlNode[]}
 */
const forLabelsOf = (control) => {
  const id = control.attrs.id ?? null;
  const boundId = control.attrs[':id']?.trim() ?? null;
  const scope = scopeOf(control);
  return all.filter((label) => label.tag === 'label' && scopeOf(label) === scope
    && ((id !== null && label.attrs.for === id && onlyElementWith('id', id, scope) === control)
      || (boundId !== null && label.attrs[':for']?.trim() === boundId && onlyElementWith(':id', boundId, scope) === control)));
};
/** How a control is linked to its caption, or null. @param {HtmlNode} control @returns {string | null} */
const linkOf = (control) => {
  let wrapping = control.parent;
  while (wrapping && wrapping.tag !== 'label') wrapping = wrapping.parent;
  if (wrapping && !('for' in wrapping.attrs) && !(':for' in wrapping.attrs)
    && descendants(wrapping).find(isLabelable) === control && showsText(wrapping)) return 'wrapping <label>';
  if (forLabelsOf(control).some((label) => showsText(label) && !shownApart(label, control))) return '<label for>';
  const named = labelledByOf(control);
  if (named && named.every((node) => !shownApart(node, control))
    && named.some((node) => labelCaptions(node).length > 0)) return 'aria-labelledby';
  return null;
};
// A component's template may end in text (<settings-section-title>: an icon, then {{ tm(entry.title) }}).
test('the parse keeps the text after the last tag, so a template that ends in text shows it', () => {
  const template = parse('<i class="ph"></i> {{ tm(entry.title) }}');
  assert.deepEqual(template.children.map((child) => ('text' in child ? child.text : child.tag)), ['i', ' {{ tm(entry.title) }}']);
  assert.equal(showsText(template), true);
});

// R12: a help tip is a button outside every <label>: a label's text is the name of the field it labels, so a tip inside
// it adds its own name to the field's (One circle's Record band held its tip inside the label: its checkbox was named
// "Record band Help: Record band"). Read in the page and in every component template.
test('no help tip sits inside a <label>', () => {
  /** @param {HtmlNode} node */
  const insideLabel = (node) => { for (let outer = node.parent; outer; outer = outer.parent) if (outer.tag === 'label') return true; return false; };
  const roots = [{ name: 'index.html', nodes: all }, ...[...templates].flatMap(([tag, template]) => (template && !template.attrs.id
    ? [{ name: `<${tag}>`, nodes: descendants(template) }] : []))];
  const found = roots.flatMap(({ name, nodes }) => nodes.filter((node) => node.tag === 'help-tip' && insideLabel(node))
    .map((node) => (name === 'index.html' ? `line ${lineOf(node.at)}` : `${name} template`)));
  assert.deepEqual(found, []);
});

// A <label for> names exactly one element (`labelsNamingNotOne`): its `for` is the `id`, or its `:for` the `:id`, of
// one labelable element of its own template, shown once (in a v-for, an `:id` that reads a loop variable). A `for`
// that names no element, several, every row of a v-for or an element no <label> can label (a <p>) sends a click on the
// caption and a screen reader's name to no field or to another row's. The `for` and the `id` are written in one form,
// so the link is seen where it is written (the GC Content Negative Color caption's `:for` was an expression and its
// input's id static: the link held, but no check could see it). Not seen: an `:id` whose loop variable takes one value
// in several rows (as in the linked check), a static id of a component's template that two instances render, the
// templates components.js writes as strings, and the same id written a second time in the other form (`id="a"` and
// `:id="'a'"`) or in another template. A caption and a field written in two templates are refused, even where the
// component renders once.
test('every <label for> or :for of index.html names exactly one element of its own template', () => {
  assert.deepEqual(labelsNamingNotOne(root).map((label) => `line ${lineOf(label.at)}`), []);
});
test('a <label for> that names no element, two, every row of a v-for, an element of another template or one no label can label is refused', () => {
  /** @param {string} page */
  const refused = (page) => labelsNamingNotOne(parse(page)).length;
  assert.equal(refused('<label for="a">A</label><input id="b">'), 1);
  assert.equal(refused('<label for="a">A</label><input id="a"><select id="a"></select>'), 1);
  assert.equal(refused('<div v-for="row in rows"><label for="a">A</label><input id="a"></div>'), 1);
  assert.equal(refused('<label for="a">A</label><script type="text/x-template" id="t"><input id="a"></script>'), 1);
  assert.equal(refused('<label for="a">A</label><p id="a"></p>'), 1);
  assert.equal(refused('<div v-for="row in rows"><label :for="`a-${row.id}`">A</label><input :id="`a-${row.id}`"></div>'), 0);
  assert.equal(refused(['t1', 't2'].map((id) => `<script type="text/x-template" id="${id}"><label :for="controlId">A</label>`
    + '<input :id="controlId"></script>').join('')), 0);
});

// A track slot field cell (`track-slot-field`) holds one caption (`track-slot-field-label`) and the field it captions:
// the cell's first labelable element outside the caption (the caption's own help tip and note are not its field). Each
// such caption is, or holds, a `<label for>` that names its field (`forLabelsOf`), so a click on the caption focuses its
// own row's field and a screen reader reads it with the field; a caption named by `aria-labelledby`, or a `<label for>`
// elsewhere in the cell, leaves the caption's text dead to a click. A caption's cell is its nearest `track-slot-field`
// ancestor, so a caption wrapped in another element is still read. Read in the whole page: the two Track slots areas and
// the x-templates of the components they render (circular-measure-input, depth-track-index-input). A caption in no
// cell, such as the Reset to preset heading that names its button group by aria-labelledby, captions no field and is
// not read here.
/** @param {HtmlNode} node @param {string} name */
const hasClass = (node, name) => (node.attrs.class ?? '').split(/\s+/).includes(name);
/** @param {HtmlNode} node @returns {HtmlNode | undefined} */
const cellOf = (node) => {
  let cell = node.parent;
  while (cell && !hasClass(cell, 'track-slot-field')) cell = cell.parent;
  return cell ?? undefined;
};
/** @param {HtmlNode} caption @param {HtmlNode} cell @returns {HtmlNode | undefined} */
const fieldOfCellCaption = (caption, cell) => descendants(cell)
  .find((node) => node !== caption && !descendants(caption).includes(node) && isLabelable(node));
test('every track slot field caption is, or holds, the <label for> of the field of its own cell', () => {
  const captions = all.filter((node) => hasClass(node, 'track-slot-field-label') && cellOf(node) !== undefined);
  const areas = all.filter((node) => node.attrs['data-setting'] === 'track-slots');
  assert.equal(areas.length, 2, 'the Linear and the Circular Track slots areas');
  for (const area of areas) assert.ok(descendants(area).some((node) => captions.includes(node)), `the Track slots area at line ${lineOf(area.at)} holds captions`);
  const unlinked = captions.filter((caption) => {
    const field = fieldOfCellCaption(caption, /** @type {HtmlNode} */ (cellOf(caption)));
    return field === undefined || !forLabelsOf(field).some((label) => (label === caption || descendants(caption).includes(label)) && showsText(label) && !shownApart(label, field));
  }).map((caption) => `line ${lineOf(caption.at)}: ${labelCaptions(caption).join(' ') || caption.tag}`);
  assert.deepEqual(unlinked, []);
});

/** @param {LinkedArea} area */
const areaName = (area) => (area.mode ? `${area.setting} (${area.mode})` : area.setting);

for (const area of LINKED_AREAS) {
  test(`every control written in the ${areaName(area)} area (a component's own controls aside) is linked to its caption`, () => {
    const controls = all.filter((node) => {
      if (!isLinkableControl(node)) return false;
      const place = areaOf(node);
      return place !== null && place.setting === area.setting && (area.mode === null || place.mode === area.mode);
    });
    assert.ok(controls.length > 0, `the ${areaName(area)} area holds controls`);
    const unlinked = controls.filter((control) => linkOf(control) === null)
      .map((control) => `line ${lineOf(control.at)}: <${control.tag}> ${control.attrs[':aria-label'] ?? control.attrs['aria-label'] ?? ''}`.trim());
    assert.deepEqual(unlinked, []);
  });
}
// A summary whose shown text a module computes (OV-4608): the Linear File card's Depth tracks summary shows
// `linearSourceDepthSummary(source)` ('No depth track attached', '1 depth track attached', '2 depth tracks attached').
// The template's name and shown text are evaluated as Vue would, with the module's own functions, in each state.
test('the Linear File card Depth tracks summary keeps the text it shows at the start of its name, in each state', async () => {
  globalThis.window ??= { Vue: loadPageVue() };
  const { createDepthTrackPanels } = await import('../../gbdraw/web/js/app/depth-tracks.js');
  const { t } = await import('../../gbdraw/web/js/utils/i18n.js');
  const disclosure = all.find((node) => node.tag === 'details' && node.attrs['data-setting'] === 'depth-sources' && ':data-linear-source-depth' in node.attrs);
  assert.ok(disclosure, 'the Linear File card Depth tracks disclosure');
  const summary = elements(disclosure).find((child) => child.tag === 'summary');
  assert.ok(summary, 'its summary');
  const nameExpression = summary.attrs[':aria-label'];
  assert.ok(nameExpression, 'the summary is named by :aria-label');
  const summaryHtml = html.slice(summary.at, html.indexOf('</summary>', summary.at));
  const shownExpressions = [...summaryHtml.matchAll(/\{\{([\s\S]*?)\}\}/g)].map((match) => match[1].trim());
  assert.equal(shownExpressions.length, 1, 'the summary shows one computed text');
  const sequence = { uid: 'seq-1', depth: [] };
  const drawing = { mode: 'linear', linearSeqs: [sequence], adv: { depth_tracks: [] } };
  const panels = createDepthTrackPanels({ state: { activeDrawing: () => drawing }, shownDrawingOfMode: (mode) => (mode === 'linear' ? drawing : null) });
  const source = { uid: 'source-1', records: [{ sequence, index: 0 }] };
  // eslint-disable-next-line no-new-func -- a template expression, evaluated in the template's scope
  const evaluate = (expression, scope) => new Function('scope', `with (scope) { return (${expression}); }`)(scope);
  const scope = { ...panels, t, source, sourceIndex: 0 };
  const depthFile = (name) => ({ name, size: 1, sourceId: name });
  for (const [depth, shownText] of [
    [[], 'No depth track attached'],
    [[depthFile('a.tsv')], '1 depth track attached'],
    [[depthFile('a.tsv'), depthFile('b.tsv')], '2 depth tracks attached']
  ]) {
    sequence.depth = depth;
    const shown = String(evaluate(shownExpressions[0], scope));
    const name = String(evaluate(nameExpression, scope));
    assert.equal(shown, shownText, 'the shown summary');
    assert.ok(
      name.toLowerCase().startsWith(shown.toLowerCase()) && !/[\p{L}\p{N}]/u.test(name.charAt(shown.length)),
      `line ${lineOf(summary.at)}: the name "${name}" starts with the shown text "${shown}" as whole words`
    );
    assert.match(name.slice(shown.length), /\b1\b/, `the name "${name}" says which File after the shown text`);
  }
});
