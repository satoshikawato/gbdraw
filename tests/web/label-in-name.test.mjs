// WCAG 2.5.3 label in name (OV-4403, OV-4415, OV-4433, OV-4510): an element named with
// aria-label or :aria-label keeps the text it shows in that name, so a speech-input user who
// says what they see reaches it. What it shows is, in this order, the first that exists:
// - for a button, a link, a summary or an element with such a role: its own text;
// - for a control of a form (an input, a select, a textarea or a component that passes the
//   name to one): the <label> that wraps it, the one whose `for` names its id, or, for a
//   control no <label> wraps, the caption just before it: a <label> or an element of a
//   caption class (`input-label`, `linear-primary-label`, `track-slot-field-label`)
//   written above its field;
// - for such a control with none of these: the caption of its row, the caption that is the
//   first child of the nearest element holding the control in a later child (the Stroke row
//   of the feature editor: one caption, then the color and the width);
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
// text need not be said). Text that shows a value (a record name, a <select>'s chosen
// option, a summary's current setting) is not static and not read here; nor are symbols
// without a word ('<' and '>' of the match buttons). A name built in a module, for an element
// whose shown text the template binds (the settings rail), is checked by that module's own
// test. The rule has no exception list.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import test from 'node:test';

const html = readFileSync(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
const lineOf = (offset) => html.slice(0, offset).split('\n').length;

/**
 * An element of index.html: its tag, attributes, children and offset; a text
 * node is `{ text }`. Vue interpolations stay in the text; a script that is
 * not a Vue template is skipped.
 * @typedef {{ tag: string, attrs: Record<string, string>, children: Array<HtmlNode | { text: string }>, parent: HtmlNode | null, at: number }} HtmlNode
 */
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
    if (name === 'script' && attrs.type !== 'text/x-template') {
      i = src.indexOf('</script>', i);
      textStart = i;
      current = element;
    } else if (!VOID.has(name) && !selfClosing) {
      current = element;
    }
  }
  return root;
};

// A catalog key of a name: t('...'), or the text of tx('context', '...').
const KEY = /\b(?:t\(|tx\('(?:[^'\\]|\\.)*',\s*)'((?:[^'\\]|\\.)*)'/g;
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
/** The captions of a control: the <label> around it, the one whose `for` names its id, and, when no <label> wraps it, the caption just before it. @param {HtmlNode} control */
const labelsOf = (control) => {
  const labels = [];
  for (let node = control.parent; node; node = node.parent) if (node.tag === 'label') { labels.push(node); break; }
  const wrapped = labels.length > 0;
  const id = control.attrs.id ?? null;
  const boundId = control.attrs[':id'] ?? null;
  labels.push(...all.filter((label) => label.tag === 'label' && ((id !== null && label.attrs.for === id) || (boundId !== null && label.attrs[':for'] === boundId))));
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
/** The static texts an element shows, by the order of the rule above. @param {HtmlNode} node @returns {string[]} */
const shownTexts = (node) => {
  if (isPressable(node)) return labelCaptions(node);
  if (!isControl(node)) return [];
  const captions = labelsOf(node);
  if (captions.length) return captions.flatMap(labelCaptions);
  const row = rowCaptionOf(node);
  if (row) return labelCaptions(row);
  const placeholder = placeholderOf(node);
  return placeholder === null ? [] : [placeholder];
};

// A text as the check compares it: case aside, and each placeholder the same ({count} and {n} are both a value).
/** @param {string} text */
const comparable = (text) => text.toLowerCase().replace(/\{[^{}]*\}/g, '{}');
// A shown text as a name must hold it: without a closing ellipsis ("Choose file…" is said "Choose file") or a closing
// parenthesis ("Record gap ({unit})"; W3C: parenthetical text may be left out of the name), as `placeholderOf` reads one.
/** @param {string} caption */
const spoken = (caption) => comparable(caption).replace(/(?:\.\.\.|\u2026)$/u, '').replace(/\s*\([^()]*\)$/u, '');

test('every element named with aria-label or :aria-label keeps each static text it may show in its name (label in name)', () => {
  const controls = all.filter((node) => node.attrs[':aria-label'] || node.attrs['aria-label']);
  const misses = [];
  let pairs = 0;
  for (const control of controls) {
    const keys = control.attrs[':aria-label'] ? [...control.attrs[':aria-label'].matchAll(KEY)].map((match) => match[1]) : [control.attrs['aria-label']];
    if (!keys.length) continue;
    const captions = shownTexts(control);
    if (!captions.length) continue;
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
// so that its name comes from the caption and not from a second source that can drift from it (an aria-label beside a
// <span> that only looks like a caption). A control (an input that is not hidden, a select, a textarea, or a component
// that passes its name to one: a tag with a hyphen that carries aria-label, :aria-label, aria-labelledby or
// :aria-labelledby) is linked when one of these exists:
// - a <label> wraps it and shows text;
// - a <label> whose `for` is its `id`, or whose `:for` is the same expression as its `:id`, shows text;
// - its aria-labelledby names, by static ids, elements that exist and of which one shows a static text, or its
//   :aria-labelledby is the same expression as the `:id` of an element that shows a static text.
// The first test of this file keeps holding on top: a name given by aria-label holds the text its caption shows.
// An area is found by identity: the `data-setting` value of the control's nearest element that carries one, and, for a
// card that serves both modes, the mode of the nearest element shown under `mode === 'circular'` or `mode === 'linear'`
// (mode null: every control of that setting). A static parse cannot see a component's own template (js/components.js),
// a control built by a module, or the rows a v-for repeats (it reads the template once, which is what is fixed).
// Coverage grows by one row per area that is fixed; there is no exception list.
const LINKED_AREAS = [
  { setting: 'inputs', mode: 'circular' },
  { setting: 'record-names', mode: 'circular' },
  { setting: 'species-strain', mode: 'circular' },
  { setting: 'advanced-comparison', mode: 'linear' },
  { setting: 'legend', mode: null },
  { setting: 'plot-title', mode: null },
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
/** Whether an element shows text: a static caption or an interpolation of a value. @param {HtmlNode} node */
const showsText = (node) => labelCaptions(node).length > 0
  || node.children.some((child) => ('text' in child ? /\{\{[\s\S]*?\}\}/.test(child.text) : !NOT_CAPTION.has(child.tag) && showsText(child)));
/** How a control is linked to its caption, or null. @param {HtmlNode} control @returns {string | null} */
const linkOf = (control) => {
  for (let node = control.parent; node; node = node.parent) {
    if (node.tag === 'label') return showsText(node) ? 'wrapping <label>' : null;
  }
  const id = control.attrs.id ?? null;
  const boundId = control.attrs[':id']?.trim() ?? null;
  const bound = all.find((label) => label.tag === 'label' && ((id !== null && label.attrs.for === id) || (boundId !== null && label.attrs[':for']?.trim() === boundId)));
  if (bound) return showsText(bound) ? '<label for>' : null;
  const ids = (control.attrs['aria-labelledby'] ?? '').split(/\s+/).filter(Boolean);
  if (ids.length) {
    const named = ids.map((target) => all.find((node) => node.attrs.id === target));
    return named.every(Boolean) && named.some((node) => node && labelCaptions(node).length > 0) ? 'aria-labelledby' : null;
  }
  const boundIds = control.attrs[':aria-labelledby']?.trim();
  if (boundIds) return all.some((node) => node.attrs[':id']?.trim() === boundIds && labelCaptions(node).length > 0) ? ':aria-labelledby' : null;
  return null;
};
/** @param {LinkedArea} area */
const areaName = (area) => (area.mode ? `${area.setting} (${area.mode})` : area.setting);

for (const area of LINKED_AREAS) {
  test(`every control of the ${areaName(area)} area is linked to its caption`, () => {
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
