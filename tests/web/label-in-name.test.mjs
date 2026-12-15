// WCAG 2.5.3 label in name (OV-4403, OV-4415, OV-4433): a control named with
// aria-label or :aria-label keeps its visible caption in that name, so a speech-input user who
// says the caption they see reaches the control. The caption is the <label> that
// wraps the control, the one whose `for` names the control's id, or, for a
// control no <label> wraps, the caption just before it: a <label> or an element
// of a caption class of the type scale (`input-label`, `linear-primary-label`)
// written above its field. Its text is the static text of the caption and of its
// descendants (not a control, a help tip, a setting note or a conditional chip):
// each {{ t('...') }} key and each word written outside an interpolation (an
// untranslated caption such as 'DPI', a <label for> beside its select); every
// t('...') key of the name, or a static name, holds it (case aside). A caption that
// shows a value (a record name) is not static and not read here. The rule has no
// exception list.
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

const KEY = /\bt\('((?:[^'\\]|\\.)*)'/g;
/** @param {HtmlNode} node */
const elements = (node) => /** @type {HtmlNode[]} */ (node.children.filter((child) => !('text' in child)));
/** @param {HtmlNode} node */
const hasText = (node) => node.children.some((child) => 'text' in child && child.text.trim());
// Inside a caption, the elements whose text is not the caption: the controls (a <select>'s options), a help tip, a
// setting note, and an element shown only under a condition (a chip such as 'Auto').
const NOT_CAPTION = new Set(['input', 'select', 'textarea', 'option', 'button', 'help-tip', 'setting-note']);
/** @param {HtmlNode} node */
const conditional = (node) => ['v-if', 'v-else-if', 'v-else', 'v-show'].some((name) => name in node.attrs);
// The parts of a text node in their order: each {{ t('...') }} key, and each run of static text outside an
// interpolation that holds a letter or a digit (an untranslated caption such as 'DPI').
const INTERPOLATION = /\{\{[\s\S]*?\}\}/g;
/** @param {string} text @returns {string[]} */
const captionParts = (text) => {
  const parts = [];
  let last = 0;
  for (const match of text.matchAll(INTERPOLATION)) {
    parts.push(text.slice(last, match.index));
    const key = /^\{\{\s*t\('((?:[^'\\]|\\.)*)'\)\s*\}\}$/.exec(match[0]);
    if (key) parts.push({ key: key[1] });
    last = match.index + match[0].length;
  }
  parts.push(text.slice(last));
  return parts.flatMap((part) => (typeof part === 'string' ? (/[\p{L}\p{N}]/u.test(part) ? [part.trim()] : []) : [part.key]));
};
/** The static captions a caption element shows in its text and in that of its descendants, joined; null when it shows none. @param {HtmlNode} label */
const labelCaption = (label) => {
  /** @param {HtmlNode} node @returns {string[]} */
  const keysOf = (node) => node.children.flatMap((child) => {
    if ('text' in child) return captionParts(child.text);
    return NOT_CAPTION.has(child.tag) || conditional(child) ? [] : keysOf(child);
  });
  const keys = keysOf(label);
  return keys.length ? keys.join(' ') : null;
};
/** @param {HtmlNode} node @returns {HtmlNode[]} */
const descendants = (node) => elements(node).flatMap((child) => [child, ...descendants(child)]);

const root = parse(html);
const all = descendants(root);
/** A control of a form. @param {HtmlNode} node */
const isControl = (node) => ['input', 'select', 'textarea'].includes(node.tag);
/**
 * A caption element: a <label>, or an element whose class is a caption class of the type scale. A <label> that wraps
 * a control or names one with `for` is that control's caption, never the caption of the control after it.
 * @param {HtmlNode | undefined} node
 */
const isCaption = (node) => Boolean(node && (node.tag === 'label'
  ? !descendants(node).some(isControl) && !('for' in node.attrs) && !(':for' in node.attrs)
  : /(?:^|\s)(?:input-label|linear-primary-label)(?:\s|$)/.test(node.attrs.class ?? '')));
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

test('every control named with aria-label or :aria-label keeps its visible caption in its name (label in name)', () => {
  const controls = all.filter((node) => isControl(node) && (node.attrs[':aria-label'] || node.attrs['aria-label']));
  const misses = [];
  let pairs = 0;
  for (const control of controls) {
    const keys = control.attrs[':aria-label'] ? [...control.attrs[':aria-label'].matchAll(KEY)].map((match) => match[1]) : [control.attrs['aria-label']];
    if (!keys.length) continue;
    for (const caption of labelsOf(control).map(labelCaption).filter((text) => text !== null)) {
      pairs += 1;
      for (const key of keys) {
        if (!key.toLowerCase().includes(caption.toLowerCase())) misses.push(`line ${lineOf(control.at)}: "${key}" lacks its label "${caption}"`);
      }
    }
  }
  assert.ok(pairs > 160, `the scan pairs the captioned controls of index.html (${pairs})`);
  assert.deepEqual(misses, []);
});
