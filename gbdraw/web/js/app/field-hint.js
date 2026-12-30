// @ts-check
// A field's hint (its placeholder) and a select's shown option: the one owner
// of the room they take; and the one owner of showing a cut text whole: a
// field's hint, a select's shown option, and the text of an element marked
// `data-cut-text` (user content that may end with an ellipsis, such as the
// Session title in the header).
// - `v-hint-width` on the input or select of a `.hint-width-field` writes the
//   input's hint or the select's shown option (`fieldText`), or the text the
//   directive is given where it is the wider (a track slot field's automatic
//   value, which its cell shows over the field while it is empty; the hint
//   shows on focus), its classes (so
//   its padding, border and font) and the room its buttons take
//   (`--hint-button-room`) into the hidden copy beside it
//   (`[data-hint-width]`), whose width the field takes
//   (css/tailwind.input.css). The template writes the hint once, in
//   `:placeholder`, the options once, and the classes once, on the field. A
//   select follows the option it shows: it grows when a longer one is chosen,
//   so a row that wraps by its fields' widths keeps a short choice compact.
//   The copy takes the field's classes, so code that looks for the field finds
//   it by its own attribute, not by a class.
// - A number field's spin buttons, a search field's clear button, a text
//   field's suggestions arrow (its `list` names a datalist with an option it
//   can offer) and a select's arrow take room from its text (Chromium keeps
//   the clear button's room while the field is empty, OV-4010). That room is
//   measured once per kind and font; the hidden copy reserves it and the cut
//   check below subtracts it.
// - The directive collects the fields of a Vue flush before Vue patches them
//   (`beforeMount`, `beforeUpdate`), and the flush's first `mounted` or
//   `updated` hook writes the classes and button rooms of all of them in the
//   page (`writePendingRooms`): it reads every field's font, measures every
//   room not yet measured with one set of probes, then writes every copy's
//   classes and room, so no style read follows a write and the page restyles
//   once for them all. Each field's own hook then writes its copy's text,
//   measured in the font read before (`writeHintCopy`). Vue patches every
//   field of a component each time it renders, so a pass also runs when
//   nothing of a copy changed (a label edit): a pass reads a field's font
//   only while it has none for the field's classes and kind (`fieldFonts`),
//   and writes only what differs. Two changes of the font a field inherits
//   have a signal: a font size, through a probe in the copy, a box one em
//   high that a ResizeObserver watches (it also sees a field shown after it
//   was hidden); and a font family or size set through the root element's
//   attributes that the page's font rules key on (`ROOT_FONT_ATTRIBUTES`: the
//   language and the text style), which a MutationObserver watches. Either
//   drops the fonts kept and writes the copies again before the page is
//   painted (`rewriteHints`). The field's control runs no transition of its
//   font (css/tailwind.input.css), so the font read on a signal is the
//   field's final one. An inherited font weight or style, and a font family
//   set by a rule on an ancestor other than the root element, have no
//   signal: nothing on the page changes one while a hint field is mounted
//   (one field inherits its label's weight, which is fixed), and no media,
//   container or supports query sets a font family, or a weight or style on
//   a field (tests/web/field-hint.test.mjs).
// - `textFit` is the one judge of a cut text: the tooltip uses
//   it, and a browser check can import this module from the page to read the
//   same judgement.
// - A hint wider than its field, and a select's option wider than the select,
//   end with an ellipsis (`select, input:placeholder-shown` in
//   css/tailwind.input.css), as does a `truncate` text. While such a text is
//   cut and its field or element is under a hovering pointer or holds the
//   focus, one house tooltip (`.ui-tooltip`, placed by
//   utils/tooltip-placement.js) shows it whole (OV-4016). A row's text that no
//   focusable element holds is named by the row's own control through
//   `aria-describedby`, and shows while that control holds the keyboard focus. A text
//   that a field's own cell shows over the field while it is empty (a track
//   slot's automatic value) stands in for the field's hidden hint, under the
//   pointer too, while it is shown; once the field holds the focus the cell
//   hides it and the hint shows. Escape
//   hides it until the element is left; an Escape pressed in the element whose
//   own text it shows goes no further, one pressed elsewhere, or in a control
//   that only holds or describes the texts, goes on to its popup, list or
//   dialog. Screen
//   readers read the whole text from the placeholder, the option, the
//   element's text or the control's description, so the tooltip is
//   `aria-hidden`.
// app.js registers the directive and installs `FIELD_HINT_LISTENERS` on the window.

import { placeTooltip } from '../utils/tooltip-placement.js';

/** The custom property, on a hint's hidden copy, that holds the room its field's buttons take. */
const HINT_BUTTON_ROOM_PROPERTY = '--hint-button-room';

/**
 * The room a field with buttons loses to them, once measured, by its kind,
 * classes and font (a clear button grows with the font: 11 px at 10 px, 12 px at 11 px,
 * 15 px at 16 px in Chromium; spin buttons stay 15 px; a select's arrow 20 px; a
 * suggestions arrow 13.375 px at 10 px monospace).
 * @type {Map<string, number>}
 */
const buttonRooms = new Map();
/** @type {CanvasRenderingContext2D | null} */
let context = null;

/**
 * The fonts of a field, as its computed style gives them: `font`, which the
 * button-room probes take, and the font a canvas measures its texts in.
 * @typedef {{ font: string, canvasFont: string }} FieldFonts
 */

/**
 * @param {CSSStyleDeclaration} style
 * @returns {FieldFonts}
 */
const fontsOf = (style) => ({ font: style.font, canvasFont: `${style.fontStyle} ${style.fontWeight} ${style.fontSize} ${style.fontFamily}` });

/**
 * The width of a text in a canvas font (`FieldFonts`).
 * @param {string} canvasFont
 * @param {string} text
 * @returns {number}
 */
const textWidth = (canvasFont, text) => {
  context ??= document.createElement('canvas').getContext('2d');
  if (!context) return 0;
  // Kerned as the page lays out its text (`font-kerning: auto`): a canvas left at `auto` does not kern a
  // Japanese text of three or more characters in Chromium, so a Japanese option that its select holds whole measured
  // a pixel wider than its room.
  context.fontKerning = 'normal';
  context.font = canvasFont;
  return context.measureText(text).width;
};

/**
 * The probes that measure one button room once they are laid out, and the
 * room they give then.
 * @typedef {{ probes: HTMLElement[], room: () => number }} RoomProbes
 */

/**
 * The width a select's arrow takes from its shown option: the width a select
 * sized to one long option, of the field's classes and font, gains over the
 * same select without its arrow (`appearance: none`). Both lay out the
 * option's text alike (Chromium rounds it up to a whole pixel), so the
 * difference is exact; it is 0 for a select whose classes draw no arrow.
 * @param {HTMLSelectElement} field
 * @param {string} font
 * @returns {RoomProbes}
 */
const arrowProbes = (field, font) => {
  const probes = ['', 'none'].map((appearance) => {
    const probe = document.createElement('select');
    probe.className = field.className;
    Object.assign(probe.style, { position: 'absolute', visibility: 'hidden', width: 'auto', minWidth: '0', font, appearance });
    const option = document.createElement('option');
    option.textContent = '1'.repeat(40);
    probe.append(option);
    return probe;
  });
  const room = () => {
    const [shown, bare] = probes.map((probe) => probe.getBoundingClientRect().width);
    return Math.max(0, shown - bare);
  };
  return { probes, room };
};

/**
 * The datalist whose suggestions a field offers, or null: the one its `list`
 * names, while it holds an option the browser can offer (enabled, with a
 * value); without one the browser shows no suggestions arrow.
 * @param {HTMLInputElement | HTMLSelectElement} field
 * @returns {HTMLDataListElement | null}
 */
const offeredList = (field) => {
  const list = field instanceof HTMLInputElement ? field.list : null;
  return list && [...list.options].some((option) => !option.disabled && option.value !== '') ? list : null;
};

/**
 * The steps of one pixel in the layout unit of CSS boxes (1/64 px):
 * `scrollProbes` reads a button's room to that unit, and `textFit` counts a text
 * as cut when it is wider than its room by more than one unit.
 */
const LAYOUT_STEPS = 64;

/**
 * The scroll width a long value gains in an input of the field's kind, and
 * with its datalist, over a text input of the same width, classes and font
 * without one. A scroll width is a whole number of pixels and a button's room
 * need not be (a suggestions arrow takes 13.375 px at 10 px monospace), so
 * the pairs of probes start their text at each 1/64 of one pixel
 * (`text-indent`): the whole-pixel readings of a width stepped over one pixel
 * sum to 64 times the width, rounded down (Hermite's identity), so the
 * gains' mean is the room to 1/64 px. All probes are laid out at once.
 * @param {HTMLInputElement} field
 * @param {string} font
 * @param {HTMLDataListElement | null} list
 * @returns {RoomProbes}
 */
const scrollProbes = (field, font, list) => {
  const pairs = Array.from({ length: LAYOUT_STEPS }, (_, step) => [{ type: field.type, list }, { type: 'text', list: null }]
    .map(({ type, list: probeList }) => {
      const probe = document.createElement('input');
      probe.type = type;
      if (probeList) probe.setAttribute('list', probeList.id);
      probe.className = field.className;
      Object.assign(probe.style, {
        position: 'absolute', visibility: 'hidden', width: '64px', font, textIndent: `${step / LAYOUT_STEPS}px`
      });
      probe.value = '1'.repeat(40);
      return probe;
    }));
  const room = () => Math.max(0, pairs.reduce((sum, [kind, text]) => sum + kind.scrollWidth - text.scrollWidth, 0) / LAYOUT_STEPS);
  return { probes: pairs.flat(), room };
};

/**
 * Whether a field has buttons: a number field, a search field, a field that
 * offers suggestions (its `offeredList`) or a select.
 * @param {HTMLInputElement | HTMLSelectElement} field
 * @param {HTMLDataListElement | null} list
 * @returns {boolean}
 */
const hasButtons = (field, list) => field instanceof HTMLSelectElement || list !== null
  || field.type === 'number' || field.type === 'search';

/**
 * The button room of a field in a font, by its key in `buttonRooms`, with what
 * its probes take.
 * @typedef {{ key: string, field: HTMLInputElement | HTMLSelectElement, font: string, list: HTMLDataListElement | null }} RoomRequest
 */

/**
 * The button room a field has in a font (`buttonRooms`'s key: its kind, with
 * its datalist arrow, its classes and the font), or null for a field without
 * buttons.
 * @param {HTMLInputElement | HTMLSelectElement} field
 * @param {HTMLDataListElement | null} list the field's `offeredList`
 * @param {string} font
 * @returns {RoomRequest | null}
 */
const roomRequest = (field, list, font) => (hasButtons(field, list)
  ? { key: `${list ? `${field.type} list` : field.type} ${field.className} ${font}`, field, font, list } : null);

/**
 * The widths fields' buttons take from their texts (0 for a field without
 * buttons): a number field's spin buttons, a search field's clear button, a
 * suggestions arrow (`offeredList`), a select's arrow. For an input it is the
 * scroll width a long value gains in a field of that kind and datalist over a
 * text field of the same width and font without one (0 where the browser
 * takes none). The probes take the field's classes and its computed font,
 * which may come from where the field sits (`font: inherit`). Measured once
 * per kind, datalist arrow, classes and font (`roomRequest`): the classes
 * decide whether the buttons show (an automatic-value field has no spin
 * buttons, css/tailwind.input.css). The rooms not yet measured are measured
 * together: their probes are put in the page at once, read, and removed.
 * @param {ReadonlyArray<RoomRequest | null>} requests
 * @returns {number[]}
 */
const buttonRoomsOf = (requests) => {
  /** @type {Map<string, RoomRequest>} */
  const missing = new Map();
  for (const request of requests) if (request && !buttonRooms.has(request.key)) missing.set(request.key, request);
  const measured = [...missing.values()].map(({ key, field, font, list }) => ({
    key, ...(field instanceof HTMLSelectElement ? arrowProbes(field, font) : scrollProbes(field, font, list))
  }));
  const probes = measured.flatMap((probe) => probe.probes);
  if (probes.length) document.body.append(...probes);
  for (const { key, room } of measured) buttonRooms.set(key, room());
  probes.forEach((probe) => probe.remove());
  return requests.map((request) => (request ? /** @type {number} */ (buttonRooms.get(request.key)) : 0));
};

/**
 * The text a field takes its width from: an input's hint, a select's shown
 * option.
 * @param {HTMLInputElement | HTMLSelectElement} field
 * @returns {string}
 */
const fieldText = (field) => (field instanceof HTMLSelectElement
  ? (field.selectedOptions[0]?.textContent ?? '').trim()
  : field.placeholder);

/** @typedef {{ value: unknown }} HintWidthBinding */

/**
 * A field of the running flush that the pass has not read yet: the binding of
 * its latest patch and the number of its patches (Vue patches a field twice in
 * a flush when its component is queued again; each patch has its own hook).
 * @typedef {{ binding: HintWidthBinding, hooks: number }} PendingCopy
 */

/**
 * The fields of the running Vue flush that the pass has not read yet.
 * @type {Map<HTMLInputElement | HTMLSelectElement, PendingCopy>}
 */
const pendingCopies = new Map();

/** @typedef {HTMLInputElement | HTMLSelectElement} HintField */

/**
 * A field the directive keeps while it is mounted beside its copy: the binding
 * of its latest pass (`rewriteHints` writes its text from it), the probe in
 * its copy whose box follows the copy's font size, and the fonts last read for
 * the classes and kind in `fontKey` (null until a pass needs them, and after
 * an inherited font change).
 * @typedef {{ binding: HintWidthBinding, probe: HTMLElement, fonts: FieldFonts | null, fontKey: string }} MountedHint
 */

/** @type {Map<HintField, MountedHint>} */
const mountedHints = new Map();
/** @type {WeakMap<Element, HintField>} */
const fieldOfProbe = new WeakMap();

/**
 * The attributes of the root element that the page's font rules depend on
 * (`:root:lang(…)` sets a font family, `:root[data-ui-text-style]` the
 * smallest font size and the letter spacing); a change of one drops every
 * kept font. A class of the root element, and a font set on another
 * ancestor, are not watched: no font rule keys on such a class, and no such
 * font changes but in size, which the probe carries.
 */
export const ROOT_FONT_ATTRIBUTES = Object.freeze(['lang', 'data-ui-text-style']);

/** @param {HintField} field */
const fontKeyOf = (field) => `${field.type} ${field.className}`;

/**
 * A field's fonts: those kept for its classes and kind, else read from its
 * computed style and kept.
 * @param {HintField} field
 * @returns {FieldFonts}
 */
const fieldFonts = (field) => {
  const mounted = mountedHints.get(field);
  const fontKey = fontKeyOf(field);
  if (mounted && mounted.fonts && mounted.fontKey === fontKey) return mounted.fonts;
  const fonts = fontsOf(getComputedStyle(field));
  if (mounted) Object.assign(mounted, { fonts, fontKey });
  return fonts;
};

/**
 * What a field's hidden copy is to hold, read before any copy is written: its
 * classes, the button room it needs (`roomRequest`) and the fonts of its texts
 * (null where it needs none: no buttons, no given text).
 * @typedef {{ copy: HTMLElement, className: string, room: RoomRequest | null, fonts: FieldFonts | null }} HintCopyRead
 */

/**
 * @param {HintField} field
 * @param {HintWidthBinding} binding
 * @returns {HintCopyRead | null} null for a field that is not beside a copy
 */
const readHintCopy = (field, binding) => {
  const cell = field.parentElement;
  const copy = cell && cell.classList.contains('hint-width-field') ? cell.querySelector(':scope > [data-hint-width]') : null;
  if (!(copy instanceof HTMLElement)) return null;
  const list = offeredList(field);
  const fonts = typeof binding.value === 'string' && binding.value || hasButtons(field, list) ? fieldFonts(field) : null;
  return { copy, className: field.className, room: fonts && roomRequest(field, list, fonts.font), fonts };
};

/**
 * Write a copy's text, the copy's first child, before its probe.
 * @param {HintField} field
 * @param {HintCopyRead} read
 * @param {HintWidthBinding} binding
 */
const writeHintText = (field, read, binding) => {
  const own = fieldText(field);
  const given = typeof binding.value === 'string' ? binding.value : '';
  // A given text had its font read with the room (`readHintCopy`).
  const text = given && read.fonts !== null && textWidth(read.fonts.canvasFont, given) > textWidth(read.fonts.canvasFont, own) ? given : own;
  const node = read.copy.firstChild;
  if (!(node instanceof Text)) read.copy.prepend(text);
  else if (node.data !== text) node.data = text;
};

/** @type {{ size: ResizeObserver, root: MutationObserver } | null} */
let fontObservers = null;

/**
 * Drop the kept fonts of the fields in the page and write their copies again
 * as a pass does: read all, then write. It runs where an inherited font
 * changed: in a ResizeObserver callback (after layout, before paint) or a
 * MutationObserver callback (before the page renders). Every kept field is in
 * the page then: Vue takes a field out of the page and runs its `unmounted`
 * hook (`forgetHint`) in one flush, which neither callback can come between.
 * @param {ReadonlyArray<HintField>} fields
 */
const rewriteHints = (fields) => {
  /** @type {Array<[HintField, HintWidthBinding]>} */
  const shown = [];
  for (const field of fields) {
    const mounted = mountedHints.get(field);
    if (!mounted) continue;
    mounted.fonts = null;
    shown.push([field, mounted.binding]);
  }
  writeCopyRooms(shown).forEach((read, index) => { if (read) writeHintText(shown[index][0], read, shown[index][1]); });
};

/** The observers of the inherited font, made with the first mounted field. */
const observeFonts = () => {
  if (fontObservers) return fontObservers;
  const size = new ResizeObserver((entries) => rewriteHints(entries.flatMap(({ target }) => {
    const field = fieldOfProbe.get(target);
    return field ? [field] : [];
  })));
  const root = new MutationObserver(() => rewriteHints([...mountedHints.keys()]));
  root.observe(document.documentElement, { attributes: true, attributeFilter: [...ROOT_FONT_ATTRIBUTES] });
  fontObservers = { size, root };
  return fontObservers;
};

/**
 * Keep a field beside its copy with its latest binding; the first time, put
 * the probe of its font size in its copy (one em high, no width, out of the
 * copy's flow, so the copy's width and text stay as they are) and watch it.
 * @param {HintField} field
 * @param {HintCopyRead} read
 * @param {HintWidthBinding} binding
 */
const keepHint = (field, read, binding) => {
  const mounted = mountedHints.get(field);
  if (mounted) {
    mounted.binding = binding;
    return;
  }
  const probe = document.createElement('span');
  Object.assign(probe.style, { position: 'absolute', width: '0', height: '1em' });
  read.copy.append(probe);
  fieldOfProbe.set(probe, field);
  mountedHints.set(field, { binding, probe, fonts: read.fonts, fontKey: fontKeyOf(field) });
  observeFonts().size.observe(probe);
};

/**
 * A field's `unmounted` hook: stop watching its probe and drop what is kept.
 * @param {HintField} field
 */
const forgetHint = (field) => {
  const mounted = mountedHints.get(field);
  if (!mounted) return;
  observeFonts().size.unobserve(mounted.probe);
  mountedHints.delete(field);
};

/**
 * Read the copies of fields with their bindings (`readHintCopy`), measure the
 * rooms they need (`buttonRoomsOf`), then write each copy's room and classes
 * where they differ and keep the field (`keepHint`).
 * @param {ReadonlyArray<[HintField, HintWidthBinding]>} fields
 * @returns {Array<HintCopyRead | null>}
 */
const writeCopyRooms = (fields) => {
  const reads = fields.map(([field, binding]) => readHintCopy(field, binding));
  const rooms = buttonRoomsOf(reads.map((read) => read && read.room));
  reads.forEach((read, index) => {
    if (!read) return;
    const { copy, className } = read;
    const room = `${rooms[index]}px`;
    if (copy.style.getPropertyValue(HINT_BUTTON_ROOM_PROPERTY) !== room) copy.style.setProperty(HINT_BUTTON_ROOM_PROPERTY, room);
    if (copy.className !== className) copy.className = className;
    keepHint(fields[index][0], read, fields[index][1]);
  });
  return reads;
};

/**
 * A field's read from the pass (null for a field not beside a copy) and the
 * number of its hooks still to come, each of which writes its text.
 * @typedef {{ read: HintCopyRead | null, hooks: number }} PendingText
 */

/**
 * The fields whose copies have their classes and room, with the hooks of the
 * flush that are still to write their text.
 * @type {Map<HTMLInputElement | HTMLSelectElement, PendingText>}
 */
const pendingTexts = new Map();

/**
 * Write the classes and button rooms of the copies of the flush's fields that
 * are in the page (`pendingCopies`) with their latest bindings
 * (`writeCopyRooms`), and leave each field's read with its number of hooks in
 * `pendingTexts`. A field that is not in the page is left in `pendingCopies`
 * for its own first hook, which drops it.
 * @param {HintField} field the field of the hook that calls it
 */
const writePendingRooms = (field) => {
  const fields = [...pendingCopies].filter(([pending]) => pending.isConnected);
  pendingCopies.delete(field);
  for (const [pending] of fields) pendingCopies.delete(pending);
  const reads = writeCopyRooms(fields.map(([pending, { binding }]) => [pending, binding]));
  reads.forEach((read, index) => { pendingTexts.set(fields[index][0], { read, hooks: fields[index][1].hooks }); });
};

/**
 * A field's `mounted` or `updated` hook: the first of a flush writes the
 * classes and rooms of every pending field (`writePendingRooms`); each hook of
 * a field the pass read writes its text from its own binding, the last
 * dropping the field's read. The text is the field's own (`fieldText`), read
 * here, after the hooks Vue runs before this one on the field (a `v-model`
 * chooses a select's option in its own), or the directive's value (a string),
 * whichever is the wider in the field's font, so the field holds both whole. It
 * needs no style read: the font was read with the room. A field patched twice
 * in a flush has two hooks, the last writing its last patch's text.
 * @param {HTMLInputElement | HTMLSelectElement} field
 * @param {HintWidthBinding} binding
 */
const writeHintCopy = (field, binding) => {
  if (pendingCopies.has(field)) writePendingRooms(field);
  const pending = pendingTexts.get(field);
  if (!pending) return;
  pending.hooks -= 1;
  if (!pending.hooks) pendingTexts.delete(field);
  const { read } = pending;
  if (!read) throw new Error('v-hint-width needs its field in a .hint-width-field beside a [data-hint-width] copy.');
  writeHintText(field, read, binding);
};

/**
 * A field's `beforeMount` or `beforeUpdate` hook: it keeps the patch's binding
 * and counts the patch.
 * @param {HTMLInputElement | HTMLSelectElement} field
 * @param {HintWidthBinding} binding
 */
const collectCopy = (field, binding) => {
  pendingCopies.set(field, { binding, hooks: (pendingCopies.get(field)?.hooks ?? 0) + 1 });
};

// `v-hint-width` on the input or select of a `.hint-width-field`; its value,
// when given, is a second text the field holds whole beside its own. Vue calls
// every `beforeMount` and `beforeUpdate` of a flush while it patches, and the
// `mounted` and `updated` hooks after it has patched them all.
export const hintWidth = {
  beforeMount: collectCopy,
  beforeUpdate: collectCopy,
  mounted: writeHintCopy,
  updated: writeHintCopy,
  unmounted: forgetHint
};

/**
 * A shown text's width against the room for it, and whether it is cut (wider
 * than the room by more than one layout unit, `LAYOUT_STEPS`).
 * @typedef {{ text: string, width: number, room: number, cut: boolean }} TextFit
 */

/**
 * The text an element shows and its width: a field's hint while it is shown
 * (no value), a select's shown option, or an element's text (with its icons,
 * as laid out); null when it shows none. An element that shows only the start
 * of a text, whose end shows whole beside it (a file chip's name, D-16), names
 * the whole text in its `data-cut-text`: the tooltip shows that text while the
 * start is cut.
 * @param {Element} element
 * @returns {{ text: string, width: number } | null}
 */
const shownText = (element) => {
  if (element instanceof HTMLInputElement) {
    return element.placeholder && element.matches(':placeholder-shown')
      ? { text: element.placeholder, width: textWidth(fontsOf(getComputedStyle(element)).canvasFont, element.placeholder) } : null;
  }
  if (element instanceof HTMLSelectElement) {
    const text = fieldText(element);
    return text ? { text, width: textWidth(fontsOf(getComputedStyle(element)).canvasFont, text) } : null;
  }
  const shown = (element.textContent ?? '').replace(/\s+/g, ' ').trim();
  if (!shown) return null;
  const text = element.getAttribute('data-cut-text') || shown;
  const range = document.createRange();
  range.selectNodeContents(element);
  return { text, width: range.getBoundingClientRect().width };
};

/**
 * The fit of the text an element shows (`shownText`), or null while it shows
 * none or is not rendered. The room is the element's border box less its
 * borders, its padding and a field's buttons (`buttonRoomsOf`). It starts from the
 * unrounded border box (`getBoundingClientRect`), not from `clientWidth`, which
 * is rounded to whole pixels and which browsers count differently for a field:
 * with its padding (Chromium 156) or without it (Chromium 159).
 * @param {Element} element
 * @returns {TextFit | null}
 */
export const textFit = (element) => {
  if (!element.isConnected || element.getClientRects().length === 0) return null;
  const shown = shownText(element);
  if (!shown) return null;
  const style = getComputedStyle(element);
  const [buttons] = buttonRoomsOf([element instanceof HTMLInputElement || element instanceof HTMLSelectElement
    ? roomRequest(element, offeredList(element), style.font) : null]);
  const room = element.getBoundingClientRect().width
    - parseFloat(style.borderLeftWidth) - parseFloat(style.borderRightWidth)
    - parseFloat(style.paddingLeft) - parseFloat(style.paddingRight)
    - buttons;
  return { ...shown, room, cut: shown.width > room + 1 / LAYOUT_STEPS };
};

// The elements whose own shown text the tooltip can show whole: a field with a
// hint, a select, and an element marked `data-cut-text` (a user text, such as a
// file name or a record ID, that may end with an ellipsis).
const OWN_TEXT = 'input[placeholder], select, [data-cut-text]';

// The controls that hold the texts within them on keyboard focus even out of
// the Tab order (tabindex -1): HTML's controls and the ARIA roles of one
// control (WAI-ARIA 1.2 widget roles, not a composite or a panel), as a
// roving tabindex focuses them with the arrow keys (a drawing tab that is not
// selected). An element that is focusable only by tabindex -1 and is no
// control (a dialog, a heading or an error that takes the focus when it
// opens) holds none: a dialog opened from the keyboard shows no tooltip.
export const KEYBOARD_CONTROL = ['button', 'a[href]', 'input', 'select', 'textarea', 'summary',
  ...['button', 'checkbox', 'gridcell', 'link', 'menuitem', 'menuitemcheckbox', 'menuitemradio', 'option', 'radio',
    'switch', 'tab', 'treeitem'].map((role) => `[role="${role}"]`)].join(', ');

/**
 * The `data-cut-text` elements that an element's `aria-describedby` names: a
 * row's own control (a Remove button, a checkbox, a search field) names the
 * row's user text that has no focusable element of its own, so the focused
 * control shows it whole and a screen reader reads it with the control.
 * @param {Element} element
 * @returns {Element[]}
 */
const describedCutTexts = (element) => (element.getAttribute('aria-describedby') ?? '').split(/\s+/)
  .flatMap((id) => {
    const described = id ? document.getElementById(id) : null;
    return described?.matches('[data-cut-text]') ? [described] : [];
  });

/**
 * Whether a field's cell draws the text over the field: the text is shown, in a
 * layer of the cell placed over the field (`position: absolute`), as a track
 * slot's automatic value, or the Features list record picker's chosen record
 * name over its select, whose own text is hidden. A text laid out beside the
 * field in its cell (a record order row's label) is not drawn over it.
 * @param {HTMLInputElement | HTMLSelectElement} field
 * @param {Element} text
 * @returns {boolean}
 */
const drawnOver = (field, text) => {
  const layer = [...(field.parentElement?.children ?? [])].find((child) => child !== field && child.contains(text));
  return layer !== undefined && getComputedStyle(layer).position === 'absolute' && text.getClientRects().length > 0;
};

/**
 * A text a holder can show whole (`heldCutTexts`), and whether it is the
 * holder's own text (`own`) rather than one it holds or describes.
 * @typedef {{ element: Element, own: boolean }} HeldCutText
 */

/**
 * The texts a holder shows whole while they are cut: its own text (a field, a
 * select, a `data-cut-text` element) or the `data-cut-text` elements it holds;
 * and, while it holds the keyboard focus, those it describes (`describedCutTexts`). A
 * control under the pointer shows only its own text: its title, if any, names
 * the control. A field's (an input's or a select's) own text is, while one is
 * shown, the `data-cut-text` it describes that its cell draws over it
 * (`drawnOver`: a track slot's automatic value over the field's hidden hint, a
 * chosen record's name over the picker's hidden option), under the pointer too.
 * @param {Element} holder
 * @param {boolean} focus
 * @returns {HeldCutText[]}
 */
const heldCutTexts = (holder, focus) => {
  const field = holder instanceof HTMLInputElement || holder instanceof HTMLSelectElement ? holder : null;
  const described = field || focus ? describedCutTexts(holder) : [];
  const over = field ? described.filter((text) => drawnOver(field, text)) : [];
  const own = over.length ? over : (holder.matches(OWN_TEXT) ? [holder] : []);
  return [
    ...own.map((element) => ({ element, own: true })),
    ...[...(own.length ? [] : holder.querySelectorAll('[data-cut-text]')), ...(focus ? described.filter((text) => !over.includes(text)) : [])]
      .map((element) => ({ element, own: false }))
  ];
};

/**
 * The element whose cut text the tooltip shows for an event's target: the
 * field, the select, or the `data-cut-text` element it is in; else, for a
 * focusable target (a row, a button, a checkbox), itself or its label when it
 * holds `data-cut-text` elements, or, under the keyboard focus, when it describes one;
 * a control out of the Tab order (`KEYBOARD_CONTROL`) only under the keyboard
 * focus; null otherwise.
 * @param {EventTarget | null} target
 * @param {boolean} [focus] Whether the target holds the keyboard focus (not the pointer).
 * @returns {Element | null}
 */
export const cutTextHolder = (target, focus = false) => {
  if (!(target instanceof Element)) return null;
  const own = target.closest(OWN_TEXT);
  if (own || !(target instanceof HTMLElement) || (target.tabIndex < 0 && !(focus && target.matches(KEYBOARD_CONTROL)))) return own;
  const labels = target instanceof HTMLInputElement ? [...(target.labels ?? [])] : [];
  return [target, ...labels].find((holder) => heldCutTexts(holder, focus).length > 0) ?? null;
};

/**
 * The whole text the tooltip shows for a holder (`cutTextHolder`), or null
 * while none of its texts is cut: each cut text it holds (`heldCutTexts`), one
 * per line in page order (a Sequence search hit row whose query and record are
 * both cut shows both).
 * @param {Element} holder
 * @param {boolean} focus
 * @returns {string | null}
 */
const cutText = (holder, focus) => {
  const texts = heldCutTexts(holder, focus).flatMap(({ element }) => {
    const fit = textFit(element);
    return fit?.cut ? [fit.text] : [];
  });
  return texts.length ? texts.join('\n') : null;
};

// The element under a hovering (not touch) pointer, the element that holds the
// focus (its holder is worked out each time the tooltip is shown: a control's
// own change can render the text it describes after the focus came), whether
// that focus came from the keyboard, and the element whose tooltip Escape hid.
/** @type {Element | null} */
let pointed = null;
/** @type {Element | null} */
let focusTarget = null;
let focusedByKeyboard = false;
/** @type {Element | null} */
let dismissed = null;
// The tooltip and the element whose text it shows, while it is shown.
/** @type {{ element: HTMLDivElement, holder: Element } | null} */
let shown = null;

const hide = () => {
  shown?.element.remove();
  shown = null;
};

/**
 * Show the whole text of the pointed or focused element while its text is
 * cut, placed at the element; hide it otherwise.
 */
const showCutText = () => {
  const focused = cutTextHolder(focusTarget, focusedByKeyboard);
  if (dismissed && dismissed !== pointed && dismissed !== focused) dismissed = null;
  /** @type {ReadonlyArray<[Element | null, boolean]>} */
  const holders = [[pointed, false], [focused, focusedByKeyboard]];
  for (const [holder, focus] of holders) {
    const whole = holder && holder !== dismissed ? cutText(holder, focus) : null;
    if (!holder || whole === null) continue;
    if (!shown) {
      const element = document.createElement('div');
      element.className = 'ui-tooltip is-whole-text';
      element.setAttribute('role', 'tooltip');
      element.setAttribute('aria-hidden', 'true');
      document.body.append(element);
      shown = { element, holder };
    }
    shown.holder = holder;
    if (shown.element.textContent !== whole) shown.element.textContent = whole;
    Object.assign(shown.element.style, placeTooltip(holder.getBoundingClientRect(), shown.element, window.innerWidth));
    return;
  }
  hide();
};

/** @param {Event} event */
const onPointerOver = (event) => {
  pointed = /** @type {PointerEvent} */ (event).pointerType === 'touch' ? null : cutTextHolder(event.target);
  showCutText();
};
/** @param {Event} event */
const onPointerOut = (event) => {
  // Moving between the parts of one element (the Session title's pencil and
  // its text) does not leave it.
  const holder = cutTextHolder(event.target);
  if (holder === pointed && cutTextHolder(/** @type {PointerEvent} */ (event).relatedTarget) !== holder) pointed = null;
  showCutText();
};
/** @param {Event} event */
const onFocusIn = (event) => {
  // A described text shows on keyboard focus only (`:focus-visible`): a click
  // also focuses a button or a checkbox, and its title would show as well.
  focusTarget = event.target instanceof Element ? event.target : null;
  focusedByKeyboard = focusTarget !== null && focusTarget.matches(':focus-visible');
  showCutText();
};
/** @param {Event} event */
const onFocusOut = (event) => {
  if (event.target === focusTarget) focusTarget = null;
  showCutText();
};
// After a key or a press, the page may have removed the element (a dialog that
// closed) without a pointerout or focusout, or rendered a text that the focused
// control describes (a radio that the arrow keys checked): check again once it
// has rendered.
const recheckLater = () => { requestAnimationFrame(showCutText); };
/** @param {Event} event */
const onKeyDown = (event) => {
  const key = /** @type {KeyboardEvent} */ (event);
  if (key.key === 'Escape' && !key.isComposing && shown) {
    // Escape hides the shown tooltip. Pressed in the element whose own text it
    // shows (a field's hint, a select's option, a cut text), it goes no
    // further, as a help tip's does. Pressed elsewhere (the tooltip shows for
    // the element under the pointer), or in a control whose tooltip shows only
    // texts it holds or describes (a History row's values, a search field's
    // status line), it also reaches the popup, list or dialog it was meant for.
    const holder = shown.holder;
    if (cutTextHolder(event.target, true) === holder
      && heldCutTexts(holder, false).some(({ element, own }) => own && textFit(element)?.cut)) event.stopPropagation();
    dismissed = shown.holder;
    hide();
    return;
  }
  recheckLater();
};
const onPlaceChange = () => { if (shown) showCutText(); };

/**
 * The window listeners of the cut text's tooltip: [type, listener, capture].
 * Escape is taken in the capture phase, before a dialog around the element.
 * Scrolls of any element are seen in the capture phase.
 * @type {ReadonlyArray<[string, (event: Event) => void, boolean]>}
 */
export const FIELD_HINT_LISTENERS = Object.freeze([
  ['pointerover', onPointerOver, false],
  ['pointerout', onPointerOut, false],
  ['focusin', onFocusIn, false],
  ['focusout', onFocusOut, false],
  ['input', showCutText, false],
  ['keydown', onKeyDown, true],
  ['pointerdown', recheckLater, false],
  ['scroll', onPlaceChange, true],
  ['resize', onPlaceChange, false]
]);
