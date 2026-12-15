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
//   check below subtracts it. `textFit` is the one judge of a cut text: the tooltip uses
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
 * The width of a text in a field's or element's font.
 * @param {Element} element
 * @param {string} text
 * @returns {number}
 */
const textWidth = (element, text) => {
  context ??= document.createElement('canvas').getContext('2d');
  if (!context) return 0;
  const style = getComputedStyle(element);
  context.font = `${style.fontStyle} ${style.fontWeight} ${style.fontSize} ${style.fontFamily}`;
  return context.measureText(text).width;
};

/**
 * The width a select's arrow takes from its shown option: the width a select
 * sized to one long option, of the field's classes and font, gains over the
 * same select without its arrow (`appearance: none`). Both lay out the
 * option's text alike (Chromium rounds it up to a whole pixel), so the
 * difference is exact; it is 0 for a select whose classes draw no arrow.
 * @param {HTMLSelectElement} field
 * @param {string} font
 * @returns {number}
 */
const arrowRoom = (field, font) => {
  const probes = ['', 'none'].map((appearance) => {
    const probe = document.createElement('select');
    probe.className = field.className;
    Object.assign(probe.style, { position: 'absolute', visibility: 'hidden', width: 'auto', minWidth: '0', font, appearance });
    const option = document.createElement('option');
    option.textContent = '1'.repeat(40);
    probe.append(option);
    return probe;
  });
  document.body.append(...probes);
  const [shown, bare] = probes.map((probe) => probe.getBoundingClientRect().width);
  probes.forEach((probe) => probe.remove());
  return Math.max(0, shown - bare);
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
 * `scrollRoom` reads a button's room to that unit, and `textFit` counts a text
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
 * @returns {number}
 */
const scrollRoom = (field, font, list) => {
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
  const probes = pairs.flat();
  document.body.append(...probes);
  const gained = pairs.reduce((sum, [kind, text]) => sum + kind.scrollWidth - text.scrollWidth, 0);
  probes.forEach((probe) => probe.remove());
  return Math.max(0, gained / LAYOUT_STEPS);
};

/**
 * The width a field's buttons take from its text: a number field's spin
 * buttons, a search field's clear button, a suggestions arrow (`offeredList`),
 * a select's arrow, 0 for other kinds. For an input it is the scroll width a
 * long value gains in a field of that kind and datalist over a text field of
 * the same width and font without one (0 where the browser takes none). The
 * probes take the field's classes and its computed font, which may come from
 * where the field sits (`font: inherit`). Measured once per kind, datalist
 * arrow, classes and font: the classes decide whether the buttons show (an
 * automatic-value field has no spin buttons, css/tailwind.input.css).
 * @param {HTMLInputElement | HTMLSelectElement} field
 * @returns {number}
 */
const buttonRoom = (field) => {
  const select = field instanceof HTMLSelectElement;
  const list = offeredList(field);
  const kind = list ? `${field.type} list` : field.type;
  if (!select && !list && kind !== 'number' && kind !== 'search') return 0;
  const { font } = getComputedStyle(field);
  const key = `${kind} ${field.className} ${font}`;
  const known = buttonRooms.get(key);
  if (known !== undefined) return known;
  const room = select ? arrowRoom(field, font) : scrollRoom(field, font, list);
  buttonRooms.set(key, room);
  return room;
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
 * Write the field's text, classes and buttons' room into its hidden copy,
 * where they differ. The text is the field's own (`fieldText`) or the
 * directive's value (a string), whichever is the wider in the field's font, so
 * the field holds both whole.
 * @param {HTMLInputElement | HTMLSelectElement} field
 * @param {HintWidthBinding} binding
 */
const writeHintCopy = (field, binding) => {
  const cell = field.parentElement;
  const copy = cell && cell.classList.contains('hint-width-field') ? cell.querySelector(':scope > [data-hint-width]') : null;
  if (!(copy instanceof HTMLElement)) throw new Error('v-hint-width needs its field in a .hint-width-field beside a [data-hint-width] copy.');
  const room = `${buttonRoom(field)}px`;
  if (copy.style.getPropertyValue(HINT_BUTTON_ROOM_PROPERTY) !== room) copy.style.setProperty(HINT_BUTTON_ROOM_PROPERTY, room);
  if (copy.className !== field.className) copy.className = field.className;
  const own = fieldText(field);
  const given = typeof binding.value === 'string' ? binding.value : '';
  const text = given && textWidth(field, given) > textWidth(field, own) ? given : own;
  if (copy.textContent !== text) copy.textContent = text;
};

// `v-hint-width` on the input or select of a `.hint-width-field`; its value,
// when given, is a second text the field holds whole beside its own.
export const hintWidth = {
  /** @param {HTMLInputElement | HTMLSelectElement} field @param {HintWidthBinding} binding */
  mounted: writeHintCopy,
  /** @param {HTMLInputElement | HTMLSelectElement} field @param {HintWidthBinding} binding */
  updated: writeHintCopy
};

/**
 * A shown text's width against the room for it, and whether it is cut (wider
 * than the room by more than one layout unit, `LAYOUT_STEPS`).
 * @typedef {{ text: string, width: number, room: number, cut: boolean }} TextFit
 */

/**
 * The text an element shows and its width: a field's hint while it is shown
 * (no value), a select's shown option, or an element's text (with its icons,
 * as laid out); null when it shows none.
 * @param {Element} element
 * @returns {{ text: string, width: number } | null}
 */
const shownText = (element) => {
  if (element instanceof HTMLInputElement) {
    return element.placeholder && element.matches(':placeholder-shown')
      ? { text: element.placeholder, width: textWidth(element, element.placeholder) } : null;
  }
  if (element instanceof HTMLSelectElement) {
    const text = fieldText(element);
    return text ? { text, width: textWidth(element, text) } : null;
  }
  const text = (element.textContent ?? '').replace(/\s+/g, ' ').trim();
  if (!text) return null;
  const range = document.createRange();
  range.selectNodeContents(element);
  return { text, width: range.getBoundingClientRect().width };
};

/**
 * The fit of the text an element shows (`shownText`), or null while it shows
 * none or is not rendered. The room is the element's border box less its
 * borders, its padding and a field's buttons (`buttonRoom`). It starts from the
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
  const buttons = element instanceof HTMLInputElement || element instanceof HTMLSelectElement ? buttonRoom(element) : 0;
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
