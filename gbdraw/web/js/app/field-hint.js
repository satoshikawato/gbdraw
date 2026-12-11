// @ts-check
// A field's hint (its placeholder): the one owner of the room it takes and of
// showing it whole.
// - `v-hint-width` on the input of a `.hint-width-field` writes the input's
//   hint, its classes (so its padding, border and font) and its kind (number
//   or text) into the hidden copy beside it (`[data-hint-width]`), whose width
//   the field takes (css/tailwind.input.css). The template writes the hint
//   once, in `:placeholder`, and the classes once, on the input.
// - A number field's spin buttons and a search field's clear button take room
//   from its text (Chromium keeps the clear button's room while the field is
//   empty, OV-4010). That room is measured once per kind and font. The spin
//   width is also published as `--number-spin-width` on the root element, which the
//   hidden copy of a number field's hint reads; the cut check below reads the
//   measured value itself. `hintFit` is the one judge of a cut hint: the
//   tooltip uses it, and a browser check can import this module from the page
//   to read the same judgement.
// - A hint wider than its field ends with an ellipsis (`input:placeholder-shown`
//   in css/tailwind.input.css). While such a hint is shown and the field is
//   under a hovering pointer or holds the focus, one house tooltip
//   (`.ui-tooltip`, placed by utils/tooltip-placement.js) shows it whole.
//   Escape hides it until the field is left; an Escape pressed in the field
//   goes no further, one pressed elsewhere goes on to its popup or list. Screen readers read the hint from
//   the placeholder, so the tooltip is `aria-hidden`.
// app.js registers the directive and installs `FIELD_HINT_LISTENERS` on the window.

import { placeTooltip } from '../utils/tooltip-placement.js';

/** The custom property that holds the spin buttons' width. */
export const NUMBER_SPIN_WIDTH_PROPERTY = '--number-spin-width';

/**
 * The room a field with buttons loses to them, once measured, by its kind and
 * its font (a clear button grows with the font: 11 px at 10 px, 12 px at 11 px,
 * 15 px at 16 px in Chromium; spin buttons stay 15 px).
 * @type {Map<string, number>}
 */
const buttonRooms = new Map();
/** @type {CanvasRenderingContext2D | null} */
let context = null;

/**
 * The width a field's buttons take from its text: a number field's spin
 * buttons, a search field's clear button, 0 for other kinds. It is the scroll
 * width a long value gains in a field of that kind over a text field of the
 * same width and font (0 where the browser takes none). The probes take the
 * field's classes and its computed font, which may come from where the field
 * sits (`font: inherit`). Measured once per kind and font; the spin width is
 * published on the root element.
 * @param {HTMLInputElement} field
 * @returns {number}
 */
const buttonRoom = (field) => {
  const kind = field.type;
  if (kind !== 'number' && kind !== 'search') return 0;
  const { font } = getComputedStyle(field);
  const key = `${kind} ${font}`;
  const known = buttonRooms.get(key);
  if (known !== undefined) return known;
  const widths = [kind, 'text'].map((type) => {
    const probe = document.createElement('input');
    probe.type = type;
    probe.className = field.className;
    Object.assign(probe.style, { position: 'absolute', visibility: 'hidden', width: '64px', font });
    probe.value = '1'.repeat(40);
    document.body.append(probe);
    const width = probe.scrollWidth;
    probe.remove();
    return width;
  });
  const room = Math.max(0, widths[0] - widths[1]);
  buttonRooms.set(key, room);
  if (kind === 'number') document.documentElement.style.setProperty(NUMBER_SPIN_WIDTH_PROPERTY, `${room}px`);
  return room;
};

/**
 * Write the field's hint, classes and kind into its hidden copy, where they
 * differ.
 * @param {HTMLInputElement} field
 */
const writeHintCopy = (field) => {
  const cell = field.parentElement;
  const copy = cell && cell.classList.contains('hint-width-field') ? cell.querySelector(':scope > [data-hint-width]') : null;
  if (!(copy instanceof HTMLElement)) throw new Error('v-hint-width needs its field in a .hint-width-field beside a [data-hint-width] copy.');
  const kind = field.type === 'number' ? 'number' : 'text';
  if (kind === 'number') buttonRoom(field);
  if (copy.dataset.hintWidth !== kind) copy.dataset.hintWidth = kind;
  if (copy.className !== field.className) copy.className = field.className;
  if (copy.textContent !== field.placeholder) copy.textContent = field.placeholder;
};

// `v-hint-width` on the input of a `.hint-width-field`.
export const hintWidth = {
  /** @param {HTMLInputElement} field */
  mounted: writeHintCopy,
  /** @param {HTMLInputElement} field */
  updated: writeHintCopy
};

/**
 * A shown hint's width against the room for it, and whether it is cut (wider
 * than the room by more than half a pixel).
 * @typedef {{ hint: number, room: number, cut: boolean }} HintFit
 */

/**
 * The fit of the hint a field shows, or null while it shows none (no hint, a
 * value, or the field not rendered). The room is the field's border box less
 * its borders, its padding and its buttons (`buttonRoom`). It starts from the
 * border box (`offsetWidth`), not from `clientWidth`, which browsers count
 * differently for a field: with its padding (Chromium 156) or without it
 * (Chromium 159).
 * @param {HTMLInputElement} field
 * @returns {HintFit | null}
 */
export const hintFit = (field) => {
  if (!field.placeholder || !field.isConnected || field.getClientRects().length === 0 || !field.matches(':placeholder-shown')) return null;
  context ??= document.createElement('canvas').getContext('2d');
  if (!context) return null;
  const style = getComputedStyle(field);
  context.font = `${style.fontStyle} ${style.fontWeight} ${style.fontSize} ${style.fontFamily}`;
  const hint = context.measureText(field.placeholder).width;
  const room = field.offsetWidth
    - parseFloat(style.borderLeftWidth) - parseFloat(style.borderRightWidth)
    - parseFloat(style.paddingLeft) - parseFloat(style.paddingRight)
    - buttonRoom(field);
  return { hint, room, cut: hint > room + 0.5 };
};

/** @param {HTMLInputElement} field */
const hintCut = (field) => hintFit(field)?.cut === true;

// The field under a hovering (not touch) pointer, the field holding the focus,
// and the field whose tooltip Escape hid.
/** @type {HTMLInputElement | null} */
let pointed = null;
/** @type {HTMLInputElement | null} */
let focused = null;
/** @type {HTMLInputElement | null} */
let dismissed = null;
// The tooltip and the field whose hint it shows, while it is shown.
/** @type {{ element: HTMLDivElement, field: HTMLInputElement } | null} */
let shown = null;

const hide = () => {
  shown?.element.remove();
  shown = null;
};

/**
 * Show the whole hint of the pointed or focused field while its hint is cut,
 * placed at the field; hide it otherwise.
 */
const showCutHint = () => {
  if (dismissed && dismissed !== pointed && dismissed !== focused) dismissed = null;
  const field = [pointed, focused].find((candidate) => candidate && candidate !== dismissed && hintCut(candidate)) ?? null;
  if (!field) {
    hide();
    return;
  }
  if (!shown) {
    const element = document.createElement('div');
    element.className = 'ui-tooltip';
    element.setAttribute('role', 'tooltip');
    element.setAttribute('aria-hidden', 'true');
    document.body.append(element);
    shown = { element, field };
  }
  shown.field = field;
  if (shown.element.textContent !== field.placeholder) shown.element.textContent = field.placeholder;
  Object.assign(shown.element.style, placeTooltip(field.getBoundingClientRect(), shown.element, window.innerWidth));
};

/**
 * The input an event reached, or null.
 * @param {Event} event
 * @returns {HTMLInputElement | null}
 */
const inputOf = (event) => (event.target instanceof HTMLInputElement ? event.target : null);

/** @param {Event} event */
const onPointerOver = (event) => {
  pointed = /** @type {PointerEvent} */ (event).pointerType === 'touch' ? null : inputOf(event);
  showCutHint();
};
/** @param {Event} event */
const onPointerOut = (event) => {
  if (inputOf(event) === pointed) pointed = null;
  showCutHint();
};
/** @param {Event} event */
const onFocusIn = (event) => {
  focused = inputOf(event);
  showCutHint();
};
/** @param {Event} event */
const onFocusOut = (event) => {
  if (inputOf(event) === focused) focused = null;
  showCutHint();
};
// After a key or a press, the page may have removed the field (a dialog that
// closed) without a pointerout or focusout: check again once it has rendered.
const recheckLater = () => { requestAnimationFrame(showCutHint); };
/** @param {Event} event */
const onKeyDown = (event) => {
  const key = /** @type {KeyboardEvent} */ (event);
  if (key.key === 'Escape' && !key.isComposing && shown) {
    // Escape hides the shown tooltip. Pressed in its field, it goes no further,
    // as a help tip's does; pressed elsewhere (the tooltip shows for the field
    // under the pointer), it also reaches the popup or list it was meant for.
    if (inputOf(event) === shown.field) event.stopPropagation();
    dismissed = shown.field;
    hide();
    return;
  }
  recheckLater();
};
const onPlaceChange = () => { if (shown) showCutHint(); };

/**
 * The window listeners of the cut hint's tooltip: [type, listener, capture].
 * Escape is taken in the capture phase, before a dialog around the field.
 * Scrolls of any element are seen in the capture phase.
 * @type {ReadonlyArray<[string, (event: Event) => void, boolean]>}
 */
export const FIELD_HINT_LISTENERS = Object.freeze([
  ['pointerover', onPointerOver, false],
  ['pointerout', onPointerOut, false],
  ['focusin', onFocusIn, false],
  ['focusout', onFocusOut, false],
  ['input', showCutHint, false],
  ['keydown', onKeyDown, true],
  ['pointerdown', recheckLater, false],
  ['scroll', onPlaceChange, true],
  ['resize', onPlaceChange, false]
]);
