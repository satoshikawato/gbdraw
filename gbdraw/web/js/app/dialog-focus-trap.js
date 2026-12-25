// @ts-check
// Moves the focus inside the modal dialog of an overlay, and keeps Tab inside it.

// A dialog taller than the window scrolls inside it (OV-4500). Focus a control
// of the dialog `root` without moving the page, then scroll the dialog's own
// scrolling boxes, inside their scroll padding (which keeps clear of the rows
// that stick to their edges), until the control is in view, so Enter never acts
// on a control the user cannot see; a control taller than the space shows its
// start (OV-4698). A control in an answer row that sticks is
// in view of the box the row sticks in, so that box is not scrolled (OV-4695).
// Every focus move inside a dialog goes through here: its first focus, Tab
// (trapDialogFocus), and a new measure of its sticky answer row (components.js).
/** @param {HTMLElement} root @param {HTMLElement} target */
export const focusInDialog = (root, target) => {
  target.focus({ preventScroll: true });
  const row = target.closest('[data-dialog-sticky]');
  let stuck = row instanceof HTMLElement && getComputedStyle(row).position === 'sticky' ? row : null;
  for (let box = target.parentElement; box && root.contains(box); box = box.parentElement) {
    const style = getComputedStyle(box);
    if (box.scrollHeight <= box.clientHeight || !/auto|scroll/.test(style.overflowY)) continue;
    // The first scrolling box around a sticking row is the one it sticks in.
    if (stuck && box.contains(stuck)) { stuck = null; continue; }
    const view = box.getBoundingClientRect();
    const shown = target.getBoundingClientRect();
    const below = shown.bottom - (view.bottom - (parseFloat(style.scrollPaddingBottom) || 0));
    const above = (view.top + (parseFloat(style.scrollPaddingTop) || 0)) - shown.top;
    if (below > 0) box.scrollTop += Math.min(below, -above);
    else if (above > 0) box.scrollTop -= above;
  }
};

// The browser's Tab stops, which the trap visits in tree order as the browser
// does (no dialog sets a tabindex above 0): every control (OV-4502: a text
// question's field and a radio group are stops too, not only the buttons), and
// a box that scrolls with no stop in it. A control that is disabled, out of the
// Tab order, or not drawn (v-show, display:none, a hidden input, the content of
// a closed details, visibility:hidden) is no stop.
const TAB_STOPS = ['button', 'input:not([type="hidden"])', 'select', 'textarea', 'a[href]', '[tabindex]',
  '[contenteditable]:not([contenteditable="false"])', 'details > summary:first-of-type']
  .map((part) => `${part}:not(:disabled):not([tabindex^="-"])`).join(', ');

/** @param {HTMLElement} element Whether the element is a box the user can scroll, with content past its edge. */
const scrolls = (element) => {
  if (element.scrollHeight <= element.clientHeight && element.scrollWidth <= element.clientWidth) return false;
  const style = getComputedStyle(element);
  return (/auto|scroll/.test(style.overflowY) && element.scrollHeight > element.clientHeight)
    || (/auto|scroll/.test(style.overflowX) && element.scrollWidth > element.clientWidth);
};

// Whether the browser draws the element: it has a box, it is not hidden, and it
// is not in the content of a closed details (which keeps its boxes in Chromium).
/** @param {HTMLElement} element */
const drawn = (element) => {
  if (element.getClientRects().length === 0 || getComputedStyle(element).visibility !== 'visible') return false;
  for (let child = /** @type {Element} */ (element), box = element.parentElement; box; child = box, box = box.parentElement) {
    if (box instanceof HTMLDetailsElement && !box.open && child !== box.querySelector(':scope > summary')) return false;
  }
  return true;
};

/** @param {Element} dialog @returns {HTMLElement[]} The dialog's Tab stops in tree order. */
const tabStops = (dialog) => {
  const found = Array.from(dialog.querySelectorAll('*')).filter(
    /** @returns {element is HTMLElement} */ (element) => element instanceof HTMLElement
      && (element.matches(TAB_STOPS) || (!element.matches('[tabindex^="-"]') && scrolls(element)))
      && drawn(element)
  );
  return found.filter((control, index) => {
    // A box that scrolls is a stop only with no stop in it: the next one found
    // in tree order is inside it when any is.
    const next = found[index + 1];
    if (!control.matches(TAB_STOPS)) return !(next && control.contains(next));
    // A radio group is one stop: its checked radio, or any of them while none is checked.
    return !(control instanceof HTMLInputElement && control.type === 'radio' && !control.checked && control.name !== ''
      && dialog.querySelector(`input[type="radio"][name="${CSS.escape(control.name)}"]:checked`));
  });
};

/** @param {Element} a @param {Element} b Whether Tab treats the two as one stop (the same element or radio group). */
const sameStop = (a, b) => a === b || (a instanceof HTMLInputElement && b instanceof HTMLInputElement
  && a.type === 'radio' && b.type === 'radio' && a.name !== '' && a.name === b.name && a.form === b.form);

// Every Tab and Shift+Tab moves the focus here, not the browser: its own move
// scrolls a box by the box's scroll padding also for a control in a row that
// sticks over that padding, so the text jumped to its end (OV-4697).
/** @param {KeyboardEvent & { currentTarget: HTMLElement }} event Tab on the overlay that holds the dialog. */
export const trapDialogFocus = (event) => {
  const root = event.currentTarget;
  const dialog = /** @type {HTMLElement | null} */ (root.querySelector('[role="dialog"]'));
  if (!dialog) return;
  event.preventDefault();
  const controls = tabStops(dialog);
  // A busy choice disables every button: Tab stays on the dialog panel.
  if (!controls.length) {
    dialog.focus({ preventScroll: true });
    return;
  }
  // The next stop in the direction of the key from the focused element (the
  // panel or a heading inside it too); past the last stop, or from outside the
  // dialog, Tab wraps to the first and Shift+Tab to the last.
  const active = document.activeElement;
  const from = active && dialog.contains(active) ? active : null;
  const side = event.shiftKey ? Node.DOCUMENT_POSITION_PRECEDING : Node.DOCUMENT_POSITION_FOLLOWING;
  const beyond = from ? controls.filter((control) => !sameStop(control, from) && from.compareDocumentPosition(control) & side) : [];
  const target = /** @type {HTMLElement} */ (event.shiftKey ? (beyond.at(-1) ?? controls.at(-1)) : (beyond[0] ?? controls[0]));
  focusInDialog(root, target);
  // As the browser's Tab does, a text field that takes the focus has its text selected.
  if (target instanceof HTMLInputElement) target.select();
};
