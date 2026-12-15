// @ts-check
// Keeps Tab inside the modal dialog of the overlay that handles the keydown.

// Every control Tab can stop at (OV-4502: a text question's field and a radio
// group are stops too, not only the buttons). A control that is disabled, out
// of the Tab order, or not drawn (v-show, display:none, a hidden input, the
// content of a closed details) is no stop.
const TAB_STOPS = ['button', 'input:not([type="hidden"])', 'select', 'textarea', 'a[href]', '[tabindex]',
  '[contenteditable]:not([contenteditable="false"])', 'details > summary:first-of-type']
  .map((part) => `${part}:not(:disabled):not([tabindex^="-"])`).join(', ');

/** @param {Element} dialog @returns {HTMLElement[]} The dialog's Tab stops in tree order. */
const tabStops = (dialog) => Array.from(dialog.querySelectorAll(TAB_STOPS)).filter(
  /** @returns {control is HTMLElement} */ (control) => control instanceof HTMLElement && control.getClientRects().length > 0
    // A radio group is one stop: its checked radio, or any of them while none is checked.
    && !(control instanceof HTMLInputElement && control.type === 'radio' && !control.checked && control.name !== ''
      && dialog.querySelector(`input[type="radio"][name="${CSS.escape(control.name)}"]:checked`))
);

/** @param {Element} a @param {Element} b Whether Tab treats the two as one stop (the same element or radio group). */
const sameStop = (a, b) => a === b || (a instanceof HTMLInputElement && b instanceof HTMLInputElement
  && a.type === 'radio' && b.type === 'radio' && a.name !== '' && a.name === b.name && a.form === b.form);

/** @param {KeyboardEvent & { currentTarget: Element }} event Tab on the overlay that holds the dialog. */
export const trapDialogFocus = (event) => {
  const dialog = /** @type {HTMLElement | null} */ (event.currentTarget?.querySelector('[role="dialog"]'));
  const controls = dialog ? tabStops(dialog) : [];
  if (!dialog || !controls.length) {
    // A busy choice disables every button: Tab stays on the dialog panel.
    if (dialog) {
      event.preventDefault();
      dialog.focus({ preventScroll: true });
    }
    return;
  }
  // `controls` is not empty, so `last` is a control.
  const first = controls[0];
  const last = /** @type {HTMLElement} */ (controls.at(-1));
  const active = document.activeElement;
  // Focus outside the dialog, or on the panel or a heading inside it with no
  // stop beyond it in the direction of the key, wraps to the other end.
  const outside = !active || !dialog.contains(active);
  if (event.shiftKey && (outside || sameStop(active, first) || !(active.compareDocumentPosition(first) & Node.DOCUMENT_POSITION_PRECEDING))) {
    event.preventDefault();
    last.focus();
  } else if (!event.shiftKey && (outside || sameStop(active, last) || !(active.compareDocumentPosition(last) & Node.DOCUMENT_POSITION_FOLLOWING))) {
    event.preventDefault();
    first.focus();
  }
};
