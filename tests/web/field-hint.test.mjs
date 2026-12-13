// A cut field hint is shown whole in a tooltip (app/field-hint.js) only while the
// hint is wider than the room for it. The room is the field's border box less its
// borders, padding and buttons (a number field's spin buttons, a search field's
// clear button), whichever way the browser counts `clientWidth` for an input:
// Chromium 156 counts the padding in it, Chromium 159 leaves it out. Both browsers
// then judge the same field alike. Escape hides the tooltip; it goes no further
// only when it was pressed in the tooltip's field.
import test from 'node:test';
import assert from 'node:assert/strict';

// A character of the stub font is 5 px wide, so "Standard" is 40 px.
const CHARACTER_WIDTH = 5;
// A 40-digit value scrolls further in a number field (its spin buttons, 15 px) and
// in a search field (its clear button, 12 px) than in a text field. An
// automatic-value field (.auto-value-input, css/tailwind.input.css) shows no spin
// buttons.
const BUTTONS = { number: 15, search: 12 };
const NO_SPIN_CLASS = 'auto-value-input';

class FakeInput {
  /** @param {{ type: string, offsetWidth: number, paddingInClientWidth: boolean }} options */
  constructor({ type, offsetWidth, paddingInClientWidth }) {
    this.type = type;
    this.offsetWidth = offsetWidth;
    this.paddingInClientWidth = paddingInClientWidth;
    this.placeholder = 'Standard';
    this.value = '';
    this.className = '';
    this.style = {};
    /** @type {Map<string, string>} */
    this.attributes = new Map();
  }
  // Borders 1 px each, padding 4 px each.
  get clientWidth() { return this.offsetWidth - 2 - (this.paddingInClientWidth ? 0 : 8); }
  // Only the button-room probes read it: their 40-digit value overflows a 64 px box.
  get scrollWidth() { return 160 + (this.className.split(' ').includes(NO_SPIN_CLASS) ? 0 : (BUTTONS[this.type] ?? 0)); }
  hasAttribute(name) { return this.attributes.has(name); }
  getAttribute(name) { return this.attributes.get(name) ?? null; }
  setAttribute(name, value) { this.attributes.set(name, value); }
  removeAttribute(name) { this.attributes.delete(name); }
  remove() {}
  // A field with a hint: it matches `:placeholder-shown` and a selector list naming `input[placeholder]`.
  matches(selector) { return selector === ':placeholder-shown' || selector.split(',').map((part) => part.trim()).includes('input[placeholder]'); }
  closest() { return this; }
  get isConnected() { return true; }
  getClientRects() { return [{}]; }
  getBoundingClientRect() { return { left: 0, right: this.offsetWidth, top: 0, bottom: 20, width: this.offsetWidth, height: 20 }; }
}

// A select's arrow takes 20 px of its border box beside its option's text, borders and padding.
const ARROW = 20;

class FakeSelect {
  constructor() {
    this.type = 'select-one';
    this.className = '';
    this.style = {};
    /** @type {{ textContent: string }[]} */
    this.selectedOptions = [];
  }
  /** @param {{ textContent: string }} option */
  append(option) { this.selectedOptions = [option]; }
  remove() {}
  // As a probe (width auto), it takes its option's width; borders 1 px each, padding 4 px each.
  getBoundingClientRect() { return { width: this.selectedOptions[0].textContent.length * CHARACTER_WIDTH + 10 + ARROW }; }
}

globalThis.Element = FakeInput;
globalThis.HTMLInputElement = FakeInput;
globalThis.HTMLSelectElement = FakeSelect;
// The hidden hint copies below are plain objects.
globalThis.HTMLElement = Object;
globalThis.getComputedStyle = () => ({
  font: '500 10px sans-serif', fontStyle: 'normal', fontWeight: '500', fontSize: '10px', fontFamily: 'sans-serif',
  borderLeftWidth: '1px', borderRightWidth: '1px', paddingLeft: '4px', paddingRight: '4px',
});
/** The tooltip elements shown so far (`document.body.append` also receives the button-room probes). */
const appended = [];
globalThis.window = { innerWidth: 1000 };
globalThis.document = {
  body: { append: (element) => { if (!(element instanceof FakeInput)) appended.push(element); } },
  createElement: (tag) => {
    if (tag === 'canvas') {
      return { getContext: () => ({ font: '', measureText: (text) => ({ width: text.length * CHARACTER_WIDTH }) }) };
    }
    if (tag === 'div') {
      return {
        style: {}, offsetHeight: 20, textContent: '', removed: false,
        setAttribute() {}, remove() { this.removed = true; }
      };
    }
    if (tag === 'select') return new FakeSelect();
    if (tag === 'option') return { textContent: '' };
    return new FakeInput({ type: 'text', offsetWidth: 64, paddingInClientWidth: true });
  },
};

const { FIELD_HINT_LISTENERS, hintWidth } = await import('../../gbdraw/web/js/app/field-hint.js');
const listener = (type) => FIELD_HINT_LISTENERS.find(([name]) => name === type)[1];

/** The text of the tooltip a focus on the field shows, or null; the focus then leaves. */
const focusTooltip = (field) => {
  const before = appended.length;
  listener('focusin')(/** @type {Event} */ (/** @type {unknown} */ ({ target: field })));
  const tooltip = appended.length > before && !appended[appended.length - 1].removed
    ? appended[appended.length - 1].textContent : null;
  listener('focusout')(/** @type {Event} */ (/** @type {unknown} */ ({ target: field })));
  return tooltip;
};

for (const paddingInClientWidth of [true, false]) {
  const browser = paddingInClientWidth ? 'clientWidth with padding' : 'clientWidth without padding';
  test(`a number field's hint that fits has no tooltip, and one that is cut has it (${browser})`, () => {
    // Room 64 - 2 - 8 - 15 = 39 px for a 40 px hint: cut.
    const cut = new FakeInput({ type: 'number', offsetWidth: 64, paddingInClientWidth });
    assert.equal(focusTooltip(cut), 'Standard');
    // Room 65 - 2 - 8 - 15 = 40 px: the hint fits, and no tooltip shows.
    cut.offsetWidth = 65;
    assert.equal(focusTooltip(cut), null);
  });

  test(`a text field's hint is judged without spin buttons (${browser})`, () => {
    // Room 50 - 2 - 8 = 40 px: fits; 49 px leaves 39 px: cut.
    assert.equal(focusTooltip(new FakeInput({ type: 'text', offsetWidth: 50, paddingInClientWidth })), null);
    assert.equal(focusTooltip(new FakeInput({ type: 'text', offsetWidth: 49, paddingInClientWidth })), 'Standard');
  });
}

test("a search field's hint is judged without its clear button's room", () => {
  // Room 62 - 2 - 8 - 12 = 40 px: fits; 61 px leaves 39 px: cut.
  assert.equal(focusTooltip(new FakeInput({ type: 'search', offsetWidth: 62, paddingInClientWidth: false })), null);
  assert.equal(focusTooltip(new FakeInput({ type: 'search', offsetWidth: 61, paddingInClientWidth: false })), 'Standard');
});

/**
 * The hidden copy `v-hint-width` writes for a field: its classes, its hint, and the
 * room its buttons take, which the copy reserves (`--hint-button-room`).
 */
const hintCopyOf = (field, className = 'gfs-input gfs-query') => {
  /** @type {Map<string, string>} */
  const properties = new Map();
  const copy = {
    dataset: {}, className: '', textContent: '',
    style: { getPropertyValue: (name) => properties.get(name) ?? '', setProperty: (name, value) => { properties.set(name, value); } }
  };
  field.parentElement = { classList: { contains: (name) => name === 'hint-width-field' }, querySelector: () => copy };
  field.className = className;
  hintWidth.mounted(field);
  return { className: copy.className, hint: copy.textContent, buttonRoom: properties.get('--hint-button-room') };
};

test("a field's hidden hint copy reserves the room of the field's buttons, whatever its kind", () => {
  // The search field's copy reserves its clear button's room as a number field's copy
  // reserves its spin buttons, so a search field that takes its hint's width shows it whole.
  for (const [type, room] of [['search', '12px'], ['number', '15px'], ['text', '0px']]) {
    assert.deepEqual(hintCopyOf(new FakeInput({ type, offsetWidth: 64, paddingInClientWidth: false })),
      { className: 'gfs-input gfs-query', hint: 'Standard', buttonRoom: room }, type);
  }
});

test("a number field without spin buttons reserves no room for them, beside one with them in the same font", () => {
  // The room is measured per kind, classes and font: an automatic-value field's
  // copy reserves nothing even after a number field with spin buttons in the same
  // font was measured, and the other way round.
  const number = () => new FakeInput({ type: 'number', offsetWidth: 64, paddingInClientWidth: false });
  assert.equal(hintCopyOf(number()).buttonRoom, '15px');
  assert.equal(hintCopyOf(number(), `form-input ${NO_SPIN_CLASS}`).buttonRoom, '0px');
  assert.equal(hintCopyOf(number()).buttonRoom, '15px');
});

test("a select's hidden copy takes the option it shows and reserves its arrow's room", () => {
  // The select takes its shown option's width, as an input takes its hint's: a longer
  // option chosen makes the copy, and so the select, wider.
  const select = new FakeSelect();
  select.selectedOptions = [{ textContent: ' Auto (default) ' }];
  assert.deepEqual(hintCopyOf(select), { className: 'gfs-input gfs-query', hint: 'Auto (default)', buttonRoom: `${ARROW}px` });
  select.selectedOptions = [{ textContent: 'Automatic (per label)' }];
  assert.equal(hintCopyOf(select).hint, 'Automatic (per label)');
});

/** A keydown of Escape sent to `target`; `stopped` says whether a listener stopped it. */
const escapeTo = (target) => {
  const event = { key: 'Escape', isComposing: false, target, stopped: false, stopPropagation() { this.stopped = true; } };
  listener('keydown')(/** @type {Event} */ (/** @type {unknown} */ (event)));
  return event.stopped;
};

test('Escape hides the tooltip, and goes no further only when it was pressed in the tooltip\'s field', () => {
  const field = new FakeInput({ type: 'text', offsetWidth: 49, paddingInClientWidth: false });
  const point = () => {
    listener('pointerover')(/** @type {Event} */ (/** @type {unknown} */ ({ target: field, pointerType: 'mouse' })));
    return appended[appended.length - 1];
  };
  const leave = () => listener('pointerout')(/** @type {Event} */ (/** @type {unknown} */ ({ target: field })));
  // The pointer rests on the cut field while the focus is in a popup: Escape hides the
  // tooltip and goes on to the popup.
  let tooltip = point();
  assert.equal(tooltip.removed, false);
  assert.equal(escapeTo({}), false);
  assert.equal(tooltip.removed, true);
  leave();
  // Pressed in the field itself, Escape hides the tooltip and goes no further.
  tooltip = point();
  listener('focusin')(/** @type {Event} */ (/** @type {unknown} */ ({ target: field })));
  assert.equal(escapeTo(field), true);
  assert.equal(tooltip.removed, true);
  listener('focusout')(/** @type {Event} */ (/** @type {unknown} */ ({ target: field })));
  leave();
});
