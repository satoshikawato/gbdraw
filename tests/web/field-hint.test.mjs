// A cut field hint is shown whole in a tooltip (app/field-hint.js) only while the
// hint is wider than the room for it. The room is the field's border box less its
// borders, padding and spin buttons, whichever way the browser counts `clientWidth`
// for an input: Chromium 156 counts the padding in it, Chromium 159 leaves it out.
// Both browsers then judge the same field alike.
import test from 'node:test';
import assert from 'node:assert/strict';

// A character of the stub font is 5 px wide, so "Standard" is 40 px.
const CHARACTER_WIDTH = 5;
// A 40-digit value scrolls 15 px further in a number field than in a text field.
const SPIN = 15;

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
  // Only the spin-width probes read it: their 40-digit value overflows a 64 px box.
  get scrollWidth() { return 160 + (this.type === 'number' ? SPIN : 0); }
  hasAttribute(name) { return this.attributes.has(name); }
  getAttribute(name) { return this.attributes.get(name) ?? null; }
  setAttribute(name, value) { this.attributes.set(name, value); }
  removeAttribute(name) { this.attributes.delete(name); }
  remove() {}
  matches(selector) { return selector === ':placeholder-shown'; }
  get isConnected() { return true; }
  getClientRects() { return [{}]; }
  getBoundingClientRect() { return { left: 0, right: this.offsetWidth, top: 0, bottom: 20, width: this.offsetWidth, height: 20 }; }
}

globalThis.HTMLInputElement = FakeInput;
globalThis.getComputedStyle = () => ({
  fontStyle: 'normal', fontWeight: '500', fontSize: '10px', fontFamily: 'sans-serif',
  borderLeftWidth: '1px', borderRightWidth: '1px', paddingLeft: '4px', paddingRight: '4px',
});
/** What `document.body.append` received: the tooltip elements shown so far. */
const appended = [];
globalThis.window = { innerWidth: 1000 };
globalThis.document = {
  documentElement: { style: { setProperty() {} } },
  body: { append: (element) => { appended.push(element); } },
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
    return new FakeInput({ type: 'text', offsetWidth: 64, paddingInClientWidth: true });
  },
};

const { FIELD_HINT_LISTENERS } = await import('../../gbdraw/web/js/app/field-hint.js');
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
