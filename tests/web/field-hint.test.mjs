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
// in a search field (its clear button, 12 px; 15 px in a 16 px font) than in a text field.
const BUTTONS = { number: 15, search: 12 };
const DEFAULT_FONT = '500 10px sans-serif';
/** @param {string} type @param {string} font */
const buttonWidth = (type, font) => (type === 'search' && font.includes('16px') ? 15 : BUTTONS[type] ?? 0);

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
    // The computed font the stub getComputedStyle answers: from the field's classes and where it sits.
    this.font = DEFAULT_FONT;
    this.connected = true;
    /** @type {Map<string, string>} */
    this.attributes = new Map();
  }
  // Borders 1 px each, padding 4 px each.
  get clientWidth() { return this.offsetWidth - 2 - (this.paddingInClientWidth ? 0 : 8); }
  // Only the button-room probes read it: their 40-digit value overflows a 64 px box.
  get scrollWidth() { return 160 + buttonWidth(this.type, this.style.font ?? DEFAULT_FONT); }
  hasAttribute(name) { return this.attributes.has(name); }
  getAttribute(name) { return this.attributes.get(name) ?? null; }
  setAttribute(name, value) { this.attributes.set(name, value); }
  removeAttribute(name) { this.attributes.delete(name); }
  remove() {}
  matches(selector) { return selector === ':placeholder-shown'; }
  get isConnected() { return this.connected; }
  getClientRects() { return [{}]; }
  getBoundingClientRect() { return { left: 0, right: this.offsetWidth, top: 0, bottom: 20, width: this.offsetWidth, height: 20 }; }
}

globalThis.HTMLInputElement = FakeInput;
// The hidden hint copies below are plain objects.
globalThis.HTMLElement = Object;
/** The fields whose computed style was read, one entry per read (a read forces a style recalculation). */
const styleReads = [];
globalThis.getComputedStyle = (element) => {
  styleReads.push(element);
  return {
    font: element.font ?? DEFAULT_FONT, fontStyle: 'normal', fontWeight: '500', fontSize: '10px', fontFamily: 'sans-serif',
    borderLeftWidth: '1px', borderRightWidth: '1px', paddingLeft: '4px', paddingRight: '4px',
  };
};
/** The animation frame callbacks requested and not yet run. */
let frameCallbacks = [];
globalThis.requestAnimationFrame = (callback) => frameCallbacks.push(callback);
/** Run the callbacks of the next frame, as the browser does before it paints. */
const nextFrame = () => {
  const callbacks = frameCallbacks;
  frameCallbacks = [];
  callbacks.forEach((callback) => callback(0));
};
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
/** The number of computed-style reads made before each copy write, in order. */
const readsBeforeWrite = [];
const placeHintCopy = (field) => {
  /** @type {Map<string, string>} */
  const properties = new Map();
  const copy = {
    dataset: {}, textContent: '', _className: '',
    get className() { return this._className; },
    set className(value) { readsBeforeWrite.push(styleReads.length); this._className = value; },
    style: {
      getPropertyValue: (name) => properties.get(name) ?? '',
      setProperty: (name, value) => { readsBeforeWrite.push(styleReads.length); properties.set(name, value); }
    }
  };
  field.parentElement = { classList: { contains: (name) => name === 'hint-width-field' }, querySelector: () => copy };
  field.className = 'gfs-input gfs-query';
  return () => ({ className: copy.className, hint: copy.textContent, buttonRoom: properties.get('--hint-button-room') });
};
/** The render's own microtasks, after which the copies it queued are written. */
const afterRender = () => new Promise((resolve) => { queueMicrotask(resolve); });

test("a field's hidden hint copy reserves the room of the field's buttons, whatever its kind", async () => {
  // The search field's copy reserves its clear button's room as a number field's copy
  // reserves its spin buttons, so a search field that takes its hint's width shows it whole.
  for (const [type, room] of [['search', '12px'], ['number', '15px'], ['text', '0px']]) {
    const field = new FakeInput({ type, offsetWidth: 64, paddingInClientWidth: false });
    const read = placeHintCopy(field);
    hintWidth.mounted(field);
    await afterRender();
    assert.deepEqual(read(), { className: 'gfs-input gfs-query', hint: 'Standard', buttonRoom: room }, type);
  }
});

// A Session Load renders the page many times while it builds it, and every render
// runs the directive's hooks (OV-4202). A computed-style read forces a style
// recalculation of the page as the render left it, and a copy written between two
// reads makes the next read recalculate again. The fields one render mounts are read
// once each, all before any copy is written, and their copies are complete once the
// render's microtasks have run, before any paint.
test('the fields one render mounts are each read once, before any copy is written', async () => {
  const fields = ['number', 'search', 'number'].map((type) => new FakeInput({ type, offsetWidth: 64, paddingInClientWidth: false }));
  const copies = fields.map(placeHintCopy);
  styleReads.length = 0;
  readsBeforeWrite.length = 0;
  fields.forEach((field) => hintWidth.mounted(field));
  await afterRender();
  assert.deepEqual(styleReads, fields, 'each field is read once');
  assert.ok(readsBeforeWrite.length > 0 && readsBeforeWrite.every((reads) => reads === fields.length), 'every read comes before the first write');
  assert.deepEqual(copies.map((read) => read()), ['15px', '12px', '15px'].map((buttonRoom) => ({ className: 'gfs-input gfs-query', hint: 'Standard', buttonRoom })));
});

// A render that keeps a field's classes and hint reads no computed style: the room,
// which only a font from where the field sits can change then, is checked once in
// the next frame, before it paints, with every such field read before any write.
test('renders that keep a field\'s classes and hint read no computed style until the next frame, then once per field', async () => {
  const fields = ['number', 'search', 'number'].map((type) => new FakeInput({ type, offsetWidth: 64, paddingInClientWidth: false }));
  const copies = fields.map(placeHintCopy);
  fields.forEach((field) => hintWidth.mounted(field));
  await afterRender();
  styleReads.length = 0;
  for (let render = 0; render < 10; render += 1) {
    fields.forEach((field) => hintWidth.updated(field));
    await afterRender();
  }
  assert.equal(styleReads.length, 0, 'the renders read no computed style');
  nextFrame();
  assert.deepEqual(styleReads, fields, 'the next frame reads each field once');
  assert.deepEqual(copies.map((read) => read().buttonRoom), ['15px', '12px', '15px']);
  styleReads.length = 0;
  nextFrame();
  assert.equal(styleReads.length, 0, 'a frame without renders reads nothing');
});

test("a field's copy follows a class change and a hint change after their render, and a font change from where it sits before the next paint", async () => {
  const field = new FakeInput({ type: 'search', offsetWidth: 64, paddingInClientWidth: false });
  const read = placeHintCopy(field);
  hintWidth.mounted(field);
  await afterRender();
  assert.deepEqual(read(), { className: 'gfs-input gfs-query', hint: 'Standard', buttonRoom: '12px' });
  // A class that sets a 16 px font: the copy takes the classes and the wider clear button.
  field.className = 'gfs-input gfs-query text-base';
  field.font = '500 16px sans-serif';
  hintWidth.updated(field);
  await afterRender();
  assert.deepEqual(read(), { className: 'gfs-input gfs-query text-base', hint: 'Standard', buttonRoom: '15px' });
  // A new hint (a language change).
  field.placeholder = 'Rechercher';
  hintWidth.updated(field);
  await afterRender();
  assert.equal(read().hint, 'Rechercher');
  // A font the field inherits (`font: inherit`, a text style's floor) changes with no class or hint change:
  // the copy's room follows in the next frame, before it paints.
  field.font = DEFAULT_FONT;
  hintWidth.updated(field);
  nextFrame();
  assert.deepEqual(read(), { className: 'gfs-input gfs-query text-base', hint: 'Rechercher', buttonRoom: '12px' });
});

test('a field removed while its copy waits is neither read nor kept', async () => {
  const field = new FakeInput({ type: 'number', offsetWidth: 64, paddingInClientWidth: false });
  const read = placeHintCopy(field);
  hintWidth.mounted(field);
  await afterRender();
  // Removed in the render that queued it, and while a frame's check waits.
  field.placeholder = 'Autre';
  hintWidth.updated(field);
  const other = new FakeInput({ type: 'number', offsetWidth: 64, paddingInClientWidth: false });
  placeHintCopy(other);
  hintWidth.mounted(other);
  hintWidth.updated(other);
  field.font = '500 16px sans-serif';
  for (const removed of [field, other]) {
    removed.connected = false;
    hintWidth.unmounted(removed);
  }
  styleReads.length = 0;
  await afterRender();
  nextFrame();
  assert.equal(styleReads.length, 0, 'the removed fields are not read');
  assert.deepEqual(read(), { className: 'gfs-input gfs-query', hint: 'Standard', buttonRoom: '15px' });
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
