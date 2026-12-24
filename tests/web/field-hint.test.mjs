// A cut field hint is shown whole in a tooltip (app/field-hint.js) only while the
// hint is wider than the room for it. The room is the field's border box less its
// borders, padding and buttons (a number field's spin buttons, a search field's
// clear button, a text field's suggestions arrow), whichever way the browser counts `clientWidth` for an input:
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
// The page's font size (px): the computed style of every field gives it. A search
// field's clear button grows with it (12 px at 10 px, 1 px more for each px more), as
// in Chromium; spin buttons do not.
let pageFontSize = 10;
/** @param {string} font a probe's `font` @returns {number} */
const clearButton = (font) => BUTTONS.search + (parseFloat(font.split(' ').find((part) => part.endsWith('px')) ?? '10') - 10);
// While a test records them (an array), the computed-style reads ('read'), the probes put
// in the page ('append') and taken out ('remove') and the writes to hint copies ('write'), in order.
/** @type {string[] | null} */
let trace = null;
/** @param {string} event */
const record = (event) => { if (trace) trace.push(event); };
const NO_SPIN_CLASS = 'auto-value-input';
// A field whose `list` names a datalist with an option the browser can offer
// (enabled, with a value) shows a suggestions arrow, which scrolls a 40-digit
// value 13.375 px further; one that names a datalist with no such option shows none.
// A scroll width is a whole number of pixels, so the arrow's room is read from
// probes whose text starts at each 1/64 px of one pixel (`text-indent`).
const SUGGESTIONS_ARROW = 13.375;
/** @type {Map<string, { id: string, options: { value: string, disabled: boolean }[] }>} */
const datalists = new Map();
/** @param {string} id @param {{ value: string, disabled?: boolean }[]} options */
const datalist = (id, options) => {
  datalists.set(id, { id, options: options.map(({ value, disabled = false }) => ({ value, disabled })) });
  return id;
};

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
  // Whole pixels, as browsers give it, from where the text starts (`text-indent`).
  get scrollWidth() {
    const offers = this.list?.options.some((option) => !option.disabled && option.value !== '');
    return Math.floor(160 + (parseFloat(this.style.textIndent ?? '') || 0)
      + (this.className.split(' ').includes(NO_SPIN_CLASS) ? 0
        : (this.type === 'search' ? clearButton(this.style.font ?? '') : (BUTTONS[this.type] ?? 0)))
      + (offers ? SUGGESTIONS_ARROW : 0));
  }
  // The datalist the `list` attribute names, as the DOM's `list` property gives it.
  get list() { return datalists.get(this.getAttribute('list') ?? '') ?? null; }
  hasAttribute(name) { return this.attributes.has(name); }
  getAttribute(name) { return this.attributes.get(name) ?? null; }
  setAttribute(name, value) { this.attributes.set(name, value); }
  removeAttribute(name) { this.attributes.delete(name); }
  remove() { record('remove'); }
  // A field with a hint: it matches `:placeholder-shown` and a selector list naming `input[placeholder]`.
  matches(selector) { return selector === ':placeholder-shown' || selector.split(',').map((part) => part.trim()).includes('input[placeholder]'); }
  closest() { return this; }
  get isConnected() { return true; }
  getClientRects() { return [{}]; }
  getBoundingClientRect() { return { left: 0, right: this.offsetWidth, top: 0, bottom: 20, width: this.offsetWidth, height: 20 }; }
}

// A user text marked `data-cut-text`, shown or hidden (a track slot's cell hides
// its automatic value while the field holds the focus), placed by its `position`:
// 'absolute' draws it over the field of its cell (a track slot's automatic value),
// 'static' lays it out beside the field (a record order row's label); borders 1 px
// each and padding 4 px each, as a field's.
class FakeText {
  /**
   * @param {string} id @param {string} text @param {number} width @param {string} [position]
   * @param {string} [whole] The whole text it names in its `data-cut-text` when it shows only the start.
   */
  constructor(id, text, width, position = 'absolute', whole = '') {
    this.id = id;
    this.textContent = text;
    this.whole = whole;
    this.width = width;
    this.position = position;
    this.shown = true;
    /** @type {unknown} */
    this.parentElement = null;
  }
  matches(selector) { return selector.split(',').map((part) => part.trim()).includes('[data-cut-text]'); }
  /** @param {string} name */
  getAttribute(name) { return name === 'data-cut-text' ? this.whole : null; }
  contains(node) { return node === this; }
  get isConnected() { return true; }
  getClientRects() { return this.shown ? [{}] : []; }
  getBoundingClientRect() { return { left: 0, right: this.width, top: 0, bottom: 20, width: this.width, height: 20 }; }
}
/** @type {Map<string, FakeText>} */
const texts = new Map();

// A select's arrow takes 20 px of its border box beside its option's text, borders and
// padding; a select without it (`appearance: none`) takes none. A select lays out its
// option's text 0.4 px wider than the canvas measures it, rounded up to a whole pixel.
const ARROW = 20;

class FakeSelect {
  constructor() {
    this.type = 'select-one';
    this.className = '';
    this.style = {};
    /** @type {{ textContent: string }[]} */
    this.selectedOptions = [];
  }
  // A probe or a select of the page: both are in the document.
  get isConnected() { return true; }
  /** @param {{ textContent: string }} option */
  append(option) { this.selectedOptions = [option]; }
  remove() { record('remove'); }
  // As a probe (width auto), it takes its option's width; borders 1 px each, padding 4 px each.
  getBoundingClientRect() {
    return { width: Math.ceil(this.selectedOptions[0].textContent.length * CHARACTER_WIDTH + 0.4) + 10 + (this.style.appearance === 'none' ? 0 : ARROW) };
  }
}

/**
 * A select on the page (not a probe): its border box `width` px, borders 1 px each and
 * padding 4 px each, showing `option`.
 */
class FakeSelectField extends FakeSelect {
  /** @param {number} width @param {string} option */
  constructor(width, option) {
    super();
    this.width = width;
    this.selectedOptions = [{ textContent: option }];
    /** @type {Map<string, string>} */
    this.attributes = new Map();
  }
  getBoundingClientRect() { return { left: 0, right: this.width, top: 0, bottom: 20, width: this.width, height: 20 }; }
  getAttribute(name) { return this.attributes.get(name) ?? null; }
  setAttribute(name, value) { this.attributes.set(name, value); }
  // `focusVisible`: it holds the focus from the keyboard (`:focus-visible`).
  matches(selector) { return selector === ':focus-visible' ? this.focusVisible === true : selector.split(',').map((part) => part.trim()).includes('select'); }
  closest(selector) { return this.matches(selector) ? this : null; }
  getClientRects() { return [{}]; }
}

/**
 * The cell a field sits in, with the elements it lays out or places over the field.
 * @param {...object} children
 */
const cellOf = (...children) => {
  const cell = { children };
  for (const child of children) child.parentElement = cell;
  return cell;
};

// The page's elements: fields, selects (not their probes) and the texts they describe.
globalThis.Element = class { static [Symbol.hasInstance](object) { return object instanceof FakeInput || object instanceof FakeSelectField; } };
globalThis.HTMLInputElement = FakeInput;
globalThis.HTMLSelectElement = FakeSelect;
// The hidden hint copies below are plain objects.
globalThis.HTMLElement = Object;
globalThis.getComputedStyle = (element) => {
  record('read');
  return {
    position: element?.position ?? 'static',
    font: `500 ${pageFontSize}px sans-serif`, fontStyle: 'normal', fontWeight: '500', fontSize: `${pageFontSize}px`, fontFamily: 'sans-serif',
    borderLeftWidth: '1px', borderRightWidth: '1px', paddingLeft: '4px', paddingRight: '4px',
  };
};
/** The tooltip elements shown so far (`document.body.append` also receives the button-room probes). */
const appended = [];
globalThis.window = { innerWidth: 1000 };
globalThis.document = {
  getElementById: (id) => texts.get(id) ?? null,
  createRange: () => ({
    node: null,
    selectNodeContents(node) { this.node = node; },
    getBoundingClientRect() { return { width: this.node.textContent.length * CHARACTER_WIDTH }; }
  }),
  body: {
    append: (element, ...rest) => {
      if ([element, ...rest].some((node) => node instanceof FakeInput || node instanceof FakeSelect)) record('append');
      if (!(element instanceof FakeInput)) appended.push(element);
    }
  },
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

const { FIELD_HINT_LISTENERS, KEYBOARD_CONTROL, hintWidth } = await import('../../gbdraw/web/js/app/field-hint.js');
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
const hintCopyOf = (field, className = 'gfs-input gfs-query', value = undefined) => {
  /** @type {Map<string, string>} */
  const properties = new Map();
  const copy = {
    dataset: {}, className: '', textContent: '',
    style: { getPropertyValue: (name) => properties.get(name) ?? '', setProperty: (name, value) => { properties.set(name, value); } }
  };
  field.parentElement = { classList: { contains: (name) => name === 'hint-width-field' }, querySelector: () => copy };
  field.className = className;
  // As Vue mounts a field: `beforeMount` while it patches, `mounted` after, with one binding
  // (`?.`: the tests also run on a base whose directive has no `beforeMount`).
  const binding = { value };
  hintWidth.beforeMount?.(field, binding);
  hintWidth.mounted(field, binding);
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

test("a text field's suggestions arrow is counted to the layout unit by the tooltip's cut check and by the hidden copy alike", () => {
  // Room 63.375 - 2 - 8 - 13.375 = 40 px: fits; 63 px leaves 39.625 px: cut, though
  // whole-pixel scroll widths read the arrow as 13 px. The copy reserves the same
  // room, so a field that takes its hint's width shows it whole.
  const field = (offsetWidth) => {
    const input = new FakeInput({ type: 'text', offsetWidth, paddingInClientWidth: false });
    input.setAttribute('list', datalist('qualifiers', [{ value: 'gene' }]));
    return input;
  };
  assert.equal(focusTooltip(field(63.375)), null);
  assert.equal(focusTooltip(field(63)), 'Standard');
  assert.equal(hintCopyOf(field(62)).buttonRoom, `${SUGGESTIONS_ARROW}px`);
});

test("a field whose datalist offers no suggestion reserves no room for the arrow, beside one that offers some", () => {
  // The browser shows no arrow for a datalist that is empty or holds only disabled or
  // empty options, so its field takes the full room, even after a field in the same
  // font and classes was measured with the arrow, and the other way round.
  const field = (id) => {
    const input = new FakeInput({ type: 'text', offsetWidth: 50, paddingInClientWidth: false });
    input.setAttribute('list', id);
    return input;
  };
  const offering = datalist('offering', [{ value: 'gene' }]);
  assert.equal(hintCopyOf(field(datalist('empty', []))).buttonRoom, '0px');
  assert.equal(hintCopyOf(field(offering)).buttonRoom, `${SUGGESTIONS_ARROW}px`);
  assert.equal(hintCopyOf(field(datalist('none offered', [{ value: 'gene', disabled: true }, { value: '' }]))).buttonRoom, '0px');
  assert.equal(focusTooltip(field('missing')), null);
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

test("a select's hidden copy takes the option it shows and reserves its arrow's room, read apart from the option's rounding", () => {
  // The select takes its shown option's width, as an input takes its hint's: a longer
  // option chosen makes the copy, and so the select, wider. The arrow's room is the
  // select's width over the same select without the arrow, so the whole pixel its
  // option's text is rounded up to is not counted as the arrow's.
  const select = new FakeSelect();
  select.selectedOptions = [{ textContent: ' Auto (default) ' }];
  assert.deepEqual(hintCopyOf(select), { className: 'gfs-input gfs-query', hint: 'Auto (default)', buttonRoom: `${ARROW}px` });
  select.selectedOptions = [{ textContent: 'Automatic (per label)' }];
  assert.equal(hintCopyOf(select).hint, 'Automatic (per label)');
});

test("a field's hidden copy takes the wider of its own hint and the text the directive gives", () => {
  // A track slot field holds whole both its automatic value, which its cell shows over
  // the field while it is empty, and its hint ("px optional", the Contract's), which
  // shows once the field holds the focus.
  const field = () => new FakeInput({ type: 'text', offsetWidth: 64, paddingInClientWidth: false });
  assert.equal(hintCopyOf(field(), 'form-input', '45 px (auto; varies by record)').hint, '45 px (auto; varies by record)');
  assert.equal(hintCopyOf(field(), 'form-input', '0 px').hint, 'Standard');
  assert.equal(hintCopyOf(field(), 'form-input', '').hint, 'Standard');
});

// Vue calls `beforeMount` (`beforeUpdate`) of every field of a flush while it patches them, then
// their `mounted` (`updated`) hooks after it has patched them all; a `v-model` on a select
// chooses the select's option in its own `mounted` (`updated`), just before the field's
// `v-hint-width` hook, as it comes first on the element.

/**
 * A field's cell with the hidden copy `v-hint-width` writes; its writes are recorded ('write').
 * @param {FakeInput | FakeSelect} field
 * @param {string} className
 */
const pageCopy = (field, className) => {
  /** @type {Map<string, string>} */
  const properties = new Map();
  let copyClass = '';
  let copyText = '';
  const copy = {
    dataset: {},
    get className() { return copyClass; },
    set className(value) { record('write'); copyClass = value; },
    get textContent() { return copyText; },
    set textContent(value) { record('write'); copyText = value; },
    style: {
      getPropertyValue: (name) => properties.get(name) ?? '',
      setProperty: (name, value) => { record('write'); properties.set(name, value); }
    },
  };
  field.parentElement = { classList: { contains: (name) => name === 'hint-width-field' }, querySelector: () => copy };
  field.className = className;
  return () => ({ className: copy.className, hint: copy.textContent, buttonRoom: properties.get('--hint-button-room') });
};

/**
 * The copy a field's hook writes on the base (one field at a time), from the stub: the
 * field's classes, the wider of its own text and the given text, and its buttons' room.
 * @param {FakeInput | FakeSelect} field
 * @param {unknown} given
 */
const expectedCopy = (field, given) => {
  const select = field instanceof FakeSelect;
  const own = select ? (field.selectedOptions[0]?.textContent ?? '').trim() : field.placeholder;
  const text = typeof given === 'string' && given.length > own.length ? given : own;
  const offers = !select && (field.list?.options.some((option) => !option.disabled && option.value !== '') ?? false);
  const spin = field.className.split(' ').includes(NO_SPIN_CLASS) ? 0
    : ({ number: BUTTONS.number, search: clearButton(`500 ${pageFontSize}px sans-serif`) })[field.type] ?? 0;
  const room = select ? ARROW : spin + (offers ? SUGGESTIONS_ARROW : 0);
  return { className: field.className, hint: text, buttonRoom: `${room}px` };
};

/**
 * @typedef {{ field: FakeInput | FakeSelect, given?: unknown, model?: string, kind?: 'mount' | 'update' }} FlushEntry
 * `model`: the option text a `v-model` on the select chooses in its own after-hook.
 * `kind`: the patch's hooks where they are not the flush's. A field may stand in two entries:
 * Vue patches it twice in one flush (a component queued again by a later job), each patch
 * with its own binding, and runs its hooks in the order of the patches.
 */

/**
 * One Vue flush that mounts or updates the fields: every before-hook with a fresh binding,
 * then every after-hook with the same binding.
 * @param {FlushEntry[]} entries
 * @param {'mount' | 'update'} kind
 */
const flush = (entries, kind) => {
  const bindings = entries.map(({ given }) => ({ value: given }));
  const kinds = entries.map((entry) => entry.kind ?? kind);
  entries.forEach(({ field }, index) => hintWidth[kinds[index] === 'mount' ? 'beforeMount' : 'beforeUpdate']?.(field, bindings[index]));
  entries.forEach(({ field, model }, index) => {
    if (model !== undefined && field instanceof FakeSelect) field.selectedOptions = [{ textContent: model }];
    hintWidth[kinds[index] === 'mount' ? 'mounted' : 'updated'](field, bindings[index]);
  });
};

/** The events of a run of `action`. @param {() => void} action @returns {string[]} */
const traced = (action) => {
  trace = [];
  try { action(); return trace; } finally { trace = null; }
};

/** The index of the first write or probe removal, and whether a style read follows it. @param {string[]} events */
const readAfterWrite = (events) => {
  const first = events.findIndex((event) => event === 'write' || event === 'remove');
  return first >= 0 && events.slice(first).includes('read');
};

const inputField = (type) => new FakeInput({ type, offsetWidth: 64, paddingInClientWidth: false });

test('a mount flush reads every field before it writes any copy and puts probes in the page once', () => {
  const offering = datalist('ff-mount-offers', [{ value: 'gene' }]);
  const suggesting = inputField('text');
  suggesting.setAttribute('list', offering);
  const select = new FakeSelect();
  select.selectedOptions = [{ textContent: 'Auto (default)' }];
  const entries = [
    { field: inputField('number') }, { field: inputField('search') }, { field: suggesting },
    { field: select }, { field: inputField('text'), given: '45 px (auto; varies by record)' },
  ];
  const copies = entries.map(({ field }, index) => pageCopy(field, `ff-mount-${index} form-input`));
  const events = traced(() => flush(entries, 'mount'));
  assert.equal(readAfterWrite(events), false, events.join(' '));
  assert.equal(events.filter((event) => event === 'append').length, 1, events.join(' '));
  entries.forEach(({ field, given }, index) => assert.deepEqual(copies[index](), expectedCopy(field, given), String(index)));
});

test('an update flush in which two fields change reads both before it writes either copy', () => {
  const text = inputField('text');
  const number = inputField('number');
  const entries = [{ field: text, given: '5 px' }, { field: number }];
  const copies = entries.map(({ field }, index) => pageCopy(field, `ff-update-${index} form-input`));
  flush(entries, 'mount');
  entries[0].given = '45 px (auto; varies by record)';
  number.placeholder = 'Standard width';
  const events = traced(() => flush(entries, 'update'));
  assert.equal(readAfterWrite(events), false, events.join(' '));
  entries.forEach(({ field, given }, index) => assert.deepEqual(copies[index](), expectedCopy(field, given), String(index)));
});

test("a select's copy takes the option its v-model chooses after the flush's first hook", () => {
  // The number field's hook comes first; the select's v-model chooses its option in the
  // select's own `mounted`, after that hook, as Vue orders them.
  const select = new FakeSelect();
  select.selectedOptions = [{ textContent: 'Auto' }];
  const entries = [{ field: inputField('number') }, { field: select, model: 'Automatic (per label)' }];
  const copies = entries.map(({ field }, index) => pageCopy(field, `ff-model-${index} form-input`));
  flush(entries, 'mount');
  entries.forEach(({ field, given }, index) => assert.deepEqual(copies[index](), expectedCopy(field, given), `mount ${index}`));
  entries[1].model = 'Auto';
  flush(entries, 'update');
  entries.forEach(({ field, given }, index) => assert.deepEqual(copies[index](), expectedCopy(field, given), `update ${index}`));
});

const LONG_GIVEN = '45 px (auto; varies by record)';

test('a select patched twice in one flush ends with the option its last v-model hook chooses', () => {
  const select = new FakeSelect();
  select.selectedOptions = [{ textContent: 'Auto' }];
  const copy = pageCopy(select, 'ff-twice-select form-input');
  flush([{ field: select }], 'mount');
  flush([{ field: select, model: 'Short' }, { field: select, model: 'Automatic (per label)' }], 'update');
  assert.deepEqual(copy(), expectedCopy(select, undefined));
  assert.equal(copy().hint, 'Automatic (per label)');
});

test('a field patched twice in one flush ends with its last given text', () => {
  for (const type of ['text', 'number']) {
    for (const [first, last] of [['', LONG_GIVEN], [LONG_GIVEN, '']]) {
      const field = inputField(type);
      const copy = pageCopy(field, `ff-twice-${type} form-input`);
      // `beforeMount`, `beforeUpdate`, `mounted`, `updated`.
      flush([{ field, given: first }, { field, given: last, kind: 'update' }], 'mount');
      assert.deepEqual(copy(), expectedCopy(field, last), `${type}: '${first}' then '${last}'`);
    }
  }
});

test('after a flush that patches a field twice nothing holds it', () => {
  const field = inputField('number');
  const copy = pageCopy(field, 'ff-twice-held form-input');
  flush([{ field, given: '' }, { field, given: LONG_GIVEN, kind: 'update' }], 'mount');
  const written = copy();
  assert.deepEqual(written, expectedCopy(field, LONG_GIVEN));
  // A hook with no before-hook of its own writes nothing.
  field.placeholder = 'Standard width, changed later';
  hintWidth.updated(field, { value: '' });
  assert.deepEqual(copy(), written);
  flush([{ field, given: '' }], 'update');
  assert.deepEqual(copy(), expectedCopy(field, ''));
});

test('a field out of the page when the pass runs, patched twice, is written by neither hook and not held', () => {
  const gone = inputField('number');
  const stays = inputField('search');
  const goneCopy = pageCopy(gone, 'ff-twice-gone-0 form-input');
  const staysCopy = pageCopy(stays, 'ff-twice-gone-1 form-input');
  hintWidth.beforeUpdate?.(gone, { value: '' });
  hintWidth.beforeUpdate?.(gone, { value: LONG_GIVEN });
  hintWidth.beforeUpdate?.(stays, { value: undefined });
  Object.defineProperty(gone, 'isConnected', { configurable: true, get: () => false });
  // The gone field's first hook runs the flush's pass.
  hintWidth.updated(gone, { value: '' });
  hintWidth.updated(gone, { value: LONG_GIVEN });
  hintWidth.updated(stays, { value: undefined });
  assert.deepEqual(staysCopy(), expectedCopy(stays, undefined));
  const untouched = { className: '', hint: '', buttonRoom: undefined };
  assert.deepEqual(goneCopy(), untouched);
  // Back in the page, a hook alone and another field's flush write nothing to it.
  delete gone.isConnected;
  hintWidth.updated(gone, { value: LONG_GIVEN });
  flush([{ field: stays }], 'update');
  assert.deepEqual(goneCopy(), untouched);
});

test("every copy of a flush ends as the base's per-field write gives it, whatever changed", () => {
  const list = datalist('ff-outcome-list', []);
  const suggesting = inputField('text');
  suggesting.setAttribute('list', list);
  const typed = inputField('text');
  const classed = inputField('number');
  const search = inputField('search');
  const select = new FakeSelect();
  select.selectedOptions = [{ textContent: 'Auto' }];
  /** @type {FlushEntry[]} */
  const entries = [
    { field: classed }, { field: typed }, { field: suggesting }, { field: search }, { field: select },
    { field: inputField('text'), given: '5 px' },
  ];
  const copies = entries.map(({ field }, index) => pageCopy(field, `ff-outcome-${index} form-input`));
  const check = (step) => entries.forEach(({ field, given }, index) => assert.deepEqual(copies[index](), expectedCopy(field, given), `${step} ${index}`));
  flush(entries, 'mount');
  check('mount');
  const changes = [
    ['class', () => { classed.className = `ff-outcome-0 form-input ${NO_SPIN_CLASS}`; }],
    ['type', () => { typed.type = 'number'; }],
    ['own text', () => { search.placeholder = 'Find a feature by its name'; }],
    ['given text', () => { entries[5].given = '45 px (auto; varies by record)'; }],
    ['datalist gains', () => { datalists.get(list).options.push({ value: 'gene', disabled: false }); }],
    ['datalist loses', () => { datalists.get(list).options.length = 0; }],
    ['font alone', () => { pageFontSize = 12; }],
  ];
  try {
    for (const [step, change] of changes) {
      change();
      flush(entries, 'update');
      check(step);
    }
  } finally {
    pageFontSize = 10;
  }
});

test('a field taken out of the page before its hooks is skipped and not held', () => {
  const gone = inputField('number');
  const stays = inputField('search');
  const goneCopy = pageCopy(gone, 'ff-gone-0 form-input');
  const staysCopy = pageCopy(stays, 'ff-gone-1 form-input');
  hintWidth.beforeMount?.(stays, { value: undefined });
  hintWidth.beforeMount?.(gone, { value: undefined });
  Object.defineProperty(gone, 'isConnected', { configurable: true, get: () => false });
  hintWidth.mounted(stays, { value: undefined });
  assert.deepEqual(staysCopy(), expectedCopy(stays, undefined));
  assert.equal(goneCopy().hint, '');
  hintWidth.mounted(gone, { value: undefined });
  // Back in the page, it is not written by another field's flush: nothing holds it.
  delete gone.isConnected;
  const other = inputField('number');
  const otherCopy = pageCopy(other, 'ff-gone-2 form-input');
  flush([{ field: other }], 'mount');
  assert.deepEqual(otherCopy(), expectedCopy(other, undefined));
  assert.deepEqual(goneCopy(), { className: '', hint: '', buttonRoom: undefined });
});

test('a field whose hook runs alone is written, and a later flush reads its font again', () => {
  const search = inputField('search');
  const copy = pageCopy(search, 'ff-alone form-input');
  flush([{ field: search }], 'mount');
  assert.equal(copy().buttonRoom, '12px');
  pageFontSize = 12;
  try {
    flush([{ field: search }], 'update');
    assert.equal(copy().buttonRoom, '14px');
  } finally {
    pageFontSize = 10;
  }
});

/** The text of the tooltip a hovering pointer on the field shows, or null; the pointer then leaves. */
const pointerTooltip = (field) => {
  const before = appended.length;
  listener('pointerover')(/** @type {Event} */ (/** @type {unknown} */ ({ target: field, pointerType: 'mouse' })));
  const tooltip = appended.length > before && !appended[appended.length - 1].removed
    ? appended[appended.length - 1].textContent : null;
  listener('pointerout')(/** @type {Event} */ (/** @type {unknown} */ ({ target: field })));
  return tooltip;
};

test("the automatic value a field's cell shows over it is judged in place of the field's hidden hint, under the pointer too", () => {
  const field = new FakeInput({ type: 'text', offsetWidth: 100, paddingInClientWidth: false });
  // 29 characters, 145 px, in a 100 px box (room 90 px): cut, so the pointer shows it whole.
  const auto = new FakeText('slot-auto-1', '0 px (auto; varies by record)', 100);
  cellOf(auto, field);
  texts.set(auto.id, auto);
  field.setAttribute('aria-describedby', `help-slot ${auto.id}`);
  assert.equal(pointerTooltip(field), auto.textContent);
  assert.equal(focusTooltip(field), auto.textContent);
  // A text that fits shows no tooltip, and the field's own hint, hidden under it, is not judged.
  field.placeholder = 'a hint longer than the field can hold';
  auto.textContent = '45 px (auto)';
  assert.equal(pointerTooltip(field), null);
  // Once the cell hides it (the field holds the focus), the field's hint shows and is judged.
  auto.shown = false;
  assert.equal(focusTooltip(field), field.placeholder);
  // A described text outside the field's cell is not the field's own: the pointer leaves it alone.
  auto.shown = true;
  auto.textContent = '0 px (auto; varies by record)';
  cellOf(field);
  cellOf(auto);
  field.placeholder = 'Standard';
  assert.equal(pointerTooltip(field), null);
  texts.delete(auto.id);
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

test("a select's chosen record name drawn over it shows whole once in place of the select's hidden option, and keeps Escape", () => {
  // The Features list record picker hides its select's own text (its option: name · accession)
  // and draws the chosen record's name, cut with an ellipsis, and its accession, whole, over it
  // (`.feature-record-picker-shown`, a layer its cell places over the select). The select's
  // 64-character option is cut in its 200 px box (room 200 - 10 - 20 = 170 px).
  const select = new FakeSelectField(200, `${'n'.repeat(52)} · NC_000913`);
  // The name's 52 characters, 260 px, in a 150 px box (room 140 px): cut.
  const name = new FakeText('cut-feature-record-name', 'n'.repeat(52), 150, 'static');
  const layer = { position: 'absolute', contains: (node) => node === name };
  cellOf(select, layer);
  texts.set(name.id, name);
  select.setAttribute('aria-describedby', name.id);
  // Under the pointer and on keyboard focus, the name shows whole, once: not beside the option.
  assert.equal(pointerTooltip(select), name.textContent);
  select.focusVisible = true;
  assert.equal(focusTooltip(select), name.textContent);
  // Escape pressed in the select hides the tooltip and goes no further: the name is its own text.
  listener('focusin')(/** @type {Event} */ (/** @type {unknown} */ ({ target: select })));
  const tooltip = appended[appended.length - 1];
  assert.equal(tooltip.textContent, name.textContent);
  assert.equal(escapeTo(select), true);
  assert.equal(tooltip.removed, true);
  listener('focusout')(/** @type {Event} */ (/** @type {unknown} */ ({ target: select })));
  select.focusVisible = false;
  // A name that fits (52 characters in a 300 px box) shows no tooltip, though the hidden option is cut.
  name.width = 300;
  assert.equal(pointerTooltip(select), null);
  // A described text laid out beside the select in its cell (a record order row's label) is
  // not its own: the pointer shows the select's cut option.
  name.width = 150;
  cellOf(select, name);
  assert.equal(pointerTooltip(select), select.selectedOptions[0].textContent);
  texts.delete(name.id);
});

// A radio: no own text, focusable, focused from the keyboard.
class FakeRadio extends FakeInput {
  constructor() {
    super({ type: 'radio', offsetWidth: 16, paddingInClientWidth: false });
    this.tabIndex = 0;
    /** @type {never[]} */
    this.labels = [];
  }
  matches(selector) { return selector === ':focus-visible'; }
  closest() { return null; }
  querySelectorAll() { return []; }
}

test('a text that a focused control describes after the focus came shows on the next check', () => {
  // The arrow keys check a radio after focusing it; its change renders the cut names it describes.
  const radio = new FakeRadio();
  const before = appended.length;
  listener('focusin')(/** @type {Event} */ (/** @type {unknown} */ ({ target: radio })));
  assert.equal(appended.length, before);
  const name = new FakeText('cut-reset-target-record-1', 'a-very-long-record-name-that-is-cut:', 100);
  texts.set(name.id, name);
  radio.setAttribute('aria-describedby', name.id);
  listener('input')(/** @type {Event} */ (/** @type {unknown} */ ({ target: radio })));
  assert.equal(appended.length, before + 1);
  assert.equal(appended[appended.length - 1].textContent, name.textContent);
  listener('focusout')(/** @type {Event} */ (/** @type {unknown} */ ({ target: radio })));
  assert.equal(appended[appended.length - 1].removed, true);
  texts.delete(name.id);
});

test('Escape pressed in a control whose tooltip shows only a text it describes hides it and goes on', () => {
  // A search field's status line, a History row's values: the key is meant for the popup, list or dialog around the
  // control, which closes with the same press (OV-4014 fix round 8: the compact Editor and the History list).
  const radio = new FakeRadio();
  const name = new FakeText('cut-escape-described', 'a-very-long-record-name-that-is-cut:', 100);
  texts.set(name.id, name);
  radio.setAttribute('aria-describedby', name.id);
  listener('focusin')(/** @type {Event} */ (/** @type {unknown} */ ({ target: radio })));
  const tooltip = appended[appended.length - 1];
  assert.equal(tooltip.textContent, name.textContent);
  assert.equal(escapeTo(radio), false);
  assert.equal(tooltip.removed, true);
  listener('focusout')(/** @type {Event} */ (/** @type {unknown} */ ({ target: radio })));
  texts.delete(name.id);
});

// An element out of the Tab order (tabindex -1) that the focus reaches: a control of a roving tabindex (a drawing tab
// that is not selected, which the arrow keys focus), or a dialog that takes the focus when it opens. It holds a text
// within it, marked `data-cut-text`.
class FakeFocusTarget extends FakeInput {
  /** @param {string} role @param {FakeText} text */
  constructor(role, text) {
    super({ type: 'button', offsetWidth: 100, paddingInClientWidth: false });
    this.role = role;
    this.text = text;
    this.tabIndex = -1;
    /** @type {never[]} */
    this.labels = [];
  }
  matches(selector) {
    return selector === ':focus-visible' || selector.split(',').map((part) => part.trim()).includes(`[role="${this.role}"]`);
  }
  closest() { return null; }
  querySelectorAll() { return [this.text]; }
}

test('a control out of the Tab order shows its cut text on keyboard focus; a dialog that takes the focus shows none', () => {
  const name = new FakeText('drawing-name', 'A drawing name much longer than its tab holds', 100);
  const focusIn = (target) => listener('focusin')(/** @type {Event} */ (/** @type {unknown} */ ({ target })));
  const focusOut = (target) => listener('focusout')(/** @type {Event} */ (/** @type {unknown} */ ({ target })));
  const before = appended.length;
  const tab = new FakeFocusTarget('tab', name);
  focusIn(tab);
  assert.equal(appended.length, before + 1, 'the arrow keys focus a tab that is not selected: its cut name shows');
  assert.equal(appended[appended.length - 1].textContent, name.textContent);
  focusOut(tab);
  assert.equal(appended[appended.length - 1].removed, true);
  // A dialog opened from the keyboard takes the focus (its container, tabindex -1): no tooltip the user did not ask for.
  const dialog = new FakeFocusTarget('dialog', name);
  focusIn(dialog);
  assert.equal(appended.length, before + 1, 'a dialog that takes the focus shows no tooltip');
  focusOut(dialog);
});

test("a text that shows only a name's start, its end whole beside it, shows the whole name while the start is cut", () => {
  // A folded File header's chip (D-16): "BGC000" shows (30 px) of "BGC0000708.gbk", "0708.gbk" beside it.
  const start = new FakeText('file-chip-start', 'BGC000', 30, 'static', 'BGC0000708.gbk');
  const focusIn = (target) => listener('focusin')(/** @type {Event} */ (/** @type {unknown} */ ({ target })));
  const focusOut = (target) => listener('focusout')(/** @type {Event} */ (/** @type {unknown} */ ({ target })));
  const header = new FakeFocusTarget('button', start);
  const before = appended.length;
  focusIn(header);
  assert.equal(appended.length, before + 1, 'the start is cut: the tooltip shows');
  assert.equal(appended[appended.length - 1].textContent, 'BGC0000708.gbk');
  focusOut(header);
  // Room 100 - 2 - 8 = 90 px for the 30 px start: the name shows whole, and no tooltip shows.
  start.width = 100;
  focusIn(header);
  assert.equal(appended.length, before + 1, 'the whole name shows: no tooltip');
  focusOut(header);
});

// Every field whose hint is its automatic value (`autoValueText(...)` in index.html) takes its hint's width
// (`v-hint-width` in a `.hint-width-field` cell), so the automatic text shows whole in every language (OV-4283: a
// Depth series' Small Tick kept a fixed column and cut id 'Tidak ada' and vi 'Không có'). A tag is read with its
// quoted attribute values whole, since a value may hold '>' (Label Spacing's @blur). Plot Title stays out: its
// placeholder starts with the mode (`mode === 'circular' ? autoValueText(...) : ...`), and index.html says why.
test('every automatic-value field in the page takes its hint\'s width', async () => {
  const { readFileSync } = await import('node:fs');
  const page = readFileSync(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  const placeholder = ':placeholder="autoValueText(';
  const fields = [...page.matchAll(/<(?:input|select)\b(?:[^>"']|"[^"]*"|'[^']*')*>/g)]
    .map((match) => match[0])
    .filter((tag) => tag.includes(placeholder));
  assert.ok(fields.length > 0);
  assert.equal(fields.length, page.split(placeholder).length - 1);
  const fixed = fields.filter((field) => !/\sv-hint-width[\s>]/.test(field));
  assert.deepEqual(fixed, []);
});

// A hint's hidden copy takes its field's classes, and a field's classes may run a transition (`.form-input` is
// `transition-all`). The copy's own rule in the served stylesheet turns it off, with a class and an attribute, so it
// outranks any one class: else a copy whose classes are written after the page's style was read (a flush reads every
// field before it writes a copy) goes from a bare span's style (16 px text, no padding) to the field's over the
// transition, and its field's width follows it (OV-4204: after Circular, Linear, Circular 17 fields, among them the
// track slot gaps, were 20-34 % wider while the transition ran, and at their resting width 2 s later).
test("a field's hidden copy takes its classes without their transition", async () => {
  const { readFileSync } = await import('node:fs');
  const stylesheet = readFileSync(new URL('../../gbdraw/web/css/tailwind.css', import.meta.url), 'utf8')
    .replace(/\/\*[\s\S]*?\*\//g, '');
  const copyRules = [...stylesheet.matchAll(/([^{}]*\[data-hint-width\][^{}]*)\{([^}]*)\}/g)]
    .filter(([, selector]) => !selector.includes('::'));
  assert.deepEqual(copyRules.map(([, selector]) => selector.trim()), ['.hint-width-field > [data-hint-width]']);
  assert.match(copyRules[0][2], /(?:^|;)\s*transition:\s*none\s*(?:;|$)/);
  assert.match(stylesheet, /\.form-input\s*\{[^}]*transition-property:\s*all/);
});

// A record name (`<record-name>` in index.html) is user content that may end with an ellipsis: it shows whole on the
// keyboard focus of its row, from the focusable summary that holds it or from the row's control that names its
// `cut-id` in aria-describedby (the comparison pair's radios, the alignment inspector's focusable line, the missing
// BLAST TSV dialog's file button, the record layout's row field).
test('every record name in the page shows whole on keyboard focus of its row', async () => {
  const { readFileSync } = await import('node:fs');
  const page = readFileSync(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  const described = [...page.matchAll(/\s:?aria-describedby="([^"]*)"/g)].map((match) => match[1]);
  const names = [...page.matchAll(/<record-name\s(?:[^>"']|"[^"]*"|'[^']*')*>/g)];
  assert.ok(names.length > 0);
  const unreached = names.filter((match) => {
    if (page.lastIndexOf('<summary', match.index) > page.lastIndexOf('</summary>', match.index)) return false;
    const id = /\s:cut-id="`([^`"]+)`"/.exec(match[0]);
    return !id || !described.some((value) => value.includes(id[1]));
  }).map((match) => match[0]);
  assert.deepEqual(unreached, []);
});

// The class sets that a page's own stylesheet cuts with an ellipsis or a line clamp: each selector made only of classes
// (`.a` or `.a.b`) of a rule that sets `text-overflow: ellipsis` or `-webkit-line-clamp`.
const styleCuts = (source) => [...source.matchAll(/<style>([\s\S]*?)<\/style>/g)]
  .flatMap((style) => [...style[1].matchAll(/([^{}]+)\{([^{}]*)\}/g)])
  .filter((rule) => /text-overflow:\s*ellipsis|-webkit-line-clamp/.test(rule[2]))
  .flatMap((rule) => rule[1].replace(/\/\*[\s\S]*?\*\//g, '').split(',').map((selector) => selector.trim()))
  .filter((selector) => /^(?:\.[\w-]+)+$/.test(selector))
  .map((selector) => selector.slice(1).split('.'));

// The elements of a template that an ellipsis may cut (`truncate`, `text-ellipsis` or `line-clamp-<n>` in a class, or
// a class set in `stylesheetCuts`), each with its line, its open tag, the open tags around it and the `{{ ... }}` values
// it shows. A value inside a `data-cut-text` element within it counts as that element's own. Tags are read with their
// quoted attribute values whole; void and self-closed tags hold nothing.
const cutElements = (source, stylesheetCuts = []) => {
  const VOID = new Set(['input', 'img', 'br', 'hr', 'meta', 'link', 'source', 'col', 'area', 'base', 'wbr', 'embed', 'param', 'track']);
  const CUT = /\b(?:truncate|text-ellipsis|line-clamp-\d+)\b/;
  const cuts = (classes) => {
    const tokens = new Set(classes.split(/\s+/));
    return CUT.test(classes) || stylesheetCuts.some((set) => set.every((name) => tokens.has(name)));
  };
  const marked = (tag) => /\s:?data-cut-text(?=[\s=>/])/.test(tag);
  const stack = [];
  const closed = [];
  for (const match of source.matchAll(/<(\/?)([a-zA-Z][\w-]*)((?:[^>"']|"[^"]*"|'[^']*')*)>/g)) {
    const [tag, close, name] = match;
    if (name === 'script' || name === 'style') continue;
    if (close) {
      const at = stack.map((element) => element.name).lastIndexOf(name);
      if (at < 0) continue;
      const [element] = stack.splice(at);
      closed.push({ ...element, end: match.index });
      continue;
    }
    const classes = [...tag.matchAll(/\s:?class="([^"]*)"/g)].map((part) => part[1]).join(' ');
    const element = {
      name, tag, start: match.index + tag.length, end: match.index + tag.length,
      line: source.slice(0, match.index).split('\n').length, around: stack.map((open) => open.tag), cut: cuts(classes)
    };
    if (VOID.has(name) || tag.endsWith('/>')) closed.push(element);
    else stack.push(element);
  }
  const markedRanges = closed.filter((element) => marked(element.tag));
  return closed.filter((element) => element.cut).map((element) => {
    let shown = source.slice(element.start, element.end);
    for (const inner of markedRanges.filter((other) => other !== element && other.start > element.start && other.end <= element.end)) {
      shown = shown.replace(source.slice(inner.start, inner.end), '');
    }
    const values = [...shown.matchAll(/\{\{([\s\S]*?)\}\}/g)].map((part) => part[1].trim());
    return { ...element, values, holder: [element.tag, ...element.around.toReversed()].find(marked) ?? null };
  });
};

// A value shown in a template that is not a translated literal (`t('...')`) may be user content: a file name, a record
// ID, a feature's, a drawing's or a group's name, a Session title. Where an ellipsis may cut it, it carries
// `data-cut-text` (itself or the element around it), so the house tooltip (app/field-hint.js) shows it whole under the
// pointer, and the keyboard reaches it: a focusable element holds it, or a control names its id in aria-describedby
// (the row's own control; no new tab stop on plain text). The rule reads where each text comes from (its bound value),
// not what it says. A component's text (js/components.js) is held to the first rule; its keyboard reach is its use
// site's (RecordName: the test above; ActionMenu: its summary).
test('every cut text that shows a bound value shows whole on pointer and keyboard focus', async () => {
  const { readFileSync } = await import('node:fs');
  const page = readFileSync(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  const components = readFileSync(new URL('../../gbdraw/web/js/components.js', import.meta.url), 'utf8');
  const translated = /^t\(\s*'(?:[^'\\]|\\.)*'\s*\)$/;
  const bound = (element) => element.values.some((value) => !translated.test(value));
  const described = [...page.matchAll(/\s:?aria-describedby="([^"]*)"/g)].map((match) => match[1]);
  // A tag matches a part of the tooltip's selector list of controls (`KEYBOARD_CONTROL`: `name`, `name[attribute]`,
  // `[attribute="value"]`), its attributes written as text or bound.
  const matchesPart = (tag, part) => {
    const [, name, attribute, value] = /^([\w-]*)(?:\[([\w-]+)(?:="([^"]*)")?\])?$/.exec(part) ?? [];
    if (name === undefined || (name && name !== /^<([\w-]+)/.exec(tag)?.[1])) return false;
    const found = attribute ? new RegExp(`\\s:?${attribute}(?:="([^"]*)")?[\\s/>]`).exec(tag) : null;
    return !attribute || (Boolean(found) && (value === undefined || found?.[1] === value));
  };
  const control = (tag) => KEYBOARD_CONTROL.split(',').some((part) => matchesPart(tag, part.trim()));
  // A label holds its field's text: the field's focus shows it. An element out of the Tab order is reached only when
  // something moves the focus to it, as the tooltip judges it: a roving tabindex (bound, -1 while it is not current,
  // and the arrow keys focus it) reaches a control (`KEYBOARD_CONTROL`), never another element; a fixed tabindex -1
  // reaches nothing (a dialog that takes the focus when it opens shows no tooltip).
  const focusable = (tag) => {
    if (/\stabindex="-1"/.test(tag)) return false;
    if (/\s:tabindex="[^"]*-1/.test(tag)) return control(tag);
    return /^<(?:button|a|summary|select|textarea|label)\b/.test(tag) || /\s:?tabindex="/.test(tag);
  };
  // An id is written as text, as a template (`cut-...-${key}`), or as a value whose name the describing control reads.
  const named = (tag) => {
    const id = /\sid="([^"]+)"/.exec(tag)?.[1] ?? /\s:id="`(.*?)`"/.exec(tag)?.[1] ?? /\s:id="[^"]*?([\w$]+)"/.exec(tag)?.[1];
    return Boolean(id) && described.some((value) => value.includes(id));
  };
  const site = (element) => `${element.line}: ${element.tag.replace(/\s+/g, ' ').slice(0, 120)}`;
  const pageTexts = cutElements(page, styleCuts(page)).filter(bound);
  const componentTexts = [...components.matchAll(/template: `([^`]*)`/g)].flatMap((match) => cutElements(match[1])).filter(bound);
  assert.ok(pageTexts.length > 0 && componentTexts.length > 0);
  assert.deepEqual([...pageTexts, ...componentTexts].filter((element) => !element.holder).map(site), [], 'no data-cut-text');
  const unreached = pageTexts.filter((element) => element.holder && !named(element.holder)
    && ![element.tag, ...element.around].some(focusable));
  assert.deepEqual(unreached.map(site), [], 'no keyboard reach');
});
