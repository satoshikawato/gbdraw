// @ts-check
/** @import { InputFileRef } from './services/history-files.js' */
/** @import { InputFileKind } from './services/drawing/inputs.js' */
/** @import { Wording } from './utils/i18n.js' */
/** @import { RecordDisplayRowView } from './services/record-display-model.js' */
/** @import { TooltipPlacement } from './utils/tooltip-placement.js' */
import { state } from './state.js';
import {
  colorSwatchView,
  colorValueForMode,
  colorValueMode,
  isTypeColorValue,
  ruleFill,
  toNativeColorInputValue
} from './utils/color-utils.js';

import { normalizeUserFacingError, operationErrorTitle, generationRecoveryGuidance } from './utils/error-normalization.js';
import { italicSegments } from './utils/markup-preview.js';
import { parseMarkupInertly } from './utils/inert-markup.js';
import { joinSentences, msg, t, textParts, tm, tn, uiLocale } from './utils/i18n.js';
import { limitedList, listWithMoreText, moreLine } from './utils/limited-list.js';
import { placeTooltip } from './utils/tooltip-placement.js';
import { detectedTopologyNote } from './services/record-display-model.js';
import { fileNameEnd, nameEndFit } from './app/file-card.js';
import { specificRuleHasQualifier } from './services/specific-color-rules.js';

import { getLinearSourceDefaultDefinition, getLinearSourceDefaultSubtitle, resolveLinearRecordEffectiveDefinition } from './services/linear-sources.js';
import { SETTINGS_SECTIONS, settingsEntriesOf, settingsEntryName, settingsEntryOf, settingsSectionElement, settingsScrollOwner, settingsShortText, settingsView } from './services/settings-sections.js';
import { SETTING_NOTE_APPLIES, SETTING_NOTE_ONE_CIRCLE_CHANGE, settingApplicationNote, settingClassNote, settingClockLabel } from './services/setting-application.js';
import { prefetchPyodideBootAssets } from './services/pyodide-assets.js';
import { isInputFileRef } from './services/history-files.js';
import { showChosenFileRefusal } from './services/file-content-cache.js';
import { projectPreviewSurface } from './app/ui.js';
import { settleCommittedField } from './app/committed-value.js';
import { sessionFilesOfKind } from './services/drawing/inputs.js';
import { droppedItems, filesOfDrop } from './services/dropped-files.js';
import { matchesFileNames } from './services/input-types.js';
/** @import { DroppedFiles } from './services/dropped-files.js' */
/** @import { UserFacingError } from './utils/error-normalization.js' */
/** @import { TranslationParams } from './utils/i18n.js' */
/** @import { SettingApplicationClass, SettingApplicationId } from './services/setting-application.js' */
/** @import { Ref } from './utils/reactivity.js' */
/** @import { LiveSettingItem } from './services/session-request.js' */

/** @import { SettingsEntry, SettingsSectionKey } from './services/settings-sections.js' */
/** @import { SettingsPaneView } from './app/settings-pane.js' */

const { h, ref, reactive, computed, inject, nextTick, watch, useId, onMounted, onBeforeUnmount } = window.Vue;

/** @typedef {{ element: HTMLElement, returnFocus: HTMLElement | SVGElement | null }} FocusScope */
/** @type {FocusScope[]} */
const focusScopes = [];

// A dialog taller than the window scrolls inside it (OV-4500). Focus a control
// of the dialog `root` without moving the page, then scroll the dialog's own
// scrolling boxes, inside their scroll padding (which keeps clear of the rows
// that stick to their edges), until the control is in view, so Enter never acts
// on a control the user cannot see.
/** @param {HTMLElement} root @param {HTMLElement} target */
const focusInDialog = (root, target) => {
  target.focus({ preventScroll: true });
  for (let box = target.parentElement; box && root.contains(box); box = box.parentElement) {
    const style = getComputedStyle(box);
    if (box.scrollHeight <= box.clientHeight || !/auto|scroll/.test(style.overflowY)) continue;
    const view = box.getBoundingClientRect();
    const shown = target.getBoundingClientRect();
    const below = shown.bottom - (view.bottom - (parseFloat(style.scrollPaddingBottom) || 0));
    const above = (view.top + (parseFloat(style.scrollPaddingTop) || 0)) - shown.top;
    if (below > 0) box.scrollTop += below;
    else if (above > 0) box.scrollTop -= above;
  }
};

// A choice dialog's use marks the rows that stick to the panel's edges over its
// padding, `data-dialog-sticky="top"` (its title) and `="bottom"` (its answer
// row); they cover the text scrolling under them (OV-4500). The panel's scroll
// padding on that side is the row's height, so a control that takes focus
// (focusInDialog, Tab) and the lines Page Down brings in stop clear of it; a
// side without a marked row keeps the panel's class value. A row's height
// changes when its text wraps (the window's width, the UI language), and a
// later question in the same dialog can swap its rows, so the panel is
// measured again on both. Vue runs the panel's `mounted` before the one of
// v-dialog-focus on its overlay, so the first focus sees the measured padding.
/** @type {WeakMap<HTMLElement, ResizeObserver>} */
const stickyRowObservers = new WeakMap();
/** @param {HTMLElement} panel */
const fitScrollPaddingToStickyRows = (panel) => {
  for (const side of ['top', 'bottom']) {
    const row = panel.querySelector(`[data-dialog-sticky="${side}"]`);
    panel.style.setProperty(`scroll-padding-${side}`, row ? `${row.getBoundingClientRect().height}px` : '');
  }
};
/** @param {HTMLElement} panel */
const observeStickyRows = (panel) => {
  const observer = stickyRowObservers.get(panel) || new ResizeObserver(() => fitScrollPaddingToStickyRows(panel));
  stickyRowObservers.set(panel, observer);
  observer.disconnect();
  panel.querySelectorAll('[data-dialog-sticky]').forEach((row) => observer.observe(row));
  fitScrollPaddingToStickyRows(panel);
};
const stickyScrollPadding = {
  mounted: observeStickyRows,
  updated: observeStickyRows,
  /** @param {HTMLElement} panel */
  unmounted: (panel) => stickyRowObservers.get(panel)?.disconnect()
};

// UI-02, UI-03: a dialog takes focus when it mounts (its element marked
// data-dialog-initial-focus, else its first enabled button, else the dialog)
// and, when it unmounts with focus inside it or lost, returns focus to the
// element that had it before. A dialog that closes while it holds the return
// target of a later one hands that one its own return target.
export const dialogFocus = {
  /** @param {HTMLElement} element */
  beforeMount(element) {
    const active = document.activeElement;
    // An SVG opener (a preview Legend row or record definition) takes focus back too.
    const opener = active instanceof HTMLElement || active instanceof SVGElement ? active : null;
    focusScopes.push({ element, returnFocus: opener !== document.body ? opener : null });
  },
  /** @param {HTMLElement} element */
  mounted(element) {
    const dialog = element.matches('[role="dialog"]') ? element : element.querySelector('[role="dialog"]');
    const target = element.querySelector('[data-dialog-initial-focus]')
      || dialog?.querySelector('button:not(:disabled)') || dialog;
    if (target instanceof HTMLElement) focusInDialog(element, target);
    // A text field that starts with text has it selected, so typing replaces it.
    if (target instanceof HTMLInputElement) target.select();
  },
  /** @param {HTMLElement} element */
  beforeUnmount(element) {
    const index = focusScopes.findIndex((scope) => scope.element === element);
    if (index < 0) return;
    const [{ returnFocus }] = focusScopes.splice(index, 1);
    for (const scope of focusScopes) {
      if (scope.returnFocus && element.contains(scope.returnFocus)) scope.returnFocus = returnFocus;
    }
    const active = document.activeElement;
    if (active && active !== document.body && !element.contains(active)) return;
    if (returnFocus?.isConnected) returnFocus.focus({ preventScroll: true });
  }
};

/** @param {Node} node @returns {string} */
const visibleText = (node) => {
  if (node.nodeType === Node.TEXT_NODE) return node.textContent || '';
  if (!(node instanceof Element) || node.matches('button, input, select, textarea, [hidden], [aria-hidden="true"]')) return '';
  return Array.from(node.childNodes, visibleText).join(' ');
};

// R12 (UI-04): a tip is named after what it explains, "Help: <label>": the
// author name or visible text of the element that holds it, after the name of
// the row group it is in (this function). The name comes from the page text,
// so the tip reads it when it mounts and again after a UI locale switch has
// re-rendered the page. `label` names a tip whose holder has no such text.
/** @param {Element | null} tip */
const helpTipName = (tip) => {
  const holder = tip?.parentElement;
  const group = holder?.closest('[role="group"][aria-label]')?.getAttribute('aria-label') || '';
  const label = holder?.getAttribute('aria-label') || (holder ? visibleText(holder) : '');
  return `${group} ${label}`.replace(/\s+/g, ' ').trim();
};

// A sentence with elements inside it, kept as one translation key (D-04 of the
// translation work): `text` is the shown text of the key, `t('…')` without
// values; a `{name}` placeholder with a slot of that name shows the slot, and
// `params` fill the others (`textParts`). With `textClass`, the text around
// the slots is in spans of that class (`sr-only`: only the slots are seen).
// Registered globally in app.js.
export const I18nText = {
  props: {
    text: { type: String, required: true },
    params: { type: Object, default: null },
    textClass: { type: String, default: null }
  },
  /**
   * @param {{ text: string, params: TranslationParams | null, textClass: string | null }} props
   * @param {{ slots: Readonly<Record<string, (() => unknown[]) | undefined>> }} context
   */
  setup: (props, { slots }) => () => textParts(props.text, Object.keys(slots), props.params ?? undefined)
    .flatMap((part) => ('slot' in part
      ? (slots[part.slot]?.() ?? [])
      : [props.textClass ? h('span', { class: props.textClass }, part.text) : part.text]))
};

// Loading indicator (Owner decision 2026-10-11): the logo drawn in one stroke. The markup and the
// motion live in index.html (#gbdraw-loader-template and the .gbdraw-loader
// styles); each instance gets its own mask ids. The boot splash holds a static
// copy of the same markup because it renders before Vue mounts.
export const GbdrawLoader = {
  template: '#gbdraw-loader-template',
  setup() {
    const id = `gbdraw-loader-${useId()}`;
    return { ids: { a: `${id}-a`, b: `${id}-b` } };
  }
};

// Every tip is a disclosure button (PD-OI-057). One text source feeds the
// visible tooltip and the accessible description, identified by `id` or an
// automatic id; the control that a tip explains references that id through
// aria-describedby. The description is a hidden element teleported to <body>,
// so the text around the tip stays its visible label and screen readers do
// not read the tip text twice. Mouse hover and keyboard focus show the
// tooltip, a click or tap toggles it, and Escape or blur closes it; an
// Escape with the tooltip closed reaches the dialog around the tip. Place
// tips outside <label> so they never change the accessible name of a label or
// its control. The default slot replaces the question mark (the layout warning
// beside the compact Generate button shows a warning mark).
export const HelpTip = {
  template: '#help-tip-template',
  props: ['text', 'id', 'label'],
  /** @param {{ text?: string, id?: string | null, label?: string }} props */
  setup(props) {
    const automaticId = `help-tip-${useId()}`;
    const descriptionId = computed(() => props.id || automaticId);
    const name = ref('');
    const hovered = ref(false);
    const keyboardFocus = ref(false);
    const pinned = ref(false);
    const visible = computed(() => hovered.value || keyboardFocus.value || pinned.value);
    const style = reactive(/** @type {Partial<TooltipPlacement>} */ ({}));
    const trigger = ref(null);
    const tooltip = /** @type {Ref<HTMLElement | null>} */ (ref(null));
    // Centred on the icon, above it or below it (utils/tooltip-placement.js).
    const position = () => {
      if (!trigger.value) return;
      Object.assign(style, placeTooltip(trigger.value.getBoundingClientRect(), tooltip.value, window.innerWidth));
    };
    // Again once the tooltip is shown, with its size.
    watch(visible, (/** @type {boolean} */ open) => { if (open) { position(); void nextTick(position); } });
    // A touch tap also reports pointerenter; only a hovering pointer shows it.
    const onEnter = (/** @type {PointerEvent} */ event) => { hovered.value = event.pointerType !== 'touch'; };
    const onLeave = () => { hovered.value = false; };
    const onFocus = () => { keyboardFocus.value = Boolean(trigger.value?.matches?.(':focus-visible')); };
    const close = () => {
      hovered.value = false;
      keyboardFocus.value = false;
      pinned.value = false;
    };
    // Escape closes an open tooltip and goes no further; with the tooltip
    // closed it reaches the dialog or popup that holds the tip.
    const onEscape = (/** @type {KeyboardEvent} */ event) => {
      if (!visible.value) return;
      event.stopPropagation();
      close();
    };
    const toggle = () => { pinned.value = !pinned.value; };
    const readName = () => { name.value = helpTipName(trigger.value?.closest('.help-tip') || null); };
    onMounted(readName);
    watch(uiLocale, () => nextTick(readName));
    return { descriptionId, name, visible, style, trigger, tooltip, onEnter, onLeave, onFocus, close, onEscape, toggle };
  }
};

// OV-912: the preview zoom and pan change on every wheel tick and pan frame.
// Only the zoom label and the preview surface read them, so a change renders
// the label and writes the surface style instead of rendering the whole app.
// The values stay in `state` for History, the Session, and the pan and zoom
// owner (app/ui.js), which writes them and nothing else.
export const PreviewZoomPercent = {
  setup: () => ({ zoom: state.zoom }),
  template: '{{ Math.round(zoom * 100) }}%'
};

/** @type {WeakMap<HTMLElement, () => void>} */
const previewTransformStops = new WeakMap();
// `v-preview-transform` on the preview surface: its style shows the view (the
// pan, the zoom, a gesture, a held transition, the hidden Load figure, OV-2702)
// from its creation (before it is inserted) until it unmounts, through the one
// projection of the view (`projectPreviewSurface`, app/ui.js).
export const previewTransform = {
  /** @param {HTMLElement} element */
  beforeMount: (element) => {
    previewTransformStops.set(element, projectPreviewSurface(element, state));
  },
  /** @param {HTMLElement} element */
  unmounted: (element) => {
    previewTransformStops.get(element)?.();
    previewTransformStops.delete(element);
  }
};

/**
 * The title and disabled state of the Reset layout button.
 * @typedef {{ title: string, disabled: boolean }} ResetLayoutState
 */
/** @type {WeakMap<HTMLElement, () => void>} */
const resetLayoutStateStops = new WeakMap();
// `v-reset-layout-state` on the Reset layout button: its title and disabled
// state follow the function it is given, which the app template creates but
// does not call. Its availability changes at the first pan frame or wheel tick
// from an unmoved view; that change renders this button, not the whole app
// (OV-2723).
export const resetLayoutState = {
  /** @param {HTMLButtonElement} element @param {{ value: () => ResetLayoutState }} binding */
  beforeMount: (element, binding) => {
    resetLayoutStateStops.set(element, watch(
      () => binding.value(),
      (/** @type {ResetLayoutState} */ { title, disabled }) => {
        element.title = title;
        element.disabled = disabled;
      },
      { immediate: true }
    ));
  },
  /** @param {HTMLButtonElement} element */
  unmounted: (element) => {
    resetLayoutStateStops.get(element)?.();
    resetLayoutStateStops.delete(element);
  }
};

/** @type {WeakMap<HTMLElement, () => void>} */
const previewPanningStops = new WeakMap();
// `v-preview-panning` on the preview viewport: its attribute
// `data-preview-panning` follows the panning flag, which the stylesheet reads
// (an item shows the canvas's cursor and no hint while the figure is panned),
// so the app template does not read the flag (OV-912). An attribute, not a
// class: the viewport's class binding rewrites its classes.
export const previewPanning = {
  /** @param {HTMLElement} element */
  beforeMount: (element) => {
    previewPanningStops.set(element, watch(
      () => state.isPanning.value,
      (/** @type {boolean} */ panning) => { element.toggleAttribute('data-preview-panning', panning); },
      { immediate: true }
    ));
  },
  /** @param {HTMLElement} element */
  unmounted: (element) => {
    previewPanningStops.get(element)?.();
    previewPanningStops.delete(element);
  }
};

// `v-preview-markup="svgContent"` on the preview surface: its children are the
// Result's markup, as `v-html` would set them, at the same points of the
// patch. The markup is parsed outside the page document (OV-1030).
/** @param {HTMLElement} element @param {string | null | undefined} markup */
const setPreviewMarkup = (element, markup) => {
  element.replaceChildren(parseMarkupInertly(markup));
};
export const previewMarkup = {
  /** @param {HTMLElement} element @param {{ value: string | null | undefined }} binding */
  beforeMount: (element, { value }) => setPreviewMarkup(element, value),
  /** @param {HTMLElement} element @param {{ value: string | null | undefined, oldValue: string | null | undefined }} binding */
  beforeUpdate: (element, { value, oldValue }) => {
    if (value !== oldValue) setPreviewMarkup(element, value);
  }
};

// The heading of a settings section: its icon and title from the catalog
// (services/settings-sections.js), which the section index shows too.
export const SettingsSectionTitle = {
  props: { section: { type: String, required: true } },
  /** @param {{ section: SettingsSectionKey }} props */
  setup: (props) => ({ entry: SETTINGS_SECTIONS.find((section) => section.key === props.section) }),
  template: '<i class="ph" :class="entry.icon" aria-hidden="true"></i> {{ tm(entry.title) }}'
};

// The timing note of a `SETTING_APPLICATION` row (services/setting-application.js),
// placed inside that row's `data-setting` scope, in the heading or label of
// the setting it marks (PD-OI-037 rev 3). A change that applies on Generate,
// wholly or in part, shows a clock icon: a `HelpTip` named "Applies on
// Generate" whose tooltip and description are the note, inside a wrapper
// marked `data-timing-clock`, with `data-applies-on-generate="<key>"` for a
// Generate row. A change that
// applies at once shows nothing; an export-only row shows its note as a line.
// A live setting row the shown Result cannot draw applies on Generate (the
// injected `SETTING_NOTE_APPLIES` predicate of the committed request, made
// once per render; `SETTING_NOTE_ONE_CIRCLE_CHANGE` names a pending change
// that enters or leaves One circle). An `item` (an annotation item, a Linear row) states that
// one item's value; `application` replaces the row's class where it follows
// state (Palette Instant Preview); `id` names the description, which the
// one control of a field references through aria-describedby. While the note
// shows nothing, `id` names an empty hidden span, so that reference keeps its
// target.
export const SettingNote = {
  components: { HelpTip },
  props: {
    setting: { type: String, required: true },
    item: { type: Object, default: null },
    application: { type: String, default: null },
    id: { type: String, default: null }
  },
  /** @param {{ setting: SettingApplicationId, item: LiveSettingItem | null, application: SettingApplicationClass | null, id: string | null }} props */
  setup: (props) => {
    const appliesFor = /** @type {(item: LiveSettingItem | null) => (requestPath: string) => boolean} */ (inject(SETTING_NOTE_APPLIES, () => () => true));
    const oneCircleChange = /** @type {() => boolean} */ (inject(SETTING_NOTE_ONE_CIRCLE_CHANGE, () => false));
    return {
      note: computed(() => (props.application ? settingClassNote(props.application)
        : settingApplicationNote(props.setting, appliesFor(props.item), oneCircleChange()))),
      label: computed(settingClockLabel)
    };
  },
  template: `<span v-if="note.display === 'clock'" class="apply-note" data-timing-clock
    :data-applies-on-generate="note.application === 'generate' ? setting : null"><help-tip :id="id" :text="note.text" :label="label"><i
    class="ph ph-clock" aria-hidden="true"></i></help-tip></span><span v-else-if="note.display === 'hint'" :id="id" class="ui-hint block">{{ note.text }}</span><span
    v-else-if="id" :id="id" hidden></span>`
};

// `v-settings-section="'<key>'"` on the element of a settings section: it
// names the section (`data-settings-section`) and tells the stylesheet whether
// the docked rail entry shows it (`data-settings-in-dock`). The pane says which
// display shows, so the stacked display ignores the second attribute. A section
// in the popup beside the Result (`data-settings-floating`) is open there; back
// in the pane its disclosure is open or closed as it was, which the attribute
// remembers.
/** @param {HTMLElement} element @param {{ value: SettingsSectionKey }} binding */
export const settingsSection = (element, { value }) => {
  element.dataset.settingsSection = value;
  element.dataset.settingsInDock = String(settingsEntryOf(value) === state.settingsPaneDocked.value);
  const floating = state.settingsPopup.value?.section === value;
  const details = /** @type {HTMLDetailsElement | null} */ (element.querySelector(':scope > details'));
  if (!details || floating === ('settingsFloating' in element.dataset)) return;
  if (floating) {
    element.dataset.settingsFloating = String(details.open);
    details.open = true;
  } else {
    details.open = element.dataset.settingsFloating === 'true';
    delete element.dataset.settingsFloating;
  }
};

// The section index of the settings: one button per section of the shown
// mode, in card order, in the form of the pane's display (`view`, from
// app/settings-pane.js). `controls` is the id of the element that holds the
// sections (`data-settings-section`).
// - Stacked: a row of icons. An entry opens its section, brings it to the top
//   of the visible settings at once, and moves the focus to its heading; the
//   marked entry (`aria-current`) is the last section whose top has reached
//   the top edge of the visible settings, and an activated entry stays marked
//   while its section stays where the activation left it, so a short last
//   section keeps its mark. The switch to the rail ends the row.
// - Rail: a column of icons over short names, the switch back first. An entry
//   docks its section beside the rail, opened and focused in the same way; the
//   marked entry is the docked one, and the close button leaves the rail alone.
//   A column too low for its entries scrolls: the docked entry and the focused
//   one are brought into view.
// An entry never closes a section and writes no setting. Both forms open a
// section through `reveal`, the pane's one way to open a section by its key.
// The text shown for a hovered or keyboard-focused button (the section title,
// or the words of a switch or of the close button) is the index's own: each
// button is named by its aria-label (`settingsEntryName`: "Go to" and the
// short name in the rail, the title in the stacked row; the section's own
// disclosure keeps the bare title), so the text is hidden from
// assistive technology and no `title` attribute repeats it. When the rail
// column scrolls, the text of a hovered entry goes and the text of the focused
// entry follows it.
/**
 * The pane's way to open a section: open, its top at the top edge of the
 * settings, the focus on its heading, or on `focus` when one is given.
 * @typedef {(key: SettingsSectionKey, focus?: HTMLElement | null) => unknown} RevealSection
 */
/** @typedef {'right' | 'left'} RailTipSide */
// The text of a rail button stands beside it at the rail's inline end, where
// the settings are: right of it, or left of it in a right-to-left page.
/** @param {DOMRect} box @param {HTMLElement} button @returns {{ side: RailTipSide, left: number }} */
const besideRail = (box, button) => (getComputedStyle(button).direction === 'rtl'
  ? { side: 'left', left: box.left - 6 }
  : { side: 'right', left: box.right + 6 });
export const SettingsSectionIndex = {
  template: '#settings-section-index-template',
  props: {
    mode: { type: String, required: true },
    controls: { type: String, required: true },
    view: { type: Object, required: true },
    reveal: { type: Function, required: true }
  },
  emits: ['rail', 'stacked', 'close'],
  /**
   * @param {{ mode: 'circular' | 'linear', controls: string, view: SettingsPaneView, reveal: RevealSection }} props
   * @param {{ emit: (event: 'rail' | 'stacked' | 'close', section?: SettingsSectionKey) => void }} context
   */
  setup(props, { emit }) {
    /** @type {{ value: boolean }} */
    const rail = computed(() => props.view.display === 'rail');
    /** @type {{ value: readonly SettingsEntry[] }} */
    const entries = computed(() => settingsEntriesOf(props.mode, props.view.display));
    // The section at the top of the stacked settings.
    /** @type {{ value: SettingsSectionKey }} */
    const current = ref(SETTINGS_SECTIONS[0].key);
    /** @type {{ value: SettingsSectionKey | null }} */
    const marked = computed(() => (rail.value ? props.view.docked : current.value));
    /** @type {{ value: { text: string, side: RailTipSide | 'below', left: number, top: number } | null }} */
    const tip = ref(null);
    /** @type {{ value: HTMLElement | null }} */
    const tipElement = ref(null);
    // The button whose text is shown.
    /** @type {HTMLElement | null} */
    let tipButton = null;
    /** @type {{ value: HTMLElement | null }} */
    const root = ref(null);
    /** @type {{ key: SettingsSectionKey, top: number } | null} */
    let held = null;
    // Where the stacked settings were scrolled when the rail took their place.
    let stackedTop = 0;
    // The space right of the cards inside the scroll area (its padding and a
    // classic scrollbar, when it shows one): the row ends where the cards end.
    /** @type {{ value: number }} */
    const inset = ref(0);
    const cardEdge = new ResizeObserver(() => {
      inset.value = area().offsetWidth - area().clientWidth + parseFloat(getComputedStyle(area()).paddingInlineEnd);
    });

    const area = () => /** @type {HTMLElement} */ (document.getElementById(props.controls));
    /** @param {SettingsSectionKey} key */
    const sectionOf = (key) => settingsSectionElement(area(), key);
    /** @param {string} selector A button of the index. */
    const focusButton = (selector) => /** @type {HTMLElement | null | undefined} */ (root.value?.querySelector(selector))
      ?.focus({ preventScroll: true });
    const mark = () => {
      if (rail.value || (held && sectionOf(held.key)?.getBoundingClientRect().top === held.top)) return;
      held = null;
      const edge = settingsView(area()).top;
      const reached = entries.value.filter((section) => (sectionOf(section.key)?.getBoundingClientRect().top ?? Infinity) <= edge + 1);
      current.value = (reached.at(-1) ?? entries.value[0]).key;
    };
    // Opens a section and brings it to the top. The focus goes to its heading
    // unless `focus` names a button of the index.
    /** @param {SettingsSectionKey} key @param {string} [focus] */
    const bringToTop = async (key, focus) => {
      await props.reveal(key, focus ? /** @type {HTMLElement | null | undefined} */ (root.value?.querySelector(focus)) : null);
      // A section without an entry in this form (About & Citation in the row) leaves the mark to the geometry.
      const top = sectionOf(key)?.getBoundingClientRect().top;
      held = top !== undefined && entries.value.some((entry) => entry.key === key) ? { key, top } : null;
      if (held) current.value = key; else mark();
    };
    /** @param {SettingsSectionKey} key */
    const activate = (key) => {
      hideTip();
      return bringToTop(key);
    };
    // Switching keeps the place: the rail docks the marked section, and the
    // stacked settings show the docked section at the top or, after the rail
    // alone, return to where they were. The focus goes to the switch of the
    // new display.
    const showRail = async () => {
      hideTip();
      stackedTop = area().scrollTop;
      emit('rail', current.value);
      await nextTick();
      if (props.view.docked) await bringToTop(props.view.docked, '.settings-index-switch');
    };
    const showStacked = async () => {
      hideTip();
      const docked = props.view.docked;
      emit('stacked');
      await nextTick();
      if (docked) return bringToTop(docked, '.settings-index-switch');
      held = null;
      area().scrollTop = stackedTop;
      mark();
      return focusButton('.settings-index-switch');
    };
    const closeDocked = async () => {
      hideTip();
      const docked = props.view.docked;
      emit('close');
      await nextTick();
      // Without `preventScroll`: a rail that scrolls brings the entry into view.
      /** @type {HTMLElement | null | undefined} */ (root.value?.querySelector(`[data-settings-entry="${docked}"]`))?.focus();
    };

    // Beside a button of the rail; else below the button and centred on it,
    // then kept 8 px inside the viewport from the rendered width.
    /** @param {string} text @param {HTMLElement} button */
    const showTip = async (text, button) => {
      tipButton = button;
      const box = button.getBoundingClientRect();
      tip.value = rail.value && root.value?.contains(button)
        ? { text, ...besideRail(box, button), top: box.top + box.height / 2 }
        : { text, side: 'below', left: box.left + box.width / 2, top: box.bottom + 6 };
      await nextTick();
      const half = (tipElement.value?.offsetWidth ?? 0) / 2;
      if (tip.value?.side === 'below') tip.value.left = Math.max(8 + half, Math.min(tip.value.left, window.innerWidth - 8 - half));
    };
    const hideTip = () => {
      tipButton = null;
      tip.value = null;
    };
    // Escape hides a shown text and stops there; with none shown it goes on to the page's own handler.
    /** @param {KeyboardEvent} event */
    const onEscape = (event) => {
      if (!tip.value) return;
      event.stopPropagation();
      hideTip();
    };
    // The listeners of a button that shows `text`. A touch tap also reports
    // pointerenter, so only a hovering pointer shows it, and focus shows it
    // only for the keyboard.
    /** @param {string} text */
    const tipOn = (text) => ({
      pointerenter: (/** @type {PointerEvent} */ event) => {
        if (event.pointerType !== 'touch') showTip(text, /** @type {HTMLElement} */ (event.currentTarget));
      },
      pointerleave: hideTip,
      focus: (/** @type {FocusEvent} */ event) => {
        const button = /** @type {HTMLElement} */ (event.currentTarget);
        if (button.matches(':focus-visible')) showTip(text, button);
      },
      blur: hideTip
    });

    // Scroll events do not bubble: one capturing listener hears the scroll area, the page, and the rail column.
    /** @param {Event} event */
    const onScroll = (event) => {
      if (event.target === area() || event.target === document) return mark();
      if (!tip.value || !tipButton || event.target !== tipButton.parentElement) return;
      // The column moved under the pointer; the focused entry it brought into view keeps its text.
      if (tipButton === document.activeElement) showTip(tip.value.text, tipButton); else hideTip();
    };
    onMounted(() => {
      cardEdge.observe(area());
      window.addEventListener('scroll', onScroll, { capture: true, passive: true });
    });
    onBeforeUnmount(() => {
      cardEdge.disconnect();
      window.removeEventListener('scroll', onScroll, { capture: true });
    });
    // The docked entry stays in view in a column that scrolls.
    watch(marked, () => nextTick(() => {
      if (rail.value) root.value?.querySelector('[aria-current="true"]')?.scrollIntoView({ block: 'nearest' });
    }));
    // A mode change may remove the entry whose text is shown, and the marked
    // section; so may the phone width, which changes the display of a rail and
    // the layout of the stacked settings, and a section that leaves the pane
    // for the popup or returns. One source each: one getter that returns them
    // all would also run when only the docked section changes.
    watch([() => props.mode, () => props.view.display, () => props.view.switchable, () => props.view.floating], () => {
      hideTip();
      held = null;
      nextTick(mark);
    });

    return { rail, entries, marked, tip, tipElement, root, inset, activate, showRail, showStacked, closeDocked, onEscape, tipOn, settingsShortText, settingsEntryName };
  }
};

/**
 * One item of an action menu. `live` announces a label that changes after the
 * action (Copied!, Copy failed); `tone: 'danger'` marks an item that removes work.
 * @typedef {{ label: string, title?: string, icon?: string, disabled?: boolean, live?: boolean, describedby?: string,
 *   tone?: 'danger', run: (event: MouseEvent) => unknown }} ActionMenuItem
 * @typedef {{ section: string, help?: string, helpLabel?: string, helpId?: string }} ActionMenuSection
 *   A heading that groups the items after it, with an optional help tip.
 */

/** @param {Element | null | undefined} menu */
const focusMenuToggle = (menu) => {
  /** @type {HTMLElement | null | undefined} */ (menu?.querySelector(':scope > summary'))?.focus({ preventScroll: true });
};

// A disclosure that holds a group of secondary actions, such as the copy and
// FASTA actions of the similarity popups (UX-B01..B03). The items open in
// place, inside the popup's scroll area, so no item is clipped. Arrow Down and
// Arrow Up move through the enabled items (Arrow Down on the toggle opens the
// menu), and Escape closes it and returns to the toggle. With `closeOnRun`
// (the rows of a list, such as the track slot rows), an item closes the menu
// and focus returns to its toggle; when the item removed the menu's row, focus
// goes to the menu now in its place in the `[data-action-menu-list]` around
// it, else the one before it, else that list's `[data-action-menu-list-fallback]`.
// `ariaLabel` names a menu repeated in a list after its row (it begins with the
// visible label), so its toggle and the group around its items are unambiguous.
export const ActionMenu = {
  components: { HelpTip },
  props: {
    label: { type: String, required: true },
    icon: { type: String, default: '' },
    title: { type: String, default: '' },
    ariaLabel: { type: String, default: '' },
    // The label shrinks with an ellipsis (`truncate`), and the house tooltip (app/field-hint.js) shows it whole on
    // pointer and on the summary's keyboard focus, so no title repeats it.
    cutLabel: { type: Boolean, default: false },
    closeOnRun: { type: Boolean, default: false },
    /** @type {{ type: ArrayConstructor, default: () => (ActionMenuItem | ActionMenuSection)[] }} */
    items: { type: Array, default: () => [] }
  },
  /** @param {{ closeOnRun: boolean }} props */
  setup(props) {
    /** @type {{ value: HTMLDetailsElement | null }} */
    const root = ref(null);
    /** @param {KeyboardEvent} event */
    const onKeydown = (event) => {
      const menu = root.value;
      if (!menu) return;
      if (event.key === 'Escape' && menu.open) {
        event.preventDefault();
        event.stopPropagation();
        menu.open = false;
        focusMenuToggle(menu);
        return;
      }
      if (event.key !== 'ArrowDown' && event.key !== 'ArrowUp') return;
      const step = event.key === 'ArrowDown' ? 1 : -1;
      menu.open = true;
      event.preventDefault();
      void nextTick(() => {
        const enabled = /** @type {HTMLButtonElement[]} */ (Array.from(menu.querySelectorAll('.action-menu-item:not(:disabled)')));
        if (!enabled.length) return;
        const at = enabled.indexOf(/** @type {HTMLButtonElement} */ (document.activeElement));
        enabled[at < 0 ? (step > 0 ? 0 : enabled.length - 1) : (at + step + enabled.length) % enabled.length].focus();
      });
    };
    /** @param {ActionMenuItem} item @param {MouseEvent} event */
    const runItem = (item, event) => {
      const menu = root.value;
      const list = menu?.closest('[data-action-menu-list]') ?? null;
      const menusOf = () => (list ? Array.from(list.querySelectorAll('.action-menu')) : []);
      const index = menu ? menusOf().indexOf(menu) : -1;
      item.run(event);
      if (!props.closeOnRun || !menu) return;
      menu.open = false;
      // A dialog the item opened mounts after this: its Cancel returns focus to
      // the toggle, as the item it would read is hidden now.
      focusMenuToggle(menu);
      void nextTick(() => {
        // A dialog the item opened keeps its focus.
        const active = document.activeElement;
        if (active && active !== document.body && !menu.contains(active)) return;
        if (menu.isConnected) return focusMenuToggle(menu);
        const now = menusOf();
        const next = now[index] ?? now[index - 1];
        if (next) return focusMenuToggle(next);
        /** @type {HTMLElement | null | undefined} */ (list?.querySelector('[data-action-menu-list-fallback]'))?.focus({ preventScroll: true });
      });
    };
    return { root, onKeydown, runItem };
  },
  template: `
    <details ref="root" class="action-menu" data-nodrag="true" :aria-label="ariaLabel || null" @keydown="onKeydown">
      <summary class="action-menu-toggle" :title="title || (cutLabel ? null : label)" :aria-label="ariaLabel || null">
        <i v-if="icon" :class="['ph', icon]" aria-hidden="true"></i><span :class="cutLabel ? 'truncate' : null" :data-cut-text="cutLabel ? '' : null">{{ label }}</span>
        <i class="ph ph-caret-down action-menu-caret" aria-hidden="true"></i>
      </summary>
      <div class="action-menu-items">
        <template v-for="(item, index) in items" :key="index + '-' + (item.section || item.label)">
          <div v-if="item.section" class="action-menu-section">
            <span>{{ item.section }}</span>
            <help-tip v-if="item.help" :id="item.helpId" :label="item.helpLabel" :text="item.help"></help-tip>
          </div>
          <button v-else type="button" :class="['action-menu-item', item.tone === 'danger' && 'action-menu-item-danger']"
                  :disabled="item.disabled" :title="item.title || item.label" :aria-describedby="item.describedby || null"
                  :aria-live="item.live ? 'polite' : null" :aria-atomic="item.live ? 'true' : null"
                  @click="runItem(item, $event)">
            <i v-if="item.icon" :class="['ph', item.icon]" aria-hidden="true"></i><span>{{ item.label }}</span>
          </button>
        </template>
      </div>
    </details>
  `
};

/**
 * The swatch of one color, by `colorSwatchView`: a color of none shows empty (OV-1386). Its size and border are
 * the parent's classes.
 */
export const ColorSwatch = {
  props: { color: { type: String, default: '' } },
  /** @param {{ color: string }} props */
  setup(props) {
    return { swatch: computed(() => colorSwatchView(props.color)) };
  },
  template: `<span :class="{ 'color-swatch-none': swatch.none }" :style="{ backgroundColor: swatch.fill }" :title="swatch.label" :data-color-none="swatch.none ? '' : null"></span>`
};

/** The OIC-029 line from `defaultColorScopeLine`: the sentence for a Legend item choice that sets a type's default color. */
export const DefaultColorScopeLine = {
  components: { ColorSwatch },
  props: { line: { type: Object, required: true } },
  /** @param {{ line: { color: string | null } }} props */
  setup(props) {
    return { swatch: computed(() => colorSwatchView(props.line.color)) };
  },
  template: `
    <span data-default-color-scope-sentence>
      <i18n-text v-if="line.kind === 'replaces'" :text="t('Replaces your {type} default color {color}.')" :params="{ type: line.type }">
        <template #color><color-swatch class="inline-block w-3 h-3 me-1 align-middle rounded border border-slate-300" :color="line.color"></color-swatch><span :class="{ 'font-mono': !swatch.none }" :dir="swatch.none ? null : 'ltr'">{{ swatch.label }}</span></template>
      </i18n-text>
      <template v-else>{{ t('Sets the {type} default color ({type} features without their own color or rule, also hidden ones).', { type: line.type }) }}</template>
    </span>
  `
};

export const ColorValueControl = {
  props: {
    modelValue: { default: null },
    fallback: { type: String, default: '#000000' },
    allowNone: { type: Boolean, default: true },
    ariaLabel: { type: String, default: '' },
    ariaDescribedby: { type: String, default: null }
  },
  emits: ['update:modelValue'],
  /**
   * @param {{ modelValue: unknown, fallback: string }} props
   * @param {{ emit: (event: 'update:modelValue', value: string | null) => void }} context
   */
  setup(props, { emit }) {
    const controlAvailable = computed(() => !state.sessionOperationAvailability());
    const mode = computed(() => colorValueMode(props.modelValue));
    const pickerValue = computed(() => (
      toNativeColorInputValue(props.modelValue, props.fallback)
    ));
    // Controlled: a parent that refuses the emit (a cancelled scope dialog) leaves the props unchanged, so Vue
    // does not patch the native input; put the shown value back to the prop's.
    const settleControl = async (/** @type {HTMLInputElement | HTMLSelectElement} */ target, /** @type {() => string} */ shown) => {
      await nextTick();
      if (target.isConnected && target.value !== shown()) target.value = shown();
    };
    const updateMode = (/** @type {{ target: HTMLSelectElement }} */ event) => {
      const busy = state.sessionOperationAvailability();
      if (busy) return busy;
      const nextMode = String(event?.target?.value || 'auto');
      emit(
        'update:modelValue',
        colorValueForMode(nextMode, props.modelValue, props.fallback)
      );
      return settleControl(event.target, () => mode.value);
    };
    const updateColor = (/** @type {{ target: HTMLInputElement }} */ event) => {
      const busy = state.sessionOperationAvailability();
      if (busy) return busy;
      emit(
        'update:modelValue',
        toNativeColorInputValue(event?.target?.value, props.fallback)
      );
      return settleControl(event.target, () => pickerValue.value);
    };
    return { mode, pickerValue, updateMode, updateColor, controlAvailable };
  },
  template: `
    <div class="flex flex-wrap gap-1 items-center">
      <span class="hint-width-field flex-grow"><span data-hint-width aria-hidden="true"></span><select
        :value="mode"
        v-hint-width
        :disabled="!controlAvailable"
        @change="updateMode"
        class="form-input form-input-compact"
        :aria-label="t('{name} mode', { name: ariaLabel || t('Color value') })"
        :aria-describedby="ariaDescribedby"
      >
        <option value="auto">{{ t('Auto') }}</option>
        <option v-if="allowNone" value="none">{{ t('None') }}</option>
        <option value="color">{{ t('Color') }}</option>
      </select></span>
      <input
        type="color"
        v-committed-value="pickerValue"
        @input="updateColor"
        :disabled="!controlAvailable || mode !== 'color'"
        class="h-8 w-9 shrink-0 p-0 border rounded disabled:opacity-40"
        :aria-label="ariaLabel || t('Color value')"
        :aria-describedby="ariaDescribedby"
      >
    </div>
  `
};

/**
 * What FileUploader reads of its props. A static `request-clear="true"`
 * attribute arrives as the string `'true'`.
 * @typedef {object} FileUploaderProps
 * @property {string} [label] what the zone takes ("GenBank/DDBJ files")
 * @property {{ name?: string } | { name?: string }[] | null} [modelValue] the selected file, or the files of a `multiple` slot
 * @property {boolean | string} [multiple]
 * @property {boolean | string} [requestClear]
 * @property {boolean} [importStep] a selection and a Remove are one step of the shown drawing with what
 *   `afterChange` imports or takes back (OV-1280, R16-4); a result of `false` records no step
 * @property {(file: File | InputFileRef | undefined) => unknown} [afterChange] runs after the selection is stored, and after
 *   a Remove with the removed file (OV-1280); a result of `false` is not committed
 * @property {InputFileKind | readonly InputFileKind[]} [fileKind] the kind of file the uploader takes, or the kinds
 *   (an empty list: none): it also offers the files of those kinds in this Session (`sessionFilesOfKind`, PD-OI-090
 *   〔入力ファイル〕), and choosing one is the same selection as an upload of it, by its ref
 * @property {boolean} [inspectionFailed] the slot's inspection failed; bound only by a parent that shows the
 *   inspection's message (a record input), unbound otherwise
 * @property {string} [help] help tip text, shown beside the zone (the label is hidden until a file is
 *   chosen) and referenced by the zone through aria-describedby
 * @property {boolean} [replace] a chosen file shows Replace (choose another file for this slot) in
 *   place of Remove: the slot's file leaves only with its File card (Circular File cards)
 * @property {boolean} [drop] the zone also takes files dropped on it, as one selection of them: its name and
 *   visible label are "Add {label}", and a second line, its description, says it takes several, files or a folder
 *   (the Add files zone)
 * @property {readonly string[]} [folderNames] with `drop`: the file name ends a dropped folder's files are added by
 *   (`inputTypeFileNames` in services/input-types.js); its other files are skipped and counted in the drop's line
 * @property {object | null} [target] with `drop`: what the zone adds to (the drawing it shows, compared as the same
 *   object, D-19); a drop that adds after a folder read adds only while the zone shows the drop's target then, else
 *   nothing, and its line says so
 * @property {boolean} [parentStep] the parent's `update:modelValue` handler records the History step itself
 *   (the Circular Add files writer's "Add File"): the uploader opens none
 * @property {string} [addOff] why no file can be chosen now, shown under the zone ('' or absent: files can be chosen); a
 *   chosen file can still be removed (one circle, OV-4086)
 */

/**
 * A file dragged over the page outside a zone that takes drops would open in
 * the tab when dropped, and the page with its unsaved work would leave
 * (OV-3098): the window refuses such a drag and its drop. A zone's own
 * handler (`FileUploader` with `drop`) runs first and takes its drop.
 * @param {DragEvent} event
 */
export const refuseStrayFileDrop = (event) => {
  if (event.defaultPrevented || !event.dataTransfer?.types.includes('Files')) return;
  event.preventDefault();
  event.dataTransfer.dropEffect = 'none';
};

/**
 * The line a drop leaves under its zone (D-04): a dropped folder that could
 * not be read, the files that could not be read (D-22), and what the folders
 * skipped or that they held none of the zone's files, one sentence each,
 * joined as the UI language joins sentences (`joinSentences`); '' when it
 * says nothing.
 * @param {DroppedFiles} found
 * @param {string} name the zone's label, the files it takes ("GenBank/DDBJ files")
 * @returns {string}
 */
export const dropNoteText = (found, name) => joinSentences(...[
  found.unreadFolders > 0 ? t('The dropped folder could not be read.') : '',
  found.unreadFiles > 0
    ? tn(found.unreadFiles, '{count} file could not be read.', '{count} files could not be read.') : '',
  found.skipped > 0
    ? tn(found.skipped, 'Skipped {count} item: only {name} at the top level of a folder are added.',
      'Skipped {count} items: only {name} at the top level of a folder are added.', { name })
    : (found.emptyFolders > 0 ? t('No {name} at the top level of the dropped folder.', { name }) : '')
].filter(Boolean));

/**
 * The drop of a FileUploader that takes drops (`drop`): a file dragged over the
 * zone shows it as a press would, and the dropped files are one selection of
 * them; a drop elsewhere opens nothing (`refuseStrayFileDrop`). A dropped
 * folder adds its files of the zone's kind (`folderNames`, services/dropped-files.js)
 * once they are read, and its line (`dropNote`) says what it skipped. A drop
 * that holds no folder, with no walk running, is one selection at once, as a
 * pick; else it adds after the drops before it, so drops add in drop order,
 * and only if the zone shows the `target` it was dropped on when the read
 * ends: else it adds nothing, and the line says so.
 * Every selection goes through its `select`, which clears the line.
 * @param {FileUploaderProps} props
 * @param {{ readonly value: boolean }} uploadAvailable
 * @param {(files: (File | InputFileRef)[], pickTop: number | null) => void} store the uploader's store of a selection
 */
const useFileDrop = (props, uploadAvailable, store) => {
  const dragging = ref(false);
  const dropHintId = `file-drop-hint-${useId()}`;
  const dropNoteId = `file-drop-note-${useId()}`;
  /**
   * The counts of the last walked drop, or that it was dropped on another drawing than the one shown when it was
   * read (`target`), until the next selection.
   * @type {Ref<DroppedFiles | 'elsewhere' | null>}
   */
  const dropNote = ref(null);
  const dropNoteLine = computed(() => {
    if (dropNote.value === 'elsewhere') return t('Nothing was added: the drop was on another drawing.');
    return dropNote.value ? dropNoteText(dropNote.value, props.label ?? '') : '';
  });
  // The walk of the last walked drop, and how many walked drops have not added yet.
  let lastWalk = Promise.resolve();
  let walking = 0;
  let unmounted = false;
  onBeforeUnmount(() => { unmounted = true; });
  // Another input type's or another drawing's zone: the line named the drop on the one before.
  watch([() => props.label, () => props.target], () => { dropNote.value = null; });
  /** @param {(File | InputFileRef)[]} files @param {number | null} pickTop */
  const select = (files, pickTop) => {
    dropNote.value = null;
    store(files, pickTop);
  };
  /** @param {DragEvent} event */
  const dragOver = (event) => {
    if (!props.drop || !uploadAvailable.value || !event.dataTransfer?.types.includes('Files')) return;
    event.preventDefault();
    event.dataTransfer.dropEffect = 'copy';
    dragging.value = true;
  };
  /** @param {DragEvent} event */
  const dropFiles = (event) => {
    dragging.value = false;
    if (!props.drop || !uploadAvailable.value || !event.dataTransfer) return undefined;
    event.preventDefault();
    const busy = state.sessionOperationAvailability();
    if (busy) return busy;
    const { items, holdsFolder } = droppedItems(event.dataTransfer);
    if (!holdsFolder && walking === 0) {
      const dropped = Array.from(event.dataTransfer.files || []);
      if (dropped.length) select(dropped, null);
      return undefined;
    }
    const folderNames = props.folderNames ?? [];
    const { target } = props;
    const walk = async () => {
      try {
        const found = await filesOfDrop(items, (name) => matchesFileNames(name, folderNames));
        if (unmounted || !uploadAvailable.value || state.sessionOperationAvailability()) return;
        if (props.target !== target) {
          dropNote.value = 'elsewhere';
          return;
        }
        if (found.files.length) select(found.files, null);
        dropNote.value = found;
      } finally {
        walking -= 1;
      }
    };
    walking += 1;
    lastWalk = lastWalk.then(walk).catch(reportError);
    return undefined;
  };
  return { dragging, dragOver, dropFiles, dropHintId, dropNoteId, dropNoteLine, select };
};

/**
 * The work a choice of files starts at once, before the selection is written.
 * A chosen input file makes a Generate likely: the Worker's boot files download
 * now. The refusal of a chosen file's first read, a gzip file past the expanded
 * cap (PD-OI-116), shows once the input store holds the file and that read
 * ends: right after it is chosen, or right after the answer when the field asks
 * first (another drawing uses the file it replaces, a stack row reaches the
 * ring it replaces), since it waits for the hold that writing the selection
 * makes. No other owner reads the file at once and reports its failure: a
 * record input's inspection shows it in its own place (`inspectionFailed`
 * bound), and an import step's import (`importStep`, the auxiliary table
 * cards) reports it as its other import failures, going back to the previous
 * file with Retry (OV-2946).
 * @param {FileUploaderProps} props
 * @param {(File | InputFileRef)[]} chosen
 */
const startChosenFileWork = (props, chosen) => {
  if (chosen.length) prefetchPyodideBootAssets();
  if (props.inspectionFailed !== undefined || props.importStep) return;
  chosen.forEach((file) => { void showChosenFileRefusal(state.errorLog, file); });
};

// `inspectionFailed` is the slot's existing inspection status, passed by the
// parent that shows its message (for example "No records were found"): a
// selected file whose inspection failed is not shown as ready (UI-08).
/**
 * When a FileUploader takes a file: a choice, a Replace and a drop need no Session operation running and no `addOff`;
 * Remove needs the first only.
 * @param {FileUploaderProps} props
 */
const fileUploaderAvailability = (props) => {
  const removeAvailable = computed(() => !state.sessionOperationAvailability());
  return { removeAvailable, uploadAvailable: computed(() => removeAvailable.value && !props.addOff) };
};

export const FileUploader = {
  template: '#file-uploader-template',
  components: { HelpTip },
  props: ['label', 'accept', 'modelValue', 'small', 'multiple', 'testId', 'afterChange', 'requestClear', 'importStep', 'inspectionFailed', 'fileKind', 'help', 'replace', 'drop', 'folderNames', 'parentStep', 'addOff', 'target'],
  emits: ['update:modelValue', 'clearRequest'],
  /**
   * @param {FileUploaderProps} props
   * @param {{ emit: (event: 'update:modelValue' | 'clearRequest', value: File | InputFileRef | (File | InputFileRef)[] | EventTarget | null) => void }} context
   */
  setup(props, { emit }) {
    const input = ref(null);
    const helpId = `file-help-${useId()}`;
    const { removeAvailable, uploadAvailable } = fileUploaderAvailability(props);
    const selectedFiles = computed(() => {
      if (Array.isArray(props.modelValue)) return props.modelValue.filter(Boolean);
      return props.modelValue ? [props.modelValue] : [];
    });
    const hasSelection = computed(() => selectedFiles.value.length > 0);
    const selectedLabel = computed(() => {
      const items = selectedFiles.value;
      if (items.length === 0) return '';
      if (items.length === 1) return items[0]?.name || t('Selected file');
      // The first two names, then how many more (`listWithMoreText`).
      const names = listWithMoreText(items.slice(0, 2).map((/** @type {{ name?: string }} */ file) => file?.name || t('file')), items.length - 2);
      return t('{count} files: {names}', { count: items.length, names });
    });
    // The label row appears above the zone once a file is chosen, and the settings above it keep changing
    // while the file is inspected. When the user picks a file with focus in the component, hold the zone
    // at the viewport position it had at the pick (Owner D-23): each frame, for up to 300 frames, scroll
    // what scrolls the settings (`settingsScrollOwner`) by the drift (a drift it cannot take, such as one
    // above the page top, waits), and stop at once when the user scrolls, touches, clicks, or types. The position is
    // read at the pick because the parent's render moves the settings above the zone before this
    // component's own watcher runs.
    const root = ref(/** @type {HTMLElement | null} */ (null));
    const zone = ref(/** @type {HTMLElement | null} */ (null));
    const HOLD_MAX_FRAMES = 300;
    const USER_SCROLL_EVENTS = ['wheel', 'touchstart', 'pointerdown', 'keydown'];
    /** @param {number} top */
    const holdZoneAt = (top) => {
      const area = root.value;
      const box = zone.value;
      if (!area || !box) return;
      const settings = box.closest('.settings-scroll');
      const scroller = settings ? settingsScrollOwner(settings) : document.scrollingElement;
      let frames = 0;
      let stopped = false;
      const stop = () => {
        stopped = true;
        USER_SCROLL_EVENTS.forEach((type) => window.removeEventListener(type, stop, true));
      };
      USER_SCROLL_EVENTS.forEach((type) => window.addEventListener(type, stop, { capture: true, passive: true }));
      const hold = () => {
        if (stopped) return;
        if (!box.isConnected || !area.contains(document.activeElement) || ++frames > HOLD_MAX_FRAMES) {
          stop();
          return;
        }
        const drift = box.getBoundingClientRect().top - top;
        if (scroller && Math.abs(drift) > 0.5) scroller.scrollTop += drift;
        requestAnimationFrame(hold);
      };
      requestAnimationFrame(hold);
    };
    // The zone's top at a pick made with focus in the component and no file shown yet; else null.
    const pickTopNow = () => (!hasSelection.value && zone.value && root.value?.contains(document.activeElement)
      ? zone.value.getBoundingClientRect().top : null);
    // The files in this Session that this uploader offers, less the ones it shows.
    const sessionFiles = computed(() => {
      if (!props.fileKind || props.fileKind.length === 0) return [];
      const shown = new Set(selectedFiles.value.map((/** @type {unknown} */ file) => (isInputFileRef(file) ? file.fileId : '')));
      return sessionFilesOfKind(state, props.fileKind).filter((ref) => !shown.has(ref.fileId));
    });
    /**
     * Store a selection: the files an upload chose, or a Session file's ref
     * (a `multiple` uploader adds it to the ones it shows). One History step,
     * as an upload. A selection reaches it through `useFileDrop`'s `select`.
     * @param {(File | InputFileRef)[]} nextFiles
     * @param {number | null} pickTop the zone's viewport top at the pick, held after the selection (`holdZoneAt`)
     */
    const store = (nextFiles, pickTop) => {
      startChosenFileWork(props, nextFiles);
      const update = () => {
        if (props.multiple) {
          emit('update:modelValue', nextFiles);
        } else if (nextFiles[0]) {
          emit('update:modelValue', nextFiles[0]);
        }
        if (pickTop !== null) holdZoneAt(pickTop);
      };
      const history = window.__GBDRAW_HISTORY__;
      const apply = async () => {
        update();
        await nextTick();
        return await props.afterChange?.(nextFiles[0]);
      };
      if (props.parentStep) {
        update();
      } else if (props.importStep) {
        void history.runUndoableCheckpoint(msg('Change uploaded file'), apply, { shouldCommit: (/** @type {unknown} */ result) => result !== false });
      } else if (history?.runUndoable) {
        void history.runUndoable(msg('Change uploaded file'), apply);
      } else {
        update();
      }
    };
    const { dragging, dragOver, dropFiles, dropHintId, dropNoteId, dropNoteLine, select } = useFileDrop(props, uploadAvailable, store);
    const handleFile = (/** @type {{ target: HTMLInputElement }} */ e) => {
      const busy = state.sessionOperationAvailability();
      if (busy) { e.target.value = ''; return busy; }
      select(Array.from(e.target.files || []), pickTopNow());
      e.target.value = '';
    };
    const chooseSessionFile = (/** @type {{ target: HTMLSelectElement }} */ e) => {
      const chosen = sessionFiles.value.find((/** @type {InputFileRef} */ ref) => ref.fileId === e.target.value);
      e.target.value = '';
      const busy = state.sessionOperationAvailability();
      if (busy) return busy;
      if (!chosen) return undefined;
      select(props.multiple ? [...selectedFiles.value, chosen] : [chosen], pickTopNow());
      return undefined;
    };
    const clearFile = (/** @type {Event} */ event) => {
      const busy = state.sessionOperationAvailability();
      if (busy) return busy;
      if (props.requestClear) {
        emit('clearRequest', event?.currentTarget || null);
        return;
      }
      // One History step holds the Remove and what it takes back (OV-1280).
      const removed = /** @type {File | undefined} */ (selectedFiles.value[0]);
      const history = window.__GBDRAW_HISTORY__;
      const apply = async () => {
        emit('update:modelValue', props.multiple ? [] : null);
        await nextTick();
        return await props.afterChange?.(removed);
      };
      if (props.importStep) {
        void history.runUndoableCheckpoint(msg('Change uploaded file'), apply, { shouldCommit: (/** @type {unknown} */ result) => result !== false });
      } else if (history?.runUndoable) {
        void history.runUndoable(msg('Change uploaded file'), apply);
      } else {
        emit('update:modelValue', props.multiple ? [] : null);
      }
    };
    return {
      input, root, zone, helpId, handleFile, chooseSessionFile, clearFile, hasSelection, selectedLabel, sessionFiles, uploadAvailable, removeAvailable,
      dragging, dragOver, dropFiles, dropHintId, dropNoteId, dropNoteLine
    };
  }
};

// Why a control that waits for a run (a Generate, a Rotate or Align run, a Session Save or Load) is disabled: the
// reason of the one owner of that availability, `sessionOperationAvailability('not-during-run')`, which the control's
// `:disabled` reads too. The control names `id` in its aria-describedby, so the element with that id is always
// there (an aria-describedby names no missing element); it is empty and hidden while no run blocks the control.
export const RunBlockedReason = {
  props: { id: { type: String, required: true } },
  setup() {
    const reason = computed(() => tm(state.sessionOperationAvailability('not-during-run')?.reason ?? ''));
    return { reason };
  },
  template: `<p v-show="reason" :id="id" data-run-blocked-reason class="ui-hint">{{ reason }}</p>`
};

/**
 * The lines a notice shows at most, its "and {count} more" line included (OV-3495: one LOSATP run of a record against
 * 60 contigs warned of 56 record pairs without a match, and the notice pushed the figure out of view; OV-4420: a preset
 * listed 78 color rules in the app notice).
 */
export const NOTICE_LINE_LIMIT = 4;

// The lines of a notice (OV-3495, OV-3562, OV-4420): the preview's notices (the input summary's warnings, the skipped
// annotation rows, the comparison rows placed by position) and the app notice's items. It shows the first lines
// through its default slot (`{ line }`) and "and {count} more", which opens the rest in a box of its own height. With
// `list`, the first lines and the rest are each a bulleted list, whose items the slot writes as `<li>`. The notice is
// an atomic live region: lines added inside it read the whole notice again, so the box of the rest, which enters the
// accessibility tree when it opens, is a region of its own with aria-live off. The summary stays in the notice's live
// region.
export const NoticeLines = {
  props: { lines: { type: Array, required: true }, list: { type: Boolean, default: false } },
  /** @param {{ lines: readonly unknown[], list: boolean }} props */
  setup(props) {
    const parts = computed(() => limitedList(props.lines, NOTICE_LINE_LIMIT));
    const group = computed(() => (props.list ? { tag: 'ul', class: 'mt-1 list-disc space-y-0.5 ps-4' } : { tag: 'div', class: '' }));
    return { parts, group, moreLine };
  },
  template: `<component :is="group.tag" :class="group.class"><template v-for="(line, index) in parts.shown" :key="index"><slot :line="line"></slot></template></component>
<details v-if="parts.rest.length" data-notice-lines-rest>
  <summary class="cursor-pointer font-medium">{{ moreLine(parts.rest.length) }}</summary>
  <component :is="group.tag" :class="['max-h-40 overflow-y-auto', group.class]" data-notice-lines-box aria-live="off"><template v-for="(line, index) in parts.rest" :key="index"><slot :line="line"></slot></template></component>
</details>`
};

// A record's name in a narrow row: the name shrinks with an ellipsis and its
// detail (the accession) never does, so records of one File stay distinct
// (OV-436). The name is user content (`data-cut-text`): while it is cut, the
// house tooltip shows it whole on pointer, and on keyboard focus of the row's
// control that names `cutId` in its aria-describedby (app/field-hint.js).
export const RecordName = {
  props: {
    prefix: { type: String, default: '' }, name: { type: String, default: '' }, detail: { type: String, default: '' },
    cutId: { type: String, default: '' }
  },
  template: `<span class="record-name"><span v-if="prefix" class="record-name-part">{{ prefix + ' ' }}</span><span :id="cutId || null" class="record-name-main truncate" data-cut-text>{{ name }}</span><span v-if="detail" class="record-name-part" data-record-name-detail>{{ ' · ' + detail }}</span></span>`
};

/**
 * What RecordDisplayControl calls on `createRecordDisplayControls`' result,
 * which the template passes as `controller`; the row is passed back untouched.
 * @typedef {object} RecordDisplayControlPort
 * @property {(row: unknown, value: string | number) => Promise<unknown>} setStart
 * @property {(row: unknown) => { displayStart?: string | number | null }} surfaceFor
 * @property {(row: unknown) => unknown} draftFor
 */

// `place`: what the card names the record by beside its length (a Circular
// record's file, circular-multi-file D-10); the record's `#k` without it.
export const RecordDisplayControl = {
  template: '#record-display-control-template',
  directives: { nameEndFit },
  props: ['row', 'controller', 'place'],
  /** @param {{ row: RecordDisplayRowView, controller: RecordDisplayControlPort }} props */
  setup(props) {
    const error = ref('');
    /** @param {HTMLInputElement} field The Display start `<input>`. */
    const commitStart = async (field) => {
      const busy = state.sessionOperationAvailability();
      if (busy) return busy;
      try {
        if (!field.checkValidity()) throw new Error(field.validationMessage);
        await props.controller.setStart(props.row, field.value);
        error.value = '';
      } catch (failure) {
        error.value = failure.message;
      }
    };
    // The field shows the model's start once the change has settled (`v-committed-value`): a
    // rejected value goes back, and a cleared field shows the current start (OV-421).
    const setStart = (/** @type {Event & { target: HTMLInputElement }} */ event) => settleCommittedField(event.target, commitStart(event.target));
    // The ids of the record's name and place, which the topology checkbox names
    // (`aria-describedby`), so its focus shows them whole when they are cut (app/field-hint.js).
    const cutTextId = `record-display-${useId()}`;
    // The card's title: the record ID, cut in the middle where the card is narrow (OV-4589).
    const title = computed(() => {
      const name = String(props.row.recordId ?? '');
      return { name, ...fileNameEnd(name) };
    });
    return { error, setStart, detectedTopologyNote, cutTextId, title, controlAvailable: computed(() => !state.sessionOperationAvailability()), draft: computed(() => props.controller.draftFor(props.row)),
      surface: computed(() => props.controller.surfaceFor(props.row)) };
  }
};

// `compact` shows the error beside its field: the summary and a small Details
// disclosure with the same diagnostics and Copy (PD-OI-046).
export const OperationError = {
  template: '#operation-error-template',
  props: { error: { type: null, default: null }, recovery: { type: null, default: null }, compact: Boolean },
  /** @param {{ error: string | Record<string, unknown> | null | undefined, recovery: string | null | undefined }} props */
  setup(props) {
    const model = computed(() => normalizeUserFacingError(props.error));
    // The title and the recovery line are rows of the wording owner's tables, shown translated.
    const title = computed(() => tm(operationErrorTitle(model.value?.operation)));
    const recoveryText = computed(() => tm(generationRecoveryGuidance(props.recovery)));
    const diagnostics = computed(() => (model.value?.details || []).map((/** @type {UserFacingError['details'][number]} */ section) =>
      `${section.label}\n${section.text}`).join('\n\n'));
    const details = ref(null);
    const diagnosticText = ref(null);
    // The Copy outcome stays shown while the UI language may change, so it is worded where it shows (OV-3676).
    const copyOutcome = ref(/** @type {Wording | null} */ (null));
    const copyStatus = computed(() => (copyOutcome.value ? copyOutcome.value() : ''));
    watch(() => props.error, () => {
      if (details.value) details.value.open = false;
      copyOutcome.value = null;
    }, { flush: 'sync' });
    const selectDiagnostics = () => {
      diagnosticText.value?.focus();
      diagnosticText.value?.select();
    };
    const copyDiagnostics = async () => {
      const displayed = props.error;
      const text = diagnostics.value;
      if (!details.value?.open || !text) return;
      try {
        if (!navigator.clipboard?.writeText) throw new Error('Clipboard unavailable');
        await navigator.clipboard.writeText(text);
        if (props.error === displayed) copyOutcome.value = () => t('Diagnostics copied.');
      } catch (_) {
        if (props.error !== displayed) return;
        copyOutcome.value = () => t('Clipboard unavailable. Select diagnostics and copy manually.');
      }
    };
    return { model, title, recoveryText, diagnostics, details, diagnosticText, copyStatus,
      copyDiagnostics, selectDiagnostics };
  }
};

// UI-02: a modal choice. The panel is the dialog, named by the heading and
// described by the text that `labelledby` and `describedby` name. The panel
// stays inside the window and a taller one scrolls, with the focused control
// in view (OV-4500). Escape and a backdrop click emit `cancel`, which a use
// binds to its Cancel handler; a use binds Tab to `trapDialogFocus`. While
// `busy` (a choice still applying), its controls are disabled and it says so
// (D-12), or says `busyStatus` when a use is busy with something else (the
// label fit dialog finishing a row, LP-D60). Focus stays in it: the panel
// takes focus before the controls are disabled, so Escape still reaches the
// dialog, and the first enabled control gets it back if the dialog stays open.
// A use that stays open when its choice fails passes the error shown (`error`):
// the dialog shows, under its choices, an error that came after it opened and
// while no choice applies, the compact operation error (OV-4139). An error it
// opened over belongs to something else and stays in the page's error card.
export const ChoiceDialog = {
  template: '#choice-dialog-template',
  props: {
    labelledby: { type: String, required: true },
    describedby: { type: String, default: null },
    busy: { type: Boolean, default: false },
    busyStatus: { type: String, default: null },
    // A wide panel, for a dialog that shows a table (Find in other files) instead of a few choices.
    wide: { type: Boolean, default: false },
    error: { type: null, default: null }
  },
  emits: ['cancel'],
  components: { OperationError },
  directives: { stickyScrollPadding },
  /** @param {{ busy: boolean, error: unknown }} props */
  setup(props) {
    const openedOver = props.error;
    const choiceError = computed(() => (props.error && props.error !== openedOver && !props.busy ? props.error : null));
    /** @type {{ value: HTMLElement | null }} */
    const panel = ref(null);
    const focusLost = () => !document.activeElement || document.activeElement === document.body;
    watch(() => props.busy, async (/** @type {boolean} */ busy) => {
      const element = panel.value;
      if (!element) return;
      if (busy) {
        if (focusLost() || element.contains(document.activeElement)) element.focus({ preventScroll: true });
        return;
      }
      await nextTick();
      if (element.isConnected && (focusLost() || document.activeElement === element)) {
        const control = /** @type {HTMLElement | null} */ (element.querySelector('button:not(:disabled)'));
        if (control) focusInDialog(element, control);
      }
    });
    return { panel, choiceError };
  }
};

// The read of a popup's sequence action (`SequenceReadState` of services/catalog-sequences.js, written by
// app/sequence-reads.js): "Reading the sequence…" while Python reads, "No sequence available", or the failure with
// Details, Copy diagnostics and Retry. One view for every popup and panel that reads sequences.
export const SequenceReadLine = {
  template: '#sequence-read-line-template',
  props: { read: { type: Object, default: null } },
  components: { OperationError }
};

// The Specific color rules rows: a child of the root, so a root update that
// leaves the rules unchanged renders no row (OV-251). The root keeps the
// actions; a row emits them with the arguments it passed before.
// A rule of the type color value (Reset fill color writes one) shows its
// type's color in the swatch and a "Palette color" tag beside its caption;
// picking a color in the swatch writes that color (`typeColors`: the
// drawing's type colors, `currentColors`).
export const SpecificRuleRows = {
  template: '#specific-rule-rows-template',
  components: { OperationError, HelpTip },
  props: ['rules', 'featureKeys', 'available', 'patternText', 'patternDraft', 'fieldId', 'typeColors'],
  emits: ['set-field', 'move-up', 'move-down', 'remove', 'edit-pattern', 'retry-pattern', 'revert-pattern'],
  // OV-2435: a row without a qualifier shows the reason the Add form gives, by the same check.
  /** @param {{ typeColors?: Readonly<Record<string, string>> | null }} props */
  setup(props) {
    /** @param {{ feat?: unknown, color?: unknown }} rule @returns {string} */
    const ruleSwatch = (rule) => toNativeColorInputValue(ruleFill(rule.color, rule.feat, props.typeColors || {}));
    return { specificRuleHasQualifier, ruleSwatch, followsTypeColor: (/** @type {{ color?: unknown }} */ rule) => isTypeColorValue(rule.color) };
  }
};

// The preview of record or title text with italic markup, shown under its
// field; nothing when the text has no markup.
export const MarkupPreview = {
  props: ['text'],
  template: `<p v-if="segments.length" class="markup-preview" :title="segments.map((part) => part.text).join('')" data-markup-preview><span class="sr-only">{{ t('Preview:') + ' ' }}</span><span v-for="(part, index) in segments" :key="index" :class="{ italic: part.italic }">{{ part.text }}</span></p>`,
  /** @param {{ text?: string | null }} props */
  setup(props) {
    return { segments: computed(() => italicSegments(props.text)) };
  }
};

// A Linear record's own name fields. The File card of a one-record File and
// the Record options of every other record render this one component on the
// record's state; `linearFileCardRecord` decides which place shows it.
export const LinearRecordNames = {
  template: '#linear-record-names-template',
  components: { MarkupPreview, SettingNote },
  props: {
    seq: { type: Object, required: true },
    source: { type: Object, required: true },
    idx: { type: Number, required: true },
    disabled: Boolean
  },
  emits: ['reset-definition', 'reset-subtitle'],
  setup() {
    return { getLinearSourceDefaultDefinition, getLinearSourceDefaultSubtitle, resolveLinearRecordEffectiveDefinition };
  }
};
