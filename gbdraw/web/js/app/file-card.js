// @ts-check
// The File card shell and the Add files zone both input lists share: the
// card, its fold to one header line ("File N", the file chip, the moves and
// Remove), what the header line says of a card's files, and what the zone of
// the list names, takes and offers and which drawing it adds to
// (`addFilesZone`, `shownAddFilesZone`). Each
// mode's list owner (app/linear-file-cards.js, app/circular-file-cards.js)
// feeds the card a uid, place, line and state, and shows its own body in the
// default slot; the shell writes nothing and emits the user's presses. The
// picker filter of a card's slot (`slotAccept`) is the zone's rule for one slot.
import { slotFileKinds } from '../services/drawing/inputs.js';
import { SLOT_FILE_NAMES, inputTypeFileNames, inputTypeSlots, normalizeInputType } from '../services/input-types.js';
import { linearCardFileFields } from '../services/linear-sources.js';
import { t } from '../utils/i18n.js';
/** @import { DiagramMode, DrawingState } from '../state.js' */
/** @import { InputFileKind } from '../services/drawing/inputs.js' */
/** @import { InputSlot, InputType } from '../services/input-types.js' */

const FILE_SLOT_NAMES = Object.freeze({ gb: 'GenBank', gff: 'GFF3', fasta: 'FASTA' });

/**
 * What an Add files zone names, takes and offers from this Session, for the input type of the list it adds to.
 * @typedef {object} AddFilesZone
 * @property {string} label The files it takes ("GenBank/DDBJ files"); the zone reads "Add {label}".
 * @property {string} accept The picker filter: the slots' file names (`SLOT_FILE_NAMES`) and plain text or gzip.
 * @property {readonly string[]} fileNames The file name ends a dropped folder's files are added by
 *   (`inputTypeFileNames`).
 * @property {readonly InputFileKind[]} fileKinds The kinds of the Session files it offers, those of every slot the
 *   input type reads; a chosen one becomes a new File, also while the list has Files (D-07).
 */
const COMMON_ACCEPT = '.txt,text/plain,text/*,.gz,application/gzip';
/** @param {readonly string[]} fileNames @returns {string} a picker filter: the file names, then plain text or gzip */
const acceptOf = (fileNames) => [...fileNames, COMMON_ACCEPT].join(',');
/**
 * The picker filter of a File card's slot (D-21): the slot's file names (`SLOT_FILE_NAMES`) and plain text or gzip,
 * the zone's filter for that one slot. Each mode's list owner hands it to its cards' slot uploaders.
 * @param {InputSlot} slot
 * @returns {string}
 */
export const slotAccept = (slot) => acceptOf(SLOT_FILE_NAMES[slot]);
/** @type {Readonly<Record<InputType, () => string>>} */
const ADD_FILES_LABELS = Object.freeze({
  gb: () => t('GenBank/DDBJ files'), gff: () => t('GFF3 and FASTA files'), fasta: () => t('FASTA files')
});
/** @param {unknown} inputType @returns {AddFilesZone} the Add files zone of a list of this input type */
export const addFilesZone = (inputType) => {
  const fileNames = inputTypeFileNames(inputType);
  return {
    label: ADD_FILES_LABELS[normalizeInputType(inputType)](),
    accept: acceptOf(fileNames),
    fileNames,
    fileKinds: slotFileKinds(inputTypeSlots(inputType))
  };
};

/**
 * The Add files zone of the shown drawing of a mode, and that drawing itself, the uploader's `target`: a dropped
 * folder adds once it is read only if the drawing it was dropped on shows then (D-14). The drawing object is the
 * drawing's identity for this: a Load or a new drawing makes another object, also under the same id, so a drop
 * read after one adds nothing (D-19). Both lists' zones read it.
 * @param {(drawingMode: DiagramMode) => DrawingState | null} shownDrawingOfMode
 * @param {DiagramMode} drawingMode
 */
export const shownAddFilesZone = (shownDrawingOfMode, drawingMode) => {
  const { computed } = window.Vue;
  /** @type {{ readonly value: AddFilesZone }} */
  const addZone = computed(() => {
    const drawing = shownDrawingOfMode(drawingMode);
    return addFilesZone(drawing ? drawing.inputType.value : 'gb');
  });
  /** @type {{ readonly value: DrawingState | null }} */
  const addTarget = computed(() => shownDrawingOfMode(drawingMode));
  return { addZone, addTarget };
};

/** @param {{ name?: string } | null} file */
export const chosenFileName = (file) => String(file?.name || t('Unnamed file'));

/**
 * The name a File's dialogs give it, in both modes (the removal question):
 * every file the card holds, also one of the other input type, which a
 * removal takes, joined as the header line joins its names
 * (`fileCardLineText`); `File {n}` for a card with none.
 * @param {Readonly<Partial<Record<InputSlot, { name?: string } | null>>>} slots
 * @param {number} index the card's 0-based place in its list
 * @returns {string}
 */
export const fileCardFilesName = (slots, index) => {
  const names = [slots.gb, slots.gff, slots.fasta].flatMap((file) => (file ? [chosenFileName(file)] : []));
  return names.length ? fileCardLineText(names) : t('File {n}', { n: index + 1 });
};

/**
 * The parts of a File card's header line, for the slots its input type shows:
 * each file's name, "no FASTA" for a slot still empty; "No file" alone for
 * none. The header shows them joined (`fileCardLineText`), and a card whose
 * slots all hold a file shows each name in its file chip (`fileNameEnd`).
 * @param {string} inputType
 * @param {Readonly<Partial<Record<InputSlot, { name?: string } | null>>>} slots
 * @returns {string[]}
 */
export const fileCardLineParts = (inputType, slots) => {
  const fields = linearCardFileFields(inputType);
  if (!fields.some((field) => slots[field])) return [t('No file')];
  return fields.map((field) => {
    const file = slots[field];
    return file ? chosenFileName(file) : t('no {file}', { file: FILE_SLOT_NAMES[field] });
  });
};

/** @param {readonly string[]} parts A header line's parts (`fileCardLineParts`). @returns {string} the line */
export const fileCardLineText = (parts) => parts.join(' + ');

/**
 * What a File card's header line says of the slots its input type shows (`fileCardLineParts`), as one text.
 * @param {string} inputType
 * @param {Readonly<Partial<Record<InputSlot, { name?: string } | null>>>} slots
 */
export const fileCardLine = (inputType, slots) => fileCardLineText(fileCardLineParts(inputType, slots));

/**
 * A name cut in the middle, as a folded header's file chip shows a file name
 * (D-16) and a record's Topology and display start card its record ID
 * (OV-4589): the start, which shortens with an ellipsis where there is no room
 * for the whole name (`.name-start`, its width fitted by `fittedStartWidth`),
 * and the end, which always shows whole, so names that differ only at their
 * end ("BGC0000708.gbk", "BGC0000709.gbk"; "BGC0000708", "BGC0000709") stay
 * apart. Shown side by side they are the name; the accessible name or
 * description and the tooltip give it whole.
 * @typedef {object} FileNameEnd
 * @property {string} start The name before its end; '' for a name no longer than its end.
 * @property {string} end The last `NAME_END_STEM_LENGTH` characters of the stem and the extension ("0708.gbk").
 */
const NAME_END_STEM_LENGTH = 4;
// The extension: the last dot part of up to ten characters, with a ".gz" after it ("BGC0000708.gbk.gz").
const NAME_EXTENSION = /\.[^.\s]{1,10}(?:\.gz)?$/i;
/** @param {string} name @returns {FileNameEnd} */
export const fileNameEnd = (name) => {
  const extension = NAME_EXTENSION.exec(name)?.[0] ?? '';
  // By code point, so a character outside the Basic Multilingual Plane is never split.
  const stem = Array.from(name.slice(0, name.length - extension.length));
  const cut = Math.max(0, stem.length - NAME_END_STEM_LENGTH);
  return { start: stem.slice(0, cut).join(''), end: stem.slice(cut).join('') + extension };
};

/**
 * What a File card still waiting for a file needs before records are read,
 * named as its header names it ("File 2 needs its FASTA file …"); '' when it
 * holds every file of the input type.
 * @param {string} inputType
 * @param {Readonly<Partial<Record<InputSlot, { name?: string } | null>>>} slots
 * @param {number} index The card's 0-based place in the list.
 */
export const fileCardNeedLine = (inputType, slots, index) => {
  const empty = linearCardFileFields(inputType).filter((field) => !slots[field]);
  if (empty.length === 0) return '';
  const card = t('File {n}', { n: index + 1 });
  return empty.length === 1
    ? t('{card} needs its {kind} file before the records can be inspected.', { card, kind: FILE_SLOT_NAMES[empty[0]] })
    : t('{card} needs its files before the records can be inspected.', { card });
};

// One unit of the browsers' layout (1/64 px): a width within it counts as fitting.
const LAYOUT_UNIT = 1 / 64;
const NAME_START = '.name-start';
const WRAPPED = 'data-file-card-wrapped';
const FOLDED_SUMMARY = ':scope > .file-card-fold:not([open]) > summary';

/**
 * The width a cut name's start keeps (D-17): its widest run of whole leading
 * characters that fits its room with the ellipsis, and the ellipsis, so the
 * end shows right after the ellipsis, with no room left between them. Null
 * where the start is not cut (the name fits as it is) or where its room holds
 * not even the ellipsis (the chip clips at its edge).
 * @param {readonly number[]} prefixWidths The widths of the start's first 1, 2, … characters, as laid out.
 * @param {number} ellipsis The ellipsis's width in the start's font.
 * @param {number} room The width the chip's layout leaves the start.
 * @returns {number | null}
 */
export const fittedStartWidth = (prefixWidths, ellipsis, room) => {
  const whole = prefixWidths.length ? prefixWidths[prefixWidths.length - 1] : 0;
  if (whole <= room + LAYOUT_UNIT || ellipsis > room + LAYOUT_UNIT) return null;
  const kept = prefixWidths.filter((width) => width + ellipsis <= room + LAYOUT_UNIT);
  return (kept.length ? kept[kept.length - 1] : 0) + ellipsis + LAYOUT_UNIT;
};

/** @param {Element} start A name's start (`.name-start`), one text. @returns {number[]} */
const prefixWidths = (start) => {
  const text = start.firstChild;
  if (!(text instanceof Text)) return [];
  const range = document.createRange();
  range.setStart(text, 0);
  let offset = 0;
  // By code point, as `fileNameEnd` splits the name.
  return Array.from(text.data, (char) => {
    offset += char.length;
    range.setEnd(text, offset);
    return range.getBoundingClientRect().width;
  });
};

/**
 * The ellipsis's width in the start's font, as laid out: a hidden probe in the
 * start itself takes its font, and leaves before anything else reads the page.
 * @param {Element} start
 * @returns {number}
 */
const ellipsisWidth = (start) => {
  const probe = document.createElement('span');
  probe.textContent = '\u2026';
  Object.assign(probe.style, { position: 'absolute', visibility: 'hidden' });
  start.append(probe);
  const width = probe.getBoundingClientRect().width;
  probe.remove();
  return width;
};

/**
 * Gives each cut name start its fitted width (`fittedStartWidth`) in the room
 * the layout leaves it now. The caller has cleared their widths (`style.maxWidth`)
 * and settled the layout around them; every room is read before any width is written.
 * @param {readonly HTMLElement[]} starts
 */
const fitNameStarts = (starts) => {
  const rooms = starts.map((start) => start.getBoundingClientRect().width);
  starts.forEach((start, index) => {
    const width = fittedStartWidth(prefixWidths(start), ellipsisWidth(start), rooms[index]);
    if (width !== null) start.style.maxWidth = `${width}px`;
  });
};

/**
 * Lays out one card's folded header (D-17). Where its line would leave the
 * names less than their flex basis (`.file-card-fold-names`, css/tailwind.input.css),
 * the card takes `data-file-card-wrapped` and its buttons go to a second line
 * of the header (OV-4588). Then each cut name's start takes its fitted width
 * (`fittedStartWidth`). Each pass starts from the one-line layout and the
 * starts' own widths, so the result does not depend on the last one.
 * @param {HTMLElement} card
 */
const fitFileCard = (card) => {
  /** @type {HTMLElement[]} */
  const starts = Array.from(card.querySelectorAll(`${FOLDED_SUMMARY} ${NAME_START}`));
  card.removeAttribute(WRAPPED);
  starts.forEach((start) => { start.style.maxWidth = ''; });
  const names = card.querySelector(`${FOLDED_SUMMARY} .file-card-fold-names`);
  if (!names || !names.getClientRects().length) return;
  if (card.querySelector(':scope > .file-card-actions')
      && names.getBoundingClientRect().width < parseFloat(getComputedStyle(names).flexBasis)) card.setAttribute(WRAPPED, '');
  fitNameStarts(starts);
};

/** @type {WeakMap<HTMLElement, { fit: () => void, stop: () => void }>} */
const cardFits = new WeakMap();

// `v-file-card-fit="key"` on a File card lays out its folded header
// (`fitFileCard`) once it mounts and each time its layout key (`fitKey`) changes
// as the card updates (a new name, a fold), before the browser paints it, and
// once per frame after the card, its names or its chip change size for another
// reason (a pane that narrows, a mark beside the names, a font that loads). An
// update that leaves the key as it was (a render of the app root re-renders
// every card) lays out nothing (D-20).
/** @typedef {{ value: string, oldValue?: string | null }} FitBinding */
const fileCardFit = {
  /** @param {HTMLElement} card */
  mounted: (card) => {
    if (typeof ResizeObserver !== 'function') return;
    /** @type {Set<Element>} */
    const observed = new Set();
    const observer = new ResizeObserver(() => schedule());
    // Observe each element once: observing one again would report it again, every frame.
    const observe = () => {
      for (const element of observed) if (!element.isConnected) { observer.unobserve(element); observed.delete(element); }
      for (const element of [card, ...card.querySelectorAll(':scope > .file-card-fold > summary :is(.file-card-fold-names, .file-card-chip)')]) {
        if (!observed.has(element)) { observer.observe(element); observed.add(element); }
      }
    };
    let frame = 0;
    const fit = () => {
      if (frame) cancelAnimationFrame(frame);
      frame = 0;
      fitFileCard(card);
      observe();
    };
    const schedule = () => { frame ||= requestAnimationFrame(fit); };
    fit();
    cardFits.set(card, { fit, stop: () => { observer.disconnect(); if (frame) cancelAnimationFrame(frame); } });
  },
  /** @param {HTMLElement} card @param {FitBinding} binding */
  updated: (card, { value, oldValue }) => { if (value !== oldValue) cardFits.get(card)?.fit(); },
  /** @param {HTMLElement} card */
  unmounted: (card) => {
    cardFits.get(card)?.stop();
    cardFits.delete(card);
  }
};

/** @type {WeakMap<HTMLElement, Element>} the row each name of `nameEndFit` sits in */
const rowOfName = new WeakMap();
/** @type {Map<Element, Set<HTMLElement>>} the names of `nameEndFit` in each row it watches */
const namesOfRow = new Map();
/** @type {ResizeObserver | null} */
let nameRowObserver = null;

/** @param {Iterable<HTMLElement>} names Names of `nameEndFit`. */
const fitNames = (names) => {
  /** @type {HTMLElement[]} */
  const starts = [...names].flatMap((name) => Array.from(name.querySelectorAll(`:scope > ${NAME_START}`)));
  starts.forEach((start) => { start.style.maxWidth = ''; });
  fitNameStarts(starts);
};
const fitEveryName = () => fitNames([...namesOfRow.values()].flatMap((names) => [...names]));

// `v-name-end-fit="name"` on a name cut in the middle outside a File card (a
// record's title, `.name-end`: its start and end, `fileNameEnd`) fits its start
// (`fittedStartWidth`) once it shows, each time the name changes, each time the
// row it sits in changes width (a pane that narrows, a fold that opens), and
// once a font loads. One observer watches the rows of every such name and fits
// all names it reports in one pass, every room read before any width is
// written. It watches the row, which the fit does not resize, so a fit never
// reports itself.
/** @typedef {{ value: string, oldValue?: string | null }} NameEndFitBinding */
export const nameEndFit = {
  /** @param {HTMLElement} name */
  mounted: (name) => {
    const row = name.parentElement;
    if (!row || typeof ResizeObserver !== 'function') return;
    if (!nameRowObserver) {
      nameRowObserver = new ResizeObserver((entries) => fitNames(entries.flatMap(({ target }) => [...(namesOfRow.get(target) ?? [])])));
      document.fonts.addEventListener('loadingdone', fitEveryName);
    }
    rowOfName.set(name, row);
    const names = namesOfRow.get(row);
    // A row it watches already reports no first size: fit the name now.
    if (names) { names.add(name); fitNames([name]); return; }
    namesOfRow.set(row, new Set([name]));
    nameRowObserver.observe(row);
  },
  /** @param {HTMLElement} name @param {NameEndFitBinding} binding */
  updated: (name, { value, oldValue }) => { if (value !== oldValue && rowOfName.has(name)) fitNames([name]); },
  /** @param {HTMLElement} name */
  unmounted: (name) => {
    const row = rowOfName.get(name);
    rowOfName.delete(name);
    const names = row ? namesOfRow.get(row) : undefined;
    if (!row || !names) return;
    names.delete(name);
    if (names.size) return;
    namesOfRow.delete(row);
    nameRowObserver?.unobserve(row);
  }
};

/**
 * The props of one card.
 * @typedef {object} FileCardProps
 * @property {'linear' | 'circular'} mode Names the card's data attributes (`data-<mode>-source-card`).
 * @property {string} uid The card's identity.
 * @property {number} index Its 0-based place in the list.
 * @property {number} count The cards in the list; a card of a list of one has no moves.
 * @property {string} label The card's accessible name.
 * @property {readonly string[]} lineParts The header line's parts (`fileCardLineParts`).
 * @property {boolean} ready Every slot the card shows holds a file: the line shows as the file chip, each name by
 *   `fileNameEnd`.
 * @property {boolean} failed The card's file could not be read.
 * @property {boolean} folded
 * @property {boolean} disabled A session operation holds the inputs.
 * @property {boolean} canMoveUp
 * @property {boolean} canMoveDown
 * @property {string} moveBlockedReason Why the moves are off, '' when they are not.
 * @property {boolean} removable The header has Remove.
 * @property {string} describedby More ids that describe the header (the mode's own notes).
 */

export const FileCard = {
  template: '#file-card-template',
  directives: { fileCardFit },
  props: {
    mode: { type: String, required: true },
    uid: { type: String, required: true },
    index: { type: Number, required: true },
    count: { type: Number, required: true },
    label: { type: String, required: true },
    lineParts: { type: Array, required: true },
    ready: Boolean,
    failed: Boolean,
    folded: Boolean,
    disabled: Boolean,
    canMoveUp: Boolean,
    canMoveDown: Boolean,
    moveBlockedReason: { type: String, default: '' },
    removable: Boolean,
    describedby: { type: String, default: '' }
  },
  // fold: the disclosure's state after the user's press or a path that opened
  // it (true: folded). move: -1 up, 1 down. remove: the pressed button, the
  // removal dialog's return focus.
  emits: ['fold', 'move', 'remove'],
  /** @param {FileCardProps} props */
  setup(props) {
    const failedId = () => `${props.mode}-file-failed-${props.uid}`;
    return {
      failedId,
      lineText: () => fileCardLineText(props.lineParts),
      // What the folded header's layout depends on (`fileCardFit`): its label, names, fold, state, and which
      // buttons it has (the two moves, Remove): their number sizes the room the names leave them.
      fitKey: () => JSON.stringify([t('File {n}', { n: props.index + 1 }), props.lineParts, props.folded, props.ready,
        props.failed, props.count > 1, props.removable]),
      chipNames: () => props.lineParts.map((name) => ({ name, ...fileNameEnd(name) })),
      /** @param {string} part */
      dataOf: (part) => ({ [`data-${props.mode}-source-${part}`]: props.uid }),
      describedIds: () => [props.failed && failedId(), props.describedby].filter(Boolean).join(' ') || null
    };
  }
};
