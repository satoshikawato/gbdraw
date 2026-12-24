// @ts-check
// The File card shell and the Add files zone both input lists share: the
// card, its fold to one header line ("File N", the file chip, the moves and
// Remove), what the header line says of a card's files, and what the zone of
// the list names, takes and offers and which drawing it adds to
// (`addFilesZone`, `shownAddFilesZone`). Each
// mode's list owner (app/linear-file-cards.js, app/circular-file-cards.js)
// feeds the card a uid, place, line and state, and shows its own body in the
// default slot; the shell writes nothing and emits the user's presses.
import { slotFileKinds } from '../services/drawing/inputs.js';
import { inputTypeFileNames, inputTypeSlots, normalizeInputType } from '../services/input-types.js';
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
/** @type {Readonly<Record<InputType, () => string>>} */
const ADD_FILES_LABELS = Object.freeze({
  gb: () => t('GenBank/DDBJ files'), gff: () => t('GFF3 and FASTA files'), fasta: () => t('FASTA files')
});
/** @param {unknown} inputType @returns {AddFilesZone} the Add files zone of a list of this input type */
export const addFilesZone = (inputType) => {
  const fileNames = inputTypeFileNames(inputType);
  return {
    label: ADD_FILES_LABELS[normalizeInputType(inputType)](),
    accept: [...fileNames, COMMON_ACCEPT].join(','),
    fileNames,
    fileKinds: slotFileKinds(inputTypeSlots(inputType))
  };
};

/**
 * The Add files zone of the shown drawing of a mode, and that drawing's id, the uploader's `target`: a dropped folder
 * read after another drawing shows adds nothing (D-14). Both lists' zones read it.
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
  /** @type {{ readonly value: string }} */
  const addTarget = computed(() => {
    const drawing = shownDrawingOfMode(drawingMode);
    return drawing ? drawing.id : '';
  });
  return { addZone, addTarget };
};

/** @param {{ name?: string } | null} file */
export const chosenFileName = (file) => String(file?.name || t('Unnamed file'));

/**
 * The name a File's dialogs give it, in both modes (the removal question):
 * every file the card holds, also one of the other input type, which a
 * removal takes, joined with ` + `; `File {n}` for a card with none.
 * @param {Readonly<Partial<Record<InputSlot, { name?: string } | null>>>} slots
 * @param {number} index the card's 0-based place in its list
 * @returns {string}
 */
export const fileCardFilesName = (slots, index) => {
  const names = [slots.gb, slots.gff, slots.fasta].flatMap((file) => (file ? [chosenFileName(file)] : []));
  return names.length ? names.join(' + ') : t('File {n}', { n: index + 1 });
};

/**
 * What a File card's header line says of the slots its input type shows: each
 * file's name, "no FASTA" for a slot still empty, "No file" for none.
 * @param {string} inputType
 * @param {Readonly<Partial<Record<InputSlot, { name?: string } | null>>>} slots
 */
export const fileCardLine = (inputType, slots) => {
  const fields = linearCardFileFields(inputType);
  if (!fields.some((field) => slots[field])) return t('No file');
  return fields.map((field) => {
    const file = slots[field];
    return file ? chosenFileName(file) : t('no {file}', { file: FILE_SLOT_NAMES[field] });
  }).join(' + ');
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

/**
 * The props of one card.
 * @typedef {object} FileCardProps
 * @property {'linear' | 'circular'} mode Names the card's data attributes (`data-<mode>-source-card`).
 * @property {string} uid The card's identity.
 * @property {number} index Its 0-based place in the list.
 * @property {number} count The cards in the list; a card of a list of one has no moves.
 * @property {string} label The card's accessible name.
 * @property {string} line The header line (`fileCardLine`).
 * @property {boolean} ready Every slot the card shows holds a file: the line shows as the file chip.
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
  props: {
    mode: { type: String, required: true },
    uid: { type: String, required: true },
    index: { type: Number, required: true },
    count: { type: Number, required: true },
    label: { type: String, required: true },
    line: { type: String, required: true },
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
      /** @param {string} part */
      dataOf: (part) => ({ [`data-${props.mode}-source-${part}`]: props.uid }),
      describedIds: () => [props.failed && failedId(), props.describedby].filter(Boolean).join(' ') || null
    };
  }
};
