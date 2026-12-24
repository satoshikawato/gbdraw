// @ts-check
// The Linear File cards of the shown drawing: the cards (one per source), the
// header line of a card, whether a card holds the files its input type reads,
// a card's fold, whether its header has Remove, the File removal dialog's
// target, and the Add files zone below the cards (`createLinearAddFiles`). The
// composition root passes the shown-drawing readers, the folded cards and the
// writer as ports; the writes stay in app/linear-source-edits.js.
import { circularInputComplete, circularSourceInputs, inputSourceFiles } from '../services/input-types.js';
import {
  groupLinearSourceRecords, isPristineLinearSource, linearCardInputComplete, setLinearSourceFolded
} from '../services/linear-sources.js';
import { t } from '../utils/i18n.js';
import { fileCardFilesName, fileCardLineParts, shownAddFilesZone, slotAccept } from './file-card.js';
/** @import { DiagramMode, DrawingState, LinearSeq } from '../state.js' */
/** @import { InputSlot } from '../services/input-types.js' */
/** @import { InputFileCandidate, InputFileRef } from '../services/history-files.js' */
/** @import { FoldedLinearSources, LinearSourceGroup } from '../services/linear-sources.js' */

const { computed, reactive, ref } = window.Vue;

/** @typedef {(drawingMode: DiagramMode) => DrawingState | null} ShownDrawingOfMode The shown drawing when it is of that mode. */

/**
 * @typedef {object} LinearFileCardsPorts
 * @property {ShownDrawingOfMode} shownDrawingOfMode
 * @property {() => readonly LinearSeq[]} shownLinearSeqs The record rows of the shown Linear drawing.
 * @property {FoldedLinearSources} linearFoldedSources The File cards folded to their header line.
 */

/**
 * The File cards of the shown Linear drawing and the File removal dialog's target.
 * @param {LinearFileCardsPorts} ports
 */
export const createLinearFileCards = ({ shownDrawingOfMode, shownLinearSeqs, linearFoldedSources }) => {
  /** @type {{ readonly value: LinearSourceGroup[] }} */
  const linearSourceGroups = computed(() => groupLinearSourceRecords(shownLinearSeqs()));
  const linearSourceRemovalDialog = reactive({ open: false, sourceUid: '' });
  const linearSourceRemovalReturnFocus = ref(null);
  const linearSourceRemovalTarget = computed(() => (
    linearSourceGroups.value.find((source) => source.uid === linearSourceRemovalDialog.sourceUid) || null
  ));
  const linearSourceRemovalCanDelete = computed(() => linearSourceGroups.value.length > 1);
  /**
   * A File card's header has Remove unless the card is the sole blank File 1, the empty list (PLAN section 3).
   * @param {LinearSourceGroup} source
   */
  const linearSourceRemovable = (source) => !(linearSourceGroups.value.length === 1 && isPristineLinearSource(source));
  /**
   * The file names of a Linear File, as its dialogs name it: every file the
   * row holds, which a removal takes, also one of the other input type.
   * @param {LinearSourceGroup} source
   */
  const linearSourceFileName = (source) => fileCardFilesName(source.sequence, linearSourceGroups.value.indexOf(source));
  /** A File card's header line parts (`fileCardLineParts`). @param {LinearSourceGroup} source @returns {string[]} */
  const linearCardLineParts = (source) => {
    const drawing = shownDrawingOfMode('linear');
    return drawing === null ? [t('No file')] : fileCardLineParts(drawing.inputType.value, source.sequence);
  };
  /**
   * Whether the shown drawing of a mode has every file its input type reads.
   * @param {'circular' | 'linear'} drawingMode
   * @param {Readonly<Partial<Record<InputSlot, unknown>>>} [linearSlots] a Linear card's slots; Circular reads the drawing's own cards
   */
  const shownInputComplete = (drawingMode, linearSlots = {}) => {
    const drawing = shownDrawingOfMode(drawingMode);
    if (drawing === null) return false;
    return drawingMode === 'circular'
      ? circularInputComplete(circularSourceInputs(drawing.inputType.value, drawing.circularSources))
      : inputSourceFiles(drawing.inputType.value, linearSlots).complete;
  };
  /** @param {LinearSourceGroup} source */
  const linearCardHoldsInput = (source) => {
    const drawing = shownDrawingOfMode('linear');
    return drawing !== null && linearCardInputComplete(source, drawing.inputType.value);
  };
  // A File card folds to its header line. The disclosure reports every change
  // of its own state (the shell's `fold`): the user's press, and a path that
  // opened the card to show a setting inside it.
  /** @param {LinearSourceGroup} source */
  const isLinearSourceFolded = (source) => linearFoldedSources.has(source.uid);
  /** @param {LinearSourceGroup} source @param {boolean} folded */
  const syncLinearSourceFold = (source, folded) => setLinearSourceFolded(linearFoldedSources, source.uid, folded);
  const linearSourceRemovalTargetName = computed(() => {
    const source = linearSourceRemovalTarget.value;
    return source ? linearSourceFileName(source) : t('Unavailable File');
  });
  return {
    linearSourceGroups, linearSourceRemovalDialog, linearSourceRemovalReturnFocus, linearSourceRemovalTarget,
    linearSourceRemovalCanDelete, linearSourceRemovable, linearSourceFileName, linearCardLineParts, shownInputComplete, linearCardHoldsInput,
    isLinearSourceFolded, syncLinearSourceFold, linearSourceRemovalTargetName
  };
};

/**
 * @typedef {object} LinearAddFilesPorts
 * @property {ShownDrawingOfMode} shownDrawingOfMode
 * @property {{ readonly value: LinearSourceGroup[] }} linearSourceGroups The Files of the shown Linear drawing.
 * @property {FoldedLinearSources} linearFoldedSources The File cards folded to their header line.
 * @property {(files: readonly (InputFileCandidate | InputFileRef)[]) => unknown} addLinearSourceFiles
 *   The writer: new Files from one pick, drop or Session-file choice, one History step.
 */

/**
 * The Add files zone below the shown Linear drawing's File cards: what it names, takes and offers, the drawing it
 * adds to, and the files of one pick, drop or Session-file choice as new Files; and each card slot's picker filter
 * (`slotAccept`). A new File that holds its input shows
 * folded, as a loaded Session's (`foldLoadedLinearSources`); one still waiting for a file (a GFF3 without its FASTA)
 * shows open. The uploader keeps the zone at its viewport place after a pick, so the focus stays on it.
 * @param {LinearAddFilesPorts} ports
 */
export const createLinearAddFiles = ({ shownDrawingOfMode, linearSourceGroups, linearFoldedSources, addLinearSourceFiles }) => {
  const { addZone, addTarget } = shownAddFilesZone(shownDrawingOfMode, 'linear');
  /** @param {readonly (InputFileCandidate | InputFileRef)[]} files */
  const addFiles = async (files) => {
    if (files.length === 0) return undefined;
    const before = new Set(linearSourceGroups.value.map((source) => source.uid));
    const outcome = await addLinearSourceFiles(files);
    const drawing = shownDrawingOfMode('linear');
    if (drawing === null) return outcome;
    linearSourceGroups.value
      .filter((source) => !before.has(source.uid) && linearCardInputComplete(source, drawing.inputType.value))
      .forEach((source) => setLinearSourceFolded(linearFoldedSources, source.uid, true));
    return outcome;
  };
  return { addZone, addTarget, addFiles, slotAccept };
};
