// @ts-check
// What a drawing's next record discoveries do, and the ends of discovery the
// composition root does not keep: which Linear rows the next discovery may
// expand, which uploads infer record definitions and ask for the record list,
// the drawing a discovery ran for, the reader of one input's records that both
// discovery owners use, the end of a Circular drawing's discovery, and the read
// of a Linear drawing's records before Generate or the record layout uses them.
// The root keeps the expansion of discovered Linear records and the Linear
// record selector's discovery handler: they read the Linear File edit
// (`applyLinearSeqMutation`) and the annotation rebind, which the root creates
// after the selector that takes the handler. The root passes the state, the
// annotation rebind, and the Linear record selector's refresh as ports.
import { inputTypeSpec } from '../services/input-types.js';
import { generateTakesCurrentCards } from '../services/imported-comparison-intent.js';
import { discoverInputRecords } from '../services/record-discovery.js';
import { INPUTS_SLICE } from '../services/drawing/inputs.js';
import { WEB_UX_PROFILE } from '../web-ux-profile.js';
/** @import { DrawingState, SessionBusy, WebState } from '../state.js' */
/** @import { DrawingId } from '../services/drawing-view.js' */
/** @import { InputFileRef } from '../services/history-files.js' */
/** @import { CircularRecordsDiscovered } from './run-analysis.js' */
/** @import { RefreshOutcome } from './linear-record-selector.js' */
/** @import { RecordListRequest, RecordSelectionMode } from './record-selection.js' */
/** @import { LinearSeq } from '../services/drawing/inputs.js' */
/** @import { LinearRecordRow } from '../services/linear-record-layout.js' */

const { reactive } = window.Vue;

/**
 * @typedef {object} RecordDiscoveryRequestPorts
 * @property {WebState} state
 */

/**
 * Registers nothing and takes only the state. The root creates it before the
 * Linear record selector, whose discovery handler and record reader read what
 * it returns.
 * @param {RecordDiscoveryRequestPorts} ports
 */
export const createRecordDiscoveryRequests = ({ state }) => {
  /**
   * What a drawing's next record discoveries do, for the rows and input of
   * that drawing only (OV-2148: a Duplicate keeps its row uids, so a uid alone
   * names a row of several drawings).
   * - `expansions`: the Linear rows whose next discovery may expand them, each
   *   with whether the row's own names were entered for the file being read.
   *   They were not when the file replaced another: those names belong to it.
   * - `uploads`, `circularUpload`: the Linear Files and the Circular input just
   *   uploaded: their first discovery infers record definitions (Linear
   *   GenBank) and asks for the record list of a file with many records (D-04).
   *   A Session load, a rollback, and a History step never add one.
   * - `listRequests`: those asks, in upload order; the drawing's panel opens them.
   * @typedef {{ expansions: Map<string, boolean>, uploads: Set<string>, circularUpload: InputFileRef | null,
   *   listRequests: RecordListRequest[] }} PendingRecordDiscovery
   */
  /** @type {WeakMap<DrawingState, PendingRecordDiscovery>} */
  const pendingDiscoveries = new WeakMap();
  /** @param {DrawingState} drawing @returns {PendingRecordDiscovery} */
  const pendingDiscoveryOf = (drawing) => {
    const known = pendingDiscoveries.get(drawing);
    if (known) return known;
    /** @type {PendingRecordDiscovery} */
    const pending = { expansions: new Map(), uploads: new Set(), circularUpload: null, listRequests: reactive([]) };
    pendingDiscoveries.set(drawing, pending);
    return pending;
  };
  /**
   * @param {DrawingState} drawing
   * @param {RecordSelectionMode} listMode @param {string} sourceKey @param {number} recordCount
   */
  const requestRecordListAfterUpload = (drawing, listMode, sourceKey, recordCount) => {
    if (recordCount > WEB_UX_PROFILE.recordList.autoOpenAbove) {
      pendingDiscoveryOf(drawing).listRequests.push({ mode: listMode, sourceKey });
    }
  };
  /**
   * The drawing a discovery ran for, or null when it was deleted while the
   * discovery ran: such a discovery changes nothing (OV-2148).
   * @param {DrawingId} drawingId @returns {DrawingState | null}
   */
  const listedDrawingOf = (drawingId) => (
    state.drawingTabs.value.some((tab) => tab.id === drawingId) ? state.drawingOf(drawingId) : null
  );
  /**
   * The records of one input: a GenBank file, a GFF3 file with its FASTA, or a FASTA alone.
   * The bindings name the files by ref; their bytes come from the store.
   * @param {string} inputType
   * @param {InputFileRef | null} primaryFile
   * @param {InputFileRef | null} pairedFile
   */
  const readInputRecords = (inputType, primaryFile, pairedFile) => discoverInputRecords(
    inputTypeSpec(inputType), state.inputFiles.fileOf(primaryFile), state.inputFiles.fileOf(pairedFile)
  );
  return { pendingDiscoveryOf, requestRecordListAfterUpload, listedDrawingOf, readInputRecords };
};

/**
 * @typedef {object} RecordDiscoveryRunPorts
 * @property {(drawing: DrawingState) => { expansions: Map<string, boolean>, circularUpload: InputFileRef | null }} pendingDiscoveryOf
 *   What the drawing's next record discoveries do (`createRecordDiscoveryRequests`).
 * @property {(drawing: DrawingState, listMode: RecordSelectionMode, sourceKey: string, recordCount: number) => void} requestRecordListAfterUpload
 *   Asks for the record list of an uploaded file with many records.
 * @property {(drawingId: DrawingId) => DrawingState | null} listedDrawingOf
 *   The drawing a discovery ran for, or null when it was deleted.
 * @property {() => void} rebindAnnotationRecords Rebinds the shown drawing's annotations to its record catalog (R10).
 * @property {(drawing: DrawingState) => SessionBusy | Promise<RefreshOutcome>} refreshLinearRecords
 *   Reads the records of the drawing's Linear cards (the Linear record selector's refresh).
 * @property {(drawing: DrawingState, cards: LinearCardsCapture) => void} restoreLinearCards
 *   Installs captured cards and their record rows through the one transition of a drawing's Linear rows.
 */

/**
 * A Linear drawing's cards as Generate's record step found them: the inputs slice's capture of its rows, and their
 * record rows.
 * @typedef {object} LinearCardsCapture
 * @property {readonly LinearSeq[]} cards
 * @property {readonly LinearRecordRow[]} rows
 */

/**
 * The split a Generate wrote into a drawing's cards before it decided to run (OV-4766). Generate takes it back when it
 * commits no Result; the missing-tables dialog holds it while it is open.
 * @typedef {object} LinearGenerateSplit
 * @property {() => void} takeBack Installs the cards as Generate found them, when the drawing still holds the split
 *   this Generate wrote (a card changed since is the user's).
 * @property {() => void} hold Keeps the split: the drawing's next Generate takes its capture over, and the dialog's
 *   Cancel (`takeBackHeldSplit`) takes it back.
 */

/**
 * Registers nothing. The root creates it once the annotation rebind and the
 * Linear record selector exist, before Generate's runner and the Linear
 * comparison plan writer take what it returns.
 * @param {RecordDiscoveryRunPorts} ports
 */
export const createRecordDiscoveryRuns = ({
  pendingDiscoveryOf, requestRecordListAfterUpload, listedDrawingOf, rebindAnnotationRecords, refreshLinearRecords,
  restoreLinearCards
}) => {
  /**
   * A Circular drawing's discovery settled (success or error): the first after
   * its input's upload asks for the record list.
   * @param {CircularRecordsDiscovered} discovered
   */
  const handleCircularRecordsDiscovered = ({ drawingId, sources }) => {
    rebindAnnotationRecords();
    const drawing = listedDrawingOf(drawingId);
    if (!drawing) return;
    const pending = pendingDiscoveryOf(drawing);
    const upload = pending.circularUpload;
    const card = upload ? sources.find(({ primaryFile, pairedFile }) => upload === primaryFile || upload === pairedFile) : undefined;
    if (!card) return;
    pending.circularUpload = null;
    requestRecordListAfterUpload(drawing, 'circular', 'circular', card.recordCount);
  };
  /** @typedef {{ found: LinearCardsCapture, split: string }} HeldSplit */
  /** @type {WeakMap<DrawingState, HeldSplit>} */
  const heldSplits = new WeakMap();
  /** @param {readonly LinearSeq[]} cards */
  const cardUids = (cards) => cards.map((seq) => seq.uid).join('\n');
  // Cards that are no longer the split Generate wrote were changed by the user: they stay.
  /** @param {DrawingState} drawing @param {HeldSplit} held */
  const takeBack = (drawing, { found, split }) => {
    if (cardUids(drawing.linearSeqs) === split) restoreLinearCards(drawing, found);
  };
  /** @param {DrawingState} drawing */
  const materializeAutomaticLinearRecords = async (drawing) => {
    if (drawing.mode !== 'linear') return;
    // A row that already waits for its discovery keeps what its writer said
    // about its names (a replacing file does not own the row's record name).
    const { expansions } = pendingDiscoveryOf(drawing);
    drawing.linearSeqs.forEach((seq) => {
      if (!seq.region_record_id && !expansions.has(seq.uid)) expansions.set(seq.uid, true);
    });
    await refreshLinearRecords(drawing);
  };
  /**
   * Generate's record step for a Linear drawing. When Generate takes its cards from the current controls (an editable
   * comparison, a saved one the user chose to Replace, OV-3324, or to Clear, OV-4713) every automatic card is split
   * into record cards first: Python numbers a comparison's records over the records a card draws, while the Web's unit
   * plan counts a card as one, so a request with a comparison never carries a card that draws several records whole
   * (OV-3272), and a card's crop goes to its first record on every such path. Otherwise (Inherit, or no choice yet) the
   * cards' records are read again.
   * The split is written before Generate decides to run, so it returns what takes the split back (OV-4766), or null
   * when no card split.
   * @param {DrawingState} drawing
   * @returns {Promise<LinearGenerateSplit | null>}
   */
  const prepareLinearGenerate = async (drawing) => {
    if (!generateTakesCurrentCards(drawing.importedComparisonIntent)) {
      await refreshLinearRecords(drawing);
      return null;
    }
    const held = heldSplits.get(drawing);
    heldSplits.delete(drawing);
    const found = held?.found ?? {
      cards: INPUTS_SLICE.capture(drawing.slices.inputs).linearSeqs,
      rows: drawing.linearRecordRows.map((/** @type {LinearRecordRow} */ row) => ({ ...row }))
    };
    await materializeAutomaticLinearRecords(drawing);
    const split = cardUids(drawing.linearSeqs);
    if (split === cardUids(found.cards)) return null;
    return {
      takeBack: () => takeBack(drawing, { found, split }),
      hold: () => { heldSplits.set(drawing, { found, split }); }
    };
  };
  /**
   * The missing-tables dialog's Cancel: the split its Generate held goes back.
   * @param {DrawingState} drawing
   */
  const takeBackHeldSplit = (drawing) => {
    const held = heldSplits.get(drawing);
    heldSplits.delete(drawing);
    if (held) takeBack(drawing, held);
  };
  return { handleCircularRecordsDiscovered, materializeAutomaticLinearRecords, prepareLinearGenerate, takeBackHeldSplit };
};
