// @ts-check
// Copy to another drawing into an existing drawing (PD-OI-090 〔作成〕(4)): the drawings the dialog offers, the payload
// that sends the target drawing's draft request with the source's, the lines of a paste's reply, and the last target of
// the open Session.
import { alreadyPresentLine, leftOutLine, pasteNotCarriedLine } from './copy-text.js';
import { committedResourceReadNameMap } from '../../services/loaded-resource-names.js';
import { shownDrawingName } from '../../services/drawing-view.js';

/** @import { DrawingTab, DrawingState } from '../../state.js' */
/** @import { DrawingId } from '../../services/drawing-view.js' */
/** @import { DrawingListOutcome } from '../drawing-list.js' */
/** @import { PasteDerivation, ProjectedDraftRequest } from '../../services/config.js' */
/** @import { PastedRecords } from '../../contracts/locate.generated.js' */
/** @import { PageExistingDrawingCopy, RegionDrawingHelperPayload } from '../../services/diagram-worker-protocol.js' */

/**
 * What the dialog reads and does of the existing drawings.
 * @typedef {object} PasteTargetPorts
 * @property {() => readonly DrawingTab[]} tabs The drawings of the Session, in tab order.
 * @property {(drawingId: DrawingId) => DrawingState} drawingOf A drawing of the Session, by its ID.
 * @property {(drawingId: DrawingId) => Promise<ProjectedDraftRequest>} projectDrawing A drawing's draft request, shown
 *   or not, its records read first.
 * @property {(drawingId: DrawingId, paste: PasteDerivation) => Promise<DrawingListOutcome>} pasteInto The paste, as
 *   one History step of that drawing, which is shown; `busy` when the app refuses to show it.
 */

/** The target of a copy: a new drawing, or an existing drawing by its ID. @typedef {'new' | DrawingId} CopyTarget */

/**
 * An existing drawing the dialog offers: found by its ID; `name` is the text every line of the dialog names it by,
 * as the drawing bar shows it (`shownDrawingName`, OV-4774), never the stored name.
 * @typedef {{ readonly id: DrawingId, readonly name: string }} OfferedDrawing
 */

/**
 * The drawings a copy can paste into: every drawing but the shown one (D-18), in tab order, each named as the drawing
 * bar shows it (by its ID, its mode and its stored name).
 * @param {Pick<PasteTargetPorts, 'tabs' | 'drawingOf'>} ports @param {DrawingId} shown
 * @returns {OfferedDrawing[]}
 */
export const pasteTargetsOf = ({ tabs, drawingOf }, shown) => tabs().filter(({ id }) => id !== shown)
  .map((tab) => ({ id: tab.id, name: shownDrawingName(tab, drawingOf(tab.id).mode) }));

/**
 * The payload parts of a paste: the one resource table (the source's resources, then the target's under staging IDs
 * of their own, `paste-target-<n>`), the name each is read by (the target's names re-keyed to those IDs), and the
 * copy that names them (`PageExistingDrawingCopy`).
 * @param {Pick<RegionDrawingHelperPayload, 'resources' | 'resourceNames'>} source
 * @param {ProjectedDraftRequest} targetSent
 * @param {Pick<PageExistingDrawingCopy, 'edits' | 'duplicates'>} choices
 * @returns {Pick<RegionDrawingHelperPayload, 'resources' | 'resourceNames'> & { copy: PageExistingDrawingCopy }}
 */
export const pastePayloadOf = (source, targetSent, choices) => {
  /** @type {Record<string, unknown>} */
  const resources = { ...source.resources };
  /** @type {Record<string, string>} */
  const resourceNames = { ...source.resourceNames };
  /** @type {Record<string, string>} */
  const resourceIds = {};
  const targetNames = committedResourceReadNameMap(targetSent.envelope);
  let next = 0;
  for (const [resourceId, descriptor] of Object.entries(targetSent.envelope.resources)) {
    let stagingId;
    do { next += 1; stagingId = `paste-target-${next}`; } while (Object.hasOwn(resources, stagingId));
    resources[stagingId] = descriptor;
    if (Object.hasOwn(targetNames, resourceId)) resourceNames[stagingId] = targetNames[resourceId];
    resourceIds[resourceId] = stagingId;
  }
  return {
    resources: /** @type {RegionDrawingHelperPayload['resources']} */ (resources), resourceNames,
    copy: { into: 'existing', ...choices, target: { renderRequest: targetSent.envelope.renderRequest, resourceIds } }
  };
};

/**
 * The dialog's lines of a paste: what is already in the drawing, what it leaves out (with the reason), and what it
 * does not bring. Records are named by the captions of the dialog's rows (by record key), the drawing by the name
 * the dialog offers it under (`OfferedDrawing`).
 * @param {PastedRecords} pasted @param {(recordKey: string) => string} captionOf @param {string} drawingName
 */
export const pasteLinesOf = ({ alreadyPresent, leftOut, notCarried }, captionOf, drawingName) => ({
  alreadyPresent: alreadyPresent.map((item) => alreadyPresentLine(item, captionOf, drawingName)),
  leftOut: leftOut.map((item) => leftOutLine(item, captionOf)),
  notCarried: notCarried.map(pasteNotCarriedLine)
});

/**
 * The last target of the open Session (not saved in it): a new drawing at first; after a copy, the drawing it went
 * into, the one a copy into a new drawing made included (D-29); a copy refused as busy changes nothing. A remembered
 * drawing that is no longer the same drawing (removed, or replaced by a Load) gives a new drawing.
 * @param {PasteTargetPorts['drawingOf']} drawingOf
 */
export const createLastTarget = (drawingOf) => {
  /** @type {{ id: DrawingId, drawing: DrawingState } | null} */
  let last = null;
  return {
    /** @param {readonly { id: DrawingId }[]} targets The drawings offered. @returns {CopyTarget} */
    read: (targets) => {
      const kept = last;
      return kept && targets.some(({ id }) => id === kept.id) && drawingOf(kept.id) === kept.drawing ? kept.id : 'new';
    },
    /** @param {DrawingListOutcome} outcome A copy's. */
    remember: (outcome) => {
      if (outcome.status === 'ok') last = { id: outcome.drawingId, drawing: drawingOf(outcome.drawingId) };
    }
  };
};
