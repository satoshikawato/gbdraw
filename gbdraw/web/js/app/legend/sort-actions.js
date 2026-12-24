// @ts-check
/** @import { DrawingState, WebState } from '../../state.js' */
/** @import { LegendRow } from '../../services/drawing/paint.js' */
import { legendEntryKey, orderLegendRows } from '../../services/drawing/paint.js';
import { isLegendOrderEdited } from '../../services/legend-svg.js';
// Sort and Move compute the requested row order, write it into the
// drawing's Legend intent with whether it is the user's own order, and show
// it through the root's port once (R1, R3, R13): the executor orders the
// displayed Result's rows.
/**
 * @typedef {object} LegendSortActionsOptions
 * @property {Pick<WebState, 'activeDrawing' | 'sessionOperationAvailability' | 'originalLegendOrder'>} state
 * @property {() => unknown} showLegendStructure The root's show of the Legend structure intent.
 */

/** @param {LegendSortActionsOptions} options */
export const createLegendSortActions = ({ state, showLegendStructure }) => {
  const { originalLegendOrder } = state;

  // Each row is moved as itself, never by its name: two rows may show one name.
  // The act records whether the order is the user's own even when the rows
  // keep their places (Default order on a list in the default order).
  /**
   * @param {DrawingState} drawing
   * @param {readonly LegendRow[]} ordered The listed rows in their new order.
   * @param {boolean} edited Whether the order is the user's own (Move, Sort), not the default order.
   */
  const applyLegendEntryOrder = (drawing, ordered, edited) => {
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    const entries = drawing.legendEntries.value;
    const unchanged = ordered.every((entry, index) => entry === entries[index]);
    if (unchanged && drawing.legendOrderEdited.value === edited) return;
    orderLegendRows(drawing.slices.paint, unchanged ? null : ordered, edited);
    showLegendStructure();
  };
  // Move and Sort: an order equal to the default order (a row moved back) is no edit.
  /** @param {DrawingState} drawing @param {readonly LegendRow[]} ordered */
  const applyUserOrder = (drawing, ordered) => applyLegendEntryOrder(
    drawing, ordered, isLegendOrderEdited(ordered, originalLegendOrder.value)
  );

  /** @param {DrawingState} drawing @returns {LegendRow[]} */
  const listedRows = (drawing) => drawing.legendEntries.value.filter((entry) => entry.caption);

  // Moves the row at `from` to `to` (the Legend panel's drag handle and the
  // handle's arrow keys).
  /** @param {number} from @param {number} to */
  const moveLegendEntry = (from, to) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    const current = listedRows(drawing);
    if (from === to || from < 0 || to < 0 || from >= current.length || to >= current.length) return;
    const next = [...current];
    next.splice(to, 0, ...next.splice(from, 1));
    applyUserOrder(drawing, next);
  };

  /** @param {LegendRow[]} rows @param {(left: LegendRow, right: LegendRow) => number} compare */
  const stableSorted = (rows, compare) => rows.map((entry, index) => ({ entry, index }))
    .sort((left, right) => compare(left.entry, right.entry) || left.index - right.index)
    .map(({ entry }) => entry);

  const sortLegendEntries = (direction = 'asc') => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    const current = listedRows(drawing);
    if (current.length < 2) return;
    const sign = direction === 'asc' ? 1 : -1;
    applyUserOrder(drawing, stableSorted(current, (left, right) => (
      sign * String(left.caption).localeCompare(String(right.caption), undefined, { sensitivity: 'base' })
    )));
  };

  const sortLegendEntriesByDefault = () => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability();
    if (sessionBusy) return sessionBusy;
    const current = listedRows(drawing);
    if (current.length < 2) return;
    if (originalLegendOrder.value.length === 0) return;
    // A renamed generated row keeps its key's place in the generated order.
    /** @param {LegendRow} entry */
    const rank = (entry) => originalLegendOrder.value.indexOf(legendEntryKey(entry));
    applyLegendEntryOrder(drawing, stableSorted(current, (left, right) => {
      const [leftRank, rightRank] = [rank(left), rank(right)];
      if (leftRank !== -1 && rightRank !== -1) return leftRank - rightRank;
      if (leftRank !== -1) return -1;
      if (rightRank !== -1) return 1;
      return String(left.caption).localeCompare(String(right.caption), undefined, { sensitivity: 'base' });
    }), false);
  };

  return {
    moveLegendEntry,
    sortLegendEntries,
    sortLegendEntriesByDefault
  };
};
