// @ts-check
/** @import { DrawingState, WebState } from '../state.js' */
/** @import { LegendRow } from '../services/drawing/paint.js' */
/** @import { SpecificRuleBuild } from '../services/specific-color-rules.js' */
import { createLegendDragActions } from './legend/drag-actions.js';
import { createLegendEntryActions } from './legend/entry-actions.js';
import { createLegendLayoutActions } from './legend/layout-actions.js';
import { createLegendSortActions } from './legend/sort-actions.js';
import { createLegendStrokeActions } from './legend/stroke-actions.js';
import {
  getAllFeatureLegendGroups,
  getVisibleFeatureLegendGroup,
  isCurrentLegendHorizontal,
  legendRowKeys
} from '../services/legend-svg.js';
import { legendEntryKey } from '../services/drawing/paint.js';
import { legendRowIds } from '../services/legend-draft-rows.js';
import { legendRowRules, reviseLegendRowRules } from '../services/specific-color-rules.js';
import { displayedLegendRowContext } from '../services/feature-visibility.js';
/** @import { DisplayedLegendDrawing, DisplayedLegendRowContext, DisplayedLegendState } from '../services/feature-visibility.js' */
import { registeredLegendFaces } from '../services/font-store.js';
import { msg } from '../utils/i18n.js';
import { computed } from '../utils/reactivity.js';

/**
 * A count that rises at each change of the mounted root that no reactive state shows: an edit of it committed (R1,
 * `resultEditRevision`) or a root the binder made ready (`mountedResultRevision`).
 * @typedef {{ readonly value: number }} MountedRootRevision
 */

// The Legend row context of the shown drawing's displayed Result (`displayedLegendRowContext`), built once per change
// of what it reads: the drawing's table and drawn state (reactive), and the mounted root, whose edits and mounts
// `revisions` count. The Legend panel's readers of a row, the rows' colors and the Legend item popup read it, so a
// pass over the rows builds one context, not one per row. A reader of another drawing, or of a root mounted since
// the context was built (a History restore of the shown bytes, while it binds), gets a context of its own.
/**
 * @param {DisplayedLegendState & Pick<WebState, 'activeDrawing'>} state
 * @param {readonly MountedRootRevision[]} revisions
 * @returns {(drawing: DisplayedLegendDrawing) => DisplayedLegendRowContext}
 */
export const createShownLegendRowContext = (state, revisions) => {
  const shown = computed(() => {
    revisions.forEach((revision) => revision.value);
    return { root: state.svgContainer.value?.querySelector('svg') ?? null, context: displayedLegendRowContext(state, state.activeDrawing()) };
  });
  return (drawing) => {
    if (drawing !== state.activeDrawing()) return displayedLegendRowContext(state, drawing);
    const { root, context } = shown.value;
    return root === (state.svgContainer.value?.querySelector('svg') ?? null) ? context : displayedLegendRowContext(state, drawing);
  };
};

/**
 * @typedef {object} LegendManagerOptions
 * @property {WebState} state The app state; this root passes it to the Legend entry, sort, stroke, and drag owners.
 * @property {(build: SpecificRuleBuild, label?: string, options?: { drawing?: DrawingState, afterCommit?: () => void }) => Promise<any>} commitLegendRowRules
 *   The rule owner's write of the rule table (`commitSpecificRules`).
 *   The rule owner's commit of the specific-color rules that a Legend row edit changes (R13).
 * @property {((label?: string, options?: { source?: string, owner?: unknown }) => Promise<any>) | null} [beginHistoryTransaction]
 *   History's begin of one step (R11); resolves to the transaction, or null when History is busy.
 * @property {((transaction: any, options?: Record<string, any>) => Promise<any>) | null} [commitHistoryTransaction]
 *   History's commit of the step that `beginHistoryTransaction` opened.
 * @property {((reason: string) => boolean) | null} [commitActiveResultEdit]
 *   The preview owner's commit of an edit to the displayed Result (R1, R13).
 * @property {(() => string | undefined) | null} [readActiveResultIdentity]
 *   The preview owner's runtime identity of the mounted Result.
 * @property {import('./candidate-render.js').ReadLegendRowColorsPort} readLegendRowColors
 *   The root's colors of a drawing's listed and deleted rows as the Legend panel shows them (OV-282).
 * @property {import('./legend/entry-actions.js').LegendEntryActionsOptions['legendRowNames']} [legendRowNames]
 *   The root's reactive holder of the names the displayed Result shows for its rows; the entry owner writes it.
 * @property {() => unknown} showLegendStructure The root's show of the Legend structure intent (R1).
 * @property {import('./legend/entry-actions.js').LegendEntryActionsOptions['readHiddenTrackRows']} [readHiddenTrackRows]
 *   The root's keys of the rows whose drawn track a drawing hides (OV-1198), which the Legend list leaves out.
 * @property {(drawing: DrawingState) => DisplayedLegendRowContext} [readLegendRowContext]
 *   The root's Legend row context of the displayed Result for a drawing, built once per change of what it reads
 *   (`createShownLegendRowContext`); the row rules and the strokes read it, by default one of their own per read.
 */

/** @param {LegendManagerOptions} options */
export const createLegendManager = ({
  state,
  commitLegendRowRules,
  beginHistoryTransaction = null,
  commitHistoryTransaction = null,
  // R13: the preview owner's ports; the Legend owners never hold it.
  commitActiveResultEdit = null,
  readActiveResultIdentity = null,
  readLegendRowColors,
  legendRowNames,
  showLegendStructure,
  readHiddenTrackRows,
  readLegendRowContext = (drawing) => displayedLegendRowContext(state, drawing)
}) => {
  const layoutActions = createLegendLayoutActions({
    readRegisteredFontFaces: () => registeredLegendFaces(state.loadedFonts.value)
  });
  const entryActions = createLegendEntryActions({ state, readActiveResultIdentity, readLegendRowColors, legendRowNames, readHiddenTrackRows });
  const sortActions = createLegendSortActions({ state, showLegendStructure, shownLegendEntryName: entryActions.shownLegendEntryName });
  const strokeActions = createLegendStrokeActions({ state, readLegendRowContext });
  // The keys a listed row stands for on the displayed Result (D-35: its own
  // and those of the rows merged into it), each with the rules it draws, by its
  // key among Python's rows (OV-294).
  /** @param {DrawingState} drawing @param {number} index */
  const rowRulesAt = (drawing, index) => {
    /** @type {LegendRow | undefined} */
    const entry = drawing.legendEntries.value[index];
    if (!entry) return [];
    const context = readLegendRowContext(drawing);
    return legendRowKeys(state.svgContainer.value?.querySelector?.('svg'), legendEntryKey(entry))
      .map((key) => ({ key, rules: legendRowRules(key, context) }));
  };
  const dragActions = createLegendDragActions({
    state,
    beginHistoryTransaction,
    commitHistoryTransaction,
    commitActiveResultEdit
  });

  return {
    ...entryActions,
    // The Legend row context the row rules and strokes read, for the root's other readers of it.
    readLegendRowContext,
    // What the Legend list reads to name and key its rows, which the root hands to the template as it is.
    legendListView: {
      shownLegendName: entryActions.shownLegendName,
      shownLegendEntryName: entryActions.shownLegendEntryName,
      legendEntryMerged: entryActions.legendEntryMerged,
      // Restore lists deleted rows that would be one row once, and returns them together (D-43).
      deletedLegendEntryMerged: entryActions.deletedLegendEntryMerged,
      // The ids the list keys the shown drawing's rows by (OV-3070), never their places.
      legendRowIds: computed(() => legendRowIds(state.activeDrawing().legendEntries.value.map(legendEntryKey)))
    },
    // A row a rule draws, including its N-06 "<caption> [<hex>]" row, edits
    // that rule through the rule owner's port (R13); any other row is a
    // legend-only edit, which the root shows on the Result. A row that stands
    // for rows of both kinds (D-35) edits the rules, and the Legend color of
    // the others in the rule commit's step.
    /** @param {number} index */
    legendRowHasRules: (index) => rowRulesAt(state.activeDrawing(), index).some((row) => row.rules.length > 0),
    /** @param {number} index @param {string} color */
    updateLegendEntryColor: (index, color) => {
      const drawing = state.activeDrawing();
      const rows = rowRulesAt(drawing, index);
      const rowRules = rows.flatMap((row) => row.rules);
      if (rowRules.length) {
        const legendOnly = rows.filter((row) => row.rules.length === 0).map((row) => row.key);
        return commitLegendRowRules((current, revise, _drawn, legendRows) => reviseLegendRowRules(current, rowRules, rows.map((row) => row.key), legendRows, { color }, revise), msg('Change legend color'),
          { drawing, afterCommit: () => entryActions.writeLegendRowColor(drawing, legendOnly, color) });
      }
      return entryActions.updateLegendEntryColor(index, color);
    },
    ...layoutActions,
    ...sortActions,
    ...strokeActions,
    ...dragActions,
    getAllFeatureLegendGroups,
    getVisibleFeatureLegendGroup,
    isCurrentLegendHorizontal
  };
};
