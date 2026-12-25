// The feature Legend rows of the shown Result of a drawing after a Load, as Python drew them (`stored`) and as the live
// preview shows them once it compiles the drawing's Legend and stroke edits over that Result (`shown`,
// `compileDisplayedResultOperations` of `createEditorIntentShow`, applied by `reconcileMountedResult`). Each row:
// [Python's key, the name it shows, its swatch's fill, stroke and stroke width], and with `withShown` whether the row
// shows. Needs an SVG DOM (`installSvgDom`) and a Load run under `withTreeSerializer`.
import { serializeSvgTree } from '../../../tools/svg-dom.mjs';

const unused = () => { throw new Error('not used by the compile'); };

// Runs `run` (a Load) with the SVG DOM's serializer, so the Results Load admits are written from their changed trees
// (the saved Result plan's moves and names), as the browser shows them.
export const withTreeSerializer = async (run) => {
  const text = globalThis.XMLSerializer;
  globalThis.XMLSerializer = class { serializeToString(node) { return serializeSvgTree(node); } };
  try {
    return await run();
  } finally {
    globalThis.XMLSerializer = text;
  }
};

// The feature Legend rows of `svg`: [Python's key, the name it shows, its swatch's fill, stroke and stroke width], and
// with `withShown` whether the row shows. A row the rules show before Python draws it is one of them; an editor row
// is not.
export const legendRowsOf = async (svg, { withShown = false } = {}) => {
  const { resultLegendRows } = await import('../../../gbdraw/web/js/services/legend-svg.js');
  return (resultLegendRows(svg) ?? []).filter(({ editor }) => !editor).map(({ key, shownKey, drawnName, shown }) => {
    const row = [...svg.querySelectorAll('g[data-legend-key]')].find((each) => each.getAttribute('data-legend-key') === shownKey);
    const swatch = row.children.find(({ localName }) => localName === 'path');
    return [key, drawnName, swatch.getAttribute('fill'), swatch.getAttribute('stroke'), swatch.getAttribute('stroke-width'),
      ...(withShown ? [shown] : [])];
  });
};

// One show of the live preview on `svg`, the shown Result of `drawing`: the operations of `domains` compiled from the
// drawing's edits (`compileDisplayedResultOperations`, with a rule commit's `ruleRows`), reconciled into it.
export const showOnResult = async (state, drawing, svg, { domains, ruleRows = null }) => {
  const { createEditorIntentShow } = await import('../../../gbdraw/web/js/app/editor-intent.js');
  const { reconcileMountedResult } = await import('../../../gbdraw/web/js/services/svg-result-ingestion.js');
  const container = state.svgContainer.value;
  state.svgContainer.value = { querySelector: (selector) => (selector === 'svg' ? svg : null) };
  try {
    const { compileDisplayedResultOperations } = createEditorIntentShow({
      state, results: state.results, extractedFeatures: state.extractedFeatures, originalLegendOrder: state.originalLegendOrder,
      svgContainer: state.svgContainer, selectedResultIndex: state.selectedResultIndex, readDrawnTracks: () => [],
      getCommittedCanonicalRenderRequest: () => null, getActiveRuntime: unused, applyEditorOperations: unused,
      readLegendRowNames: unused, onLegendGeometryChanged: unused, runUndoable: unused, isRulePrepared: unused,
      projectPaletteAndRules: unused
    });
    reconcileMountedResult(svg, compileDisplayedResultOperations(drawing, state.selectedResultIndex.value, { domains, ruleRows }), { domains });
  } finally {
    state.svgContainer.value = container;
  }
};

// The shown Result of `state`, parsed from its stored content.
export const shownResultSvg = (state) => new globalThis.DOMParser()
  .parseFromString(String(state.results.value[state.selectedResultIndex.value].content), 'image/svg+xml').documentElement;

export const displayedLegendRows = async (state, drawing, { withShown = false } = {}) => {
  const { LIVE_EDIT_DOMAINS } = await import('../../../gbdraw/web/js/app/candidate-render.js');
  const svg = shownResultSvg(state);
  const stored = await legendRowsOf(svg, { withShown });
  const domains = [...LIVE_EDIT_DOMAINS.legendStructure, ...LIVE_EDIT_DOMAINS.legendFills, ...LIVE_EDIT_DOMAINS.strokes];
  await showOnResult(state, drawing, svg, { domains });
  return { stored, shown: await legendRowsOf(svg, { withShown }) };
};
