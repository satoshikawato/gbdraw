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

export const displayedLegendRows = async (state, drawing, { withShown = false } = {}) => {
  const { createEditorIntentShow } = await import('../../../gbdraw/web/js/app/editor-intent.js');
  const { LIVE_EDIT_DOMAINS } = await import('../../../gbdraw/web/js/app/candidate-render.js');
  const { reconcileMountedResult } = await import('../../../gbdraw/web/js/services/svg-result-ingestion.js');
  const { resultLegendRows } = await import('../../../gbdraw/web/js/services/legend-svg.js');
  const index = state.selectedResultIndex.value;
  const svg = new globalThis.DOMParser().parseFromString(String(state.results.value[index].content), 'image/svg+xml').documentElement;
  const rows = () => (resultLegendRows(svg) ?? []).filter(({ editor }) => !editor).map(({ key, shownKey, drawnName, shown }) => {
    const row = [...svg.querySelectorAll('g[data-legend-key]')].find((each) => each.getAttribute('data-legend-key') === shownKey);
    const swatch = row.children.find(({ localName }) => localName === 'path');
    return [key, drawnName, swatch.getAttribute('fill'), swatch.getAttribute('stroke'), swatch.getAttribute('stroke-width'),
      ...(withShown ? [shown] : [])];
  });
  const stored = rows();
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
    const domains = [...LIVE_EDIT_DOMAINS.legendStructure, ...LIVE_EDIT_DOMAINS.legendFills, ...LIVE_EDIT_DOMAINS.strokes];
    reconcileMountedResult(svg, compileDisplayedResultOperations(drawing, index, { domains }), { domains });
  } finally {
    state.svgContainer.value = container;
  }
  return { stored, shown: rows() };
};
