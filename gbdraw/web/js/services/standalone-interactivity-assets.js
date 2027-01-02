// @ts-check
// Shared standalone interactive SVG runtime/style assets.
// The embedded display denylist retains an unsupported historical protein-ID
// shape defensively; it is not a supported session migration path.

export const STANDALONE_INTERACTIVE_STYLE = `
.gbdraw-interactive-feature {
  cursor: pointer;
  transition: opacity 120ms ease, filter 120ms ease, stroke 120ms ease, stroke-width 120ms ease, stroke-opacity 120ms ease;
}
.gbdraw-interactive-feature:hover,
.gbdraw-interactive-feature.gbdraw-interactive-feature--hover {
  opacity: 0.82;
  filter: url(#gbdraw-interactive-feature-glow);
}
.gbdraw-feature-search-active .gbdraw-interactive-feature:not(.gbdraw-interactive-feature--match),
.gbdraw-interactive-feature.gbdraw-interactive-feature--dimmed {
  opacity: 0.18;
}
.gbdraw-feature-search-updating .gbdraw-interactive-feature {
  transition: none;
}
.gbdraw-interactive-feature.gbdraw-interactive-feature--match {
  opacity: 1;
  filter: url(#gbdraw-interactive-feature-match-glow);
  stroke: #fbbf24;
  stroke-linejoin: round;
  stroke-opacity: 0.6;
  stroke-width: 1;
  paint-order: stroke fill markers;
}
.gbdraw-interactive-feature.gbdraw-interactive-feature--active-match {
  opacity: 1;
  filter: url(#gbdraw-interactive-feature-glow);
  stroke: #f59e0b;
  stroke-opacity: 1;
  stroke-width: 2;
}
.gbdraw-interactive-orthogroup-link {
  transition: opacity 120ms ease, filter 120ms ease;
}
.gbdraw-interactive-orthogroup-link.gbdraw-interactive-orthogroup-link--hover {
  opacity: 0.92;
  filter: url(#gbdraw-interactive-feature-glow);
}
.gbdraw-interactive-pairwise-match {
  cursor: pointer;
  outline: none;
  transition: opacity 120ms ease, filter 120ms ease, stroke 120ms ease, stroke-width 120ms ease, stroke-opacity 120ms ease;
}
.gbdraw-interactive-pairwise-match.gbdraw-interactive-pairwise-match--hover {
  opacity: 0.92;
  filter: url(#gbdraw-interactive-feature-glow);
  stroke: #f59e0b;
  stroke-opacity: 0.9;
  stroke-width: 1.5;
  paint-order: stroke fill markers;
}
.gbdraw-interactive-pairwise-match.gbdraw-interactive-pairwise-match--pending,
.gbdraw-interactive-pairwise-match.gbdraw-interactive-pairwise-match--selected {
  opacity: 1;
  filter: url(#gbdraw-interactive-feature-glow);
  stroke: #f59e0b;
  stroke-opacity: 1;
  stroke-width: 2.5;
  paint-order: stroke fill markers;
}
.gbdraw-interactive-pairwise-match:focus-visible {
  outline: 2px solid #2563eb;
  outline-offset: 2px;
}
.gbdraw-interactive-annotation {
  cursor: pointer;
  transition: opacity 120ms ease, filter 120ms ease;
}
.gbdraw-interactive-annotation:hover {
  opacity: 0.88;
  filter: url(#gbdraw-interactive-feature-glow);
}
.gbdraw-feature-popup {
  overflow: visible;
  pointer-events: auto;
}
.gbdraw-feature-hover-popup {
  overflow: visible;
  pointer-events: none;
}
.gbdraw-feature-popup * {
  box-sizing: border-box;
}
.gbdraw-feature-hover-popup * {
  box-sizing: border-box;
}
.gfhs {
  width: 100%;
  height: 100%;
  overflow: hidden;
  border: 1px solid #cbd5e1;
  border-radius: 8px;
  background: rgba(255, 255, 255, 0.98);
  color: #334155;
  box-shadow: 0 18px 45px rgba(15, 23, 42, 0.18);
  font-family: Arial, Helvetica, sans-serif;
  font-size: 12px;
  line-height: 1.35;
  padding: 10px 12px;
}
.gfhs-title {
  display: flex;
  gap: 8px;
  align-items: flex-start;
  min-width: 0;
  margin-bottom: 7px;
  padding-bottom: 7px;
  border-bottom: 1px solid #e2e8f0;
}
.gfhs-swatch {
  flex: 0 0 auto;
  width: 12px;
  height: 12px;
  margin-top: 3px;
  border: 1px solid rgba(15, 23, 42, 0.2);
  border-radius: 3px;
  background: #94a3b8;
}
.gfhs-text {
  min-width: 0;
}
/* A one-line text that ends with an ellipsis is cut at its sides only. Its top and bottom stay open, so a mark above
   or below the letters (Devanagari, Bengali, Thai, Vietnamese) is never cut where the font draws it outside the line
   box. clip, unlike hidden, allows a visible other axis; it makes no scroll container, so the zero minimum size that a
   scroll container had is set here. */
.gfhs-heading,
.gfhs-subtitle,
.gfi-title,
.gfi-tab,
.gfs-count,
.gfs-match-detail {
  min-width: 0;
  min-height: 0;
  overflow-x: clip;
  overflow-y: visible;
  text-overflow: ellipsis;
  white-space: nowrap;
}
.gfhs-heading {
  color: #0f172a;
  font-weight: 700;
}
.gfhs-subtitle {
  margin-top: 2px;
  color: #64748b;
  font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
  font-size: 10px;
}
.gfhs-row {
  display: grid;
  grid-template-columns: 76px minmax(0, 1fr);
  gap: 8px;
  align-items: start;
  margin-top: 4px;
}
.gfhs-key {
  color: #64748b;
  font-size: 10px;
  font-weight: 700;
  text-transform: uppercase;
}
.gfhs-value {
  min-width: 0;
  overflow-wrap: anywhere;
}
.gfhs-value.is-clamped {
  display: -webkit-box;
  overflow: hidden;
  -webkit-box-orient: vertical;
  -webkit-line-clamp: 2;
}
.gfi {
  position: relative;
  width: 100%;
  height: 100%;
  display: flex;
  flex-direction: column;
  overflow: hidden;
  border: 1px solid #cbd5e1;
  border-radius: 10px;
  background: #ffffff;
  color: #334155;
  box-shadow: 0 18px 45px rgba(15, 23, 42, 0.22);
  font-family: Arial, Helvetica, sans-serif;
  font-size: 13px;
}
.gfi--simple .gfi-content {
  padding-right: 12px;
}
.gfi--simple .gfi-row {
  grid-template-columns: 82px minmax(0, 1fr) 50px;
}
.gfi-header {
  display: grid;
  grid-template-columns: minmax(0, 1fr) 28px;
  gap: 8px;
  align-items: start;
  padding: 10px 12px;
  border-bottom: 1px solid #e2e8f0;
  cursor: grab;
  user-select: none;
}
.gfi-header:active {
  cursor: grabbing;
}
.gfi-title {
  font-weight: 700;
  color: #1e293b;
}
.gfi-subtitle {
  margin-top: 2px;
  color: #64748b;
  font-size: 11px;
  overflow-wrap: anywhere;
}
.gfi-close,
.gfi-copy,
.gfi-tab {
  border: 0;
  border-radius: 7px;
  background: transparent;
  color: #475569;
  cursor: pointer;
  font: inherit;
}
.gfi-close {
  width: 28px;
  height: 28px;
  font-size: 20px;
  line-height: 1;
  cursor: pointer;
}
.gfi-close:hover,
.gfi-copy:hover,
.gfi-tab:hover {
  background: #eff6ff;
  color: #2563eb;
}
.gfi-tabs {
  display: grid;
  grid-template-columns: repeat(3, minmax(0, 1fr));
  gap: 4px;
  margin: 8px 10px 0;
  padding: 4px;
  border-radius: 9px;
  background: #f1f5f9;
}
.gfi-tab {
  padding: 6px 8px;
  font-size: 11px;
  font-weight: 700;
}
.gfi-tab.is-active {
  background: #ffffff;
  color: #0f172a;
  box-shadow: 0 1px 2px rgba(15, 23, 42, 0.12);
}
.gfi-content {
  flex: 1;
  min-height: 0;
  overflow: auto;
  overscroll-behavior: contain;
  padding: 10px 18px 18px 10px;
}
.gfi-row {
  display: grid;
  grid-template-columns: 86px minmax(0, 1fr) 50px;
  gap: 8px;
  align-items: start;
  padding: 7px 0;
  border-bottom: 1px solid #f1f5f9;
}
.gfi-key {
  color: #64748b;
  font-size: 10px;
  font-weight: 700;
  text-transform: uppercase;
}
.gfi-value {
  min-width: 0;
  color: #1e293b;
  font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
  font-size: 11px;
  overflow-wrap: anywhere;
  white-space: pre-wrap;
}
.gfi-copy {
  min-width: 48px;
  padding: 5px 0;
  background: #f8fafc;
  font-size: 10px;
  font-weight: 700;
  white-space: nowrap;
}
.gfi-block {
  margin-bottom: 10px;
  border: 1px solid #e2e8f0;
  border-radius: 8px;
  overflow: hidden;
}
/* What a bordered block holds sits inside its border, as its title does: rows, the coordinates of a span, a note,
   and the blocks of a match's spans (OV-3543). A sequence block's "No sequence available." fills its block as before. */
.gfi-block > .gfi-row,
.gfi-block > .gfi-disclosure > .gfi-row {
  padding-left: 9px;
  padding-right: 9px;
}
.gfi-block > .gfi-mono {
  padding: 7px 9px;
  overflow-wrap: anywhere;
}
.gfi-block > .gfi-warning,
.gfi-block > .gfi-block {
  margin: 0 9px 9px;
}
.gfi-block-title {
  display: flex;
  gap: 8px;
  align-items: center;
  padding: 7px 9px;
  background: #f8fafc;
  color: #475569;
  font-size: 10px;
  font-weight: 700;
  text-transform: uppercase;
}
.gfi-block-title .gfi-copy {
  margin-left: auto;
}
.gfi-block-title .gfi-copy + .gfi-copy {
  margin-left: 0;
}
.gfi-pre {
  max-height: 120px;
  margin: 0;
  padding: 8px 9px;
  overflow: auto;
  color: #1e293b;
  font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
  font-size: 11px;
  line-height: 1.45;
  overflow-wrap: anywhere;
  white-space: pre-wrap;
}
.gfi-table-wrap {
  max-height: 180px;
  overflow: auto;
}
.gfi-table {
  width: 100%;
  min-width: 620px;
  border-collapse: collapse;
  font-size: 11px;
}
.gfi-table th,
.gfi-table td {
  padding: 6px 8px;
  border-bottom: 1px solid #f1f5f9;
  text-align: left;
  vertical-align: top;
}
.gfi-table th {
  position: sticky;
  top: 0;
  z-index: 1;
  background: #f8fafc;
  color: #64748b;
  font-size: 10px;
  font-weight: 700;
  text-transform: uppercase;
}
.gfi-table td {
  color: #1e293b;
  overflow-wrap: anywhere;
}
.gfi-table td.gfi-mono {
  font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
  white-space: nowrap;
}
.gfi-block-og-row {
  cursor: pointer;
}
.gfi-block-og-row:hover,
.gfi-block-og-row.is-active {
  background: #ecfdf5;
}
.gfi-block--selected-og {
  margin: 8px;
}
.gfi-group-head {
  padding: 8px 9px 4px;
}
.gfi-group-name {
  color: #1e293b;
  font-size: 13px;
  font-weight: 700;
}
.gfi-group-name .gfi-badge {
  margin-left: 6px;
  color: #64748b;
  font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
  font-size: 10px;
  font-weight: 600;
}
.gfi-group-description {
  margin-top: 2px;
  color: #475569;
  font-size: 11px;
}
.gfi-group-count {
  margin-top: 4px;
  color: #334155;
  font-size: 11px;
  font-weight: 600;
}
.gfi-disclosure {
  border-top: 1px solid #f1f5f9;
}
.gfi-disclosure > summary {
  padding: 6px 9px;
  color: #475569;
  font-size: 11px;
  font-weight: 600;
  cursor: pointer;
}
.gfi-block-actions {
  display: flex;
  justify-content: flex-end;
  gap: 6px;
  padding: 6px 8px;
  background: #f8fafc;
}
.gfi-seq-actions {
  display: grid;
  grid-template-columns: repeat(2, minmax(0, 1fr));
  gap: 4px;
  min-width: 118px;
}
.gfi-seq-actions .gfi-copy {
  min-width: 0;
  padding: 4px 5px;
}
.gfi-match-feature-table {
  width: 100%;
  min-width: 560px;
  border-collapse: collapse;
  font-size: 11px;
}
.gfi-match-feature-table th,
.gfi-match-feature-table td {
  padding: 6px 8px;
  border-bottom: 1px solid #f1f5f9;
  text-align: left;
  vertical-align: top;
}
.gfi-match-feature-table th {
  position: sticky;
  top: 0;
  z-index: 1;
  background: #ffffff;
  color: #94a3b8;
  font-size: 10px;
  font-weight: 700;
  text-transform: uppercase;
}
.gfi-match-feature-row {
  cursor: pointer;
}
.gfi-match-feature-row:hover {
  background: #eff6ff;
}
.gfi-match-feature-row.is-disabled {
  cursor: default;
}
.gfi-match-feature-row.is-disabled:hover {
  background: transparent;
}
.gfi-match-feature-main {
  min-width: 0;
  color: #334155;
  font-weight: 700;
  overflow-wrap: anywhere;
}
.gfi-match-feature-sub {
  margin-top: 2px;
  color: #94a3b8;
  font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
  font-size: 10px;
  overflow-wrap: anywhere;
}
.gfi-empty,
.gfi-warning {
  padding: 10px;
  border-radius: 8px;
  background: #f8fafc;
  color: #64748b;
}
.gfi-warning {
  margin-bottom: 8px;
  border: 1px solid #fcd34d;
  background: #fffbeb;
  color: #92400e;
}
.gfi-resize-handle {
  position: absolute;
  right: 6px;
  bottom: 6px;
  width: 18px;
  height: 18px;
  border: 0;
  border-radius: 5px;
  background: rgba(248, 250, 252, 0.9);
  color: #64748b;
  cursor: nwse-resize;
}
.gfi-resize-handle:before {
  content: "";
  position: absolute;
  right: 4px;
  bottom: 4px;
  width: 9px;
  height: 9px;
  border-right: 2px solid currentColor;
  border-bottom: 2px solid currentColor;
  box-shadow: 4px 4px 0 -2px currentColor;
}
.gfi-resize-handle:hover {
  background: #eff6ff;
  color: #2563eb;
}
.gbdraw-viewport-controls {
  pointer-events: auto;
}
.gbdraw-sticky-legend {
  pointer-events: none;
}
.gbdraw-sticky-legend-background {
  pointer-events: none;
}
.gbdraw-viewport-button {
  cursor: pointer;
}
.gbdraw-viewport-button rect {
  fill: #ffffff;
  stroke: #cbd5e1;
  stroke-width: 1;
  rx: 7;
  ry: 7;
}
.gbdraw-viewport-button text {
  fill: #475569;
  font-family: Arial, Helvetica, sans-serif;
  font-size: 13px;
  font-weight: 700;
  text-anchor: middle;
  dominant-baseline: middle;
  pointer-events: none;
  user-select: none;
}
.gbdraw-viewport-button:hover rect {
  fill: #eff6ff;
  stroke: #93c5fd;
}
.gbdraw-viewport-button.is-active rect {
  fill: #dbeafe;
  stroke: #2563eb;
}
.gbdraw-viewport-button.is-active text {
  fill: #1d4ed8;
}
.gbdraw-interactive-pan-enabled {
  cursor: grab;
}
.gbdraw-interactive-panning {
  cursor: grabbing;
}
.gbdraw-interactive-pan-enabled .gbdraw-interactive-feature {
  cursor: pointer;
}
.gbdraw-feature-search-controls {
  overflow: visible;
  pointer-events: auto;
}
.gbdraw-feature-search-controls * {
  box-sizing: border-box;
}
.gfs {
  width: 100%;
  height: 100%;
  padding: 6px;
  border: 1px solid #cbd5e1;
  border-radius: 7px;
  background: rgba(255, 255, 255, 0.94);
  color: #334155;
  box-shadow: 0 10px 22px rgba(15, 23, 42, 0.13);
  font-family: Arial, Helvetica, sans-serif;
  font-size: 10.5px;
  cursor: grab;
}
.gfs.is-collapsed {
  padding: 0;
  border: 0;
  background: transparent;
  box-shadow: none;
}
.gfs.is-dragging {
  cursor: grabbing;
}
.gfs-compact {
  display: none;
}
.gfs.is-collapsed .gfs-compact {
  display: block;
}
.gfs.is-collapsed .gfs-body {
  display: none;
}
.gfs-compact-button {
  height: 30px;
  min-width: 92px;
  padding: 0 10px;
  border: 1px solid #cbd5e1;
  border-radius: 7px;
  background: rgba(255, 255, 255, 0.95);
  color: #0f172a;
  box-shadow: 0 8px 18px rgba(15, 23, 42, 0.13);
  cursor: pointer;
  font: inherit;
  font-weight: 700;
}
.gfs-compact-button:hover {
  border-color: #93c5fd;
  background: #eff6ff;
  color: #1d4ed8;
}
.gfs-row {
  display: flex;
  gap: 5px;
  align-items: center;
  min-width: 0;
}
.gfs-row + .gfs-row {
  margin-top: 6px;
}
.gfs-input,
.gfs-select {
  height: 24px;
  min-width: 0;
  border: 1px solid #cbd5e1;
  border-radius: 5px;
  background: #ffffff;
  color: #1e293b;
  font: inherit;
}
.gfs-input {
  padding: 0 6px;
}
.gfs-query {
  flex: 1 1 150px;
}
.gfs-select {
  flex: 0 0 92px;
  padding: 0 5px;
}
.gfs-qualifier {
  flex: 1 1 auto;
}
.gfs-qualifier:disabled {
  opacity: 0.48;
}
.gfs-toggle {
  display: inline-flex;
  gap: 4px;
  align-items: center;
  white-space: nowrap;
  user-select: none;
}
.gfs-button {
  height: 24px;
  min-width: 28px;
  display: inline-flex;
  align-items: center;
  justify-content: center;
  border: 1px solid #cbd5e1;
  border-radius: 5px;
  background: #f8fafc;
  color: #334155;
  cursor: pointer;
  font: inherit;
  font-weight: 700;
}
.gfs-button--clear {
  flex: 0 0 42px;
}
.gfs-button--open {
  flex: 0 0 38px;
}
.gfs-button--search {
  flex: 0 0 54px;
  border-color: #1d4ed8;
  background: #2563eb;
  color: #ffffff;
  box-shadow: 0 6px 12px rgba(37, 99, 235, 0.20);
}
.gfs-button--collapse {
  flex: 0 0 24px;
  font-size: 13px;
  line-height: 1;
}
.gfs-button:hover {
  background: #eff6ff;
  border-color: #93c5fd;
  color: #1d4ed8;
}
.gfs-button--search:hover {
  background: #1d4ed8;
  border-color: #1e40af;
  color: #ffffff;
}
.gfs-button:disabled {
  cursor: not-allowed;
  opacity: 0.45;
  box-shadow: none;
}
.gfs-button:disabled:hover {
  background: #f8fafc;
  border-color: #cbd5e1;
  color: #334155;
}
.gfs-button--search:disabled:hover {
  background: #2563eb;
  border-color: #1d4ed8;
  color: #ffffff;
}
.gfs-count {
  margin-left: auto;
  color: #475569;
  font-weight: 700;
}
.gfs-match-detail {
  display: block;
  margin-top: 4px;
  color: #64748b;
  font-size: 10px;
  line-height: 1.2;
}
.gfs-match-detail:empty {
  display: none;
}
.gfs input,
.gfs select,
.gfs button,
.gfs label {
  cursor: auto;
}
.gfs button,
.gfs label {
  cursor: pointer;
}
.gfs-match-detail strong {
  color: #334155;
  font-weight: 700;
}
.gfs.is-invalid .gfs-query {
  border-color: #ef4444;
  color: #991b1b;
}
.gfs.is-invalid .gfs-count {
  color: #b91c1c;
}
`;

export const STANDALONE_INTERACTIVE_SCRIPT = `
(async function () {
  'use strict';

  var FEATURE_ID_ATTRIBUTE = 'data-gbdraw-feature-id';
  var RENDERED_FEATURE_ID_ATTRIBUTE = 'data-gbdraw-rendered-feature-id';
  var FEATURE_SELECTOR =
    'path[' + FEATURE_ID_ATTRIBUTE + '], polygon[' + FEATURE_ID_ATTRIBUTE + '], rect[' + FEATURE_ID_ATTRIBUTE + '], ' +
    'path[id^="f"], polygon[id^="f"], rect[id^="f"]';
  // The attributes a fragment of one match holds on its own (Python's MATCH_FRAGMENT_OWN_ATTRIBUTES, written in by
  // the embedder); its other data- attributes are the match's and agree across its fragments.
  var MATCH_FRAGMENT_OWN_ATTRIBUTES = [/* gbdraw: MATCH_FRAGMENT_OWN_ATTRIBUTES */];
  // The sentence of each reason a match span cannot be read (Python's MATCH_SPAN_REASON_TEXTS, written in by the
  // embedder): {id} is the record the match names, {length} the length of the record the span reads.
  var MATCH_SPAN_REASON_TEXTS = {/* gbdraw: MATCH_SPAN_REASON_TEXTS */};
  // The complement of each base letter (Python's BASE_COMPLEMENTS, written in by the embedder); any other letter
  // reads as N.
  var BASE_COMPLEMENTS = {/* gbdraw: BASE_COMPLEMENTS */};
  var MATCH_SELECTOR =
    'path[data-gbdraw-match-id], path[data-match-kind], path[data-pairwise-match-style]';
  var ANNOTATION_SELECTOR = '[data-gbdraw-interactive-annotation="true"][data-gbdraw-annotation-id]';
  var SVG_NS = 'http://www.w3.org/2000/svg';
  var XHTML_NS = 'http://www.w3.org/1999/xhtml';
  var VIEWPORT_CONTROLS_ID = 'gbdraw-viewport-controls';
  var SEARCH_CONTROLS_ID = 'gbdraw-feature-search-controls';
  var svg = document.currentScript && document.currentScript.ownerSVGElement
    ? document.currentScript.ownerSVGElement
    : document.documentElement;
  var metadata = svg.querySelector('#gbdraw-interactive-feature-metadata');
  var payload = null;
  var popup = null;
  var hoverPopup = null;
  var viewportControls = null;
  var searchControls = null;
  var stickyLegend = null;
  var stickyLegendState = null;
  var activeCanvasPan = null;
  var suppressNextCanvasClick = false;
  var activePopupResize = null;
  var activePopupDrag = null;
  var activeSearchControlsDrag = null;
  var searchControlsExpanded = false;
  var searchControlsOffsetCss = { x: 0, y: 0 };
  // Where Search is shown, as an offset like searchControlsOffsetCss: written only by updateSearchControlsPosition.
  var searchControlsShownOffsetCss = { x: 0, y: 0 };
  var SEARCH_CONTROLS_COMPACT_WIDTH = 92;
  var SEARCH_CONTROLS_COMPACT_HEIGHT = 30;
  var SEARCH_CONTROLS_EXPANDED_WIDTH = 390;
  var SEARCH_CONTROLS_EXPANDED_HEIGHT = 84;
  // The Qualifier key row of the rich bar: its 24 px input and the 6 px row gap.
  var SEARCH_CONTROLS_QUALIFIER_ROW_HEIGHT = 30;
  var hoverPopupTimer = null;
  var hoverPopupFrame = null;
  var hoverPopupFeatureId = '';
  var hoverPopupLastEvent = null;
  var activeHoverSvgId = null;
  var activeHoverKey = '';
  var activeHoverMatchId = '';
  var activeHoverMatchKey = '';
  var maxZoom = 16;
  var resizeFrame = null;
  var overlayRefreshFrame = null;
  var overlayRefreshTimer = null;
  var updateActivePopupViewportMetrics = null;
  var searchState = {
    query: '',
    field: 'all',
    qualifierKey: '',
    useRegex: false,
    matches: [],
    matchDetails: {},
    activeIndex: -1,
    error: ''
  };
  var pendingSearchState = {
    query: '',
    field: 'all',
    qualifierKey: '',
    useRegex: false
  };
  var appliedSearchDomState = {
    queryActive: false,
    matchedIds: new Set(),
    activeId: '',
    updateGeneration: 0,
    firstFrame: null,
    secondFrame: null
  };
  var preparedSearchIndex = null;
  var baseDevicePixelRatio = Math.max(1, Number(window.devicePixelRatio) || 1);
  var FEATURE_PART_SUFFIX_RE = /__part\\d+$/;

  function normalizeFeatureElementId(value) {
    return String(value || '').trim().replace(FEATURE_PART_SUFFIX_RE, '');
  }

  function getElementFeatureId(element) {
    return normalizeFeatureElementId(
      element && (
        element.getAttribute(RENDERED_FEATURE_ID_ATTRIBUTE) ||
        element.getAttribute(FEATURE_ID_ATTRIBUTE) ||
        element.getAttribute('id') ||
        element.id
      ) || ''
    );
  }

  function catalogFeatureKey(recordKey, biologicalFeatureId) {
    return JSON.stringify([
      String(recordKey || '').trim(),
      String(biologicalFeatureId || '').trim()
    ]);
  }

  function catalogCanonicalFeatureIdentity(payload) {
    var recordKey = consistentTextIdentity(payload, ['recordKey', 'record_key']);
    var biologicalFeatureId = consistentTextIdentity(
      payload,
      ['biologicalFeatureId', 'biological_feature_id']
    );
    return {
      valid: recordKey.valid
        && biologicalFeatureId.valid
        && Boolean(recordKey.value)
        && Boolean(biologicalFeatureId.value),
      recordKey: recordKey.value,
      biologicalFeatureId: biologicalFeatureId.value,
      key: catalogFeatureKey(recordKey.value, biologicalFeatureId.value)
    };
  }

  function catalogRenderedFeatureIdentity(payload) {
    return consistentTextIdentity(payload, [
      'svgId', 'svg_id',
      'renderedFeatureSvgId', 'rendered_feature_svg_id',
      'renderedSvgId', 'rendered_svg_id'
    ]);
  }

  function catalogStableFeatureIdentity(feature, includeSvgId) {
    var stableKeys = [
      'stableFeatureId', 'stable_feature_id',
      'stableFeatureSvgId', 'stable_feature_svg_id',
      'stableSvgId', 'stable_svg_id'
    ];
    if (includeSvgId) stableKeys.push('svg_id');
    var stable = consistentTextIdentity(feature, stableKeys);
    var legacy = consistentTextIdentity(feature, ['featureSvgId', 'feature_svg_id']);
    var canonical = consistentTextIdentity(
      feature,
      ['biologicalFeatureId', 'biological_feature_id']
    );
    return {
      valid: stable.valid
        && legacy.valid
        && canonical.valid
        && !(stable.value && legacy.value && stable.value !== legacy.value),
      supplied: Boolean(stable.value || legacy.value),
      value: stable.value || legacy.value || canonical.value
    };
  }

  function catalogRecordIndex(item, feature) {
    var aliases = ['record_idx', 'recordIndex', 'record_index', 'fileIdx', 'file_idx'];
    var explicitValues = [];
    for (var aliasIndex = 0; aliasIndex < aliases.length; aliasIndex += 1) {
      var raw = feature && feature[aliases[aliasIndex]];
      if (raw === null || raw === undefined || String(raw).trim() === '') continue;
      var text = String(raw).trim();
      if (!/^\\d+$/.test(text) || typeof raw === 'boolean') return null;
      var parsed = Number(text);
      if (!Number.isSafeInteger(parsed)) return null;
      if (explicitValues.indexOf(parsed) < 0) explicitValues.push(parsed);
    }
    if (explicitValues.length > 1) return null;
    var recordKey = String(feature && (feature.recordKey || feature.record_key) || '').trim();
    var recordKeys = Array.isArray(item && item.recordKeys) ? item.recordKeys : [];
    var index = recordKeys.map(String).indexOf(recordKey);
    var explicit = explicitValues.length === 1 ? explicitValues[0] : null;
    if (explicit !== null && index >= 0 && explicit !== index) return null;
    return explicit !== null ? explicit : (index >= 0 ? index : null);
  }

  function catalogStableFeatureId(feature) {
    var identity = catalogStableFeatureIdentity(feature, true);
    return identity.valid ? identity.value : '';
  }

  function catalogSequenceSourceStrings(item) {
    var sources = Array.isArray(item && item.sequenceSources)
      ? item.sequenceSources
      : [];
    return sources.map(function (source) {
      if (
        !source
        || typeof source !== 'object'
        || typeof source.sequence !== 'string'
        || !source.sequence
        || /\\s/.test(source.sequence)
      ) {
        throw new Error('Invalid catalog sequence source.');
      }
      return source.sequence;
    });
  }

  function catalogNucleotideSequence(item, feature, sourceSequences) {
    var explicit = String(feature && (
      feature.nucleotide_sequence || feature.nucleotideSequence
    ) || '').trim();
    if (explicit) return explicit;
    var sourceIndexIdentity = nonnegativeIntegerIdentity(
      feature,
      ['sequenceSourceIndex', 'sequence_source_index']
    );
    var sourceIndex = sourceIndexIdentity.value;
    var sources = Array.isArray(item && item.sequenceSources)
      ? item.sequenceSources
      : [];
    if (
      !sourceIndexIdentity.valid
      || !Number.isInteger(sourceIndex)
      || sourceIndex >= sources.length
    ) {
      return '';
    }
    var source = sources[sourceIndex];
    var origin = String(source && source.origin || '').trim();
    var expectedRecordIndex = catalogRecordIndex(item, feature);
    var sourceRecordIdentity = nonnegativeIntegerIdentity(
      source,
      ['recordIndex', 'record_index']
    );
    if (
      ['linear-record', 'circular-reference'].indexOf(origin) < 0
      || !sourceRecordIdentity.valid
      || !Number.isInteger(sourceRecordIdentity.value)
      || sourceRecordIdentity.value !== expectedRecordIndex
    ) {
      return '';
    }
    var sourceSequence = sourceSequences && sourceSequences[sourceIndex];
    if (typeof sourceSequence !== 'string') {
      return '';
    }
    var rawParts = feature && (feature.location_parts || feature.locationParts);
    var parts = Array.isArray(rawParts) && rawParts.length
      ? rawParts
      : [feature];
    var sequences = [];
    for (var index = 0; index < parts.length; index += 1) {
      var part = parts[index];
      var start = locationPartBound(part, 'start');
      var end = locationPartBound(part, 'end');
      if (
        !Number.isInteger(start)
        || !Number.isInteger(end)
        || start < 0
        || end < start
        || end > sourceSequence.length
      ) {
        return '';
      }
      var sequence = sourceSequence.slice(start, end);
      var strand = part && part.strand !== undefined
        ? part.strand
        : feature && feature.strand;
      sequences.push(
        strand === '-' || Number(strand) < 0
          ? reverseComplementMatchSequence(sequence)
          : sequence
      );
    }
    return sequences.join('');
  }

  function expandCatalogBiologicalFeature(item, feature, sourceSequences) {
    var expanded = Object.assign({}, feature || {});
    var canonical = catalogCanonicalFeatureIdentity(expanded);
    var stableIdentity = catalogStableFeatureIdentity(expanded, true);
    if (!canonical.valid || !stableIdentity.valid || !stableIdentity.value) {
      throw new Error('Invalid catalog biological feature identity.');
    }
    var recordKey = canonical.recordKey;
    var biologicalFeatureId = canonical.biologicalFeatureId;
    var stableId = stableIdentity.value;
    var recordIndex = catalogRecordIndex(item, expanded);
    var featureIndex = nonnegativeIntegerIdentity(expanded, [
      'featureIndex', 'feature_index', 'sourceFeatureIndex', 'source_feature_index'
    ]);
    var recordId = consistentTextIdentity(expanded, ['record_id', 'recordId']);
    if (
      !Number.isInteger(recordIndex)
      || !featureIndex.valid
      || !recordId.valid
    ) {
      throw new Error('Invalid catalog biological feature record identity.');
    }
    expanded.recordKey = recordKey;
    expanded.record_key = recordKey;
    expanded.biologicalFeatureId = biologicalFeatureId;
    expanded.biological_feature_id = biologicalFeatureId;
    expanded.stableFeatureId = stableId;
    expanded.stable_feature_id = stableId;
    expanded.stable_svg_id = stableId;
    expanded.svg_id = stableId;
    expanded.record_idx = recordIndex;
    expanded.recordIndex = recordIndex;
    if (Number.isInteger(featureIndex.value)) {
      expanded.sourceFeatureIndex = featureIndex.value;
      expanded.source_feature_index = featureIndex.value;
      expanded.featureIndex = featureIndex.value;
      expanded.feature_index = featureIndex.value;
    }
    var qualifiers = expanded.qualifiers && typeof expanded.qualifiers === 'object'
      ? expanded.qualifiers
      : {};
    if (expanded.translationFromAminoAcidSequence !== undefined) {
      var rawAminoAcidSequence = Object.prototype.hasOwnProperty.call(
        expanded,
        'amino_acid_sequence'
      )
        ? expanded.amino_acid_sequence
        : expanded.aminoAcidSequence;
      if (
        expanded.translationFromAminoAcidSequence !== true
        || typeof rawAminoAcidSequence !== 'string'
        || !rawAminoAcidSequence.trim()
        || Object.prototype.hasOwnProperty.call(qualifiers, 'translation')
      ) {
        throw new Error('Invalid feature translation-source reference.');
      }
      var aminoAcidSequence = rawAminoAcidSequence.trim();
      qualifiers.translation = [aminoAcidSequence];
      expanded.qualifiers = qualifiers;
      delete expanded.translationFromAminoAcidSequence;
    }
    [
      'protein_id',
      'locus_tag',
      'gene_id',
      'old_locus_tag',
      'gene',
      'product'
    ].forEach(function (field) {
      if (String(expanded[field] || '').trim()) return;
      var value = firstCatalogValue(catalogQualifier(expanded, field));
      if (value) expanded[field] = value;
    });
    if (!String(expanded.note || '').trim()) {
      var note = firstCatalogValue(catalogQualifier(expanded, 'note'));
      if (note) expanded.note = Array.from(note).slice(0, 50).join('');
    }
    var locationParts = expanded.location_parts || expanded.locationParts;
    var start = locationPartBound(expanded, 'start');
    var end = locationPartBound(expanded, 'end');
    if (
      !Array.isArray(locationParts)
      && Number.isInteger(start)
      && Number.isInteger(end)
    ) {
      expanded.location_parts = [{
        start: start,
        end: end,
        strand: expanded.strand == null ? '' : expanded.strand,
        display: String(start + 1) + '..' + String(end)
      }];
    }
    var nucleotideSequence = catalogNucleotideSequence(
      item,
      expanded,
      sourceSequences
    );
    if (
      expanded.sequenceSourceIndex !== undefined
      && (
        Object.prototype.hasOwnProperty.call(expanded, 'nucleotide_sequence')
        || Object.prototype.hasOwnProperty.call(expanded, 'nucleotideSequence')
      )
    ) {
      throw new Error('Invalid feature sequence-source reference.');
    }
    if (expanded.sequenceSourceIndex !== undefined && !nucleotideSequence) {
      throw new Error('Invalid feature sequence-source reference.');
    }
    if (nucleotideSequence && !String(expanded.nucleotide_sequence || '').trim()) {
      expanded.nucleotide_sequence = nucleotideSequence;
    }
    return expanded;
  }

  function firstCatalogText() {
    for (var index = 0; index < arguments.length; index += 1) {
      var value = arguments[index];
      if (Array.isArray(value)) {
        value = value.filter(function (entry) {
          return String(entry || '').trim();
        })[0];
      }
      var normalized = String(value || '').trim();
      if (normalized) return normalized;
    }
    return '';
  }

  function firstCatalogValue(value) {
    var values = Array.isArray(value) ? value : [value];
    for (var index = 0; index < values.length; index += 1) {
      if (String(values[index] || '').trim()) return String(values[index]);
    }
    return '';
  }

  function catalogQualifier(feature, name) {
    var qualifiers = feature && feature.qualifiers;
    return qualifiers && typeof qualifiers === 'object' ? qualifiers[name] : '';
  }

  function catalogSourceReferenceAgrees(item, reference, biological) {
    var referencedStable = catalogStableFeatureIdentity(reference, false);
    var biologicalStable = catalogStableFeatureId(biological);
    if (
      !referencedStable.valid
      || (referencedStable.supplied && referencedStable.value !== biologicalStable)
    ) return false;
    var referencedRecord = nonnegativeIntegerIdentity(reference, [
      'record_idx', 'recordIndex', 'record_index', 'fileIdx', 'file_idx'
    ]);
    var biologicalRecord = catalogRecordIndex(item, biological);
    if (
      !referencedRecord.valid
      || (Number.isInteger(referencedRecord.value)
        && referencedRecord.value !== biologicalRecord)
    ) return false;
    var referencedFeature = nonnegativeIntegerIdentity(reference, [
      'featureIndex', 'feature_index', 'sourceFeatureIndex', 'source_feature_index'
    ]);
    var biologicalFeature = nonnegativeIntegerIdentity(biological, [
      'featureIndex', 'feature_index', 'sourceFeatureIndex', 'source_feature_index'
    ]);
    if (
      !referencedFeature.valid
      || !biologicalFeature.valid
      || (Number.isInteger(referencedFeature.value)
        && referencedFeature.value !== biologicalFeature.value)
    ) return false;
    var referencedRecordId = consistentTextIdentity(reference, ['record_id', 'recordId']);
    var biologicalRecordId = consistentTextIdentity(biological, ['record_id', 'recordId']);
    return referencedRecordId.valid
      && biologicalRecordId.valid
      && (!referencedRecordId.value
        || referencedRecordId.value === biologicalRecordId.value);
  }

  function catalogMatchRoleTextIdentity(match, role, suffixes) {
    return consistentTextIdentity(match, suffixes.map(function (suffix) {
      return role + suffix;
    }));
  }

  function catalogMatchEndpointReference(
    item,
    match,
    role,
    reference,
    biologicalByKey,
    renderedByKey
  ) {
    var recordKey = reference
      ? consistentTextIdentity(reference, ['recordKey', 'record_key'])
      : catalogMatchRoleTextIdentity(
        match,
        role,
        ['RecordKey', '_record_key']
      );
    var biologicalFeatureId = reference
      ? consistentTextIdentity(
        reference,
        ['biologicalFeatureId', 'biological_feature_id']
      )
      : catalogMatchRoleTextIdentity(
        match,
        role,
        ['BiologicalFeatureId', '_biological_feature_id']
      );
    if (
      !recordKey.valid
      || !biologicalFeatureId.valid
      || !recordKey.value
      || !biologicalFeatureId.value
    ) return null;
    var key = catalogFeatureKey(recordKey.value, biologicalFeatureId.value);
    var biological = biologicalByKey.get(key);
    var rendered = renderedByKey.get(key) || [];
    if (!biological || rendered.length !== 1) return null;
    var renderedId = String(rendered[0] && rendered[0].svg_id || '').trim();
    var suppliedRendered = catalogMatchRoleTextIdentity(match, role, [
      '_feature_svg_id', 'FeatureSvgId',
      '_rendered_feature_svg_id', 'RenderedFeatureSvgId'
    ]);
    if (
      !renderedId
      || !suppliedRendered.valid
      || (suppliedRendered.value && suppliedRendered.value !== renderedId)
    ) return null;
    var stableId = catalogStableFeatureId(biological);
    var suppliedStable = catalogMatchRoleTextIdentity(match, role, [
      '_stable_feature_svg_id', 'StableFeatureSvgId',
      '_stable_feature_id', 'StableFeatureId'
    ]);
    if (
      !stableId
      || !suppliedStable.valid
      || (suppliedStable.value && suppliedStable.value !== stableId)
    ) return null;
    var recordIndex = catalogRecordIndex(item, biological);
    var suppliedRecordIndex = nonnegativeIntegerIdentity(match, [
      role + '_record_index', role + 'RecordIndex'
    ]);
    if (
      !Number.isInteger(recordIndex)
      || !suppliedRecordIndex.valid
      || (Number.isInteger(suppliedRecordIndex.value)
        && suppliedRecordIndex.value !== recordIndex)
    ) return null;
    var featureIndex = nonnegativeIntegerIdentity(biological, [
      'featureIndex', 'feature_index', 'sourceFeatureIndex', 'source_feature_index'
    ]);
    var suppliedFeatureIndex = nonnegativeIntegerIdentity(match, [
      role + '_feature_index', role + 'FeatureIndex',
      role + '_source_feature_index', role + 'SourceFeatureIndex'
    ]);
    if (
      !featureIndex.valid
      || !suppliedFeatureIndex.valid
      || (Number.isInteger(suppliedFeatureIndex.value)
        && (!Number.isInteger(featureIndex.value)
          || suppliedFeatureIndex.value !== featureIndex.value))
    ) return null;
    var recordId = consistentTextIdentity(biological, ['record_id', 'recordId']);
    var suppliedRecordId = catalogMatchRoleTextIdentity(
      match,
      role,
      ['_record_id', 'RecordId']
    );
    if (
      !recordId.valid
      || !suppliedRecordId.valid
      || (suppliedRecordId.value
        && (!recordId.value || suppliedRecordId.value !== recordId.value))
    ) return null;
    var renderedCanonical = catalogCanonicalFeatureIdentity(rendered[0]);
    if (!renderedCanonical.valid || renderedCanonical.key !== key) return null;
    return {
      biological: biological,
      renderedId: renderedId,
      stableId: stableId,
      recordIndex: recordIndex,
      recordId: recordId.value,
      recordKey: recordKey.value,
      biologicalFeatureId: biologicalFeatureId.value,
      featureIndex: featureIndex.value
    };
  }

  function catalogMatchEndpoints(item, match, role, biologicalByKey, renderedByKey) {
    var references = match && match[role + 'FeatureReferences'];
    if (references !== undefined) {
      if (!Array.isArray(references) || !references.length) return [];
      var endpoints = references.map(function (reference) {
        return catalogMatchEndpointReference(
          item,
          match,
          role,
          reference,
          biologicalByKey,
          renderedByKey
        );
      });
      return endpoints.every(Boolean) ? endpoints : [];
    }
    var endpoint = catalogMatchEndpointReference(
      item,
      match,
      role,
      null,
      biologicalByKey,
      renderedByKey
    );
    return endpoint ? [endpoint] : [];
  }

  function clearCatalogMatchEndpoint(expanded, role, preserveRecordIdentity) {
    [
      '_feature_svg_id', 'FeatureSvgId',
      '_rendered_feature_svg_id', 'RenderedFeatureSvgId',
      '_stable_feature_svg_id', 'StableFeatureSvgId',
      '_stable_feature_id', 'StableFeatureId',
      '_feature_index', 'FeatureIndex',
      '_source_feature_index', 'SourceFeatureIndex',
      '_record_index', 'RecordIndex',
      '_record_id', 'RecordId',
      'FeatureReferences'
    ].forEach(function (suffix) {
      if (
        preserveRecordIdentity
        && ['_record_index', 'RecordIndex', '_record_id', 'RecordId'].indexOf(suffix) >= 0
      ) return;
      delete expanded[role + suffix];
    });
  }

  function expandCatalogItem(item, popupMode) {
    var recordKeys = Array.isArray(item && item.recordKeys)
      ? item.recordKeys.map(function (value) { return String(value || '').trim(); })
      : [];
    if (
      recordKeys.some(function (value) { return !value; })
      || new Set(recordKeys).size !== recordKeys.length
    ) {
      throw new Error('Invalid or duplicate catalog record identity.');
    }
    var sourceSequences = catalogSequenceSourceStrings(item);
    var biologicalFeatures = (Array.isArray(item && item.biologicalFeatures)
      ? item.biologicalFeatures
      : []
    ).map(function (feature) {
      return expandCatalogBiologicalFeature(item, feature, sourceSequences);
    });
    var biologicalByKey = new Map();
    biologicalFeatures.forEach(function (feature) {
      var canonical = catalogCanonicalFeatureIdentity(feature);
      if (!canonical.valid || biologicalByKey.has(canonical.key)) {
        throw new Error('Duplicate or invalid catalog biological feature identity.');
      }
      biologicalByKey.set(canonical.key, feature);
    });
    var sourceIndexesByStableIdentity = new Map();
    biologicalFeatures.forEach(function (feature) {
      var canonical = catalogCanonicalFeatureIdentity(feature);
      var stableId = catalogStableFeatureId(feature);
      var sourceIndex = nonnegativeIntegerIdentity(feature, [
        'featureIndex', 'feature_index', 'sourceFeatureIndex', 'source_feature_index'
      ]);
      if (!canonical.valid || !stableId || !sourceIndex.valid) {
        throw new Error('Invalid catalog biological source identity.');
      }
      var stableKey = catalogFeatureKey(canonical.recordKey, stableId);
      if (!sourceIndexesByStableIdentity.has(stableKey)) {
        sourceIndexesByStableIdentity.set(stableKey, []);
      }
      sourceIndexesByStableIdentity.get(stableKey).push(sourceIndex.value);
    });
    sourceIndexesByStableIdentity.forEach(function (sourceIndexes) {
      if (
        sourceIndexes.length > 1
        && (
          sourceIndexes.some(function (sourceIndex) {
            return !Number.isInteger(sourceIndex);
          })
          || new Set(sourceIndexes).size !== sourceIndexes.length
        )
      ) {
        throw new Error(
          'Duplicate catalog stable source identities require unique source feature indexes.'
        );
      }
    });
    var renderedByKey = new Map();
    var renderedIds = new Set();
    var features = (Array.isArray(item && item.features) ? item.features : []).map(function (reference) {
      var canonical = catalogCanonicalFeatureIdentity(reference);
      var renderedIdentity = catalogRenderedFeatureIdentity(reference);
      if (!canonical.valid || !renderedIdentity.valid || !renderedIdentity.value) {
        throw new Error('Invalid catalog rendered feature identity.');
      }
      var key = canonical.key;
      var biological = biologicalByKey.get(key);
      var svgId = renderedIdentity.value;
      if (!biological || renderedByKey.has(key) || renderedIds.has(svgId)) {
        throw new Error('Duplicate or unresolved catalog rendered feature reference.');
      }
      if (!catalogSourceReferenceAgrees(item, reference, biological)) {
        throw new Error('Catalog rendered feature source identity does not agree.');
      }
      var expanded = Object.assign({}, biological, {
        svg_id: svgId,
        rendered_svg_id: svgId,
        renderedSvgId: svgId,
        rendered_feature_svg_id: svgId,
        recordKey: canonical.recordKey,
        record_key: canonical.recordKey,
        biologicalFeatureId: canonical.biologicalFeatureId,
        biological_feature_id: canonical.biologicalFeatureId
      });
      if (reference && reference.fillColor) expanded.fill_color = reference.fillColor;
      if (reference && (reference.displayLabel || reference.display_label)) {
        expanded.display_label = firstCatalogText(
          reference.displayLabel,
          reference.display_label
        );
      }
      renderedByKey.set(key, [expanded]);
      renderedIds.add(svgId);
      return expanded;
    });

    var catalogOrthogroups = Array.isArray(item && item.orthogroups)
      ? item.orthogroups
      : [];
    var catalogOrthogroupIds = new Set();
    var catalogOrthogroupEntries = catalogOrthogroups.map(function (group) {
      var identity = consistentTextIdentity(
        group,
        ['id', 'orthogroupId', 'orthogroup_id']
      );
      if (!identity.valid || !identity.value || catalogOrthogroupIds.has(identity.value)) {
        throw new Error('Invalid or duplicate catalog orthogroup identity.');
      }
      catalogOrthogroupIds.add(identity.value);
      return { group: group, id: identity.value };
    });
    var orthogroups = catalogOrthogroupEntries.map(function (entry) {
      var group = entry.group;
      var expandedGroup = Object.assign({}, group || {});
      var groupId = entry.id;
      expandedGroup.members = (Array.isArray(group && group.members) ? group.members : []).map(function (member) {
        var canonical = catalogCanonicalFeatureIdentity(member);
        if (!canonical.valid) {
          throw new Error('Invalid catalog orthogroup member identity.');
        }
        var key = canonical.key;
        var biological = biologicalByKey.get(key);
        if (!biological) {
          throw new Error('Unresolved catalog orthogroup member identity.');
        }
        var rendered = renderedByKey.get(key) || [];
        var stableId = catalogStableFeatureId(biological);
        if (!catalogSourceReferenceAgrees(item, member, biological)) {
          throw new Error('Catalog orthogroup member source identity does not agree.');
        }
        var memberRendered = catalogRenderedFeatureIdentity(member);
        var renderedId = rendered.length === 1
          ? String(rendered[0] && rendered[0].svg_id || '').trim()
          : '';
        if (
          !memberRendered.valid
          || (memberRendered.value && memberRendered.value !== renderedId)
        ) {
          throw new Error('Catalog orthogroup member rendered identity does not agree.');
        }
        var recordIndex = catalogRecordIndex(item, biological);
        var expandedMember = Object.assign({}, member || {}, {
          recordKey: canonical.recordKey,
          record_key: canonical.recordKey,
          biologicalFeatureId: canonical.biologicalFeatureId,
          biological_feature_id: canonical.biologicalFeatureId,
          stableFeatureSvgId: stableId,
          stable_feature_svg_id: stableId,
          featureSvgId: stableId,
          feature_svg_id: stableId,
          recordIndex: recordIndex,
          record_index: recordIndex,
          record_id: firstCatalogText(biological.record_id, biological.recordId),
          recordId: firstCatalogText(biological.record_id, biological.recordId),
          proteinId: firstCatalogText(
            biological.protein_id,
            biological.proteinId,
            catalogQualifier(biological, 'protein_id')
          ),
          sourceProteinId: firstCatalogText(
            biological.source_protein_id,
            biological.sourceProteinId,
            biological.protein_id,
            biological.proteinId
          ),
          displayProteinId: firstCatalogText(
            biological.display_protein_id,
            biological.displayProteinId,
            biological.protein_id,
            biological.proteinId,
            catalogQualifier(biological, 'protein_id')
          ),
          start: biological.start,
          end: biological.end,
          strand: biological.strand,
          gene: firstCatalogText(biological.gene, catalogQualifier(biological, 'gene')),
          locusTag: firstCatalogText(
            biological.locus_tag,
            biological.locusTag,
            catalogQualifier(biological, 'locus_tag')
          ),
          product: firstCatalogText(biological.product, catalogQualifier(biological, 'product')),
          note: firstCatalogText(biological.note, catalogQualifier(biological, 'note'))
        });
        if (renderedId) {
          expandedMember.renderedFeatureSvgId = renderedId;
          expandedMember.rendered_feature_svg_id = renderedId;
        }
        rendered.forEach(function (feature) {
          var existingIds = String(feature.orthogroup_id || '').split(';').filter(Boolean);
          if (groupId && existingIds.indexOf(groupId) < 0) existingIds.push(groupId);
          feature.orthogroup_id = existingIds.join(';');
          feature.orthogroupId = feature.orthogroup_id;
          feature.orthogroup_member_count =
            expandedGroup.member_count || expandedGroup.memberCount || expandedGroup.members.length;
          feature.orthogroup_record_coverage =
            expandedGroup.record_coverage_count || expandedGroup.recordCoverage || '';
          feature.orthogroup_representative = Boolean(expandedMember.representative);
          feature.orthogroup_member = expandedMember;
        });
        return expandedMember;
      });
      return expandedGroup;
    });

    var matches = (Array.isArray(item && item.comparisonMatches)
      ? item.comparisonMatches
      : []
    ).map(function (match) {
      var expanded = Object.assign({}, match || {});
      expanded._gbdraw_catalog_endpoint_contract = true;
      ['query', 'subject'].forEach(function (role) {
        var endpoints = catalogMatchEndpoints(
          item,
          match,
          role,
          biologicalByKey,
          renderedByKey
        );
        expanded['_gbdraw_' + role + '_endpoint_resolved'] = Boolean(endpoints.length);
        // Nucleotide HSPs name records, without claiming feature endpoints.
        expanded['_gbdraw_' + role + '_record_span'] = String(match.match_kind || 'pairwise') === 'pairwise'
          && !Object.keys(match).some(function (key) {
            return key.indexOf(role) === 0 && /feature|protein|locus/i.test(key);
          });
        if (!endpoints.length) {
          clearCatalogMatchEndpoint(
            expanded,
            role,
            String(expanded.match_kind || '') === 'homology'
              || expanded['_gbdraw_' + role + '_record_span'] === true
          );
          return;
        }
        var endpoint = endpoints[0];
        expanded[role + 'FeatureReferences'] = endpoints.map(function (current) {
          return {
            recordKey: current.recordKey,
            biologicalFeatureId: current.biologicalFeatureId
          };
        });
        if (endpoints.length === 1) {
          expanded[role + 'RecordKey'] = endpoint.recordKey;
          expanded[role + 'BiologicalFeatureId'] = endpoint.biologicalFeatureId;
        } else {
          delete expanded[role + 'RecordKey'];
          delete expanded[role + 'BiologicalFeatureId'];
        }
        expanded[role + '_feature_svg_id'] = endpoints.map(function (current) {
          return current.renderedId;
        }).join(';');
        expanded[role + '_stable_feature_svg_id'] = endpoints.map(function (current) {
          return current.stableId;
        }).join(';');
        if (expanded[role + '_record_id'] === undefined) {
          expanded[role + '_record_id'] = endpoint.recordId;
        }
        if (expanded[role + '_record_index'] === undefined) {
          expanded[role + '_record_index'] = endpoint.recordIndex;
        }
        var endpointFeatureIndexes = endpoints.map(function (current) {
          return current.featureIndex;
        });
        if (
          expanded[role + '_feature_index'] === undefined
          && endpointFeatureIndexes.every(Number.isInteger)
        ) {
          expanded[role + '_feature_index'] = endpointFeatureIndexes.join(';');
        }
        if (expanded[role + '_protein_id'] === undefined) {
          expanded[role + '_protein_id'] = endpoints.map(function (current) {
            return firstCatalogText(
              current.biological.protein_id,
              current.biological.proteinId,
              catalogQualifier(current.biological, 'protein_id')
            );
          }).filter(Boolean).join(';');
        }
        if (expanded[role + '_locus_id'] === undefined) {
          expanded[role + '_locus_id'] = endpoints.map(function (current) {
            return firstCatalogText(
              current.biological.locus_tag,
              current.biological.locusTag,
              catalogQualifier(current.biological, 'locus_tag')
            );
          }).filter(Boolean).join(';');
        }
        if (expanded[role + '_display_name'] === undefined) {
          expanded[role + '_display_name'] = endpoints.map(function (current) {
            return firstCatalogText(
              current.biological.product,
              catalogQualifier(current.biological, 'product'),
              current.biological.gene,
              catalogQualifier(current.biological, 'gene')
            );
          }).filter(Boolean).join(';');
        }
      });
      return expanded;
    });
    return {
      schema: 3,
      popup_mode: popupMode,
      features: features,
      biological_features: biologicalFeatures,
      orthogroups: orthogroups,
      matches: matches,
      annotations: Array.isArray(item && item.annotations) ? item.annotations : [],
      sequence_sources: Array.isArray(item && item.sequenceSources) ? item.sequenceSources : [],
      match_span_reads: item && item.matchSpanReads && typeof item.matchSpanReads === 'object'
        ? item.matchSpanReads
        : {}
    };
  }

  function decodeCatalogPayload(catalog) {
    var items = Array.isArray(catalog && catalog.items) ? catalog.items : [];
    var resultIndexText = metadata && metadata.getAttribute('data-result-index');
    var resultName = String(metadata && metadata.getAttribute('data-result-name') || '').trim();
    var resultIndexSupplied = String(resultIndexText || '').trim() !== '';
    var resultIndexIdentity = nonnegativeIntegerIdentity(
      { value: resultIndexText },
      ['value']
    );
    if (
      resultIndexSupplied
      && (!resultIndexIdentity.valid || !Number.isInteger(resultIndexIdentity.value))
    ) return {};
    var resultIndex = resultIndexIdentity.value;
    var itemMatches = items.filter(function (candidate) {
      if (!candidate) return false;
      if (resultIndexSupplied && candidate.resultIndex !== resultIndex) return false;
      if (resultName && String(candidate.resultName || '').trim() !== resultName) return false;
      return true;
    });
    var item = itemMatches.length === 1 ? itemMatches[0] : null;
    if (!item && items.length === 1 && !resultIndexSupplied && !resultName) {
      item = items[0];
    }
    var popupMode = metadata && metadata.getAttribute('data-popup-mode') === 'simple'
      ? 'simple'
      : 'rich';
    return item ? expandCatalogItem(item, popupMode) : {};
  }

  try {
    var metadataText = metadata ? metadata.textContent || '{}' : '{}';
    if (metadata && metadata.getAttribute('data-encoding') === 'gzip-base64') {
      if (typeof DecompressionStream !== 'function') {
        throw new Error('This browser cannot decompress the interactive SVG metadata.');
      }
      var encoded = metadataText.replace(/\\s+/g, '');
      var binary = atob(encoded);
      var compressed = new Uint8Array(binary.length);
      for (var byteIndex = 0; byteIndex < binary.length; byteIndex += 1) {
        compressed[byteIndex] = binary.charCodeAt(byteIndex);
      }
      var decompressed = new Blob([compressed])
        .stream()
        .pipeThrough(new DecompressionStream('gzip'));
      metadataText = await new Response(decompressed).text();
    }
    var catalog = JSON.parse(metadataText);
    // The file's feature catalog (schema 5 adds drawn selector values, which the popup does not read); the viewer
    // reads no other metadata, as every writer writes the catalog with this script.
    payload = catalog && (catalog.schema === 4 || catalog.schema === 5) && Array.isArray(catalog.items)
      ? decodeCatalogPayload(catalog)
      : {};
  } catch (error) {
    payload = {};
  }

  var features = Array.isArray(payload.features) ? payload.features : [];
  var biologicalFeatures = Array.isArray(payload.biological_features) ? payload.biological_features : [];
  var orthogroups = Array.isArray(payload.orthogroups) ? payload.orthogroups : [];
  var matches = Array.isArray(payload.matches) ? payload.matches : [];
  var annotations = Array.isArray(payload.annotations) ? payload.annotations : [];
  var sequenceSources = Array.isArray(payload.sequence_sources) ? payload.sequence_sources : [];
  // What each match span reads, by match ID (Python's embedded_match_span_reads): a place in sequenceSources, or why
  // the span cannot be read. The file holds no rule of its own for finding a span's record.
  var matchSpanReads = payload.match_span_reads && typeof payload.match_span_reads === 'object'
    ? payload.match_span_reads
    : {};
  var popupMode = (
    payload.popup_mode === 'simple'
    || metadata && metadata.getAttribute('data-popup-mode') === 'simple'
  ) ? 'simple' : 'rich';
  var searchFieldIds = {
    all: true,
    label: true,
    type: true,
    'record-id': true,
    location: true,
    strand: true,
    orthogroup: true,
    'qualifier-key': true,
    'qualifier-value': true,
    nucleotide: true,
    'amino-acid': true
  };
  var richSearchFields = {
    'qualifier-key': true,
    'qualifier-value': true,
    'nucleotide': true,
    'amino-acid': true
  };

  function isRichSearchField(field) {
    return Boolean(richSearchFields[String(field || '')]);
  }

  function normalizeSearchField(field) {
    var selected = String(field || 'all').trim() || 'all';
    if (!searchFieldIds[selected]) {
      return 'all';
    }
    if (popupMode === 'simple' && isRichSearchField(selected)) {
      return 'all';
    }
    return selected;
  }

  var featuresById = new Map();
  var ambiguousRenderedFeatureIds = new Set();
  features.forEach(function (feature) {
    var svgId = String(feature && feature.svg_id || '').trim();
    if (!svgId || ambiguousRenderedFeatureIds.has(svgId)) return;
    if (featuresById.has(svgId) && featuresById.get(svgId) !== feature) {
      featuresById.delete(svgId);
      ambiguousRenderedFeatureIds.add(svgId);
      return;
    }
    featuresById.set(svgId, feature);
  });
  function consistentTextIdentity(payload, keys) {
    var values = [];
    for (var index = 0; index < keys.length; index += 1) {
      var raw = payload && payload[keys[index]];
      var text = String(raw === null || raw === undefined ? '' : raw).trim();
      if (text && values.indexOf(text) < 0) values.push(text);
    }
    return { valid: values.length <= 1, value: values.length === 1 ? values[0] : '' };
  }

  function nonnegativeIntegerIdentity(payload, keys) {
    var values = [];
    for (var index = 0; index < keys.length; index += 1) {
      var raw = payload && payload[keys[index]];
      if (raw === null || raw === undefined || String(raw).trim() === '') continue;
      var text = String(raw).trim();
      if (!/^\\d+$/.test(text) || typeof raw === 'boolean') {
        return { valid: false, value: null };
      }
      var parsed = Number(text);
      if (!Number.isSafeInteger(parsed)) {
        return { valid: false, value: null };
      }
      if (values.indexOf(parsed) < 0) values.push(parsed);
    }
    return { valid: values.length <= 1, value: values.length === 1 ? values[0] : null };
  }

  function featureRecordIdentity(feature) {
    return nonnegativeIntegerIdentity(feature, [
      'record_idx', 'recordIndex', 'record_index', 'fileIdx', 'file_idx'
    ]);
  }

  function featureRecordIndex(feature) {
    var identity = featureRecordIdentity(feature);
    return identity.valid ? identity.value : null;
  }

  function biologicalFeatureStableSvgId(feature) {
    var stable = consistentTextIdentity(feature, [
      'stable_svg_id', 'stableSvgId', 'stableFeatureSvgId',
      'stable_feature_svg_id', 'stable_feature_id', 'stableFeatureId'
    ]);
    var legacy = consistentTextIdentity(feature, ['featureSvgId', 'feature_svg_id']);
    if (
      !stable.valid
      || !legacy.valid
      || (stable.value && legacy.value && stable.value !== legacy.value)
    ) return '';
    return stable.value || legacy.value || String(feature && feature.svg_id || '').trim();
  }

  function biologicalFeatureKey(recordIndex, stableSvgId) {
    return String(recordIndex) + ':' + String(stableSvgId || '').trim();
  }

  var biologicalFeaturesByRecordAndId = new Map();
  var biologicalFeaturesByCanonicalId = new Map();
  var biologicalFeaturesByRecordAndIndex = new Map();
  var ambiguousBiologicalRecordIds = new Set();
  var ambiguousBiologicalCanonicalIds = new Set();
  var ambiguousBiologicalRecordIndexes = new Set();
  function addBiologicalFeatureLookup(map, ambiguous, key, feature) {
    if (!key || ambiguous.has(key)) return;
    var existing = map.get(key);
    if (existing && existing !== feature) {
      map.delete(key);
      ambiguous.add(key);
      return;
    }
    map.set(key, feature);
  }
  biologicalFeatures.forEach(function (feature) {
    var recordIdentity = featureRecordIdentity(feature);
    var stable = consistentTextIdentity(feature, [
      'stable_svg_id', 'stableSvgId', 'stableFeatureSvgId',
      'stable_feature_svg_id', 'stable_feature_id', 'stableFeatureId'
    ]);
    var legacy = consistentTextIdentity(feature, ['featureSvgId', 'feature_svg_id']);
    var featureIndex = nonnegativeIntegerIdentity(feature, [
      'featureIndex', 'feature_index', 'sourceFeatureIndex', 'source_feature_index'
    ]);
    var recordKey = consistentTextIdentity(feature, ['recordKey', 'record_key']);
    var biologicalId = consistentTextIdentity(
      feature,
      ['biologicalFeatureId', 'biological_feature_id']
    );
    if (
      !stable.valid
      || !legacy.valid
      || (stable.value && legacy.value && stable.value !== legacy.value)
      || !featureIndex.valid
      || !recordKey.valid
      || !biologicalId.valid
      || Boolean(recordKey.value) !== Boolean(biologicalId.value)
    ) return;
    var ids = [stable.value, legacy.value].filter(function (id, index, values) {
      return id && values.indexOf(id) === index;
    });
    if (!ids.length && feature && feature.svg_id) ids.push(String(feature.svg_id).trim());
    var hasSourceIdentity = ids.length > 0 || Number.isInteger(featureIndex.value);
    if (
      !recordIdentity.valid
      || (hasSourceIdentity && !Number.isInteger(recordIdentity.value))
      || (!hasSourceIdentity && !recordKey.value)
    ) return;
    if (Number.isInteger(recordIdentity.value)) {
      var recordIndex = recordIdentity.value;
      ids.forEach(function (id) {
        addBiologicalFeatureLookup(
          biologicalFeaturesByRecordAndId,
          ambiguousBiologicalRecordIds,
          biologicalFeatureKey(recordIndex, id),
          feature
        );
      });
      if (Number.isInteger(featureIndex.value)) {
        addBiologicalFeatureLookup(
          biologicalFeaturesByRecordAndIndex,
          ambiguousBiologicalRecordIndexes,
          biologicalFeatureKey(recordIndex, featureIndex.value),
          feature
        );
      }
    }
    if (recordKey.value) {
      addBiologicalFeatureLookup(
        biologicalFeaturesByCanonicalId,
        ambiguousBiologicalCanonicalIds,
        catalogFeatureKey(recordKey.value, biologicalId.value),
        feature
      );
    }
  });
  var orthogroupsById = new Map();
  var ambiguousOrthogroupIds = new Set();
  orthogroups.forEach(function (group) {
    var identity = consistentTextIdentity(
      group,
      ['id', 'orthogroupId', 'orthogroup_id']
    );
    var id = identity.valid ? identity.value : '';
    if (!id || ambiguousOrthogroupIds.has(id)) return;
    if (orthogroupsById.has(id) && orthogroupsById.get(id) !== group) {
      orthogroupsById.delete(id);
      ambiguousOrthogroupIds.add(id);
      return;
    }
    orthogroupsById.set(id, group);
  });
  var matchesById = new Map();
  var ambiguousMatchIds = new Set();
  matches.forEach(function (match) {
    var identity = consistentTextIdentity(match, ['id', 'matchId', 'match_id']);
    var id = identity.valid ? identity.value : '';
    if (!id || ambiguousMatchIds.has(id)) return;
    if (matchesById.has(id)) {
      matchesById.delete(id);
      ambiguousMatchIds.add(id);
      return;
    }
    matchesById.set(id, match);
  });
  var annotationsByDomId = new Map();
  annotations.forEach(function (annotation) {
    var domId = String(annotation && (annotation.dom_id || annotation.domId) || '').trim();
    if (domId && !annotationsByDomId.has(domId)) {
      annotationsByDomId.set(domId, annotation);
    }
  });

  function getOrthogroupIds(value) {
    var seen = {};
    return String(value || '').split(';').map(function (entry) {
      return String(entry || '').trim();
    }).filter(function (entry) {
      if (!entry || seen[entry]) return false;
      seen[entry] = true;
      return true;
    });
  }

  var featureElementsById = new Map();
  Array.prototype.slice.call(svg.querySelectorAll(FEATURE_SELECTOR)).forEach(function (element) {
    var svgId = getElementFeatureId(element);
    if (!svgId || !featuresById.has(svgId)) return;
    if (!featureElementsById.has(svgId)) {
      featureElementsById.set(svgId, []);
    }
    featureElementsById.get(svgId).push(element);
  });

  var featureIdsByOrthogroupId = new Map();
  features.forEach(function (feature) {
    var svgId = String(feature && feature.svg_id || '').trim();
    if (!svgId) return;
    getOrthogroupIds(feature && feature.orthogroup_id).forEach(function (orthogroupId) {
      if (!featureIdsByOrthogroupId.has(orthogroupId)) {
        featureIdsByOrthogroupId.set(orthogroupId, new Set());
      }
      featureIdsByOrthogroupId.get(orthogroupId).add(svgId);
    });
  });

  var comparisonElementsByOrthogroupId = new Map();
  Array.prototype.slice.call(svg.querySelectorAll('[data-orthogroup-id]')).forEach(function (element) {
    if (element.matches && element.matches(FEATURE_SELECTOR)) return;
    getOrthogroupIds(element.getAttribute('data-orthogroup-id')).forEach(function (orthogroupId) {
      if (!comparisonElementsByOrthogroupId.has(orthogroupId)) {
        comparisonElementsByOrthogroupId.set(orthogroupId, []);
      }
      comparisonElementsByOrthogroupId.get(orthogroupId).push(element);
    });
    setClassToken(element, 'gbdraw-interactive-orthogroup-link', true);
  });

  var matchElementsById = new Map();
  var ambiguousMatchElementIds = new Set();
  var selectedMatchElements = [];
  var pendingMatchElement = null;
  var comparisonElementsByCollinearityBlockId = new Map();
  function validMatchFragments(elements) {
    var ids = new Set();
    var fragments = new Set();
    var signature = null;
    return elements.every(function (element) {
      var id = matchAttr(element, 'id');
      var fragment = matchAttr(element, 'data-gbdraw-match-fragment');
      var metadata = Array.prototype.slice.call(element.attributes).filter(function (attribute) {
        return attribute.name.indexOf('data-') === 0 && MATCH_FRAGMENT_OWN_ATTRIBUTES.indexOf(attribute.name) < 0;
      }).map(function (attribute) { return [attribute.name, attribute.value]; }).sort();
      var current = JSON.stringify(metadata);
      if (!id || ids.has(id) || !/^(0|[1-9][0-9]*)$/.test(fragment) || fragments.has(fragment)
        || ['data-qstart', 'data-qend', 'data-sstart', 'data-send', 'data-match-kind'].some(function (key) { return !matchAttr(element, key); })
        || (signature !== null && signature !== current)) return false;
      ids.add(id);
      fragments.add(fragment);
      signature = current;
      return true;
    }) && elements.every(function (_element, index) { return fragments.has(String(index)); });
  }
  Array.prototype.slice.call(svg.querySelectorAll(MATCH_SELECTOR)).forEach(function (element, index) {
    var matchId = getElementMatchId(element);
    if (matchId && !ambiguousMatchElementIds.has(matchId)) {
      if (matchElementsById.has(matchId)) {
        matchElementsById.get(matchId).push(element);
      } else {
        matchElementsById.set(matchId, [element]);
      }
    }
    var blockId = String(element.getAttribute('data-collinearity-block-id') || '').trim();
    if (blockId) {
      if (!comparisonElementsByCollinearityBlockId.has(blockId)) {
        comparisonElementsByCollinearityBlockId.set(blockId, []);
      }
      comparisonElementsByCollinearityBlockId.get(blockId).push(element);
    }
    setClassToken(element, 'gbdraw-interactive-pairwise-match', true);
    element.setAttribute('role', 'button');
    element.setAttribute('tabindex', '0');
    element.setAttribute('aria-label', 'Pairwise match ' + (index + 1));
  });
  matchElementsById.forEach(function (elements, id) {
    if ((elements.length > 1 || elements[0].hasAttribute('data-gbdraw-match-fragment')) && !validMatchFragments(elements)) {
      matchElementsById.delete(id);
      ambiguousMatchElementIds.add(id);
    }
  });

  function setClassToken(element, token, enabled) {
    if (!element) return;
    if (element.classList && element.classList.toggle) {
      element.classList.toggle(token, Boolean(enabled));
      return;
    }
    var existing = String(element.getAttribute('class') || '').trim();
    var tokens = existing ? existing.split(/\\s+/) : [];
    var nextTokens = tokens.filter(function (entry) {
      return entry && entry !== token;
    });
    if (enabled) nextTokens.push(token);
    element.setAttribute('class', nextTokens.join(' '));
  }

  featureElementsById.forEach(function (elements) {
    elements.forEach(function (element) {
      setClassToken(element, 'gbdraw-interactive-feature', true);
      setClassToken(element, 'gbdraw-interactive-feature--dimmed', false);
    });
  });

  function setFeatureHighlight(svgId, highlight) {
    var elements = featureElementsById.get(String(svgId || '')) || [];
    elements.forEach(function (element) {
      setClassToken(element, 'gbdraw-interactive-feature--hover', highlight);
    });
  }

  function getFeatureHoverKey(svgId) {
    var feature = featuresById.get(String(svgId || '').trim());
    var orthogroupId = String(feature && feature.orthogroup_id || '').trim();
    return orthogroupId ? 'orthogroup:' + orthogroupId : 'feature:' + String(svgId || '').trim();
  }

  function setOrthogroupHover(orthogroupId, highlight) {
    var id = String(orthogroupId || '').trim();
    if (!id) return;
    var featureIds = featureIdsByOrthogroupId.get(id) || new Set();
    featureIds.forEach(function (featureId) {
      setFeatureHighlight(featureId, highlight);
    });
    var comparisonElements = comparisonElementsByOrthogroupId.get(id) || [];
    comparisonElements.forEach(function (element) {
      setClassToken(element, 'gbdraw-interactive-orthogroup-link--hover', highlight);
    });
  }

  function setCollinearityBlockHover(blockId, highlight) {
    var id = String(blockId || '').trim();
    if (!id) return;
    var comparisonElements = comparisonElementsByCollinearityBlockId.get(id) || [];
    comparisonElements.forEach(function (element) {
      setClassToken(element, 'gbdraw-interactive-pairwise-match--hover', highlight);
    });
  }

  function setHoverHighlight(svgId, highlight) {
    var feature = featuresById.get(String(svgId || '').trim());
    var orthogroupId = String(feature && feature.orthogroup_id || '').trim();
    if (orthogroupId) {
      setOrthogroupHover(orthogroupId, highlight);
      return;
    }
    setFeatureHighlight(svgId, highlight);
  }

  function matchAttr(element, name) {
    return String(element && element.getAttribute && element.getAttribute(name) || '').trim();
  }

  function getElementMatchId(element) {
    var id = matchAttr(element, 'data-gbdraw-match-id');
    return id && !ambiguousMatchElementIds.has(id) ? id : '';
  }

  function getMatchHoverKey(element) {
    var blockId = matchAttr(element, 'data-collinearity-block-id');
    if (blockId) return 'collinearity:' + blockId;
    var orthogroupId = matchAttr(element, 'data-orthogroup-id');
    if (orthogroupId) return 'orthogroup:' + orthogroupId;
    return 'match:' + (getElementMatchId(element) || matchAttr(element, 'd'));
  }

  function setMatchHover(element, highlight) {
    if (!element) return;
    setClassToken(element, 'gbdraw-interactive-pairwise-match--hover', highlight);
    var blockId = matchAttr(element, 'data-collinearity-block-id');
    if (blockId) {
      setCollinearityBlockHover(blockId, highlight);
      return;
    }
    var orthogroupId = matchAttr(element, 'data-orthogroup-id');
    if (orthogroupId) {
      setOrthogroupHover(orthogroupId, highlight);
    }
  }

  function setSelectedMatch(matchId) {
    var nextId = String(matchId || '').trim();
    selectedMatchElements.forEach(function (element) {
      setClassToken(element, 'gbdraw-interactive-pairwise-match--selected', false);
    });
    selectedMatchElements = matchElementsById.get(nextId) || [];
    var selectedElement = selectedMatchElements[0];
    if (selectedElement) {
      var selectedMatchKind = matchAttr(selectedElement, 'data-match-kind').toLowerCase();
      var selectedOrthogroupIds = getOrthogroupIds(matchAttr(selectedElement, 'data-orthogroup-id'));
      var selectedIsOrthogroup = selectedMatchKind === 'orthogroup' || (
        !selectedMatchKind
        && !matchAttr(selectedElement, 'data-collinearity-block-id')
        && selectedOrthogroupIds.length === 1
      );
      if (selectedIsOrthogroup && selectedOrthogroupIds.length === 1) {
        selectedMatchElements = (comparisonElementsByOrthogroupId.get(selectedOrthogroupIds[0]) || [])
          .filter(function (element) {
            var elementMatchKind = matchAttr(element, 'data-match-kind').toLowerCase();
            return element.matches && element.matches(MATCH_SELECTOR)
              && !matchAttr(element, 'data-collinearity-block-id')
              && (elementMatchKind === 'orthogroup' || !elementMatchKind);
          });
      }
    }
    selectedMatchElements.forEach(function (element) {
      setClassToken(element, 'gbdraw-interactive-pairwise-match--selected', true);
    });
  }

  function clearPendingMatch() {
    if (!pendingMatchElement) return;
    (matchElementsById.get(getElementMatchId(pendingMatchElement)) || []).forEach(function (element) {
      setClassToken(element, 'gbdraw-interactive-pairwise-match--pending', false);
    });
    pendingMatchElement = null;
  }

  function setPendingMatch(element) {
    if (pendingMatchElement === element) return;
    clearPendingMatch();
    pendingMatchElement = element;
    (matchElementsById.get(getElementMatchId(element)) || []).forEach(function (fragment) {
      setClassToken(fragment, 'gbdraw-interactive-pairwise-match--pending', true);
    });
  }

  function clearActiveFeatureHover() {
    if (!activeHoverSvgId) return;
    setHoverHighlight(activeHoverSvgId, false);
    activeHoverSvgId = null;
    activeHoverKey = '';
  }

  function clearActiveMatchHover() {
    if (!activeHoverMatchId) return;
    var elements = matchElementsById.get(activeHoverMatchId) || [];
    elements.forEach(function (element) {
      setMatchHover(element, false);
    });
    activeHoverMatchId = '';
    activeHoverMatchKey = '';
  }

  function supportsStandaloneControls() {
    if (!document.createElementNS) return false;
    if (typeof window.SVGForeignObjectElement === 'undefined') return false;
    try {
      return document.createElementNS(SVG_NS, 'foreignObject') instanceof window.SVGForeignObjectElement;
    } catch (error) {
      return false;
    }
  }

  function normalizeSearchText(value) {
    return String(value == null ? '' : value).toLowerCase();
  }

  var NUCLEOTIDE_IUPAC = {
    A: 'A',
    C: 'C',
    G: 'G',
    T: 'TU',
    U: 'TU',
    R: 'AG',
    Y: 'CTU',
    S: 'GC',
    W: 'ATU',
    K: 'GTU',
    M: 'AC',
    B: 'CGTU',
    D: 'AGTU',
    H: 'ACTU',
    V: 'ACG',
    N: 'ACGTU',
    '-': '-'
  };
  var AMINO_ACID_IUPAC = {
    A: 'A',
    C: 'C',
    D: 'D',
    E: 'E',
    F: 'F',
    G: 'G',
    H: 'H',
    I: 'I',
    K: 'K',
    L: 'L',
    M: 'M',
    N: 'N',
    P: 'P',
    Q: 'Q',
    R: 'R',
    S: 'S',
    T: 'T',
    V: 'V',
    W: 'W',
    Y: 'Y',
    U: 'U',
    O: 'O',
    B: 'DN',
    Z: 'EQ',
    J: 'IL',
    X: 'ACDEFGHIKLMNPQRSTVWYUO',
    '*': '*',
    '-': '-'
  };

  function getIupacAlphabet(alphabet) {
    if (alphabet === 'nucleotide') return NUCLEOTIDE_IUPAC;
    if (alphabet === 'amino-acid') return AMINO_ACID_IUPAC;
    return null;
  }

  function uniqueCharacters(value) {
    var seen = {};
    var chars = [];
    String(value || '').split('').forEach(function (char) {
      if (!char || seen[char]) return;
      seen[char] = true;
      chars.push(char);
    });
    return chars;
  }

  function charSetsIntersect(left, right) {
    var rightSet = {};
    uniqueCharacters(right).forEach(function (char) {
      rightSet[char] = true;
    });
    return uniqueCharacters(left).some(function (char) {
      return Boolean(rightSet[char]);
    });
  }

  function escapeRegExpText(value) {
    return String(value).replace(/[.*+?^\${}()|[\\]\\\\]/g, '\\\\$&');
  }

  function escapeRegExpClassChar(value) {
    return String(value).replace(/[\\\\\\]\\[\\^-]/g, '\\\\$&');
  }

  function buildIupacQueryPattern(query, alphabet) {
    var map = getIupacAlphabet(alphabet);
    var normalized = String(query || '').replace(/\\s+/g, '').toUpperCase();
    if (!map || !normalized) return null;
    var targetChars = Object.keys(map);
    var parts = [];
    normalized.split('').forEach(function (queryChar) {
      var querySet = map[queryChar] || queryChar;
      var matchingTargets = targetChars.filter(function (targetChar) {
        return charSetsIntersect(querySet, map[targetChar] || targetChar);
      });
      if (!matchingTargets.length) {
        parts.push(escapeRegExpText(queryChar));
      } else if (matchingTargets.length === 1) {
        parts.push(escapeRegExpText(matchingTargets[0]));
      } else {
        parts.push('[' + matchingTargets.map(escapeRegExpClassChar).join('') + ']');
      }
    });
    return parts.join('');
  }

  function appendSearchValues(values, value) {
    if (Array.isArray(value)) {
      value.forEach(function (entry) {
        appendSearchValues(values, entry);
      });
      return;
    }
    if (value === null || value === undefined) return;
    var text = String(value).trim();
    if (text) values.push(text);
  }

  function appendSearchItems(items, label, value, options) {
    if (Array.isArray(value)) {
      value.forEach(function (entry) {
        appendSearchItems(items, label, entry, options);
      });
      return;
    }
    if (value === null || value === undefined) return;
    var text = String(value).trim();
    if (text && !isInternalProteinDisplayId(text)) {
    items.push({
      label: label,
      value: text,
      normalizedValue: options && options.alphabet ? '' : normalizeSearchText(text),
      alphabet: options && options.alphabet ? String(options.alphabet) : ''
    });
    }
  }

  function getFeatureQualifiers(feature) {
    return feature && feature.qualifiers && typeof feature.qualifiers === 'object' && !Array.isArray(feature.qualifiers)
      ? feature.qualifiers
      : {};
  }

  function featureAminoAcidSequence(feature) {
    var direct = String(feature && (feature.amino_acid_sequence || feature.aminoAcidSequence) || '').trim();
    if (direct) return direct;
    var qualifiers = getFeatureQualifiers(feature);
    var values = [];
    appendSearchValues(values, qualifiers.translation);
    return values.filter(function (value) { return String(value || '').trim(); })[0] || '';
  }

  function getQualifierSearchItems(feature, qualifierKey) {
    var target = normalizeSearchText(qualifierKey).trim();
    var qualifiers = getFeatureQualifiers(feature);
    var items = [];
    Object.keys(qualifiers).sort().forEach(function (key) {
      if (target && normalizeSearchText(key) !== target) return;
      appendSearchItems(items, 'Qualifier ' + key, qualifiers[key]);
    });
    return items;
  }

  function firstQualifierValue(feature, key) {
    var qualifiers = getFeatureQualifiers(feature);
    var values = [];
    appendSearchValues(values, qualifiers[key]);
    for (var i = 0; i < values.length; i += 1) {
      if (String(values[i] || '').trim()) return values[i];
    }
    return '';
  }

  function getFeatureLabelCandidates(feature) {
    return [
      feature && feature.display_label,
      feature && feature.displayLabel,
      feature && feature.label,
      feature && feature.gene,
      feature && feature.locus_tag,
      feature && feature.locusTag,
      feature && feature.product,
      firstQualifierValue(feature, 'gene'),
      firstQualifierValue(feature, 'locus_tag'),
      firstQualifierValue(feature, 'product'),
      feature && feature.search_labels,
      feature && feature.searchLabels,
      feature && feature.svg_id
    ];
  }

  function getLabelSearchItems(feature) {
    var items = [];
    var seen = {};
    getFeatureLabelCandidates(feature).forEach(function (value) {
      var values = [];
      appendSearchValues(values, value);
      values.forEach(function (entry) {
        var key = normalizeSearchText(entry);
        if (!key || seen[key]) return;
        seen[key] = true;
        appendSearchItems(items, key === normalizeSearchText(feature && feature.svg_id) ? 'SVG ID' : 'Label', entry);
      });
    });
    return items;
  }

  function getOrthogroupById(orthogroupId) {
    var id = String(orthogroupId || '').trim();
    if (!id) return null;
    return orthogroupsById.get(id) || null;
  }

  function getFeatureOrthogroup(feature) {
    var identity = consistentTextIdentity(feature, ['orthogroup_id', 'orthogroupId']);
    return identity.valid ? getOrthogroupById(identity.value) : null;
  }

  function getFeatureOrthogroupMember(feature, group) {
    var members = group && Array.isArray(group.members) ? group.members : [];
    var targetBiological = biologicalFeatureForMember(feature);
    if (!targetBiological) return null;
    var matches = members.filter(function (member) {
      var biological = biologicalFeatureForMember(member);
      return biological && biological === targetBiological;
    });
    return matches.length === 1 ? matches[0] : null;
  }

  function firstDisplayText() {
    for (var i = 0; i < arguments.length; i += 1) {
      var value = arguments[i];
      if (Array.isArray(value)) {
        var nested = firstDisplayText.apply(null, value);
        if (nested) return nested;
        continue;
      }
      var text = String(value == null ? '' : value).trim();
      if (text) return text;
    }
    return '';
  }

  function isInternalProteinDisplayId(value) {
    var text = String(value == null ? '' : value).trim();
    return Boolean(
      /^h_[a-z2-7]{26}$/i.test(text) ||
      /^f_[0-9a-f]{64}$/i.test(text) ||
      /^p_r_/.test(text) ||
      /@[^|]+\\|.+~f_[0-9a-f]{64}$/i.test(text) ||
      /^(?:gbd_r\\d+_(?:cds\\d+|unit\\d+)|p_.+_\\d+_\\d+_-?\\d+_[0-9a-f]{12}(?:_\\d+)?)$/i.test(text)
    );
  }

  function firstNonInternalDisplayText() {
    for (var i = 0; i < arguments.length; i += 1) {
      var value = arguments[i];
      if (Array.isArray(value)) {
        var nested = firstNonInternalDisplayText.apply(null, value);
        if (nested) return nested;
        continue;
      }
      var text = String(value == null ? '' : value).trim();
      if (text && !isInternalProteinDisplayId(text)) return text;
    }
    return '';
  }

  function containsInternalProteinDisplayId(value) {
    return String(value == null ? '' : value)
      .split(/[\\s;,]+/)
      .some(function (token) {
        return isInternalProteinDisplayId(String(token || '').replace(/^>+/, ''));
      });
  }

  function safeDelimitedDisplayIds(value) {
    return String(value == null ? '' : value)
      .split(';')
      .map(function (entry) { return String(entry || '').trim(); })
      .filter(function (entry) { return entry && !isInternalProteinDisplayId(entry); })
      .join('; ');
  }

  function qualifierDisplayValue(feature, key) {
    var normalizedKey = String(key || '').trim().toLowerCase();
    var qualifiers = getFeatureQualifiers(feature);
    if (!normalizedKey) return '';
    if (Object.prototype.hasOwnProperty.call(qualifiers, normalizedKey)) {
      return firstNonInternalDisplayText(normalizeArray(qualifiers[normalizedKey]));
    }
    var keys = Object.keys(qualifiers);
    for (var i = 0; i < keys.length; i += 1) {
      if (String(keys[i]).toLowerCase() === normalizedKey) {
        return firstNonInternalDisplayText(normalizeArray(qualifiers[keys[i]]));
      }
    }
    return '';
  }

  function displayProteinId(feature, member, fallback) {
    return firstNonInternalDisplayText(
      feature && feature.displayProteinId,
      feature && feature.display_protein_id,
      member && member.displayProteinId,
      member && member.display_protein_id,
      feature && feature.sourceProteinId,
      feature && feature.source_protein_id,
      member && member.sourceProteinId,
      member && member.source_protein_id,
      qualifierDisplayValue(feature, 'protein_id'),
      feature && feature.locusTag,
      feature && feature.locus_tag,
      qualifierDisplayValue(feature, 'locus_tag'),
      member && member.locusTag,
      member && member.locus_tag,
      feature && feature.geneId,
      feature && feature.gene_id,
      qualifierDisplayValue(feature, 'gene_id'),
      member && member.geneId,
      member && member.gene_id,
      feature && feature.oldLocusTag,
      feature && feature.old_locus_tag,
      qualifierDisplayValue(feature, 'old_locus_tag'),
      member && member.oldLocusTag,
      member && member.old_locus_tag,
      feature && feature.ID,
      qualifierDisplayValue(feature, 'ID'),
      feature && feature.Name,
      qualifierDisplayValue(feature, 'Name'),
      feature && feature.Parent,
      qualifierDisplayValue(feature, 'Parent'),
      feature && feature.gene,
      qualifierDisplayValue(feature, 'gene'),
      member && member.gene,
      member && member.label,
      feature && feature.proteinId,
      feature && feature.protein_id,
      member && member.proteinId,
      member && member.protein_id,
      fallback
    );
  }

  // The app popup title (getFeatureCaption in services/feature-utils.js) of a
  // catalog feature, whose product, gene, locus_tag and note (first 50
  // characters) the app reads from its qualifiers.
  // tests/web/feature-search-scope.test.mjs binds the two rules.
  function featureCaption(feature) {
    var caption = firstNonInternalDisplayText(
      feature && feature.label,
      feature && feature.display_label,
      feature && feature.displayLabel,
      feature && feature.product,
      qualifierDisplayValue(feature, 'product'),
      feature && feature.gene,
      qualifierDisplayValue(feature, 'gene'),
      feature && feature.locus_tag,
      qualifierDisplayValue(feature, 'locus_tag'),
      feature && feature.note,
      Array.from(qualifierDisplayValue(feature, 'note')).slice(0, 50).join('')
    );
    return caption || String(feature && feature.type) + ' at ' + rangeText(feature);
  }

  // The Protein ID of the Details tab: a protein ID only, never the gene or
  // locus tag that displayProteinId falls back to (resolveFeatureProteinId in
  // services/feature-utils.js).
  function featureProteinId(feature, member) {
    return firstNonInternalDisplayText(
      feature && feature.displayProteinId,
      feature && feature.display_protein_id,
      member && member.displayProteinId,
      member && member.display_protein_id,
      feature && feature.sourceProteinId,
      feature && feature.source_protein_id,
      member && member.sourceProteinId,
      member && member.source_protein_id,
      qualifierDisplayValue(feature, 'protein_id'),
      feature && feature.proteinId,
      feature && feature.protein_id,
      member && member.proteinId,
      member && member.protein_id
    );
  }

  function internalProteinId(feature, member) {
    return String(
      feature && feature.protein_id ||
      feature && feature.proteinId ||
      member && member.proteinId ||
      member && member.protein_id ||
      ''
    ).trim();
  }

  function getOrthogroupSearchItems(feature) {
    var orthogroupId = String(feature && (feature.orthogroup_id || feature.orthogroupId) || '').trim();
    var group = getFeatureOrthogroup(feature);
    var member = getFeatureOrthogroupMember(feature, group);
    var proteinId = displayProteinId(feature, member);
    var internalId = internalProteinId(feature, member);
    var items = [];
    appendSearchItems(items, 'Similarity group ID', orthogroupId);
    appendSearchItems(items, 'Similarity group name', group && (group.display_name || group.displayName || group.name));
    appendSearchItems(items, 'Similarity group description', group && group.description);
    appendSearchItems(items, 'Protein ID', proteinId);
    if (
      internalId &&
      internalId !== proteinId &&
      !isInternalProteinDisplayId(internalId)
    ) {
      appendSearchItems(items, 'Internal protein ID', internalId);
    }
    appendSearchItems(items, 'Similarity-group member', member && member.label);
    appendSearchItems(items, 'Similarity-group member gene', member && member.gene);
    appendSearchItems(items, 'Similarity-group member product', member && member.product);
    appendSearchItems(items, 'Similarity-group member note', member && member.note);
    appendSearchItems(items, 'Similarity-group member protein ID', displayProteinId(null, member));
    return items;
  }

  function featureSearchItems(feature, field, qualifierKey) {
    var items = [];
    var selectedField = normalizeSearchField(field);
    var qualifiers = getFeatureQualifiers(feature);
    if (selectedField === 'label') {
      return getLabelSearchItems(feature);
    }
    if (selectedField === 'type') {
      appendSearchItems(items, 'Feature type', feature && feature.type);
      return items;
    }
    if (selectedField === 'record-id') {
      appendSearchItems(items, 'Record ID', feature && feature.record_id);
      appendSearchItems(items, 'Record ID', feature && feature.recordId);
      appendSearchItems(items, 'Record ID', feature && feature.displayRecordId);
      return items;
    }
    if (selectedField === 'location') {
      appendSearchItems(items, 'Location', locationText(feature));
      return items;
    }
    if (selectedField === 'strand') {
      appendSearchItems(items, 'Strand', feature && feature.strand);
      return items;
    }
    if (selectedField === 'orthogroup') {
      return getOrthogroupSearchItems(feature);
    }
    if (selectedField === 'qualifier-key') {
      appendSearchItems(items, 'Qualifier key', Object.keys(qualifiers));
      return items;
    }
    if (selectedField === 'qualifier-value') {
      return getQualifierSearchItems(feature, qualifierKey);
    }
    if (selectedField === 'nucleotide') {
      appendSearchItems(items, 'Nucleotide sequence', feature && (feature.nucleotide_sequence || feature.nucleotideSequence), { alphabet: 'nucleotide' });
      return items;
    }
    if (selectedField === 'amino-acid') {
      appendSearchItems(items, 'Amino acid sequence', featureAminoAcidSequence(feature), { alphabet: 'amino-acid' });
      return items;
    }

    Array.prototype.push.apply(items, getLabelSearchItems(feature));
    appendSearchItems(items, 'Record ID', feature && feature.record_id);
    appendSearchItems(items, 'Record ID', feature && feature.recordId);
    appendSearchItems(items, 'Record ID', feature && feature.displayRecordId);
    appendSearchItems(items, 'Feature type', feature && feature.type);
    appendSearchItems(items, 'Location', locationText(feature));
    appendSearchItems(items, 'Strand', feature && feature.strand);
    Array.prototype.push.apply(items, getOrthogroupSearchItems(feature));
    if (popupMode !== 'simple') {
      appendSearchItems(items, 'Qualifier key', Object.keys(qualifiers));
      Object.keys(qualifiers).sort().forEach(function (key) {
        if (key.toLowerCase() !== 'translation') appendSearchItems(items, 'Qualifier ' + key, qualifiers[key]);
      });
    }
    return items;
  }

  function compileSearchMatcher(query, useRegex) {
    var trimmedQuery = String(query || '').trim();
    if (!trimmedQuery) {
      return { active: false, error: '', test: function () { return false; } };
    }
    if (useRegex) {
      try {
        var regex = new RegExp(trimmedQuery, 'i');
        return {
          active: true,
          error: '',
          match: function (value) {
            regex.lastIndex = 0;
            var match = String(value == null ? '' : value).match(regex);
            return match ? String(match[0] || '') : '';
          },
          matchPrepared: function (item) {
            regex.lastIndex = 0;
            var match = String(item && item.value || '').match(regex);
            return match ? String(match[0] || '') : '';
          },
          test: function (values) {
            return values.some(function (value) {
              regex.lastIndex = 0;
              return regex.test(String(value == null ? '' : value));
            });
          }
        };
      } catch (error) {
        return { active: true, error: 'Invalid JavaScript regular expression. Turn off Regular expression to return to word search.', test: function () { return false; } };
      }
    }
    var needle = normalizeSearchText(trimmedQuery);
    var sequenceMatchers = {};
    var getSequenceRegex = function (alphabet) {
      if (!getIupacAlphabet(alphabet)) return null;
      if (!Object.prototype.hasOwnProperty.call(sequenceMatchers, alphabet)) {
        var pattern = buildIupacQueryPattern(trimmedQuery, alphabet);
        sequenceMatchers[alphabet] = pattern ? new RegExp(pattern, 'i') : null;
      }
      return sequenceMatchers[alphabet];
    };
    return {
      active: true,
      error: '',
      match: function (value, alphabet) {
        var text = String(value == null ? '' : value);
        var sequenceRegex = getSequenceRegex(alphabet);
        if (sequenceRegex) {
          sequenceRegex.lastIndex = 0;
          var sequenceMatch = text.match(sequenceRegex);
          return sequenceMatch ? String(sequenceMatch[0] || '') : '';
        }
        var index = normalizeSearchText(text).indexOf(needle);
        return index === -1 ? '' : text.slice(index, index + trimmedQuery.length);
      },
      matchPrepared: function (item) {
        var text = String(item && item.value || '');
        var sequenceRegex = getSequenceRegex(item && item.alphabet);
        if (sequenceRegex) {
          sequenceRegex.lastIndex = 0;
          var sequenceMatch = text.match(sequenceRegex);
          return sequenceMatch ? String(sequenceMatch[0] || '') : '';
        }
        var index = String(item && item.normalizedValue || '').indexOf(needle);
        return index === -1 ? '' : text.slice(index, index + trimmedQuery.length);
      },
      test: function (values) {
        return values.some(function (value) {
          return normalizeSearchText(value).indexOf(needle) !== -1;
        });
      }
    };
  }

  function buildPreparedSearchIndex() {
    var index = {
      featureOrder: [],
      byId: new Map(),
      qualifierFeatureIdsByKey: new Map()
    };
    features.forEach(function (feature) {
      var svgId = String(feature && feature.svg_id || '').trim();
      if (!svgId || index.byId.has(svgId)) return;
      var qualifiers = getFeatureQualifiers(feature);
      var qualifierValuesByKey = new Map();
      Object.keys(qualifiers).sort().forEach(function (key) {
        var normalizedKey = normalizeSearchText(key).trim();
        if (!normalizedKey) return;
        var items = [];
        appendSearchItems(items, 'Qualifier ' + key, qualifiers[key]);
        qualifierValuesByKey.set(normalizedKey, items);
        if (!index.qualifierFeatureIdsByKey.has(normalizedKey)) {
          index.qualifierFeatureIdsByKey.set(normalizedKey, []);
        }
        index.qualifierFeatureIdsByKey.get(normalizedKey).push(svgId);
      });
      var itemsByField = new Map();
      ['all', 'label', 'type', 'record-id', 'location', 'strand', 'orthogroup', 'qualifier-key', 'qualifier-value', 'nucleotide', 'amino-acid']
        .forEach(function (field) {
          itemsByField.set(field, featureSearchItems(feature, field, ''));
        });
      index.featureOrder.push(svgId);
      index.byId.set(svgId, {
        itemsByField: itemsByField,
        qualifierValuesByKey: qualifierValuesByKey
      });
    });
    return index;
  }

  function preparedFeatureSearchMatches(document, matcher, field, qualifierKey) {
    if (!document || !matcher || !matcher.active || matcher.error) return [];
    var normalizedQualifierKey = normalizeSearchText(qualifierKey).trim();
    var items = field === 'qualifier-value' && normalizedQualifierKey
      ? document.qualifierValuesByKey.get(normalizedQualifierKey) || []
      : document.itemsByField.get(field) || [];
    var details = [];
    items.forEach(function (item) {
      var matchedText = matcher.matchPrepared
        ? matcher.matchPrepared(item)
        : matcher.match(item.value, item.alphabet);
      if (!matchedText) return;
      details.push({ label: item.label, value: String(item.value), match: matchedText });
    });
    return details;
  }

  preparedSearchIndex = buildPreparedSearchIndex();

  function collapseWhitespace(value) {
    return String(value == null ? '' : value).replace(/\\s+/g, ' ').trim();
  }

  function searchMatchSnippet(value, matchText) {
    var text = collapseWhitespace(value);
    var match = collapseWhitespace(matchText);
    if (!text) return '';
    if (!match) return text.length > 80 ? text.slice(0, 77) + '...' : text;
    var lowerText = text.toLowerCase();
    var index = lowerText.indexOf(match.toLowerCase());
    if (index === -1) return text.length > 80 ? text.slice(0, 77) + '...' : text;
    var start = Math.max(0, index - 24);
    var end = Math.min(text.length, index + match.length + 24);
    return (start > 0 ? '...' : '') + text.slice(start, end) + (end < text.length ? '...' : '');
  }

  function formatSearchMatchDetail(detail) {
    if (!detail) return '';
    var label = collapseWhitespace(detail.label);
    var snippet = searchMatchSnippet(detail.value, detail.match);
    if (!label && !snippet) return '';
    if (!snippet) return label;
    return label ? label + ': ' + snippet : snippet;
  }

  function formatSearchMatchLine(feature, details) {
    var detailText = details && details.length ? formatSearchMatchDetail(details[0]) : '';
    if (!detailText) return '';
    var recordId = String(feature && feature.record_id || '');
    return (recordId ? 'Record ' + recordId + ' · ' : '') + 'Matched ' + detailText;
  }

  function syncSearchControls() {
    if (!searchControls) return;
    var root = searchControls.querySelector('.gfs');
    var queryInput = searchControls.querySelector('[data-search-query]');
    var fieldSelect = searchControls.querySelector('[data-search-field]');
    var qualifierInput = searchControls.querySelector('[data-search-qualifier]');
    var regexInput = searchControls.querySelector('[data-search-regex]');
    var countText = searchControls.querySelector('[data-search-count]');
    var matchDetailText = searchControls.querySelector('[data-search-match-detail]');
    var prevButton = searchControls.querySelector('[data-search-prev]');
    var nextButton = searchControls.querySelector('[data-search-next]');
    var openButton = searchControls.querySelector('[data-search-open]');
    var clearButton = searchControls.querySelector('[data-search-clear]');
    searchState.field = normalizeSearchField(searchState.field);
    pendingSearchState.field = normalizeSearchField(pendingSearchState.field);
    if (queryInput && queryInput.value !== pendingSearchState.query) queryInput.value = pendingSearchState.query;
    if (fieldSelect && fieldSelect.value !== pendingSearchState.field) fieldSelect.value = pendingSearchState.field;
    if (qualifierInput && qualifierInput.value !== pendingSearchState.qualifierKey) qualifierInput.value = pendingSearchState.qualifierKey;
    if (regexInput) regexInput.checked = Boolean(pendingSearchState.useRegex);
    if (qualifierInput) {
      qualifierInput.disabled = popupMode === 'simple' || pendingSearchState.field !== 'qualifier-value';
      qualifierInput.style.display = popupMode === 'simple' ? 'none' : '';
    }
    var hasMatches = searchState.matches.length > 0;
    if (prevButton) prevButton.disabled = !hasMatches;
    if (nextButton) nextButton.disabled = !hasMatches;
    if (openButton) openButton.disabled = !hasMatches;
    if (clearButton) {
      clearButton.disabled = !pendingSearchState.query &&
        !pendingSearchState.qualifierKey &&
        pendingSearchState.field === 'all' &&
        !pendingSearchState.useRegex &&
        !searchState.query &&
        !searchState.qualifierKey &&
        !searchState.error &&
        !searchState.matches.length;
    }
    setClassToken(root, 'is-invalid', Boolean(searchState.error));
    if (countText) {
      if (searchState.error) {
        countText.textContent = searchState.error;
      } else if (!String(searchState.query || '').trim()) {
        countText.textContent = '0 / ' + String(featuresById.size) + ' features';
      } else {
        var current = searchState.activeIndex >= 0 ? searchState.activeIndex + 1 : 0;
        countText.textContent = String(current) + ' / ' + String(searchState.matches.length) + ' features';
      }
    }
    if (matchDetailText) {
      var activeId = searchState.activeIndex >= 0 ? searchState.matches[searchState.activeIndex] : '';
      var details = activeId ? searchState.matchDetails[activeId] || [] : [];
      var lineText = formatSearchMatchLine(activeId ? featuresById.get(activeId) : null, details);
      matchDetailText.textContent = lineText;
      matchDetailText.setAttribute('title', lineText);
    }
  }

  function setSearchFeatureClass(svgId, token, enabled) {
    var elements = featureElementsById.get(String(svgId || '')) || [];
    elements.forEach(function (element) {
      setClassToken(element, token, enabled);
    });
  }

  function applyActiveSearchMatch(previousActiveId, nextActiveId) {
    var previousId = String(previousActiveId || '').trim();
    var nextId = String(nextActiveId || '').trim();
    if (previousId === nextId) return;
    if (previousId) {
      setSearchFeatureClass(previousId, 'gbdraw-interactive-feature--active-match', false);
    }
    if (nextId && appliedSearchDomState.matchedIds.has(nextId)) {
      setSearchFeatureClass(nextId, 'gbdraw-interactive-feature--active-match', true);
      appliedSearchDomState.activeId = nextId;
    } else {
      appliedSearchDomState.activeId = '';
    }
  }

  function cancelSearchResultFrames() {
    if (appliedSearchDomState.firstFrame != null) cancelAnimationFrame(appliedSearchDomState.firstFrame);
    if (appliedSearchDomState.secondFrame != null) cancelAnimationFrame(appliedSearchDomState.secondFrame);
    appliedSearchDomState.firstFrame = null;
    appliedSearchDomState.secondFrame = null;
  }

  function applySearchResultSet(nextMatches, nextActiveId, queryActive) {
    var nextMatchedIds = new Set(queryActive ? nextMatches : []);
    appliedSearchDomState.matchedIds.forEach(function (svgId) {
      if (!nextMatchedIds.has(svgId)) {
        setSearchFeatureClass(svgId, 'gbdraw-interactive-feature--match', false);
      }
    });
    nextMatchedIds.forEach(function (svgId) {
      if (!appliedSearchDomState.matchedIds.has(svgId)) {
        setSearchFeatureClass(svgId, 'gbdraw-interactive-feature--match', true);
      }
    });
    var previousActiveId = appliedSearchDomState.activeId;
    appliedSearchDomState.matchedIds = nextMatchedIds;
    appliedSearchDomState.queryActive = Boolean(queryActive);
    setClassToken(svg, 'gbdraw-feature-search-active', Boolean(queryActive));
    applyActiveSearchMatch(previousActiveId, nextActiveId);
  }

  function applySearchResults() {
    var queryActive = Boolean(String(searchState.query || '').trim()) && !searchState.error;
    cancelSearchResultFrames();
    var generation = ++appliedSearchDomState.updateGeneration;
    setClassToken(svg, 'gbdraw-feature-search-updating', true);
    syncSearchControls();
    appliedSearchDomState.firstFrame = requestAnimationFrame(function () {
      if (generation !== appliedSearchDomState.updateGeneration) return;
      appliedSearchDomState.firstFrame = null;
      var currentActiveId = searchState.activeIndex >= 0 ? searchState.matches[searchState.activeIndex] : '';
      applySearchResultSet(searchState.matches, currentActiveId, queryActive);
      appliedSearchDomState.secondFrame = requestAnimationFrame(function () {
        if (generation !== appliedSearchDomState.updateGeneration) return;
        appliedSearchDomState.secondFrame = null;
        setClassToken(svg, 'gbdraw-feature-search-updating', false);
      });
    });
  }

  function setSearchState(nextState) {
    nextState = nextState || {};
    var previousActiveId = searchState.activeIndex >= 0 ? searchState.matches[searchState.activeIndex] : '';
    searchState.query = Object.prototype.hasOwnProperty.call(nextState, 'query') ? String(nextState.query || '') : searchState.query;
    searchState.field = Object.prototype.hasOwnProperty.call(nextState, 'field')
      ? normalizeSearchField(nextState.field)
      : normalizeSearchField(searchState.field);
    searchState.qualifierKey = Object.prototype.hasOwnProperty.call(nextState, 'qualifierKey') ? String(nextState.qualifierKey || '') : searchState.qualifierKey;
    searchState.useRegex = Object.prototype.hasOwnProperty.call(nextState, 'useRegex') ? Boolean(nextState.useRegex) : searchState.useRegex;
    pendingSearchState.query = searchState.query;
    pendingSearchState.field = normalizeSearchField(searchState.field);
    pendingSearchState.qualifierKey = searchState.qualifierKey;
    pendingSearchState.useRegex = Boolean(searchState.useRegex);

    var matcher = compileSearchMatcher(searchState.query, searchState.useRegex);
    searchState.error = matcher.error;
    if (!matcher.active || matcher.error) {
      searchState.matches = [];
      searchState.matchDetails = {};
      searchState.activeIndex = -1;
      applySearchResults();
      return;
    }

    if (!preparedSearchIndex) preparedSearchIndex = buildPreparedSearchIndex();
    var nextMatchDetails = {};
    var candidateIds = preparedSearchIndex.featureOrder;
    var normalizedQualifierKey = normalizeSearchText(searchState.qualifierKey).trim();
    if (searchState.field === 'qualifier-value' && normalizedQualifierKey) {
      candidateIds = preparedSearchIndex.qualifierFeatureIdsByKey.get(normalizedQualifierKey) || [];
    }
    searchState.matches = candidateIds.filter(function (svgId) {
      if (!svgId || !featureElementsById.has(svgId)) return false;
      var details = preparedFeatureSearchMatches(
        preparedSearchIndex.byId.get(svgId), matcher, searchState.field, searchState.qualifierKey
      );
      if (!details.length) return false;
      nextMatchDetails[svgId] = details;
      return true;
    });
    searchState.matchDetails = nextMatchDetails;

    if (!searchState.matches.length) {
      searchState.activeIndex = -1;
    } else if (previousActiveId && searchState.matches.indexOf(previousActiveId) !== -1) {
      searchState.activeIndex = searchState.matches.indexOf(previousActiveId);
    } else {
      searchState.activeIndex = 0;
    }
    applySearchResults();
  }

  function clearAppliedSearchResults() {
    var hadAppliedSearch = Boolean(String(searchState.query || '').trim()) ||
      Boolean(searchState.qualifierKey) ||
      Boolean(searchState.error) ||
      searchState.matches.length > 0;
    searchState.query = '';
    searchState.field = 'all';
    searchState.qualifierKey = '';
    searchState.useRegex = false;
    searchState.matches = [];
    searchState.matchDetails = {};
    searchState.activeIndex = -1;
    searchState.error = '';
    if (hadAppliedSearch) {
      applySearchResults();
    } else {
      syncSearchControls();
    }
  }

  function setPendingSearchState(nextState) {
    nextState = nextState || {};
    pendingSearchState.query = Object.prototype.hasOwnProperty.call(nextState, 'query') ? String(nextState.query || '') : pendingSearchState.query;
    pendingSearchState.field = Object.prototype.hasOwnProperty.call(nextState, 'field')
      ? normalizeSearchField(nextState.field)
      : normalizeSearchField(pendingSearchState.field);
    pendingSearchState.qualifierKey = Object.prototype.hasOwnProperty.call(nextState, 'qualifierKey') ? String(nextState.qualifierKey || '') : pendingSearchState.qualifierKey;
    pendingSearchState.useRegex = Object.prototype.hasOwnProperty.call(nextState, 'useRegex') ? Boolean(nextState.useRegex) : pendingSearchState.useRegex;
    clearAppliedSearchResults();
  }

  function clearSearch() {
    pendingSearchState.query = '';
    pendingSearchState.field = 'all';
    pendingSearchState.qualifierKey = '';
    pendingSearchState.useRegex = false;
    searchState.query = '';
    searchState.field = 'all';
    searchState.qualifierKey = '';
    searchState.useRegex = false;
    searchState.matches = [];
    searchState.matchDetails = {};
    searchState.activeIndex = -1;
    searchState.error = '';
    applySearchResults();
  }

  function getFeatureBounds(svgId) {
    var elements = featureElementsById.get(String(svgId || '')) || [];
    var minX = Infinity;
    var minY = Infinity;
    var maxX = -Infinity;
    var maxY = -Infinity;

    function addPoint(point) {
      if (!point || !Number.isFinite(point.x) || !Number.isFinite(point.y)) return;
      minX = Math.min(minX, point.x);
      minY = Math.min(minY, point.y);
      maxX = Math.max(maxX, point.x);
      maxY = Math.max(maxY, point.y);
    }

    elements.forEach(function (element) {
      var rect = typeof element.getBoundingClientRect === 'function' ? element.getBoundingClientRect() : null;
      if (rect && Number.isFinite(rect.left) && Number.isFinite(rect.right) && rect.right > rect.left && rect.bottom > rect.top) {
        addPoint(clientPoint(rect.left, rect.top));
        addPoint(clientPoint(rect.right, rect.top));
        addPoint(clientPoint(rect.right, rect.bottom));
        addPoint(clientPoint(rect.left, rect.bottom));
        return;
      }
      if (typeof element.getBBox !== 'function') return;
      try {
        var bbox = element.getBBox();
        addPoint({ x: bbox.x, y: bbox.y });
        addPoint({ x: bbox.x + bbox.width, y: bbox.y + bbox.height });
      } catch (error) {
        // Ignore elements that cannot report a box in this viewer.
      }
    });

    if (!Number.isFinite(minX) || !Number.isFinite(minY) || maxX <= minX || maxY <= minY) {
      return null;
    }
    return { x: minX, y: minY, width: maxX - minX, height: maxY - minY };
  }

  function centerFeatureInView(svgId) {
    var bounds = getFeatureBounds(svgId);
    if (!bounds) return;
    var view = getViewRect();
    var targetWidth = Math.min(view.width, Math.max(bounds.width * 6, originalViewRect.width / 8));
    var targetHeight = Math.min(view.height, Math.max(bounds.height * 6, originalViewRect.height / 8));
    targetWidth = Math.max(targetWidth, bounds.width * 1.4);
    targetHeight = Math.max(targetHeight, bounds.height * 1.4);
    var targetRect = fitRectToAspect({
      x: bounds.x + bounds.width / 2 - targetWidth / 2,
      y: bounds.y + bounds.height / 2 - targetHeight / 2,
      width: targetWidth,
      height: targetHeight
    }, homeViewRect.width / homeViewRect.height);
    setSvgViewRect(targetRect);
  }

  function setActiveMatch(index, options) {
    if (!searchState.matches.length) {
      var previousActiveId = appliedSearchDomState.activeId;
      searchState.activeIndex = -1;
      applyActiveSearchMatch(previousActiveId, '');
      syncSearchControls();
      return;
    }
    var count = searchState.matches.length;
    var nextIndex = ((Number(index) || 0) % count + count) % count;
    var previousActiveId = appliedSearchDomState.activeId;
    searchState.activeIndex = nextIndex;
    applyActiveSearchMatch(previousActiveId, searchState.matches[nextIndex]);
    syncSearchControls();
    if (options && options.center) {
      centerFeatureInView(searchState.matches[nextIndex]);
    }
    if (options && options.openPopup && popup) {
      openActiveMatchPopup({ center: false });
    }
  }

  function openActiveMatchPopup(options) {
    if (!searchState.matches.length) return;
    if (searchState.activeIndex < 0) {
      setActiveMatch(0, { center: true });
    }
    var svgId = searchState.matches[searchState.activeIndex];
    var feature = featuresById.get(String(svgId || ''));
    if (!feature) return;
    if (!options || options.center !== false) {
      centerFeatureInView(svgId);
    }
    openPopup(feature, null);
  }

  function createXhtmlNode(tagName, attrs) {
    var node = document.createElementNS(XHTML_NS, tagName);
    Object.keys(attrs || {}).forEach(function (key) {
      if (key === 'text') {
        node.textContent = attrs[key];
      } else if (key === 'className') {
        node.setAttribute('class', attrs[key]);
      } else {
        node.setAttribute(key, attrs[key]);
      }
    });
    return node;
  }

  function applySearchControlsMode() {
    if (!searchControls) return;
    searchControls.setAttribute(
      'height',
      String(searchControlsExpanded
        ? SEARCH_CONTROLS_EXPANDED_HEIGHT + (popupMode === 'simple' ? 0 : SEARCH_CONTROLS_QUALIFIER_ROW_HEIGHT)
        : SEARCH_CONTROLS_COMPACT_HEIGHT)
    );
    var root = searchControls.querySelector('.gfs');
    if (root) setClassToken(root, 'is-collapsed', !searchControlsExpanded);
    updateViewerOverlays();
  }

  function setSearchControlsExpanded(expanded, options) {
    var nextExpanded = Boolean(expanded);
    if (searchControlsExpanded === nextExpanded && searchControls) return;
    searchControlsExpanded = nextExpanded;
    applySearchControlsMode();
    if (nextExpanded && options && typeof options.focus === 'function') {
      window.setTimeout(options.focus, 0);
    }
  }

  function updateSearchControlsPosition() {
    if (!searchControls) return;
    var visibleView = getVisibleViewRect();
    var view = getViewRect();
    var screenScale = getScreenScale();
    var fallbackSize = getSvgClientSize();
    var unit = Math.max(
      1 / Math.max(screenScale.x, 0.001),
      1 / Math.max(screenScale.y, 0.001),
      view.width / fallbackSize.width,
      view.height / fallbackSize.height
    );
    var margin = 12 * unit;
    // The expanded bar narrows to the visible width less both margins.
    var controlWidth = searchControlsExpanded
      ? Math.max(
        SEARCH_CONTROLS_COMPACT_WIDTH,
        Math.min(SEARCH_CONTROLS_EXPANDED_WIDTH, visibleView.width / unit - 24)
      )
      : SEARCH_CONTROLS_COMPACT_WIDTH;
    searchControls.setAttribute('width', formatSvgNumber(controlWidth));
    var homeX = Math.max(
      visibleView.x + margin,
      visibleView.x + visibleView.width - (controlWidth * unit) - margin
    );
    var homeY = visibleView.y + margin;
    // However far it is dragged, the bar keeps a part the size of the closed bar inside the visible view.
    var width = controlWidth * unit;
    var height = (Number(searchControls.getAttribute('height')) || SEARCH_CONTROLS_COMPACT_HEIGHT) * unit;
    var keepX = Math.min(width, SEARCH_CONTROLS_COMPACT_WIDTH * unit);
    var keepY = Math.min(height, SEARCH_CONTROLS_COMPACT_HEIGHT * unit);
    var x = clampValue(
      homeX + (searchControlsOffsetCss.x * unit),
      visibleView.x + keepX - width,
      visibleView.x + visibleView.width - keepX
    );
    var y = clampValue(
      homeY + (searchControlsOffsetCss.y * unit),
      visibleView.y + keepY - height,
      visibleView.y + visibleView.height - keepY
    );
    var placeSearch = function () {
      searchControls.setAttribute(
        'transform',
        'translate(' + formatSvgNumber(x) + ', ' + formatSvgNumber(y) + ') scale(' + formatSvgNumber(unit) + ')'
      );
    };
    placeSearch();
    // Search keeps clear of the zoom controls, laid out just before it (OV-5004): where the two would meet, at any
    // window width or drag place, it starts one margin below them.
    var searchBox = getOverlayBounds(searchControls);
    var controlsBox = getOverlayBounds(viewportControls);
    if (searchBox && controlsBox && getOverlapArea(searchBox, controlsBox) > 0) {
      y += controlsBox.y + controlsBox.height + margin - searchBox.y;
      placeSearch();
    }
    searchControlsShownOffsetCss = { x: (x - homeX) / unit, y: (y - homeY) / unit };
  }

  function stopSearchControlsDrag() {
    if (!activeSearchControlsDrag) return;
    document.removeEventListener('mousemove', activeSearchControlsDrag.onMove, true);
    document.removeEventListener('mouseup', activeSearchControlsDrag.onEnd, true);
    window.removeEventListener('mouseup', activeSearchControlsDrag.onEnd, true);
    window.removeEventListener('blur', activeSearchControlsDrag.onEnd);
    if (activeSearchControlsDrag.root && activeSearchControlsDrag.root.classList) {
      activeSearchControlsDrag.root.classList.remove('is-dragging');
    }
    activeSearchControlsDrag = null;
  }

  function startSearchControlsDrag(event, root) {
    if (event.button !== 0) return;
    stopSearchControlsDrag();
    var startClientX = Number(event.clientX) || 0;
    var startClientY = Number(event.clientY) || 0;
    // A drag moves the bar from where it is shown, which the placement may have moved below the zoom controls or
    // back inside the view.
    var startOffsetX = searchControlsShownOffsetCss.x;
    var startOffsetY = searchControlsShownOffsetCss.y;
    var onMove = function (moveEvent) {
      searchControlsOffsetCss.x = startOffsetX + ((Number(moveEvent.clientX) || 0) - startClientX);
      searchControlsOffsetCss.y = startOffsetY + ((Number(moveEvent.clientY) || 0) - startClientY);
      updateViewerOverlays();
      moveEvent.preventDefault();
    };
    var onEnd = function () {
      stopSearchControlsDrag();
    };
    activeSearchControlsDrag = {
      root: root,
      onMove: onMove,
      onEnd: onEnd
    };
    if (root && root.classList) root.classList.add('is-dragging');
    document.addEventListener('mousemove', onMove, true);
    document.addEventListener('mouseup', onEnd, true);
    window.addEventListener('mouseup', onEnd, true);
    window.addEventListener('blur', onEnd);
    event.preventDefault();
    event.stopPropagation();
  }

  function setupSearchControls() {
    var existing = svg.querySelector('#' + SEARCH_CONTROLS_ID);
    if (existing && existing.parentNode) {
      existing.parentNode.removeChild(existing);
    }
    if (!supportsStandaloneControls()) return;

    searchControls = document.createElementNS(SVG_NS, 'foreignObject');
    searchControls.setAttribute('id', SEARCH_CONTROLS_ID);
    searchControls.setAttribute('class', 'gbdraw-feature-search-controls');
    searchControls.setAttribute('data-popup-mode', popupMode);
    searchControls.setAttribute('width', String(SEARCH_CONTROLS_COMPACT_WIDTH));
    searchControls.setAttribute('height', String(SEARCH_CONTROLS_COMPACT_HEIGHT));

    var root = createXhtmlNode('div', {
      xmlns: XHTML_NS,
      className: 'gfs is-collapsed'
    });
    var compactRow = createXhtmlNode('div', { className: 'gfs-compact' });
    var compactButton = createXhtmlNode('button', {
      type: 'button',
      className: 'gfs-compact-button',
      title: 'Search features',
      'aria-label': 'Expand feature search',
      text: 'Search'
    });
    var body = createXhtmlNode('div', { className: 'gfs-body' });
    var firstRow = createXhtmlNode('div', { className: 'gfs-row' });
    var qualifierRow = createXhtmlNode('div', { className: 'gfs-row' });
    var secondRow = createXhtmlNode('div', { className: 'gfs-row' });
    var queryInput = createXhtmlNode('input', {
      className: 'gfs-input gfs-query',
      type: 'search',
      placeholder: 'Search features',
      'aria-label': 'Search features',
      'data-search-query': 'true'
    });
    var fieldSelect = createXhtmlNode('select', {
      className: 'gfs-select',
      'aria-label': 'Field to search',
      'data-search-field': 'true'
    });
    var searchFieldOptions = [
      ['all', 'All'],
      ['label', 'Label'],
      ['type', 'Feature type'],
      ['record-id', 'Record ID'],
      ['location', 'Location'],
      ['strand', 'Strand'],
      ['orthogroup', 'Similarity group'],
      ['qualifier-key', 'Qualifier key'],
      ['qualifier-value', 'Qualifier value'],
      ['nucleotide', 'Nucleotide'],
      ['amino-acid', 'Amino acid']
    ];
    if (popupMode === 'simple') {
      searchFieldOptions = searchFieldOptions.filter(function (entry) {
        return !isRichSearchField(entry[0]);
      });
    }
    searchFieldOptions.forEach(function (entry) {
      var option = createXhtmlNode('option', { value: entry[0], text: entry[1] });
      fieldSelect.appendChild(option);
    });
    var searchButton = createXhtmlNode('button', {
      type: 'button',
      className: 'gfs-button gfs-button--search',
      title: 'Search features',
      'aria-label': 'Search features',
      'data-search-apply': 'true',
      text: 'Search'
    });
    var collapseButton = createXhtmlNode('button', {
      type: 'button',
      className: 'gfs-button gfs-button--collapse',
      title: 'Collapse search',
      'aria-label': 'Collapse feature search',
      text: 'x'
    });
    var qualifierInput = createXhtmlNode('input', {
      className: 'gfs-input gfs-qualifier',
      type: 'text',
      placeholder: 'Qualifier key',
      'aria-label': 'Qualifier key for qualifier value search',
      'data-search-qualifier': 'true'
    });
    var regexLabel = createXhtmlNode('label', { className: 'gfs-toggle', title: 'Search with a JavaScript regular expression; upper and lower case match alike.' });
    var regexInput = createXhtmlNode('input', {
      type: 'checkbox',
      'data-search-regex': 'true'
    });
    regexLabel.appendChild(regexInput);
    regexLabel.appendChild(document.createTextNode('Regular expression'));
    var prevButton = createXhtmlNode('button', {
      type: 'button',
      className: 'gfs-button',
      title: 'Previous match',
      'aria-label': 'Previous match',
      'data-search-prev': 'true',
      text: '<'
    });
    var nextButton = createXhtmlNode('button', {
      type: 'button',
      className: 'gfs-button',
      title: 'Next match',
      'aria-label': 'Next match',
      'data-search-next': 'true',
      text: '>'
    });
    var openButton = createXhtmlNode('button', {
      type: 'button',
      className: 'gfs-button gfs-button--open',
      title: 'Open active feature',
      'aria-label': 'Open active feature',
      'data-search-open': 'true',
      text: 'Open'
    });
    var clearButton = createXhtmlNode('button', {
      type: 'button',
      className: 'gfs-button gfs-button--clear',
      title: 'Clear search',
      'aria-label': 'Clear search',
      'data-search-clear': 'true',
      text: 'Clear'
    });
    var countText = createXhtmlNode('span', {
      className: 'gfs-count',
      'data-search-count': 'true',
      text: '0 / ' + String(featuresById.size) + ' features'
    });
    var matchDetailText = createXhtmlNode('div', {
      className: 'gfs-match-detail',
      'data-search-match-detail': 'true'
    });

    firstRow.appendChild(queryInput);
    firstRow.appendChild(fieldSelect);
    firstRow.appendChild(searchButton);
    firstRow.appendChild(collapseButton);
    qualifierRow.appendChild(qualifierInput);
    secondRow.appendChild(regexLabel);
    secondRow.appendChild(prevButton);
    secondRow.appendChild(nextButton);
    secondRow.appendChild(openButton);
    secondRow.appendChild(clearButton);
    secondRow.appendChild(countText);
    compactRow.appendChild(compactButton);
    body.appendChild(firstRow);
    if (popupMode !== 'simple') {
      body.appendChild(qualifierRow);
    }
    body.appendChild(secondRow);
    body.appendChild(matchDetailText);
    root.appendChild(compactRow);
    root.appendChild(body);
    searchControls.appendChild(root);

    root.addEventListener('mousedown', function (event) {
      var target = event.target && event.target.closest
        ? event.target.closest('input, textarea, select, button, label, a')
        : null;
      if (target && root.contains(target)) return;
      startSearchControlsDrag(event, root);
    });
    compactButton.addEventListener('click', function (event) {
      setSearchControlsExpanded(true, { focus: function () { queryInput.focus(); } });
      event.preventDefault();
      event.stopPropagation();
    });
    collapseButton.addEventListener('click', function (event) {
      setSearchControlsExpanded(false);
      event.preventDefault();
      event.stopPropagation();
    });

    ['mousedown', 'mouseup', 'click', 'dblclick', 'keydown', 'keyup', 'keypress', 'wheel', 'touchstart', 'touchmove'].forEach(function (eventName) {
      root.addEventListener(eventName, function (event) {
        event.stopPropagation();
      }, { passive: eventName === 'touchstart' || eventName === 'touchmove' });
    });
    queryInput.addEventListener('input', function () {
      setPendingSearchState({ query: queryInput.value });
    });
    fieldSelect.addEventListener('change', function () {
      setPendingSearchState({ field: fieldSelect.value });
    });
    qualifierInput.addEventListener('input', function () {
      setPendingSearchState({ qualifierKey: qualifierInput.value });
    });
    regexInput.addEventListener('change', function () {
      setPendingSearchState({ useRegex: regexInput.checked });
    });
    function applyPendingSearch() {
      setSearchState({
        query: pendingSearchState.query,
        field: pendingSearchState.field,
        qualifierKey: pendingSearchState.qualifierKey,
        useRegex: pendingSearchState.useRegex
      });
    }
    searchButton.addEventListener('click', function () {
      applyPendingSearch();
      queryInput.focus();
    });
    prevButton.addEventListener('click', function () {
      setActiveMatch(searchState.activeIndex - 1, { center: true, openPopup: Boolean(popup) });
    });
    nextButton.addEventListener('click', function () {
      setActiveMatch(searchState.activeIndex + 1, { center: true, openPopup: Boolean(popup) });
    });
    openButton.addEventListener('click', function () {
      openActiveMatchPopup();
    });
    clearButton.addEventListener('click', function () {
      clearSearch();
      queryInput.focus();
    });
    root.addEventListener('keydown', function (event) {
      if (event.key === 'Escape') {
        if (searchState.query || searchState.qualifierKey || searchState.error || searchState.matches.length) {
          clearSearch();
          queryInput.focus();
        } else {
          setSearchControlsExpanded(false);
        }
        event.preventDefault();
      } else if (event.key === 'Enter' && !(event.target && event.target.closest && event.target.closest('button'))) {
        // Enter searches; with the search applied, Enter opens the active match.
        // A focused button keeps its own Enter.
        if (searchState.matches.length) {
          openActiveMatchPopup();
        } else {
          applyPendingSearch();
        }
        event.preventDefault();
      }
    });

    svg.appendChild(searchControls);
    syncStandaloneOverlayOrder();
    syncSearchControls();
    applySearchControlsMode();
  }

  function closestSearchControls(target) {
    return Boolean(searchControls && target && searchControls.contains(target));
  }

  function formatSvgNumber(value) {
    var numeric = Number(value);
    if (!Number.isFinite(numeric)) return '0';
    return String(Math.round(numeric * 1000) / 1000);
  }

  function copyViewRect(rect) {
    return {
      x: Number(rect && rect.x) || 0,
      y: Number(rect && rect.y) || 0,
      width: Math.max(1, Number(rect && rect.width) || 1),
      height: Math.max(1, Number(rect && rect.height) || 1)
    };
  }

  function getViewRect() {
    var viewBox = svg.viewBox && svg.viewBox.baseVal;
    if (viewBox && viewBox.width && viewBox.height) {
      return { x: viewBox.x, y: viewBox.y, width: viewBox.width, height: viewBox.height };
    }
    var width = parseFloat(svg.getAttribute('width')) || 900;
    var height = parseFloat(svg.getAttribute('height')) || 650;
    return { x: 0, y: 0, width: width, height: height };
  }

  function parseViewBoxRect(value) {
    var parts = String(value || '').trim().split(/[\\s,]+/).map(function (part) {
      return Number(part);
    });
    if (parts.length < 4 || parts.some(function (part) { return !Number.isFinite(part); })) {
      return null;
    }
    if (parts[2] <= 0 || parts[3] <= 0) return null;
    return { x: parts[0], y: parts[1], width: parts[2], height: parts[3] };
  }

  function parseOriginalViewRectFromSvg() {
    return parseViewBoxRect(svg.getAttribute('data-gbdraw-original-viewbox')) ||
      parseViewBoxRect(svg.getAttribute('viewBox')) ||
      copyViewRect(getViewRect());
  }

  function getViewportAspect() {
    var doc = document.documentElement || {};
    var width = window.innerWidth || doc.clientWidth || 0;
    var height = window.innerHeight || doc.clientHeight || 0;
    if (!Number.isFinite(width) || !Number.isFinite(height) || width <= 0 || height <= 0) {
      return 0;
    }
    return width / height;
  }

  function fitRectToAspect(rect, targetAspect) {
    var source = copyViewRect(rect);
    var sourceAspect = source.width / source.height;
    if (!Number.isFinite(targetAspect) || targetAspect <= 0 || !Number.isFinite(sourceAspect) || sourceAspect <= 0) {
      return source;
    }
    if (targetAspect > sourceAspect) {
      var width = source.height * targetAspect;
      return {
        x: source.x + source.width / 2 - width / 2,
        y: source.y,
        width: width,
        height: source.height
      };
    }
    var height = source.width / targetAspect;
    return {
      x: source.x,
      y: source.y + source.height / 2 - height / 2,
      width: source.width,
      height: height
    };
  }

  function rectsNearlyEqual(a, b) {
    return Math.abs(a.x - b.x) < 0.5 &&
      Math.abs(a.y - b.y) < 0.5 &&
      Math.abs(a.width - b.width) < 0.5 &&
      Math.abs(a.height - b.height) < 0.5;
  }

  var originalViewRect = parseOriginalViewRectFromSvg();
  var homeViewRect = fitRectToAspect(originalViewRect, getViewportAspect());

  function isElementHidden(element) {
    if (!element) return true;
    if (String(element.getAttribute('display') || '').trim().toLowerCase() === 'none') return true;
    if (element.style && String(element.style.display || '').trim().toLowerCase() === 'none') return true;
    if (typeof window.getComputedStyle === 'function') {
      try {
        var style = window.getComputedStyle(element);
        if (style && (style.display === 'none' || style.visibility === 'hidden')) return true;
      } catch (error) {
        // Ignore style lookup failures and let getBBox decide renderability.
      }
    }
    return false;
  }

  function getElementBBox(element) {
    if (!element || typeof element.getBBox !== 'function') return null;
    try {
      var bbox = element.getBBox();
      if (!bbox || !Number.isFinite(bbox.x) || !Number.isFinite(bbox.y)) return null;
      if (!Number.isFinite(bbox.width) || !Number.isFinite(bbox.height)) return null;
      if (bbox.width <= 0 || bbox.height <= 0) return null;
      return {
        x: bbox.x,
        y: bbox.y,
        width: bbox.width,
        height: bbox.height
      };
    } catch (error) {
      return null;
    }
  }

  function getElementBoundsInSvg(element, bbox) {
    if (!element || !bbox) return null;
    var point = typeof svg.createSVGPoint === 'function' ? svg.createSVGPoint() : null;
    var elementMatrix = typeof element.getScreenCTM === 'function' ? element.getScreenCTM() : null;
    var svgMatrix = typeof svg.getScreenCTM === 'function' ? svg.getScreenCTM() : null;
    if (!point || !elementMatrix || !svgMatrix) {
      return { x: bbox.x, y: bbox.y, width: bbox.width, height: bbox.height };
    }
    var svgInverse = null;
    try {
      svgInverse = svgMatrix.inverse();
    } catch (error) {
      return { x: bbox.x, y: bbox.y, width: bbox.width, height: bbox.height };
    }

    function convert(x, y) {
      point.x = x;
      point.y = y;
      var screenPoint = point.matrixTransform(elementMatrix);
      return screenPoint.matrixTransform(svgInverse);
    }

    var points = [
      convert(bbox.x, bbox.y),
      convert(bbox.x + bbox.width, bbox.y),
      convert(bbox.x + bbox.width, bbox.y + bbox.height),
      convert(bbox.x, bbox.y + bbox.height)
    ].filter(function (entry) {
      return entry && Number.isFinite(entry.x) && Number.isFinite(entry.y);
    });
    if (points.length !== 4) return null;
    var minX = Math.min.apply(null, points.map(function (entry) { return entry.x; }));
    var maxX = Math.max.apply(null, points.map(function (entry) { return entry.x; }));
    var minY = Math.min.apply(null, points.map(function (entry) { return entry.y; }));
    var maxY = Math.max.apply(null, points.map(function (entry) { return entry.y; }));
    if (maxX <= minX || maxY <= minY) return null;
    return { x: minX, y: minY, width: maxX - minX, height: maxY - minY };
  }

  function inferStickyLegendAlignment(center, start, size, low, high) {
    if (!Number.isFinite(size) || size <= 0) return 'center';
    var ratio = (center - start) / size;
    if (ratio < low) return 'left';
    if (ratio > high) return 'right';
    return 'center';
  }

  function inferStickyLegendVerticalAlignment(center, start, size, low, high) {
    if (!Number.isFinite(size) || size <= 0) return 'center';
    var ratio = (center - start) / size;
    if (ratio < low) return 'top';
    if (ratio > high) return 'bottom';
    return 'center';
  }

  function getStickyLegendFallbackMargin() {
    var shortSide = Math.min(Number(homeViewRect.width) || 0, Number(homeViewRect.height) || 0);
    return Math.max(8, Math.min(18, shortSide * 0.018 || 12));
  }

  function updateStickyLegendHomeMetrics() {
    if (!stickyLegendState) return;
    var bounds = stickyLegendState.initialBounds;
    var centerX = bounds.x + bounds.width / 2;
    var centerY = bounds.y + bounds.height / 2;
    var fallbackMargin = getStickyLegendFallbackMargin();
    var alignmentView = originalViewRect || homeViewRect;
    stickyLegendState.anchorX = inferStickyLegendAlignment(
      centerX,
      alignmentView.x,
      alignmentView.width,
      1 / 3,
      2 / 3
    );
    stickyLegendState.anchorY = inferStickyLegendVerticalAlignment(
      centerY,
      alignmentView.y,
      alignmentView.height,
      1 / 3,
      2 / 3
    );
    stickyLegendState.centerOffsetX = centerX - (homeViewRect.x + homeViewRect.width / 2);
    stickyLegendState.centerOffsetY = centerY - (homeViewRect.y + homeViewRect.height / 2);
    stickyLegendState.baseMargin = fallbackMargin;
    stickyLegendState.margins = {
      left: fallbackMargin,
      right: fallbackMargin,
      top: fallbackMargin,
      bottom: fallbackMargin
    };
  }

  function getStickyLegendScale(view) {
    var scale = Number(view && view.width) / Number(homeViewRect.width);
    if (!Number.isFinite(scale) || scale <= 0) {
      scale = Number(view && view.height) / Number(homeViewRect.height);
    }
    if (!Number.isFinite(scale) || scale <= 0) return 1;
    return Math.max(scale, 0.000001);
  }

  function getStickyLegendMargin(axis, scale) {
    if (!stickyLegendState) return 0;
    var margins = stickyLegendState.margins || {};
    var margin = Number(margins[axis]);
    var base = Number(stickyLegendState.baseMargin) || 8;
    return Math.max(base, Number.isFinite(margin) ? margin : base) * scale;
  }

  // The places the legend may take along one axis of the visible view: inside its margins, or centred when it does not
  // fit between them.
  function getStickyLegendRange(viewStart, viewSize, itemSize, margin) {
    if (itemSize + margin * 2 > viewSize) {
      var centred = viewStart + (viewSize - itemSize) / 2;
      return { min: centred, max: centred };
    }
    return { min: viewStart + margin, max: viewStart + viewSize - itemSize - margin };
  }

  function getOverlapArea(a, b) {
    var width = Math.min(a.x + a.width, b.x + b.width) - Math.max(a.x, b.x);
    var height = Math.min(a.y + a.height, b.y + b.height) - Math.max(a.y, b.y);
    return width > 0 && height > 0 ? width * height : 0;
  }

  // The boxes, in the figure's units, of the controls the viewer pins over the figure: the zoom controls and Search,
  // where they are now.
  function getPinnedControlBounds() {
    return [viewportControls, searchControls].map(getOverlayBounds).filter(Boolean);
  }

  // The box, in the figure's units, of one overlay the viewer has placed, or null when it is not in the figure.
  function getOverlayBounds(element) {
    return element && element.parentNode ? getElementBoundsInSvg(element, getElementBBox(element)) : null;
  }

  // The legend keeps clear of the pinned controls by moving along y only (OV-5002). Its candidate places are its own,
  // just below and just above each control, and both ends of its range; the one that covers the least control area
  // wins, and of those the nearest to its own place. A legend that covers no control stays where it is. Returns the
  // place along y and the control area the legend covers there.
  function getStickyLegendYClearOfControls(box, range, gap) {
    var controls = getPinnedControlBounds();
    var candidates = [box.y, range.min, range.max];
    controls.forEach(function (rect) {
      candidates.push(rect.y + rect.height + gap, rect.y - gap - box.height);
    });
    var best = null;
    candidates.forEach(function (candidate) {
      var y = clampValue(candidate, range.min, range.max);
      var placed = { x: box.x, y: y, width: box.width, height: box.height };
      var covered = controls.reduce(function (sum, rect) { return sum + getOverlapArea(rect, placed); }, 0);
      var shift = Math.abs(y - box.y);
      if (!best || covered < best.covered || (covered === best.covered && shift < best.shift)) {
        best = { y: y, covered: covered, shift: shift };
      }
    });
    return best;
  }

  // The fit factor of a legend that has no place along y where it is whole and clear of the pinned controls (OV-5005):
  // the tallest part of the visible view in the legend's column that no control covers, less the legend's margin at
  // both ends, over the legend's height. In a view with no such part the legend keeps its size.
  function getStickyLegendFit(place, visibleView) {
    var top = visibleView.y;
    var room = 0;
    getPinnedControlBounds().filter(function (rect) {
      return rect.x < place.x + place.width && place.x < rect.x + rect.width;
    }).sort(function (a, b) { return a.y - b.y; }).concat({ y: visibleView.y + visibleView.height, height: 0 })
      .forEach(function (rect) {
        room = Math.max(room, rect.y - top - place.margin * 2);
        top = Math.max(top, rect.y + rect.height);
      });
    return room > 0 ? Math.min(1, room / place.height) : 1;
  }

  function ensureStickyLegendBackground(legend, bbox) {
    if (!legend || !bbox) return;
    var existing = legend.querySelector('#gbdraw-sticky-legend-background');
    if (existing && existing.parentNode) {
      existing.parentNode.removeChild(existing);
    }
    var padding = Math.max(8, Math.min(18, Math.min(bbox.width, bbox.height) * 0.08 || 10));
    var rect = createSvgNode('rect', {
      id: 'gbdraw-sticky-legend-background',
      'class': 'gbdraw-sticky-legend-background',
      x: formatSvgNumber(bbox.x - padding),
      y: formatSvgNumber(bbox.y - padding),
      width: formatSvgNumber(bbox.width + padding * 2),
      height: formatSvgNumber(bbox.height + padding * 2),
      rx: formatSvgNumber(Math.min(12, padding)),
      ry: formatSvgNumber(Math.min(12, padding)),
      fill: '#ffffff',
      'fill-opacity': '0.84',
      stroke: '#cbd5e1',
      'stroke-opacity': '0.7',
      'stroke-width': '1'
    });
    legend.insertBefore(rect, legend.firstChild || null);
  }

  // Where the legend goes in the visible view when it is drawn at fit times its size. Its margins do not shrink with it.
  function getStickyLegendPlace(visibleView, fit) {
    var bbox = stickyLegendState.localBBox;
    var scale = getStickyLegendScale(getViewRect());
    var width = bbox.width * scale * fit;
    var height = bbox.height * scale * fit;
    var marginX = stickyLegendState.baseMargin * scale;
    var marginY = stickyLegendState.baseMargin * scale;
    var targetX = visibleView.x + visibleView.width / 2 + stickyLegendState.centerOffsetX * scale - width / 2;
    var targetY = visibleView.y + visibleView.height / 2 + stickyLegendState.centerOffsetY * scale - height / 2;

    if (stickyLegendState.anchorX === 'left') {
      marginX = getStickyLegendMargin('left', scale);
      targetX = visibleView.x + marginX;
    } else if (stickyLegendState.anchorX === 'right') {
      marginX = getStickyLegendMargin('right', scale);
      targetX = visibleView.x + visibleView.width - width - marginX;
    }

    if (stickyLegendState.anchorY === 'top') {
      marginY = getStickyLegendMargin('top', scale);
      targetY = visibleView.y + marginY;
    } else if (stickyLegendState.anchorY === 'bottom') {
      marginY = getStickyLegendMargin('bottom', scale);
      targetY = visibleView.y + visibleView.height - height - marginY;
    }

    var rangeX = getStickyLegendRange(visibleView.x, visibleView.width, width, marginX);
    var rangeY = getStickyLegendRange(visibleView.y, visibleView.height, height, marginY);
    targetX = clampValue(targetX, rangeX.min, rangeX.max);
    var clear = getStickyLegendYClearOfControls(
      { x: targetX, y: clampValue(targetY, rangeY.min, rangeY.max), width: width, height: height },
      rangeY,
      marginY
    );
    return {
      x: targetX,
      y: clear.y,
      width: width,
      height: height,
      margin: marginY,
      fit: fit,
      scale: scale * fit,
      covered: clear.covered
    };
  }

  function updateStickyLegendPosition() {
    if (!stickyLegend || !stickyLegendState) return;
    var visibleView = getVisibleViewRect();
    var bbox = stickyLegendState.localBBox;
    var place = getStickyLegendPlace(visibleView, 1);
    if (place.covered > 0 || place.height > visibleView.height) {
      place = getStickyLegendPlace(visibleView, getStickyLegendFit(place, visibleView));
    }
    // The three decimals of formatSvgNumber are too few for a legend that fills its room: at the largest zoom they draw
    // it up to 1% larger, past the room's end. Such a legend's scale is written unrounded.
    var drawnScale = place.fit < 1 ? place.scale : formatSvgNumber(place.scale);
    stickyLegend.setAttribute(
      'transform',
      'translate(' +
        formatSvgNumber(place.x - bbox.x * place.scale) +
        ', ' +
        formatSvgNumber(place.y - bbox.y * place.scale) +
        ') scale(' +
        drawnScale +
        ')'
    );
  }

  function syncStandaloneOverlayOrder() {
    if (stickyLegend && stickyLegend.parentNode) {
      stickyLegend.parentNode.appendChild(stickyLegend);
    }
    if (hoverPopup && hoverPopup.parentNode === svg) {
      svg.appendChild(hoverPopup);
    }
    if (popup && popup.parentNode === svg) {
      svg.appendChild(popup);
    }
    if (viewportControls && viewportControls.parentNode === svg) {
      svg.appendChild(viewportControls);
    }
    if (searchControls && searchControls.parentNode === svg) {
      svg.appendChild(searchControls);
    }
  }

  function setupStickyLegend() {
    var legend = svg.querySelector('#legend');
    if (!legend || isElementHidden(legend)) return;
    var contentBBox = getElementBBox(legend);
    if (!contentBBox) return;
    ensureStickyLegendBackground(legend, contentBBox);
    var bbox = getElementBBox(legend) || contentBBox;
    var initialBounds = getElementBoundsInSvg(legend, bbox);
    if (!initialBounds) return;
    stickyLegend = legend;
    stickyLegendState = {
      localBBox: bbox,
      initialBounds: initialBounds,
      originalDisplay: legend.getAttribute('display')
    };
    setClassToken(stickyLegend, 'gbdraw-sticky-legend', true);
    stickyLegend.setAttribute('data-gbdraw-sticky-legend', 'true');
    updateStickyLegendHomeMetrics();
    syncStandaloneOverlayOrder();
    updateViewerOverlays();
  }

  function getSvgClientSize() {
    var rect = typeof svg.getBoundingClientRect === 'function' ? svg.getBoundingClientRect() : null;
    var width = rect && Number.isFinite(rect.width) && rect.width > 0 ? rect.width : window.innerWidth || originalViewRect.width;
    var height = rect && Number.isFinite(rect.height) && rect.height > 0 ? rect.height : window.innerHeight || originalViewRect.height;
    return {
      width: Math.max(1, width),
      height: Math.max(1, height)
    };
  }

  function normalizeViewRect(rect) {
    var minWidth = homeViewRect.width / maxZoom;
    var minHeight = homeViewRect.height / maxZoom;
    var width = clampValue(Number(rect && rect.width), minWidth, homeViewRect.width);
    var height = clampValue(Number(rect && rect.height), minHeight, homeViewRect.height);
    var minX = homeViewRect.x;
    var minY = homeViewRect.y;
    var maxX = homeViewRect.x + homeViewRect.width - width;
    var maxY = homeViewRect.y + homeViewRect.height - height;
    var x = maxX <= minX ? minX : clampValue(Number(rect && rect.x), minX, maxX);
    var y = maxY <= minY ? minY : clampValue(Number(rect && rect.y), minY, maxY);
    return { x: x, y: y, width: width, height: height };
  }

  function refreshActivePopupForViewport() {
    if (typeof updateActivePopupViewportMetrics === 'function') {
      updateActivePopupViewportMetrics();
      return;
    }
    keepPopupWithinVisibleView();
  }

  function refreshViewportOverlays() {
    updateViewerOverlays();
    refreshActivePopupForViewport();
    scheduleHoverPopupPosition(hoverPopupLastEvent);
  }

  function scheduleViewportOverlayRefresh() {
    var requestFrame = window.requestAnimationFrame || function (callback) {
      return window.setTimeout(callback, 16);
    };
    if (overlayRefreshFrame === null) {
      overlayRefreshFrame = requestFrame(function () {
        overlayRefreshFrame = null;
        refreshViewportOverlays();
        requestFrame(refreshViewportOverlays);
      });
    }
    if (overlayRefreshTimer === null) {
      overlayRefreshTimer = window.setTimeout(function () {
        overlayRefreshTimer = null;
        refreshViewportOverlays();
      }, 80);
    }
  }

  function setSvgViewRect(rect) {
    var next = normalizeViewRect(rect);
    svg.setAttribute(
      'viewBox',
      [next.x, next.y, next.width, next.height].map(formatSvgNumber).join(' ')
    );
    refreshViewportOverlays();
    scheduleViewportOverlayRefresh();
    return next;
  }

  function zoomViewBy(factor, anchorPoint) {
    var view = getViewRect();
    var safeFactor = Number(factor);
    if (!Number.isFinite(safeFactor) || safeFactor <= 0) return;
    var currentScale = view.width / homeViewRect.width;
    var nextScale = clampValue(currentScale * safeFactor, 1 / maxZoom, 1);
    var width = homeViewRect.width * nextScale;
    var height = homeViewRect.height * nextScale;
    var anchor = anchorPoint || { x: view.x + view.width / 2, y: view.y + view.height / 2 };
    var ratioX = width / view.width;
    var ratioY = height / view.height;
    closeHoverPopup();
    setSvgViewRect({
      x: anchor.x - (anchor.x - view.x) * ratioX,
      y: anchor.y - (anchor.y - view.y) * ratioY,
      width: width,
      height: height
    });
  }

  function resetViewport() {
    closeHoverPopup();
    closePopup();
    stopCanvasPan();
    setSvgViewRect(homeViewRect);
  }

  function refitViewportToWindow() {
    var previousHomeViewRect = copyViewRect(homeViewRect);
    var currentView = getViewRect();
    var wasAtHome = rectsNearlyEqual(currentView, previousHomeViewRect);
    var centerX = currentView.x + currentView.width / 2;
    var centerY = currentView.y + currentView.height / 2;
    var currentScale = clampValue(currentView.width / previousHomeViewRect.width, 1 / maxZoom, 1);
    homeViewRect = fitRectToAspect(originalViewRect, getViewportAspect());
    updateStickyLegendHomeMetrics();
    if (wasAtHome) {
      setSvgViewRect(homeViewRect);
      return;
    }
    var width = homeViewRect.width * currentScale;
    var height = homeViewRect.height * currentScale;
    setSvgViewRect({
      x: centerX - width / 2,
      y: centerY - height / 2,
      width: width,
      height: height
    });
  }

  function scheduleViewportRefit() {
    if (resizeFrame !== null) return;
    var requestFrame = window.requestAnimationFrame || function (callback) {
      return window.setTimeout(callback, 16);
    };
    resizeFrame = requestFrame(function () {
      resizeFrame = null;
      refitViewportToWindow();
    });
  }

  function scheduleInitialViewportRefresh() {
    var initialView = copyViewRect(getViewRect());
    var requestFrame = window.requestAnimationFrame || function (callback) {
      return window.setTimeout(callback, 16);
    };

    function refresh(refitIfStillInitial) {
      if (refitIfStillInitial && rectsNearlyEqual(getViewRect(), initialView)) {
        refitViewportToWindow();
        return;
      }
      updateViewerOverlays();
    }

    requestFrame(function () {
      refresh(false);
      requestFrame(function () {
        refresh(true);
      });
    });
    window.setTimeout(function () {
      refresh(true);
    }, 80);
  }

  function createSvgNode(tagName, attrs) {
    var node = document.createElementNS(SVG_NS, tagName);
    Object.keys(attrs || {}).forEach(function (key) {
      node.setAttribute(key, attrs[key]);
    });
    return node;
  }

  function createViewportButton(button, x) {
    var group = createSvgNode('g', {
      'class': 'gbdraw-viewport-button',
      'data-action': button.action,
      'role': 'button',
      'aria-label': button.title,
      'tabindex': '0',
      'transform': 'translate(' + x + ', 0)'
    });
    var title = createSvgNode('title', {});
    title.textContent = button.title;
    var rect = createSvgNode('rect', {
      x: 0,
      y: 0,
      width: button.width,
      height: 30
    });
    var text = createSvgNode('text', {
      x: button.width / 2,
      y: 15
    });
    text.textContent = button.label;
    group.appendChild(title);
    group.appendChild(rect);
    group.appendChild(text);
    return group;
  }

  function closestViewportButton(target) {
    var node = target;
    while (node && node !== svg) {
      if (node.getAttribute && node.getAttribute('data-action')) return node;
      node = node.parentNode;
    }
    return null;
  }

  // The one layout of the overlays the viewer keeps on screen: the zoom controls take their fixed place, Search takes its
  // place clear of them, then the sticky legend takes its place, and the size that fits there, clear of both.
  function updateViewerOverlays() {
    updateViewportControlsPosition();
    updateSearchControlsPosition();
    updateStickyLegendPosition();
  }

  function updateViewportControlsPosition() {
    if (!viewportControls) return;
    var visibleView = getVisibleViewRect();
    var view = getViewRect();
    var screenScale = getScreenScale();
    var fallbackSize = getSvgClientSize();
    var unit = Math.max(
      1 / Math.max(screenScale.x, 0.001),
      1 / Math.max(screenScale.y, 0.001),
      view.width / fallbackSize.width,
      view.height / fallbackSize.height
    );
    var margin = 12 * unit;
    viewportControls.setAttribute(
      'transform',
      'translate(' + formatSvgNumber(visibleView.x + margin) + ', ' + formatSvgNumber(visibleView.y + margin) + ') scale(' + formatSvgNumber(unit) + ')'
    );
  }

  function setupViewportControls() {
    var existing = svg.querySelector('#' + VIEWPORT_CONTROLS_ID);
    if (existing && existing.parentNode) {
      existing.parentNode.removeChild(existing);
    }
    viewportControls = createSvgNode('g', {
      id: VIEWPORT_CONTROLS_ID,
      'class': 'gbdraw-viewport-controls',
      'data-gbdraw-viewport-controls': 'true'
    });
    var buttons = [
      { action: 'zoom-in', label: '+', title: 'Zoom in', width: 32 },
      { action: 'zoom-out', label: '-', title: 'Zoom out', width: 32 },
      { action: 'reset', label: 'Original', title: 'Return to original view', width: 62 }
    ];
    var x = 0;
    buttons.forEach(function (button) {
      viewportControls.appendChild(createViewportButton(button, x));
      x += button.width + 6;
    });
    viewportControls.addEventListener('mousedown', function (event) {
      event.preventDefault();
      event.stopPropagation();
    });
    viewportControls.addEventListener('click', function (event) {
      var button = closestViewportButton(event.target);
      if (!button) return;
      var action = button.getAttribute('data-action');
      if (action === 'zoom-in') {
        zoomViewBy(0.8);
      } else if (action === 'zoom-out') {
        zoomViewBy(1.25);
      } else if (action === 'reset') {
        resetViewport();
      }
      event.preventDefault();
      event.stopPropagation();
    });
    viewportControls.addEventListener('keydown', function (event) {
      if (event.key !== 'Enter' && event.key !== ' ') return;
      var button = closestViewportButton(event.target);
      if (!button) return;
      button.dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
      event.preventDefault();
    });
    svg.appendChild(viewportControls);
    syncStandaloneOverlayOrder();
    updateViewerOverlays();
  }

  function stopCanvasPan() {
    if (!activeCanvasPan) return;
    document.removeEventListener('mousemove', activeCanvasPan.onMove);
    document.removeEventListener('mouseup', activeCanvasPan.onEnd);
    activeCanvasPan = null;
    setClassToken(svg, 'gbdraw-interactive-panning', false);
  }

  function startCanvasPan(event) {
    if (event.button !== 0) return;
    if (popup && popup.contains(event.target)) return;
    if (closestSearchControls(event.target)) return;
    if (closestViewportButton(event.target)) return;
    stopCanvasPan();
    var startView = getViewRect();
    var size = getSvgClientSize();
    var unitX = startView.width / size.width;
    var unitY = startView.height / size.height;
    var startClientX = event.clientX;
    var startClientY = event.clientY;
    var didPan = false;
    var panThresholdSq = 16;
    var onMove = function (moveEvent) {
      var dx = moveEvent.clientX - startClientX;
      var dy = moveEvent.clientY - startClientY;
      if (!didPan && ((dx * dx) + (dy * dy)) >= panThresholdSq) {
        didPan = true;
        if (activeCanvasPan) activeCanvasPan.didPan = true;
        closeHoverPopup();
        closePopup();
        setClassToken(svg, 'gbdraw-interactive-panning', true);
      }
      if (!didPan) return;
      setSvgViewRect({
        x: startView.x - dx * unitX,
        y: startView.y - dy * unitY,
        width: startView.width,
        height: startView.height
      });
      moveEvent.preventDefault();
    };
    var onEnd = function () {
      var wasPanned = Boolean(activeCanvasPan && activeCanvasPan.didPan);
      stopCanvasPan();
      if (wasPanned) {
        suppressNextCanvasClick = true;
        window.setTimeout(function () {
          suppressNextCanvasClick = false;
        }, 0);
      }
    };
    activeCanvasPan = {
      onMove: onMove,
      onEnd: onEnd,
      didPan: false
    };
    document.addEventListener('mousemove', onMove);
    document.addEventListener('mouseup', onEnd);
  }

  function escapeHtml(value) {
    return String(value == null ? '' : value).replace(/[&<>"']/g, function (character) {
      return {
        '&': '&amp;',
        '<': '&lt;',
        '>': '&gt;',
        '"': '&quot;',
        "'": '&#39;'
      }[character];
    });
  }

  function normalizeArray(value) {
    if (Array.isArray(value)) {
      return value.filter(function (item) {
        return item !== null && item !== undefined;
      }).map(function (item) {
        return String(item);
      });
    }
    if (value === null || value === undefined || value === '') return [];
    return [String(value)];
  }

  function sequenceKindLabel(sequenceKind) {
    return sequenceKind === 'aa' ? 'aa' : 'nt';
  }

  function sequenceExtension(sequenceKind) {
    return sequenceKindLabel(sequenceKind) === 'aa' ? 'faa' : 'fna';
  }

  function makeSafeFilename(value, fallback) {
    var cleaned = String(value || '').trim().replace(/[^\\w.-]+/g, '_').replace(/^_+|_+$/g, '');
    return cleaned || fallback || 'sequence';
  }

  function normalizeSequence(value) {
    return String(value || '').replace(/\\s+/g, '').trim();
  }

  function normalizeFastaHeaderText(value) {
    return String(value || '').replace(/\\s+/g, ' ').trim();
  }

  function normalizeFastaId(value) {
    return normalizeFastaHeaderText(value).replace(/^>+/, '').replace(/\\s+/g, '_') || 'sequence';
  }

  function wrapFastaSequence(sequence) {
    var text = normalizeSequence(sequence);
    var lines = [];
    var width = 60;
    for (var i = 0; i < text.length; i += width) {
      lines.push(text.slice(i, i + width));
    }
    return lines.join('\\n');
  }

  function formatFastaEntry(id, description, sequence) {
    var wrapped = wrapFastaSequence(sequence);
    if (!wrapped) return '';
    var headerDescription = normalizeFastaHeaderText(description);
    var header = '>' + normalizeFastaId(id);
    if (headerDescription) header += ' ' + headerDescription;
    return header + '\\n' + wrapped;
  }

  function featureDescription(feature) {
    return firstNonInternalDisplayText(
      feature && feature.product,
      qualifierDisplayValue(feature, 'product'),
      feature && feature.gene,
      qualifierDisplayValue(feature, 'gene'),
      feature && feature.locusTag,
      feature && feature.locus_tag,
      qualifierDisplayValue(feature, 'locus_tag'),
      feature && feature.displayLabel,
      feature && feature.display_label,
      feature && feature.label,
      feature && feature.type
    );
  }

  function memberFeatureSvgId(memberOrRow) {
    var stable = consistentTextIdentity(memberOrRow, [
      'stable_svg_id', 'stableSvgId',
      'stableFeatureSvgId', 'stable_feature_svg_id',
      'stableFeatureId', 'stable_feature_id'
    ]);
    var legacy = consistentTextIdentity(memberOrRow, [
      'featureSvgId', 'feature_svg_id'
    ]);
    if (
      !stable.valid
      || !legacy.valid
      || (stable.value && legacy.value && stable.value !== legacy.value)
    ) return '';
    return stable.value || legacy.value;
  }

  function memberRenderedFeatureSvgId(memberOrRow) {
    var explicit = consistentTextIdentity(memberOrRow, [
      'renderedFeatureSvgId', 'rendered_feature_svg_id',
      'renderedSvgId', 'rendered_svg_id'
    ]);
    if (!explicit.valid) return '';
    var feature = biologicalFeatureForMember(memberOrRow);
    if (!feature) return '';
    return explicit.value;
  }

  function memberRecordIndex(memberOrRow) {
    var identity = nonnegativeIntegerIdentity(memberOrRow, [
      'recordIndex', 'record_index', 'record_idx', 'fileIdx', 'file_idx'
    ]);
    return identity.valid ? identity.value : null;
  }

  function resolveBiologicalFeatureIdentity(memberOrRow) {
    var record = nonnegativeIntegerIdentity(memberOrRow, [
      'recordIndex', 'record_index', 'record_idx', 'fileIdx', 'file_idx'
    ]);
    var stable = consistentTextIdentity(memberOrRow, [
      'stable_svg_id', 'stableSvgId',
      'stableFeatureSvgId', 'stable_feature_svg_id',
      'stableFeatureId', 'stable_feature_id'
    ]);
    var legacy = consistentTextIdentity(memberOrRow, ['featureSvgId', 'feature_svg_id']);
    var sourceIndex = nonnegativeIntegerIdentity(memberOrRow, [
      'featureIndex', 'feature_index', 'sourceFeatureIndex', 'source_feature_index'
    ]);
    var recordKey = consistentTextIdentity(memberOrRow, ['recordKey', 'record_key']);
    var biologicalId = consistentTextIdentity(
      memberOrRow,
      ['biologicalFeatureId', 'biological_feature_id']
    );
    var rendered = consistentTextIdentity(memberOrRow, [
      'renderedFeatureSvgId', 'rendered_feature_svg_id',
      'renderedSvgId', 'rendered_svg_id'
    ]);
    var ids = [stable.value, legacy.value].filter(function (id, index, values) {
      return id && values.indexOf(id) === index;
    });
    var hasSourceIdentity = ids.length > 0 || Number.isInteger(sourceIndex.value);
    var hasCanonicalIdentity = Boolean(recordKey.value || biologicalId.value);
    if (
      !record.valid
      || !stable.valid
      || !legacy.valid
      || (stable.value && legacy.value && stable.value !== legacy.value)
      || !sourceIndex.valid
      || !recordKey.valid
      || !biologicalId.valid
      || !rendered.valid
      || Boolean(recordKey.value) !== Boolean(biologicalId.value)
      || (hasSourceIdentity && !Number.isInteger(record.value))
      || (!hasSourceIdentity && !hasCanonicalIdentity)
    ) return { feature: null, renderedId: '' };

    var resolved = [];
    for (var idIndex = 0; idIndex < ids.length; idIndex += 1) {
      var byId = biologicalFeaturesByRecordAndId.get(
        biologicalFeatureKey(record.value, ids[idIndex])
      );
      if (!byId) return { feature: null, renderedId: '' };
      if (resolved.indexOf(byId) < 0) resolved.push(byId);
    }
    if (Number.isInteger(sourceIndex.value)) {
      var byIndex = biologicalFeaturesByRecordAndIndex.get(
        biologicalFeatureKey(record.value, sourceIndex.value)
      );
      if (!byIndex) return { feature: null, renderedId: '' };
      if (resolved.indexOf(byIndex) < 0) resolved.push(byIndex);
    }
    if (hasCanonicalIdentity) {
      var byCanonical = biologicalFeaturesByCanonicalId.get(
        catalogFeatureKey(recordKey.value, biologicalId.value)
      );
      if (!byCanonical) return { feature: null, renderedId: '' };
      if (resolved.indexOf(byCanonical) < 0) resolved.push(byCanonical);
    }
    if (resolved.length !== 1) return { feature: null, renderedId: '' };
    if (Number.isInteger(record.value)) {
      var resolvedRecord = featureRecordIdentity(resolved[0]);
      if (!resolvedRecord.valid || resolvedRecord.value !== record.value) {
        return { feature: null, renderedId: '' };
      }
    }
    return { feature: resolved[0], renderedId: rendered.value };
  }

  function biologicalFeatureForMember(memberOrRow) {
    var resolution = resolveBiologicalFeatureIdentity(memberOrRow);
    if (!resolution.feature) return null;
    if (!resolution.renderedId) return resolution.feature;
    var renderedFeature = featuresById.get(resolution.renderedId);
    if (!renderedFeature) return null;
    var renderedResolution = resolveBiologicalFeatureIdentity(renderedFeature);
    if (renderedResolution.feature !== resolution.feature) return null;
    if (
      renderedResolution.renderedId
      && renderedResolution.renderedId !== String(renderedFeature.svg_id || '').trim()
    ) return null;
    return resolution.feature;
  }

  function featureForMember(memberOrRow) {
    return biologicalFeatureForMember(memberOrRow);
  }

  function featureSequenceFilename(feature, sequenceKind) {
    var label = sequenceKindLabel(sequenceKind);
    var id = firstNonInternalDisplayText(
      label === 'aa' ? displayProteinId(feature, null, '') : '',
      feature && feature.displayLabel,
      feature && feature.display_label,
      feature && feature.label,
      biologicalFeatureStableSvgId(feature),
      feature && feature.svg_id,
      'feature'
    );
    return makeSafeFilename(id + '_' + label, 'feature_' + label) + '.' + sequenceExtension(label);
  }

  function featureFasta(feature, sequenceKind) {
    if (!feature) return '';
    var label = sequenceKindLabel(sequenceKind);
    var sequence = label === 'aa'
      ? featureAminoAcidSequence(feature)
      : firstDisplayText(feature.nucleotide_sequence, feature.nucleotideSequence);
    if (!normalizeSequence(sequence)) return '';
    var proteinFallback = firstNonInternalDisplayText(
      biologicalFeatureStableSvgId(feature),
      feature.svg_id,
      'protein'
    );
    var id = label === 'aa'
      ? displayProteinId(feature, null, proteinFallback)
      : firstNonInternalDisplayText(
        feature.record_id,
        feature.recordId,
        feature.displayRecordId,
        feature.accession,
        'record'
      ) + ':' + locationText(feature);
    return formatFastaEntry(id, featureDescription(feature), sequence);
  }

  function memberFasta(memberOrRow, sequenceKind) {
    return featureFasta(featureForMember(memberOrRow), sequenceKind);
  }

  function memberSequenceFilename(memberOrRow, sequenceKind, orthogroupId) {
    var label = sequenceKindLabel(sequenceKind);
    var feature = featureForMember(memberOrRow);
    var memberId = firstNonInternalDisplayText(
      memberOrRow && memberOrRow.sourceProteinId,
      memberOrRow && memberOrRow.source_protein_id,
      feature && displayProteinId(feature, null, ''),
      memberOrRow && displayProteinId(null, memberOrRow, ''),
      memberFeatureSvgId(memberOrRow),
      'member'
    );
    var groupId = firstDisplayText(orthogroupId, memberOrRow && (memberOrRow.orthogroupId || memberOrRow.orthogroup_id), 'orthogroup');
    return makeSafeFilename(groupId + '_' + memberId + '_' + label, 'orthogroup_member_' + label) + '.' + sequenceExtension(label);
  }

  function groupFasta(memberRows, sequenceKind) {
    return (Array.isArray(memberRows) ? memberRows : []).map(function (row) {
      return String(memberFasta(row, sequenceKind) || '').trim();
    }).filter(function (text) {
      return text;
    }).join('\\n');
  }

  function groupFastaCount(memberRows, sequenceKind) {
    return (Array.isArray(memberRows) ? memberRows : []).filter(function (row) {
      return String(memberFasta(row, sequenceKind) || '').trim();
    }).length;
  }

  function groupSequenceFilename(orthogroupId, displayName, sequenceKind) {
    var label = sequenceKindLabel(sequenceKind);
    var id = firstNonInternalDisplayText(orthogroupId, 'orthogroup');
    var name = makeSafeFilename(firstNonInternalDisplayText(displayName, id), id);
    return makeSafeFilename(id + '_' + name + '_' + label, 'orthogroup_' + label) + '.' + sequenceExtension(label);
  }

  function downloadText(filename, text, mimeType) {
    var safeFilename = filename || 'download.txt';
    var blob = new Blob([String(text == null ? '' : text)], { type: mimeType || 'text/plain;charset=utf-8' });
    var url = URL.createObjectURL(blob);
    var link = document.createElementNS(XHTML_NS, 'a');
    link.setAttribute('href', url);
    link.setAttribute('download', safeFilename);
    link.href = url;
    link.download = safeFilename;
    link.style.display = 'none';
    var parent = popup && popup.querySelector ? popup.querySelector('div') : null;
    if (!parent) parent = document.body || document.documentElement;
    parent.appendChild(link);
    link.addEventListener('click', function (event) {
      event.stopPropagation();
    }, { once: true });
    link.click();
    if (link.parentNode) {
      link.parentNode.removeChild(link);
    }
    window.setTimeout(function () {
      URL.revokeObjectURL(url);
    }, 0);
  }

  // Mirrors services/feature-utils.js locationPartBound (locationPartNumber):
  // the viewer's one reader of a start or end of a location part, a feature, or
  // a group member. A number or ASCII number text (surrounding ASCII spaces
  // allowed), truncated toward zero; anything else is NaN, never 0: missing,
  // null or blank, a boolean, other digits, underscores, hex, any non-ASCII
  // character, and a truncation beyond the safe integers (OV-968, OV-1010, PT-OD23).
  function locationPartBound(part, field) {
    var value = part && typeof part === 'object' ? part[field] : undefined;
    var number = typeof value === 'number' ? value
      : typeof value === 'string'
        && /^[\\t\\n\\v\\f\\r ]*[+-]?(?:[0-9]+(?:[.][0-9]*)?|[.][0-9]+)(?:[eE][+-]?[0-9]+)?[\\t\\n\\v\\f\\r ]*$/.test(value)
        ? Number(value) : NaN;
    var truncated = Math.trunc(number) || 0;
    return Number.isFinite(number) && Number.isSafeInteger(truncated) ? truncated : NaN;
  }

  // Mirrors services/feature-utils.js formatFeatureRange/formatFeatureLocation/formatFeatureLength.
  function featureLocationParts(feature) {
    return feature && Array.isArray(feature.location_parts) && feature.location_parts.length
      ? feature.location_parts
      : [feature];
  }

  function rangeText(feature) {
    return featureLocationParts(feature).map(function (part) {
      var display = String(part && part.display || '').trim();
      if (display) return display;
      var start = locationPartBound(part, 'start');
      var end = locationPartBound(part, 'end');
      return Number.isFinite(start) && Number.isFinite(end) ? String(start + 1) + '..' + String(end) : '';
    }).filter(Boolean).join(', ');
  }

  function locationText(feature) {
    var range = rangeText(feature);
    var strand = String(feature && feature.strand || '').trim();
    return range && strand ? range + ' (' + strand + ')' : range;
  }

  function strandText(strand) {
    var text = String(strand || '').trim();
    if (text === '1') return '+';
    if (text === '-1') return '-';
    return text;
  }

  function rawBoundText(value) {
    return String(value === null || value === undefined ? '' : value).trim();
  }

  function memberLocationText(member) {
    if (!member || typeof member !== 'object') return '';
    var start = locationPartBound(member, 'start');
    var end = locationPartBound(member, 'end');
    var startText = Number.isFinite(start) ? String(start + 1) : rawBoundText(member.start);
    var endText = Number.isFinite(end) ? String(end) : rawBoundText(member.end);
    var text = startText && endText ? startText + '..' + endText : startText || endText;
    var strand = strandText(member.strand);
    return text && strand ? text + ' (' + strand + ')' : text;
  }

  function getFeatureSearchDetail(feature) {
    var svgId = String(feature && feature.svg_id || '').trim();
    if (!svgId || !searchState.query) return '';
    var details = searchState.matchDetails[svgId] || [];
    return details.length ? formatSearchMatchDetail(details[0]) : '';
  }

  function orthogroupRows(feature) {
    var group = getFeatureOrthogroup(feature);
    var member = getFeatureOrthogroupMember(feature, group);
    var memberCount = Number(feature && feature.orthogroup_member_count);
    var recordCoverage = Number(feature && feature.orthogroup_record_coverage);
    var proteinId = featureProteinId(feature, member);
    var rows = [
      ['Similarity group ID', feature && feature.orthogroup_id || ''],
      ['Similarity group name', group && (group.display_name || group.name) || ''],
      ['Members', matchNumberText(Number.isFinite(memberCount) && memberCount > 0 ? memberCount : (group && group.member_count) || '')],
      ['Record coverage', matchNumberText(Number.isFinite(recordCoverage) && recordCoverage > 0 ? recordCoverage : (group && group.record_coverage_count) || '')],
      ['Protein ID', proteinId]
    ];
    return rows.filter(function (row) {
      return String(row[1] == null ? '' : row[1]) !== '';
    });
  }

  function detailRows(feature) {
    var searchDetail = getFeatureSearchDetail(feature);
    var rows = [
      ['Search match', searchDetail],
      ['Label', firstNonInternalDisplayText(feature.display_label, feature.label)],
      ['Record ID', feature.record_id || ''],
      ['Type', feature.type || ''],
      ['Location', locationText(feature)]
    ];
    Array.prototype.push.apply(rows, orthogroupRows(feature));
    return rows.filter(function (row) {
      return String(row[1] == null ? '' : row[1]) !== '';
    });
  }

  function annotationLocationText(annotation) {
    var segments = Array.isArray(annotation && annotation.segments)
      ? annotation.segments
      : [];
    return segments.map(function (segment) {
      if (!Array.isArray(segment) || segment.length < 2) return '';
      var start = Number(segment[0]);
      var end = Number(segment[1]);
      if (!Number.isFinite(start) || !Number.isFinite(end)) return '';
      return String(start + 1) + '..' + String(end);
    }).filter(Boolean).join('; ');
  }

  function annotationRows(annotation) {
    var metadataValue = annotation && annotation.metadata &&
      typeof annotation.metadata === 'object'
      ? JSON.stringify(annotation.metadata)
      : '';
    return [
      ['Label', annotation && annotation.label || ''],
      ['Annotation ID', annotation && annotation.id || ''],
      ['Set ID', annotation && (annotation.set_id || annotation.setId) || ''],
      ['Track ID', annotation && (annotation.track_id || annotation.trackId) || ''],
      ['Record ID', annotation && (annotation.record_id || annotation.recordId) || ''],
      ['Location', annotationLocationText(annotation)],
      ['Mark', annotation && annotation.mark || ''],
      ['Lane', annotation && annotation.lane],
      ['Metadata', metadataValue]
    ].filter(function (row) {
      return row[1] !== null && row[1] !== undefined && String(row[1]) !== '';
    });
  }

  function qualifierRows(feature) {
    var qualifiers = feature.qualifiers && typeof feature.qualifiers === 'object' && !Array.isArray(feature.qualifiers)
      ? feature.qualifiers
      : {};
    return Object.keys(qualifiers).sort().map(function (key) {
      var values = normalizeArray(qualifiers[key]).filter(function (value) {
        return !isInternalProteinDisplayId(value);
      });
      return {
        key: key,
        values: values,
        text: values.join('\\n')
      };
    }).filter(function (row) {
      return row.key && row.values.length;
    });
  }

  function memberCopyFeedbackIdentity(memberOrRow) {
    var recordKey = consistentTextIdentity(memberOrRow, ['recordKey', 'record_key']);
    var biologicalId = consistentTextIdentity(
      memberOrRow,
      ['biologicalFeatureId', 'biological_feature_id']
    );
    if (
      recordKey.valid
      && biologicalId.valid
      && recordKey.value
      && biologicalId.value
    ) {
      return JSON.stringify(['canonical', recordKey.value, biologicalId.value]);
    }
    var recordIndex = memberRecordIndex(memberOrRow);
    var stableId = memberFeatureSvgId(memberOrRow);
    var sourceIndex = nonnegativeIntegerIdentity(memberOrRow, [
      'featureIndex', 'feature_index', 'sourceFeatureIndex', 'source_feature_index'
    ]);
    if (Number.isInteger(recordIndex) && (stableId || Number.isInteger(sourceIndex.value))) {
      return JSON.stringify([
        'source',
        recordIndex,
        stableId,
        Number.isInteger(sourceIndex.value) ? sourceIndex.value : null
      ]);
    }
    return JSON.stringify([
      'display',
      firstDisplayText(memberOrRow && (memberOrRow.record || memberOrRow.recordId || memberOrRow.record_id)),
      firstDisplayText(memberOrRow && memberOrRow.coordinates, memberLocationText(memberOrRow)),
      firstNonInternalDisplayText(
        memberOrRow && (memberOrRow.proteinId || memberOrRow.protein_id),
        memberOrRow && displayProteinId(null, memberOrRow, '')
      )
    ]);
  }

  function sequenceCopyFeedbackKey(context, orthogroupId, action, memberOrRow, sequenceKind) {
    return JSON.stringify([
      'orthogroup-sequence',
      String(context || ''),
      String(orthogroupId || '').trim(),
      action,
      memberOrRow ? memberCopyFeedbackIdentity(memberOrRow) : '',
      sequenceKindLabel(sequenceKind)
    ]);
  }

  function copyFeedbackLabel(status) {
    if (status === 'success') return 'Copied!';
    if (status === 'manual') return 'Copy manually';
    if (status === 'failure') return 'Copy failed';
    return '';
  }

  function updateCopyFeedbackButtons(feedbackKey) {
    if (!popup || !popup.querySelectorAll || !feedbackKey) return;
    var feedback = copyFeedbackByKey.get(feedbackKey);
    Array.prototype.slice.call(
      popup.querySelectorAll('[data-copy-feedback-key]')
    ).forEach(function (button) {
      if (button.getAttribute('data-copy-feedback-key') !== feedbackKey) return;
      button.textContent = feedback
        ? copyFeedbackLabel(feedback.status)
        : String(button.getAttribute('data-copy-label') || 'Copy');
    });
  }

  function beginCopyFeedback(feedbackKey) {
    var previousTimer = copyFeedbackTimers.get(feedbackKey);
    if (previousTimer !== undefined) window.clearTimeout(previousTimer);
    copyFeedbackTimers.delete(feedbackKey);
    copyFeedbackByKey.delete(feedbackKey);
    nextCopyOperationId += 1;
    copyOperationIds.set(feedbackKey, nextCopyOperationId);
    updateCopyFeedbackButtons(feedbackKey);
    return nextCopyOperationId;
  }

  function finishCopyFeedback(feedbackKey, operationId, status) {
    if (!feedbackKey || copyOperationIds.get(feedbackKey) !== operationId) return;
    var previousTimer = copyFeedbackTimers.get(feedbackKey);
    if (previousTimer !== undefined) window.clearTimeout(previousTimer);
    copyFeedbackByKey.set(feedbackKey, { operationId: operationId, status: status });
    updateCopyFeedbackButtons(feedbackKey);
    var timer = window.setTimeout(function () {
      var current = copyFeedbackByKey.get(feedbackKey);
      if (
        copyOperationIds.get(feedbackKey) !== operationId
        || !current
        || current.operationId !== operationId
      ) return;
      copyFeedbackByKey.delete(feedbackKey);
      copyFeedbackTimers.delete(feedbackKey);
      copyOperationIds.delete(feedbackKey);
      updateCopyFeedbackButtons(feedbackKey);
    }, COPY_FEEDBACK_DURATION_MS);
    copyFeedbackTimers.set(feedbackKey, timer);
  }

  function clearCopyFeedback() {
    copyFeedbackTimers.forEach(function (timer) {
      window.clearTimeout(timer);
    });
    copyFeedbackTimers.clear();
    copyFeedbackByKey.clear();
    copyOperationIds.clear();
  }

  function copyButton(value, label, feedbackKey) {
    var originalLabel = String(label || 'Copy');
    var key = String(feedbackKey || '');
    var feedback = key ? copyFeedbackByKey.get(key) : null;
    var index = copyValues.push({
      feedbackKey: key,
      text: String(value == null ? '' : value)
    }) - 1;
    var feedbackAttributes = key
      ? ' data-copy-feedback-key="' + escapeHtml(key) + '" data-copy-label="' + escapeHtml(originalLabel) + '" aria-live="polite" aria-atomic="true"'
      : '';
    return '<button type="button" class="gfi-copy" data-copy-index="' + index + '"' + feedbackAttributes + '>' +
      escapeHtml(feedback ? copyFeedbackLabel(feedback.status) : originalLabel) + '</button>';
  }

  function downloadButton(filename, text, label) {
    var index = downloadValues.push({
      filename: filename,
      text: String(text == null ? '' : text),
      type: 'text/plain;charset=utf-8'
    }) - 1;
    return '<button type="button" class="gfi-copy" data-download-index="' + index + '">' + escapeHtml(label || 'DL') + '</button>';
  }

  function renderGroupSequenceActions(memberRows, options) {
    var rows = Array.isArray(memberRows) ? memberRows : [];
    var orthogroupId = firstDisplayText(options && options.orthogroupId, rows[0] && (rows[0].orthogroupId || rows[0].orthogroup_id));
    var displayName = firstDisplayText(options && options.displayName, rows[0] && (rows[0].displayName || rows[0].display_name), orthogroupId);
    var html = [];
    ['nt', 'aa'].forEach(function (sequenceKind) {
      var text = groupFasta(rows, sequenceKind);
      if (!text) return;
      var count = groupFastaCount(rows, sequenceKind);
      var suffix = count > 1 ? ' (' + numberText(count) + ')' : '';
      var feedbackKey = sequenceCopyFeedbackKey(
        options && options.feedbackContext,
        orthogroupId,
        'group',
        null,
        sequenceKind
      );
      html.push(copyButton(text, 'Copy ' + sequenceKind + suffix, feedbackKey));
      html.push(downloadButton(groupSequenceFilename(orthogroupId, displayName, sequenceKind), text, 'DL ' + sequenceKind + suffix));
    });
    return html.join('');
  }

  function renderMemberSequenceActions(memberOrRow, orthogroupId, feedbackContext) {
    var html = [];
    ['nt', 'aa'].forEach(function (sequenceKind) {
      var text = String(memberFasta(memberOrRow, sequenceKind) || '').trim();
      if (!text) return;
      var feedbackKey = sequenceCopyFeedbackKey(
        feedbackContext,
        orthogroupId,
        'member',
        memberOrRow,
        sequenceKind
      );
      html.push(copyButton(text, 'Copy ' + sequenceKind, feedbackKey));
      html.push(downloadButton(memberSequenceFilename(memberOrRow, sequenceKind, orthogroupId), text, 'DL ' + sequenceKind));
    });
    return html.length ? '<div class="gfi-seq-actions">' + html.join('') + '</div>' : '';
  }

  var copyValues = [];
  var downloadValues = [];
  var COPY_FEEDBACK_DURATION_MS = 1500;
  var copyFeedbackByKey = new Map();
  var copyFeedbackTimers = new Map();
  var copyOperationIds = new Map();
  var nextCopyOperationId = 0;

  function renderRows(rows) {
    if (!rows.length) {
      return '<div class="gfi-empty">No details available.</div>';
    }
    return rows.map(function (row) {
      return '<div class="gfi-row">' +
        '<div class="gfi-key">' + escapeHtml(row[0]) + '</div>' +
        '<div class="gfi-value">' + escapeHtml(row[1]) + '</div>' +
        copyButton(row[1]) +
        '</div>';
    }).join('');
  }

  function memberProductOrNote(member) {
    return String(member && (member.product || member.note) || '').trim();
  }

  function orthogroupMemberTableRows(members, group) {
    var orthogroupId = String(group && (group.id || group.orthogroupId || group.orthogroup_id) || '').trim();
    var displayName = String(group && (group.display_name || group.displayName || group.name) || '').trim();
    return members.map(function (member) {
      var feature = featureForMember(member);
      return {
        featureSvgId: memberFeatureSvgId(member),
        stableFeatureSvgId: memberFeatureSvgId(member),
        renderedFeatureSvgId: memberRenderedFeatureSvgId(member),
        recordIndex: memberRecordIndex(member),
        orthogroupId: orthogroupId,
        displayName: displayName,
        record: firstDisplayText(member && (member.recordId || member.record_id), feature && (feature.record_id || feature.recordId)),
        coordinates: firstDisplayText(memberLocationText(member), feature ? locationText(feature) : ''),
        proteinId: displayProteinId(feature, member),
        productOrNote: firstDisplayText(memberProductOrNote(member), featureDescription(feature))
      };
    }).filter(function (row) {
      return row.record || row.coordinates || row.proteinId || row.productOrNote || row.featureSvgId;
    });
  }

  function renderOrthogroupMembers(feature) {
    var group = getFeatureOrthogroup(feature);
    if (!group) return '';
    var members = Array.isArray(group.members) ? group.members : [];
    if (!members.length) return '';
    var rows = orthogroupMemberTableRows(members, group);
    if (!rows.length) return '';
    var orthogroupId = String(group && (group.id || group.orthogroupId || group.orthogroup_id) || feature && (feature.orthogroup_id || feature.orthogroupId) || '').trim();
    var displayName = String(group && (group.display_name || group.displayName || group.name) || '').trim();
    var text = ['Record\\tCoordinates (+/-)\\tProtein ID\\tProduct / note'].concat(
      rows.map(function (row) {
        return [row.record, row.coordinates, row.proteinId, row.productOrNote].join('\\t');
      })
    ).join('\\n');
    var sequenceActions = renderGroupSequenceActions(rows, {
      orthogroupId: orthogroupId,
      displayName: displayName,
      feedbackContext: 'feature-orthogroup'
    });
    var body = rows.map(function (row) {
      var sequenceActions = renderMemberSequenceActions(row, orthogroupId, 'feature-orthogroup');
      return '<tr>' +
        '<td class="gfi-mono">' + escapeHtml(row.record) + '</td>' +
        '<td class="gfi-mono">' + escapeHtml(row.coordinates) + '</td>' +
        '<td class="gfi-mono">' + escapeHtml(row.proteinId) + '</td>' +
        '<td>' + escapeHtml(row.productOrNote) + '</td>' +
        '<td>' + sequenceActions + '</td>' +
        '</tr>';
    }).join('');
    return '<div class="gfi-block">' +
      '<div class="gfi-block-title"><span>Similarity-group members</span><span>' + numberText(members.length) + '</span>' + copyButton(text) + '</div>' +
      '<div class="gfi-table-wrap"><table class="gfi-table gfi-og-members-table">' +
      '<thead><tr><th>Record</th><th>Coordinates (+/-)</th><th>Protein ID</th><th>Product / note</th><th>Seq</th></tr></thead>' +
      '<tbody>' + body + '</tbody></table></div>' +
      (sequenceActions ? '<div class="gfi-block-actions">' + sequenceActions + '</div>' : '') +
      '</div>';
  }

  function renderQualifiers(feature) {
    var rows = qualifierRows(feature);
    if (!rows.length) {
      return '<div class="gfi-empty">No qualifiers available.</div>';
    }
    return rows.map(function (row) {
      return '<div class="gfi-block">' +
        '<div class="gfi-block-title"><span>' + escapeHtml(row.key) + '</span><span>' + row.values.length + '</span>' + copyButton(row.text) + '</div>' +
        '<pre class="gfi-pre">' + escapeHtml(row.text) + '</pre>' +
        '</div>';
    }).join('');
  }

  function renderSequenceBlock(title, sequence, sequenceKind, feature) {
    var text = String(sequenceKind ? featureFasta(feature, sequenceKind) : '');
    if (!text) {
      var fallbackText = String(sequence || '');
      text = containsInternalProteinDisplayId(fallbackText) ? '' : fallbackText;
    }
    if (!text) {
      return '<div class="gfi-block"><div class="gfi-block-title">' + escapeHtml(title) + '</div><div class="gfi-empty">No sequence available.</div></div>';
    }
    var label = sequenceKindLabel(sequenceKind);
    var download = sequenceKind
      ? downloadButton(featureSequenceFilename(feature, label), text, 'DL ' + label)
      : '';
    return '<div class="gfi-block">' +
      '<div class="gfi-block-title"><span>' + escapeHtml(title) + '</span>' + copyButton(text) + download + '</div>' +
      '<pre class="gfi-pre">' + escapeHtml(text) + '</pre>' +
      '</div>';
  }

  function renderSequences(feature) {
    var warnings = normalizeArray(feature.sequence_warnings);
    var warningHtml = warnings.map(function (warning) {
      return '<div class="gfi-warning">' + escapeHtml(warning) + '</div>';
    }).join('');
    return warningHtml +
      renderSequenceBlock('Nucleotide', feature.nucleotide_sequence, 'nt', feature) +
      renderSequenceBlock('Amino acid', featureAminoAcidSequence(feature), 'aa', feature);
  }

  function renderSimplePopup(feature) {
    var title = featureCaption(feature);
    return '<div class="gfi gfi--simple">' +
      '<div class="gfi-header" data-drag-handle="true">' +
      '<div><div class="gfi-title">' + escapeHtml(title) + '</div>' +
      '<div class="gfi-subtitle">' + escapeHtml(locationText(feature)) + '</div></div>' +
      '<button type="button" class="gfi-close" data-close="true">x</button>' +
      '</div>' +
      '<div class="gfi-content">' + renderRows(detailRows(feature)) + '</div>' +
      '</div>';
  }

  function renderPopup(feature, activeTab) {
    copyValues = [];
    downloadValues = [];
    if (popupMode === 'simple') {
      return renderSimplePopup(feature);
    }
    var tab = activeTab || 'details';
    var panel = '';
    if (tab === 'qualifiers') {
      panel = renderQualifiers(feature);
    } else if (tab === 'sequence') {
      panel = renderSequences(feature);
    } else {
      panel = renderRows(detailRows(feature)) + renderOrthogroupMembers(feature);
    }
    function tabButton(id, label) {
      return '<button type="button" class="gfi-tab' + (tab === id ? ' is-active' : '') + '" data-tab="' + id + '">' + label + '</button>';
    }
    var title = featureCaption(feature);
    return '<div class="gfi">' +
      '<div class="gfi-header" data-drag-handle="true">' +
      '<div><div class="gfi-title">' + escapeHtml(title) + '</div>' +
      '<div class="gfi-subtitle">' + escapeHtml(locationText(feature)) + '</div></div>' +
      '<button type="button" class="gfi-close" data-close="true">x</button>' +
      '</div>' +
      '<div class="gfi-tabs">' +
      tabButton('details', 'Details') +
      tabButton('qualifiers', 'Qualifiers') +
      tabButton('sequence', 'Sequence') +
      '</div>' +
      '<div class="gfi-content">' + panel + '</div>' +
      '<button type="button" class="gfi-resize-handle" data-resize="true" title="Drag to resize" aria-label="Resize popup"></button>' +
      '</div>';
  }

  function renderAnnotationPopup(annotation) {
    copyValues = [];
    downloadValues = [];
    var title = firstDisplayText(
      annotation && annotation.label,
      annotation && annotation.id,
      'Annotation'
    );
    return '<div class="gfi gfi--simple">' +
      '<div class="gfi-header" data-drag-handle="true">' +
      '<div><div class="gfi-title">' + escapeHtml(title) + '</div>' +
      '<div class="gfi-subtitle">' + escapeHtml(annotationLocationText(annotation)) + '</div></div>' +
      '<button type="button" class="gfi-close" data-close="true">x</button>' +
      '</div>' +
      '<div class="gfi-content">' + renderRows(annotationRows(annotation)) + '</div>' +
      '</div>';
  }

  function addMaterializedMatchRow(rows, label, value) {
    var text = String(value == null ? '' : value).trim();
    if (text) rows.push([label, text]);
  }

  function resolvedCatalogMatchFeature(match, role) {
    if (!match || match._gbdraw_catalog_endpoint_contract !== true) return null;
    if (match['_gbdraw_' + role + '_endpoint_resolved'] !== true) return null;
    var rendered = catalogMatchRoleTextIdentity(match, role, [
      '_feature_svg_id', 'FeatureSvgId',
      '_rendered_feature_svg_id', 'RenderedFeatureSvgId'
    ]);
    if (!rendered.valid || !rendered.value) return null;
    var feature = featuresById.get(rendered.value);
    if (!feature) return null;
    var matchRecordKey = catalogMatchRoleTextIdentity(
      match,
      role,
      ['RecordKey', '_record_key']
    );
    var matchBiologicalId = catalogMatchRoleTextIdentity(
      match,
      role,
      ['BiologicalFeatureId', '_biological_feature_id']
    );
    var featureCanonical = catalogCanonicalFeatureIdentity(feature);
    if (
      !matchRecordKey.valid
      || !matchBiologicalId.valid
      || !matchRecordKey.value
      || !matchBiologicalId.value
      || !featureCanonical.valid
      || featureCanonical.key !== catalogFeatureKey(
        matchRecordKey.value,
        matchBiologicalId.value
      )
    ) return null;
    var matchRecord = nonnegativeIntegerIdentity(match, [
      role + '_record_index', role + 'RecordIndex'
    ]);
    var featureRecord = featureRecordIdentity(feature);
    if (
      !matchRecord.valid
      || !featureRecord.valid
      || !Number.isInteger(matchRecord.value)
      || matchRecord.value !== featureRecord.value
    ) return null;
    var matchStable = catalogMatchRoleTextIdentity(match, role, [
      '_stable_feature_svg_id', 'StableFeatureSvgId',
      '_stable_feature_id', 'StableFeatureId'
    ]);
    var featureStable = biologicalFeatureStableSvgId(feature);
    if (
      !matchStable.valid
      || !matchStable.value
      || !featureStable
      || matchStable.value !== featureStable
    ) return null;
    return feature;
  }

  // A match claims one endpoint feature, or several (a collinear block's anchors).
  // Expansion resolves a plural claim as a whole; a single claim is re-checked
  // against its rendered feature. A span is the match envelope either way.
  function catalogMatchEndpointResolved(match, role) {
    var references = match && match[role + 'FeatureReferences'];
    if (Array.isArray(references) && references.length > 1) {
      return match._gbdraw_catalog_endpoint_contract === true
        && match['_gbdraw_' + role + '_endpoint_resolved'] === true;
    }
    return Boolean(resolvedCatalogMatchFeature(match, role));
  }

  function materializedMatchFeatureRow(svgId, fallback, resolvedFeature) {
    var id = String(svgId || '').trim();
    var feature = resolvedFeature || featuresById.get(id) || {};
    var proteinId = firstNonInternalDisplayText(
      displayProteinId(feature, null, ''),
      fallback && fallback.proteinId
    );
    var locusId = firstNonInternalDisplayText(
      feature.locus_tag,
      fallback && fallback.locusId
    );
    var displayName = firstNonInternalDisplayText(
      featureDescription(feature),
      fallback && fallback.displayName
    );
    return {
      key: id || String(fallback && fallback.locusId || ''),
      svgId: id,
      canOpen: Boolean(id && featuresById.has(id)),
      label: firstNonInternalDisplayText(
        feature.display_label,
        feature.label,
        displayName,
        proteinId,
        id,
        'Feature'
      ),
      record: firstDisplayText(feature.record_id, fallback && fallback.recordId),
      location: firstDisplayText(feature && locationText(feature), fallback && fallback.interval),
      proteinId: proteinId,
      locusId: locusId,
      displayName: displayName,
      product: featureDescription(feature)
    };
  }

  function materializedMatchFeatureRows(match, role, fallback) {
    if (match && match._gbdraw_catalog_endpoint_contract === true) {
      var resolvedFeature = resolvedCatalogMatchFeature(match, role);
      if (resolvedFeature) {
        return [materializedMatchFeatureRow(resolvedFeature.svg_id, fallback, resolvedFeature)];
      }
      if (!catalogMatchEndpointResolved(match, role)) {
        return [materializedMatchFeatureRow('', fallback)];
      }
      // A collinear block names several anchors: one row each, as in the Web popup.
      return getOrthogroupIds(match[role + '_feature_svg_id']).map(function (svgId) {
        return materializedMatchFeatureRow(
          svgId,
          { recordId: fallback && fallback.recordId },
          featuresById.get(svgId)
        );
      });
    }
    var svgIds = match && match[role + '_feature_svg_id'];
    var ids = getOrthogroupIds(svgIds);
    if (!ids.length) return [materializedMatchFeatureRow('', fallback)];
    return ids.map(function (svgId) {
      return materializedMatchFeatureRow(svgId, fallback);
    });
  }

  function materializedBlockMemberLabels(group, featureSvgIds) {
    if (!group) return '';
    var labels = [];
    getOrthogroupIds(featureSvgIds).forEach(function (svgId) {
      var renderedFeature = featuresById.get(svgId) || null;
      var member = renderedFeature
        ? getFeatureOrthogroupMember(renderedFeature, group)
        : null;
      if (!member) return;
      var label = firstNonInternalDisplayText(
        displayProteinId(featureForMember(member) || renderedFeature, member, ''),
        member.label,
        svgId
      );
      if (label && labels.indexOf(label) < 0) labels.push(label);
    });
    return labels.join('; ');
  }

  function reverseComplementMatchSequence(sequence) {
    var input = String(sequence || '').replace(/\\s+/g, '').toUpperCase();
    var output = '';
    for (var index = input.length - 1; index >= 0; index -= 1) output += BASE_COMPLEMENTS[input[index]] || 'N';
    return output;
  }

  function safeMatchFilenamePart(value, fallback) {
    var cleaned = String(value || '').trim().replace(/[^A-Za-z0-9_.-]+/g, '_').replace(/^_+|_+$/g, '');
    return cleaned || fallback || 'sequence';
  }

  // What the export wrote for one span of a match: a source of sequenceSources, or why it cannot be read (a match the
  // export wrote nothing for has no source). A feature endpoint this file's catalog does not resolve reads nothing.
  function embeddedMatchSpanRead(match, role) {
    if (
      match
      && match._gbdraw_catalog_endpoint_contract === true
      && String(match.match_kind || 'pairwise') !== 'homology'
      && match['_gbdraw_' + role + '_record_span'] !== true
      && !catalogMatchEndpointResolved(match, role)
    ) {
      return { source: null, reason: 'Match feature endpoint identity is invalid.' };
    }
    var matchId = String(match && match.id || '');
    var spans = Object.prototype.hasOwnProperty.call(matchSpanReads, matchId) ? matchSpanReads[matchId] : null;
    var read = spans && Object.prototype.hasOwnProperty.call(spans, role) ? spans[role] : null;
    var source = read && Number.isInteger(read.source) ? sequenceSources[read.source] : null;
    if (source && typeof source.sequence === 'string') return { source: source, reason: '' };
    var reason = read && Object.prototype.hasOwnProperty.call(MATCH_SPAN_REASON_TEXTS, read.reason)
      ? read.reason
      : 'SOURCE_UNAVAILABLE';
    var sourceLength = read && Number.isInteger(read.sourceLength) ? read.sourceLength : 0;
    var recordId = String(match && match[role + '_record_id'] || '').trim();
    return {
      source: null,
      reason: MATCH_SPAN_REASON_TEXTS[reason].replace(/\\{(id|length)\\}/g, function (_whole, name) {
        return name === 'id' ? recordId : numberText(sourceLength);
      })
    };
  }

  function wrapMatchFasta(sequence) {
    var value = String(sequence || '');
    var lines = [];
    for (var index = 0; index < value.length; index += 60) lines.push(value.slice(index, index + 60));
    return lines.join('\\n');
  }

  function buildEmbeddedMatchEntry(match, role) {
    var prefix = role === 'query' ? 'q' : 's';
    var start = Number(match && match[prefix + 'start']);
    var end = Number(match && match[prefix + 'end']);
    var kind = String(match && match.match_kind || 'pairwise');
    var referenceSide = String(match && match.reference_side || '').trim();
    var displayRole = kind === 'homology'
      ? (role === referenceSide ? 'Reference' : 'Comparison')
      : (role === 'query' ? 'Query' : 'Subject');
    var recordId = String(match && match[role + '_record_id'] || '').trim();
    var orientation = start <= end ? '+' : '-';
    var unavailable = function (reason) {
      return { role: role, displayRole: displayRole, recordId: recordId, start: start, end: end, orientation: orientation, available: false, reason: reason, fasta: '', filename: '' };
    };
    // Python judged the span when it wrote the file: its record and its coordinates.
    var resolved = embeddedMatchSpanRead(match, role);
    if (!resolved.source) return unavailable(resolved.reason);
    var sourceSequence = String(resolved.source.sequence || '').replace(/\\s+/g, '').toUpperCase();
    var low = Math.min(start, end);
    var high = Math.max(start, end);
    var sequence = sourceSequence.slice(low - 1, high);
    if (orientation === '-') sequence = reverseComplementMatchSequence(sequence);
    var matchId = safeMatchFilenamePart(match && match.id, 'match');
    var sourceStart = Number(match && match[prefix + 'source_start']);
    var sourceEnd = Number(match && match[prefix + 'source_end']);
    var hasSource = Number.isInteger(sourceStart) && Number.isInteger(sourceEnd) && sourceStart >= 1 && sourceEnd >= 1;
    var coordStart = hasSource ? sourceStart : start;
    var coordEnd = hasSource ? sourceEnd : end;
    var strand = hasSource ? (sourceStart <= sourceEnd ? '+' : '-') : orientation;
    var header = matchId + '_' + role + '|record=' + recordId + '|coords=' + coordStart + '..' + coordEnd + '|strand=' + strand;
    var fasta = '>' + header + '\\n' + wrapMatchFasta(sequence) + '\\n';
    return {
      role: role,
      displayRole: displayRole,
      recordId: recordId,
      start: coordStart,
      end: coordEnd,
      orientation: strand,
      length: high - low + 1,
      available: true,
      reason: '',
      fasta: fasta,
      filename: matchId + '_' + role + '_' + safeMatchFilenamePart(recordId, 'record') + '_' + coordStart + '-' + coordEnd + '.fna'
    };
  }

  function buildEmbeddedMatchBundle(match) {
    if (!match || match.match_kind === 'orthogroup') return null;
    var entries = [buildEmbeddedMatchEntry(match, 'query'), buildEmbeddedMatchEntry(match, 'subject')];
    var allAvailable = entries.every(function (entry) { return entry.available; });
    return {
      title: match.match_kind === 'collinear' ? 'Collinear block spans' : 'Matched sequences',
      note: match.match_kind === 'collinear' ? 'Block envelopes may include intergenic sequence and genes that are not anchors.' : '',
      entries: entries,
      combinedFasta: allAvailable ? entries.map(function (entry) { return entry.fasta; }).join('') : '',
      combinedFilename: safeMatchFilenamePart(match.id, 'match') + '_both.fna'
    };
  }

  function materializeCompactMatch(match) {
    if (!match || Array.isArray(match.sections)) return match || {};
    if (match._gbdrawMaterialized) return match._gbdrawMaterialized;
    var kind = String(match.match_kind || 'pairwise');
    var localCollinearGroups = match.collinear_group_scope === 'adjacent_local' ||
      match.group_kind === 'collinear_gene_group';
    var orthogroupIds = Array.isArray(match.orthogroup_ids)
      ? match.orthogroup_ids.map(String)
      : getOrthogroupIds(match.orthogroup_id);
    var orthogroupId = orthogroupIds[0] || '';
    var group = orthogroupsById.get(orthogroupId) || null;
    var displayName = firstDisplayText(group && (group.display_name || group.displayName || group.name), orthogroupId);
    var intervalOf = function (start, end) {
      return [start, end].filter(function (value) { return String(value || '').trim(); }).join('..');
    };
    var qInterval = intervalOf(match.qsource_start, match.qsource_end) || intervalOf(match.qstart, match.qend);
    var sInterval = intervalOf(match.ssource_start, match.ssource_end) || intervalOf(match.sstart, match.send);
    var summaryRows = [];
    addMaterializedMatchRow(summaryRows, 'Query record', match.query_record_id);
    addMaterializedMatchRow(summaryRows, 'Subject record', match.subject_record_id);
    addMaterializedMatchRow(summaryRows, 'Query interval', matchIntervalText(qInterval));
    addMaterializedMatchRow(summaryRows, 'Query table interval', matchIntervalText(match.qtable_interval));
    addMaterializedMatchRow(summaryRows, 'Subject interval', matchIntervalText(sInterval));
    addMaterializedMatchRow(summaryRows, 'Subject table interval', matchIntervalText(match.stable_interval));
    addMaterializedMatchRow(summaryRows, 'Orientation', match.orientation);
    if (kind === 'homology') {
      addMaterializedMatchRow(summaryRows, 'Ring label', match.track_label);
      addMaterializedMatchRow(summaryRows, 'Source index', Number.isFinite(Number(match.source_index)) ? matchNumberText(Number(match.source_index) + 1) : '');
      addMaterializedMatchRow(summaryRows, 'Reference side', match.reference_side);
      addMaterializedMatchRow(summaryRows, 'Reference record', match.reference_record_id);
    }
    var alignmentRows = [];
    addMaterializedMatchRow(alignmentRows, 'Identity', match.identity);
    addMaterializedMatchRow(alignmentRows, 'Alignment length', matchNumberText(match.alignment_length));
    addMaterializedMatchRow(alignmentRows, 'E-value', match.evalue);
    addMaterializedMatchRow(alignmentRows, 'Bit score', matchNumberText(match.bitscore));
    addMaterializedMatchRow(alignmentRows, 'Mismatches', matchNumberText(match.mismatches));
    addMaterializedMatchRow(alignmentRows, 'Gap opens', matchNumberText(match.gap_opens));
    var memberRows = group ? orthogroupMemberTableRows(Array.isArray(group.members) ? group.members : [], group) : [];
    var orthogroupRows = [];
    addMaterializedMatchRow(orthogroupRows, 'Similarity group ID', orthogroupId);
    addMaterializedMatchRow(orthogroupRows, 'Display name', displayName);
    addMaterializedMatchRow(orthogroupRows, 'Description', group && group.description);
    var memberCount = group && (group.member_count || group.memberCount);
    var recordCoverage = group && (group.record_coverage_count || group.recordCoverage);
    addMaterializedMatchRow(orthogroupRows, 'Members', matchNumberText(memberCount));
    addMaterializedMatchRow(orthogroupRows, 'Record coverage', matchNumberText(recordCoverage));
    // The group's counts as Python wrote them, for the count line of its head (the rows show them grouped).
    var groupCounts = { member_count: memberCount || '', record_coverage: recordCoverage || '' };
    var sections = [];
    if (kind === 'orthogroup') {
      // The popup of a similarity-group ribbon is titled with the group already.
      sections.push(Object.assign({ title: 'Summary', rows: orthogroupRows, member_rows: memberRows, group_titled: true }, groupCounts));
    } else {
      sections.push({ title: 'Summary', rows: summaryRows });
      if (kind !== 'collinear') sections.push({ title: 'Alignment', rows: alignmentRows });
      if (kind !== 'collinear' && orthogroupRows.length) {
        sections.push(Object.assign({ title: 'Similarity group', rows: orthogroupRows, member_rows: memberRows }, groupCounts));
      }
      if (kind === 'collinear') {
        sections.push({
          title: localCollinearGroups ? 'Local collinear groups' : 'Similarity groups covered',
          rows: [[
            localCollinearGroups ? 'Number of local collinear groups' : 'Number of similarity groups covered',
            numberText(orthogroupIds.length)
          ]],
          block_orthogroups: orthogroupIds.map(function (id) {
            var blockGroup = orthogroupsById.get(id) || {};
            var blockDisplayName = firstDisplayText(blockGroup.display_name, blockGroup.displayName, blockGroup.name, id);
            return {
              id: id,
              displayName: blockDisplayName,
              memberCount: firstDisplayText(blockGroup.member_count, blockGroup.memberCount),
              recordCoverage: firstDisplayText(blockGroup.record_coverage_count, blockGroup.recordCoverage),
              queryMember: materializedBlockMemberLabels(blockGroup, match.query_feature_svg_id),
              subjectMember: materializedBlockMemberLabels(blockGroup, match.subject_feature_svg_id),
              detailRows: [
                [localCollinearGroups ? 'Collinear group ID' : 'Similarity group ID', id],
                ['Display name', blockDisplayName],
                ['Description', firstDisplayText(blockGroup.description)],
                ['Members', matchNumberText(firstDisplayText(blockGroup.member_count, blockGroup.memberCount))],
                ['Record coverage', matchNumberText(firstDisplayText(blockGroup.record_coverage_count, blockGroup.recordCoverage))]
              ].filter(function (row) { return row[1]; }),
              memberRows: orthogroupMemberTableRows(Array.isArray(blockGroup.members) ? blockGroup.members : [], blockGroup)
            };
          })
        });
      }
      var blockRows = [];
      addMaterializedMatchRow(blockRows, 'Block ID', match.collinearity_block_id);
      addMaterializedMatchRow(blockRows, 'Kind', match.block_kind);
      addMaterializedMatchRow(blockRows, 'Orientation', match.orientation);
      addMaterializedMatchRow(blockRows, 'Color mode', match.block_color_mode);
      if (kind === 'collinear') {
        addMaterializedMatchRow(blockRows, 'Average identity', match.identity);
        addMaterializedMatchRow(blockRows, 'Aligned length', matchNumberText(match.alignment_length));
      }
      addMaterializedMatchRow(blockRows, 'Block score', matchNumberText(match.block_score));
      addMaterializedMatchRow(blockRows, 'Anchors', matchNumberText(match.anchor_count));
      if (blockRows.length) sections.push({ title: 'Collinearity', rows: blockRows });
      if (kind !== 'homology') {
        sections.push({
          title: 'Query',
          rows: [],
          feature_rows: materializedMatchFeatureRows(match, 'query', {
            recordId: match.query_record_id,
            interval: qInterval,
            proteinId: match.query_protein_id,
            locusId: match.query_locus_id,
            displayName: match.query_display_name
          })
        });
        sections.push({
          title: 'Subject',
          rows: [],
          feature_rows: materializedMatchFeatureRows(match, 'subject', {
            recordId: match.subject_record_id,
            interval: sInterval,
            proteinId: match.subject_protein_id,
            locusId: match.subject_locus_id,
            displayName: match.subject_display_name
          })
        });
      }
    }
    var hoverRows = [];
    addMaterializedMatchRow(hoverRows, 'Kind', kind);
    addMaterializedMatchRow(hoverRows, 'Identity', match.identity);
    addMaterializedMatchRow(hoverRows, 'Query', matchIntervalText(qInterval));
    addMaterializedMatchRow(hoverRows, 'Subject', matchIntervalText(sInterval));
    addMaterializedMatchRow(
      hoverRows,
      kind === 'collinear' ? (localCollinearGroups ? 'Collinear groups' : 'Similarity groups') : 'Similarity group',
      kind === 'collinear' ? numberText(orthogroupIds.length) : orthogroupId
    );
    addMaterializedMatchRow(hoverRows, 'Block', match.collinearity_block_id);
    var title = kind === 'orthogroup'
      ? (displayName && displayName !== orthogroupId ? orthogroupId + ':' + displayName : orthogroupId || 'Similarity-group match')
      : (kind === 'collinear' ? 'Collinearity block' : (kind === 'homology' ? 'Homology ring match' : 'Pairwise match'));
    match._gbdrawMaterialized = {
      id: match.id,
      title: title,
      subtitle: firstDisplayText(match.collinearity_block_id, orthogroupId, match.id),
      match_kind: kind,
      orthogroup_id: orthogroupId,
      collinearity_block_id: match.collinearity_block_id,
      fill: match.fill || '#94a3b8',
      sections: sections,
      hover_rows: hoverRows,
      sequence_bundle: buildEmbeddedMatchBundle(match)
    };
    return match._gbdrawMaterialized;
  }

  function normalizeMatchRows(rows) {
    return (Array.isArray(rows) ? rows : []).map(function (row) {
      var normalized = Array.isArray(row)
        ? [row[0], row[1]]
        : [row && row.label, row && row.value];
      if (isInternalProteinDisplayId(normalized[1])) normalized[1] = '';
      return normalized;
    }).filter(function (row) {
      return String(row[0] == null ? '' : row[0]).trim() &&
        String(row[1] == null ? '' : row[1]).trim();
    });
  }

  function normalizeMatchMemberRows(rows) {
    return (Array.isArray(rows) ? rows : []).map(function (row) {
      return {
        featureSvgId: String(row && (row.featureSvgId || row.feature_svg_id || row.svgId || row.svg_id) || '').trim(),
        stableFeatureSvgId: String(row && (
          row.stableFeatureSvgId ||
          row.stable_feature_svg_id ||
          row.featureSvgId ||
          row.feature_svg_id ||
          row.svgId ||
          row.svg_id
        ) || '').trim(),
        renderedFeatureSvgId: String(row && (
          row.renderedFeatureSvgId || row.rendered_feature_svg_id
        ) || '').trim(),
        recordIndex: memberRecordIndex(row),
        orthogroupId: String(row && (row.orthogroupId || row.orthogroup_id) || '').trim(),
        displayName: firstNonInternalDisplayText(
          row && row.displayName,
          row && row.display_name
        ),
        record: String(row && (row.record || row.record_id) || '').trim(),
        coordinates: String(row && row.coordinates || '').trim(),
        proteinId: firstNonInternalDisplayText(
          row && row.proteinId,
          row && row.protein_id
        ),
        productOrNote: firstNonInternalDisplayText(
          row && (row.productOrNote || row.product_or_note)
        )
      };
    }).filter(function (row) {
      return row.record || row.coordinates || row.proteinId || row.productOrNote || row.featureSvgId;
    });
  }

  function normalizeMatchBlockOrthogroups(groups) {
    return (Array.isArray(groups) ? groups : []).map(function (group) {
      var id = String(group && group.id || '').trim();
      var displayName = firstNonInternalDisplayText(
        group && group.displayName,
        group && group.display_name
      );
      var memberRows = normalizeMatchMemberRows(group && (group.memberRows || group.member_rows)).map(function (row) {
        if (!row.orthogroupId) row.orthogroupId = id;
        if (!row.displayName) row.displayName = displayName;
        return row;
      });
      return {
        id: id,
        displayName: displayName,
        memberCount: String(group && (group.memberCount || group.member_count) || '').trim(),
        recordCoverage: String(group && (group.recordCoverage || group.record_coverage) || '').trim(),
        queryMember: safeDelimitedDisplayIds(
          firstNonInternalDisplayText(group && group.queryMember, group && group.query_member)
        ),
        subjectMember: safeDelimitedDisplayIds(
          firstNonInternalDisplayText(group && group.subjectMember, group && group.subject_member)
        ),
        detailRows: normalizeMatchRows(group && (group.detailRows || group.detail_rows)),
        memberRows: memberRows,
        member_copy_text: containsInternalProteinDisplayId(
          group && (group.member_copy_text || group.memberCopyText)
        )
          ? ''
          : String(group && (group.member_copy_text || group.memberCopyText) || '').trim()
      };
    }).filter(function (group) {
      return group.id;
    });
  }

  function normalizeMatchFeatureRows(rows) {
    return (Array.isArray(rows) ? rows : []).map(function (row, index) {
      var svgId = String(row && (
        row.renderedFeatureSvgId ||
        row.rendered_feature_svg_id ||
        row.svgId ||
        row.svg_id
      ) || '').trim();
      var canOpen = Boolean(svgId && featuresById.has(svgId));
      return {
        key: String(row && row.key || svgId || index),
        svgId: svgId,
        canOpen: canOpen,
        label: firstNonInternalDisplayText(row && row.label),
        record: String(row && row.record || '').trim(),
        location: String(row && row.location || '').trim(),
        proteinId: firstNonInternalDisplayText(
          row && row.proteinId,
          row && row.protein_id
        ),
        locusId: firstNonInternalDisplayText(
          row && row.locusId,
          row && row.locus_id
        ),
        displayName: firstNonInternalDisplayText(
          row && row.displayName,
          row && row.display_name
        ),
        product: firstNonInternalDisplayText(row && row.product),
        copyText: containsInternalProteinDisplayId(row && (row.copyText || row.copy_text))
          ? ''
          : String(row && (row.copyText || row.copy_text) || '').trim()
      };
    }).filter(function (row) {
      return row.svgId || row.label || row.record || row.location ||
        row.proteinId || row.locusId || row.displayName || row.product;
    });
  }

  function renderMatchBlockOrthogroupTable(groups, selectedId) {
    if (!groups.length) return '';
    var body = groups.map(function (group) {
      var isSelected = selectedId && group.id === selectedId;
      return '<tr class="gfi-block-og-row' + (isSelected ? ' is-active' : '') + '" data-block-og-id="' + escapeHtml(group.id) + '">' +
        '<td class="gfi-mono">' + escapeHtml(group.id) + '</td>' +
        '<td>' + escapeHtml(group.displayName) + '</td>' +
        '<td class="gfi-mono">' + escapeHtml(matchNumberText(group.memberCount)) + '</td>' +
        '<td class="gfi-mono">' + escapeHtml(matchNumberText(group.recordCoverage)) + '</td>' +
        '<td class="gfi-mono">' + escapeHtml(group.queryMember) + '</td>' +
        '<td class="gfi-mono">' + escapeHtml(group.subjectMember) + '</td>' +
        '</tr>';
    }).join('');
    return '<div class="gfi-table-wrap"><table class="gfi-table gfi-block-og-table">' +
      '<thead><tr><th>OG ID</th><th>Display name</th><th>Members</th><th>Record coverage</th><th>Query member</th><th>Subject member</th></tr></thead>' +
      '<tbody>' + body + '</tbody></table></div>';
  }

  function renderMatchFeatureTable(rows) {
    if (!rows.length) return '';
    var body = rows.map(function (row) {
      var sub = [row.locusId, row.displayName].filter(function (value) { return value; }).join(' / ');
      var copyText = row.copyText || [row.record, row.location, row.proteinId, row.locusId, row.displayName, row.product].join('\\t');
      var featureAttr = row.svgId ? ' data-match-feature-id="' + escapeHtml(row.svgId) + '"' : '';
      return '<tr class="gfi-match-feature-row' + (row.canOpen ? '' : ' is-disabled') + '"' + featureAttr + '>' +
        '<td><div class="gfi-match-feature-main">' + escapeHtml(
          firstNonInternalDisplayText(row.label, row.proteinId, row.svgId, 'Feature')
        ) + '</div>' +
        (sub ? '<div class="gfi-match-feature-sub">' + escapeHtml(sub) + '</div>' : '') + '</td>' +
        '<td class="gfi-mono">' + escapeHtml(row.record) + '</td>' +
        '<td class="gfi-mono">' + escapeHtml(row.location) + '</td>' +
        '<td>' + escapeHtml(row.product) + '</td>' +
        '<td>' + copyButton(copyText) + '</td>' +
        '</tr>';
    }).join('');
    return '<div class="gfi-table-wrap"><table class="gfi-match-feature-table">' +
      '<thead><tr><th>Feature</th><th>Record</th><th>Location</th><th>Product</th><th>Copy</th></tr></thead>' +
      '<tbody>' + body + '</tbody></table></div>';
  }

  function renderMatchMemberTable(section, rows, feedbackContext) {
    if (!rows.length) return '';
    var orthogroupId = String(section && (section.id || section.orthogroupId || section.orthogroup_id) || rows[0] && (rows[0].orthogroupId || rows[0].orthogroup_id) || '').trim();
    var displayName = String(section && (section.displayName || section.display_name || section.name) || rows[0] && (rows[0].displayName || rows[0].display_name) || '').trim();
    var sourceCopyText = String(
      section && (section.member_copy_text || section.memberCopyText) || ''
    ).trim();
    var copyText = containsInternalProteinDisplayId(sourceCopyText) ? '' : sourceCopyText;
    if (!copyText) {
      copyText = ['Record\\tCoordinates (+/-)\\tProtein ID\\tProduct / note'].concat(
        rows.map(function (row) {
          return [row.record, row.coordinates, row.proteinId, row.productOrNote].join('\\t');
        })
      ).join('\\n');
    }
    var body = rows.map(function (row) {
      var sequenceActions = renderMemberSequenceActions(row, orthogroupId, feedbackContext);
      return '<tr>' +
        '<td class="gfi-mono">' + escapeHtml(row.record) + '</td>' +
        '<td class="gfi-mono">' + escapeHtml(row.coordinates) + '</td>' +
        '<td class="gfi-mono">' + escapeHtml(row.proteinId) + '</td>' +
        '<td>' + escapeHtml(row.productOrNote) + '</td>' +
        '<td>' + sequenceActions + '</td>' +
        '</tr>';
    }).join('');
    var sequenceActions = renderGroupSequenceActions(rows, {
      orthogroupId: orthogroupId,
      displayName: displayName,
      feedbackContext: feedbackContext
    });
    return '<div class="gfi-table-wrap"><table class="gfi-table gfi-og-members-table">' +
      '<thead><tr><th>Record</th><th>Coordinates (+/-)</th><th>Protein ID</th><th>Product / note</th><th>Seq</th></tr></thead>' +
      '<tbody>' + body + '</tbody></table></div>' +
      '<div class="gfi-block-actions">' + copyButton(copyText) + sequenceActions + '</div>';
  }

  // A similarity group as the app popup shows it: the name and member count,
  // the member table, then the identifiers in a Technical details disclosure.
  // The count line as the app writes it (groupCountText in pairwise-match-popup.js): "1,234 genes in 12 records".
  function groupCountText(memberCount, recordCoverage) {
    function plural(value, noun) {
      var count = Number(String(value == null ? '' : value).trim());
      return Math.floor(count) === count && count > 0 ? numberText(count) + ' ' + noun + (count === 1 ? '' : 's') : '';
    }
    var genes = plural(memberCount, 'gene');
    var records = plural(recordCoverage, 'record');
    return genes && records ? genes + ' in ' + records : genes || records;
  }

  function renderMatchGroupBody(rows, memberRows, feedbackContext, section) {
    function value(label) {
      var row = rows.filter(function (entry) { return entry[0] === label; })[0];
      return row ? String(row[1]).trim() : '';
    }
    var id = value('Similarity group ID');
    var name = value('Display name') || id;
    var description = value('Description');
    var technicalRows = rows.filter(function (row) {
      return row[0] !== 'Display name' && row[0] !== 'Description';
    });
    var titled = Boolean(section && section.group_titled);
    return '<div class="gfi-group-head" data-gfi-group="true">' +
      (titled ? '' : '<div class="gfi-group-name">' + escapeHtml(name || 'Similarity group') +
        (id && name !== id ? '<span class="gfi-badge">' + escapeHtml(id) + '</span>' : '') + '</div>') +
      (description ? '<div class="gfi-group-description">' + escapeHtml(description) + '</div>' : '') +
      '<div class="gfi-group-count" data-gfi-group-count="true">' +
      escapeHtml(groupCountText((section && section.member_count) || memberRows.length, section && section.record_coverage)) + '</div>' +
      '</div>' +
      renderMatchMemberTable(section, memberRows, feedbackContext) +
      (technicalRows.length
        ? '<details class="gfi-disclosure" data-gfi-group-technical="true"><summary>Technical details</summary>' +
          renderRows(technicalRows) + '</details>'
        : '');
  }

  function renderMatchSequenceBundle(match) {
    var bundle = match && (match.sequence_bundle || match.sequenceBundle);
    if (!bundle || !Array.isArray(bundle.entries)) return '';
    var entries = bundle.entries.map(function (entry) {
      var coordinates = String(entry.recordId || '') + ' · ' + matchIntervalText(entry.start + '..' + entry.end) + ' · ' + entry.orientation +
        (entry.available ? ' · ' + numberText(Number(entry.length || 0)) + ' bp' : '');
      var actions = entry.available
        ? copyButton(entry.fasta, 'Copy') + downloadButton(entry.filename, entry.fasta, 'FASTA')
        : '';
      var reason = entry.available ? '' : '<div class="gfi-warning">' + escapeHtml(entry.reason || 'Sequence is unavailable.') + '</div>';
      return '<div class="gfi-block"><div class="gfi-block-title"><span>' + escapeHtml(entry.displayRole + ' span') + '</span>' + actions + '</div>' +
        '<div class="gfi-mono">' + escapeHtml(coordinates) + '</div>' + reason + '</div>';
    }).join('');
    var combined = bundle.combinedFasta
      ? '<div class="gfi-block-actions"><span>Both spans</span>' + copyButton(bundle.combinedFasta, 'Copy') + downloadButton(bundle.combinedFilename, bundle.combinedFasta, 'FASTA') + '</div>'
      : '';
    return '<div class="gfi-block"><div class="gfi-block-title">' + escapeHtml(bundle.title || 'Matched sequences') + '</div>' +
      (bundle.note ? '<div class="gfi-warning">' + escapeHtml(bundle.note) + '</div>' : '') + entries + combined + '</div>';
  }

  function renderMatchSections(match) {
    match = materializeCompactMatch(match);
    var sections = Array.isArray(match && match.sections) ? match.sections : [];
    if (!sections.length) {
      return '<div class="gfi-empty">No match details available.</div>';
    }
    var selectedBlockOrthogroupId = String(match && (match.selected_block_orthogroup_id || match.selectedBlockOrthogroupId) || '').trim();
    return sections.map(function (section) {
      var rows = normalizeMatchRows(section && section.rows);
      var memberRows = normalizeMatchMemberRows(section && (section.member_rows || section.memberRows));
      var blockOrthogroups = normalizeMatchBlockOrthogroups(section && (section.block_orthogroups || section.blockOrthogroups));
      var featureRows = normalizeMatchFeatureRows(section && (section.feature_rows || section.featureRows));
      if (!rows.length && !memberRows.length && !blockOrthogroups.length && !featureRows.length) return '';
      var selectedBlockOrthogroupMatches = blockOrthogroups.filter(function (group) {
        return group.id === selectedBlockOrthogroupId;
      });
      var selectedBlockOrthogroup = selectedBlockOrthogroupMatches.length === 1
        ? selectedBlockOrthogroupMatches[0]
        : null;
      var selectedHtml = selectedBlockOrthogroup
        ? '<div class="gfi-block gfi-block--selected-og">' +
          '<div class="gfi-block-title">' + escapeHtml('Selected similarity group') + '</div>' +
          renderRows(selectedBlockOrthogroup.detailRows) +
          renderMatchMemberTable(
            selectedBlockOrthogroup,
            selectedBlockOrthogroup.memberRows,
            'selected-orthogroup:' + selectedBlockOrthogroup.id
          ) +
          '</div>'
        : '';
      var feedbackContext = 'match-section:' + firstDisplayText(
        section && section.id,
        section && section.title,
        match && match.id,
        selectedBlockOrthogroupId
      );
      var groupSection = memberRows.length && rows.some(function (row) { return row[0] === 'Similarity group ID'; });
      return '<div class="gfi-block">' +
        '<div class="gfi-block-title">' + escapeHtml(section && section.title || 'Details') + '</div>' +
        (groupSection
          ? renderMatchGroupBody(rows, memberRows, feedbackContext, section)
          : (rows.length && !featureRows.length ? renderRows(rows) : '') +
            renderMatchFeatureTable(featureRows) +
            renderMatchBlockOrthogroupTable(blockOrthogroups, selectedBlockOrthogroupId) +
            renderMatchMemberTable(section, memberRows, feedbackContext)) +
        selectedHtml +
        '</div>';
    }).join('') || '<div class="gfi-empty">No match details available.</div>';
  }

  function renderMatchPopup(match) {
    match = materializeCompactMatch(match);
    copyValues = [];
    downloadValues = [];
    return '<div class="gfi gfi--simple">' +
      '<div class="gfi-header" data-drag-handle="true">' +
      '<div><div class="gfi-title">' + escapeHtml(match && match.title || 'Pairwise match') + '</div>' +
      '<div class="gfi-subtitle">' + escapeHtml(match && (match.subtitle || match.id) || '') + '</div></div>' +
      '<button type="button" class="gfi-close" data-close="true">x</button>' +
      '</div>' +
      '<div class="gfi-content">' + renderMatchSequenceBundle(match) + renderMatchSections(match) + '</div>' +
      '<button type="button" class="gfi-resize-handle" data-resize="true" title="Drag to resize" aria-label="Resize popup"></button>' +
      '</div>';
  }

  function stopPopupResize() {
    if (!activePopupResize) return;
    document.removeEventListener('mousemove', activePopupResize.onMove, true);
    document.removeEventListener('mouseup', activePopupResize.onEnd, true);
    window.removeEventListener('mouseup', activePopupResize.onEnd, true);
    window.removeEventListener('blur', activePopupResize.onEnd);
    activePopupResize = null;
  }

  function stopPopupDrag() {
    if (!activePopupDrag) return;
    document.removeEventListener('mousemove', activePopupDrag.onMove, true);
    document.removeEventListener('mouseup', activePopupDrag.onEnd, true);
    window.removeEventListener('mouseup', activePopupDrag.onEnd, true);
    window.removeEventListener('blur', activePopupDrag.onEnd);
    activePopupDrag = null;
  }

  function closePopup() {
    stopPopupResize();
    stopPopupDrag();
    clearCopyFeedback();
    updateActivePopupViewportMetrics = null;
    if (popup && popup.parentNode) {
      popup.parentNode.removeChild(popup);
    }
    popup = null;
    setSelectedMatch('');
  }

  function closeHoverPopup() {
    if (hoverPopupTimer) {
      window.clearTimeout(hoverPopupTimer);
      hoverPopupTimer = null;
    }
    if (hoverPopupFrame) {
      var cancelFrame = window.cancelAnimationFrame || window.clearTimeout;
      cancelFrame(hoverPopupFrame);
      hoverPopupFrame = null;
    }
    if (hoverPopup && hoverPopup.parentNode) {
      hoverPopup.parentNode.removeChild(hoverPopup);
    }
    hoverPopup = null;
    hoverPopupFeatureId = '';
    hoverPopupLastEvent = null;
  }

  function firstValue(value) {
    var values = normalizeArray(value);
    for (var i = 0; i < values.length; i += 1) {
      var text = String(values[i] || '').trim();
      if (text) return text;
    }
    return '';
  }

  function firstQualifierValue(feature, key) {
    var qualifiers = getFeatureQualifiers(feature);
    var normalizedKey = String(key || '').trim().toLowerCase();
    if (!normalizedKey) return '';
    var direct = feature && feature[normalizedKey];
    if (direct !== null && direct !== undefined && direct !== '') return firstValue(direct);
    var exact = qualifiers[normalizedKey];
    if (exact !== null && exact !== undefined && exact !== '') return firstValue(exact);
    var keys = Object.keys(qualifiers);
    for (var i = 0; i < keys.length; i += 1) {
      if (String(keys[i]).toLowerCase() === normalizedKey) {
        return firstValue(qualifiers[keys[i]]);
      }
    }
    return '';
  }

  function featureLengthText(feature) {
    var parts = featureLocationParts(feature);
    var length = 0;
    for (var index = 0; index < parts.length; index += 1) {
      var start = locationPartBound(parts[index], 'start');
      var end = locationPartBound(parts[index], 'end');
      if (!Number.isFinite(start) || !Number.isFinite(end) || end < start) return '';
      length += end - start;
    }
    return numberText(Math.round(length)) + ' bp';
  }

  // A number in every language as the Web app writes it (numberText in utils/i18n.js, which this script cannot
  // import): English digits, decimal point and grouping by thousands, every fraction digit kept.
  function numberText(value) {
    return new Intl.NumberFormat('en-US', { maximumFractionDigits: 20 }).format(value);
  }

  // A number Python wrote into a match, as the Web popup writes it (shownNumberText in pairwise-match-popup.js):
  // numberText of a finite number's own text (every digit, also past 2**53), any other text as written; an interval
  // ("586,163..595,833") end by end.
  function matchNumberText(value) {
    var text = String(value == null ? '' : value).trim();
    return text && Number.isFinite(Number(text)) ? numberText(text) : text;
  }

  function matchIntervalText(interval) {
    return String(interval || '').split('..').map(matchNumberText).join('..');
  }

  function getFeatureDisplayColor(feature, svgId) {
    var direct = String(feature && (feature.fill_color || feature.color) || '').trim();
    if (direct) return direct;
    var elements = featureElementsById.get(String(svgId || feature && feature.svg_id || '').trim()) || [];
    for (var i = 0; i < elements.length; i += 1) {
      var fill = String(elements[i].getAttribute('fill') || elements[i].style && elements[i].style.fill || '').trim();
      if (fill && fill.toLowerCase() !== 'none') return fill;
    }
    return '#94a3b8';
  }

  function hoverTitle(feature) {
    var primary = firstNonInternalDisplayText(
      qualifierDisplayValue(feature, 'gene'),
      qualifierDisplayValue(feature, 'locus_tag'),
      qualifierDisplayValue(feature, 'product'),
      feature && feature.display_label,
      feature && feature.label,
      feature && feature.svg_id
    );
    var type = String(feature && feature.type || 'Feature').trim() || 'Feature';
    return primary && primary !== type ? type + ': ' + primary : type;
  }

  function hoverRows(feature) {
    var primary = firstNonInternalDisplayText(
      feature && feature.display_label,
      feature && feature.label
    );
    var product = firstNonInternalDisplayText(
      qualifierDisplayValue(feature, 'product'),
      feature && feature.product
    );
    var gene = firstNonInternalDisplayText(
      qualifierDisplayValue(feature, 'gene'),
      feature && feature.gene
    );
    var locus = firstNonInternalDisplayText(
      qualifierDisplayValue(feature, 'locus_tag'),
      feature && feature.locus_tag
    );
    var note = firstNonInternalDisplayText(
      qualifierDisplayValue(feature, 'note'),
      feature && feature.note
    );
    var rows = [];
    if (gene && gene !== primary) rows.push(['Gene', gene]);
    if (locus && locus !== primary) rows.push(['Locus', locus]);
    if (product && product !== primary) rows.push(['Product', product, true]);
    if (note && note !== primary && note !== product) rows.push(['Note', note, true]);
    rows.push(['Length', featureLengthText(feature)]);
    rows.push(['Location', locationText(feature)]);
    rows.push(['Record', feature && feature.record_id || '']);
    rows.push(['Similarity group', feature && feature.orthogroup_id || '']);
    return rows.filter(function (row) {
      return String(row[1] == null ? '' : row[1]).trim() !== '';
    });
  }

  function renderHoverPopupHtml(feature, svgId) {
    var rows = hoverRows(feature);
    var color = getFeatureDisplayColor(feature, svgId);
    var rowHtml = rows.slice(0, 7).map(function (row) {
      return '<div class="gfhs-row">' +
        '<div class="gfhs-key">' + escapeHtml(row[0]) + '</div>' +
        '<div class="gfhs-value' + (row[2] ? ' is-clamped' : '') + '">' + escapeHtml(row[1]) + '</div>' +
        '</div>';
    }).join('');
    return '<div class="gfhs">' +
      '<div class="gfhs-title">' +
      '<div class="gfhs-swatch" style="background:' + escapeHtml(color) + '"></div>' +
      '<div class="gfhs-text"><div class="gfhs-heading">' + escapeHtml(hoverTitle(feature)) + '</div>' +
      '<div class="gfhs-subtitle">' + escapeHtml(locationText(feature) || String(svgId || '')) + '</div></div>' +
      '</div>' +
      rowHtml +
      '</div>';
  }

  function renderMatchHoverPopupHtml(match) {
    match = materializeCompactMatch(match);
    var rows = normalizeMatchRows(match && match.hover_rows).slice(0, 6);
    var rowHtml = rows.map(function (row) {
      return '<div class="gfhs-row">' +
        '<div class="gfhs-key">' + escapeHtml(row[0]) + '</div>' +
        '<div class="gfhs-value">' + escapeHtml(row[1]) + '</div>' +
        '</div>';
    }).join('');
    var color = String(match && match.fill || '#94a3b8');
    return '<div class="gfhs">' +
      '<div class="gfhs-title">' +
      '<div class="gfhs-swatch" style="background:' + escapeHtml(color) + '"></div>' +
      '<div class="gfhs-text"><div class="gfhs-heading">' + escapeHtml(match && match.title || 'Pairwise match') + '</div>' +
      '<div class="gfhs-subtitle">' + escapeHtml(match && (match.subtitle || match.id) || '') + '</div></div>' +
      '</div>' +
      rowHtml +
      '</div>';
  }

  function getHoverPopupCssMetrics(viewport, rowCount) {
    var zoomScale = getBrowserZoomScale(viewport);
    var margin = 12;
    var width = Math.min(340, Math.max(1, viewport.width * zoomScale - margin * 2));
    var height = Math.min(250, Math.max(118, 68 + Math.min(Math.max(Number(rowCount) || 0, 1), 7) * 24));
    height = Math.min(height, Math.max(1, viewport.height * zoomScale - margin * 2));
    return {
      zoomScale: zoomScale,
      margin: margin,
      width: width,
      height: height
    };
  }

  function positionHoverPopup(event) {
    if (!hoverPopup) return;
    var viewport = getViewportClientRect();
    var rowCount = Number(hoverPopup.getAttribute('data-row-count')) || 1;
    var metrics = getHoverPopupCssMetrics(viewport, rowCount);
    var scale = getScreenScale();
    var effectiveScaleX = Math.max(scale.x, 0.001) * metrics.zoomScale;
    var effectiveScaleY = Math.max(scale.y, 0.001) * metrics.zoomScale;
    var width = metrics.width / effectiveScaleX;
    var height = metrics.height / effectiveScaleY;
    var offsetX = 14 / effectiveScaleX;
    var offsetY = 14 / effectiveScaleY;
    var marginX = metrics.margin / effectiveScaleX;
    var marginY = metrics.margin / effectiveScaleY;
    var point = eventPoint(event);
    var view = getVisibleViewRect();
    var x = point.x + offsetX;
    var y = point.y + offsetY;
    if (x + width + marginX > view.x + view.width) x = point.x - width - offsetX;
    if (y + height + marginY > view.y + view.height) y = point.y - height - offsetY;
    x = clampValue(x, view.x + marginX, view.x + view.width - width - marginX);
    y = clampValue(y, view.y + marginY, view.y + view.height - height - marginY);
    hoverPopup.setAttribute('x', x);
    hoverPopup.setAttribute('y', y);
    hoverPopup.setAttribute('width', width);
    hoverPopup.setAttribute('height', height);
    var root = hoverPopup.firstElementChild;
    if (root && root.style) {
      root.style.width = metrics.width + 'px';
      root.style.height = metrics.height + 'px';
      root.style.transformOrigin = '0 0';
      root.style.transform = 'scale(' + (1 / effectiveScaleX) + ', ' + (1 / effectiveScaleY) + ')';
    }
  }

  function scheduleHoverPopupPosition(event) {
    hoverPopupLastEvent = event || hoverPopupLastEvent;
    if (!hoverPopup || hoverPopupFrame) return;
    var requestFrame = window.requestAnimationFrame || function (callback) {
      return window.setTimeout(callback, 16);
    };
    hoverPopupFrame = requestFrame(function () {
      hoverPopupFrame = null;
      positionHoverPopup(hoverPopupLastEvent);
    });
  }

  function hoverPopupAllowed() {
    if (popup || activeCanvasPan) return false;
    if (window.matchMedia && !window.matchMedia('(hover: hover) and (pointer: fine)').matches) {
      return false;
    }
    return true;
  }

  function showHoverPopup(feature, svgId, event) {
    if (!feature || !hoverPopupAllowed()) {
      closeHoverPopup();
      return;
    }
    closeHoverPopup();
    var rows = hoverRows(feature);
    var foreignObject = document.createElementNS(SVG_NS, 'foreignObject');
    foreignObject.setAttribute('id', 'gbdraw-feature-hover-popup');
    foreignObject.setAttribute('class', 'gbdraw-feature-hover-popup');
    foreignObject.setAttribute('data-row-count', String(rows.length || 1));
    var root = document.createElementNS(XHTML_NS, 'div');
    root.setAttribute('xmlns', XHTML_NS);
    root.innerHTML = renderHoverPopupHtml(feature, svgId);
    foreignObject.appendChild(root);
    svg.appendChild(foreignObject);
    hoverPopup = foreignObject;
    hoverPopupFeatureId = String(svgId || '').trim();
    hoverPopupLastEvent = event;
    positionHoverPopup(event);
    syncStandaloneOverlayOrder();
  }

  function scheduleHoverPopup(feature, svgId, event) {
    if (!feature || !hoverPopupAllowed()) {
      closeHoverPopup();
      return;
    }
    hoverPopupLastEvent = event || hoverPopupLastEvent;
    if (hoverPopup && hoverPopupFeatureId === String(svgId || '').trim()) {
      scheduleHoverPopupPosition(event);
      return;
    }
    if (hoverPopupTimer) {
      window.clearTimeout(hoverPopupTimer);
      hoverPopupTimer = null;
    }
    hoverPopupFeatureId = String(svgId || '').trim();
    hoverPopupTimer = window.setTimeout(function () {
      hoverPopupTimer = null;
      showHoverPopup(feature, svgId, hoverPopupLastEvent);
    }, 180);
  }

  function showMatchHoverPopup(match, event) {
    if (!match || !hoverPopupAllowed()) {
      closeHoverPopup();
      return;
    }
    closeHoverPopup();
    var rows = normalizeMatchRows(match.hover_rows);
    var foreignObject = document.createElementNS(SVG_NS, 'foreignObject');
    foreignObject.setAttribute('id', 'gbdraw-feature-hover-popup');
    foreignObject.setAttribute('class', 'gbdraw-feature-hover-popup');
    foreignObject.setAttribute('data-row-count', String(rows.length || 1));
    var root = document.createElementNS(XHTML_NS, 'div');
    root.setAttribute('xmlns', XHTML_NS);
    root.innerHTML = renderMatchHoverPopupHtml(match);
    foreignObject.appendChild(root);
    svg.appendChild(foreignObject);
    hoverPopup = foreignObject;
    hoverPopupFeatureId = 'match:' + String(match.id || '').trim();
    hoverPopupLastEvent = event;
    positionHoverPopup(event);
    syncStandaloneOverlayOrder();
  }

  function scheduleMatchHoverPopup(match, event) {
    if (!match || !hoverPopupAllowed()) {
      closeHoverPopup();
      return;
    }
    hoverPopupLastEvent = event || hoverPopupLastEvent;
    var hoverId = 'match:' + String(match.id || '').trim();
    if (hoverPopup && hoverPopupFeatureId === hoverId) {
      scheduleHoverPopupPosition(event);
      return;
    }
    if (hoverPopupTimer) {
      window.clearTimeout(hoverPopupTimer);
      hoverPopupTimer = null;
    }
    hoverPopupFeatureId = hoverId;
    hoverPopupTimer = window.setTimeout(function () {
      hoverPopupTimer = null;
      showMatchHoverPopup(match, hoverPopupLastEvent);
    }, 180);
  }

  function keepPopupWithinVisibleView() {
    if (!popup) return;
    var viewport = getViewportClientRect();
    var view = getVisibleViewRect();
    var metrics = getPopupCssMetrics(viewport);
    var scale = getScreenScale();
    var effectiveScaleX = Math.max(scale.x, 0.001) * metrics.zoomScale;
    var effectiveScaleY = Math.max(scale.y, 0.001) * metrics.zoomScale;
    var marginX = metrics.margin / effectiveScaleX;
    var marginY = metrics.margin / effectiveScaleY;
    var width = parseFloat(popup.getAttribute('width')) || 1;
    var height = parseFloat(popup.getAttribute('height')) || 1;
    var minX = view.x + marginX;
    var minY = view.y + marginY;
    var maxX = view.x + view.width - width - marginX;
    var maxY = view.y + view.height - height - marginY;
    if (maxX < minX) maxX = minX;
    if (maxY < minY) maxY = minY;
    popup.setAttribute('x', clampValue(parseFloat(popup.getAttribute('x')), minX, maxX));
    popup.setAttribute('y', clampValue(parseFloat(popup.getAttribute('y')), minY, maxY));
  }

  function getScreenScale() {
    var ctm = typeof svg.getScreenCTM === 'function' ? svg.getScreenCTM() : null;
    if (!ctm) return { x: 1, y: 1 };
    return {
      x: Math.hypot(ctm.a, ctm.b) || 1,
      y: Math.hypot(ctm.c, ctm.d) || 1
    };
  }

  function getViewportClientRect() {
    var doc = document.documentElement || {};
    var width = window.innerWidth || doc.clientWidth || 900;
    var height = window.innerHeight || doc.clientHeight || 650;
    return { left: 0, top: 0, right: width, bottom: height, width: width, height: height };
  }

  function clientPoint(clientX, clientY) {
    var point = typeof svg.createSVGPoint === 'function' ? svg.createSVGPoint() : null;
    var matrix = typeof svg.getScreenCTM === 'function' ? svg.getScreenCTM() : null;
    if (point && matrix) {
      try {
        point.x = clientX;
        point.y = clientY;
        return point.matrixTransform(matrix.inverse());
      } catch (error) {
        return null;
      }
    }
    return null;
  }

  function eventPoint(event) {
    if (event && Number.isFinite(event.clientX) && Number.isFinite(event.clientY)) {
      var converted = clientPoint(event.clientX, event.clientY);
      if (converted) return converted;
    }
    var view = getViewRect();
    return { x: view.x + view.width / 2, y: view.y + view.height / 2 };
  }

  function getVisibleViewRect() {
    var viewport = getViewportClientRect();
    var points = [
      clientPoint(viewport.left, viewport.top),
      clientPoint(viewport.right, viewport.top),
      clientPoint(viewport.right, viewport.bottom),
      clientPoint(viewport.left, viewport.bottom)
    ].filter(function (point) {
      return point && Number.isFinite(point.x) && Number.isFinite(point.y);
    });
    if (points.length !== 4) return getViewRect();

    var minX = Math.min.apply(null, points.map(function (point) { return point.x; }));
    var maxX = Math.max.apply(null, points.map(function (point) { return point.x; }));
    var minY = Math.min.apply(null, points.map(function (point) { return point.y; }));
    var maxY = Math.max.apply(null, points.map(function (point) { return point.y; }));
    if (maxX <= minX || maxY <= minY) return getViewRect();

    var view = getViewRect();
    var x1 = Math.max(view.x, minX);
    var y1 = Math.max(view.y, minY);
    var x2 = Math.min(view.x + view.width, maxX);
    var y2 = Math.min(view.y + view.height, maxY);
    if (x2 <= x1 || y2 <= y1) {
      return { x: minX, y: minY, width: maxX - minX, height: maxY - minY };
    }
    return { x: x1, y: y1, width: x2 - x1, height: y2 - y1 };
  }

  function getBrowserZoomScale(viewport) {
    var scales = [1];
    var visualViewport = window.visualViewport || null;
    var visualScale = visualViewport ? Number(visualViewport.scale) : 1;
    if (Number.isFinite(visualScale) && visualScale > 1) {
      scales.push(visualScale);
    }
    var devicePixelRatio = Number(window.devicePixelRatio) || 1;
    if (baseDevicePixelRatio > 0 && devicePixelRatio > baseDevicePixelRatio) {
      scales.push(devicePixelRatio / baseDevicePixelRatio);
    }
    var outerWidth = Number(window.outerWidth);
    var viewportWidth = viewport ? Number(viewport.width) : 0;
    if (Number.isFinite(outerWidth) && outerWidth > 0 && Number.isFinite(viewportWidth) && viewportWidth > 0) {
      var widthScale = outerWidth / viewportWidth;
      if (widthScale > 1.15) {
        scales.push(widthScale);
      }
    }
    return Math.max.apply(null, scales);
  }

  function getPopupCssMetrics(viewport) {
    var zoomScale = getBrowserZoomScale(viewport);
    var margin = 12;
    var maxWidth = popupMode === 'simple' ? 360 : 460;
    var maxHeight = popupMode === 'simple' ? 260 : 540;
    var minWidth = popupMode === 'simple' ? 240 : 300;
    var minHeight = popupMode === 'simple' ? 160 : 220;
    var availableVisualWidth = Math.max(1, viewport.width * zoomScale - margin * 2);
    var availableVisualHeight = Math.max(1, viewport.height * zoomScale - margin * 2);
    return {
      zoomScale: zoomScale,
      margin: margin,
      width: Math.max(1, Math.min(maxWidth, availableVisualWidth)),
      height: Math.max(1, Math.min(maxHeight, availableVisualHeight)),
      minWidth: Math.max(1, Math.min(minWidth, availableVisualWidth)),
      minHeight: Math.max(1, Math.min(minHeight, availableVisualHeight))
    };
  }

  function clampValue(value, min, max) {
    var safeMin = Number.isFinite(min) ? min : 0;
    var safeMax = Number.isFinite(max) ? Math.max(safeMin, max) : safeMin;
    var numeric = Number(value);
    if (!Number.isFinite(numeric)) return safeMin;
    return Math.min(Math.max(numeric, safeMin), safeMax);
  }

  function openPopup(feature, event, popupKind) {
    if (!supportsStandaloneControls()) return;
    closeHoverPopup();
    closePopup();
    var kind = popupKind === 'match'
      ? 'match'
      : (popupKind === 'annotation' ? 'annotation' : 'feature');
    var viewport = getViewportClientRect();
    var view = getVisibleViewRect();
    var scale = getScreenScale();
    var safeScaleX = Math.max(scale.x, 0.001);
    var safeScaleY = Math.max(scale.y, 0.001);
    var metrics = getPopupCssMetrics(viewport);
    var marginCss = metrics.margin;
    var effectiveScaleX = safeScaleX * metrics.zoomScale;
    var effectiveScaleY = safeScaleY * metrics.zoomScale;
    var marginX = marginCss / effectiveScaleX;
    var marginY = marginCss / effectiveScaleY;
    var popupCssWidth = metrics.width;
    var popupCssHeight = metrics.height;
    var width = popupCssWidth / effectiveScaleX;
    var height = popupCssHeight / effectiveScaleY;
    var point = eventPoint(event);
    var x = point.x + marginX;
    var y = point.y + marginY;
    var minX = view.x + marginX;
    var minY = view.y + marginY;
    var maxX = view.x + view.width - width - marginX;
    var maxY = view.y + view.height - height - marginY;
    if (maxX < minX) maxX = minX;
    if (maxY < minY) maxY = minY;
    x = Math.min(Math.max(x, minX), maxX);
    y = Math.min(Math.max(y, minY), maxY);

    var activeTab = 'details';
    var foreignObject = document.createElementNS(SVG_NS, 'foreignObject');
    foreignObject.setAttribute('id', 'gbdraw-feature-popup');
    foreignObject.setAttribute('class', 'gbdraw-feature-popup');
    foreignObject.setAttribute('x', x);
    foreignObject.setAttribute('y', y);
    foreignObject.setAttribute('width', width);
    foreignObject.setAttribute('height', height);
    foreignObject.setAttribute('data-gbdraw-popup-css-width', String(popupCssWidth));
    foreignObject.setAttribute('data-gbdraw-popup-css-height', String(popupCssHeight));

    var root = document.createElementNS(XHTML_NS, 'div');
    root.setAttribute('xmlns', XHTML_NS);
    root.style.width = popupCssWidth + 'px';
    root.style.height = popupCssHeight + 'px';
    root.style.transformOrigin = '0 0';
    root.style.transform = 'scale(' + (1 / effectiveScaleX) + ', ' + (1 / effectiveScaleY) + ')';

    function getResizeLimits() {
      viewport = getViewportClientRect();
      var resizeMetrics = getPopupCssMetrics(viewport);
      var rect = typeof foreignObject.getBoundingClientRect === 'function'
        ? foreignObject.getBoundingClientRect()
        : null;
      var layoutMargin = resizeMetrics.margin / resizeMetrics.zoomScale;
      var left = rect && Number.isFinite(rect.left) ? rect.left : layoutMargin;
      var top = rect && Number.isFinite(rect.top) ? rect.top : layoutMargin;
      var minWidth = resizeMetrics.minWidth;
      var minHeight = resizeMetrics.minHeight;
      return {
        minWidth: minWidth,
        minHeight: minHeight,
        maxWidth: Math.max(minWidth, (viewport.width - left) * resizeMetrics.zoomScale - resizeMetrics.margin),
        maxHeight: Math.max(minHeight, (viewport.height - top) * resizeMetrics.zoomScale - resizeMetrics.margin)
      };
    }

    function getPopupPositionLimits() {
      var currentViewport = getViewportClientRect();
      var currentView = getVisibleViewRect();
      var currentMetrics = getPopupCssMetrics(currentViewport);
      var currentScale = getScreenScale();
      var currentEffectiveScaleX = Math.max(currentScale.x, 0.001) * currentMetrics.zoomScale;
      var currentEffectiveScaleY = Math.max(currentScale.y, 0.001) * currentMetrics.zoomScale;
      var marginX = currentMetrics.margin / currentEffectiveScaleX;
      var marginY = currentMetrics.margin / currentEffectiveScaleY;
      var currentWidth = parseFloat(foreignObject.getAttribute('width')) || width;
      var currentHeight = parseFloat(foreignObject.getAttribute('height')) || height;
      var minX = currentView.x + marginX;
      var minY = currentView.y + marginY;
      var maxX = currentView.x + currentView.width - currentWidth - marginX;
      var maxY = currentView.y + currentView.height - currentHeight - marginY;
      if (maxX < minX) maxX = minX;
      if (maxY < minY) maxY = minY;
      return {
        minX: minX,
        minY: minY,
        maxX: maxX,
        maxY: maxY
      };
    }

    function setPopupPosition(nextX, nextY) {
      var limits = getPopupPositionLimits();
      foreignObject.setAttribute('x', clampValue(nextX, limits.minX, limits.maxX));
      foreignObject.setAttribute('y', clampValue(nextY, limits.minY, limits.maxY));
    }

    function applyPopupCssSize(nextCssWidth, nextCssHeight) {
      var limits = getResizeLimits();
      popupCssWidth = clampValue(nextCssWidth, limits.minWidth, limits.maxWidth);
      popupCssHeight = clampValue(nextCssHeight, limits.minHeight, limits.maxHeight);
      var currentScale = getScreenScale();
      safeScaleX = Math.max(currentScale.x, 0.001);
      safeScaleY = Math.max(currentScale.y, 0.001);
      metrics = getPopupCssMetrics(viewport);
      effectiveScaleX = safeScaleX * metrics.zoomScale;
      effectiveScaleY = safeScaleY * metrics.zoomScale;
      width = popupCssWidth / effectiveScaleX;
      height = popupCssHeight / effectiveScaleY;
      foreignObject.setAttribute('width', width);
      foreignObject.setAttribute('height', height);
      foreignObject.setAttribute('data-gbdraw-popup-css-width', String(popupCssWidth));
      foreignObject.setAttribute('data-gbdraw-popup-css-height', String(popupCssHeight));
      root.style.width = popupCssWidth + 'px';
      root.style.height = popupCssHeight + 'px';
      root.style.transform = 'scale(' + (1 / effectiveScaleX) + ', ' + (1 / effectiveScaleY) + ')';
    }

    updateActivePopupViewportMetrics = function () {
      if (!popup || popup !== foreignObject) return;
      applyPopupCssSize(popupCssWidth, popupCssHeight);
      keepPopupWithinVisibleView();
    };

    function startPopupResize(event) {
      if (event.button !== 0) return;
      stopPopupDrag();
      stopPopupResize();
      var startClientX = event.clientX;
      var startClientY = event.clientY;
      var startWidth = popupCssWidth;
      var startHeight = popupCssHeight;
      var onMove = function (moveEvent) {
        if (typeof moveEvent.buttons === 'number' && (moveEvent.buttons & 1) !== 1) {
          stopPopupResize();
          return;
        }
        var dragZoomScale = getBrowserZoomScale(getViewportClientRect());
        applyPopupCssSize(
          startWidth + (moveEvent.clientX - startClientX) * dragZoomScale,
          startHeight + (moveEvent.clientY - startClientY) * dragZoomScale
        );
        moveEvent.preventDefault();
      };
      var onEnd = function () {
        stopPopupResize();
      };
      activePopupResize = {
        onMove: onMove,
        onEnd: onEnd
      };
      document.addEventListener('mousemove', onMove, true);
      document.addEventListener('mouseup', onEnd, true);
      window.addEventListener('mouseup', onEnd, true);
      window.addEventListener('blur', onEnd);
      event.preventDefault();
      event.stopPropagation();
    }

    function startPopupDrag(event) {
      if (event.button !== 0) return;
      stopPopupDrag();
      stopPopupResize();
      var startPoint = eventPoint(event);
      var startX = parseFloat(foreignObject.getAttribute('x')) || 0;
      var startY = parseFloat(foreignObject.getAttribute('y')) || 0;
      var onMove = function (moveEvent) {
        if (typeof moveEvent.buttons === 'number' && (moveEvent.buttons & 1) !== 1) {
          stopPopupDrag();
          return;
        }
        var currentPoint = eventPoint(moveEvent);
        setPopupPosition(
          startX + (currentPoint.x - startPoint.x),
          startY + (currentPoint.y - startPoint.y)
        );
        moveEvent.preventDefault();
      };
      var onEnd = function () {
        stopPopupDrag();
      };
      activePopupDrag = {
        onMove: onMove,
        onEnd: onEnd
      };
      document.addEventListener('mousemove', onMove, true);
      document.addEventListener('mouseup', onEnd, true);
      window.addEventListener('mouseup', onEnd, true);
      window.addEventListener('blur', onEnd);
      event.preventDefault();
      event.stopPropagation();
    }

    function redraw() {
      root.innerHTML = kind === 'match'
        ? renderMatchPopup(feature)
        : (kind === 'annotation'
          ? renderAnnotationPopup(feature)
          : renderPopup(feature, activeTab));
    }

    function closestFromTarget(target, selector) {
      var node = target && target.closest ? target : target && target.parentElement;
      return node && node.closest ? node.closest(selector) : null;
    }

    root.addEventListener('mousedown', function (rootEvent) {
      rootEvent.stopPropagation();
      var resizeHandle = closestFromTarget(rootEvent.target, '[data-resize]');
      if (resizeHandle) {
        startPopupResize(rootEvent);
        return;
      }
      var interactiveTarget = closestFromTarget(rootEvent.target, 'button, input, textarea, select, a, [data-close], [data-copy-index], [data-download-index], [data-tab], [data-block-og-id], [data-match-feature-id]');
      if (interactiveTarget) return;
      var dragHandle = closestFromTarget(rootEvent.target, '[data-drag-handle]');
      if (dragHandle) {
        startPopupDrag(rootEvent);
      }
    });

    root.addEventListener('click', function (rootEvent) {
      rootEvent.stopPropagation();
      var closeButton = closestFromTarget(rootEvent.target, '[data-close]');
      if (closeButton) {
        closePopup();
        return;
      }
      var tabButton = closestFromTarget(rootEvent.target, '[data-tab]');
      if (tabButton) {
        activeTab = tabButton.getAttribute('data-tab') || 'details';
        redraw();
        return;
      }
      var blockOrthogroupRow = closestFromTarget(rootEvent.target, '[data-block-og-id]');
      if (blockOrthogroupRow && kind === 'match') {
        feature.selected_block_orthogroup_id = blockOrthogroupRow.getAttribute('data-block-og-id') || '';
        redraw();
        return;
      }
      var copyTarget = closestFromTarget(rootEvent.target, '[data-copy-index]');
      if (copyTarget) {
        var index = Number(copyTarget.getAttribute('data-copy-index'));
        var copyPayload = Number.isFinite(index) ? copyValues[index] || null : null;
        var value = copyPayload ? copyPayload.text : '';
        var feedbackKey = copyPayload ? copyPayload.feedbackKey : '';
        Promise.resolve(copyText(value, copyTarget, feedbackKey)).catch(function () {});
        return;
      }
      var downloadTarget = closestFromTarget(rootEvent.target, '[data-download-index]');
      if (downloadTarget) {
        var downloadIndex = Number(downloadTarget.getAttribute('data-download-index'));
        var payload = Number.isFinite(downloadIndex) ? downloadValues[downloadIndex] : null;
        if (payload && payload.text) {
          downloadText(payload.filename, payload.text, payload.type);
        }
        return;
      }
      var matchFeatureRow = closestFromTarget(rootEvent.target, '[data-match-feature-id]');
      if (matchFeatureRow && kind === 'match') {
        var featureId = String(matchFeatureRow.getAttribute('data-match-feature-id') || '').trim();
        var matchedFeature = featureId ? featuresById.get(featureId) : null;
        if (matchedFeature) {
          openPopup(matchedFeature, rootEvent, 'feature');
        }
        return;
      }
    });

    root.addEventListener('wheel', function (rootEvent) {
      rootEvent.stopPropagation();
    }, { passive: true });

    ['mouseup', 'dblclick', 'touchstart', 'touchmove'].forEach(function (eventName) {
      root.addEventListener(eventName, function (rootEvent) {
        rootEvent.stopPropagation();
      }, { passive: eventName === 'touchstart' || eventName === 'touchmove' });
    });

    redraw();
    foreignObject.appendChild(root);
    svg.appendChild(foreignObject);
    popup = foreignObject;
    if (viewportControls) {
      svg.appendChild(viewportControls);
    }
    if (searchControls) {
      svg.appendChild(searchControls);
    }
    syncStandaloneOverlayOrder();
  }

  async function copyText(value, button, feedbackKey) {
    var text = String(value == null ? '' : value);
    var operationId = feedbackKey ? beginCopyFeedback(feedbackKey) : 0;
    var clipboard = null;
    try {
      clipboard = navigator.clipboard;
    } catch (error) {
      clipboard = null;
    }
    if (clipboard && clipboard.writeText) {
      try {
        await clipboard.writeText(text);
        if (feedbackKey) finishCopyFeedback(feedbackKey, operationId, 'success');
        else if (button) button.textContent = 'Copied';
        return 'copied';
      } catch (error) {
        // Fall back to a prompt below when clipboard permission is unavailable.
      }
    }
    try {
      if (typeof window.prompt !== 'function') throw new Error('Manual copy is unavailable.');
      window.prompt('Copy text', text);
      if (feedbackKey) finishCopyFeedback(feedbackKey, operationId, 'manual');
      return 'manual';
    } catch (error) {
      if (feedbackKey) finishCopyFeedback(feedbackKey, operationId, 'failure');
      return 'failed';
    }
  }

  function closestFeature(node) {
    while (node && node !== svg) {
      if (node.matches && node.matches(FEATURE_SELECTOR)) return node;
      node = node.parentNode;
    }
    return null;
  }

  function closestMatch(node) {
    while (node && node !== svg) {
      if (node.matches && node.matches(MATCH_SELECTOR)) return node;
      node = node.parentNode;
    }
    return null;
  }

  function closestAnnotation(node) {
    while (node && node !== svg) {
      if (node.matches && node.matches(ANNOTATION_SELECTOR)) return node;
      var frontOf = node.getAttribute ? node.getAttribute('data-gbdraw-region-label-for') : null;
      if (frontOf) {
        var owner = svg.ownerDocument.getElementById(frontOf);
        return owner && svg.contains(owner) && owner.matches(ANNOTATION_SELECTOR) ? owner : null;
      }
      node = node.parentNode;
    }
    return null;
  }

  setSvgViewRect(homeViewRect);
  setClassToken(svg, 'gbdraw-interactive-pan-enabled', true);
  setupStickyLegend();
  setupViewportControls();
  setupSearchControls();
  window.addEventListener('scroll', updateViewerOverlays, { passive: true });
  window.addEventListener('resize', scheduleViewportRefit);
  if (window.visualViewport) {
    window.visualViewport.addEventListener('scroll', updateViewerOverlays, { passive: true });
    window.visualViewport.addEventListener('resize', updateViewerOverlays, { passive: true });
  }
  scheduleInitialViewportRefresh();

  svg.addEventListener('mousedown', startCanvasPan);

  svg.addEventListener('wheel', function (event) {
    var factor = event.deltaY > 0 ? 1.15 : 0.87;
    zoomViewBy(factor, eventPoint(event));
    event.preventDefault();
  }, { passive: false });

  svg.addEventListener('mouseover', function (event) {
    if (popup && popup.contains(event.target)) return;
    if (closestSearchControls(event.target)) return;
    var featureElement = closestFeature(event.target);
    if (featureElement) {
      clearActiveMatchHover();
      var svgId = getElementFeatureId(featureElement);
      if (!svgId || !featureElementsById.has(svgId)) return;
      var feature = featuresById.get(svgId);
      var hoverKey = getFeatureHoverKey(svgId);
      if (activeHoverKey === hoverKey) {
        scheduleHoverPopup(feature, svgId, event);
        return;
      }
      if (activeHoverSvgId) {
        setHoverHighlight(activeHoverSvgId, false);
      }
      activeHoverSvgId = svgId;
      activeHoverKey = hoverKey;
      setHoverHighlight(svgId, true);
      scheduleHoverPopup(feature, svgId, event);
      return;
    }
    var matchElement = closestMatch(event.target);
    if (!matchElement) return;
    clearActiveFeatureHover();
    var matchId = getElementMatchId(matchElement);
    if (!matchId || !matchesById.has(matchId)) return;
    var match = matchesById.get(matchId);
    var matchHoverKey = getMatchHoverKey(matchElement);
    if (activeHoverMatchKey === matchHoverKey) {
      scheduleMatchHoverPopup(match, event);
      return;
    }
    clearActiveMatchHover();
    activeHoverMatchId = matchId;
    activeHoverMatchKey = matchHoverKey;
    setMatchHover(matchElement, true);
    scheduleMatchHoverPopup(match, event);
  });

  svg.addEventListener('mousemove', function (event) {
    if (popup && popup.contains(event.target)) {
      closeHoverPopup();
      return;
    }
    if (closestSearchControls(event.target) || closestViewportButton(event.target)) {
      closeHoverPopup();
      return;
    }
    var featureElement = closestFeature(event.target);
    if (featureElement) {
      var svgId = getElementFeatureId(featureElement);
      if (!svgId || !featureElementsById.has(svgId)) {
        closeHoverPopup();
        return;
      }
      scheduleHoverPopup(featuresById.get(svgId), svgId, event);
      return;
    }
    var matchElement = closestMatch(event.target);
    if (matchElement) {
      var matchId = getElementMatchId(matchElement);
      var match = matchesById.get(matchId);
      if (match) {
        scheduleMatchHoverPopup(match, event);
        return;
      }
    }
    closeHoverPopup();
  });

  svg.addEventListener('mouseout', function (event) {
    var featureElement = closestFeature(event.target);
    if (featureElement) {
      var svgId = getElementFeatureId(featureElement);
      if (!svgId || activeHoverSvgId !== svgId) return;
      var relatedFeature = closestFeature(event.relatedTarget);
      if (relatedFeature && getFeatureHoverKey(getElementFeatureId(relatedFeature)) === activeHoverKey) return;
      clearActiveFeatureHover();
      closeHoverPopup();
      return;
    }
    var matchElement = closestMatch(event.target);
    if (!matchElement) return;
    var matchId = getElementMatchId(matchElement);
    if (!matchId || activeHoverMatchId !== matchId) return;
    var relatedMatch = closestMatch(event.relatedTarget);
    if (relatedMatch && getMatchHoverKey(relatedMatch) === activeHoverMatchKey) return;
    clearActiveMatchHover();
    closeHoverPopup();
  });

  svg.addEventListener('pointerdown', function (event) {
    if (event.button !== 0 || event.isPrimary === false) return;
    var matchElement = closestMatch(event.target);
    if (!matchElement) {
      clearPendingMatch();
      return;
    }
    setPendingMatch(matchElement);
  });

  svg.addEventListener('pointerout', function (event) {
    if (!pendingMatchElement) return;
    var matchElement = closestMatch(event.target);
    if (matchElement !== pendingMatchElement) return;
    if (closestMatch(event.relatedTarget) === matchElement) return;
    clearPendingMatch();
  });

  window.addEventListener('pointerup', clearPendingMatch, true);
  window.addEventListener('pointercancel', clearPendingMatch, true);
  window.addEventListener('blur', clearPendingMatch);

  function activateMatch(matchElement, event) {
    var matchId = getElementMatchId(matchElement);
    var match = matchesById.get(matchId);
    if (!match) return false;
    clearPendingMatch();
    event.preventDefault();
    event.stopPropagation();
    closeHoverPopup();
    openPopup(match, event, 'match');
    setSelectedMatch(matchId);
    return true;
  }

  svg.addEventListener('click', function (event) {
    if (popup && popup.contains(event.target)) return;
    if (closestSearchControls(event.target)) return;
    if (suppressNextCanvasClick) {
      suppressNextCanvasClick = false;
      event.preventDefault();
      event.stopPropagation();
      return;
    }
    var annotationElement = closestAnnotation(event.target);
    if (annotationElement) {
      var annotation = annotationsByDomId.get(String(annotationElement.id || '').trim());
      if (!annotation) return;
      event.preventDefault();
      event.stopPropagation();
      closeHoverPopup();
      openPopup(annotation, event, 'annotation');
      return;
    }
    var featureElement = closestFeature(event.target);
    if (!featureElement) {
      var matchElement = closestMatch(event.target);
      if (!matchElement) {
        closeHoverPopup();
        closePopup();
        return;
      }
      activateMatch(matchElement, event);
      return;
    }
    var svgId = getElementFeatureId(featureElement);
    var feature = featuresById.get(svgId);
    if (!feature) return;
    var matchIndex = searchState.matches.indexOf(svgId);
    if (matchIndex !== -1) {
      setActiveMatch(matchIndex, { center: false });
    }
    event.preventDefault();
    event.stopPropagation();
    closeHoverPopup();
    openPopup(feature, event, 'feature');
  });

  svg.addEventListener('keydown', function (event) {
    if (event.key !== 'Enter' && event.key !== ' ') return;
    var matchElement = closestMatch(event.target);
    if (!matchElement) return;
    activateMatch(matchElement, event);
  });

  document.addEventListener('keydown', function (event) {
    if (event.key === 'Escape') {
      closeHoverPopup();
      closePopup();
      stopCanvasPan();
    }
  });
}());
`;
