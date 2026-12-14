// @ts-check
/** @import { DrawingState } from '../state.js' */
/** @import { ChangeTrackLayout, ChangeTrackVisibility, RowEditedStack } from './track-slot-edits.js' */
import {
  DEPTH_FILES_CHANGE,
  activeDepthTrackIndices,
  depthTrackConfigForEdit,
  depthTrackEditDefaults,
  depthSourceLoss,
  depthTrackMatrixWidth,
  nextDepthSlotTrackIndex,
  leavesOnDepthSeriesRemoval,
  reconcileManagedDepthSlots,
  reindexDepthSlots,
  shownAfterSourceChange
} from '../services/depth-track-state.js';
import { resolveTrackSlotSkewColorValue } from './track-slot-colors.js';
import {
  ANNOTATION_MARKS,
  featuresReservedHeightPx,
  findTrackSlotGeometry,
  formatPxAuto,
  isAnnotationMark,
  isManualSlotValue,
  normalizeOptionalText,
  overlayFollowsNote
} from '../services/track-slot-display.js';
import { featureSlotEdits, placingRowSetters, stackRowEdits, trackLayoutWithVisibility } from './track-slot-edits.js';
import { draftDrawsDepth } from '../services/track-legend-rows.js';
import { msg, t, tm } from '../utils/i18n.js';
import { errorText } from '../utils/error-text.js';
import { featureDensityTrackIds, nextFeatureDensitySlotTrack } from '../services/feature-density-tracks.js';
import { OVERLAY_ANNOTATION_PARAMS, annotationSetForNewRow, annotationSetIdsOf, automaticAnnotationTrackSlots, axisIndexAfterReconcile, axisIndexAfterRowRemoval, axisIndexAfterRowsLeave, buildsTrackStackFromSimpleControls, clampTrackAxisIndex, nextCopyId, nextNumberedId, overlayAnnotationZ, paramsKeptOnRendererChange, parseOptionalPixel, placesTrackStack, prependMissingAnnotationTrackSlots, setOverlayAnnotationParam, trackAddBlockReason, turnedOffTrackStack, validateCustomTrackPlan } from '../services/track-slot-validation.js';
/** @import { OverlaySlotReference } from '../services/track-slot-validation.js' */

import {
  applyLinearTrackOrderPlacements,
  cloneParams,
  createDefaultLinearTrackSlots,
  DEFAULT_SLOT_IDS,
  defaultSlot,
  effectiveLinearSlotPlacement,
  enforceSingleLinearOnAxisSlot,
  inferLinearTrackAxisIndexFromSlots,
  linearStacksNoSessionSaved,
  linearTrackAxisIndexOf,
  normalizeColorParam,
  normalizeLinearTrackSlots,
  normalizeNt,
  normalizePlacement,
  normalizeRenderer,
  normalizeTrackIndex,
  RENDERER_ALIASES,
  resolveLinearTrackAxisIndex,
  LINEAR_TRACK_RENDERERS as SUPPORTED_RENDERERS,
  syncLinearSlotPlacementFromSide,
  syncLinearSlotsFromAxisIndex
} from '../services/linear-track-slot-model.js';
/** @import { DefaultLinearTrackSlotsOptions, LinearSlotPlacementInput, LinearTrackSlot, LinearTrackSlotInput } from '../services/linear-track-slot-model.js' */
/**
 * What a stack built from the simple controls draws besides them: the Overview button's stack draws no features row
 * and Overview's GC content height (app/overview-preset.js).
 * @typedef {Pick<DefaultLinearTrackSlotsOptions, 'showFeatures' | 'gcHeight'>} LinearStackControls
 */
/** @import { DepthFileSlots, DepthSourceChange } from '../services/depth-track-state.js' */
/** @import { FeatureDensityRowEdit } from '../services/feature-density-tracks.js' */

/**
 * A slot row the editor reads: the rows of `adv.linear_track_slots` are drafts, and the guards below treat a missing row as absent.
 * @typedef {LinearTrackSlot | null | undefined} OptionalLinearSlot
 */

/**
 * A row of the Linear stack: the Axis marker, or a slot.
 * @typedef {{ kind: string, key: string } | { kind: string, slot: OptionalLinearSlot, index: number, onAxis: boolean }} LinearStackEntry
 */

const UI_RENDERERS = SUPPORTED_RENDERERS.slice();

/** @type {Record<string, string>} */
const RENDERER_LABELS = {
  features: msg('Features'),
  dinucleotide_content: msg('Dinucleotide content'),
  dinucleotide_skew: msg('Dinucleotide skew'),
  depth: msg('Depth'),
  feature_density: msg('Feature density'),
  annotations: msg('Annotations'),
  spacer: msg('Spacer')
};

const STACK_ENTRY_AXIS = 'axis';
const STACK_ENTRY_SLOT = 'slot';
const ESTIMATED_LINEAR_GC_HEIGHT_PX = 20;
const ESTIMATED_LINEAR_DEPTH_HEIGHT_PX = 10;
const ESTIMATED_LINEAR_DEPTH_SPACING_PX = 8;

/** The Depth series a Linear drawing's rows hold. @param {{ linearSeqs: readonly { depth?: DepthFileSlots }[] }} drawing */
const linearAvailableDepthTrackCountForDrawing = (drawing) => (
  depthTrackMatrixWidth(drawing.linearSeqs.map((seq) => seq.depth))
);

/**
 * The rows Reset builds: the Region Annotation sets' rows first, as Python
 * places a set without a stack (D-35), then the default rows.
 * @param {DrawingState} drawing
 * @param {LinearStackControls} [controls] What the stack draws besides the simple controls (Overview's).
 */
const defaultLinearStackSlots = (drawing, controls = {}) => {
  // One Depth row per loaded Depth series; Show Depth is not an input (TK-10).
  const depthTrackCount = linearAvailableDepthTrackCountForDrawing(drawing);
  return [
    ...automaticAnnotationTrackSlots(drawing.annotationSets, 'linear'),
    ...createDefaultLinearTrackSlots({
      showDepth: depthTrackCount > 0,
      depthTrackCount,
      showGc: Boolean(drawing.form.show_gc),
      showSkew: Boolean(drawing.form.show_skew),
      nt: drawing.adv.nt,
      trackLayout: drawing.form.linear_track_layout,
      featureDensityTrackIds: featureDensityTrackIds(drawing.adv),
      ...controls
    })
  ];
};

/**
 * Builds the stack the simple controls draw into `drawing` (Reset), placed about the index its rows read as. The
 * Overview button builds its stack here with its `controls` (app/overview-preset.js).
 * @param {DrawingState} drawing @param {LinearStackControls} [controls]
 */
export const resetLinearStack = (drawing, controls = {}) => {
  const slots = normalizeLinearTrackSlots(defaultLinearStackSlots(drawing, controls), drawing.adv.nt, drawing.form.linear_track_layout);
  const axis = inferLinearTrackAxisIndexFromSlots(slots);
  syncLinearSlotsFromAxisIndex(slots, axis);
  drawing.adv.linear_track_slots_axis_index = enforceSingleLinearOnAxisSlot(slots, axis);
  drawing.adv.linear_track_slots.splice(0, drawing.adv.linear_track_slots.length, ...slots);
};

/** @param {{ linearSeqs: readonly { depth?: DepthFileSlots }[] }} drawing */
const linearSourcedDepthTrackIndexesForDrawing = (drawing) => (
  activeDepthTrackIndices(drawing.linearSeqs.map((seq) => seq.depth))
);

/** @param {(LinearTrackSlotInput | null | undefined)[] | null | undefined} slots @param {unknown} renderer */
export const hasEnabledLinearTrackRenderer = (slots, renderer) => {
  const normalizedRenderer = normalizeRenderer(renderer);
  return normalizeLinearTrackSlots(slots).some(
    (slot) => slot.enabled !== false && slot.renderer === normalizedRenderer
  );
};

/** @param {(LinearTrackSlotInput | null | undefined)[] | null | undefined} slots @param {number | null} [axisIndex] */
export const linearTrackAxisIndexForEnabledSlots = (slots, axisIndex = null) => {
  const normalizedSlots = Array.isArray(slots) ? slots : [];
  const resolvedAxis = resolveLinearTrackAxisIndex(normalizedSlots, axisIndex);
  return normalizedSlots
    .slice(0, resolvedAxis)
    .filter((slot) => slot?.enabled !== false)
    .length;
};

/** @param {LinearTrackSlotInput | null | undefined} slot @param {{ includeEnabled?: boolean, includeSide?: boolean }} [options] */
export const buildLinearTrackSlotSpec = (slot, { includeEnabled = false, includeSide = true } = {}) => {
  const normalized = normalizeLinearTrackSlots([slot])[0];
  if (!normalized) return '';
  const parts = [];
  if (includeEnabled && normalized.enabled === false) parts.push('enabled=false');
  if (normalized.side && (includeSide || normalized.side === 'overlay')) {
    parts.push(`side=${normalized.side}`);
  }
  const height = parseOptionalPixel(normalized.height, `Linear track '${normalized.id}' height`, { allowZero: false });
  const spacing = parseOptionalPixel(normalized.spacing, `Linear track '${normalized.id}' spacing`, { allowZero: true });
  if (height !== null) parts.push(`h=${height}px`);
  if (spacing !== null) parts.push(`spacing=${spacing}px`);
  if (Number(normalized.z) !== 0) parts.push(`z=${Number(normalized.z)}`);
  const params = cloneParams(normalized.params);
  if (normalized.renderer === 'depth') {
    const trackIndex = normalizeTrackIndex(params.track_index);
    parts.push(`track_index=${trackIndex === null ? 0 : trackIndex}`);
  }
  if (normalized.renderer === 'feature_density' && normalizeOptionalText(params.track)) {
    parts.push(`track=${String(params.track).trim()}`);
  }
  if (normalized.renderer === 'dinucleotide_content' || normalized.renderer === 'dinucleotide_skew') {
    parts.push(`nt=${normalizeNt(params.nt)}`);
    if (normalized.renderer === 'dinucleotide_skew') {
      if (normalizeOptionalText(params.positive_color)) {
        parts.push(`positive_color=${String(params.positive_color).trim()}`);
      }
      if (normalizeOptionalText(params.negative_color)) {
        parts.push(`negative_color=${String(params.negative_color).trim()}`);
      }
    }
  }
  if (normalized.renderer === 'annotations') {
    if (Array.isArray(params.marks) && params.marks.length > 0) {
      parts.push(`marks=${params.marks.join('|')}`);
    }
    ['set_id', 'lane_gap_px', 'padding_px', 'overflow', 'anchor_slot', 'to_slot', 'layer'].forEach((key) => {
      if (normalizeOptionalText(params[key])) parts.push(`${key}=${String(params[key]).trim()}`);
    });
    parts.push(`show_labels=${params.show_labels === false ? 'false' : 'true'}`);
    if (params.cover_anchor === true) parts.push('cover_anchor=true');
  }
  if (normalizeOptionalText(params.legend_label)) {
    parts.push(`legend_label=${String(params.legend_label).trim()}`);
  }
  const suffix = parts.length > 0 ? `@${parts.join(',')}` : '';
  return `${normalized.id}:${normalized.renderer}${suffix}`;
};

/** @param {OptionalLinearSlot | LinearTrackSlotInput} slot */
const hasBlankLinearSlotGeometry = (slot) => (
  normalizeOptionalText(slot?.height) === null &&
  normalizeOptionalText(slot?.spacing) === null &&
  Number(slot?.z || 0) === 0
);

/** @param {unknown} target @param {unknown} source @returns {unknown} */
const replaceObjectContents = (target, source) => {
  if (
    !target || typeof target !== 'object' || Array.isArray(target) ||
    !source || typeof source !== 'object' || Array.isArray(source)
  ) {
    return source;
  }
  Object.keys(target).forEach((key) => {
    // The guard above leaves a non-array object in both.
    if (!Object.prototype.hasOwnProperty.call(source, key)) delete /** @type {Record<string, unknown>} */ (target)[key];
  });
  Object.assign(target, source);
  return target;
};

// The Axis index the stack reads as; a read writes nothing, so it places no stack (OV-3696).
/** @param {DrawingState} drawing @param {LinearSlotPlacementInput[]} slots */
const currentLinearAxisIndex = (drawing, slots) => (
  clampTrackAxisIndex(drawing.adv.linear_track_slots_axis_index, slots.length) ?? inferLinearTrackAxisIndexFromSlots(slots)
);
/** The Linear stack as an edit of its rows places it (`stackRowEdits`, OV-3926). @type {RowEditedStack} */
const ROW_EDITED_STACK = {
  key: 'linear',
  readsAs: (drawing) => currentLinearAxisIndex(drawing, drawing.adv.linear_track_slots),
  place: (drawing, placed) => Object.assign(drawing.adv, placed)
};

// An edit of the stack pins the index it reads, which places the stack.
/** @param {DrawingState} drawing @param {LinearSlotPlacementInput[]} slots */
const axisIndexForCurrentLinearSlots = (drawing, slots) => {
  const axis = currentLinearAxisIndex(drawing, slots);
  drawing.adv.linear_track_slots_axis_index = axis;
  return axis;
};

/**
 * The stack normalized and, when `place`, placed: the sides its Axis index gives, the index pinned. Every edit of the
 * stack places it; `refreshCurrentSlots` serves the changes that are no edit of it.
 * @param {DrawingState} drawing
 * @param {boolean} [place]
 */
const normalizeCurrentSlots = (drawing, place = true) => {
  const normalized = normalizeLinearTrackSlots(drawing.adv.linear_track_slots, drawing.adv.nt, drawing.form.linear_track_layout);
  if (place) {
    const axis = axisIndexForCurrentLinearSlots(drawing, normalized);
    syncLinearSlotsFromAxisIndex(normalized, axis);
    drawing.adv.linear_track_slots_axis_index = enforceSingleLinearOnAxisSlot(
      normalized,
      axis
    );
  }
  const identityPreserving = normalized.map((slot, index) => (
    replaceObjectContents(drawing.adv.linear_track_slots[index], slot)
  ));
  drawing.adv.linear_track_slots.splice(
    0,
    drawing.adv.linear_track_slots.length,
    ...identityPreserving
  );
};

// A change that is no edit of the stack (a Depth source, a feature density track, a read) normalizes the stack and
// places only a placed one, so a stack nobody placed stays as a new drawing holds it and as the Load gives it back
// (`placesTrackStack`, OV-3696); an unset index of a placed one stays unset while the rows read as it
// (`axisIndexAfterReconcile`).
/** @param {DrawingState} drawing */
const refreshCurrentSlots = (drawing) => {
  const stored = drawing.adv.linear_track_slots_axis_index;
  normalizeCurrentSlots(drawing, placesTrackStack(drawing.adv, 'linear'));
  drawing.adv.linear_track_slots_axis_index = axisIndexAfterReconcile(stored, drawing.adv.linear_track_slots_axis_index,
    inferLinearTrackAxisIndexFromSlots(drawing.adv.linear_track_slots));
};

/**
 * Changes a Linear drawing's stack rows for a feature density track (the Feature density section,
 * app/feature-density-tracks.js) through the feature placement transition, as this editor's own edits go (R10):
 * `edit` changes the rows, and `normalize` runs the editor's normalizer after it.
 * @param {ChangeTrackLayout} changeTrackLayout
 * @param {DrawingState} drawing
 * @param {FeatureDensityRowEdit} edit
 * @param {(drawing: DrawingState) => void} normalize
 */
export const editLinearFeatureDensityRows = (changeTrackLayout, drawing, edit, normalize) => changeTrackLayout(() => {
  drawing.adv.linear_track_slots_axis_index = edit(drawing.adv.linear_track_slots, drawing.adv.linear_track_slots_axis_index);
  normalize(drawing);
});

/**
 * @typedef {object} LinearTrackSlotEditorOptions
 * @property {Record<string, any>} state the Web state; its shape belongs to `state.js`
 * @property {ChangeTrackLayout} [changeTrackLayout] R10 port (default: apply directly)
 * @property {ChangeTrackVisibility} [changeTrackVisibility] The Legend port every stack edit runs in: a drawn track
 *   the edit hides or shows again takes its Legend rows with it (OV-1198; default: apply directly).
 */

/**
 * The stack after managed rows left it or joined it: `nextSlots` are the rows that stay, `leaves` names the rows that
 * leave, read on the rows before the change (by default the rows `nextSlots` does not hold; a change that copies the
 * rows names them itself), and `newSlots` go after them. A placed Axis index is lowered by the rows
 * that leave before it (`axisIndexAfterRowsLeave`), so no other row crosses the Axis (R10); an unset one stays unset,
 * so a stack nobody placed stays unplaced (OV-3696). The caller normalizes the stack after it.
 * @param {DrawingState} drawing @param {LinearTrackSlot[]} nextSlots @param {LinearTrackSlot[]} [newSlots]
 * @param {(slot: LinearTrackSlot) => boolean} [leaves]
 */
const commitManagedLinearSlots = (drawing, nextSlots, newSlots = [], leaves = (slot) => !nextSlots.includes(slot)) => {
  /** @type {LinearTrackSlot[]} */
  const slots = drawing.adv.linear_track_slots;
  const axis = clampTrackAxisIndex(drawing.adv.linear_track_slots_axis_index, slots.length);
  if (axis !== null) drawing.adv.linear_track_slots_axis_index = axisIndexAfterRowsLeave(slots, axis, leaves);
  slots.splice(0, slots.length, ...nextSlots, ...newSlots);
};

// Removing Depth series `removedIndex` takes its managed rows out of the stack and gives the rows of the later series
// their new index (`reindexDepthSlots`), committed as a reconcile commits its rows (`commitManagedLinearSlots`); the
// Depth source change that removes the series normalizes the stack after it.
/** @param {DrawingState} drawing @param {number} removedIndex @param {number} keptSeries */
const removeLinearDepthSeriesRows = (drawing, removedIndex, keptSeries) => commitManagedLinearSlots(
  drawing,
  // The reindexed rows are the drawing's own rows, copied (R13: the service types them as DepthSlotRow).
  /** @type {LinearTrackSlot[]} */ (reindexDepthSlots({ slots: drawing.adv.linear_track_slots, removedIndex, activeCount: keptSeries })),
  [],
  leavesOnDepthSeriesRemoval({ removedIndex, activeCount: keptSeries })
);

// `changeTrackLayout` is the feature placement owner's transition, injected as
// a port (R10, Q3, R13): every stack edit that can change the feature slot
// runs through it.
/**
 * @param {LinearTrackSlotEditorOptions} options
 */
export const createLinearTrackSlotEditor = ({
  state, changeTrackLayout = (apply) => apply(), changeTrackVisibility = (change) => change()
}) => {
  /** @type {WeakMap<LinearTrackSlot, string>} */
  const editorKeys = new WeakMap();
  let nextEditorKey = 1;
  /** @param {OptionalLinearSlot} slot */
  const linearTrackSlotEditorKey = (slot) => {
    if (!slot || typeof slot !== 'object') return 'linear-slot-invalid';
    let key = editorKeys.get(slot);
    if (!key) {
      key = `linear-editor-slot-${nextEditorKey}`;
      nextEditorKey += 1;
      editorKeys.set(slot, key);
    }
    return key;
  };

  const linearTrackRenderers = UI_RENDERERS.slice();
  /** @param {unknown} renderer */
  const linearTrackRendererLabel = (renderer) => tm(RENDERER_LABELS[normalizeRenderer(renderer)] || String(renderer || ''));
  /** @param {DrawingState} drawing */
  const annotationSetIds = (drawing) => annotationSetIdsOf(drawing.annotationSets);

  /** @param {DrawingState} drawing */
  const linearTrackValidationPlan = (drawing) => validateCustomTrackPlan({
    mode: 'linear',
    slots: drawing.adv.linear_track_slots,
    axisIndex: linearTrackAxisIndexOf(drawing.adv.linear_track_slots, drawing.adv.linear_track_slots_axis_index),
    trackType: drawing.form.linear_track_layout,
    depthTrackCount: linearAvailableDepthTrackCountForDrawing(drawing),
    depthSourcedTrackIndexes: linearSourcedDepthTrackIndexesForDrawing(drawing),
    annotationSetIds: annotationSetIds(drawing),
    featureDensityTracks: drawing.adv.feature_density_tracks,
    conservationSeries: []
  });

  // The shown drawing when it is a Linear one, else null: a template or
  // computed helper may run while a Circular drawing is shown and then returns
  // its neutral value. Resolved at each read, never cached.
  /** @returns {DrawingState | null} */
  const shownLinearDrawing = () => {
    const drawing = state.activeDrawing();
    return drawing.mode === 'linear' ? drawing : null;
  };
  const { rowEdited: linearTrackRowEdited, rowGroupEvent: linearTrackRowGroupEvent } = stackRowEdits(
    trackLayoutWithVisibility(changeTrackLayout, changeTrackVisibility), shownLinearDrawing, ROW_EDITED_STACK
  );

  /** @param {OptionalLinearSlot} slot @param {unknown} [index] */
  const linearTrackSlotIssue = (slot, index = null) => {
    const drawing = shownLinearDrawing();
    if (drawing === null) return '';
    const resolvedIndex = Number.isInteger(Number(index))
      ? Number(index)
      : drawing.adv.linear_track_slots.findIndex((/** @type {unknown} */ candidate) => candidate === slot);
    if (resolvedIndex < 0) return '';
    return errorText((linearTrackValidationPlan(drawing).rowIssues.get(resolvedIndex) || [])
      .flatMap((issue) => issue.parts));
  };

  /** The plan's issues, each shown as `errorText(issue.parts)` and keyed by its code (codes do not repeat). */
  const linearTrackGlobalIssues = () => {
    const drawing = shownLinearDrawing();
    return drawing === null ? [] : linearTrackValidationPlan(drawing).globalIssues;
  };

  /**
   * The slots an Overlay annotation row may name: for its anchor, every
   * enabled slot with a band; for Extend to, the same without its anchor.
   * @param {DrawingState} drawing
   * @param {OptionalLinearSlot} [slot]
   * @param {OverlaySlotReference} [key]
   */
  const anchorOptionsOf = (drawing, slot = null, key = 'anchor_slot') => (
    drawing.adv.linear_track_slots
      .filter((/** @type {OptionalLinearSlot} */ candidate) => (
        candidate &&
        candidate !== slot &&
        candidate.enabled !== false &&
        !['annotations', 'spacer'].includes(normalizeRenderer(candidate.renderer)) &&
        String(candidate.id || '').trim() &&
        (key !== 'to_slot' || String(candidate.id).trim() !== String(slot?.params?.anchor_slot || '').trim())
      ))
      .map((/** @type {LinearTrackSlot} */ candidate) => ({ // the filter above drops a missing row
        id: String(candidate.id).trim(),
        label: `${String(candidate.id).trim()} · ${linearTrackRendererLabel(candidate.renderer)}`
      }))
  );

  /** @param {OptionalLinearSlot} [slot] @param {OverlaySlotReference} [key] */
  const linearAnnotationAnchorOptions = (slot = null, key = 'anchor_slot') => {
    const drawing = shownLinearDrawing();
    return drawing === null ? [] : anchorOptionsOf(drawing, slot, key);
  };

  /** @param {OptionalLinearSlot} slot @param {OverlaySlotReference} [key] */
  const linearAnnotationAnchorIsKnown = (slot, key = 'anchor_slot') => {
    const reference = String(slot?.params?.[key] || '').trim();
    return !reference || linearAnnotationAnchorOptions(slot, key).some((/** @type {{ id: string }} */ option) => option.id === reference);
  };

  /**
   * A row placed on Overlay keeps a valid anchor or takes the only one offered,
   * and the z its layer needs (OV-1297).
   * @param {DrawingState} drawing The drawing whose slot it is.
   * @param {OptionalLinearSlot} slot
   */
  const bindOnlyLinearAnnotationAnchor = (drawing, slot) => {
    if (!slot || normalizeRenderer(slot.renderer) !== 'annotations') return;
    slot.params = cloneParams(slot.params);
    const options = anchorOptionsOf(drawing, slot);
    const current = String(slot.params.anchor_slot || '').trim();
    if (!options.some((/** @type {{ id: string }} */ option) => option.id === current)) {
      if (options.length === 1) slot.params.anchor_slot = options[0].id;
      else delete slot.params.anchor_slot;
    }
    slot.z = overlayAnnotationZ(slot, drawing.adv.linear_track_slots);
  };

  /**
   * The Layer, anchor and Extend to selects of an Overlay annotation row (OV-1297).
   * @param {OptionalLinearSlot} slot
   * @param {OverlaySlotReference | 'layer'} key
   * @param {unknown} value
   */
  const setLinearOverlayAnnotationParam = (slot, key, value) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    if (!slot || normalizeRenderer(slot.renderer) !== 'annotations') return;
    setOverlayAnnotationParam(slot, drawing.adv.linear_track_slots, key, value);
  };

  /** Why Add track cannot add this renderer, or '' (OV-1254). @param {DrawingState} drawing @param {unknown} renderer */
  const addBlockReasonOf = (drawing, renderer) => {
    const normalizedRenderer = normalizeRenderer(renderer, 'spacer');
    return trackAddBlockReason(normalizedRenderer, {
      supported: true,
      annotationSetCount: annotationSetIds(drawing).length,
      depthSeriesCount: linearAvailableDepthTrackCountForDrawing(drawing),
      featureDensityTrackCount: drawing.adv.feature_density_tracks.length,
      featuresRowEnabled: drawing.adv.linear_track_slots.some((/** @type {OptionalLinearSlot} */ slot) => (
        slot?.enabled !== false && normalizeRenderer(slot?.renderer) === 'features'
      ))
    });
  };

  /** @param {unknown} renderer */
  const linearTrackAddBlockReason = (renderer) => {
    const drawing = shownLinearDrawing();
    return drawing === null ? '' : addBlockReasonOf(drawing, renderer);
  };

  /** @param {unknown} renderer */
  const canAddLinearTrackRenderer = (renderer) => {
    const drawing = shownLinearDrawing();
    return drawing !== null && addBlockReasonOf(drawing, renderer) === '';
  };

  // Duplicate shares the availability of the other row controls (GX-01).
  /** @param {DrawingState} drawing @param {OptionalLinearSlot} slot */
  const duplicableSlotOf = (drawing, slot) => {
    if (!slot || state.sessionOperationAvailability?.()) return false;
    if (slot.enabled === false) return true;
    const renderer = normalizeRenderer(slot.renderer);
    if (renderer === 'features') return false;
    if (renderer === 'annotations') return annotationSetIds(drawing).length > 0;
    if (renderer === 'depth') return linearAvailableDepthTrackCountForDrawing(drawing) > 0;
    if (renderer === 'feature_density') return drawing.adv.feature_density_tracks.length > 0;
    return true;
  };

  /** @param {OptionalLinearSlot} slot */
  const canDuplicateLinearTrackSlot = (slot) => {
    const drawing = shownLinearDrawing();
    return drawing !== null && duplicableSlotOf(drawing, slot);
  };

  /** @param {OptionalLinearSlot} slot @param {string} mark */
  const linearAnnotationMarkSelected = (slot, mark) => {
    const selected = Array.isArray(slot?.params?.marks)
      ? slot.params.marks.map((/** @type {unknown} */ value) => String(value).trim().toLowerCase()).filter(Boolean)
      : [];
    return selected.length === 0 || selected.includes(mark);
  };

  /** @param {OptionalLinearSlot} slot @param {string} mark @param {unknown} checked */
  const setLinearAnnotationMarkSelected = (slot, mark, checked) => {
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    if (!slot || normalizeRenderer(slot.renderer) !== 'annotations' || !isAnnotationMark(mark)) return;
    slot.params = cloneParams(slot.params);
    const current = Array.isArray(slot.params.marks) && slot.params.marks.length > 0
      ? Array.from(new Set(slot.params.marks.map((/** @type {unknown} */ value) => String(value).trim().toLowerCase())))
      : [...ANNOTATION_MARKS];
    const next = checked
      ? Array.from(new Set([...current, mark]))
      : current.filter((/** @type {string} */ value) => value !== mark);
    if (next.length === 0 || next.length === ANNOTATION_MARKS.length) delete slot.params.marks;
    else slot.params.marks = next;
  };

  /** @param {OptionalLinearSlot} slot @param {string} field @param {number} defaultValue */
  const linearAnnotationNumberValue = (slot, field, defaultValue) => {
    const raw = slot?.params?.[field];
    return raw === null || raw === undefined || raw === '' ? defaultValue : raw;
  };

  /** @param {OptionalLinearSlot} slot @param {string} field @param {unknown} value @param {number} defaultValue */
  const setLinearAnnotationNumber = (slot, field, value, defaultValue) => {
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    if (!slot || normalizeRenderer(slot.renderer) !== 'annotations') return;
    slot.params = cloneParams(slot.params);
    const numeric = Number(value);
    if (value === null || value === undefined || value === '' || (Number.isFinite(numeric) && numeric === defaultValue)) {
      delete slot.params[field];
    } else {
      slot.params[field] = numeric;
    }
  };

  /** @param {OptionalLinearSlot} slot */
  const linearAnnotationCoverAnchor = (slot) => slot?.params?.cover_anchor === true;

  /** @param {OptionalLinearSlot} slot @param {unknown} checked */
  const setLinearAnnotationCoverAnchor = (slot, checked) => {
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    if (!slot || normalizeRenderer(slot.renderer) !== 'annotations') return;
    slot.params = cloneParams(slot.params);
    if (checked) slot.params.cover_anchor = true;
    else delete slot.params.cover_anchor;
  };

  /** @param {DrawingState} drawing */
  const normalizedSlotsForCurrentState = (drawing) => applyLinearTrackOrderPlacements(
    drawing.adv.linear_track_slots,
    drawing.adv.linear_track_slots_axis_index,
    drawing.adv.nt,
    drawing.form.linear_track_layout
  );


  const resetLinearTrackSlotsFromSimpleControls = () => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    resetLinearStack(drawing);
  };

  /** @param {unknown} enabled */
  const setLinearTrackSlotsEnabled = (enabled) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    // Turned off, a stack the request drew stays placed about the index Generate placed it about (OV-3926).
    if (!enabled) return void Object.assign(drawing.adv, turnedOffTrackStack(drawing.adv, 'linear',
      linearTrackAxisIndexOf(drawing.adv.linear_track_slots, drawing.adv.linear_track_slots_axis_index)));
    const rebuild = buildsTrackStackFromSimpleControls(drawing.adv, 'linear',
      linearStacksNoSessionSaved(drawing.adv.nt, drawing.form.linear_track_layout));
    drawing.adv.linear_track_slots_enabled = true;
    // A stack nobody arranged is built from the simple controls (OV-3174, OV-3926).
    if (rebuild) return resetLinearTrackSlotsFromSimpleControls();
    // The stack it turns on holds the rows of the Region Annotation sets it does not name (D-35).
    drawing.adv.linear_track_slots_axis_index = prependMissingAnnotationTrackSlots(drawing.adv.linear_track_slots,
      axisIndexForCurrentLinearSlots(drawing, drawing.adv.linear_track_slots),
      drawing.annotationSets, 'linear', (added) => normalizeLinearTrackSlots(added, drawing.adv.nt, drawing.form.linear_track_layout));
  };

  /** @param {DrawingState} drawing @param {string} renderer */
  const nextLinearTrackSlotId = (drawing, renderer) => nextNumberedId(DEFAULT_SLOT_IDS[renderer] || 'slot', drawing.adv.linear_track_slots);

  /**
   * @param {unknown} [renderer]
   * @param {string | null} [setId] The set a new Annotations row draws: '' for none yet (the row asks for one), null
   *   for the first set no row names (`annotationSetForNewRow`; the root asks when every set has a row).
   */
  const addLinearTrackSlot = (renderer = 'spacer', setId = null) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    const normalizedRenderer = normalizeRenderer(renderer, 'spacer');
    if (addBlockReasonOf(drawing, normalizedRenderer) !== '') return;
    normalizeCurrentSlots(drawing);
    const slot = defaultSlot(normalizedRenderer, {
      id: nextLinearTrackSlotId(drawing, normalizedRenderer),
      side: normalizedRenderer === 'spacer' ? 'below' : undefined,
      height: normalizedRenderer === 'spacer' ? '12px' : '',
      params: normalizedRenderer === 'annotations'
        ? {
            set_id: setId ?? annotationSetForNewRow(drawing.adv.linear_track_slots, drawing.annotationSets) ?? '',
            overflow: 'error',
            show_labels: true,
            layer: 'foreground'
          }
        : {}
    });
    if (normalizedRenderer === 'depth') {
      slot.params.track_index = nextDepthSlotTrackIndex(drawing.adv.linear_track_slots, linearAvailableDepthTrackCountForDrawing(drawing));
    } else if (normalizedRenderer === 'feature_density') {
      slot.params.track = nextFeatureDensitySlotTrack(drawing.adv.feature_density_tracks, drawing.adv.linear_track_slots);
    }
    drawing.adv.linear_track_slots.push(slot);
    normalizeCurrentSlots(drawing);
  };

  /** @param {unknown} index */
  const duplicateLinearTrackSlot = (index) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    normalizeCurrentSlots(drawing);
    const idx = Number(index);
    const source = drawing.adv.linear_track_slots[idx];
    if (!source) return;
    if (!canDuplicateLinearTrackSlot(source)) return;
    const copy = {
      ...source,
      id: nextCopyId(String(source.id || '') || nextLinearTrackSlotId(drawing, normalizeRenderer(source.renderer)), drawing.adv.linear_track_slots),
      params: cloneParams(source.params)
    };
    drawing.adv.linear_track_slots.splice(idx + 1, 0, copy);
    const axis = axisIndexForCurrentLinearSlots(drawing, drawing.adv.linear_track_slots);
    if (idx < axis) drawing.adv.linear_track_slots_axis_index = axis + 1;
    normalizeCurrentSlots(drawing);
  };

  /**
   * @param {OptionalLinearSlot} slot @param {unknown} enabled
   * @param {(() => void) | Event} [turnOffReaching] Turns off the rows that start at or extend to it
   *   (`askTrackHide`); a template's trailing event never arrives (`featureSlotEdits` takes it).
   */
  const setLinearTrackSlotEnabled = (slot, enabled, turnOffReaching) => {
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    if (!slot) return;
    slot.enabled = Boolean(enabled);
    if (typeof turnOffReaching === 'function') turnOffReaching();
  };

  /**
   * @param {unknown} index
   * @param {(() => void) | Event} [turnOffReaching] Turns off the rows that start at or extend to it
   *   (`askTrackHide`); a template's trailing event never arrives (`featureSlotEdits` takes it).
   */
  const removeLinearTrackSlot = (index, turnOffReaching) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    normalizeCurrentSlots(drawing);
    const idx = Number(index);
    if (!Number.isInteger(idx) || idx < 0 || idx >= drawing.adv.linear_track_slots.length) return;
    const axis = /** @type {number} */ (axisIndexAfterRowRemoval(drawing.adv.linear_track_slots, axisIndexForCurrentLinearSlots(drawing, drawing.adv.linear_track_slots), idx));
    drawing.adv.linear_track_slots.splice(idx, 1);
    drawing.adv.linear_track_slots_axis_index = Math.min(axis, drawing.adv.linear_track_slots.length);
    if (typeof turnOffReaching === 'function') turnOffReaching();
    normalizeCurrentSlots(drawing);
  };

  /** @param {DrawingState} drawing @param {unknown} fromIndex @param {unknown} toIndex */
  const wouldLinearTrackSlotMoveCrossAxis = (drawing, fromIndex, toIndex) => {
    const from = Number(fromIndex);
    const to = Number(toIndex);
    const normalized = normalizedSlotsForCurrentState(drawing);
    if (
      !Number.isInteger(from) ||
      !Number.isInteger(to) ||
      from < 0 ||
      to < 0 ||
      from >= normalized.length ||
      to >= normalized.length ||
      from === to
    ) {
      return true;
    }

    const axis = currentLinearAxisIndex(drawing, normalized);
    const movedPlacement = effectiveLinearSlotPlacement(normalized[from]);
    const targetPlacement = effectiveLinearSlotPlacement(normalized[to]);
    if (movedPlacement === 'overlay' || targetPlacement === 'overlay') return true;
    return (from < axis) !== (to < axis);
  };

  /** @param {DrawingState} drawing @param {unknown} index @param {unknown} direction */
  const canMoveSlotOf = (drawing, index, direction) => {
    const idx = Number(index);
    const step = Number(direction);
    if (!Number.isInteger(idx) || !Number.isInteger(step) || step === 0) return false;
    const target = idx + Math.sign(step);
    return !wouldLinearTrackSlotMoveCrossAxis(drawing, idx, target);
  };

  /** @param {unknown} fromIndex @param {unknown} toIndex */
  const moveLinearTrackSlot = (fromIndex, toIndex) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    if (wouldLinearTrackSlotMoveCrossAxis(drawing, fromIndex, toIndex)) return;
    normalizeCurrentSlots(drawing);
    const from = Number(fromIndex);
    const to = Number(toIndex);
    if (
      !Number.isInteger(from) ||
      !Number.isInteger(to) ||
      from < 0 ||
      to < 0 ||
      from >= drawing.adv.linear_track_slots.length ||
      to >= drawing.adv.linear_track_slots.length ||
      from === to
    ) {
      return;
    }
    const [slot] = drawing.adv.linear_track_slots.splice(from, 1);
    drawing.adv.linear_track_slots.splice(to, 0, slot);
    normalizeCurrentSlots(drawing);
  };

  /** @param {DrawingState} drawing @param {unknown} index */
  const canMoveSlotAboveOf = (drawing, index) => {
    const idx = Number(index);
    const normalized = normalizedSlotsForCurrentState(drawing);
    if (!Number.isInteger(idx) || idx < 0 || idx >= normalized.length) return false;
    if (effectiveLinearSlotPlacement(normalized[idx]) === 'overlay') return true;
    return idx >= currentLinearAxisIndex(drawing, normalized);
  };

  /** @param {DrawingState} drawing @param {unknown} index */
  const canMoveSlotBelowOf = (drawing, index) => {
    const idx = Number(index);
    const normalized = normalizedSlotsForCurrentState(drawing);
    if (!Number.isInteger(idx) || idx < 0 || idx >= normalized.length) return false;
    if (effectiveLinearSlotPlacement(normalized[idx]) === 'overlay') return true;
    return idx < currentLinearAxisIndex(drawing, normalized);
  };

  /** @param {DrawingState} drawing @param {unknown} index */
  const canMoveSlotToAxisOf = (drawing, index) => {
    const idx = Number(index);
    const normalized = normalizedSlotsForCurrentState(drawing);
    if (!Number.isInteger(idx) || idx < 0 || idx >= normalized.length) return false;
    const slot = normalized[idx];
    return ['features', 'annotations'].includes(slot?.renderer) && effectiveLinearSlotPlacement(slot) !== 'overlay';
  };

  /** @param {unknown} index @param {unknown} direction */
  const canMoveLinearTrackSlot = (index, direction) => {
    const drawing = shownLinearDrawing();
    return drawing !== null && canMoveSlotOf(drawing, index, direction);
  };
  /** @param {unknown} index */
  const canMoveLinearTrackSlotAbove = (index) => {
    const drawing = shownLinearDrawing();
    return drawing !== null && canMoveSlotAboveOf(drawing, index);
  };
  /** @param {unknown} index */
  const canMoveLinearTrackSlotBelow = (index) => {
    const drawing = shownLinearDrawing();
    return drawing !== null && canMoveSlotBelowOf(drawing, index);
  };
  /** @param {unknown} index */
  const canMoveLinearTrackSlotToAxis = (index) => {
    const drawing = shownLinearDrawing();
    return drawing !== null && canMoveSlotToAxisOf(drawing, index);
  };

  /** @param {DrawingState} drawing @param {unknown} index @param {unknown} placement */
  const moveLinearTrackSlotToPlacement = (drawing, index, placement) => {
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    const idx = Number(index);
    if (!Number.isInteger(idx) || idx < 0 || idx >= drawing.adv.linear_track_slots.length) return;
    normalizeCurrentSlots(drawing);
    if (idx >= drawing.adv.linear_track_slots.length) return;
    const targetPlacement = normalizePlacement(placement);
    const movingSlot = drawing.adv.linear_track_slots[idx];
    const movingRenderer = normalizeRenderer(movingSlot?.renderer);
    if (targetPlacement === 'overlay' && !['features', 'annotations'].includes(movingRenderer)) return;
    if (movingRenderer === 'annotations' && targetPlacement !== 'overlay') {
      movingSlot.params = cloneParams(movingSlot.params);
      OVERLAY_ANNOTATION_PARAMS.forEach((key) => { delete movingSlot.params[key]; });
    }
    if (targetPlacement === 'overlay' && movingRenderer === 'annotations') {
      syncLinearSlotPlacementFromSide(movingSlot, 'overlay');
      movingSlot.params = cloneParams(movingSlot.params);
      bindOnlyLinearAnnotationAnchor(drawing, movingSlot);
      normalizeCurrentSlots(drawing);
      return;
    }

    if (targetPlacement === 'overlay') {
      const movedPreviousPlacement = effectiveLinearSlotPlacement(movingSlot);
      const existingAxisIndex = drawing.adv.linear_track_slots.findIndex((/** @type {OptionalLinearSlot} */ slot, /** @type {number} */ slotIndex) => (
        slotIndex !== idx &&
        normalizeRenderer(slot?.renderer) === 'features' &&
        effectiveLinearSlotPlacement(slot) === 'overlay'
      ));
      if (existingAxisIndex >= 0) {
        const existingAxisSlot = drawing.adv.linear_track_slots[existingAxisIndex];
        const demotedPlacement = movedPreviousPlacement === 'overlay' ? 'below' : movedPreviousPlacement;
        syncLinearSlotPlacementFromSide(existingAxisSlot, demotedPlacement);
        syncLinearSlotPlacementFromSide(movingSlot, 'overlay');
        drawing.adv.linear_track_slots[existingAxisIndex] = movingSlot;
        drawing.adv.linear_track_slots[idx] = existingAxisSlot;
        drawing.adv.linear_track_slots_axis_index = existingAxisIndex;
        normalizeCurrentSlots(drawing);
        return;
      }
    }

    let axis = axisIndexForCurrentLinearSlots(drawing, drawing.adv.linear_track_slots);
    const onAxisIndex = drawing.adv.linear_track_slots.findIndex((/** @type {OptionalLinearSlot} */ slot) => (
      normalizeRenderer(slot?.renderer) === 'features' &&
      effectiveLinearSlotPlacement(slot) === 'overlay'
    ));
    const [slot] = drawing.adv.linear_track_slots.splice(idx, 1);
    if (!slot) return;
    if (idx < axis) axis -= 1;

    syncLinearSlotPlacementFromSide(slot, targetPlacement);
    if (targetPlacement === 'above') {
      drawing.adv.linear_track_slots.splice(axis, 0, slot);
      drawing.adv.linear_track_slots_axis_index = axis + 1;
    } else if (targetPlacement === 'overlay') {
      drawing.adv.linear_track_slots.splice(axis, 0, slot);
      drawing.adv.linear_track_slots_axis_index = axis;
    } else {
      const adjustedOnAxisIndex = onAxisIndex >= 0
        ? (idx === onAxisIndex ? -1 : (idx < onAxisIndex ? onAxisIndex - 1 : onAxisIndex))
        : -1;
      const insertIndex = adjustedOnAxisIndex >= 0 ? adjustedOnAxisIndex + 1 : axis;
      drawing.adv.linear_track_slots.splice(insertIndex, 0, slot);
      drawing.adv.linear_track_slots_axis_index = adjustedOnAxisIndex >= 0 ? adjustedOnAxisIndex : axis;
    }
    normalizeCurrentSlots(drawing);
  };

  /** @param {unknown} index */
  const moveLinearTrackSlotAbove = (index) => {
    const drawing = state.activeDrawing();
    if (!canMoveSlotAboveOf(drawing, index)) return;
    moveLinearTrackSlotToPlacement(drawing, index, 'above');
  };

  /** @param {unknown} index */
  const moveLinearTrackSlotBelow = (index) => {
    const drawing = state.activeDrawing();
    if (!canMoveSlotBelowOf(drawing, index)) return;
    moveLinearTrackSlotToPlacement(drawing, index, 'below');
  };

  /** @param {unknown} index */
  const moveLinearTrackSlotToAxis = (index) => {
    const drawing = state.activeDrawing();
    if (!canMoveSlotToAxisOf(drawing, index)) return;
    moveLinearTrackSlotToPlacement(drawing, index, 'overlay');
  };

  // The dinucleotide of the Linear drawing: what a content or skew slot that
  // sets none draws with. The placeholders of a slot's fields name it from here.
  /** @returns {string} */
  const linearDrawingDinucleotide = () => {
    const drawing = shownLinearDrawing();
    return normalizeNt(drawing === null ? '' : drawing.adv.nt);
  };

  /** @param {OptionalLinearSlot} slot @param {unknown} [renderer] */
  const updateLinearTrackSlotRenderer = (slot, renderer = slot?.renderer) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    if (!slot) return;
    const nextRenderer = normalizeRenderer(renderer);
    slot.params = nextRenderer === normalizeRenderer(slot.renderer)
      ? cloneParams(slot.params)
      : paramsKeptOnRendererChange(slot.params, nextRenderer);
    slot.renderer = nextRenderer;
    if (slot.renderer === 'depth') {
      slot.params.track_index = normalizeTrackIndex(slot.params.track_index) ?? 0;
    }
    if (slot.renderer === 'dinucleotide_content' || slot.renderer === 'dinucleotide_skew') {
      slot.params.nt = normalizeNt(slot.params.nt, normalizeNt(drawing.adv.nt));
    }
    if (slot.renderer === 'feature_density' && !slot.params.track) {
      slot.params.track = nextFeatureDensitySlotTrack(drawing.adv.feature_density_tracks, drawing.adv.linear_track_slots);
    }
    if (slot.renderer === 'annotations') {
      slot.side = slot.side === 'overlay' ? 'overlay' : 'above';
      // The row itself names no set yet, so it does not count against one.
      slot.params.set_id = String(slot.params.set_id || annotationSetForNewRow(drawing.adv.linear_track_slots, drawing.annotationSets) || '');
      slot.params.overflow = 'error';
      slot.params.show_labels = true;
      slot.params.layer = 'foreground';
    }
    if (slot.renderer !== 'features' && slot.renderer !== 'annotations' && slot.side === 'overlay') slot.side = 'below';
    normalizeCurrentSlots(drawing);
  };

  /** @param {OptionalLinearSlot} slot @param {unknown} placement */
  const updateLinearTrackSlotPlacement = (slot, placement) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    if (!slot) return;
    const index = drawing.adv.linear_track_slots.findIndex((/** @type {unknown} */ candidate) => candidate === slot);
    if (index >= 0) {
      moveLinearTrackSlotToPlacement(drawing, index, placement);
      return;
    }
    syncLinearSlotPlacementFromSide(slot, placement);
    if (normalizeRenderer(slot.renderer) === 'annotations') {
      slot.params = cloneParams(slot.params);
      if (normalizePlacement(placement) === 'overlay') {
        bindOnlyLinearAnnotationAnchor(drawing, slot);
      } else {
        OVERLAY_ANNOTATION_PARAMS.forEach((key) => { delete slot.params[key]; });
      }
    }
    normalizeCurrentSlots(drawing);
  };

  // Managed Depth rows follow Depth sources (PD-OI-058), as in Circular. A
  // manual row left on a series without a source reports a row issue
  // (PD-OI-083); a logical series itself is kept (PD-OI-025).
  /**
   * What a Depth file or File removal does to the stack, from the Depth file
   * rows it would leave. It writes nothing.
   * @param {DrawingState} drawing @param {(DepthFileSlots | undefined)[]} nextDepth One per record card.
   */
  const linearDepthSourceLoss = (drawing, nextDepth) => depthSourceLoss(
    Array.isArray(drawing.adv.linear_track_slots) ? drawing.adv.linear_track_slots : [],
    linearSourcedDepthTrackIndexesForDrawing(drawing),
    activeDepthTrackIndices(/** @type {DepthFileSlots[]} */ (nextDepth)),
    (rows) => draftDrawsDepth('linear', { form: drawing.form, adv: { ...drawing.adv, linear_track_slots: rows } })
  );
  /** @param {DrawingState} drawing @param {number[]} previousSourced */
  const reconcileLinearDepthSlots = (drawing, previousSourced) => {
    const slots = Array.isArray(drawing.adv.linear_track_slots) ? drawing.adv.linear_track_slots : [];
    if (slots.length === 0 && !drawing.adv.linear_track_slots_enabled) return;
    // The reconciled rows are the drawing's own rows (R13: the service types them as DepthSlotRow).
    const { slots: nextSlots, additions } = /** @type {{ slots: LinearTrackSlot[], additions: number[] }} */ (
      reconcileManagedDepthSlots({ slots, previousSourced, sourced: linearSourcedDepthTrackIndexesForDrawing(drawing) })
    );
    if (additions.length === 0 && nextSlots.length === slots.length) return;
    const seriesCount = linearAvailableDepthTrackCountForDrawing(drawing);
    /** @type {{ id?: unknown }[]} */
    const takenSlots = [...nextSlots];
    const newSlots = additions.map((trackIndex) => {
      const preferredId = seriesCount <= 1 ? 'depth' : `depth_${trackIndex + 1}`;
      const slot = defaultSlot('depth', { id: nextNumberedId(preferredId, takenSlots), side: 'below', params: { track_index: trackIndex } });
      takenSlots.push(slot);
      return slot;
    });
    commitManagedLinearSlots(drawing, nextSlots, newSlots);
    refreshCurrentSlots(drawing);
  };


  // The only entry for Depth source changes: run the change, then reconcile.
  // It alone sets the drawing's Show Depth from its Depth sources: on with
  // the first file, off with the last (OV-82), and on when the change sets a
  // file in the shown drawing (the user's own control, or the shown
  // drawing's part of a replacement). The replacement port's write to
  // another drawing keeps that drawing's Show Depth (PD-OI-090, D-15-183).
  // The other mode's drawing is not touched (OV-101).
  /** @param {DrawingState} drawing @param {() => unknown} mutate @param {DepthSourceChange} [change] */
  const changeLinearDepthSources = (drawing, mutate, change = DEPTH_FILES_CHANGE) => {
    const previousSourced = linearSourcedDepthTrackIndexesForDrawing(drawing);
    mutate();
    // Adding or removing a series reindexes the stack in its own `mutate`.
    if (change.series === 'same') reconcileLinearDepthSlots(drawing, previousSourced);
    const show = shownAfterSourceChange({
      wasSourced: previousSourced.length > 0,
      isSourced: linearSourcedDepthTrackIndexesForDrawing(drawing).length > 0,
      inShownDrawing: drawing.id === state.activeDrawing().id,
      change
    });
    if (show !== null) drawing.form.show_depth = show;
  };

  const linearTrackStackEntries = () => {
    const drawing = shownLinearDrawing();
    if (drawing === null) return [];
    const slots = Array.isArray(drawing.adv.linear_track_slots) ? drawing.adv.linear_track_slots : [];
    const axisIndex = currentLinearAxisIndex(drawing, slots);
    /** @type {LinearStackEntry[]} */
    const entries = [];
    let axisRendered = false;
    slots.forEach((/** @type {OptionalLinearSlot} */ slot, /** @type {number} */ index) => {
      const onAxis = (
        index === axisIndex &&
        normalizeRenderer(slot?.renderer) === 'features' &&
        effectiveLinearSlotPlacement(slot) === 'overlay'
      );
      if (index === axisIndex && !onAxis) {
        entries.push({ kind: STACK_ENTRY_AXIS, key: 'axis' });
        axisRendered = true;
      }
      if (onAxis && !axisRendered) {
        axisRendered = true;
      }
      entries.push({ kind: STACK_ENTRY_SLOT, slot, index, onAxis });
    });
    if (!axisRendered || axisIndex >= slots.length) entries.push({ kind: STACK_ENTRY_AXIS, key: 'axis' });
    return entries;
  };

  /** @param {OptionalLinearSlot} slot */
  const linearTrackSlotPlacementLabel = (slot) => {
    const placement = effectiveLinearSlotPlacement(slot);
    if (placement === 'overlay') return t('On Axis');
    return placement === 'above' ? t('Above Axis') : t('Below Axis');
  };

  /** @param {OptionalLinearSlot} slot */
  const linearTrackSlotLegendLabelPlaceholder = (slot) => {
    const renderer = normalizeRenderer(slot?.renderer);
    if (renderer === 'dinucleotide_content' || renderer === 'dinucleotide_skew') {
      const nt = normalizeNt(slot?.params?.nt ?? slot?.params?.dinucleotide, linearDrawingDinucleotide());
      return renderer === 'dinucleotide_content' ? `${nt} content` : `${nt} skew`;
    }
    return t('Legend label');
  };

  /** @param {LinearTrackSlotInput | null | undefined} slot */
  const linearTrackSlotUsesPresetGeometry = (slot) => {
    if (!slot || typeof slot !== 'object') return false;
    const renderer = RENDERER_ALIASES[String(slot.renderer || '').trim().toLowerCase()] || String(slot.renderer || '').trim().toLowerCase();
    if (!SUPPORTED_RENDERERS.includes(renderer)) return false;
    return hasBlankLinearSlotGeometry(slot);
  };

  /** @param {unknown} value */
  const parsePositivePxNumber = (value) => {
    try {
      return parseOptionalPixel(value, 'Linear track height', { allowZero: false });
    } catch {
      return null;
    }
  };

  /** @param {OptionalLinearSlot} slot */
  const linearDepthTrackIndexForSlot = (slot) => {
    if (!slot || normalizeRenderer(slot.renderer) !== 'depth') return null;
    const params = cloneParams(slot.params);
    return normalizeTrackIndex(params.track_index) ?? 0;
  };

  // The stored height of a Depth series, read without writing: a series
  // without settings has none.
  /** @param {DrawingState} drawing @param {number} trackIndex */
  const heightTextFromDepthTrackConfig = (drawing, trackIndex) => {
    const tracks = Array.isArray(drawing.adv.depth_tracks) ? drawing.adv.depth_tracks : [];
    const config = tracks[trackIndex];
    const height = config && typeof config === 'object' ? parsePositivePxNumber(config.height) : null;
    return height === null ? '' : String(height);
  };

  /** @param {number | null} [trackIndex] */
  const syncLinearDepthSlotHeightsFromDepthTracks = (trackIndex = null) => {
    const drawing = state.activeDrawing();
    const slots = Array.isArray(drawing.adv.linear_track_slots) ? drawing.adv.linear_track_slots : [];
    slots.forEach((/** @type {LinearTrackSlot} */ slot) => {
      const slotTrackIndex = linearDepthTrackIndexForSlot(slot);
      if (slotTrackIndex === null) return;
      if (trackIndex !== null && Number(trackIndex) !== slotTrackIndex) return;
      slot.height = heightTextFromDepthTrackConfig(drawing, slotTrackIndex);
    });
  };

  /** @param {DrawingState} drawing @param {OptionalLinearSlot} slot */
  const heightValueOf = (drawing, slot) => {
    if (normalizeRenderer(slot?.renderer) !== 'depth') {
      return String(slot?.height || '');
    }
    const trackIndex = linearDepthTrackIndexForSlot(slot) ?? 0;
    if (isManualSlotValue(slot?.height)) return String(slot?.height);
    return heightTextFromDepthTrackConfig(drawing, trackIndex);
  };

  /** @param {OptionalLinearSlot} slot */
  const linearTrackSlotHeightValue = (slot) => {
    const drawing = shownLinearDrawing();
    return drawing === null ? String(slot?.height || '') : heightValueOf(drawing, slot);
  };

  /** @param {DrawingState} drawing @param {OptionalLinearSlot} slot @param {string} field */
  const linearSlotManualValue = (drawing, slot, field) => {
    if (!slot) return '';
    if (field === 'height') return heightValueOf(drawing, slot);
    if (field === 'spacing') return slot.spacing;
    return '';
  };

  const selectedResultIndexValue = () => Number(state?.selectedResultIndex?.value ?? 0) || 0;

  /** @param {unknown} slotId */
  const resolvedLinearSlotGeometry = (slotId) => findTrackSlotGeometry(/** @type {any} */ ({
    geometry: String(state?.trackSlotResolvedGeometry?.value?.mode || '') === 'linear'
      ? state.trackSlotResolvedGeometry.value
      : null,
    resultIndex: selectedResultIndexValue(),
    recordIndex: 0,
    slotId
  }));

  /** @param {DrawingState} drawing @param {OptionalLinearSlot} slot */
  const estimateLinearSlotGeometry = (drawing, slot) => {
    const renderer = normalizeRenderer(slot?.renderer);
    const configuredHeight = parsePositivePxNumber(slot?.height);
    let heightPx = configuredHeight ?? ESTIMATED_LINEAR_GC_HEIGHT_PX;
    if (renderer === 'spacer') heightPx = configuredHeight ?? 0;
    else if (renderer === 'depth') {
      heightPx = parsePositivePxNumber(drawing.adv.depth_height) ?? ESTIMATED_LINEAR_DEPTH_HEIGHT_PX;
    } else if (renderer === 'dinucleotide_content' || renderer === 'dinucleotide_skew') {
      heightPx = parsePositivePxNumber(drawing.adv.gc_height) ?? ESTIMATED_LINEAR_GC_HEIGHT_PX;
    }
    const spacingAfterPx = renderer === 'depth' ? ESTIMATED_LINEAR_DEPTH_SPACING_PX : 0;
    return {
      heightPx,
      spacingAfterPx,
      baseYOffsetPx: 0,
      finalYOffsetPx: 0
    };
  };

  // Only a rendered row has resolved geometry; a disabled row shows the estimate.
  /** @param {OptionalLinearSlot} slot */
  const linearResolvedSlotGeometry = (slot) => (
    slot?.enabled !== false ? resolvedLinearSlotGeometry(slot?.id) : null
  );

  // The text of a row's height or spacing as the drawing resolves it (or its estimate), also while the field holds a
  // value: the field's hidden width copy measures it (`v-hint-width`), so typing a value does not move the row. The
  // row index is part of the shared template call; Linear geometry is found by slot ID alone.
  /** @param {OptionalLinearSlot} slot @param {unknown} _slotIndex @param {string} field */
  const linearTrackSlotGeometryValueText = (slot, _slotIndex, field) => {
    const drawing = shownLinearDrawing();
    if (drawing === null) return '';
    const resolved = linearResolvedSlotGeometry(slot);
    const follows = !resolved && field === 'height' ? overlayFollowsNote(slot) : '';
    if (follows) return follows;
    // Only a features slot's height varies by record; its spacing is the configured clearance.
    const variesByRecord = field === 'height' && normalizeRenderer(slot?.renderer) === 'features';
    const geometry = resolved || estimateLinearSlotGeometry(drawing, slot);
    const value = variesByRecord
      ? featuresReservedHeightPx(resolved)
      : (field === 'height' ? geometry.heightPx : (field === 'spacing' ? geometry.spacingAfterPx : null));
    const autoText = formatPxAuto(value, { variesByRecord });
    if (variesByRecord) return autoText || t('record-specific (auto)');
    return field === 'height' || field === 'spacing' ? autoText : '';
  };

  // The automatic value an empty height or spacing field shows over itself; none while it holds a value.
  /** @param {OptionalLinearSlot} slot @param {unknown} slotIndex @param {string} field */
  const linearTrackSlotGeometryAutoText = (slot, slotIndex, field) => {
    const drawing = shownLinearDrawing();
    return drawing === null || isManualSlotValue(linearSlotManualValue(drawing, slot, field))
      ? ''
      : linearTrackSlotGeometryValueText(slot, slotIndex, field);
  };

  /** @param {OptionalLinearSlot} slot @param {string} field */
  const linearTrackSlotGeometryUnitSuffix = (slot, field) => {
    const drawing = shownLinearDrawing();
    if (drawing === null) return '';
    const text = String(linearSlotManualValue(drawing, slot, field) ?? '').trim();
    if (!text || /px$/i.test(text)) return '';
    return 'px';
  };

  /** @param {OptionalLinearSlot} slot @param {string} field */
  const linearTrackSlotGeometryHasManual = (slot, field) => {
    const drawing = shownLinearDrawing();
    return drawing !== null && isManualSlotValue(linearSlotManualValue(drawing, slot, field));
  };

  /** @param {OptionalLinearSlot} slot @param {unknown} value */
  const setLinearTrackSlotHeight = (slot, value) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    if (!slot) return;
    const text = String(value ?? '').trim();
    slot.height = text;
    if (normalizeRenderer(slot.renderer) !== 'depth') return;
    const trackIndex = linearDepthTrackIndexForSlot(slot) ?? 0;
    if (!Array.isArray(drawing.adv.depth_tracks)) drawing.adv.depth_tracks = [];
    // A row whose series the drawing does not have keeps its own height only (TK-03).
    const config = depthTrackConfigForEdit(
      drawing.adv.depth_tracks, trackIndex, linearAvailableDepthTrackCountForDrawing(drawing), depthTrackEditDefaults(drawing.adv)
    );
    if (!config) return;
    try {
      config.height = parseOptionalPixel(text, 'Linear track height', { allowZero: false });
    } catch {
      // The slot retains the invalid text; keep the last valid shared config.
    }
  };

  /** @param {OptionalLinearSlot} slot @param {string} key */
  const linearTrackSlotHasSkewColorOverride = (slot, key) => (
    normalizeRenderer(slot?.renderer) === 'dinucleotide_skew' &&
    normalizeOptionalText(slot?.params?.[key]) !== null
  );

  /** @param {OptionalLinearSlot} slot @param {string} key */
  const linearTrackSlotSkewColorValue = (slot, key) => {
    const drawing = shownLinearDrawing();
    if (drawing === null) return '';
    return resolveTrackSlotSkewColorValue(/** @type {any} */ ({
      slot,
      key,
      currentColors: drawing.currentColors,
      paletteDefinitions: state.paletteDefinitions,
      selectedPalette: drawing.selectedPalette
    }));
  };

  /** @param {OptionalLinearSlot} slot @param {string} key @param {unknown} value */
  const setLinearTrackSlotSkewColor = (slot, key, value) => {
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    if (!slot || normalizeRenderer(slot.renderer) !== 'dinucleotide_skew' || !['positive_color', 'negative_color'].includes(key)) return;
    slot.params = cloneParams(slot.params);
    const color = normalizeColorParam(value);
    if (color === null) delete slot.params[key];
    else slot.params[key] = color;
  };

  /** @param {OptionalLinearSlot} slot @param {string} key */
  const clearLinearTrackSlotSkewColor = (slot, key) => {
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    if (!slot || normalizeRenderer(slot.renderer) !== 'dinucleotide_skew' || !['positive_color', 'negative_color'].includes(key)) return;
    slot.params = cloneParams(slot.params);
    delete slot.params[key];
  };

  return {
    linearTrackRenderers,
    linearTrackSlotEditorKey,
    linearTrackRendererLabel,
    normalizeLinearTrackSlots: () => refreshCurrentSlots(state.activeDrawing()),
    changeLinearDepthSources,
    removeLinearDepthSeriesRows,
    linearDepthSourceLoss,
    ...featureSlotEdits(trackLayoutWithVisibility(changeTrackLayout, changeTrackVisibility), {
      resetLinearTrackSlotsFromSimpleControls,
      setLinearTrackSlotsEnabled,
      addLinearTrackSlot,
      duplicateLinearTrackSlot,
      removeLinearTrackSlot,
      moveLinearTrackSlot,
      moveLinearTrackSlotAbove,
      moveLinearTrackSlotBelow,
      moveLinearTrackSlotToAxis,
      updateLinearTrackSlotRenderer,
      updateLinearTrackSlotPlacement
    }),
    linearTrackRowGroupEvent,
    ...placingRowSetters(linearTrackRowEdited, {
      ...featureSlotEdits(trackLayoutWithVisibility(changeTrackLayout, changeTrackVisibility), { setLinearTrackSlotEnabled }),
      clearLinearTrackSlotSkewColor
    }),
    setLinearAnnotationMarkSelected,
    setLinearAnnotationCoverAnchor,
    setLinearOverlayAnnotationParam,
    setLinearTrackSlotHeight,
    setLinearTrackSlotSkewColor,
    setLinearAnnotationLaneGap: (/** @type {OptionalLinearSlot} */ slot, /** @type {unknown} */ value) => setLinearAnnotationNumber(slot, 'lane_gap_px', value, 3),
    setLinearAnnotationPadding: (/** @type {OptionalLinearSlot} */ slot, /** @type {unknown} */ value) => setLinearAnnotationNumber(slot, 'padding_px', value, 2),
    canAddLinearTrackRenderer,
    linearTrackAddBlockReason,
    canDuplicateLinearTrackSlot,
    canMoveLinearTrackSlot,
    canMoveLinearTrackSlotAbove,
    canMoveLinearTrackSlotBelow,
    canMoveLinearTrackSlotToAxis,
    linearTrackSlotIssue,
    linearTrackGlobalIssues,
    linearAnnotationAnchorOptions,
    linearAnnotationAnchorIsKnown,
    linearAnnotationMarkSelected,
    linearAnnotationLaneGapValue: (/** @type {OptionalLinearSlot} */ slot) => linearAnnotationNumberValue(slot, 'lane_gap_px', 3),
    linearAnnotationPaddingValue: (/** @type {OptionalLinearSlot} */ slot) => linearAnnotationNumberValue(slot, 'padding_px', 2),
    linearAnnotationCoverAnchor,
    linearTrackSlotHeightValue,
    linearTrackSlotGeometryAutoText,
    linearTrackSlotGeometryValueText,
    linearTrackSlotGeometryHasManual,
    linearTrackSlotGeometryUnitSuffix,
    linearTrackSlotHasSkewColorOverride,
    linearTrackSlotSkewColorValue,
    syncLinearDepthSlotHeightsFromDepthTracks,
    linearTrackSlots: () => {
      const drawing = shownLinearDrawing();
      if (drawing === null) return [];
      return Array.isArray(drawing.adv.linear_track_slots) ? drawing.adv.linear_track_slots : [];
    },
    linearTrackStackEntries,
    linearTrackSlotCliSpec: (/** @type {LinearTrackSlotInput | null | undefined} */ slot) => buildLinearTrackSlotSpec(slot),
    linearTrackSlotDisplayLabel: (/** @type {OptionalLinearSlot} */ slot) => linearTrackRendererLabel(slot?.renderer),
    linearTrackSlotDisplayMeta: (/** @type {LinearTrackSlotInput | null | undefined} */ slot) => buildLinearTrackSlotSpec(slot),
    linearTrackSlotLegendLabelPlaceholder,
    linearDrawingDinucleotide,
    linearTrackSlotPlacementLabel,
    linearTrackSlotUsesPresetGeometry
  };
};
