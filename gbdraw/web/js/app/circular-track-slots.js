// @ts-check
/** @import { DrawingState, SessionBusy } from '../state.js' */
/** @import { ChangeTrackLayout, ChangeTrackVisibility, RowEditedStack } from './track-slot-edits.js' */
/** @import { AskChoice } from './app-messages.js' */
/** @import { DepthSourceChange } from '../services/depth-track-state.js' */
/** @import { RingKeyChanges } from '../services/conservation-series.js' */
import {
  CONSERVATION_SLOT_MANAGER,
  NO_RING_KEY_CHANGES,
  circularRingSources,
  isManagedConservationSlot,
  orderInOwnPlaces,
  orderSeriesByRingRows,
  orderedConservationSources,
  reassignRingColorsOnReorder,
  ringKeyAfter,
  ringSwatchColor,
  safeConservationSlotId
} from '../services/conservation-series.js';
import {
  DEPTH_FILES_CHANGE,
  depthSlotTrackIndex,
  depthSourceLoss,
  nextDepthSlotTrackIndex,
  leavesOnDepthSeriesRemoval,
  reconcileManagedDepthSlots,
  reindexDepthSlots,
  representativeDepthFiles,
  shownAfterSourceChange
} from '../services/depth-track-state.js';
import { MODE_PROFILE_DATA } from '../mode-profiles.generated.js';
import { AUTOMATIC_ANNOTATION_LANE_SIDES } from '../contracts/schema.generated.js';
import { resolveTrackSlotSkewColorValue } from './track-slot-colors.js';
import {
  ANNOTATION_MARKS,
  circularAutoWidthsPx,
  findTrackSlotGeometry,
  findTrackSlotGeometryRecord,
  formatPxAuto,
  formatCircularMeasureAuto,
  isAnnotationMark,
  isManualSlotValue,
  normalizeOptionalText,
  overlayFollowsNote,
  sizeClassForRecordLengths,
  tickAnchorRadiusFactor
} from '../services/track-slot-display.js';
import { askTrackHide, featureSlotEdits, placingRowSetters, stackRowEdits, trackLayoutWithVisibility, trackRowNumbers } from './track-slot-edits.js';
import { draftDrawsDepth } from '../services/track-legend-rows.js';
import { ownEntry } from '../utils/own-entry.js';
import { drawsOneCircle } from '../services/one-circle-layout.js';
import {
  GLOBAL_SUPPRESS_PARAM,
  SUPPRESS_FORM_KEY_BY_RENDERER,
  SUPPRESS_KEY_BY_RENDERER,
  SUPPRESS_RENDERER_BY_KEY,
  CIRCULAR_SLOT_SIZE_FIELDS,
  applyCircularSuppressControlsToSlots,
  circularTrackSlotHiddenBySuppressForm,
  slotUsesDrawingDinucleotide
} from '../services/circular-track-slot-model.js';
import { listText, msg, t, tm, tn } from '../utils/i18n.js';
import { errorText } from '../utils/error-text.js';
import { featureDensityTrackIds, nextFeatureDensitySlotTrack } from '../services/feature-density-tracks.js';
import {
  OVERLAY_ANNOTATION_PARAMS,
  annotationSetForNewRow,
  annotationSetIdsOf,
  automaticAnnotationTrackSlots,
  axisIndexAfterReconcile,
  axisIndexAfterRowRemoval,
  axisIndexAfterRowsLeave,
  buildsTrackStackFromSimpleControls,
  clampTrackAxisIndex,
  nextCopyId,
  nextNumberedId,
  overlayAnnotationZ,
  paramsKeptOnRendererChange,
  placesTrackStack,
  parseOptionalCircularScalar,
  parseOptionalPixel,
  prependMissingAnnotationTrackSlots,
  setOverlayAnnotationParam,
  trackAddBlockReason,
  turnedOffTrackStack,
  validateCustomTrackPlan
} from '../services/track-slot-validation.js';
import {
  applyCircularGeometryShortcuts,
  applyCircularTrackOrderPlacements,
  circularTrackAxisIndexOf,
  cloneParams,
  createDefaultCircularTrackSlots,
  circularStacksNoSessionSaved,
  DEFAULT_SLOT_IDS,
  DEFAULT_TICK_LABEL_LAYOUT,
  effectiveSlotPlacement,
  enforceSingleOnAxisSlot,
  inferLegacyAxisIndexFromFeature,
  isOnAxisSlot,
  laneDirectionForPreset,
  laneDirectionForSide,
  makeSlot,
  normalizeCircularTrackPreset,
  normalizeCircularTrackSlot,
  normalizeCircularTrackSlots,
  normalizeColorParam,
  normalizeLaneDirection,
  normalizeNt,
  normalizeOptionalPlacement,
  normalizePlacement,
  normalizeSlotSide,
  normalizeTickLabelLayout,
  resolveCircularTrackFeaturePlacement,
  sideForLaneDirection,
  CIRCULAR_TRACK_RENDERERS as SUPPORTED_RENDERERS,
  syncSlotPlacementFromSide,
  syncSlotsFromAxisIndex,
  tickLabelLayoutFromSides,
  normalizeGapText
} from '../services/circular-track-slot-model.js';
/** @import { CircularTrackSlot, DefaultCircularTrackSlotsOptions } from '../services/circular-track-slot-model.js' */
/**
 * What a stack built from a preset draws besides the simple controls: the Overview button's stack draws no features
 * row and Overview's GC content width (app/overview-preset.js).
 * @typedef {Pick<DefaultCircularTrackSlotsOptions, 'showFeatures' | 'gcWidth'>} CircularStackControls
 */
/**
 * Builds the stack of a Circular track preset into `drawing` (Reset to preset), with its comparison ring rows.
 * @typedef {(drawing: DrawingState, preset: unknown, controls?: CircularStackControls) => void} RebuildCircularStack
 */
/** @import { FeatureDensityRowEdit } from '../services/feature-density-tracks.js' */
/** @import { OverlaySlotReference, TrackSlotRow } from '../services/track-slot-validation.js' */
/**
 * What the slot helpers read of the Web state (`state.js`): the shown mode.
 * The Depth and Conservation inputs are the drawing's (`drawing.files`).
 * @typedef {object} TrackSlotStateView
 * @property {{ value?: string }} [mode]
 */

const UI_RENDERERS = SUPPORTED_RENDERERS.filter(
  (renderer) => renderer !== 'sequence_conservation'
);

/** @type {Record<string, string>} */
const RENDERER_LABELS = {
  features: msg('Features'),
  ticks: msg('Ticks'),
  dinucleotide_content: msg('Dinucleotide content'),
  dinucleotide_skew: msg('Dinucleotide skew'),
  depth: msg('Depth'),
  feature_density: msg('Feature density'),
  sequence_conservation: msg('Pairwise comparison'),
  annotations: msg('Annotations'),
  spacer: msg('Spacer')
};

const STACK_ENTRY_AXIS = 'axis';
const STACK_ENTRY_SLOT = 'slot';
/**
 * The shown texts of a Hide GC Content or Hide GC Skew control. Each is a
 * whole sentence, so no locale fits a track or control name into a sentence
 * written around another word (OV-1477).
 * @typedef {object} SuppressTexts
 * @property {() => string} title the title of the dialog that asks before hiding
 * @property {(count: number) => string} description the dialog text: the custom stack rows the hide turns off
 * @property {() => string} hide the dialog's hide button
 * @property {(rows: readonly number[]) => string} hideWith the dialog's hide button when it also turns off `rows`, the numbers of the stack rows that reach the track
 * @property {() => string} keep the dialog's cancel button
 * @property {() => string} hiddenBy the note on a stack row that the control hides
 */
/** @type {Record<string, SuppressTexts>} */
const SUPPRESS_TEXT_BY_RENDERER = {
  dinucleotide_content: {
    title: () => t('Hide GC content?'),
    description: (count) => tn(count,
      'Your custom track stack has {count} GC content track. Hiding GC content turns that track off.',
      'Your custom track stack has {count} GC content tracks. Hiding GC content turns those tracks off.'),
    hide: () => t('Hide GC content'),
    hideWith: (rows) => tn(rows.length, 'Hide GC content and turn off Track row {rows}', 'Hide GC content and turn off Track rows {rows}', { rows: trackRowNumbers(rows) }),
    keep: () => t('Keep GC content'),
    hiddenBy: () => t('Hidden by Hide GC Content')
  },
  dinucleotide_skew: {
    title: () => t('Hide GC skew?'),
    description: (count) => tn(count,
      'Your custom track stack has {count} GC skew track. Hiding GC skew turns that track off.',
      'Your custom track stack has {count} GC skew tracks. Hiding GC skew turns those tracks off.'),
    hide: () => t('Hide GC skew'),
    hideWith: (rows) => tn(rows.length, 'Hide GC skew and turn off Track row {rows}', 'Hide GC skew and turn off Track rows {rows}', { rows: trackRowNumbers(rows) }),
    keep: () => t('Keep GC skew'),
    hiddenBy: () => t('Hidden by Hide GC Skew')
  }
};
/** @type {Record<string, string>} */
const SUPPRESS_CONTROL_LABEL_BY_RENDERER = {
  dinucleotide_content: msg('Hide GC Content'),
  dinucleotide_skew: msg('Hide GC Skew')
};

/** @type {Record<string, string>} */
const PRESET_LABELS = {
  tuckin: msg('Tuckin'),
  middle: msg('Middle'),
  spreadout: msg('Spreadout')
};
// The Auto sizes a row asks for before Generate draws it (circular_auto_slot_sizes,
// gbdraw/diagrams/circular/presets.py): its width and gaps. Its radius is the
// layout's own result, so a row shows none until it is drawn (OV-1712).
const AUTO_SLOT_SIZES = MODE_PROFILE_DATA.autoSizes.circularSlots;

/** @param {unknown} preset */
const formatPresetName = (preset) => tm(PRESET_LABELS[normalizeCircularTrackPreset(preset)] || PRESET_LABELS.tuckin);

/** @param {unknown} laneDirection */
const laneDirectionLabel = (laneDirection) => {
  const lane = normalizeLaneDirection(laneDirection);
  if (lane === 'outside') return t('Features outside axis');
  if (lane === 'split') return t('Features centered on axis');
  return t('Features inside axis');
};

/**
 * The Auto width of a row of `renderer`: by size class and, on one circle, that
 * circle's rows (`circularAutoWidthsPx`), and for a ticks row also by preset and
 * Separate Strands (never 0 px, TK-15); `null` for a renderer without one.
 * @param {string} renderer @param {string} lengthParam @param {DrawingState} drawing
 * @returns {number | null}
 */
const autoWidthPx = (renderer, lengthParam, drawing) => {
  const size = lengthParam === 'short' ? 'short' : 'long';
  if (renderer === 'ticks') {
    const byStrands = ownEntry(AUTO_SLOT_SIZES.ticksWidthPx[size], normalizeCircularTrackPreset(drawing.form.track_type));
    return byStrands ? byStrands[drawing.form.separate_strands ? 'separate' : 'combined'] : null;
  }
  return ownEntry(circularAutoWidthsPx(size, drawsOneCircle(drawing)), renderer) ?? null;
};

/**
 * The size class of the estimates: that of the records they describe, and long
 * while no length is known.
 * @param {DrawingState} drawing the Circular drawing
 * @param {number[]} recordLengths the lengths of the records the estimates describe
 */
const getPreviewLengthParam = (drawing, recordLengths) => (
  sizeClassForRecordLengths('circular', recordLengths, drawing) || 'long'
);

/** @param {CircularTrackSlot | null | undefined} slot */
const slotHasManualGeometry = (slot) => (
  normalizeOptionalText(slot?.width) !== null ||
  normalizeOptionalText(slot?.radius) !== null ||
  normalizeOptionalText(slot?.inner_gap_px) !== null ||
  normalizeOptionalText(slot?.outer_gap_px) !== null
);

/** @param {DrawingState} drawing */
const circularAvailableDepthTrackCount = (drawing) => {
  const files = representativeDepthFiles(drawing.files.c_depth);
  return files.some(Boolean) ? files.length : 0;
};

/** @param {DrawingState['files']['c_depth']} depthFiles The series with a Depth file. */
const sourcedDepthTrackIndexesOf = (depthFiles) => (
  representativeDepthFiles(depthFiles)
    .flatMap((file, trackIndex) => (file ? [trackIndex] : []))
);
/** @param {DrawingState} drawing */
const circularSourcedDepthTrackIndexes = (drawing) => sourcedDepthTrackIndexesOf(drawing.files.c_depth);

/** @param {CircularTrackSlot | null | undefined} slot @param {unknown} [placement] */
const applyPlacementDefaults = (slot, placement = 'inside') => {
  if (!slot) return;
  const requestedSide = normalizePlacement(placement);
  slot.side = requestedSide;
  slot.params = cloneParams(slot.params);
  if (slot.renderer === 'features') {
    slot.params.lane_direction = laneDirectionForSide(requestedSide);
  }
};

/**
 * @param {unknown} slots
 * @param {unknown} [axisIndex]
 * @param {string} [preset]
 */
export const circularTrackAxisIndexForEnabledSlots = (
  slots,
  axisIndex = null,
  preset = 'tuckin'
) => {
  const source = Array.isArray(slots) ? slots : [];
  const resolvedAxis = (
    clampTrackAxisIndex(axisIndex, source.length) ??
    inferLegacyAxisIndexFromFeature(source, preset)
  );
  return source
    .slice(0, resolvedAxis)
    .filter((slot) => slot?.enabled !== false)
    .length;
};

/**
 * @param {string} renderer
 * @param {({ id?: unknown, renderer?: unknown } | null)[]} [existingSlots]
 * @param {string} [nt]
 * @param {unknown} [placement] A side name; null leaves the side unset.
 * @returns {CircularTrackSlot}
 */
export const createCircularTrackSlotForRenderer = (renderer, existingSlots = [], nt = 'GC', placement = null) => {
  const normalizedRenderer = SUPPORTED_RENDERERS.includes(renderer) ? renderer : 'dinucleotide_skew';
  const id = nextNumberedId(
    DEFAULT_SLOT_IDS[normalizedRenderer] || normalizedRenderer,
    Array.isArray(existingSlots) ? existingSlots : []
  );

  /** @type {Record<string, unknown>} */
  const params = {};
  const side = normalizeSlotSide(placement);
  if (normalizedRenderer === 'ticks') {
    params.tick_label_layout = DEFAULT_TICK_LABEL_LAYOUT;
  } else if (normalizedRenderer === 'features' && side !== null) {
    params.lane_direction = laneDirectionForSide(side);
  } else if (normalizedRenderer === 'annotations') {
    params.set_id = '';
    params.overflow = 'error';
    params.show_labels = true;
    params.layer = 'foreground';
  }
  void nt;

  const slot = makeSlot({
    id,
    renderer: normalizedRenderer,
    side: normalizedRenderer === 'annotations' && side === null ? AUTOMATIC_ANNOTATION_LANE_SIDES.circular : side,
    params
  });
  if (side !== null) applyPlacementDefaults(slot, side);
  return slot;
};

/** @param {string[]} options @param {string} key @param {unknown} value */
const appendOption = (options, key, value) => {
  const text = normalizeOptionalText(value);
  if (text === null) return;
  options.push(`${key}=${text}`);
};

/**
 * @param {TrackSlotRow} slot
 * @param {string} [defaultNt]
 * @param {string} [preset]
 * @param {{ includeSide?: boolean }} [optionsOverride]
 */
export const buildCircularTrackSlotSpec = (slot, defaultNt = 'GC', preset = 'tuckin', optionsOverride = {}) => {
  const normalized = normalizeCircularTrackSlot(slot, 0, defaultNt, preset);
  const options = [];
  const params = normalized.params || {};
  const normalizedPreset = normalizeCircularTrackPreset(preset);
  const includeSide = optionsOverride?.includeSide !== false;

  if (!normalized.enabled) options.push('enabled=false');
  appendOption(options, 'w', normalized.width);
  appendOption(options, 'r', normalized.radius);
  appendOption(options, 'inner_gap_px', parseOptionalPixel(
    normalized.inner_gap_px, `Circular track '${normalized.id}' inner_gap_px`, { allowZero: true }
  ));
  appendOption(options, 'outer_gap_px', parseOptionalPixel(
    normalized.outer_gap_px, `Circular track '${normalized.id}' outer_gap_px`, { allowZero: true }
  ));
  if (includeSide || normalizePlacement(normalized.side) === 'overlay') {
    appendOption(options, 'side', normalized.side);
  }
  if (Number.isFinite(Number(normalized.z)) && Number(normalized.z) !== 0) {
    options.push(`z=${Number(normalized.z)}`);
  }

  if (normalized.renderer === 'ticks') {
    appendOption(options, 'tick_label_layout', params.tick_label_layout);
    if (normalizeOptionalText(params.preset) !== null && normalizeCircularTrackPreset(params.preset) !== normalizedPreset) {
      appendOption(options, 'preset', params.preset);
    }
  } else if (normalized.renderer === 'features') {
    const placement = resolveCircularTrackFeaturePlacement(normalized, normalizedPreset);
    appendOption(options, 'lane_direction', placement.laneDirection);
  } else if (normalized.renderer === 'dinucleotide_content' || normalized.renderer === 'dinucleotide_skew') {
    const nt = normalizeOptionalText(params.nt);
    if (nt !== null && normalizeNt(nt) !== normalizeNt(defaultNt)) {
      options.push(`nt=${normalizeNt(nt)}`);
    }
    if (normalized.renderer === 'dinucleotide_skew') {
      appendOption(options, 'positive_color', params.positive_color);
      appendOption(options, 'negative_color', params.negative_color);
    }
  } else if (normalized.renderer === 'depth') {
    // The command reads a row without track_index as series 0.
    const trackIndex = depthSlotTrackIndex(normalized);
    if (trackIndex !== null && trackIndex !== 0) {
      options.push(`track_index=${trackIndex}`);
    }
  } else if (normalized.renderer === 'feature_density') {
    appendOption(options, 'track', params.track);
  } else if (normalized.renderer === 'sequence_conservation') {
    appendOption(options, 'track_index', params.track_index);
    appendOption(options, 'source_index', params.source_index);
  } else if (normalized.renderer === 'annotations') {
    appendOption(options, 'set_id', params.set_id);
    if (Array.isArray(params.marks) && params.marks.length > 0) {
      appendOption(options, 'marks', params.marks.join('|'));
    }
    appendOption(options, 'lane_gap_px', params.lane_gap_px);
    appendOption(options, 'padding_px', params.padding_px);
    appendOption(options, 'overflow', params.overflow);
    appendOption(options, 'show_labels', params.show_labels === false ? 'false' : 'true');
    appendOption(options, 'anchor_slot', params.anchor_slot);
    appendOption(options, 'to_slot', params.to_slot);
    appendOption(options, 'layer', params.layer);
    if (params.cover_anchor === true) {
      appendOption(options, 'cover_anchor', 'true');
    }
  }
  appendOption(options, 'legend_label', params.legend_label);

  return `${normalized.id}:${normalized.renderer}${options.length ? `@${options.join(',')}` : ''}`;
};

/** @param {DrawingState} drawing */
const conservationEntries = (drawing) => {
  if (drawing?.circularConservation?.enabled !== true) return [];
  return orderedConservationSources(
    circularRingSources(drawing),
    drawing.circularConservation
  );
};

/**
 * The Conservation series entry a managed row is drawn from; only the fields read here.
 * @typedef {{ sourceKey?: unknown, orderIndex?: number, label?: unknown, defaultLabel?: unknown, color?: unknown, fileName?: unknown }} ConservationSlotEntry
 */

/** @param {{ params?: { series_key?: unknown } | null } | null | undefined} slot */
const managedConservationSlotKey = (slot) => String(slot?.params?.series_key || '').trim();

/**
 * One ring order (OV-3852): the managed ring rows, new ones too, take the series order (`entryOrderByKey`, by ring key)
 * in the places they hold on their side of the Axis; no row changes its side by it (D-24).
 * @param {DrawingState} drawing Its stack's rows are reordered in place.
 * @param {ReadonlyMap<string, number>} entryOrderByKey
 */
const orderRingRowsBySeries = (drawing, entryOrderByKey) => {
  /** @type {CircularTrackSlot[]} */
  const slots = drawing.adv.circular_track_slots;
  const outside = new Set(slots.slice(0, currentAxisIndex(drawing, slots)));
  for (const onOutside of [true, false]) {
    orderInOwnPlaces(slots, (slot) => (isManagedConservationSlot(slot) && outside.has(slot) === onOutside
      ? entryOrderByKey.get(managedConservationSlotKey(slot)) : undefined));
  }
};

/**
 * Where a ring row the stack lacks goes in: after the last ring row, else after the features row.
 * @param {readonly CircularTrackSlot[]} slots
 */
const ringRowInsertIndex = (slots) => {
  const lastRing = slots.findLastIndex((slot) => isManagedConservationSlot(slot));
  return Math.max(0, (lastRing >= 0 ? lastRing : slots.findIndex((slot) => slot?.renderer === 'features')) + 1);
};

/**
 * The managed ring rows no source draws: a row whose source has gone, and a
 * second row of one source. A row's key is read after `keyChanges`, the change
 * that leaves `entries` (`RingKeyChanges`).
 * @param {readonly CircularTrackSlot[]} slots
 * @param {readonly ConservationSlotEntry[]} entries
 * @param {RingKeyChanges} [keyChanges]
 * @returns {Set<CircularTrackSlot>}
 */
const managedRowsWithoutSource = (slots, entries, keyChanges = NO_RING_KEY_CHANGES) => {
  const desiredKeys = new Set(entries.map((entry) => String(entry.sourceKey || '')));
  /** @type {Set<string>} */
  const presentKeys = new Set();
  return new Set(slots.filter((slot) => {
    if (!isManagedConservationSlot(slot)) return false;
    const key = ringKeyAfter(keyChanges, managedConservationSlotKey(slot));
    if (!key || !desiredKeys.has(key) || presentKeys.has(key)) return true;
    presentKeys.add(key);
    return false;
  }));
};

/**
 * The one move of the managed ring rows to their rings' new keys (`RingKeyChanges`), at every change of the rings:
 * a row keeps its id, by which other rows anchor to it, and its edits; a row whose ring went carries no key, so the
 * next sync takes it out. It runs with the stack off too, so the rows the stack turns back on are their rings'.
 * @param {DrawingState} drawing @param {RingKeyChanges} keyChanges
 */
const rekeyCircularConservationRows = (drawing, keyChanges) => {
  if (keyChanges.size === 0 || !Array.isArray(drawing.adv.circular_track_slots)) return;
  drawing.adv.circular_track_slots.forEach((/** @type {CircularTrackSlot} */ slot) => {
    if (!isManagedConservationSlot(slot)) return;
    const current = managedConservationSlotKey(slot);
    const key = ringKeyAfter(keyChanges, current);
    if (key !== current) slot.params = { ...slot.params, series_key: key };
  });
};

/**
 * @template {CircularTrackSlot | null | undefined} T
 * @param {T} slot
 * @param {ConservationSlotEntry | null | undefined} entry
 * @param {number} orderIndex
 * @returns {T}
 */
const refreshManagedConservationSlot = (slot, entry, orderIndex) => {
  if (!slot || !entry) return slot;
  slot.renderer = 'sequence_conservation';
  slot.side = normalizePlacement(slot.side, 'inside') === 'overlay' ? 'inside' : normalizePlacement(slot.side, 'inside');
  slot.params = cloneParams(slot.params);
  slot.params.managed = CONSERVATION_SLOT_MANAGER;
  slot.params.series_key = String(entry.sourceKey || '');
  slot.params.source_index = String(Number(entry.orderIndex ?? orderIndex));
  slot.params.track_index = String(Number(entry.orderIndex ?? orderIndex) + 1);
  slot.params.label = String(entry.label || entry.defaultLabel || entry.fileName || `Comparison ${Number(orderIndex) + 1}`);
  slot.params.color = String(entry.color || '');
  slot.params.fileName = String(entry.fileName || '');
  return slot;
};

/** @param {ConservationSlotEntry} entry @param {number} orderIndex @param {Set<string>} existingIds */
const makeManagedConservationSlot = (entry, orderIndex, existingIds) => refreshManagedConservationSlot(
  makeSlot({
    id: safeConservationSlotId(entry, orderIndex, existingIds),
    renderer: 'sequence_conservation',
    side: 'inside',
    params: {
      managed: CONSERVATION_SLOT_MANAGER
    }
  }),
  entry,
  orderIndex
);

/** @param {unknown} target @param {unknown} source */
const replaceObjectContents = (target, source) => {
  if (
    !target || typeof target !== 'object' || Array.isArray(target) ||
    !source || typeof source !== 'object' || Array.isArray(source)
  ) {
    return source;
  }
  Object.keys(target).forEach((key) => {
    // `target` is a plain object past the guard above.
    if (!Object.prototype.hasOwnProperty.call(source, key)) delete /** @type {Record<string, unknown>} */ (target)[key];
  });
  Object.assign(target, source);
  return target;
};

// The Dinucleotide setting and a row's dinucleotide are inputs of the Hide
// GC projection (TK-09), so their edits run it (R10). It reads only the drawing.
/** @param {DrawingState} drawing */
const projectCircularSuppressControls = (drawing) => {
  const slots = drawing.adv.circular_track_slots;
  applyCircularSuppressControlsToSlots(slots, drawing.form, drawing.adv.nt)
    .forEach((slot, index) => replaceObjectContents(slots[index], slot));
};

// The Axis index the stack reads as; a read writes nothing, so it places no stack (OV-3696).
/** @param {DrawingState} drawing @param {CircularTrackSlot[]} slots */
const currentAxisIndex = (drawing, slots) => (
  clampTrackAxisIndex(drawing.adv.circular_track_slots_axis_index, slots.length)
    ?? inferLegacyAxisIndexFromFeature(slots, drawing.form.track_type)
);
/** The Circular stack as an edit of its rows places it (`stackRowEdits`, OV-3926). @type {RowEditedStack} */
const ROW_EDITED_STACK = {
  key: 'circular',
  readsAs: (drawing) => currentAxisIndex(drawing, drawing.adv.circular_track_slots),
  place: (drawing, placed) => Object.assign(drawing.adv, placed)
};

/** @param {DrawingState} drawing */
const normalizedSlotsForCurrentState = (drawing) => applyCircularTrackOrderPlacements(
  drawing.adv.circular_track_slots,
  drawing.adv.nt,
  drawing.form.track_type,
  drawing.adv.circular_track_slots_axis_index
);

/**
 * The stack's rule for a move of the row at `fromIndex` to `toIndex`: true when it would cross the Axis (or the row is
 * on the Axis, or a place is out of range), which the stack refuses.
 * @param {DrawingState} drawing @param {unknown} fromIndex @param {unknown} toIndex
 */
const wouldCircularTrackSlotMoveCrossAxis = (drawing, fromIndex, toIndex) => {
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

  const axis = currentAxisIndex(drawing, normalized);
  const movedPlacement = effectiveSlotPlacement(normalized[from], drawing.form.track_type);
  if (movedPlacement === 'overlay') return true;
  return (from < axis) !== (to < axis);
};

/**
 * Whether a swap of two rings in the series would swap their managed stack rows across the Axis. With Use custom stack
 * on the rows take the series order in their places (one ring order, OV-3852), so Move series swaps the two rings'
 * rows, and it follows the stack's own rule for a move (`wouldCircularTrackSlotMoveCrossAxis`): a ring never changes its
 * side of the Axis by a move of the list (D-24). A ring without a row, and a stack that is off, move no row.
 * @param {DrawingState} drawing
 * @param {string} leftKey @param {string} rightKey The two rings' keys (`sourceKey`, a row's `series_key`).
 * @returns {boolean}
 */
export const ringRowsSwapCrossesAxis = (drawing, leftKey, rightKey) => {
  if (drawing.adv.circular_track_slots_enabled !== true) return false;
  /** @type {CircularTrackSlot[]} */
  const slots = drawing.adv.circular_track_slots;
  /** @param {string} key */
  const placeOf = (key) => slots.findIndex((slot) => isManagedConservationSlot(slot) && managedConservationSlotKey(slot) === key);
  const left = placeOf(leftKey);
  const right = placeOf(rightKey);
  if (left < 0 || right < 0) return false;
  return wouldCircularTrackSlotMoveCrossAxis(drawing, left, right) || wouldCircularTrackSlotMoveCrossAxis(drawing, right, left);
};

// An edit of the stack pins the index it reads, which places the stack.
/** @param {DrawingState} drawing @param {CircularTrackSlot[]} slots */
const axisIndexForCurrentSlots = (drawing, slots) => {
  const axis = currentAxisIndex(drawing, slots);
  drawing.adv.circular_track_slots_axis_index = axis;
  return axis;
};

/**
 * The stack normalized and, when `place`, placed: the sides its Axis index gives, the index pinned. Every edit of the
 * stack places it; `refreshSlots` serves the changes that are no edit of it.
 * @param {DrawingState} drawing
 * @param {boolean} [place]
 */
const normalizeSlots = (drawing, place = true) => {
  const normalized = normalizeCircularTrackSlots(
    drawing.adv.circular_track_slots,
    drawing.adv.nt,
    drawing.form.track_type
  );
  if (place) {
    const axis = axisIndexForCurrentSlots(drawing, normalized);
    syncSlotsFromAxisIndex(normalized, axis, drawing.form.track_type);
    drawing.adv.circular_track_slots_axis_index = enforceSingleOnAxisSlot(
      normalized,
      axis,
      drawing.form.track_type
    );
  }
  const suppressed = applyCircularSuppressControlsToSlots(normalized, drawing.form, drawing.adv.nt);
  const identityPreserving = suppressed.map((slot, index) => (
    replaceObjectContents(drawing.adv.circular_track_slots[index], slot)
  ));
  drawing.adv.circular_track_slots.splice(
    0,
    drawing.adv.circular_track_slots.length,
    ...identityPreserving
  );
};

// A change that is no edit of the stack (Hide GC Content or Hide GC Skew, a Depth or comparison ring source, a
// feature density track, a read) normalizes the stack and places only a placed one, so a stack nobody placed stays
// as a new drawing holds it and as the Load gives it back (`placesTrackStack`, OV-3696); an unset index of a placed
// one stays unset while the rows read as it (`axisIndexAfterReconcile`).
/** @param {DrawingState} drawing */
const refreshSlots = (drawing) => {
  const stored = drawing.adv.circular_track_slots_axis_index;
  normalizeSlots(drawing, placesTrackStack(drawing.adv, 'circular'));
  drawing.adv.circular_track_slots_axis_index = axisIndexAfterReconcile(stored, drawing.adv.circular_track_slots_axis_index,
    inferLegacyAxisIndexFromFeature(drawing.adv.circular_track_slots, drawing.form.track_type));
};

/** @param {DrawingState} drawing */
const circularGeometryShortcutsForState = (drawing) => ({
  featureWidth: drawing?.adv?.feature_width_circular,
  depthWidth: drawing?.adv?.depth_width_circular,
  gcContentWidth: drawing?.adv?.gc_content_width_circular,
  gcContentRadius: drawing?.adv?.gc_content_radius_circular,
  gcSkewWidth: drawing?.adv?.gc_skew_width_circular,
  gcSkewRadius: drawing?.adv?.gc_skew_radius_circular
});

/**
 * The rows Reset and Reset to preset build: the Region Annotation sets' rows
 * first, as Python places a set without a stack (D-35), then the preset's.
 * @param {DrawingState} drawing @param {string} preset A normalized preset.
 * @param {CircularStackControls} [controls] What the stack draws besides the simple controls (Overview's).
 */
const presetTemplateSlots = (drawing, preset, controls = {}) => {
  // One Depth row per loaded Depth series; Show Depth is not an input (TK-10).
  const depthTrackCount = circularAvailableDepthTrackCount(drawing);
  return [
    ...automaticAnnotationTrackSlots(drawing.annotationSets, 'circular', CIRCULAR_SLOT_SIZE_FIELDS),
    ...applyCircularGeometryShortcuts(createDefaultCircularTrackSlots({
      nt: drawing.adv.nt,
      showDepth: depthTrackCount > 0,
      depthTrackCount,
      showGc: !drawing.form.suppress_gc,
      showSkew: !drawing.form.suppress_skew,
      showTicks: drawing.form.show_scale !== false,
      preset,
      featureDensityTrackIds: featureDensityTrackIds(drawing.adv),
      ...controls
    }), circularGeometryShortcutsForState(drawing))
  ];
};

/**
 * The stack Reset to preset builds for `preset` (normalized), placed about the index its rows read as.
 * @param {DrawingState} drawing @param {string} preset @param {CircularStackControls} [controls]
 */
const circularPresetStack = (drawing, preset, controls = {}) => {
  const templateSlots = presetTemplateSlots(drawing, preset, controls);
  const axisIndex = inferLegacyAxisIndexFromFeature(normalizeCircularTrackSlots(templateSlots, drawing.adv.nt, preset), preset);
  return { axisIndex, slots: applyCircularTrackOrderPlacements(templateSlots, drawing.adv.nt, preset, axisIndex) };
};

/**
 * Changes a Circular drawing's stack rows for a feature density track (the Feature density section,
 * app/feature-density-tracks.js) through the feature placement transition, as this editor's own edits go (R10):
 * `edit` changes the rows, and `normalize` runs the editor's normalizer after it.
 * @param {ChangeTrackLayout} changeTrackLayout
 * @param {DrawingState} drawing
 * @param {FeatureDensityRowEdit} edit
 * @param {(drawing: DrawingState) => void} normalize
 */
export const editCircularFeatureDensityRows = (changeTrackLayout, drawing, edit, normalize) => changeTrackLayout(() => {
  drawing.adv.circular_track_slots_axis_index = edit(drawing.adv.circular_track_slots, drawing.adv.circular_track_slots_axis_index);
  normalize(drawing);
});

/**
 * @typedef {object} CircularTrackSlotEditorOptions
 * @property {Record<string, any>} state the Web state; its shape belongs to `state.js`
 * @property {ChangeTrackLayout} [changeTrackLayout] R10 port (default: apply directly)
 * @property {AskChoice} [askChoice] The root's choice dialog: hiding a GC track the custom stack draws asks first.
 * @property {(label: string, fn: () => unknown) => unknown} [runUndoable] History's undoable step, which the chosen hide runs in.
 * @property {() => number[]} [estimateRecordLengths] The lengths of the records the estimates describe: those of the
 *   diagram of the next Generate that draws the shown Result's record (default: none known).
 * @property {ChangeTrackVisibility} [changeTrackVisibility] The Legend port a Hide GC Content or Hide GC Skew
 *   change and every stack edit run in: the drawn track's Legend rows leave and return with it (OV-1198, OV-1215;
 *   default: apply directly).
 */

/**
 * A stack move, after which the series takes its managed ring rows' order (one ring order, OV-3852) and the rings'
 * scheme colours are re-assigned while 「トラックを並び替えたら色を振り直す」 is on, in the move's own step (PD-OI-110);
 * `sync` carries the new places and colours to the ring rows. A move that answers (a busy Session) moved nothing.
 * @template {unknown[]} A
 * @template R
 * @param {(drawing: DrawingState, ...args: A) => R} move
 * @param {(drawing: DrawingState) => void} sync
 * @returns {(drawing: DrawingState, ...args: A) => R}
 */
const reassigningRingColors = (move, sync) => (drawing, ...args) => {
  const answer = move(drawing, ...args);
  if (answer) return answer;
  if (orderSeriesByRingRows(drawing.circularConservation.series, drawing.adv.circular_track_slots)) sync(drawing);
  if (reassignRingColorsOnReorder(drawing)) sync(drawing);
  return answer;
};

/**
 * The stack after managed rows left it or joined it: `nextSlots` are the rows that stay, `leaves` names the rows that
 * leave, read on the rows before the change (by default the rows `nextSlots` does not hold; a change that copies the
 * rows names them itself), and `newSlots` go in at `preferredInsertIndex`, inside the Axis. The Axis
 * index the rows read as is lowered by the rows that leave before it (`axisIndexAfterRowsLeave`), so no other row
 * crosses the Axis (R10); only a placed stack has it written, so a stack nobody placed stays unplaced (OV-3696). The
 * caller normalizes the stack after it.
 * @param {DrawingState} drawing
 * @param {{ nextSlots: CircularTrackSlot[], newSlots?: CircularTrackSlot[], leaves?: (slot: CircularTrackSlot) => boolean, preferredInsertIndex?: number | null }} mutation
 */
const commitManagedSlotMutation = (drawing, {
  nextSlots,
  newSlots = [],
  leaves = (slot) => !nextSlots.includes(slot),
  preferredInsertIndex = null
}) => {
  /** @type {CircularTrackSlot[]} */
  const currentSlots = Array.isArray(drawing.adv.circular_track_slots)
    ? drawing.adv.circular_track_slots
    : [];
  const committed = Array.isArray(nextSlots) ? nextSlots.slice() : [];
  // The index the rows read as is a number, so the rule gives a number back.
  const axis = /** @type {number} */ (axisIndexAfterRowsLeave(currentSlots, currentAxisIndex(drawing, currentSlots), leaves));
  const additions = (Array.isArray(newSlots) ? newSlots : []).map((slot) => {
    applyPlacementDefaults(slot, 'inside');
    return slot;
  });
  if (additions.length > 0) {
    const preferred = Number.isInteger(preferredInsertIndex)
      // Number.isInteger is true only for a number, so it is not null here.
      ? /** @type {number} */ (preferredInsertIndex)
      : axis;
    const insideFloor = committed.reduce((floor, slot, index) => {
      if (index < axis || !isOnAxisSlot(slot, drawing.form.track_type)) return floor;
      return Math.max(floor, index + 1);
    }, axis);
    const insertIndex = Math.max(
      insideFloor,
      Math.min(preferred, committed.length)
    );
    committed.splice(insertIndex, 0, ...additions);
  }
  // Only a placed stack has its index written, an unset one only when the rows no longer read as it; a stack nobody
  // placed keeps it unset, read from its features row.
  if (placesTrackStack(drawing.adv, 'circular')) {
    drawing.adv.circular_track_slots_axis_index = axisIndexAfterReconcile(drawing.adv.circular_track_slots_axis_index,
      Math.min(axis, committed.length), inferLegacyAxisIndexFromFeature(committed, drawing.form.track_type));
  }
  drawing.adv.circular_track_slots.splice(
    0,
    drawing.adv.circular_track_slots.length,
    ...committed
  );
};

// Removing Depth series `removedIndex` takes its managed rows out of the stack and gives the rows of the later series
// their new index (`reindexDepthSlots`); the managed-row commit lowers a placed Axis by the rows that leave before it,
// so no other row crosses the Axis (R10), and leaves a stack nobody placed unplaced (OV-3696). The Depth source change
// that removes the series normalizes the stack after it.
/** @param {DrawingState} drawing @param {number} removedIndex @param {number} keptSeries */
const removeCircularDepthSeriesRows = (drawing, removedIndex, keptSeries) => commitManagedSlotMutation(drawing, {
  // The reindexed rows are the drawing's own rows, copied (R13: the service types them as DepthSlotRow).
  nextSlots: /** @type {CircularTrackSlot[]} */ (reindexDepthSlots({
    slots: drawing.adv.circular_track_slots, removedIndex, activeCount: keptSeries
  })),
  leaves: leavesOnDepthSeriesRemoval({ removedIndex, activeCount: keptSeries })
});

// `changeTrackLayout` is the feature placement owner's transition, injected as
// a port (R10, Q3, R13): every stack edit that can change the feature slot
// runs through it.
/**
 * @param {CircularTrackSlotEditorOptions} options
 */
export const createCircularTrackSlotEditor = ({
  state, changeTrackLayout = (apply) => apply(), askChoice = async () => 'cancel', runUndoable = (_label, fn) => fn(),
  estimateRecordLengths = () => [], changeTrackVisibility = (change) => change()
}) => {
  /** @type {WeakMap<CircularTrackSlot, string>} */
  const editorKeys = new WeakMap();
  // A slot's Gaps disclosure stays open while its row is rebuilt (Generate and
  // Session load replace the slot objects, so the row is keyed anew).
  /** @type {Set<string>} */
  const openSlotOptions = new Set();
  /** @param {{ id?: unknown } | null | undefined} slot */
  const circularTrackSlotOptionsOpen = (slot) => openSlotOptions.has(String(slot?.id));
  /** @param {{ id?: unknown } | null | undefined} slot @param {Event} event */
  const setCircularTrackSlotOptionsOpen = (slot, event) => {
    const details = /** @type {HTMLDetailsElement} */ (event.currentTarget);
    if (details.open) openSlotOptions.add(String(slot?.id));
    else openSlotOptions.delete(String(slot?.id));
  };
  // The shown drawing when it is a Circular one, else null: a template or
  // computed helper may run while a Linear drawing is shown and then returns
  // its neutral value. Resolved at each read, never cached.
  /** @returns {DrawingState | null} */
  const shownCircularDrawing = () => {
    const drawing = state.activeDrawing();
    return drawing.mode === 'circular' ? drawing : null;
  };
  const { rowEdited: circularTrackRowEdited, rowGroupEvent: circularTrackRowGroupEvent } = stackRowEdits(
    trackLayoutWithVisibility(changeTrackLayout, changeTrackVisibility), shownCircularDrawing, ROW_EDITED_STACK
  );
  // The dinucleotide of the Circular drawing: what the default tracks draw, and
  // a content or skew slot that sets none (OV-487). The slot summary, the
  // preset summary, and the placeholders of a slot's fields name it from here.
  /** @returns {string} */
  const circularDrawingDinucleotide = () => {
    const drawing = shownCircularDrawing();
    return normalizeNt(drawing === null ? '' : drawing.adv.nt);
  };
  // What the closed disclosure holds; a GC or AT track names its dinucleotide.
  /** @param {{ renderer?: unknown, params?: { nt?: unknown } } | null | undefined} slot */
  const circularTrackSlotOptionsSummary = (slot) => {
    if (slot?.renderer !== 'dinucleotide_content' && slot?.renderer !== 'dinucleotide_skew') return t('Gaps');
    const nt = normalizeNt(slot?.params?.nt, circularDrawingDinucleotide());
    return slot.renderer === 'dinucleotide_skew'
      ? t('{nt} · legend label, gaps, colors', { nt })
      : t('{nt} · legend label, gaps', { nt });
  };
  let nextEditorKey = 1;
  /** @param {CircularTrackSlot | null | undefined} slot */
  const circularTrackSlotEditorKey = (slot) => {
    if (!slot || typeof slot !== 'object') return 'circular-slot-invalid';
    let key = editorKeys.get(slot);
    if (!key) {
      key = `circular-editor-slot-${nextEditorKey}`;
      nextEditorKey += 1;
      editorKeys.set(slot, key);
    }
    return key;
  };

  /** @param {DrawingState} drawing */
  const annotationSetIds = (drawing) => annotationSetIdsOf(drawing.annotationSets);

  /** @param {DrawingState} drawing */
  const circularTrackValidationPlan = (drawing) => validateCustomTrackPlan({
    mode: 'circular',
    slots: drawing.adv.circular_track_slots,
    axisIndex: circularTrackAxisIndexOf(drawing.adv.circular_track_slots, drawing.adv.circular_track_slots_axis_index, drawing.form.track_type),
    trackType: drawing.form.track_type,
    depthTrackCount: circularAvailableDepthTrackCount(drawing),
    depthSourcedTrackIndexes: circularSourcedDepthTrackIndexes(drawing),
    annotationSetIds: annotationSetIds(drawing),
    featureDensityTracks: drawing.adv.feature_density_tracks,
    conservationSeries: conservationEntries(drawing)
  });

  /** @param {CircularTrackSlot | null | undefined} slot @param {unknown} [index] */
  const circularTrackSlotIssue = (slot, index = null) => {
    const drawing = shownCircularDrawing();
    if (drawing === null) return '';
    const resolvedIndex = Number.isInteger(Number(index))
      ? Number(index)
      : drawing.adv.circular_track_slots.findIndex((/** @type {CircularTrackSlot} */ candidate) => candidate === slot);
    if (resolvedIndex < 0) return '';
    return errorText((circularTrackValidationPlan(drawing).rowIssues.get(resolvedIndex) || [])
      // The Width and Radius fields show their own invalid value (TK-12).
      .filter((issue) => !(issue.code === 'geometry_invalid' && ['width', 'radius'].includes(issue.field)))
      .flatMap((issue) => issue.parts));
  };

  /** The plan's issues, each shown as `errorText(issue.parts)` and keyed by its code (codes do not repeat). */
  const circularTrackGlobalIssues = () => {
    const drawing = shownCircularDrawing();
    return drawing === null ? [] : circularTrackValidationPlan(drawing).globalIssues;
  };

  /**
   * The slots an Overlay annotation row may name: for its anchor, every
   * enabled slot with a band; for Extend to, the same without its anchor.
   * @param {DrawingState} drawing
   * @param {CircularTrackSlot | null} [slot]
   * @param {OverlaySlotReference} [key]
   * @returns {{ id: string, label: string }[]}
   */
  const anchorOptionsOf = (drawing, slot = null, key = 'anchor_slot') => (
    drawing.adv.circular_track_slots
      .filter((/** @type {CircularTrackSlot} */ candidate) => (
        candidate &&
        candidate !== slot &&
        candidate.enabled !== false &&
        !['annotations', 'ticks', 'spacer'].includes(String(candidate.renderer || '').trim()) &&
        String(candidate.id || '').trim() &&
        (key !== 'to_slot' || String(candidate.id).trim() !== String(slot?.params?.anchor_slot || '').trim())
      ))
      .map((/** @type {CircularTrackSlot} */ candidate) => ({
        id: candidate.id.trim(),
        label: t('{id} · {renderer}', { id: candidate.id.trim(), renderer: circularTrackRendererLabel(candidate.renderer) })
      }))
  );

  /**
   * @param {CircularTrackSlot | null} [slot]
   * @param {OverlaySlotReference} [key]
   * @returns {{ id: string, label: string }[]}
   */
  const circularAnnotationAnchorOptions = (slot = null, key = 'anchor_slot') => {
    const drawing = shownCircularDrawing();
    return drawing === null ? [] : anchorOptionsOf(drawing, slot, key);
  };

  /** @param {CircularTrackSlot | null | undefined} slot @param {OverlaySlotReference} [key] */
  const circularAnnotationAnchorIsKnown = (slot, key = 'anchor_slot') => {
    const reference = String(slot?.params?.[key] || '').trim();
    return !reference || circularAnnotationAnchorOptions(slot, key).some((option) => option.id === reference);
  };

  /**
   * A row placed on Overlay keeps a valid anchor or takes the only one offered,
   * and the z its layer needs (OV-1297).
   * @param {DrawingState} drawing The drawing whose slot it is.
   * @param {CircularTrackSlot | null | undefined} slot
   */
  const bindOnlyCircularAnnotationAnchor = (drawing, slot) => {
    if (!slot || slot.renderer !== 'annotations') return;
    slot.params = cloneParams(slot.params);
    const options = anchorOptionsOf(drawing, slot);
    const current = String(slot.params.anchor_slot || '').trim();
    if (!options.some((option) => option.id === current)) {
      if (options.length === 1) slot.params.anchor_slot = options[0].id;
      else delete slot.params.anchor_slot;
    }
    slot.z = overlayAnnotationZ(slot, drawing.adv.circular_track_slots);
  };

  /**
   * The Layer, anchor and Extend to selects of an Overlay annotation row (OV-1297).
   * @param {CircularTrackSlot | null | undefined} slot
   * @param {OverlaySlotReference | 'layer'} key
   * @param {unknown} value
   */
  const setCircularOverlayAnnotationParam = (slot, key, value) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    if (slot?.renderer !== 'annotations') return;
    setOverlayAnnotationParam(slot, drawing.adv.circular_track_slots, key, value);
  };

  /** Why Add track cannot add this renderer, or '' (OV-1254). @param {DrawingState} drawing @param {unknown} renderer */
  const addBlockReasonOf = (drawing, renderer) => {
    const normalizedRenderer = String(renderer || '').trim();
    return trackAddBlockReason(normalizedRenderer, {
      supported: UI_RENDERERS.includes(normalizedRenderer),
      annotationSetCount: annotationSetIds(drawing).length,
      depthSeriesCount: circularAvailableDepthTrackCount(drawing),
      featureDensityTrackCount: drawing.adv.feature_density_tracks.length
    });
  };

  /** @param {unknown} renderer */
  const circularTrackAddBlockReason = (renderer) => {
    const drawing = shownCircularDrawing();
    return drawing === null ? '' : addBlockReasonOf(drawing, renderer);
  };

  /** @param {unknown} renderer */
  const canAddCircularTrackRenderer = (renderer) => {
    const drawing = shownCircularDrawing();
    return drawing !== null && addBlockReasonOf(drawing, renderer) === '';
  };

  // Duplicate shares the availability of the other row controls (GX-01).
  /** @param {DrawingState} drawing @param {CircularTrackSlot | null | undefined} slot */
  const duplicableSlotOf = (drawing, slot) => {
    if (!slot || isManagedConservationSlot(slot) || state.sessionOperationAvailability?.()) return false;
    if (slot.enabled === false) return true;
    if (slot.renderer === 'annotations') return annotationSetIds(drawing).length > 0;
    if (slot.renderer === 'depth') return circularAvailableDepthTrackCount(drawing) > 0;
    if (slot.renderer === 'feature_density') return drawing.adv.feature_density_tracks.length > 0;
    return true;
  };

  /** @param {CircularTrackSlot | null | undefined} slot */
  const canDuplicateCircularTrackSlot = (slot) => {
    const drawing = shownCircularDrawing();
    return drawing !== null && duplicableSlotOf(drawing, slot);
  };

  /** @param {CircularTrackSlot | null | undefined} slot @param {string} mark */
  const circularAnnotationMarkSelected = (slot, mark) => {
    const selected = Array.isArray(slot?.params?.marks)
      ? slot.params.marks.map((value) => String(value).trim().toLowerCase()).filter(Boolean)
      : [];
    return selected.length === 0 || selected.includes(mark);
  };

  /** @param {CircularTrackSlot | null | undefined} slot @param {string} mark @param {unknown} checked */
  const setCircularAnnotationMarkSelected = (slot, mark, checked) => {
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    if (!slot || slot.renderer !== 'annotations' || !isAnnotationMark(mark)) return;
    slot.params = cloneParams(slot.params);
    const current = Array.isArray(slot.params.marks) && slot.params.marks.length > 0
      ? Array.from(new Set(slot.params.marks.map((value) => String(value).trim().toLowerCase())))
      : [...ANNOTATION_MARKS];
    const next = checked
      ? Array.from(new Set([...current, mark]))
      : current.filter((value) => value !== mark);
    if (next.length === 0 || next.length === ANNOTATION_MARKS.length) delete slot.params.marks;
    else slot.params.marks = next;
  };

  /** @param {CircularTrackSlot | null | undefined} slot @param {string} field @param {number} defaultValue */
  const circularAnnotationNumberValue = (slot, field, defaultValue) => {
    const raw = slot?.params?.[field];
    return raw === null || raw === undefined || raw === '' ? defaultValue : raw;
  };

  /** @param {CircularTrackSlot | null | undefined} slot @param {string} field @param {unknown} value @param {number} defaultValue */
  const setCircularAnnotationNumber = (slot, field, value, defaultValue) => {
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    if (!slot || slot.renderer !== 'annotations') return;
    slot.params = cloneParams(slot.params);
    if (value === null || value === undefined || value === '') {
      delete slot.params[field];
      return;
    }
    const numeric = Number(value);
    if (Number.isFinite(numeric) && numeric === defaultValue) delete slot.params[field];
    else slot.params[field] = numeric;
  };

  /** @param {CircularTrackSlot | null | undefined} slot */
  const circularAnnotationCoverAnchor = (slot) => slot?.params?.cover_anchor === true;

  /** @param {CircularTrackSlot | null | undefined} slot @param {unknown} checked */
  const setCircularAnnotationCoverAnchor = (slot, checked) => {
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    if (!slot || slot.renderer !== 'annotations') return;
    slot.params = cloneParams(slot.params);
    if (checked) slot.params.cover_anchor = true;
    else delete slot.params.cover_anchor;
  };

  /**
   * A managed Depth row for a series, added to `takenSlots`. Its ID is the
   * preferred one numbered with the first unused number, except that the first
   * series takes `depth` while its preferred `depth_1` is taken and `depth` is not.
   * @param {unknown} trackIndex @param {{ id?: unknown }[]} takenSlots @param {unknown} desiredCount
   */
  const makeDepthSlotForTrackIndex = (trackIndex, takenSlots, desiredCount) => {
    const normalizedIndex = Math.max(0, Number(trackIndex) || 0);
    const preferredId = Number(desiredCount) > 1 ? `depth_${normalizedIndex + 1}` : 'depth';
    const numberedId = nextNumberedId(preferredId, takenSlots);
    const id = numberedId !== preferredId && normalizedIndex === 0 && nextNumberedId('depth', takenSlots) === 'depth'
      ? 'depth'
      : numberedId;
    const slot = makeSlot({
      id,
      renderer: 'depth',
      params: {
        track_index: normalizedIndex
      }
    });
    takenSlots.push(slot);
    return slot;
  };


  // Reset is the preset reset for the current Track layout.
  const resetCircularTrackSlotsFromSimpleControls = () => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    return resetSlotsToPreset(drawing, drawing.form.track_type);
  };

  // Managed Depth rows follow Depth sources (PD-OI-058). The saved stack is
  // reconciled too, so a later Use custom stack shows the row; an empty saved
  // stack is built by Reset when the stack is enabled.
  /**
   * What a Depth file removal does to the stack, from the Depth file rows it
   * would leave. It writes nothing.
   * @param {DrawingState} drawing @param {DrawingState['files']['c_depth']} nextDepth
   */
  const circularDepthSourceLoss = (drawing, nextDepth) => depthSourceLoss(
    Array.isArray(drawing.adv.circular_track_slots) ? drawing.adv.circular_track_slots : [],
    circularSourcedDepthTrackIndexes(drawing),
    sourcedDepthTrackIndexesOf(nextDepth),
    (rows) => draftDrawsDepth('circular', { form: drawing.form, adv: { ...drawing.adv, circular_track_slots: rows } })
  );
  /** @param {DrawingState} drawing @param {number[]} previousSourced */
  const reconcileCircularDepthSlots = (drawing, previousSourced) => {
    const slots = Array.isArray(drawing.adv.circular_track_slots) ? drawing.adv.circular_track_slots : [];
    if (slots.length === 0 && !drawing.adv.circular_track_slots_enabled) return;
    // The reconciled rows are the drawing's own rows (R13: the service types them as DepthSlotRow).
    const { slots: nextSlots, additions } = /** @type {{ slots: CircularTrackSlot[], additions: number[] }} */ (
      reconcileManagedDepthSlots({ slots, previousSourced, sourced: circularSourcedDepthTrackIndexes(drawing) })
    );
    if (additions.length === 0 && nextSlots.length === slots.length) return;
    const seriesCount = circularAvailableDepthTrackCount(drawing);
    /** @type {{ id?: unknown }[]} */
    const takenSlots = [...nextSlots];
    // The shortcut copies of the new rows are rows (the service types them as Record<string, unknown>).
    const newSlots = /** @type {CircularTrackSlot[]} */ (applyCircularGeometryShortcuts(
      additions.map((trackIndex) => makeDepthSlotForTrackIndex(trackIndex, takenSlots, seriesCount)),
      circularGeometryShortcutsForState(drawing)
    ));
    let preferredInsertIndex = -1;
    nextSlots.forEach((slot, index) => {
      if (slot?.renderer === 'depth') preferredInsertIndex = index;
    });
    if (preferredInsertIndex < 0) {
      preferredInsertIndex = nextSlots.findIndex((slot) => slot?.renderer === 'ticks');
    }
    if (preferredInsertIndex < 0) {
      preferredInsertIndex = nextSlots.findIndex((slot) => slot?.renderer === 'features');
    }
    commitManagedSlotMutation(drawing, {
      nextSlots,
      newSlots,
      preferredInsertIndex: Math.max(0, preferredInsertIndex + 1)
    });
    refreshSlots(drawing);
  };

  // The only entry for Depth source changes: run the change, then reconcile.
  // It alone sets the drawing's Show Depth from its Depth sources: on with
  // the first file, off with the last (OV-82), and on when the change sets a
  // file in the shown drawing (the user's own control, or the shown
  // drawing's part of a replacement). The replacement port's write to
  // another drawing keeps that drawing's Show Depth (PD-OI-090, D-15-183).
  // The other mode's drawing is not touched (OV-101).
  /** @param {DrawingState} drawing @param {() => unknown} mutate @param {DepthSourceChange} [change] */
  const changeCircularDepthSources = (drawing, mutate, change = DEPTH_FILES_CHANGE) => {
    const previousSourced = circularSourcedDepthTrackIndexes(drawing);
    mutate();
    // Adding or removing a series reindexes the stack in its own `mutate`.
    if (change.series === 'same') reconcileCircularDepthSlots(drawing, previousSourced);
    const show = shownAfterSourceChange({
      wasSourced: previousSourced.length > 0,
      isSourced: circularSourcedDepthTrackIndexes(drawing).length > 0,
      inShownDrawing: drawing.id === state.activeDrawing().id,
      change
    });
    if (show !== null) drawing.form.show_depth = show;
  };

  /**
   * The slot ids of the managed ring rows a change of the comparison sources
   * takes out of the stack, from the sources it would leave and how it would
   * move the rings' keys (`RingKeyChanges`). It writes nothing.
   * The rows follow their sources only while the stack is in use
   * (`refreshCircularConservationSlots`).
   * @param {DrawingState} drawing @param {readonly ConservationSlotEntry[]} entries
   * @param {RingKeyChanges} [keyChanges]
   * @returns {Set<string>}
   */
  const circularConservationRowsLeaving = (drawing, entries, keyChanges = NO_RING_KEY_CHANGES) => (
    drawing.adv.circular_track_slots_enabled === true
      ? new Set([...managedRowsWithoutSource(drawing.adv.circular_track_slots, entries, keyChanges)].map((slot) => String(slot.id)))
      : new Set()
  );

  /** @param {DrawingState} drawing */
  const syncConservationSlots = (drawing) => {
    const entries = conservationEntries(drawing);
    /** @type {CircularTrackSlot[]} */
    const slots = Array.isArray(drawing.adv.circular_track_slots)
      ? drawing.adv.circular_track_slots
      : [];
    const leaving = managedRowsWithoutSource(slots, entries);
    const existingIds = new Set(slots.map((slot) => String(slot?.id || '').trim()).filter(Boolean));
    const entryByKey = new Map(entries.map((entry) => [String(entry.sourceKey || ''), entry]));
    const entryOrderByKey = new Map(entries.map((entry, index) => [String(entry.sourceKey || ''), index]));

    /** @type {CircularTrackSlot[]} */
    const nextSlots = [];
    const presentKeys = new Set();
    slots.forEach((slot) => {
      if (leaving.has(slot)) return;
      if (!isManagedConservationSlot(slot)) {
        nextSlots.push(slot);
        return;
      }
      const key = managedConservationSlotKey(slot);
      refreshManagedConservationSlot(slot, entryByKey.get(key), entryOrderByKey.get(key) ?? presentKeys.size);
      presentKeys.add(key);
      nextSlots.push(slot);
    });

    /** @type {CircularTrackSlot[]} */
    const missingSlots = [];
    entries.forEach((entry, index) => {
      const key = String(entry.sourceKey || '');
      if (!key || presentKeys.has(key)) return;
      missingSlots.push(makeManagedConservationSlot(entry, index, existingIds));
      presentKeys.add(key);
    });

    commitManagedSlotMutation(drawing, { nextSlots, newSlots: missingSlots, preferredInsertIndex: ringRowInsertIndex(nextSlots) });
    orderRingRowsBySeries(drawing, entryOrderByKey);
    refreshSlots(drawing);
    // A series that puts a ring outside the Axis after one inside it (moved while Use custom stack was off) takes the
    // rows' order, so the list and the drawn rings keep one order (D-14) and no ring changes its side (D-24, OV-3958).
    if (orderSeriesByRingRows(drawing.circularConservation.series, drawing.adv.circular_track_slots)) syncConservationSlots(drawing);
  };

  /**
   * Reset to preset: the stack `preset` builds, with the comparison ring rows. The Overview button builds its stack
   * here with its `controls` (app/overview-preset.js).
   * @type {RebuildCircularStack}
   */
  const resetSlotsToPreset = (drawing, preset, controls = {}) => {
    const normalizedPreset = normalizeCircularTrackPreset(preset);
    const { axisIndex, slots } = circularPresetStack(drawing, normalizedPreset, controls);
    drawing.adv.circular_track_slots_axis_index = axisIndex;
    drawing.form.track_type = normalizedPreset;
    drawing.adv.circular_track_slots.splice(0, drawing.adv.circular_track_slots.length, ...slots);
    syncConservationSlots(drawing);
  };

  /** @param {unknown} preset */
  const resetCircularTrackSlotsToPreset = (preset) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    return resetSlotsToPreset(drawing, preset);
  };

  /**
   * Use custom stack. Turning it on may give the series the ring rows' order (`syncConservationSlots`, OV-3958), so it
   * is admitted as every other writer of the ring order is, never while a run processes (D-25, D-34).
   * @param {unknown} enabled
   */
  const setCircularTrackSlotsEnabled = (enabled) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability?.('not-during-run');
    if (sessionBusy) return sessionBusy;
    // Turned off, a stack the request drew stays placed about the index Generate placed it about (OV-3926).
    if (!enabled) return void Object.assign(drawing.adv, turnedOffTrackStack(drawing.adv, 'circular', circularTrackAxisIndexOf(
      drawing.adv.circular_track_slots, drawing.adv.circular_track_slots_axis_index, drawing.form.track_type)));
    const rebuild = buildsTrackStackFromSimpleControls(drawing.adv, 'circular',
      circularStacksNoSessionSaved(drawing.adv.nt, drawing.form.track_type));
    drawing.adv.circular_track_slots_enabled = true;
    if (rebuild) {
      // A stack nobody arranged is built from the simple controls (OV-3174, OV-3926).
      resetSlotsToPreset(drawing, drawing.form.track_type);
    } else {
      // The stack it turns on holds the managed comparison ring rows and the rows of the Region Annotation sets it does not name (D-35).
      syncConservationSlots(drawing);
      drawing.adv.circular_track_slots_axis_index = prependMissingAnnotationTrackSlots(drawing.adv.circular_track_slots,
        axisIndexForCurrentSlots(drawing, drawing.adv.circular_track_slots),
        drawing.annotationSets, 'circular', (added) => normalizeCircularTrackSlots(added, drawing.adv.nt, drawing.form.track_type), CIRCULAR_SLOT_SIZE_FIELDS);
    }
  };

  /**
   * @param {string} renderer
   * @param {string | null} [setId] The set a new Annotations row draws: '' for none yet (the row asks for one), null
   *   for the first set no row names (`annotationSetForNewRow`; the root asks when every set has a row).
   */
  const addCircularTrackSlot = (renderer, setId = null) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    if (addBlockReasonOf(drawing, renderer) !== '') return;
    normalizeSlots(drawing);
    const slot = createCircularTrackSlotForRenderer(renderer, drawing.adv.circular_track_slots, drawing.adv.nt);
    if (slot.renderer === 'annotations') {
      slot.params.set_id = setId ?? annotationSetForNewRow(drawing.adv.circular_track_slots, drawing.annotationSets) ?? '';
    } else if (slot.renderer === 'depth') {
      slot.params.track_index = nextDepthSlotTrackIndex(drawing.adv.circular_track_slots, circularAvailableDepthTrackCount(drawing));
    } else if (slot.renderer === 'feature_density') {
      slot.params.track = nextFeatureDensitySlotTrack(drawing.adv.feature_density_tracks, drawing.adv.circular_track_slots);
    }
    drawing.adv.circular_track_slots.push(slot);
    normalizeSlots(drawing);
  };

  /** @param {unknown} index */
  const duplicateCircularTrackSlot = (index) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    normalizeSlots(drawing);
    const idx = Number(index);
    if (!Number.isInteger(idx) || idx < 0 || idx >= drawing.adv.circular_track_slots.length) return;
    if (!duplicableSlotOf(drawing, drawing.adv.circular_track_slots[idx])) return;
    const source = normalizeCircularTrackSlot(drawing.adv.circular_track_slots[idx], idx, drawing.adv.nt, drawing.form.track_type);
    const duplicate = createCircularTrackSlotForRenderer(source.renderer, drawing.adv.circular_track_slots, drawing.adv.nt);
    duplicate.id = nextCopyId(String(source.id || '') || duplicate.id, drawing.adv.circular_track_slots);
    duplicate.enabled = source.enabled;
    duplicate.width = source.width;
    duplicate.radius = source.radius;
    duplicate.inner_gap_px = source.inner_gap_px;
    duplicate.outer_gap_px = source.outer_gap_px;
    duplicate.side = source.side;
    duplicate.z = source.z;
    duplicate.params = cloneParams(source.params);
    drawing.adv.circular_track_slots.splice(idx + 1, 0, duplicate);
    const axis = axisIndexForCurrentSlots(drawing, drawing.adv.circular_track_slots);
    if (idx < axis) drawing.adv.circular_track_slots_axis_index = axis + 1;
    normalizeSlots(drawing);
  };

  /**
   * @param {unknown} index
   * @param {(() => void) | Event} [turnOffReaching] Turns off the rows that start at or extend to it
   *   (`askTrackHide`); a template's trailing event never arrives (`featureSlotEdits` takes it).
   */
  const removeCircularTrackSlot = (index, turnOffReaching) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    const idx = Number(index);
    if (!Number.isInteger(idx) || idx < 0 || idx >= drawing.adv.circular_track_slots.length) return;
    const axis = /** @type {number} */ (axisIndexAfterRowRemoval(drawing.adv.circular_track_slots, axisIndexForCurrentSlots(drawing, drawing.adv.circular_track_slots), idx));
    drawing.adv.circular_track_slots.splice(idx, 1);
    drawing.adv.circular_track_slots_axis_index = Math.min(axis, drawing.adv.circular_track_slots.length);
    if (typeof turnOffReaching === 'function') turnOffReaching();
    normalizeSlots(drawing);
  };

  /**
   * The admission of a stack move of the row at `index`. A managed ring row's move moves its ring in the series too
   * (one ring order, OV-3852), so it refuses while a run processes, as Move series does (D-25); any other row's move
   * refuses only while a Session operation holds the inputs. The row's arrows and Axis items read the same answer.
   * @param {DrawingState} drawing @param {unknown} index
   * @returns {SessionBusy | null}
   */
  const stackMoveAvailability = (drawing, index) => state.sessionOperationAvailability?.(
    isManagedConservationSlot(drawing.adv.circular_track_slots[Number(index)]) ? 'not-during-run' : 'mutation'
  ) ?? null;
  /** @param {unknown} index */
  const circularTrackSlotMoveAvailability = (index) => {
    const drawing = shownCircularDrawing();
    return drawing === null ? null : stackMoveAvailability(drawing, index);
  };

  /** @param {unknown} fromIndex @param {unknown} toIndex */
  const moveCircularTrackSlot = (fromIndex, toIndex) => moveSlotOf(state.activeDrawing(), fromIndex, toIndex);
  const moveSlotOf = reassigningRingColors((/** @type {DrawingState} */ drawing, /** @type {unknown} */ fromIndex, /** @type {unknown} */ toIndex) => {
    const sessionBusy = stackMoveAvailability(drawing, fromIndex);
    if (sessionBusy) return sessionBusy;
    if (wouldCircularTrackSlotMoveCrossAxis(drawing, fromIndex, toIndex)) return;
    normalizeSlots(drawing);
    const from = Number(fromIndex);
    const to = Number(toIndex);
    if (
      !Number.isInteger(from) ||
      !Number.isInteger(to) ||
      from < 0 ||
      to < 0 ||
      from >= drawing.adv.circular_track_slots.length ||
      to >= drawing.adv.circular_track_slots.length ||
      from === to
    ) {
      return;
    }
    const [moved] = drawing.adv.circular_track_slots.splice(from, 1);
    drawing.adv.circular_track_slots.splice(to, 0, moved);
    normalizeSlots(drawing);
  }, syncConservationSlots);

  /** @param {DrawingState} drawing @param {unknown} index @param {unknown} direction */
  const canMoveSlotOf = (drawing, index, direction) => {
    const idx = Number(index);
    const step = Number(direction);
    if (!Number.isInteger(idx) || !Number.isInteger(step) || step === 0) return false;
    const target = idx + Math.sign(step);
    return !wouldCircularTrackSlotMoveCrossAxis(drawing, idx, target);
  };

  /** @param {DrawingState} drawing @param {unknown} index */
  const canMoveSlotOutsideOf = (drawing, index) => {
    const idx = Number(index);
    const normalized = normalizedSlotsForCurrentState(drawing);
    if (!Number.isInteger(idx) || idx < 0 || idx >= normalized.length) return false;
    if (effectiveSlotPlacement(normalized[idx], drawing.form.track_type) === 'overlay') return true;
    return idx >= currentAxisIndex(drawing, normalized);
  };

  /** @param {DrawingState} drawing @param {unknown} index */
  const canMoveSlotInsideOf = (drawing, index) => {
    const idx = Number(index);
    const normalized = normalizedSlotsForCurrentState(drawing);
    if (!Number.isInteger(idx) || idx < 0 || idx >= normalized.length) return false;
    if (effectiveSlotPlacement(normalized[idx], drawing.form.track_type) === 'overlay') return true;
    return idx < currentAxisIndex(drawing, normalized);
  };

  /** @param {DrawingState} drawing @param {unknown} index */
  const canMoveSlotToAxisOf = (drawing, index) => {
    const idx = Number(index);
    const normalized = normalizedSlotsForCurrentState(drawing);
    if (!Number.isInteger(idx) || idx < 0 || idx >= normalized.length) return false;
    const slot = normalized[idx];
    return ['features', 'ticks', 'annotations'].includes(slot?.renderer) && effectiveSlotPlacement(slot, drawing.form.track_type) !== 'overlay';
  };

  /** @param {unknown} index @param {unknown} direction */
  const canMoveCircularTrackSlot = (index, direction) => {
    const drawing = shownCircularDrawing();
    return drawing !== null && canMoveSlotOf(drawing, index, direction);
  };
  /** @param {unknown} index */
  const canMoveCircularTrackSlotOutside = (index) => {
    const drawing = shownCircularDrawing();
    return drawing !== null && canMoveSlotOutsideOf(drawing, index);
  };
  /** @param {unknown} index */
  const canMoveCircularTrackSlotInside = (index) => {
    const drawing = shownCircularDrawing();
    return drawing !== null && canMoveSlotInsideOf(drawing, index);
  };
  /** @param {unknown} index */
  const canMoveCircularTrackSlotToAxis = (index) => {
    const drawing = shownCircularDrawing();
    return drawing !== null && canMoveSlotToAxisOf(drawing, index);
  };

  const moveCircularTrackSlotToPlacement = reassigningRingColors((/** @type {DrawingState} */ drawing, /** @type {unknown} */ index, /** @type {unknown} */ placement) => {
    const sessionBusy = stackMoveAvailability(drawing, index);
    if (sessionBusy) return sessionBusy;
    const idx = Number(index);
    if (!Number.isInteger(idx) || idx < 0 || idx >= drawing.adv.circular_track_slots.length) return;
    normalizeSlots(drawing);
    if (idx >= drawing.adv.circular_track_slots.length) return;
    const targetPlacement = normalizePlacement(placement);

    const directOverlaySlot = drawing.adv.circular_track_slots[idx];
    if (directOverlaySlot?.renderer === 'annotations' && targetPlacement !== 'overlay') {
      directOverlaySlot.params = cloneParams(directOverlaySlot.params);
      OVERLAY_ANNOTATION_PARAMS.forEach((key) => { delete directOverlaySlot.params[key]; });
    }
    if (targetPlacement === 'overlay' && directOverlaySlot?.renderer === 'annotations') {
      syncSlotPlacementFromSide(directOverlaySlot, 'overlay');
      directOverlaySlot.params = cloneParams(directOverlaySlot.params);
      bindOnlyCircularAnnotationAnchor(drawing, directOverlaySlot);
      normalizeSlots(drawing);
      return;
    }

    if (targetPlacement === 'overlay') {
      const movedSlot = drawing.adv.circular_track_slots[idx];
      if (!movedSlot) return;
      const movedPreviousPlacement = effectiveSlotPlacement(movedSlot, drawing.form.track_type);
      const existingAxisIndex = drawing.adv.circular_track_slots.findIndex((/** @type {CircularTrackSlot} */ slot, /** @type {number} */ slotIndex) => (
        slotIndex !== idx && isOnAxisSlot(slot, drawing.form.track_type)
      ));
      if (existingAxisIndex >= 0) {
        const existingAxisSlot = drawing.adv.circular_track_slots[existingAxisIndex];
        const demotedPlacement = movedPreviousPlacement === 'overlay' ? 'inside' : movedPreviousPlacement;
        syncSlotPlacementFromSide(existingAxisSlot, demotedPlacement);
        syncSlotPlacementFromSide(movedSlot, 'overlay');
        drawing.adv.circular_track_slots[existingAxisIndex] = movedSlot;
        drawing.adv.circular_track_slots[idx] = existingAxisSlot;
        drawing.adv.circular_track_slots_axis_index = existingAxisIndex;
        normalizeSlots(drawing);
        return;
      }
    }

    let axis = axisIndexForCurrentSlots(drawing, drawing.adv.circular_track_slots);
    const [slot] = drawing.adv.circular_track_slots.splice(idx, 1);
    if (!slot) return;
    if (idx < axis) axis -= 1;
    syncSlotPlacementFromSide(slot, targetPlacement);
    if (targetPlacement === 'outside') {
      drawing.adv.circular_track_slots.splice(axis, 0, slot);
      drawing.adv.circular_track_slots_axis_index = axis + 1;
    } else if (targetPlacement === 'overlay') {
      drawing.adv.circular_track_slots.splice(axis, 0, slot);
      drawing.adv.circular_track_slots_axis_index = axis;
    } else {
      const onAxisIndex = drawing.adv.circular_track_slots.findIndex((/** @type {CircularTrackSlot} */ candidate) => (
        isOnAxisSlot(candidate, drawing.form.track_type)
      ));
      const insertIndex = onAxisIndex >= 0 ? onAxisIndex + 1 : axis;
      drawing.adv.circular_track_slots.splice(insertIndex, 0, slot);
      drawing.adv.circular_track_slots_axis_index = onAxisIndex >= 0 ? onAxisIndex : axis;
    }
    normalizeSlots(drawing);
  }, syncConservationSlots);

  /** @param {unknown} index */
  const moveCircularTrackSlotOutside = (index) => {
    const drawing = state.activeDrawing();
    if (!canMoveSlotOutsideOf(drawing, index)) return;
    return moveCircularTrackSlotToPlacement(drawing, index, 'outside');
  };

  /** @param {unknown} index */
  const moveCircularTrackSlotInside = (index) => {
    const drawing = state.activeDrawing();
    if (!canMoveSlotInsideOf(drawing, index)) return;
    return moveCircularTrackSlotToPlacement(drawing, index, 'inside');
  };

  /** @param {unknown} index */
  const moveCircularTrackSlotToAxis = (index) => {
    const drawing = state.activeDrawing();
    if (!canMoveSlotToAxisOf(drawing, index)) return;
    moveCircularTrackSlotToPlacement(drawing, index, 'overlay');
  };

  /** @param {CircularTrackSlot | null | undefined} slot @param {string | undefined} renderer */
  const updateCircularTrackSlotRenderer = (slot, renderer) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    // A renderer that is still undefined is no member of the list, so the guard below returns.
    renderer = /** @type {string} */ (renderer || slot?.renderer);
    if (!slot || !SUPPORTED_RENDERERS.includes(renderer)) return;
    slot.params = renderer === slot.renderer ? cloneParams(slot.params) : paramsKeptOnRendererChange(slot.params, renderer);
    slot.renderer = renderer;
    slot.side = normalizeSlotSide(slot.side);
    if (renderer === 'ticks') {
      delete slot.params['axis'];
      slot.params.tick_label_layout = normalizeTickLabelLayout(
        slot.params.tick_label_layout ??
          tickLabelLayoutFromSides(slot.params.label_side, slot.params.tick_side)
      );
      delete slot.params.label_side;
      delete slot.params.tick_side;
      if (normalizeOptionalText(slot.params.preset) === null) delete slot.params.preset;
      else slot.params.preset = normalizeCircularTrackPreset(slot.params.preset);
    } else if (renderer === 'features') {
      slot.params.lane_direction = laneDirectionForSide(slot.side);
    } else if (renderer === 'dinucleotide_content' || renderer === 'dinucleotide_skew') {
      slot.params.nt = normalizeNt(slot.params.nt, normalizeNt(drawing.adv.nt));
    } else if (renderer === 'annotations') {
      slot.side = slot.side === 'overlay' ? 'overlay' : 'outside';
      // The row itself names no set yet, so it does not count against one.
      slot.params.set_id = String(slot.params.set_id || annotationSetForNewRow(drawing.adv.circular_track_slots, drawing.annotationSets) || '');
      slot.params.overflow = 'error';
      slot.params.show_labels = true;
      slot.params.layer = 'foreground';
    } else if (renderer === 'feature_density' && !slot.params.track) {
      slot.params.track = nextFeatureDensitySlotTrack(drawing.adv.feature_density_tracks, drawing.adv.circular_track_slots);
    }
    normalizeSlots(drawing);
  };

  /** @param {DrawingState} drawing @param {string} renderer */
  const activeCircularTrackSlotsForRenderer = (drawing, renderer) => {
    refreshSlots(drawing);
    return drawing.adv.circular_track_slots.filter((/** @type {CircularTrackSlot} */ slot) => (
      slot &&
      slot.enabled !== false &&
      String(slot.renderer || '').trim() === renderer &&
      slotUsesDrawingDinucleotide(slot, drawing.adv.nt)
    ));
  };

  /**
   * Hiding a GC track turns off the enabled stack rows that draw it, also with
   * the custom stack off. It asks first, naming the rows that start at or extend
   * to them (`askTrackHide`), with the stack on also when no row does; null when
   * nothing asks.
   * @param {DrawingState} drawing
   * @param {string} renderer
   * @param {(turnOffReaching: () => void) => unknown} apply
   * @param {() => boolean} unchanged
   * @returns {Promise<unknown> | null}
   */
  const askCircularSuppressOverride = (drawing, renderer, apply, unchanged) => {
    const hidden = activeCircularTrackSlotsForRenderer(drawing, renderer);
    // The Hide control of GC content or GC skew.
    const texts = ownEntry(SUPPRESS_TEXT_BY_RENDERER, renderer);
    if (hidden.length === 0 || !texts) return null;
    const stackInUse = Boolean(drawing.adv.circular_track_slots_enabled);
    return askTrackHide({ askChoice, runUndoable }, {
      rows: () => drawing.adv.circular_track_slots,
      mode: 'circular',
      hiding: new Set(hidden.map((/** @type {CircularTrackSlot} */ slot) => String(slot.id))),
      asksAlone: stackInUse,
      question: (numbers) => ({
        title: texts.title(),
        // "Your custom track stack has..." is not the drawing's state when the stack is off.
        ...(stackInUse ? { description: texts.description(hidden.length) } : {}),
        action: numbers.length ? texts.hideWith(numbers) : texts.hide(),
        keep: texts.keep()
      }),
      label: ownEntry(SUPPRESS_CONTROL_LABEL_BY_RENDERER, renderer) || msg('Hide track'),
      unchanged,
      apply
    });
  };

  /** @typedef {{ target?: { checked: boolean } | null } | null} CircularSuppressToggleEvent The checkbox change event of a Suppress control. */

  /**
   * @param {DrawingState} drawing
   * @param {string} key
   * @param {unknown} checked
   * @param {CircularSuppressToggleEvent} [event]
   */
  const setCircularSuppressControl = (drawing, key, checked, event = null) => {
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    const renderer = SUPPRESS_RENDERER_BY_KEY[key];
    if (!renderer) return;
    // Every renderer of SUPPRESS_RENDERER_BY_KEY has a form key.
    const formKey = /** @type {string} */ (ownEntry(SUPPRESS_FORM_KEY_BY_RENDERER, renderer));
    const nextChecked = Boolean(checked);
    const previousChecked = Boolean(drawing.form?.[formKey]);

    if (nextChecked === previousChecked) {
      if (event?.target) event.target.checked = previousChecked;
      return;
    }

    /** @param {() => void} [turnOffReaching] */
    const apply = (turnOffReaching = () => {}) => changeTrackVisibility(() => {
      drawing.form[formKey] = nextChecked;
      turnOffReaching();
      refreshSlots(drawing);
    });
    const asked = nextChecked ? askCircularSuppressOverride(drawing, renderer, apply,
      () => state.activeDrawing() === drawing && !state.sessionOperationAvailability?.() && Boolean(drawing.form[formKey]) === previousChecked) : null;
    if (asked) {
      // The checkbox shows the kept value until the choice; the chosen hide is one History step.
      if (event?.target) event.target.checked = previousChecked;
      return asked;
    }
    apply();
    if (event?.target) event.target.checked = nextChecked;
  };

  /** @param {unknown} value */
  const setCircularDinucleotide = (value) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    drawing.adv.nt = String(value ?? '');
    projectCircularSuppressControls(drawing);
  };

  /**
   * @param {CircularTrackSlot | null | undefined} slot
   * @param {unknown} value
   */
  const setCircularTrackSlotNt = (slot, value) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    if (!slot) return;
    slot.params = cloneParams(slot.params);
    slot.params.nt = String(value ?? '').trim();
    projectCircularSuppressControls(drawing);
  };

  /** @param {unknown} checked @param {CircularSuppressToggleEvent} [event] */
  const setCircularGcSuppressed = (checked, event = null) => {
    const drawing = state.activeDrawing();
    return setCircularSuppressControl(drawing, 'gc_content', checked, event);
  };

  /** @param {unknown} checked @param {CircularSuppressToggleEvent} [event] */
  const setCircularSkewSuppressed = (checked, event = null) => {
    const drawing = state.activeDrawing();
    return setCircularSuppressControl(drawing, 'gc_skew', checked, event);
  };

  /** A record layout's Hide GC Skew (one circle draws none), projected onto the rows as the checkbox does, marks included, without its question, so the marked rows come back when the layout is left (R10). @param {DrawingState} drawing @param {boolean} hidden */
  const projectCircularSkewHidden = (drawing, hidden) => changeTrackVisibility(() => {
    drawing.form.suppress_skew = hidden; refreshSlots(drawing);
  });

  /**
   * @param {CircularTrackSlot | null | undefined} slot @param {unknown} enabled
   * @param {(() => void) | Event} [turnOffReaching] Turns off the rows that start at or extend to it
   *   (`askTrackHide`); a template's trailing event never arrives (`featureSlotEdits` takes it).
   */
  const setCircularTrackSlotEnabled = (slot, enabled, turnOffReaching) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    if (!slot || circularTrackSlotHiddenBySuppressForm(slot, drawing.form, drawing.adv.nt)) return;
    slot.enabled = Boolean(enabled);
    if (typeof turnOffReaching === 'function') turnOffReaching();
    if (slot.params && typeof slot.params === 'object' && !Array.isArray(slot.params)) {
      const token = ownEntry(SUPPRESS_KEY_BY_RENDERER, String(slot.renderer || '').trim());
      if (token && slot.params[GLOBAL_SUPPRESS_PARAM] === token) {
        slot.params = cloneParams(slot.params);
        delete slot.params[GLOBAL_SUPPRESS_PARAM];
      }
    }
    normalizeSlots(drawing);
  };

  /** @param {CircularTrackSlot | null | undefined} slot */
  const circularTrackSlotHiddenBySuppress = (slot) => {
    const drawing = shownCircularDrawing();
    return drawing !== null && circularTrackSlotHiddenBySuppressForm(slot, drawing.form, drawing.adv.nt);
  };

  /** @param {CircularTrackSlot | null | undefined} slot */
  const circularTrackSlotEffectiveEnabled = (slot) => (
    Boolean(slot?.enabled !== false) && !circularTrackSlotHiddenBySuppress(slot)
  );

  /** @param {CircularTrackSlot | null | undefined} slot */
  const circularTrackSlotSuppressMessage = (slot) => {
    if (!circularTrackSlotHiddenBySuppress(slot)) return '';
    return ownEntry(SUPPRESS_TEXT_BY_RENDERER, String(slot?.renderer || '').trim())?.hiddenBy() ?? '';
  };

  // A placement select (the Annotations row's) moves the row across the Axis
  // boundary as the row menu does; writing its side alone made the boundary
  // follow it and flipped the other rows (OV-1263).
  /** @param {CircularTrackSlot | null | undefined} slot @param {unknown} placement */
  const updateCircularTrackSlotPlacement = (slot, placement) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    if (!slot || !SUPPORTED_RENDERERS.includes(slot.renderer) || normalizeOptionalText(placement) === null) return;
    const index = drawing.adv.circular_track_slots.indexOf(slot);
    if (index < 0 || effectiveSlotPlacement(slot, drawing.form.track_type) === normalizePlacement(placement)) return;
    return moveCircularTrackSlotToPlacement(drawing, index, placement);
  };

  /** @param {CircularTrackSlot | null | undefined} slot @param {unknown} laneDirection */
  const updateCircularTrackFeatureLane = (slot, laneDirection) => {
    const drawing = state.activeDrawing();
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    if (!slot || slot.renderer !== 'features') return;
    slot.params = cloneParams(slot.params);
    const explicitLaneDirection = normalizeOptionalText(laneDirection);
    if (explicitLaneDirection === null) {
      delete slot.params.lane_direction;
      slot.side = null;
      normalizeSlots(drawing);
      return;
    }
    const normalizedLaneDirection = normalizeLaneDirection(explicitLaneDirection);
    const index = drawing.adv.circular_track_slots.findIndex((/** @type {CircularTrackSlot} */ candidate) => candidate === slot);
    if (index >= 0) {
      moveCircularTrackSlotToPlacement(drawing, index, sideForLaneDirection(normalizedLaneDirection));
      return;
    }
    slot.params.lane_direction = normalizedLaneDirection;
    slot.side = sideForLaneDirection(slot.params.lane_direction);
    normalizeSlots(drawing);
  };

  /** @param {string} renderer */
  const circularTrackRendererLabel = (renderer) => tm(ownEntry(RENDERER_LABELS, renderer) || renderer);
  /** @param {string} renderer */
  const supportsCircularTrackSlotPlacement = (renderer) => SUPPORTED_RENDERERS.includes(renderer);
  /** @param {CircularTrackSlot | null | undefined} slot */
  const isManagedCircularConservationSlot = (slot) => isManagedConservationSlot(slot);
  /** @param {CircularTrackSlot | null | undefined} slot */
  const circularTrackSlotDisplayLabel = (slot) => {
    if (isManagedConservationSlot(slot)) {
      return String(slot?.params?.label || slot?.params?.fileName || slot?.id || t('Conservation')).trim();
    }
    return circularTrackRendererLabel(/** @type {string} */ (slot?.renderer)); // no slot: no label, as the unkeyed label table gives none
  };
  /** @param {CircularTrackSlot | null | undefined} slot */
  const circularTrackSlotDisplayMeta = (slot) => {
    if (isManagedConservationSlot(slot)) {
      return String(slot?.params?.fileName || slot?.params?.series_key || '').trim();
    }
    return '';
  };
  /** @param {CircularTrackSlot | null | undefined} slot */
  const circularTrackSlotLegendLabelPlaceholder = (slot) => {
    const renderer = String(slot?.renderer || '').trim();
    if (renderer === 'dinucleotide_content' || renderer === 'dinucleotide_skew') {
      const nt = normalizeNt(slot?.params?.nt ?? slot?.params?.dinucleotide, circularDrawingDinucleotide());
      return renderer === 'dinucleotide_content' ? `${nt} content` : `${nt} skew`;
    }
    return t('Legend label');
  };
  /** A ring row shows the colour its ring draws (`effectiveRingColor`). @param {CircularTrackSlot | null | undefined} slot */
  const circularTrackSlotColor = (slot) => {
    if (isManagedConservationSlot(slot)) return ringSwatchColor(String(slot?.params?.color || '').trim(), shownCircularDrawing());
    return '';
  };

  /** @param {CircularTrackSlot | null | undefined} slot @param {string} key */
  const circularTrackSlotHasSkewColorOverride = (slot, key) => (
    slot?.renderer === 'dinucleotide_skew' &&
    normalizeOptionalText(slot?.params?.[key]) !== null
  );

  /** @param {CircularTrackSlot | null | undefined} slot @param {string} key */
  const circularTrackSlotSkewColorValue = (slot, key) => {
    const drawing = shownCircularDrawing();
    if (drawing === null) return '';
    return resolveTrackSlotSkewColorValue(/** @type {any} */ ({
      slot,
      key,
      currentColors: drawing.currentColors,
      paletteDefinitions: state.paletteDefinitions,
      selectedPalette: drawing.selectedPalette
    }));
  };

  /** @param {CircularTrackSlot | null | undefined} slot @param {string} key @param {unknown} value */
  const setCircularTrackSlotSkewColor = (slot, key, value) => {
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    if (!slot || slot.renderer !== 'dinucleotide_skew' || !['positive_color', 'negative_color'].includes(key)) return;
    slot.params = cloneParams(slot.params);
    const color = normalizeColorParam(value);
    if (color === null) delete slot.params[key];
    else slot.params[key] = color;
  };

  /** @param {CircularTrackSlot | null | undefined} slot @param {string} key */
  const clearCircularTrackSlotSkewColor = (slot, key) => {
    const sessionBusy = state.sessionOperationAvailability?.();
    if (sessionBusy) return sessionBusy;
    if (!slot || slot.renderer !== 'dinucleotide_skew' || !['positive_color', 'negative_color'].includes(key)) return;
    slot.params = cloneParams(slot.params);
    delete slot.params[key];
  };

  const circularTrackSlots = () => {
    const drawing = shownCircularDrawing();
    if (drawing === null) return [];
    return (
      Array.isArray(drawing.adv.circular_track_slots)
        ? drawing.adv.circular_track_slots.map((/** @type {CircularTrackSlot} */ slot, /** @type {number} */ index) => ({ kind: STACK_ENTRY_SLOT, slot, index }))
        : []
    );
  };

  const circularTrackStackEntries = () => {
    const drawing = shownCircularDrawing();
    if (drawing === null) return [];
    /** @type {CircularTrackSlot[]} */
    const slots = Array.isArray(drawing.adv.circular_track_slots) ? drawing.adv.circular_track_slots : [];
    const axisIndex = currentAxisIndex(drawing, slots);
    const entries = [];
    let axisRendered = false;
    slots.forEach((slot, index) => {
      const onAxis = isOnAxisSlot(slot, drawing.form.track_type);
      if (index === axisIndex && !onAxis) {
        entries.push({ kind: STACK_ENTRY_AXIS, key: 'axis' });
        axisRendered = true;
      }
      if (onAxis && !axisRendered) {
        axisRendered = true;
      }
      entries.push({ kind: STACK_ENTRY_SLOT, slot, index, onAxis });
    });
    if (!axisRendered || axisIndex >= slots.length) {
      entries.push({ kind: STACK_ENTRY_AXIS, key: 'axis' });
    }
    return entries;
  };

  /** @param {CircularTrackSlot} slot */
  const circularTrackSlotCliSpec = (slot) => {
    const drawing = state.activeDrawing();
    refreshSlots(drawing);
    return buildCircularTrackSlotSpec(slot, drawing.adv.nt, drawing.form.track_type);
  };

  /** @param {CircularTrackSlot} slot @param {'width' | 'radius'} field @param {unknown} scalar */
  const updateCircularTrackSlotMeasure = (slot, field, scalar) => {
    const drawing = state.activeDrawing();
    if (!['width', 'radius'].includes(field) || !drawing.adv.circular_track_slots.includes(slot)) return;
    const numericLeaf = scalar && typeof scalar === 'object' && !Array.isArray(scalar)
      ? /** @type {{ value?: unknown }} */ (scalar).value : scalar; // a plain object past the guard
    if (typeof numericLeaf === 'number' && !Number.isFinite(numericLeaf)) {
      parseOptionalCircularScalar(scalar, `Circular track slot '${slot.id}' ${field}`);
    }
    if (slot[field] !== scalar) slot[field] = scalar;
  };

  /**
   * The gap fields' writer (on commit, so a half-typed `1.` is not rewritten).
   * @param {CircularTrackSlot} slot
   * @param {'inner_gap_px' | 'outer_gap_px'} field
   * @param {unknown} text
   */
  const updateCircularTrackSlotGap = (slot, field, text) => {
    if (!['inner_gap_px', 'outer_gap_px'].includes(field)) return;
    const normalized = normalizeGapText(typeof text === 'string' ? text.trim() : text, field);
    if (slot[field] !== normalized) slot[field] = /** @type {string | null} */ (normalized);
  };

  /** @param {CircularTrackSlot | null | undefined} slot @param {string} field */
  const circularSlotManualValue = (slot, field) => {
    if (!slot) return '';
    if (field === 'width') return slot.width;
    if (field === 'radius') return slot.radius;
    if (field === 'inner_gap_px') return slot.inner_gap_px;
    if (field === 'outer_gap_px') return slot.outer_gap_px;
    return '';
  };

  const selectedResultIndexValue = () => Number(state?.selectedResultIndex?.value ?? 0) || 0;

  /** @param {string | undefined} slotId */
  const circularSlotGeometryLookup = (slotId) => (/** @type {any} */ ({
    geometry: String(state?.trackSlotResolvedGeometry?.value?.mode || '') === 'circular'
      ? state.trackSlotResolvedGeometry.value
      : null,
    resultIndex: selectedResultIndexValue(),
    recordIndex: 0,
    slotId
  }));

  // Only a rendered row has resolved geometry. Any other row, and every row
  // before the first Generate, shows the Auto width and gaps it asks for as an
  // estimate (TK-15) and no radius: the layout places it (OV-1712). The text is
  // given also while the field holds a value: a gap field's hidden width copy
  // measures it (`v-hint-width`), so typing a value does not move the row.
  /** @param {CircularTrackSlot | null | undefined} slot @param {number} _slotIndex @param {string} field */
  const circularTrackSlotGeometryValueText = (slot, _slotIndex, field) => {
    const drawing = shownCircularDrawing();
    if (drawing === null) return '';
    const lookup = circularSlotGeometryLookup(slot?.id);
    const resolved = circularTrackSlotEffectiveEnabled(slot) ? findTrackSlotGeometry(lookup) : null;
    if (!resolved) {
      const follows = field === 'width' || field === 'radius' ? overlayFollowsNote(slot) : '';
      if (follows) return follows;
      if (field === 'radius') return t('Auto');
      if (field === 'inner_gap_px' || field === 'outer_gap_px') return formatPxAuto(AUTO_SLOT_SIZES.gapPx, { estimate: true });
      if (field !== 'width') return '';
      const widthPx = autoWidthPx(String(slot?.renderer || '').trim(), getPreviewLengthParam(drawing, estimateRecordLengths()), drawing);
      return widthPx === null ? '' : formatCircularMeasureAuto('width', widthPx, { estimate: true });
    }
    if (field === 'width') return formatCircularMeasureAuto('width', resolved.widthPx);
    if (field === 'radius') {
      // `r` pins a ticks row's anchor, not the band centre the payload holds (GX-18).
      const tickAnchor = slot?.renderer === 'ticks'
        ? tickAnchorRadiusFactor(resolved, findTrackSlotGeometryRecord(lookup)?.axisRadiusPx, slot.params?.tick_label_layout)
        : null;
      return tickAnchor === null
        ? formatCircularMeasureAuto('radius', resolved.radiusFactor)
        : formatCircularMeasureAuto('radius', tickAnchor, { awayFromAxis: true });
    }
    if (field === 'inner_gap_px' || field === 'outer_gap_px') {
      return formatPxAuto(field === 'inner_gap_px' ? resolved.innerGapPx : resolved.outerGapPx);
    }
    return '';
  };

  // The automatic value an empty field shows; none while it holds a value.
  /** @param {CircularTrackSlot | null | undefined} slot @param {number} slotIndex @param {string} field */
  const circularTrackSlotGeometryAutoText = (slot, slotIndex, field) => (
    shownCircularDrawing() === null || isManualSlotValue(circularSlotManualValue(slot, field))
      ? ''
      : circularTrackSlotGeometryValueText(slot, slotIndex, field)
  );

  /** @param {CircularTrackSlot | null | undefined} slot @param {string} field */
  const circularTrackSlotGeometryUnitSuffix = (slot, field) => {
    const text = String(circularSlotManualValue(slot, field) ?? '').trim();
    if (!text) return '';
    if (!['inner_gap_px', 'outer_gap_px'].includes(field)) return '';
    return /px$/i.test(text) ? '' : 'px';
  };

  /** @param {CircularTrackSlot | null | undefined} slot @param {string} field */
  const circularTrackSlotGeometryHasManual = (slot, field) => (
    isManualSlotValue(circularSlotManualValue(slot, field))
  );

  // What the preset draws where, in words; the radius ratios stay
  // with the slot fields' Auto values.
  const circularTrackPresetSummary = () => {
    const drawing = shownCircularDrawing();
    if (drawing === null) return { label: '', detail: '' };
    const preset = normalizeCircularTrackPreset(drawing.form.track_type);
    const lane = laneDirectionForPreset(preset);
    const nt = normalizeNt(drawing.adv.nt);
    const sides = ownEntry(AUTO_SLOT_SIZES.presetNumericRowSides, preset);
    /** @type {string[]} */
    const inside = [];
    /** @type {string[]} */
    const outside = [];
    /** @param {string} name @param {string} rowId */
    const place = (name, rowId) => {
      const side = ownEntry(sides, rowId);
      if (side === 'inside') inside.push(name);
      else if (side === 'outside') outside.push(name);
    };
    if (Boolean(drawing.form.show_depth)) place(tm(RENDERER_LABELS.depth), 'depth');
    if (!Boolean(drawing.form.suppress_gc)) place(t('{nt} content', { nt }), 'gc_content');
    if (!Boolean(drawing.form.suppress_skew)) place(t('{nt} skew', { nt }), 'gc_skew');
    return {
      label: formatPresetName(preset),
      detail: [laneDirectionLabel(lane), inside.length ? t('{tracks} inside', { tracks: listText(inside) }) : '', outside.length ? t('{tracks} outside', { tracks: listText(outside) }) : '']
        .filter(Boolean).join(' · ')
    };
  };

  /** @param {CircularTrackSlot | null | undefined} slot */
  const circularTrackSlotUsesPresetGeometry = (slot) => {
    if (!slot || typeof slot !== 'object') return false;
    if (!SUPPORTED_RENDERERS.includes(slot.renderer)) return false;
    if (!slotHasManualGeometry(slot)) return true;
    if (normalizeOptionalPlacement(slot.side) === null) return true;
    if (slot.renderer === 'features' && normalizeOptionalText(slot.params?.lane_direction) === null) return true;
    if (slot.renderer === 'ticks') {
      return (
        normalizeOptionalText(slot.params?.tick_label_layout) === null
      );
    }
    return false;
  };

  return {
    circularTrackRenderers: UI_RENDERERS,
    circularTrackSlotEditorKey,
    circularTrackSlotOptionsOpen,
    setCircularTrackSlotOptionsOpen,
    circularTrackSlotOptionsSummary,
    circularDrawingDinucleotide,
    circularTrackRendererLabel,
    // The four entries below take the drawing their caller holds.
    resetSlotsToPreset,
    normalizeCircularTrackSlots: refreshSlots,
    syncCircularConservationSlots: syncConservationSlots,
    changeCircularDepthSources,
    removeCircularDepthSeriesRows,
    circularDepthSourceLoss,
    circularConservationRowsLeaving,
    rekeyCircularConservationRows,
    ...featureSlotEdits(trackLayoutWithVisibility(changeTrackLayout, changeTrackVisibility), {
      resetCircularTrackSlotsFromSimpleControls,
      resetCircularTrackSlotsToPreset,
      setCircularTrackSlotsEnabled,
      addCircularTrackSlot,
      duplicateCircularTrackSlot,
      removeCircularTrackSlot,
      setCircularTrackSlotEnabled,
      moveCircularTrackSlot,
      moveCircularTrackSlotOutside,
      moveCircularTrackSlotInside,
      moveCircularTrackSlotToAxis,
      updateCircularTrackSlotRenderer,
      updateCircularTrackSlotPlacement,
      updateCircularTrackFeatureLane
    }),
    circularTrackRowGroupEvent,
    setCircularTrackSlotNt,
    updateCircularTrackSlotMeasure,
    updateCircularTrackSlotGap,
    setCircularAnnotationMarkSelected,
    setCircularAnnotationCoverAnchor,
    setCircularOverlayAnnotationParam,
    setCircularTrackSlotSkewColor,
    ...placingRowSetters(circularTrackRowEdited, { clearCircularTrackSlotSkewColor }),
    setCircularAnnotationLaneGap: (/** @type {CircularTrackSlot | null | undefined} */ slot, /** @type {unknown} */ value) => setCircularAnnotationNumber(slot, 'lane_gap_px', value, 3),
    setCircularAnnotationPadding: (/** @type {CircularTrackSlot | null | undefined} */ slot, /** @type {unknown} */ value) => setCircularAnnotationNumber(slot, 'padding_px', value, 2),
    setCircularGcSuppressed,
    setCircularSkewSuppressed,
    projectCircularSkewHidden,
    setCircularDinucleotide,
    canAddCircularTrackRenderer,
    circularTrackAddBlockReason,
    canDuplicateCircularTrackSlot,
    circularTrackSlotEffectiveEnabled,
    circularTrackSlotHiddenBySuppress,
    circularTrackSlotSuppressMessage,
    circularTrackSlotMoveAvailability,
    canMoveCircularTrackSlot,
    canMoveCircularTrackSlotOutside,
    canMoveCircularTrackSlotInside,
    canMoveCircularTrackSlotToAxis,
    circularTrackSlotIssue,
    circularTrackGlobalIssues,
    circularAnnotationAnchorOptions,
    circularAnnotationAnchorIsKnown,
    circularAnnotationMarkSelected,
    circularAnnotationLaneGapValue: (/** @type {CircularTrackSlot | null | undefined} */ slot) => circularAnnotationNumberValue(slot, 'lane_gap_px', 3),
    circularAnnotationPaddingValue: (/** @type {CircularTrackSlot | null | undefined} */ slot) => circularAnnotationNumberValue(slot, 'padding_px', 2),
    circularAnnotationCoverAnchor,
    supportsCircularTrackSlotPlacement,
    isManagedCircularConservationSlot,
    circularTrackSlots,
    circularTrackStackEntries,
    circularTrackSlotCliSpec,
    circularTrackSlotDisplayLabel,
    circularTrackSlotDisplayMeta,
    circularTrackSlotLegendLabelPlaceholder,
    circularTrackSlotColor,
    circularTrackSlotHasSkewColorOverride,
    circularTrackSlotSkewColorValue,
    circularTrackSlotGeometryAutoText,
    circularTrackSlotGeometryValueText,
    circularTrackSlotGeometryHasManual,
    circularTrackSlotGeometryUnitSuffix,
    circularTrackPresetSummary,
    circularTrackSlotUsesPresetGeometry
  };
};
