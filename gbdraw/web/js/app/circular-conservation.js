// @ts-check
// The comparison rings of a Circular drawing (similarity rings, kept as
// `circularConservation`): their source files, the series each file draws,
// Show Comparison Rings (`enabled`, a stored setting that follows the ring
// files as Show Depth follows the Depth files), the managed stack rows that
// follow them, and the ring controls of the Circular panel. The composition root passes the state,
// the shown-drawing admission, the stack editor's ring-row functions, the
// LOSAT cache-info write, and History's undoable step as ports.
import {
  bindDrawingInputFileList, bindDrawingInputFileTree, ringGenomeFileLists, setConservationBlastsSource
} from '../services/drawing/inputs.js';
import { readComparisonSequence } from '../services/record-discovery.js';
import { showChosenFileRefusal, showReadRefusal } from '../services/file-content-cache.js';
import {
  applyComparisonSequenceRecordLabel,
  circularRingSources,
  conservationSourceDescriptors,
  conservationSourcesOfSeries,
  defaultConservationSeriesLabel,
  NO_RING_KEY_CHANGES,
  ringGenomePlaces,
  ringKeyChangesOf,
  moveConservationSeriesEntry,
  normalizeFileList,
  orderSeriesByRingRows,
  orderedConservationSources,
  parseConservationLabelText,
  readRingColorScheme,
  reassignDrawnRingColors,
  reassignRingColorsOnReorder,
  seriesEntriesOfUnclaimedSources,
  reconcileConservationSeries,
  effectiveRingColor,
  ringOwnColor,
  ringSwatchColor,
  seriesNamingSources,
  thenRingKeyChanges,
  withoutConservationSeries
} from '../services/conservation-series.js';
import { normalizeOptionalHexColor } from '../utils/color-utils.js';
import { shownAfterSourceChange } from '../services/depth-track-state.js';
import { restoreTrackLayout, saveTrackLayout } from './feature-editor/placement-actions.js';
import { SETTINGS_SLICE } from '../services/drawing/settings.js';
import { cloneJsonData } from '../services/json-clone.js';
import { msg, t } from '../utils/i18n.js';
import { askTrackSourceRemoval } from './track-slot-edits.js';
import { ringRowsSwapCrossesAxis } from './circular-track-slots.js';
import { searchedRingSources } from '../services/circular-conservation-keys.js';
import { oneCircleRefusalText, oneCircleShowRefusalText } from '../services/one-circle-layout.js';
import { toRaw } from '../utils/vue-raw.js';
/** @import { SavedTrackLayout } from './feature-editor/placement-actions.js' */
/** @import { DiagramMode, DrawingState, SessionBusy, WebState } from '../state.js' */
/** @import { AskingStackPorts, SwitchedTrackRow } from './track-slot-edits.js' */
/** @import { ConservationSlotEntry } from './circular-track-slots.js' */
/** @import { FileLike } from '../services/session-resource-backing.js' */
/** @import { InputFileRef } from '../services/history-files.js' */
/** @import { HistoryIntent, HistoryIntentChange } from '../services/history.js' */
/**
 * @import {
 *   ConservationFile, ConservationSeriesEntry, ConservationSourceDescriptor, ConservationSourcePlace, RawConservationSeriesEntry,
 *   RingKeyChanges
 * }
 *   from '../services/conservation-series.js'
 */
/** @import { EditLosatRows } from '../services/losat-cache.js' */
/** @import { SearchedRingAdoption } from '../services/circular-conservation-keys.js' */
/** @import { DepthSourceChange } from '../services/depth-track-state.js' */

const { computed } = window.Vue;

/**
 * A mode panel's mutating handler: the session's busy answer, nothing when the
 * shown drawing is of another mode, else `action` on the shown drawing. With
 * `'not-during-run'` the busy answer also refuses while a run processes.
 * @typedef {<T>(drawingMode: DiagramMode, action: (drawing: DrawingState) => T, operation?: 'not-during-run') => T | SessionBusy | undefined} ShownAction
 */
/**
 * The admission of the ring controls that change the rings a running Generate searched and then adopts (the source
 * radio, Add comparison sequence, a ring row's files, Move series, Remove series, Re-assign colors): their controls are
 * disabled while a run processes (`sessionOperationAvailability('not-during-run')`, the predicate their `:disabled`
 * reads), and their handlers refuse with its busy answer, so a call that reaches one changes nothing (OV-2317).
 */
const DURING_RUN_REFUSED = /** @type {const} */ ('not-during-run');
/** @typedef {(drawingMode: DiagramMode) => DrawingState | null} ShownDrawingOfMode The shown drawing when it is of that mode. */
/** @typedef {(drawing: DrawingState) => void} DrawingRingStep A ring transition of one drawing. */
/** @typedef {string} RingRowKey A ring row's key in the ring list, which stays the ring's (`carryRingRowKeys`). */
/**
 * The series a change of the comparison sources leaves and how it moves the rings' keys (`RingKeyChanges`).
 * @typedef {{ series: readonly RawConservationSeriesEntry[], keyChanges: RingKeyChanges }} RingSeriesChange
 */
/**
 * The ask before a change of the comparison sources takes out managed ring rows other rows reach.
 * @typedef {(
 *   drawing: DrawingState, sourceFiles: readonly ConservationSourcePlace<ConservationFile>[],
 *   change: RingSeriesChange, label: string,
 *   apply: (turnOffReaching: () => void) => unknown
 * ) => unknown} AskRingSourceRemoval
 */
/**
 * The ring source files of a drawing, set by a change of the kind `change` names: the BLAST tables of uploaded
 * rings, else each ring's genome files (`circularRingSources`); `keyChanges` are the key changes the transition made
 * before it (`reconcileCircularConservation`).
 * @typedef {(drawing: DrawingState, nextFiles: readonly (InputFileRef | null | readonly InputFileRef[])[],
 *   change: DepthSourceChange, keyChanges?: RingKeyChanges) => void} SetRingSourceFiles
 */
/**
 * A ring transition of one drawing that ends in the rings' reconcile, with the key changes it made before it.
 * @typedef {(drawing: DrawingState, keyChanges?: RingKeyChanges) => void} ReconcileRings
 */
/**
 * The LOSAT rings' genome files set to `lists`, one list per place, each ring kept at its place (Add Seq adds a place
 * after the others, a ring row's file edit changes the files at one).
 * @typedef {(drawing: DrawingState, lists: readonly (readonly InputFileRef[])[], change: DepthSourceChange) => void} SetRingGenomeLists
 */
/**
 * What a Generate's adoption of its ring result may write in a drawing (`adoptCircularRingResult`): the ring settings
 * and series, the custom stack's rows (the managed ring rows it re-keys, adds and takes out) with the stack's Axis
 * index, and the ring files of the LOSAT-cache replay it binds, copied as one value.
 * @typedef {object} AdoptedRings
 * @property {unknown} conservation The drawing's `circularConservation`, copied.
 * @property {SavedTrackLayout} layout The custom stacks, saved by their owner (`saveTrackLayout`): ring rows and the Axis.
 * @property {InputFileRef[]} blasts
 * @property {'losat-cache' | null} blastsSource
 * @property {InputFileRef[][]} fastas
 * @property {InputFileRef[][]} sequenceSources
 */
/**
 * `AdoptedRings` in the shape History's intent patch compares (`buildIntentPatch`: into plain objects, each array as
 * one value): the series by place, each stack's rows by row id with their order as one value, and each ring file list
 * as one value. A change then names one ring's value, one row's value or one list, wherever the row stands.
 * @typedef {object} RingsView
 * @property {Record<string, unknown>} conservation The ring settings, without the series.
 * @property {Record<string, unknown>} series The series entries by place.
 * @property {Record<string, unknown>} files
 * @property {Record<string, unknown>} form
 * @property {Record<string, { enabled: unknown, axis: unknown, order: string[], rows: Record<string, unknown> }>} stacks
 */
/**
 * One side of a Generate's adoption of its ring result: the values it changed in a drawing's rings (`RingsView`), and
 * whether they are put back as they were before it (`undo`) or as it left them (`redo`).
 * @typedef {{ changes: readonly HistoryIntentChange[], direction: 'undo' | 'redo' }} AdoptedRingsSide
 */
/**
 * The answer of a Generate's adoption of its ring result: the values it changed, as they were right before and right
 * after it wrote (`installAdoptedRings` puts one side back). The Generate's History step holds them, so its Undo and
 * Redo give the series, the rows and the ring files back together and leave every other value as it is: an edit made
 * while the run searched, even one whose own step closes after the Generate's (a label typed across the commit,
 * D-38), stays the user's (OV-2445).
 * @typedef {object} AdoptedRingsChange
 * @property {AdoptedRingsSide} before
 * @property {AdoptedRingsSide} after
 */

/** @param {AdoptedRings} rings @returns {RingsView} */
const ringsView = (rings) => {
  const { series, ...conservation } = /** @type {{ series: unknown[] }} */ (rings.conservation);
  return {
    conservation,
    series: { ...series },
    files: { blasts: rings.blasts, blastsSource: rings.blastsSource, fastas: rings.fastas, sequenceSources: rings.sequenceSources },
    form: rings.layout.form,
    stacks: Object.fromEntries(rings.layout.stacks.map(({ mode, enabled, axis, rows }) => {
      const contents = rows.map(([, content]) => /** @type {Record<string, unknown>} */ (content));
      return [mode, { enabled, axis, order: contents.map((content) => String(content.id)),
        rows: Object.fromEntries(contents.map((content) => [String(content.id), content])) }];
    }))
  };
};
/**
 * The rings a `RingsView` holds, on the stacks of `current`: a row keeps its live object where it has one (History's
 * restore of an earlier step may have replaced them); a row id whose row a later edit took out is passed over.
 * @param {RingsView} view A copy (`applyIntentPatch`), so no checkpoint shares an object with the draft.
 * @param {AdoptedRings} current @returns {AdoptedRings}
 */
const ringsOfView = (view, current) => ({
  // A place is an index key, and an object lists index keys in ascending order.
  conservation: { ...view.conservation, series: Object.values(view.series) },
  blasts: /** @type {InputFileRef[]} */ (view.files.blasts),
  blastsSource: /** @type {'losat-cache' | null} */ (view.files.blastsSource),
  fastas: /** @type {InputFileRef[][]} */ (view.files.fastas),
  sequenceSources: /** @type {InputFileRef[][]} */ (view.files.sequenceSources),
  layout: {
    form: view.form,
    stacks: current.layout.stacks.map((stack) => {
      const { enabled, axis, order, rows } = view.stacks[stack.mode];
      const live = new Map(stack.rows.map(([slot, content]) => [String(/** @type {Record<string, unknown>} */ (content).id), slot]));
      return { ...stack, enabled, axis, rows: order.filter((id) => id in rows)
        .map((id) => /** @type {[Record<string, unknown>, unknown]} */ ([live.get(id) ?? {}, rows[id]])) };
    })
  }
});

/** @param {DrawingState} drawing */
const isCircularConservationUploadSource = (drawing) => (
  String(drawing.circularConservation.source || '').trim().toLowerCase() === 'upload'
);
/** @param {DrawingState} drawing */
const isDerivedCircularConservationReplay = (drawing) => (
  !isCircularConservationUploadSource(drawing) &&
  drawing.files.c_conservation_blasts_source === 'losat-cache' &&
  normalizeFileList(drawing.files.c_conservation_blasts).length > 0
);
/**
 * The comparison genome files of each ring row, in series order, at the
 * places Generate matches the rows to (`ringGenomePlaces`). A row lists them
 * and its file controls change them (`setRingRowFiles`).
 * @param {DrawingState} drawing
 * @returns {InputFileRef[][]}
 */
const ringRowFiles = (drawing) => {
  const { lists, places } = ringGenomePlaces(drawing);
  return places.map((place) => (place === null ? [] : [...(lists[place] || [])]));
};
/**
 * The ring list's row keys of a drawing (OV-4032): the row key of each ring key (`sourceKey`) a ring of the drawing has
 * held (`rows`), and the ring key that holds each row key now (`holders`).
 * @typedef {{ rows: Map<string, RingRowKey>, holders: Map<RingRowKey, string> }} RingRowKeys
 */
/**
 * The rings' reconcile, the one move of the rings to their new keys (`RingKeyChanges`), carries each ring's row key to
 * its new key, as it moves the ring's managed stack row (`carryRingRowKeys`). A ring no reconcile has named yet (a new
 * ring, a ring of a Duplicate's copy or of a Load) is listed by its ring key (`ringRowKey`) and keeps that row key. A
 * ring's earlier keys keep naming its row, so a History restore of them (it calls no reconcile) shows the ring's row
 * again, unless another ring has taken the key since: after a Remove of the first of two copies of one file, the
 * restored first copy shows the second copy's row (OV-4039; telling them apart needs an id of the ring itself). The keys
 * live as long as their drawing (R15).
 * @type {WeakMap<DrawingState, RingRowKeys>}
 */
const ringRowKeysOfDrawing = new WeakMap();
let nextRingRowKey = 1;
/**
 * The row key a ring key names (`RingRowKeys`): the one stored, else, for a ring no reconcile has named yet, one made
 * of the ring key.
 * @param {Map<string, RingRowKey>} rows @param {string} key
 * @returns {RingRowKey}
 */
const ringRowKey = (rows, key) => rows.get(key) ?? `ring-key:${key}`;
/**
 * Carries the drawing's ring row keys through a change of the rings' keys; the series is the one the change left.
 * A ring keeps the row key its key held before the change (`keyChanges`) or, when its key did not move, the row key its
 * key holds (`ringRowKey`; a row key no ring holds yet is its own); a row key another ring took since (a key a ring
 * left and a new ring takes) is not reused.
 * @param {DrawingState} drawing @param {RingKeyChanges} keyChanges
 */
const carryRingRowKeys = (drawing, keyChanges) => {
  const { rows, holders } = ringRowKeysOfDrawing.get(toRaw(drawing)) ?? { rows: new Map(), holders: new Map() };
  /** @type {Map<string, RingRowKey>} */
  const moved = new Map();
  keyChanges.forEach((key, previous) => {
    if (key) moved.set(key, ringRowKey(rows, previous));
  });
  /** @type {Set<RingRowKey>} */
  const taken = new Set();
  drawing.circularConservation.series.forEach((/** @type {RawConservationSeriesEntry} */ entry) => {
    const key = String(entry.sourceKey || '');
    const held = keyChanges.has(key) ? undefined : ringRowKey(rows, key);
    const kept = moved.get(key) ?? (held !== undefined && (holders.get(held) ?? key) === key ? held : undefined);
    let rowKey = kept;
    if (rowKey === undefined || taken.has(rowKey)) {
      rowKey = `ring-row-${nextRingRowKey}`;
      nextRingRowKey += 1;
    }
    taken.add(rowKey);
    rows.set(key, rowKey);
    holders.set(rowKey, key);
  });
  ringRowKeysOfDrawing.set(toRaw(drawing), { rows, holders });
};
/**
 * Each ring row's key in the ring list, in series order (`carryRingRowKeys`, `ringRowKey`). Two rows of one key (two
 * entries of one ring key) count their occurrence.
 * @param {DrawingState} drawing
 * @returns {RingRowKey[]}
 */
const ringRowKeys = (drawing) => {
  const known = ringRowKeysOfDrawing.get(toRaw(drawing))?.rows ?? new Map();
  /** @type {Set<RingRowKey>} */
  const shown = new Set();
  return drawing.circularConservation.series.map((/** @type {RawConservationSeriesEntry} */ entry) => {
    const key = String(entry.sourceKey || '');
    const rowKey = ringRowKey(known, key);
    let unique = rowKey;
    for (let count = 1; shown.has(unique); count += 1) unique = `${rowKey}#${count}`;
    shown.add(unique);
    return unique;
  });
};
/**
 * The source index a series entry names (its place among the sources), else its place in the series.
 * @param {RawConservationSeriesEntry | null | undefined} entry @param {number} index
 */
const seriesSourceIndex = (entry, index) => (Number.isInteger(Number(entry?.sourceIndex)) ? Number(entry?.sourceIndex) : index);
/** @param {DrawingState} drawing */
const hasRingSourceFiles = (drawing) => conservationSourceDescriptors(circularRingSources(drawing)).length > 0;
/** A ring file added as a new series (Add Seq, an upload). @type {DepthSourceChange} */
const RING_FILE_ADDED = Object.freeze({ setsFile: true, series: 'added' });
/** A series removed with its ring file. @type {DepthSourceChange} */
const RING_FILE_REMOVED = Object.freeze({ setsFile: false, series: 'removed' });
/** A change of the ring source or of its files that adds or removes no series. @type {DepthSourceChange} */
const RING_SOURCE_CHANGED = Object.freeze({ setsFile: false, series: 'same' });
/** A ring file replaced in its place, or added to a ring's genome. @type {DepthSourceChange} */
const RING_FILE_REPLACED = Object.freeze({ setsFile: true, series: 'same' });
/**
 * Whether a ring row's file control may remove one of its `count` files: a
 * LOSAT ring keeps its last (Remove series removes the ring).
 * @param {DrawingState} drawing @param {number} count
 */
const canRemoveRingRowFile = (drawing, count) => (isCircularConservationUploadSource(drawing) ? count > 0 : count > 1);

/**
 * A change of the ring source files (`write` binds them) and the setting that
 * follows it: Show Comparison Rings turns on with the first ring file or a
 * ring file added or set in the shown drawing, and off with the last, by the
 * rule of Show Depth (`shownAfterSourceChange`, OV-2818); the caller then
 * reconciles the rings.
 * @param {WebState} state @param {DrawingState} drawing @param {DepthSourceChange} change @param {() => void} write
 */
const changeRingSourceFiles = (state, drawing, change, write) => {
  const wasSourced = hasRingSourceFiles(drawing);
  write();
  const shown = shownAfterSourceChange({
    wasSourced,
    isSourced: hasRingSourceFiles(drawing),
    inShownDrawing: drawing.id === state.activeDrawing().id,
    change
  });
  if (shown !== null) drawing.circularConservation.enabled = shown;
};

/**
 * The draft's ring that each searched ring is: the one whose genome files are the same files (by file id), the one at
 * the searched ring's place first, each draft ring taken once; none for a ring whose files changed since the search.
 * Files, not keys or places: a key names files by name, size and date, and a series moved while the search ran puts
 * a ring at another place in the list.
 * @param {SearchedRingAdoption['searched']} searched
 * @param {SearchedRingAdoption['searched']} draftRings The draft's rings before the adoption, as a search reads them.
 * @returns {(SearchedRingAdoption['searched'][number] | null)[]}
 */
const draftRingsOfSearched = (searched, draftRings) => {
  /** @param {{ files: readonly InputFileRef[] }} ring */
  const filesOf = (ring) => JSON.stringify(ring.files.map((file) => file.fileId));
  const taken = new Set();
  return searched.map((ring) => {
    const same = draftRings.filter((draft) => !taken.has(draft) && filesOf(draft) === filesOf(ring));
    const draft = same.find((candidate) => candidate.placeIndex === ring.placeIndex) ?? same[0] ?? null;
    if (draft) taken.add(draft);
    return draft;
  });
};
/**
 * After a Generate's adoption of its LOSAT result, Generate's own rings (`ringAdoption`, OV-3195): adopted ring k is the
 * ring it searched at k. It takes the label, genetic code, own colour or none and scheme index (PD-OI-110, which the
 * request does not carry: it holds the colour each ring drew) of the draft's ring with the same genome files
 * (`draftRingsOfSearched`), so a value edited while the search ran stays (OV-3957, D-28), and that ring's stack row
 * moves to adopted ring k's key (a ring's genome files and, in a LOSAT-cache replay, its table sit at its place,
 * `ringGenomePlaces`). A searched ring whose files the draft no longer holds takes the values it was searched with;
 * the row of a draft ring that is no searched ring goes, so no row lands on another ring.
 * @param {DrawingState} drawing
 * @param {readonly ConservationSourceDescriptor[]} draftSources The draft's ring sources before the adoption.
 * @param {SearchedRingAdoption['searched']} searched
 * @param {SearchedRingAdoption['searched']} draftRings The draft's rings before the adoption as a search reads them
 *   (`searchedRingSources`).
 * @returns {RingKeyChanges}
 */
const adoptedRingKeyChanges = (drawing, draftSources, searched, draftRings) => {
  const drafts = draftRingsOfSearched(searched, draftRings);
  drawing.circularConservation.series.forEach((/** @type {RawConservationSeriesEntry} */ entry, /** @type {number} */ index) => {
    const ring = drafts[index] ?? searched[index];
    if (!ring) return;
    entry.losat_gencode = ring.losat_gencode;
    entry.color = ring.ownColor;
    entry.schemeIndex = ring.schemeIndex;
    entry.label = ring.label;
  });
  const { matched } = conservationSourcesOfSeries(circularRingSources(drawing), drawing.circularConservation);
  return new Map(draftSources.map((source) => {
    const index = drafts.findIndex((draft) => draft?.placeIndex === source.placeIndex);
    return /** @type {[string, string]} */ ([source.sourceKey, index >= 0 ? String(matched[index]?.sourceKey || '') : '']);
  }));
};
/**
 * A change of a drawing's ring files takes its LOSAT result rows away; its searches stay for its next Generate, and
 * other drawings' rows are theirs (OV-3196, D-221).
 * @param {EditLosatRows} editLosatRows @param {DrawingState} drawing
 */
const clearRingCacheInfo = (editLosatRows, drawing) => editLosatRows(drawing.id, () => []);

/**
 * A change of the ring sources (`write`) that keeps each ring at its place: each series entry takes the identity of
 * the source at the place the one matcher gave it before the change, and the change's key changes are each row's
 * key before (the matcher's, which the row carries) to that source's key. A LOSAT-cache replay's table sits at its
 * ring's place (`ringGenomePlaces`), so leaving the replay keeps each ring on its genome files.
 * @param {DrawingState} drawing @param {() => void} write
 * @returns {RingKeyChanges}
 */
const keepRingsAtPlaces = (drawing, write) => {
  const { matched: before } = conservationSourcesOfSeries(circularRingSources(drawing), drawing.circularConservation);
  write();
  const after = conservationSourceDescriptors(circularRingSources(drawing));
  const series = seriesNamingSources(drawing.circularConservation.series,
    before.map((source) => (source ? after.find((descriptor) => descriptor.placeIndex === source.placeIndex) : null)));
  drawing.circularConservation.series.splice(0, drawing.circularConservation.series.length, ...series);
  return ringKeyChangesOf(before, series);
};
/**
 * The series a change of the ring files leaves and how the change moves the rings' keys, from the key changes the
 * transition made before (`reconcileCircularConservation`).
 * @param {DrawingState} drawing @param {readonly ConservationSourcePlace<ConservationFile>[]} sourceFiles
 * @param {RawConservationSeriesEntry[]} [series] The series the change starts from: the drawing's, or without a removed row.
 * @param {RingKeyChanges} [earlier]
 * @returns {{ series: ConservationSeriesEntry[], keyChanges: RingKeyChanges }}
 */
const seriesOfRingFiles = (drawing, sourceFiles, series = drawing.circularConservation.series, earlier = NO_RING_KEY_CHANGES) => {
  const reconciled = reconcileConservationSeries({
    sourceFiles,
    previousSeries: series,
    legacyLabels: parseConservationLabelText(drawing.circularConservation.labels)
  });
  return { series: reconciled.series, keyChanges: thenRingKeyChanges(earlier, reconciled.keyChanges) };
};
/**
 * The series a LOSAT-cache replay's reconcile leaves, whose tables stay at their places: each entry names the table the
 * matcher gives it (`seriesNamingSources`), and each table no entry claims gains an entry, labelled by the stored label
 * list where an older Session named it there (`seriesEntriesOfUnclaimedSources`). The rings' keys move only as
 * `keyChanges` says.
 * @param {DrawingState} drawing @param {RingKeyChanges} keyChanges
 * @returns {RingSeriesChange}
 */
const seriesOfReplayTables = (drawing, keyChanges) => {
  const { series, labels } = drawing.circularConservation;
  const { matched, unclaimed } = conservationSourcesOfSeries(circularRingSources(drawing), drawing.circularConservation);
  const named = seriesNamingSources(series, matched);
  const gained = seriesEntriesOfUnclaimedSources(unclaimed, parseConservationLabelText(labels), series.length, named);
  return { series: [...named, ...gained], keyChanges };
};

/**
 * @typedef {object} CircularConservationSourcesPorts
 * @property {WebState} state
 * @property {EditLosatRows} editLosatRows
 * @property {DrawingRingStep} syncCircularConservationSlots The stack editor's managed ring rows follow the series.
 * @property {(drawing: DrawingState, keyChanges: RingKeyChanges) => void} rekeyCircularConservationRows
 *   The stack editor's managed ring rows move to their rings' new keys.
 * @property {(drawing: DrawingState, entries: readonly ConservationSlotEntry[], keyChanges: RingKeyChanges) => Set<string>}
 *   circularConservationRowsLeaving The slot ids of the managed ring rows a change of the sources takes out of the stack.
 * @property {(slotsKey: 'circular_track_slots') => AskingStackPorts<SwitchedTrackRow>} askingStackPorts
 * @property {(before: unknown, after: unknown) => HistoryIntentChange[]} buildIntentPatch History's patch of the changes
 *   from `before` to `after`, with which a Generate's ring adoption records what it changed.
 * @property {(source: HistoryIntent, changes: readonly HistoryIntentChange[], direction: 'undo' | 'redo') => HistoryIntent}
 *   applyIntentPatch History's application of such a patch, with which `installAdoptedRings` puts one side back.
 */

/**
 * The rings' source transitions and their reconcile, for each drawing. Each transition keeps the rings' identity
 * invariant (`seriesNamingSources`): each series entry names one source of the drawing's ring sources by its key, file
 * name and place, and each managed stack row carries the key the one matcher gives its entry.
 * @param {CircularConservationSourcesPorts} ports
 */
export const createCircularConservationSources = ({
  state, editLosatRows, syncCircularConservationSlots, rekeyCircularConservationRows, circularConservationRowsLeaving,
  askingStackPorts, buildIntentPatch, applyIntentPatch
}) => {
  /** @param {DrawingState} drawing */
  const clearDerivedCircularConservationBlasts = (drawing) => {
    if (drawing.files.c_conservation_blasts_source !== 'losat-cache') return;
    bindDrawingInputFileList(state.inputFiles, drawing.slices.inputs, 'c_conservation_blasts', []);
    setConservationBlastsSource(drawing.slices.inputs, null);
  };
  /** @type {SetRingGenomeLists} */
  const setRingGenomeLists = (drawing, lists, change) => {
    const keyChanges = keepRingsAtPlaces(drawing, () => changeRingSourceFiles(state, drawing, change, () => {
      clearDerivedCircularConservationBlasts(drawing);
      bindDrawingInputFileTree(state.inputFiles, drawing.slices.inputs, 'c_conservation_fastas', lists);
    }));
    clearRingCacheInfo(editLosatRows, drawing);
    reconcileCircularConservation(drawing, keyChanges);
  };
  /** @type {SetRingSourceFiles} */
  const setCircularConservationSourceFiles = (drawing, nextFiles, change, keyChanges = NO_RING_KEY_CHANGES) => {
    changeRingSourceFiles(state, drawing, change, () => {
      if (isCircularConservationUploadSource(drawing)) {
        bindDrawingInputFileList(state.inputFiles, drawing.slices.inputs, 'c_conservation_blasts',
          /** @type {readonly (InputFileRef | null)[]} */ (nextFiles));
        setConservationBlastsSource(drawing.slices.inputs, null);
      } else {
        clearDerivedCircularConservationBlasts(drawing);
        bindDrawingInputFileTree(state.inputFiles, drawing.slices.inputs, 'c_conservation_fastas', nextFiles);
      }
    });
    clearRingCacheInfo(editLosatRows, drawing);
    reconcileCircularConservation(drawing, keyChanges);
  };
  /**
   * A Circular drawing's similarity-ring BLAST files, the files kept in their
   * places: the uploaded rings through their source edit, the rows of a LOSAT
   * cache replay in place, each followed by the rings' reconcile.
   * @param {DrawingState} drawing @param {readonly (InputFileRef | null)[]} nextFiles
   */
  const replaceCircularConservationBlasts = (drawing, nextFiles) => {
    const uploaded = isCircularConservationUploadSource(drawing);
    const keyChanges = keepRingsAtPlaces(drawing, () => changeRingSourceFiles(state, drawing, RING_FILE_REPLACED, () => {
      bindDrawingInputFileList(state.inputFiles, drawing.slices.inputs, 'c_conservation_blasts', nextFiles);
      if (uploaded) setConservationBlastsSource(drawing.slices.inputs, null);
    }));
    if (uploaded) clearRingCacheInfo(editLosatRows, drawing);
    reconcileCircularConservation(drawing, keyChanges);
  };
  /**
   * A change of the comparison sources asks when a managed ring row another row
   * reaches leaves with its source (`askTrackSourceRemoval`).
   * @param {DrawingState} drawing @param {readonly ConservationSourcePlace<ConservationFile>[]} sourceFiles The ring files it leaves.
   * @param {RingSeriesChange} change The series it leaves and how it moves the rings' keys. @param {string} label
   * @param {(turnOffReaching: () => void) => unknown} apply
   */
  const askRingSourceRemoval = (drawing, sourceFiles, { series, keyChanges }, label, apply) => askTrackSourceRemoval(askingStackPorts('circular_track_slots'), {
    kind: 'comparison',
    loss: {
      leaving: circularConservationRowsLeaving(
        drawing, orderedConservationSources(sourceFiles, { ...drawing.circularConservation, series: [...series] }), keyChanges
      ),
      stayingOn: new Set(),
      emptySeries: () => []
    },
    sources: () => [drawing.files.c_conservation_blasts, drawing.files.c_conservation_fastas, ...drawing.circularConservation.series],
    label,
    apply
  });
  // The comparison rings of a Circular drawing follow their source files: the
  // series and the managed stack rows. Each transition that changes the
  // source, its files, or the legacy series names calls it (R10): the ring
  // controls, a Generate that adopts a LOSAT result, Reset Settings, and
  // Session Load (`afterImport`). It leaves Show Comparison Rings as it is: a
  // change of the files sets it first (`changeRingSourceFiles`). A History
  // restore and the Load rollback install what they captured.
  // The managed ring rows and the ring list's row keys move to their rings'
  // new keys here, once per transition (`rekeyCircularConservationRows`,
  // `carryRingRowKeys`): `keyChanges` are those the
  // transition made before (a removed ring's row, a ring row's file edit),
  // followed by those of the series the one matcher leaves.
  // It ends each transition with the rings' identity invariant
  // (`seriesNamingSources`). A LOSAT-cache replay keeps its series (its tables
  // stand for the rings Generate searched): each entry takes the identity of
  // the table the matcher gives it, so after a Generate's adoption an entry
  // names its table as its row does, and the rows move only by `keyChanges`.
  /**
   * @param {DrawingState} drawing
   * @returns {AdoptedRings}
   */
  const captureAdoptedRings = (drawing) => ({
    conservation: cloneJsonData(drawing.circularConservation),
    layout: saveTrackLayout(drawing),
    blasts: [...drawing.files.c_conservation_blasts],
    blastsSource: drawing.files.c_conservation_blasts_source === 'losat-cache' ? 'losat-cache' : null,
    fastas: drawing.files.c_conservation_fastas.map((list) => [...list]),
    sequenceSources: drawing.files.c_conservation_sequence_sources.map((list) => [...list])
  });
  /**
   * Puts back one side of an adoption's answer (`AdoptedRingsChange`): the values it changed, as they were on that side,
   * into the rings as they are now (a History restore calls no reconcile, R11).
   * @param {DrawingState} drawing @param {AdoptedRingsSide} side
   */
  const installAdoptedRings = (drawing, { changes, direction }) => {
    const current = captureAdoptedRings(drawing);
    const rings = ringsOfView(/** @type {RingsView} */ (applyIntentPatch(ringsView(current), changes, direction)), current);
    const inputs = drawing.slices.inputs;
    bindDrawingInputFileList(state.inputFiles, inputs, 'c_conservation_blasts', rings.blasts);
    setConservationBlastsSource(inputs, rings.blastsSource);
    bindDrawingInputFileTree(state.inputFiles, inputs, 'c_conservation_fastas', rings.fastas);
    bindDrawingInputFileTree(state.inputFiles, inputs, 'c_conservation_sequence_sources', rings.sequenceSources);
    SETTINGS_SLICE.install(drawing.slices.settings, { circularConservation: rings.conservation });
    restoreTrackLayout(drawing, rings.layout);
  };
  /** @type {ReconcileRings} */
  const reconcileCircularConservation = (drawing, keyChanges = NO_RING_KEY_CHANGES) => {
    const reconciled = isDerivedCircularConservationReplay(drawing)
      ? seriesOfReplayTables(drawing, keyChanges)
      : seriesOfRingFiles(drawing, circularRingSources(drawing), drawing.circularConservation.series, keyChanges);
    drawing.circularConservation.series.splice(0, drawing.circularConservation.series.length, ...reconciled.series);
    // The series owns the ring labels. The stored label list of an older Session named its rings past its series: both
    // reconciles gave each of them an entry, so the list is read, and a list left would name the next new ring (OV-3166,
    // OV-3200 in a replay).
    drawing.circularConservation.labels = '';
    rekeyCircularConservationRows(drawing, reconciled.keyChanges);
    carryRingRowKeys(drawing, reconciled.keyChanges);
    refreshCircularConservationSlots(drawing);
  };
  // Reset Settings: the kept comparison files keep a ring row each, with the
  // default settings, and Show Comparison Rings stays off as Reset left it, as
  // Show Depth does for kept Depth files (OV-2818); the LOSAT result the old
  // settings searched goes with those settings (OV-2758).
  /** @param {DrawingState} drawing */
  const rederiveCircularConservation = (drawing) => {
    reconcileCircularConservation(drawing, keepRingsAtPlaces(drawing, () => clearDerivedCircularConservationBlasts(drawing)));
  };
  /**
   * The one gate of the rings' adoption. Only a Generate that searched rings of this drawing (`ringAdoption` with
   * searched rings) asks `adopt` to install them (`adopt` says whether a LOSAT result did), then reconciles the rings
   * with Generate's own rings (`adoptedRingKeyChanges`): each takes its searched ring's stack row, and keeps the label,
   * colour and genetic code the draft holds for it, edits made while the search ran included (OV-3957). Any
   * other adoption (a Linear Generate, a Generate that searched no ring, a candidate of the committed request) leaves
   * the draft's rings unread and as they are, and answers none.
   * @param {DrawingState} drawing @param {(installRings: boolean) => boolean} adopt
   * @param {SearchedRingAdoption | null} ringAdoption
   * @returns {AdoptedRingsChange | null}
   */
  const adoptCircularRingResult = (drawing, adopt, ringAdoption) => {
    if (!ringAdoption || ringAdoption.searched.length === 0) {
      adopt(false);
      return null;
    }
    const before = captureAdoptedRings(drawing);
    const draftSources = conservationSourceDescriptors(circularRingSources(drawing));
    const draftRings = searchedRingSources(drawing);
    if (adopt(true)) reconcileCircularConservation(drawing, adoptedRingKeyChanges(drawing, draftSources, ringAdoption.searched, draftRings));
    const changes = buildIntentPatch(ringsView(before), ringsView(captureAdoptedRings(drawing)));
    return { before: { changes, direction: 'undo' }, after: { changes, direction: 'redo' } };
  };
  // Session Load (`afterImport`): a Session whose Show Comparison Rings is not
  // a setting (`ringSettingStored` false: before Session 51, the drawings
  // layout; their writers turned the rings on by the ring files) shows the
  // rings when it has ring files; a Session 51 keeps the setting it saved.
  /** @param {DrawingState} drawing @param {boolean} ringSettingStored */
  const reconcileLoadedCircularConservation = (drawing, ringSettingStored) => {
    if (!ringSettingStored) drawing.circularConservation.enabled = hasRingSourceFiles(drawing);
    // One ring order (OV-3852): a Session whose custom stack drew its rings in another order than its series lists them
    // keeps the order it drew; its series takes the rows' order before the rows follow the series.
    if (drawing.adv.circular_track_slots_enabled === true) {
      orderSeriesByRingRows(drawing.circularConservation.series, drawing.adv.circular_track_slots);
    }
    reconcileCircularConservation(drawing);
  };
  // A ring row's name or color, or a record label read for it, shows in its
  // managed stack row.
  /** @param {DrawingState} drawing */
  const refreshCircularConservationSlots = (drawing) => {
    if (drawing.adv.circular_track_slots_enabled === true) {
      syncCircularConservationSlots(drawing);
    }
  };
  return {
    setRingGenomeLists, setCircularConservationSourceFiles, replaceCircularConservationBlasts, adoptCircularRingResult,
    installAdoptedRings, askRingSourceRemoval, reconcileCircularConservation, rederiveCircularConservation, reconcileLoadedCircularConservation,
    refreshCircularConservationSlots
  };
};

/**
 * @typedef {object} CircularConservationSeriesPanelPorts
 * @property {WebState} state
 * @property {ShownAction} shownAction
 * @property {ShownDrawingOfMode} shownDrawingOfMode
 * @property {EditLosatRows} editLosatRows
 * @property {{ value: HTMLInputElement | null }} circularConservationFastaInput The Add Seq file input.
 * @property {DrawingRingStep} reconcileCircularConservation
 * @property {DrawingRingStep} refreshCircularConservationSlots
 * @property {AskRingSourceRemoval} askRingSourceRemoval
 */

/**
 * The ring series panel of the shown Circular drawing: the uploaded ring files, the series rows and their order, and
 * the ring controls' transitions. It returns the panel's members under the names the template uses.
 * @param {CircularConservationSeriesPanelPorts} ports
 */
export const createCircularConservationSeriesPanel = ({
  state, shownAction, shownDrawingOfMode, editLosatRows, circularConservationFastaInput,
  reconcileCircularConservation, refreshCircularConservationSlots, askRingSourceRemoval
}) => {
  /**
   * The shown Circular drawing's uploaded ring files; it asks first when a
   * managed ring row another row reaches leaves with its file.
   * @param {FileLike | FileLike[] | null | undefined} nextFiles
   */
  const setCircularConservationUploadFiles = (nextFiles) => shownAction('circular', (drawing) => {
    const sourceFiles = normalizeFileList(nextFiles);
    // On one circle the tables can be removed, not chosen (the uploader's choice is off there).
    if (sourceFiles.length > 0 && oneCircleRefusalText(drawing, 'conservation')) return oneCircleRefusalText(drawing, 'conservation');
    /** @param {() => void} [turnOffReaching] */
    const apply = (turnOffReaching) => {
      changeRingSourceFiles(state, drawing, sourceFiles.length > 0 ? RING_FILE_ADDED : RING_FILE_REMOVED, () => {
        bindDrawingInputFileList(state.inputFiles, drawing.slices.inputs, 'c_conservation_blasts', sourceFiles);
        setConservationBlastsSource(drawing.slices.inputs, null);
      });
      bindDrawingInputFileTree(state.inputFiles, drawing.slices.inputs, 'c_conservation_sequence_sources', []);
      clearRingCacheInfo(editLosatRows, drawing);
      reconcileCircularConservation(drawing);
      turnOffReaching?.();
    };
    return askRingSourceRemoval(drawing, sourceFiles, seriesOfRingFiles(drawing, sourceFiles), msg('Change uploaded file'), apply) ?? apply();
  });
  const circularConservationSeriesRows = computed(() => {
    const drawing = state.activeDrawing();
    const rowFiles = ringRowFiles(drawing);
    const keys = ringRowKeys(drawing);
    return (Array.isArray(drawing.circularConservation.series) ? drawing.circularConservation.series : []).map((/** @type {RawConservationSeriesEntry} */ entry, /** @type {number} */ index) => ({
      index,
      // The row's identity, its `v-for` key: a row keeps its fields (and their focus) while the ring is the same ring.
      key: keys[index],
      filename: String(entry?.fileName || `source_${Number(index) + 1}`).trim(),
      sourceLabel: isCircularConservationUploadSource(drawing)
        ? t('BLAST {n}', { n: Number(index) + 1 })
        : t('Comparison {n}', { n: Number(index) + 1 }),
      sourceIndex: seriesSourceIndex(entry, index),
      // The row's genome files (`ringRowFiles`): names, and whether a file may move or go.
      files: (rowFiles[index] || []).map((file) => String(file?.name || '')),
      canRemoveFile: canRemoveRingRowFile(drawing, (rowFiles[index] || []).length),
      defaultLabel: defaultConservationSeriesLabel(
        { name: entry?.fileName },
        Number.isInteger(Number(entry?.sourceIndex)) ? Number(entry.sourceIndex) : index
      ),
      // The colour the ring draws (`effectiveRingColor`; the configured colour under Same color), and whether it is
      // the ring's own (「方式の色に戻す」 shows on those rows only, D-03).
      color: ringSwatchColor(effectiveRingColor(entry, drawing.circularConservation.colorScheme), drawing),
      handSet: ringOwnColor(entry) !== null
    }));
  });
  /**
   * Whether the ring at `index` can swap places with its neighbour in `direction`: both in the list, and their stack rows
   * on one side of the Axis (`ringRowsSwapCrossesAxis`, the stack's own rule, D-24).
   * @param {DrawingState} drawing @param {number} index @param {number} direction
   */
  const canMoveSeriesOf = (drawing, index, direction) => {
    const { series } = drawing.circularConservation;
    const idx = Number(index);
    const target = idx + Math.sign(Number(direction));
    return (
      Array.isArray(series) &&
      Number.isInteger(idx) &&
      idx >= 0 &&
      idx < series.length &&
      target >= 0 &&
      target < series.length &&
      !ringRowsSwapCrossesAxis(drawing, String(series[idx].sourceKey || ''), String(series[target].sourceKey || ''))
    );
  };
  /** @param {number} index @param {number} direction */
  const canMoveCircularConservationSeries = (index, direction) => {
    const drawing = shownDrawingOfMode('circular');
    return drawing !== null && canMoveSeriesOf(drawing, index, direction);
  };
  /** @param {number} index @param {number} direction */
  const moveCircularConservationSeries = (index, direction) => shownAction('circular', (drawing) => {
    if (canMoveSeriesOf(drawing, index, direction) && moveConservationSeriesEntry(drawing.circularConservation.series, index, direction)) {
      refreshCircularConservationSlots(drawing);
      if (reassignRingColorsOnReorder(drawing)) refreshCircularConservationSlots(drawing);
    }
  }, DURING_RUN_REFUSED);
  // Ring colors (PD-OI-110): the scheme, the re-assignment on reorder, the one-time re-assignment, a ring's own
  // colour, and 「方式の色に戻す」 (D-03). Each is one History step of its control; the card applies on Generate.
  /** @param {unknown} scheme */
  const setCircularConservationColorScheme = (scheme) => shownAction('circular', (drawing) => {
    drawing.circularConservation.colorScheme = readRingColorScheme(scheme);
    refreshCircularConservationSlots(drawing);
  });
  /** @param {boolean} on */
  const setCircularConservationReassignOnReorder = (on) => shownAction('circular', (drawing) => {
    drawing.circularConservation.reassignOnReorder = on === true;
  });
  const reassignCircularConservationColors = () => shownAction('circular', (drawing) => {
    if (reassignDrawnRingColors(drawing)) refreshCircularConservationSlots(drawing);
  }, DURING_RUN_REFUSED);
  /** @param {number} index @param {unknown} value A colour picked for the ring: its own colour from now on. */
  const setCircularConservationRingColor = (index, value) => shownAction('circular', (drawing) => {
    const entry = drawing.circularConservation.series[Number(index)];
    const color = normalizeOptionalHexColor(value);
    if (!entry || !color) return;
    entry.color = color;
    refreshCircularConservationSlots(drawing);
  });
  /** @param {number} index */
  const useCircularConservationSchemeColor = (index) => shownAction('circular', (drawing) => {
    const entry = drawing.circularConservation.series[Number(index)];
    if (!entry || ringOwnColor(entry) === null) return;
    entry.color = null;
    refreshCircularConservationSlots(drawing);
  });
  const openCircularConservationComparisonFilePicker = () => {
    circularConservationFastaInput.value?.click();
  };
  // The ring controls' transitions: the source radio (it changes the ring
  // files the drawing uses, so Show Comparison Rings follows them), Show
  // Comparison Rings, and a ring row's name or color.
  /** @param {'losat' | 'upload'} source */
  const changeCircularConservationSource = (source) => shownAction('circular', (drawing) => {
    // Run LOSAT is off on one circle, which draws no ring; Upload BLAST TSV keeps the tables as they are.
    if (source === 'losat' && oneCircleRefusalText(drawing, 'conservation')) return oneCircleRefusalText(drawing, 'conservation');
    changeRingSourceFiles(state, drawing, RING_SOURCE_CHANGED, () => { drawing.circularConservation.source = source; });
    reconcileCircularConservation(drawing);
  }, DURING_RUN_REFUSED);
  /** @param {boolean} shown Off on one circle: the switch keeps its value. */
  const setCircularConservationShown = (shown) => shownAction('circular', (drawing) => {
    const off = oneCircleShowRefusalText(drawing, 'conservation');
    if (off) return off;
    drawing.circularConservation.enabled = shown;
    refreshCircularConservationSlots(drawing);
  });
  const refreshShownCircularConservationSlots = () => {
    const drawing = shownDrawingOfMode('circular');
    if (drawing) refreshCircularConservationSlots(drawing);
  };
  return {
    setCircularConservationUploadFiles, circularConservationSeriesRows, canMoveCircularConservationSeries,
    moveCircularConservationSeries, openCircularConservationComparisonFilePicker, changeCircularConservationSource,
    setCircularConservationShown, refreshCircularConservationSlots: refreshShownCircularConservationSlots,
    setCircularConservationColorScheme, setCircularConservationReassignOnReorder, reassignCircularConservationColors,
    setCircularConservationRingColor, useCircularConservationSchemeColor
  };
};

/**
 * The end of a comparison sequence's failed record label read (D12): its row keeps the file-name default, and
 * Generate reports the failure; a gzip file past the expanded cap (PD-OI-116) or cut off is refused now, in the error panel, as
 * the other file fields refuse it. This read is the one owner of that refusal for Add Seq, with or without a copy
 * store.
 * @param {{ value: unknown }} errorLog The page's error panel (`state.errorLog`).
 * @returns {(error: unknown) => false}
 */
const keepRecordLabelDefault = (errorLog) => (error) => {
  showReadRefusal(errorLog, error);
  return false;
};

/**
 * A comparison file chosen with a ring row's Add file, held by the input store. Its read refusal, a gzip file past the
 * expanded cap (PD-OI-116) or cut off, shows once the store's copy counts its expanded size; with no copy store, its first read
 * refuses it.
 * @param {WebState} state
 * @param {File} file
 */
const registerChosenComparisonFile = (state, file) => {
  const ref = state.inputFiles.registerFile(file);
  void showChosenFileRefusal(state.errorLog, file);
  return ref;
};

/**
 * @typedef {object} CircularConservationComparisonFilesPorts
 * @property {WebState} state
 * @property {ShownAction} shownAction
 * @property {EditLosatRows} editLosatRows
 * @property {(label: string, fn: () => unknown) => Promise<unknown>} runUndoable History's undoable step.
 * @property {SetRingGenomeLists} setRingGenomeLists
 * @property {SetRingSourceFiles} setCircularConservationSourceFiles
 * @property {ReconcileRings} reconcileCircularConservation
 * @property {DrawingRingStep} refreshCircularConservationSlots
 * @property {AskRingSourceRemoval} askRingSourceRemoval
 */

/**
 * The file controls of a ring row (D-02): Add file and the remove button change
 * the genome files of that ring, one History step each. The files keep the
 * order they were added in (D-106): their order changes no hit drawn.
 * @param {Pick<CircularConservationComparisonFilesPorts, 'state' | 'shownAction' | 'setRingGenomeLists'>} ports
 */
const createRingRowFileEdits = ({ state, shownAction, setRingGenomeLists }) => {
  /**
   * The genome files of one ring row (`ringGenomePlaces`) after an edit, written
   * at the row's place. An uploaded table's row writes its comparison sequence
   * files. A LOSAT ring keeps its place (`setRingGenomeLists`), so a row keeps its
   * name, color and stack row while its files change, and a LOSAT-cache replay's
   * tables go: its rings search again at the next Generate.
   * @param {DrawingState} drawing @param {number} rowIndex @param {InputFileRef[]} nextFiles
   * @param {DepthSourceChange} change
   */
  const setRingRowFiles = (drawing, rowIndex, nextFiles, change) => {
    const { key, lists, places } = ringGenomePlaces(drawing);
    const place = places[rowIndex];
    if (place === undefined || place === null) return;
    while (lists.length <= place) lists.push([]);
    lists[place] = nextFiles;
    if (key === 'c_conservation_sequence_sources') {
      bindDrawingInputFileTree(state.inputFiles, drawing.slices.inputs, key, lists);
      return;
    }
    setRingGenomeLists(drawing, lists, change);
  };
  /**
   * Add file on a ring row: the picked files join the end of the row's genome.
   * @param {number} rowIndex @param {Event & { target: HTMLInputElement }} event
   */
  const addRingRowFiles = (rowIndex, event) => shownAction('circular', (drawing) => {
    const picked = Array.from(event?.target?.files || []).filter(Boolean);
    if (event?.target) event.target.value = '';
    if (picked.length === 0) return;
    if (oneCircleRefusalText(drawing, 'conservation')) return oneCircleRefusalText(drawing, 'conservation');
    const added = picked.map((file) => /** @type {InputFileRef} */ (registerChosenComparisonFile(state, file)));
    setRingRowFiles(drawing, Number(rowIndex), [...(ringRowFiles(drawing)[Number(rowIndex)] || []), ...added], RING_FILE_REPLACED);
  }, DURING_RUN_REFUSED);
  /**
   * Remove a file of a ring row. A LOSAT ring keeps at least one file (Remove
   * series removes the ring); an uploaded table's comparison sequence is
   * optional.
   * @param {number} rowIndex @param {number} fileIndex
   */
  const removeRingRowFile = (rowIndex, fileIndex) => shownAction('circular', (drawing) => {
    const files = ringRowFiles(drawing)[Number(rowIndex)] || [];
    if (!canRemoveRingRowFile(drawing, files.length) || !(Number(fileIndex) in files)) return;
    setRingRowFiles(drawing, Number(rowIndex), files.filter((_, index) => index !== Number(fileIndex)), RING_SOURCE_CHANGED);
  }, DURING_RUN_REFUSED);
  return { addRingRowFiles, removeRingRowFile };
};

/**
 * The comparison sequences of the shown Circular drawing: Add Seq (with its record label read), the file controls
 * of a ring row (`createRingRowFileEdits`), and the removal of a series.
 * @param {CircularConservationComparisonFilesPorts} ports
 */
export const createCircularConservationComparisonFiles = ({
  state, shownAction, editLosatRows, runUndoable, setRingGenomeLists,
  setCircularConservationSourceFiles, reconcileCircularConservation, refreshCircularConservationSlots, askRingSourceRemoval
}) => {
  const pendingComparisonRecordLabels = new Set();
  // Also waits for a read that starts meanwhile (another Add Seq).
  const settleComparisonRecordLabels = async () => {
    while (pendingComparisonRecordLabels.size > 0) {
      await Promise.allSettled([...pendingComparisonRecordLabels]);
    }
  };
  /** @param {Event & { target: HTMLInputElement }} event */
  const addCircularConservationComparisonFile = (event) => shownAction('circular', (drawing) => {
    const target = event?.target || null;
    const selectedFile = Array.from(target?.files || []).filter(Boolean)[0] || null;
    if (!selectedFile) return;
    if (oneCircleRefusalText(drawing, 'conservation')) return oneCircleRefusalText(drawing, 'conservation');
    const selectedRef = /** @type {InputFileRef} */ (state.inputFiles.registerFile(selectedFile));
    // D12: the Python ring reader names a GenBank or DDBJ row after it is added
    // (`keepRecordLabelDefault` ends a failed read). Generate waits for these reads before it reads the row labels.
    const pending = readComparisonSequence({ files: [selectedFile] })
      .then(({ recordLabel }) => {
        const applied = applyComparisonSequenceRecordLabel({
          series: drawing.circularConservation.series,
          sourceFiles: circularRingSources(drawing),
          file: selectedRef,
          recordLabel
        });
        refreshCircularConservationSlots(drawing);
        return applied;
      })
      .catch(keepRecordLabelDefault(state.errorLog))
      .finally(() => pendingComparisonRecordLabels.delete(pending));
    pendingComparisonRecordLabels.add(pending);
    // B22 (R11): the input is data-history-managed. This one Add Seq step
    // captures its before now, the row appears at once, and the step commits
    // after the label read, so Undo and Redo restore the label.
    const step = runUndoable(msg('Change uploaded file'), settleComparisonRecordLabels);
    // A new ring of the picked file, after the others at their places (an empty one kept, `circularRingSources`);
    // Add file on its row adds the genome's other files.
    setRingGenomeLists(drawing, [...ringGenomeFileLists(drawing.files.c_conservation_fastas), [selectedRef]], RING_FILE_ADDED);
    if (target) target.value = '';
    return step;
  }, DURING_RUN_REFUSED);
  /** @param {number} index */
  const removeCircularConservationSource = (index) => shownAction('circular', (drawing) => {
    const idx = Number(index);
    if (!Number.isInteger(idx) || idx < 0 || idx >= drawing.circularConservation.series.length) return;
    if (isDerivedCircularConservationReplay(drawing)) {
      const replayed = conservationSourcesOfSeries(drawing.files.c_conservation_blasts, drawing.circularConservation);
      const orderedBlasts = orderedConservationSources(
        drawing.files.c_conservation_blasts,
        drawing.circularConservation
      ).map((entry) => entry.file);
      // Each table's genome files sit at its place (`ringGenomePlaces`).
      const { places } = ringGenomePlaces(drawing);
      /** @param {readonly (readonly InputFileRef[])[]} list */
      const inSeriesOrder = (list) => {
        const lists = ringGenomeFileLists(list);
        return places.map((place) => (place === null ? null : lists[place] || null));
      };
      const orderedFastas = inSeriesOrder(drawing.files.c_conservation_fastas);
      const orderedSequenceSources = inSeriesOrder(drawing.files.c_conservation_sequence_sources);
      const kept = withoutConservationSeries({
        blasts: orderedBlasts,
        fastas: orderedFastas,
        sequenceSources: orderedSequenceSources,
        series: drawing.circularConservation.series
      }, idx);
      // Each kept ring's row moves to its table's key among the kept tables; the removed ring's row goes.
      const keptChange = {
        series: kept.series,
        keyChanges: ringKeyChangesOf(replayed.matched, conservationSourcesOfSeries(normalizeFileList(kept.blasts), kept).matched, idx)
      };
      /** @param {() => void} [turnOffReaching] */
      const applyKept = (turnOffReaching) => {
        drawing.circularConservation.series.splice(0, drawing.circularConservation.series.length, ...kept.series);
        // An older Session's label list names rings past its series by their places, which the removal shifts.
        drawing.circularConservation.labels = '';
        changeRingSourceFiles(state, drawing, RING_FILE_REMOVED, () => {
          bindDrawingInputFileList(state.inputFiles, drawing.slices.inputs, 'c_conservation_blasts', kept.blasts);
          bindDrawingInputFileTree(state.inputFiles, drawing.slices.inputs, 'c_conservation_fastas', kept.fastas.map((files) => files || []));
          bindDrawingInputFileTree(
            state.inputFiles, drawing.slices.inputs, 'c_conservation_sequence_sources', kept.sequenceSources.map((files) => files || [])
          );
          setConservationBlastsSource(drawing.slices.inputs, kept.blasts.length > 0 ? 'losat-cache' : null);
        });
        clearRingCacheInfo(editLosatRows, drawing);
        reconcileCircularConservation(drawing, keptChange.keyChanges);
        turnOffReaching?.();
      };
      return askRingSourceRemoval(drawing, normalizeFileList(kept.blasts), keptChange, msg('Remove series'), applyKept) ?? applyKept();
    }
    const sourceFiles = circularRingSources(drawing);
    // The row's source as Generate matches it (`conservationSourcesOfSeries`).
    const source = conservationSourcesOfSeries(sourceFiles, drawing.circularConservation).matched[idx];
    if (!source) return;
    const { placeIndex } = source;
    const keptFiles = sourceFiles.filter((_, fileIndex) => fileIndex !== placeIndex);
    // The removed row's entry leaves before the reconcile, so it takes no other ring's files; the rings after its
    // place move up one place with their files, so their stored places still name them.
    const keptSeries = drawing.circularConservation.series.filter(
      (/** @type {RawConservationSeriesEntry} */ _, /** @type {number} */ entryIndex) => entryIndex !== idx
    ).map((/** @type {RawConservationSeriesEntry} */ entry) => (
      Number(entry.sourceIndex) > placeIndex ? { ...entry, sourceIndex: Number(entry.sourceIndex) - 1 } : entry
    ));
    // The removed ring's stack row carries its source's key, which a kept ring may take: it goes first.
    const removedRow = new Map([[source.sourceKey, '']]);
    /** @param {() => void} [turnOffReaching] */
    const apply = (turnOffReaching) => {
      drawing.circularConservation.series.splice(0, drawing.circularConservation.series.length, ...keptSeries);
      if (isCircularConservationUploadSource(drawing)) {
        bindDrawingInputFileTree(state.inputFiles, drawing.slices.inputs, 'c_conservation_sequence_sources',
          drawing.files.c_conservation_sequence_sources.filter((_, fileIndex) => fileIndex !== placeIndex));
      }
      setCircularConservationSourceFiles(drawing, keptFiles, RING_FILE_REMOVED, removedRow);
      turnOffReaching?.();
    };
    return askRingSourceRemoval(
      drawing, keptFiles, seriesOfRingFiles(drawing, keptFiles, keptSeries, removedRow), msg('Remove series'), apply
    ) ?? apply();
  }, DURING_RUN_REFUSED);
  return {
    settleComparisonRecordLabels, addCircularConservationComparisonFile, removeCircularConservationSource,
    ...createRingRowFileEdits({ state, shownAction, setRingGenomeLists })
  };
};
