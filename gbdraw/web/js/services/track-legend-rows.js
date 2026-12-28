// @ts-check
import {
  GLOBAL_SUPPRESS_PARAM, circularTrackSlotHiddenBySuppressForm, effectiveSlotPlacement, normalizeCircularTrackSlot, normalizeNt,
  parseCircularTrackSlotSpec
} from './circular-track-slot-model.js';
import { effectiveLinearSlotPlacement, parseLinearTrackSlotSpecs } from './linear-track-slot-model.js';
import { stackTrackSlotsBySide } from './track-slot-validation.js';
import { defaultDepthSeriesLabel, depthSlotTrackIndex } from './depth-track-state.js';
import { normalizeOptionalText } from './track-slot-display.js';
import { paintsNothing, samePaint } from '../utils/color-utils.js';
import { readSeriesStyle, requestConfigValue } from '../utils/field-reading.js';

/** @import { PythonLegendKey, PythonLegendRow } from './legend-svg.js' */
/** @import { SeriesStyle } from './config-field-readers.js' */

// OV-484: the content, skew and Depth tracks a request draws, and the Legend
// rows Python drew for them in a Result, each with the track slot that draws it
// and the color that fills it. The live compile and the Legend list also read
// here which rows leave with a track the draft hides (`hiddenTrackLegendKeys`,
// OV-1198, OV-1215), by the one hide answer the live track projection reads (`drawnTrackHidden`). The Legend panel, the live compile and the feature
// popup read a track row's color here (`trackLegendRows`), and the palette's
// track painter the track a drawn group draws (`drawnSeriesTrack`) and a skew
// track's color (`skewTrackColor`), so neither is read from the
// shape of a row's caption. A content track has no color of its own: every
// one takes the palette's gc_content, which the painter reads directly.
//
// The slots are read through the slot model's parser and normalizer
// (`parseCircularTrackSlotSpec`, `normalizeCircularTrackSlot`,
// `parseLinearTrackSlotSpecs`), so a spec string of a Python API request and a
// slot object give the same track.
// Python allocates the row keys (gbdraw/legend/table.py `prepare_legend_table`
// without explicit slots; `_sync_legend_table_for_circular_slots` and
// `_sync_legend_table_for_linear_slots` in gbdraw/diagrams/*/assemble.py with
// them; the Depth rows: gbdraw/analysis/depth_tracks.py
// `sync_depth_track_legend_entries`, and the Depth slots of the Circular sync);
// tests/fixtures/legend_track_slot_rows.json holds Python's answers.

/**
 * What this module reads of a track slot the slot parsers return
 * (`parseCircularTrackSlotSpec`, `normalizeCircularTrackSlot`, `parseLinearTrackSlotSpecs`).
 * @typedef {object} TrackRowSlot
 * @property {string} id
 * @property {string} renderer
 * @property {boolean} enabled
 * @property {{ nt?: string, legend_label?: unknown, label?: unknown, positive_color?: string, negative_color?: string,
 *   track_index?: unknown }} params
 *   `nt` absent: the request's dinucleotide. `legend_label`, else `label` where the slot has no
 *   `legend_label` key: the rows' label (blank or null: Python's). The colors are resolved, the
 *   `high_color` and `low_color` aliases included; absent: the palette's. `track_index`: the Depth
 *   series a Depth slot draws (absent: the first).
 */

/**
 * A content, skew or Depth track a request draws.
 * @typedef {object} DrawnTrack
 * @property {string | null} slotId The track slot that draws it; null: a default track, which no explicit slot
 *   draws (Python tags its group with a preset slot id of its own), or a Depth series without Depth slots.
 * @property {'content' | 'skew' | 'depth'} kind A content or Depth track has one row, or "(+)" and "(-)" rows
 *   where Python drew it below its baseline in its negative color; a Depth row is in its series' own fills.
 * @property {string | null} nt The dinucleotide a content or skew track draws (its slot's own, else the
 *   request's); null for a Depth track.
 * @property {string} label The label of its Legend rows.
 * @property {string | null} positiveColor A skew slot's own `positive_color`; null: the palette's.
 * @property {string | null} negativeColor A skew slot's own `negative_color`; null: the palette's.
 * @property {SeriesStyle | null} style How a content or skew track is drawn (the request's `objects.gc_content.style`
 *   or `objects.gc_skew.style`, which every track of its kind takes): an area's colour fills it, a line's strokes it.
 *   null for a Depth track.
 * @property {true} [saved] The track is read from a Session's saved settings (`loadedTracks`), which the
 *   Result need not have been drawn with: it has a row in its own color only where Python drew the row in it.
 */

/**
 * The track settings a Session 27 to 30 (gbdraw 0.13.0 and earlier) was saved with. Such a Session has
 * no request, and the Web shows its saved preview, so they stand in for the request that drew the
 * Result. They are the saved draft: a track setting changed after the last Generate did not draw the
 * Result (a slot's own color is checked against the drawn row; where the saved dinucleotide is not the
 * drawn one, the rows have no track until Generate).
 * @typedef {object} LoadedTrackSettings
 * @property {'circular' | 'linear'} mode
 * @property {string} dinucleotide
 * @property {readonly TrackRowSlot[] | null} slots The mode's Custom Track Slots as loaded; null (the slots
 *   are off): the default tracks.
 */

/** @typedef {'gc_content' | 'skew_high' | 'skew_low'} TrackPaletteKey The palette key of a track's fill. */

/**
 * The Depth series of a request: each series' label (Python's
 * `_default_depth_track_labels` for one without), by its index.
 * @typedef {readonly string[]} DepthSeriesLabels
 */

/**
 * A Legend row Python drew for a track.
 * @typedef {object} TrackLegendRow
 * @property {PythonLegendKey} key
 * @property {string | null} slotId The track slot that draws the row; null: a default track.
 * @property {DrawnTrack['kind']} kind
 * @property {DrawnTrack['nt']} nt
 * @property {TrackPaletteKey | null} paletteKey The palette key that fills the row unless the slot has its own
 *   color; null: a Depth row, filled by its series, or the "(-)" row of a content track, in its negative color
 *   (OV-4541); both keep the color Python drew.
 * @property {string | null} ownColor The slot's own color, which wins over the palette; null: the palette's.
 */

/** @typedef {ReadonlyMap<PythonLegendKey, TrackLegendRow>} TrackLegendRows The track rows of a Result, by Python's key. */

/** @type {Readonly<Record<string, DrawnTrack['kind']>>} */
const TRACK_KIND = Object.freeze({ dinucleotide_content: 'content', dinucleotide_skew: 'skew' });

/** @param {unknown} value @returns {value is Record<string, unknown>} */
const isRecord = (value) => typeof value === 'object' && value !== null && !Array.isArray(value);

/**
 * What the tracks read of the request that drew a Result, checked: its mode,
 * its dinucleotide, the slot entries of its mode (null: no explicit slots,
 * so Python draws the default tracks) and whether it names the mode's Axis index.
 * Null for a value that is no such request.
 * @param {unknown} request
 * @returns {{ mode: 'circular' | 'linear', defaultNt: string, entries: ReadonlyArray<string | Record<string, unknown>> | null,
 *   depth: DepthSeriesLabels, axisIndexed: boolean, styles: SeriesStyles } | null}
 */
const trackRequestView = (request) => {
  if (!isRecord(request)) return null;
  const { mode, diagramOptions } = request;
  if ((mode !== 'circular' && mode !== 'linear') || !isRecord(diagramOptions)) return null;
  const dinucleotide = diagramOptions.dinucleotide ?? 'GC';
  const tracks = diagramOptions.tracks ?? null;
  if (typeof dinucleotide !== 'string' || (tracks !== null && !isRecord(tracks))) return null;
  const entries = tracks?.[mode === 'linear' ? 'linearTrackSlots' : 'circularTrackSlots'] ?? null;
  if (entries !== null && !(Array.isArray(entries) && entries.every((entry) => typeof entry === 'string' || isRecord(entry)))) return null;
  const depthTracks = diagramOptions.depthTracks ?? [];
  if (!Array.isArray(depthTracks) || !depthTracks.every(isRecord)) return null;
  const depth = depthTracks.map(({ label }, index) => (typeof label === 'string' && label
    ? label : defaultDepthSeriesLabel(index, depthTracks.length)));
  const axisIndexed = (tracks?.[mode === 'linear' ? 'linearTrackAxisIndex' : 'circularTrackAxisIndex'] ?? null) !== null;
  const styles = {
    content: readSeriesStyle(requestConfigValue(request, 'objects.gc_content.style')).value,
    skew: readSeriesStyle(requestConfigValue(request, 'objects.gc_skew.style')).value
  };
  return { mode, defaultNt: normalizeNt(dinucleotide), entries, depth, axisIndexed, styles };
};

/** @typedef {Readonly<Record<'content' | 'skew', SeriesStyle>>} SeriesStyles The style of a request's content and skew tracks. */
// The packaged style, which every track of a Session 27 to 30 (`loadedTracks`) takes: it was saved before a track
// could be drawn as a line.
/** @type {SeriesStyles} */
const DEFAULT_STYLES = Object.freeze({ content: readSeriesStyle(undefined).value, skew: readSeriesStyle(undefined).value });

/** @type {Readonly<Record<DrawnTrack['kind'], number>>} The order of a Linear request's rows by kind. */
const LINEAR_KIND_ORDER = Object.freeze({ content: 0, depth: 1, skew: 2 });

/**
 * The content, skew and Depth tracks drawn from track slots, in Python's
 * order: Circular in slot order, Linear content rows, then Depth rows, then
 * skew rows. `slots` are in the Legend's order (`entrySlots` with `bySide`). A Depth slot draws the series of its `track_index`, if the
 * request has it. Without slots, each mode draws each Depth series under its
 * label (Linear through `default_linear_track_slots`).
 * @param {'circular' | 'linear'} mode
 * @param {string} defaultNt The dinucleotide of a slot that names none.
 * @param {readonly TrackRowSlot[] | null} slots null: the default tracks.
 * @param {SeriesStyles} styles
 * @param {DepthSeriesLabels} [depth] The request's Depth series.
 * @returns {readonly DrawnTrack[]}
 */
const slotTracks = (mode, defaultNt, slots, styles, depth = []) => {
  /** @param {DrawnTrack['kind']} kind @param {TrackRowSlot | null} slot @param {string} [fallback] @returns {DrawnTrack} */
  const track = (kind, slot, fallback = `${normalizeNt(slot?.params?.nt, defaultNt)} ${kind}`) => {
    const params = slot?.params ?? {};
    return {
      slotId: slot?.id ?? null,
      kind,
      nt: kind === 'depth' ? null : normalizeNt(slot?.params?.nt, defaultNt),
      label: normalizeOptionalText(Object.hasOwn(params, 'legend_label') ? params.legend_label : params.label) || fallback,
      positiveColor: kind === 'skew' ? normalizeOptionalText(params.positive_color) : null,
      negativeColor: kind === 'skew' ? normalizeOptionalText(params.negative_color) : null,
      style: kind === 'depth' ? null : styles[kind]
    };
  };
  if (!slots) {
    return [track('content', null), track('skew', null), ...depth.map((label) => track('depth', null, label))];
  }
  /** @param {TrackRowSlot} slot @returns {DrawnTrack | null} */
  const slotTrack = (slot) => {
    if (slot.renderer !== 'depth') return TRACK_KIND[slot.renderer] ? track(TRACK_KIND[slot.renderer], slot) : null;
    const index = depthSlotTrackIndex(slot);
    return index !== null && index < depth.length ? track('depth', slot, depth[index]) : null;
  };
  // Each enabled content, skew and Depth slot draws its own rows, in both modes (OV-846).
  const tracks = slots.filter((slot) => slot.enabled).map(slotTrack).filter((each) => each !== null);
  return mode === 'linear' ? tracks.sort((left, right) => LINEAR_KIND_ORDER[left.kind] - LINEAR_KIND_ORDER[right.kind]) : tracks;
};
/**
 * The content, skew and Depth tracks the request that drew a Result draws. None for a
 * value that is no request (a Result loaded without one is read with
 * `loadedTracks`) and for slot entries the slot parsers reject (as Session
 * load would): no track is named, so no row and no skew track takes a color here.
 * @param {unknown} request
 * @returns {readonly DrawnTrack[]}
 */
export const drawnTracks = (request) => {
  const view = trackRequestView(request);
  if (!view) return [];
  try {
    const slots = view.entries ? entrySlots(view.mode, view.defaultNt, view.entries, !view.axisIndexed) : null;
    return view.entries && !slots ? [] : slotTracks(view.mode, view.defaultNt, slots, view.styles, view.depth);
  } catch {
    return [];
  }
};
/**
 * A request's slot entries, each read by the slot parsers, in entry order; null when the Linear parser
 * drops an entry, so no slot is read under another entry's place. The parsers throw for an entry they reject.
 * With `bySide` (a request that names no Axis index, as the CLI and the Python API write), the slots come in the
 * order Python's Legend lists them, by side (`legend_slot_sources` in gbdraw/legend/sources.py): the order Load
 * gives the Web stack of such a request (`stackTrackSlotsBySide`), so a track takes the numbered key of its place.
 * @param {'circular' | 'linear'} mode @param {string} defaultNt @param {ReadonlyArray<string | Record<string, unknown>>} entries
 * @param {boolean} [bySide]
 * @returns {readonly TrackRowSlot[] | null}
 */
const entrySlots = (mode, defaultNt, entries, bySide = false) => {
  if (mode === 'linear') {
    const slots = parseLinearTrackSlotSpecs(entries, defaultNt);
    if (slots.length !== entries.length) return null;
    return bySide ? stackTrackSlotsBySide(slots, effectiveLinearSlotPlacement, 'above').slots : slots;
  }
  const slots = entries.map((entry, index) => (typeof entry === 'string'
    ? parseCircularTrackSlotSpec(entry, index, defaultNt) : normalizeCircularTrackSlot(entry, index, defaultNt)));
  return bySide ? stackTrackSlotsBySide(slots, (slot) => effectiveSlotPlacement(slot), 'outside').slots : slots;
};
/**
 * The explicit track slots of the request that drew a Result, as the slot
 * parsers read them (a spec string of a Python API request and a slot object
 * alike), beside the entries the request states, in entry order: the live
 * track projection finds a committed row by the id read here and keeps its
 * entry as the request states it. Null: no explicit slots (the default
 * tracks) or a value that is no request; `slots` null: an entry was not
 * read. Throws for an entry the parsers reject (as Session load would).
 * @param {unknown} request
 * @returns {{ readonly entries: ReadonlyArray<string | Record<string, unknown>>, readonly slots: readonly TrackRowSlot[] | null } | null}
 */
export const requestTrackSlots = (request) => {
  const view = trackRequestView(request);
  if (!view || !view.entries) return null;
  return { entries: view.entries, slots: entrySlots(view.mode, view.defaultNt, view.entries) };
};

/**
 * The content and skew tracks of a Result that was loaded without a request, from the track
 * settings its Session was saved with (`DrawnTrack.saved`). No settings name no track.
 * @param {LoadedTrackSettings | null} settings
 * @returns {readonly DrawnTrack[]}
 */
export const loadedTracks = (settings) => (
  settings ? slotTracks(settings.mode, normalizeNt(settings.dinucleotide), settings.slots, DEFAULT_STYLES).map((track) => ({ ...track, saved: true })) : []
);

/**
 * The palette key and the own color of one side of a track. The negative side of a content track is in its
 * negative color, which no palette key holds: its row keeps the color Python drew (OV-4541).
 * @param {DrawnTrack} track
 * @param {'positive' | 'negative'} side
 * @returns {Pick<TrackLegendRow, 'paletteKey' | 'ownColor'>}
 */
const trackSideFill = (track, side) => {
  if (track.kind === 'depth') return { paletteKey: null, ownColor: null };
  if (track.kind === 'content') return { paletteKey: side === 'positive' ? 'gc_content' : null, ownColor: null };
  return side === 'positive'
    ? { paletteKey: 'skew_high', ownColor: track.positiveColor }
    : { paletteKey: 'skew_low', ownColor: track.negativeColor };
};

/**
 * The keys of the rows of a numeric series track (GC content, GC skew, Depth) labelled `label`: its one row, and
 * its "(+)" and "(-)" rows where its fill below the baseline is another color (Python's `series_row_names`).
 * @param {string} label
 * @returns {[string, string, string]}
 */
export const seriesRowKeys = (label) => [label, `${label} (+)`, `${label} (-)`];

/**
 * The Legend rows Python drew for the tracks in a Result, by Python's key.
 *
 * Python gives a track one key under its label when its two fills were equal
 * at the Generate (a content or Depth track: when it drew no part below its
 * baseline in a negative color), else "<label> (+)" and "<label> (-)", and numbers a key
 * taken before it ("<key> (2)"), a feature row's included. A track whose row
 * has the name and the swatch of an earlier row draws no row and still takes
 * its key (Python's shared keys), so the tracks of a key take the numbered keys
 * after the one a row of another source holds, whether or not they are drawn
 * (tests/fixtures/legend_track_slot_rows.json, `shared`). A track claims only
 * a key Python drew (D-15-65): `CDS (2)` of a track labelled like the feature
 * row `CDS`, never `CDS` itself. A skew slot with both colors of its own says
 * which form it has; any other track takes the form whose keys the Result has
 * left over. A key is given to its track only where the Result has at most
 * one key more of that label than tracks that take one: a row the tracks
 * cannot be told apart for (tracks whose forms the Result leaves open) is no
 * track's row here and keeps the color Python drew.
 * @param {readonly DrawnTrack[]} tracks `drawnTracks` of the request that drew the Result.
 * @param {ReadonlyMap<PythonLegendKey, PythonLegendRow>} pythonRows The Legend rows Python drew in the Result.
 * @param {ReadonlySet<PythonLegendKey>} [sharedLegendKeys] Python's keys of the Result that no row draws, which
 *   hold the shared keys (its Legend row facts' `suppressed`); none: a Result without facts.
 * @returns {TrackLegendRows}
 */
export const trackLegendRows = (tracks, pythonRows, sharedLegendKeys = new Set()) => {
  /** @type {Set<string>} */
  const drawnKeys = new Set(pythonRows.keys());
  /** @param {string} key */
  const known = (key) => drawnKeys.has(key) || sharedLegendKeys.has(/** @type {PythonLegendKey} */ (key));
  /** @param {string} preferred @param {number} index @returns {PythonLegendKey} The key of the n-th source of one preferred key. */
  const numberedKey = (preferred, index) => /** @type {PythonLegendKey} */ (index ? `${preferred} (${index + 1})` : preferred);
  /** @param {string} preferred @param {number} count @returns {number} How many of the first `count` keys of one preferred key Python took. */
  const knownAmong = (preferred, count) => Array.from({ length: count }, (_, index) => numberedKey(preferred, index)).filter(known).length;
  /** @type {Map<string, DrawnTrack[]>} */
  const tracksByLabel = new Map();
  tracks.forEach((track) => tracksByLabel.set(track.label, [...(tracksByLabel.get(track.label) || []), track]));
  /** @type {Map<PythonLegendKey, TrackLegendRow>} */
  const rows = new Map();
  /** @param {string} preferred @param {DrawnTrack[]} drawers @param {'positive' | 'negative'} side */
  const give = (preferred, drawers, side) => {
    // 1: a row of another source (a feature row) holds the unnumbered key.
    const offset = knownAmong(preferred, drawers.length + 1) - drawers.length;
    if (offset !== 0 && offset !== 1) return;
    drawers.forEach((drawer, index) => {
      const key = numberedKey(preferred, offset + index);
      if (!drawnKeys.has(key)) return;
      const row = { key, slotId: drawer.slotId, kind: drawer.kind, nt: drawer.nt, ...trackSideFill(drawer, side) };
      if (drawer.saved && row.ownColor && !samePaint(row.ownColor, pythonRows.get(key)?.color)) return;
      rows.set(key, row);
    });
  };
  tracksByLabel.forEach((group, label) => {
    const [oneKey, plusKey, minusKey] = seriesRowKeys(label);
    // One key more than the tracks could take tells a row of another source.
    const oneRowKeys = knownAmong(oneKey, group.length + 1);
    const twoRowKeys = Math.max(knownAmong(plusKey, group.length + 1), knownAmong(minusKey, group.length + 1));
    // A skew slot with both colors of its own says its form (one row when its negative color is its positive
    // color or paints nothing); a content or Depth track draws "(+)" and "(-)" rows only where Python drew it
    // below its baseline, so the Result's keys tell its form (OV-4541).
    const stated = group.map((track) => (track.positiveColor && track.negativeColor
      ? paintsNothing(track.negativeColor) || samePaint(track.positiveColor, track.negativeColor) : null));
    const leftOver = (/** @type {number} */ keyCount, /** @type {boolean} */ oneRow) => keyCount - stated.filter((form) => form === oneRow).length;
    const open = leftOver(oneRowKeys, true) <= 0 ? false
      : leftOver(twoRowKeys, false) <= 0 ? true : null;
    const oneRow = stated.map((form) => form ?? open);
    if (oneRow.includes(null)) return;
    const twoRowTracks = group.filter((_, index) => !oneRow[index]);
    give(oneKey, group.filter((_, index) => oneRow[index]), 'positive');
    give(plusKey, twoRowTracks, 'positive');
    give(minusKey, twoRowTracks, 'negative');
  });
  return rows;
};

/**
 * The fill of a track's Legend row and of the part of the track it names: the
 * slot's own color, else the palette's ('' when the palette has none).
 * @param {Pick<TrackLegendRow, 'ownColor' | 'paletteKey'>} row
 * @param {Readonly<Record<string, string>>} palette
 * @returns {string}
 */
export const trackRowColor = (row, palette) => row.ownColor || (row.paletteKey && palette[row.paletteKey]) || '';

/**
 * The draft toggles of the drawn tracks: Hide GC Content and Hide GC Skew in Circular, Show GC Content and
 * Show GC Skew in Linear, and Show Depth.
 * @typedef {{ suppress_gc?: unknown, suppress_skew?: unknown, show_gc?: unknown, show_skew?: unknown, show_depth?: unknown }} TrackVisibilityForm
 */

/**
 * The draft's Custom Track Slots of each mode. While a mode's stack is on, its enabled slots name the tracks
 * the request draws instead of the toggles that the stack disables.
 * @typedef {{ circular_track_slots_enabled?: unknown, linear_track_slots_enabled?: unknown,
 *   circular_track_slots?: unknown, linear_track_slots?: unknown }} TrackStackDraft
 */

/** @typedef {{ form: TrackVisibilityForm, adv: TrackStackDraft }} TrackVisibilityDrawing */

/**
 * Whether the draft's request draws Depth: an enabled Depth slot while the mode's custom stack is on, else
 * Show Depth. The request's serializer and the Generate input check read it too.
 * @param {'circular' | 'linear'} mode
 * @param {TrackVisibilityDrawing} drawing
 * @returns {boolean}
 */
export const draftDrawsDepth = (mode, { form, adv }) => {
  const linear = mode === 'linear';
  if (!(linear ? adv.linear_track_slots_enabled : adv.circular_track_slots_enabled)) return Boolean(form.show_depth);
  const slots = linear ? adv.linear_track_slots : adv.circular_track_slots;
  return Array.isArray(slots) && slots.some((slot) => isRecord(slot) && slot.enabled !== false && slot.renderer === 'depth');
};

/** @type {Readonly<Record<'content' | 'skew', string>>} */
const RENDERER_OF_KIND = Object.freeze({ content: 'dinucleotide_content', skew: 'dinucleotide_skew' });

/**
 * Whether the draft hides a track the committed request draws: the one answer
 * the live track projection, the Legend list and the setting note read
 * (PD-OI-104). `request` gives the mode and the dinucleotide; the draft's
 * Use custom stack switch of that mode, its rows, toggles and Depth say
 * whether the track is drawn.
 * - With the stack on, a track of a slot is found by its slot id: a row the
 *   draft lacks (removed, or of the other plan) hides it. A Depth row and a
 *   Linear content or skew row hide it when off; a Circular content or skew
 *   row when off by its own switch, or when Hide GC Content or Hide GC Skew
 *   hides it.
 * - Otherwise Depth follows `draftDrawsDepth`; Circular content and skew
 *   follow Hide GC Content and Hide GC Skew, which reach only the tracks of
 *   the drawing's dinucleotide (an AT skew track stays, TK-09); Linear ones
 *   Show GC Content and Show GC Skew.
 * @param {Pick<DrawnTrack, 'slotId' | 'kind' | 'nt'>} track
 * @param {unknown} request The committed request that draws the track.
 * @param {TrackVisibilityDrawing} drawing
 * @returns {boolean}
 */
export const drawnTrackHidden = (track, request, drawing) => {
  const view = trackRequestView(request);
  if (!view) return false;
  const { mode, defaultNt } = view;
  const { form, adv } = drawing;
  const linear = mode === 'linear';
  /** @param {DrawnTrack['kind']} kind @param {string | null} nt */
  const suppressed = (kind, nt) => kind !== 'depth' && circularTrackSlotHiddenBySuppressForm(
    { renderer: RENDERER_OF_KIND[kind], params: { nt: nt ?? defaultNt } }, /** @type {Record<string, unknown>} */ (form), defaultNt
  );
  const stackOn = Boolean(linear ? adv.linear_track_slots_enabled : adv.circular_track_slots_enabled);
  if (stackOn && track.slotId !== null) {
    const rows = linear ? adv.linear_track_slots : adv.circular_track_slots;
    const row = Array.isArray(rows) ? rows.find((candidate) => isRecord(candidate) && candidate.id === track.slotId) : undefined;
    if (!isRecord(row)) return true;
    if (track.kind === 'depth' || linear) return row.enabled === false;
    const params = isRecord(row.params) ? row.params : {};
    return (row.enabled === false && !Object.hasOwn(params, GLOBAL_SUPPRESS_PARAM)) || suppressed(track.kind, track.nt);
  }
  if (track.kind === 'depth') return !draftDrawsDepth(mode, drawing);
  if (!linear) return suppressed(track.kind, track.nt);
  return !stackOn && !(track.kind === 'content' ? form.show_gc : form.show_skew);
};

/**
 * The keys of a Result's Legend rows whose drawn track the draft hides
 * (`drawnTrackHidden`): each leaves the Legend list with its track and
 * returns with it (OV-1198, OV-1215, PD-OI-104). The live track projection
 * applies every hide this answer gives to a track the request draws (D-212),
 * read with the drawing it judges hides with (the draft, or the draft with
 * the drawn Use custom stack switch while that switch waits), so while that
 * apply succeeds a row leaves only with a track it removes from the Result.
 * None while nothing applies (`drawing` null: a refused apply, as Generate
 * refuses the draft, keeps the Result's tracks), and none for a Result
 * without a request (a Session 27 to 30): its tracks change only at
 * Generate, so the list keeps the rows it draws. A live redraw that fails
 * after the projection, and a Session loaded with a draft that hides a drawn
 * track (PD-OI-104 Accepted residual risk), still leave such a row out while
 * the Result draws its track.
 * @param {TrackLegendRows} rows `trackLegendRows` of the displayed Result.
 * @param {unknown} request The request that drew the displayed Result, or null.
 * @param {TrackVisibilityDrawing | null} drawing The drawing the live track apply judges hides with
 *   (`liveTrackHideDrawing`), or null.
 * @returns {PythonLegendKey[]}
 */
export const hiddenTrackLegendKeys = (rows, request, drawing) => (
  request && drawing ? [...rows.values()].filter((row) => drawnTrackHidden(row, request, drawing)).map((row) => row.key) : []
);

/**
 * The content or skew track of a Result that a drawn group of that kind draws, by the slot id of the group
 * (`data-gbdraw-slot-id`). The default track of its kind of a request without explicit slots is the only one of its
 * Result, so it answers for every group of its kind, whatever preset id Python tagged it with. Null for a group the
 * request names no slot for, which keeps its drawn colors.
 * @param {readonly DrawnTrack[]} tracks `drawnTracks` of the request that drew the Result.
 * @param {'content' | 'skew'} kind
 * @param {string | null} slotId
 * @returns {DrawnTrack | null}
 */
export const drawnSeriesTrack = (tracks, kind, slotId) => (
  tracks.find((candidate) => candidate.kind === kind && (candidate.slotId === null || candidate.slotId === slotId)) ?? null
);

/**
 * The fill of one side of a skew track of a Result (`drawnSeriesTrack`).
 * @param {DrawnTrack} track
 * @param {'positive' | 'negative'} side
 * @param {Readonly<Record<string, string>>} palette
 * @returns {string}
 */
export const skewTrackColor = (track, side, palette) => trackRowColor(trackSideFill(track, side), palette);
