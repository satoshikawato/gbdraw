// @ts-check
// The Overview button (diagram-generation.overview-preset in the Option Integrity Product Contract): it writes
// Overview's settings, its feature density tracks and its track stack into the shown drawing as one History step.
// It writes the draft only; Generate draws it (R1). The settings reach the draft through the request mapping's own
// reverse (`draftSettingsForConfigValues`, a port), and the stack through the stack editors' own builders and the feature
// placement transition (R10). The composition root passes each port (R13).
/** @import { DrawingState, SessionBusy } from '../state.js' */
/** @import { AskChoice, ChoiceRequest, ShowNotice } from './app-messages.js' */
/** @import { ChangeTrackLayout, ChangeTrackVisibility, LayoutControl } from './track-slot-edits.js' */
/** @import { RebuildCircularStack } from './circular-track-slots.js' */
/** @import { CanonicalFeatureDensityTrack } from '../contracts/request.generated.js' */
/** @import { ModeProfileName } from '../mode-profiles.js' */
import { overviewGcSize, overviewPreset } from '../mode-profiles.js';
import { oneCircleLeftAfter } from '../services/one-circle-layout.js';
import { buildsTrackStackFromSimpleControls } from '../services/track-slot-validation.js';
import { circularStacksNoSessionSaved } from '../services/circular-track-slot-model.js';
import { linearStacksNoSessionSaved } from '../services/linear-track-slot-model.js';
import { resetLinearStack } from './linear-track-slots.js';
import { trackLayoutWithVisibility } from './track-slot-edits.js';
import { msg, t, tm } from '../utils/i18n.js';

/**
 * The ports of the Overview action.
 * @typedef {object} OverviewPresetPorts
 * @property {() => DrawingState} shownDrawing The drawing the page shows; the action writes only it.
 * @property {() => SessionBusy | null} busy Why a Session operation refuses edits now, else null.
 * @property {AskChoice} askChoice
 * @property {(label: string, fn: () => unknown) => unknown} runUndoable History's one undoable step.
 * @property {ShowNotice} showNotice
 * @property {ChangeTrackLayout} changeTrackLayout The feature placement transition.
 * @property {ChangeTrackVisibility} changeTrackVisibility The Legend port the press runs in (`trackLayoutWithVisibility`).
 * @property {RebuildCircularStack} rebuildCircularStack The Circular stack editor's Reset to preset.
 * @property {DraftSettings} draftSettings The request mapping's reverse (`draftSettingsForConfigValues`).
 */

/**
 * Overview's settings as the draft holds them (`draftSettingsForConfigValues`).
 * @typedef {{ form: Record<string, number | string | boolean>, adv: Record<string, number | string | boolean> }} OverviewSettings
 */

/**
 * The draft settings that the request mapping projects config values to, for a mode and the drawing's draft.
 * @typedef {(values: Readonly<Record<string, number | string | boolean>>, mode: ModeProfileName,
 *   adv: Readonly<Record<string, unknown>>) => OverviewSettings} DraftSettings
 */

/** The field a press may change, and the word its notice lists it by. @type {Readonly<Record<string, string>>} */
const PART_WORDS = Object.freeze({
  labels_mode: msg('Label Mode'),
  show_labels_linear: msg('Show Labels'),
  suppress_gc: msg('Hide GC Content'),
  suppress_skew: msg('Hide GC Skew'),
  show_gc: msg('Show GC Content'),
  show_skew: msg('Show GC Skew'),
  gc_content_mode: msg('GC Content Mode'),
  scale_style: msg('Linear scale style'),
  linear_ruler_on_axis: msg('Ruler on Axis'),
  linear_track_layout: msg('Track Layout'),
  feature_density_tracks: msg('Feature density tracks'),
  one_circle_left: msg('One circle'),
  circular_track_slots_enabled: msg('Use custom stack'),
  linear_track_slots_enabled: msg('Use custom stack'),
  circular_track_slots: msg('Track stack'),
  circular_track_slots_axis_index: msg('Track stack'),
  linear_track_slots: msg('Track stack'),
  linear_track_slots_axis_index: msg('Track stack')
});

/** @template T @param {T} value @returns {T} A copy of the plain data `value` holds. */
const plainCopy = (value) => JSON.parse(JSON.stringify(value));

/**
 * Overview's settings, feature density tracks (the preset's ids replaced, every other track kept after them) and
 * stack (Use custom stack on; the stack the simple controls build with no features row and Overview's GC size, which
 * keeps Region Annotation, Depth, other feature density and comparison ring rows), written into `drawing`.
 * @param {DrawingState} drawing @param {RebuildCircularStack} rebuildCircularStack @param {OverviewSettings} settings
 */
const writeOverview = (drawing, rebuildCircularStack, settings) => {
  const presetTracks = overviewPreset(drawing.mode).featureDensityTracks;
  const ids = new Set(presetTracks.map(({ id }) => id));
  /** @type {CanonicalFeatureDensityTrack[]} */
  const tracks = drawing.adv.feature_density_tracks;
  Object.assign(drawing.form, settings.form);
  Object.assign(drawing.adv, settings.adv);
  tracks.splice(0, tracks.length, ...structuredClone(presetTracks), ...tracks.filter(({ id }) => !ids.has(id)));
  drawing.adv.one_circle_left = oneCircleLeftAfter(drawing.adv.one_circle_left,
    { gc_content_mode: drawing.adv.gc_content_mode, suppress_skew: drawing.form.suppress_skew });
  if (drawing.mode === 'circular') {
    drawing.adv.circular_track_slots_enabled = true;
    rebuildCircularStack(drawing, drawing.form.track_type, { showFeatures: false, gcWidth: overviewGcSize('circular') });
  } else {
    const height = Number(drawing.adv.gc_height);
    drawing.adv.linear_track_slots_enabled = true;
    resetLinearStack(drawing, { showFeatures: false, gcHeight: overviewGcSize('linear', height > 0 ? height : null).value });
  }
};

/**
 * The draft fields of `after` that differ from `before`'s: `after` is `before` with Overview written into a copy.
 * @param {DrawingState} before @param {DrawingState} after
 */
const changedFields = (before, after) => /** @type {const} */ (['form', 'adv']).flatMap((part) => {
  const was = /** @type {Record<string, unknown>} */ (before[part]);
  const is = /** @type {Record<string, unknown>} */ (after[part]);
  return Object.keys(is).filter((key) => JSON.stringify(was[key]) !== JSON.stringify(is[key]));
});

/**
 * Whether the press replaces stack rows that the user or a Session placed: rows that the simple controls do not
 * build again (`buildsTrackStackFromSimpleControls`), which the receipt's question asks about first.
 * @param {DrawingState} drawing @param {readonly string[]} changed
 */
const replacesPlacedStack = (drawing, changed) => {
  const unsaved = drawing.mode === 'circular'
    ? circularStacksNoSessionSaved(drawing.adv.nt, drawing.form.track_type)
    : linearStacksNoSessionSaved(drawing.adv.nt, drawing.form.linear_track_layout);
  return changed.some((key) => key.startsWith(`${drawing.mode}_track_slots`) && !key.endsWith('_enabled'))
    && !buildsTrackStackFromSimpleControls(drawing.adv, drawing.mode === 'circular' ? 'circular' : 'linear', unsaved);
};

/** The receipt's question before Overview replaces a placed stack. @returns {ChoiceRequest} */
const placedStackQuestion = () => ({
  title: t('Replace the track stack?'),
  description: t('Overview replaces the track stack. Rows you changed are replaced; Region Annotation rows, Depth, similarity rings and other feature density tracks stay.'),
  actions: [{ id: 'apply', label: t('Apply Overview'), tone: 'primary' }],
  cancelLabel: t('Cancel')
});

/**
 * Writes Overview into `drawing` as one History step through the feature placement transition in the Legend port,
 * and shows what changed. When the transition asks about lane Feature placements, it restores the stack and this the
 * other fields, inside the Legend port, so the press changes nothing, the Legend list included, and records no step;
 * the Reset of that question writes all of Overview in its own one step and shows the notice.
 * @param {OverviewPresetPorts} ports @param {DrawingState} drawing @param {OverviewSettings} settings
 * @param {readonly string[]} words @param {LayoutControl | null} control
 */
const applyOverview = (ports, drawing, settings, words, control) => {
  const form = /** @type {Record<string, unknown>} */ (drawing.form);
  const adv = /** @type {Record<string, unknown>} */ (drawing.adv);
  const own = {
    form: Object.fromEntries(Object.keys(settings.form).map((key) => [key, form[key]])),
    adv: Object.fromEntries([...Object.keys(settings.adv), 'one_circle_left'].map((key) => [key, adv[key]])),
    tracks: [...drawing.adv.feature_density_tracks]
  };
  // The items list what the press wrote: an information, not a warning.
  const notify = () => ports.showNotice({ text: () => t('Overview is written into the settings. Generate draws it.'),
    items: [...new Set(words)].map((word) => () => tm(word)), tone: 'info' });
  let pressing = true;
  const apply = () => {
    writeOverview(drawing, ports.rebuildCircularStack, settings);
    if (!pressing) notify();
    return true;
  };
  /** @param {unknown} result What the transition returned. */
  const pressed = (result) => {
    pressing = false;
    if (result === true) notify();
    return result;
  };
  // When the transition asks, the settings and tracks it does not restore go back inside the Legend port.
  return ports.runUndoable(msg('Apply Overview'), () => pressed(trackLayoutWithVisibility(
    ports.changeTrackLayout, ports.changeTrackVisibility, () => {
      Object.assign(form, own.form);
      Object.assign(adv, own.adv);
      drawing.adv.feature_density_tracks.splice(0, drawing.adv.feature_density_tracks.length, ...own.tracks);
    }
  )(apply, control)));
};

/**
 * The Overview action of the Tracks section's "Overview" button. A press that would change nothing records no step
 * and says so; one that replaces a placed stack asks first, and its Cancel changes nothing.
 * @param {OverviewPresetPorts} ports
 */
export const createOverviewPresetAction = (ports) => ({
  /** @param {Event} [event] The button's click. */
  applyOverviewPreset: async (event) => {
    const busy = ports.busy();
    if (busy) return busy;
    const drawing = ports.shownDrawing();
    const settings = ports.draftSettings(overviewPreset(drawing.mode).configOverrides, drawing.mode, drawing.adv);
    const planned = { ...drawing, form: plainCopy(drawing.form), adv: plainCopy(drawing.adv),
      circularConservation: plainCopy(drawing.circularConservation) };
    writeOverview(planned, ports.rebuildCircularStack, settings);
    const changed = changedFields(drawing, planned);
    if (!changed.length) return void ports.showNotice({ text: () => t('The settings are already Overview\'s; nothing changed.'), items: [] });
    // Read before the receipt's question: once the click's dispatch has ended, the event names no control.
    const control = /** @type {LayoutControl | null} */ (event?.currentTarget ?? null);
    if (replacesPlacedStack(drawing, changed) && await ports.askChoice(placedStackQuestion()) !== 'apply') return 'cancel';
    return applyOverview(ports, drawing, settings, changed.map((key) => PART_WORDS[key]).filter(Boolean), control);
  }
});
