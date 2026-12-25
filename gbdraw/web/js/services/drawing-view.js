// @ts-check
// The drawing a state-free service takes (R13: such a service never imports
// state.js). state.js's `DrawingState` must satisfy it: the History service
// is generic over the drawing its ports take, so the composition root's
// ports check that. The members a slice owns are that slice's read-only
// view, so the type checker rejects a write that does not go through the
// slice's writers; `slices` holds the handles the writers take. A setting no
// slice owns yet has the type its readers rely on, or `unknown` (state.js
// builds the settings with Vue's untyped `reactive`).
import { fillText, msg, t, tm } from '../utils/i18n.js';
/** @import { Ref } from '../utils/reactivity.js' */
/** @import { ModeProfileName } from '../mode-profiles.js' */
/** @import { LayoutPreferences } from './layout-preferences.js' */
/** @import { LinearComparisonPlan } from './linear-comparisons.js' */
/** @import { AnnotationSetsSlice, AnnotationSetsView } from './drawing/annotation-sets.js' */
/** @import { CanvasSlice, CanvasView } from './drawing/canvas.js' */
/** @import { ColorRulesSlice, ColorRulesView } from './drawing/color-rules.js' */
/** @import { FeatureEditsSlice, FeatureEditsView } from './drawing/feature-edits.js' */
/** @import { GroupNamesSlice, GroupNamesView } from './drawing/group-names.js' */
/** @import { InputsSlice, InputsView } from './drawing/inputs.js' */
/** @import { LabelTablesSlice, LabelTablesView } from './drawing/label-tables.js' */
/** @import { PaintSlice, PaintView } from './drawing/paint.js' */
/** @import { PaletteSlice, PaletteView } from './drawing/palette.js' */
/** @import { SettingsSlice } from './drawing/settings.js' */
/** @import { VisibilityRulesSlice, VisibilityRulesView } from './drawing/visibility-rules.js' */

/**
 * The identity of a drawing, its key in `state.drawings`. A drawing's mode is
 * its `mode` member: code never reads a mode from an ID. Until a project holds
 * several drawings of one mode, each mode has one drawing, whose ID is the
 * mode's name; `allocateDrawingId` is the one constructor of an ID. The brand
 * keeps a mode from standing in for an ID unnoticed.
 * @typedef {string & { readonly __drawingId: true }} DrawingId
 */
/**
 * A drawing's identity members, constant: its ID and its diagram mode.
 * @typedef {{ readonly id: DrawingId, readonly mode: ModeProfileName }} DrawingIdentity
 */

/**
 * The handles of a drawing's slices.
 * @typedef {{
 *   readonly visibilityRules: VisibilityRulesSlice,
 *   readonly colorRules: ColorRulesSlice,
 *   readonly palette: PaletteSlice,
 *   readonly labelTables: LabelTablesSlice,
 *   readonly annotationSets: AnnotationSetsSlice,
 *   readonly groupNames: GroupNamesSlice,
 *   readonly canvas: CanvasSlice,
 *   readonly featureEdits: FeatureEditsSlice,
 *   readonly paint: PaintSlice,
 *   readonly settings: SettingsSlice,
 *   readonly inputs: InputsSlice
 * }} DrawingSlices
 */

/**
 * The settings members of a drawing that typed modules read; the others are
 * not typed here yet. The settings slice (drawing/settings.js) installs,
 * captures, and resets all of its members; their controls write them
 * (plan-r2 §13 item 3).
 * @typedef {object} DrawingSettings
 * @property {unknown} form
 * @property {unknown} adv
 * @property {unknown} losat
 * @property {Ref<string>} losatProgram
 * @property {LinearComparisonPlan} linearComparisonPlan
 * @property {LayoutPreferences} layoutPreferences
 * @property {Ref<boolean>} linearTypographyLinked
 */

/**
 * @typedef {DrawingIdentity & VisibilityRulesView & ColorRulesView & PaletteView & LabelTablesView & AnnotationSetsView
 *   & GroupNamesView & CanvasView & FeatureEditsView & PaintView & DrawingSettings & InputsView
 *   & { readonly slices: DrawingSlices }} DrawingView
 */

/**
 * The ID a new drawing of `mode` gets beside `takenIds`: the mode when free,
 * else `<mode>-<n>` with the smallest free n >= 2 (B2-D4). Python's
 * `gbdraw.session_drawings.allocate_drawing_id` takes the same rule; both read
 * the `ids` vectors of `tests/fixtures/sessions/drawings-vectors.json`.
 * @param {ModeProfileName} mode
 * @param {Iterable<string>} takenIds
 * @returns {DrawingId}
 */
export const allocateDrawingId = (mode, takenIds) => {
  const taken = new Set(takenIds);
  let id = String(mode);
  for (let number = 2; taken.has(id); number += 1) id = `${mode}-${number}`;
  return /** @type {DrawingId} */ (id);
};

// The name of each mode's first drawing (Python's `DRAWING_NAMES`), stored in English; the mode's catalog key, by
// which the drawing bar and the Load rows show a default name in the UI language (`shownDrawingName`).
/** @type {Readonly<Record<ModeProfileName, string>>} */
const MODE_DRAWING_NAMES = Object.freeze({ circular: msg('Circular'), linear: msg('Linear') });

/**
 * The name a new drawing gets: its mode's name, followed by its ID's number
 * for a second drawing of the mode (`linear-2` is "Linear 2"). Python's
 * `gbdraw.session_drawings.allocate_session_drawing` takes the same rule; both
 * read the `names.defaults` vectors of
 * `tests/fixtures/sessions/drawings-vectors.json`. `shownDrawingName` passes
 * `modeName` in the UI language to show a default name.
 * @param {ModeProfileName} mode
 * @param {DrawingId} drawingId
 * @param {string} [modeName] the mode's name, by default as a Session stores it
 * @returns {string}
 */
export const defaultDrawingName = (mode, drawingId, modeName = MODE_DRAWING_NAMES[mode]) => {
  const number = String(drawingId).slice(String(mode).length + 1);
  return modeName + (number ? ` ${number}` : '');
};

/**
 * A mode's name in the UI language ("Linear" is "直鎖状" in Japanese), as the
 * drawing bar shows it.
 * @param {ModeProfileName} mode
 * @returns {string}
 */
export const shownModeName = (mode) => tm(MODE_DRAWING_NAMES[mode]);

/**
 * A drawing's name as the drawing bar shows it (OV-2477): the default name of
 * its ID ("Circular", "Linear 2") in the UI language, any other name as stored
 * ("Linear 2" held by the drawing `linear` is not its default). A default name
 * stays stored in English: the stored name is what Load, Save and
 * `distinctDrawingNames` read. The tab's label, a copy's name and every Load
 * row that names a drawing read it here.
 * @param {{ readonly id: DrawingId, readonly name: string }} drawing @param {ModeProfileName} mode
 * @returns {string}
 */
export const shownDrawingName = ({ id, name }, mode) => (
  name === defaultDrawingName(mode, id) ? defaultDrawingName(mode, id, shownModeName(mode)) : name
);

/**
 * A copy's name phrase in the UI language, stored as made (Owner D-35):
 * `number` 1 is the first copy ("<name> copy" in English), 2 and on the next
 * ones ("<name> copy 2"). A stored name is filled without the isolates a shown
 * text gets in a right-to-left language.
 * @param {string} name @param {number} number
 * @returns {string}
 */
const copyNamePhrase = (name, number) => (
  number > 1 ? fillText(t('{name} copy {number}'), { name, number }) : fillText(t('{name} copy'), { name })
);

/**
 * A copy's name (T-B4-5, OV-2477): the copy phrase of `name` with the number
 * 1, then 2 ..., the first that no name in `names` repeats under the rule of
 * `drawingNamesProblem`. `names` must pass that rule. Python names no copy, so
 * this rule has no twin.
 * @param {string} name @param {readonly string[]} names
 * @returns {string}
 */
export const copyDrawingName = (name, names) => {
  for (let number = 1; ; number += 1) {
    const candidate = copyNamePhrase(name, number);
    if (!drawingNamesProblem([...names, candidate])) return candidate;
  }
};

/**
 * The name a drawing of a project loads with, and the index of the earlier
 * drawing that keeps the name its stored name repeats (null when the drawing
 * keeps its name or its name is blank).
 * @typedef {{ readonly name: string, readonly keeper: number | null }} LoadedDrawingName
 */

/**
 * The names the drawings of a project load with (OV-4758): in order, each
 * drawing keeps its name unless that is blank or repeats an earlier drawing's
 * name as loaded under the rule of `drawingNamesProblem`; that earlier
 * drawing is the keeper. Such a drawing gets a new drawing's name
 * (`defaultDrawingName`) when its name is blank, else its name; when another
 * drawing's name repeats that one, the copy name of it (`copyDrawingName`)
 * that no other drawing's name repeats. A drawing's identity is its ID, which
 * no name changes.
 * @param {readonly { id: DrawingId, mode: ModeProfileName, name: string }[]} drawings
 * @returns {LoadedDrawingName[]}
 */
export const distinctDrawingNames = (drawings) => {
  const names = drawings.map(({ name }) => name);
  return drawings.map(({ id, mode, name }, index) => {
    if (!drawingNamesProblem(names.slice(0, index + 1))) return { name, keeper: null };
    // A blank name repeats no name: the rule finds it blank first.
    const keeper = names.slice(0, index).findIndex((other) => drawingNamesProblem([other, name]) === 'REPEATED_NAME');
    // The names the drawing's name may not repeat: the earlier drawings' names as loaded, then the later drawings'
    // names that keep, so a later drawing keeps a name of its own.
    const taken = names.reduce((kept, other, at) => (
      at === index || drawingNamesProblem([...kept, other]) ? kept : [...kept, other]), /** @type {string[]} */ ([]));
    const base = isBlankDrawingName(name) ? defaultDrawingName(mode, id) : name;
    names[index] = drawingNamesProblem([...taken, base]) ? copyDrawingName(base, taken) : base;
    return { name: names[index], keeper: keeper < 0 ? null : keeper };
  });
};

/**
 * Whether `name` is blank for a drawing (OV-4771): it holds only characters
 * that JavaScript's `trim` or Python's `str.strip` removes. JavaScript's set
 * (`\s`: white space, line terminators, U+FEFF) misses U+001C-U+001F and
 * U+0085, which Python's (category Zs and bidirectional classes WS, B and S)
 * holds; the class is the union, so a name Python finds blank is blank here.
 * @param {string} name
 * @returns {boolean}
 */
export const isBlankDrawingName = (name) => /^[\s\x1c-\x1f\x85]*$/u.test(name);

/**
 * A name's case fold for `drawingNamesProblem` (OV-4771): each code point
 * upper- then lower-cased by itself, repeated until nothing changes. By code
 * point, so no context (final sigma) changes it and two names that Python's
 * `str.casefold` makes equal code point by code point fold equal here; to a
 * fixed point, as U+1E9E folds to "ß" first and "ß" to "ss", as in Python.
 * @param {string} name
 * @returns {string}
 */
const foldDrawingName = (name) => {
  const folded = Array.from(name, (character) => character.toUpperCase().toLowerCase()).join('');
  return folded === name ? name : foldDrawingName(folded);
};

/**
 * Why `names` cannot name the drawings of a project, if they cannot: a blank
 * name (`isBlankDrawingName`), or two names that differ only in case
 * (`foldDrawingName`). Python owns the rule
 * (`gbdraw.session_drawings._identity_problem`, which Load of a Session in
 * Python and the command line applies); this twin refuses every list of names
 * Python refuses and a few more (for example a name of U+FEFF only is blank
 * here, not in Python), so the drawing bar's rename and Load rename at most
 * more names than Python would, and a Save is one Python reads. Both read the
 * `names.identities` vectors of `tests/fixtures/sessions/drawings-vectors.json`
 * (with U+001C, U+0085 and U+1E9E); the U+FEFF case, which Python admits, is
 * pinned in `tests/web/drawing-ids.test.mjs` alone. A later Unicode version
 * keeps the superset for new space separators (Zs is in `\s`) and new case
 * pairs; a new character of class WS, B or S outside Zs, or one whose case
 * fold is not its case mapping, would need adding here.
 * @param {readonly string[]} names
 * @returns {'BLANK_NAME' | 'REPEATED_NAME' | null}
 */
export const drawingNamesProblem = (names) => {
  if (names.some(isBlankDrawingName)) return 'BLANK_NAME';
  const folded = names.map(foldDrawingName);
  return new Set(folded).size === folded.length ? null : 'REPEATED_NAME';
};
