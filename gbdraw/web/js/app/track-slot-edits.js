// @ts-check
// R10, Q3, R13: a track stack editor routes each of its edits of a feature-slot
// input through `changeTrackLayout`, the feature placement owner's transition
// that the composition root injects as a port. A DOM event the template passes
// last names the control for Cancel and focus (its listener's element, not an
// icon inside a button); the edit itself runs without the event.
/** @import { AskChoice } from './app-messages.js' */
/** @import { DepthSourceLoss } from '../services/depth-track-state.js' */
/** @import { AnnotationSetRow } from '../services/drawing/annotation-sets.js' */
/** @import { DrawingState } from '../state.js' */
import { annotationRowSetId, annotationSetForNewRow, annotationSetIdsOf, overlayRowsReaching, trackStackPlacedByRowEdit } from '../services/track-slot-validation.js';
import { joinSentences, listText, msg, numberText, t, tn } from '../utils/i18n.js';

/**
 * The edited checkbox, select, or button, with the members the placement owner reads; it names the
 * control with `describeControl` (utils/control-description.js).
 * @typedef {HTMLElement & { type?: string, checked?: boolean }} LayoutControl
 */

/**
 * R10: the feature placement owner's transition for an edit of a draft
 * feature-slot input. It runs `apply` (and may ask before keeping it) and
 * returns what `apply` returns, a busy outcome, or `false` while the user is asked.
 * @typedef {(apply: () => any, control?: LayoutControl | null) => any} ChangeTrackLayout
 */

/**
 * The Legend port a stack edit runs in: a drawn track the edit hides or shows
 * again takes its Legend rows with it (R2, OV-1198).
 * @typedef {<T>(change: () => T) => T} ChangeTrackVisibility
 */

/**
 * The port a track stack editor passes to `featureSlotEdits`: each stack edit
 * (add, renderer change, enable, disable, remove, stack switch) runs in the
 * Legend port once. The port wraps the whole layout transition, so an edit
 * whose lane check restores the inputs and asks retires nothing; the edit that
 * the Reset choice of that dialog applies later runs in the port on its own,
 * inside the Reset's History step.
 * @param {ChangeTrackLayout} changeTrackLayout
 * @param {ChangeTrackVisibility} changeTrackVisibility
 * @param {() => void} [restoreAsked] Puts back what `apply` wrote beyond the inputs the transition restores when it
 *   asks (it returns `false`); it runs inside the Legend port, so the port compares the hidden rows of the drawing as
 *   it was and an edit that asks changes no Legend row.
 * @returns {ChangeTrackLayout}
 */
export const trackLayoutWithVisibility = (changeTrackLayout, changeTrackVisibility, restoreAsked = () => {}) => (apply, control) => {
  let inTransition = true;
  try {
    return changeTrackVisibility(() => {
      const result = changeTrackLayout(() => (inTransition ? apply() : changeTrackVisibility(apply)), control);
      if (result === false) restoreAsked();
      return result;
    });
  } finally {
    inTransition = false;
  }
};

/**
 * @template {Record<string, (...args: any[]) => any>} Actions
 * @param {ChangeTrackLayout} changeTrackLayout
 * @param {Actions} actions
 * @returns {Actions} The same names; each takes the optional trailing DOM event as well.
 */
export const featureSlotEdits = (changeTrackLayout, actions) => /** @type {Actions} */ (Object.fromEntries(
  Object.entries(actions).map(([name, action]) => [name, (...args) => {
    const event = typeof Event === 'function' && args.at(-1) instanceof Event ? args.pop() : null;
    return changeTrackLayout(() => action(...args), event?.currentTarget);
  }])
));

/**
 * What an edit of stack rows is compared on: every field of the rows, so an edit that wrote them as they were (the
 * same value, a refused entry) is no edit.
 * @param {unknown} rows A row, or a stack's rows.
 */
const stackContent = (rows) => JSON.stringify(rows ?? null);

/**
 * The row setters of a track stack editor whose write no `change` of the row's group follows (OV-3926): a clear-color
 * button and the Linear row switch, whose confirmed question writes after its `change`. A field that a `change` follows
 * places the stack through its row group instead (`stackRowEdits`), which compares the rows of the whole edit, so a value
 * typed and typed back places nothing. Each setter takes the row first; when it changed the row, `rowEdited` places the
 * stack (`trackStackPlacedByRowEdit`), so Use custom stack turned on keeps the edit. A setter that wrote nothing (a
 * Session operation runs, the same value) places nothing.
 * @template {Record<string, (slot: never, ...args: never[]) => unknown>} Setters
 * @param {() => void} rowEdited The editor's hook for an edit of a row of its stack.
 * @param {Setters} setters
 * @returns {Setters} The same names and signatures.
 */
export const placingRowSetters = (rowEdited, setters) => /** @type {Setters} */ (/** @type {unknown} */ (Object.fromEntries(
  Object.entries(setters).map(([name, setter]) => [name, (/** @type {unknown} */ slot, /** @type {unknown[]} */ ...args) => {
    const before = stackContent(slot);
    const outcome = /** @type {(slot: unknown, ...args: unknown[]) => unknown} */ (setter)(slot, ...args);
    if (stackContent(slot) !== before) rowEdited();
    return outcome;
  }])
)));

/** `Event.CAPTURING_PHASE`, read without the DOM's `Event`. */
const CAPTURING_PHASE = 1;
/**
 * The listener of a stack row's group (index.html) for every field of the row that a `change` follows (`v-model` on the
 * row, and the row setters its fields call on `input` or `change`): the capture of the group's first `input` or `change`
 * keeps the stack's rows, and the bubbling `change` calls `rowEdited` only when the rows differ from those, so a refused
 * entry, a value typed back, and a row switch that asks first (the step of its answer places the stack) place nothing
 * (OV-3926). A `focusout` that takes the focus from the field forgets an input that ended without a change. The
 * `change` bubbles to the group before the History input adapter's root listener commits, so the placing is in the
 * edit's History step.
 * @param {() => unknown} rows The shown stack's rows.
 * @param {(event: Event) => void} rowEdited The editor's hook for an edit of a row of its stack.
 * @returns {(event?: Event) => void} The listener the group binds to capture `input` and `change`, bubbling `change`,
 *   and `focusout`.
 */
const rowGroupEdits = (rows, rowEdited) => {
  /** @type {WeakMap<EventTarget, string>} */
  const before = new WeakMap();
  return (event) => {
    const group = event?.currentTarget;
    if (!event || !group) return;
    if (event.type === 'focusout') {
      // A focusout while the field keeps focus (its window lost focus, as to a color picker of its own) ends no input.
      const field = /** @type {Element | null} */ (event.target);
      if (field?.ownerDocument.activeElement !== field) before.delete(group);
    } else if (event.eventPhase === CAPTURING_PHASE) {
      if (!before.has(group)) before.set(group, stackContent(rows()));
    } else if (event.type === 'change') {
      const kept = before.get(group);
      before.delete(group);
      if (kept !== stackContent(rows())) rowEdited(event);
    }
  };
};

/**
 * A mode's track stack as an edit of its rows places it (`stackRowEdits`).
 * @typedef {object} RowEditedStack
 * @property {'circular' | 'linear'} key The stack's mode.
 * @property {(drawing: DrawingState) => number} readsAs The index the mode's editor reads the drawing's rows about.
 * @property {(drawing: DrawingState, placed: Record<string, number>) => void} place The write of the settings that
 *   place the stack, which `stackRowEdits` runs in the feature placement transition. It lies in the mode's stack
 *   editor, the module whose writes of the track stack settings the R10 guard checks as the stack's own.
 */
/**
 * The hooks of an edit of a row of the shown stack (OV-3926), one rule for both modes. `rowEdited` places the stack
 * (`trackStackPlacedByRowEdit`): a stack nobody placed gets the Axis index its rows read as, in the feature placement
 * transition (R10); a placed stack is left as it is. The row setters that no `change` follows call it
 * (`placingRowSetters`). `rowGroupEvent` is the listener of a row's group (index.html): it calls `rowEdited` when an
 * edit of the row's fields changed the stack's rows (`rowGroupEdits`).
 * @param {ChangeTrackLayout} changeTrackLayout
 * @param {() => DrawingState | null} shownDrawing The shown drawing of the mode, or null.
 * @param {RowEditedStack} stack
 */
export const stackRowEdits = (changeTrackLayout, shownDrawing, { key, readsAs, place }) => {
  /** @param {Event} [event] The change of the row's group; its element names the control. */
  const rowEdited = (event) => {
    const drawing = shownDrawing();
    const placed = drawing && trackStackPlacedByRowEdit(drawing.adv, key, () => readsAs(drawing));
    if (placed) changeTrackLayout(() => place(drawing, placed), /** @type {HTMLElement | null} */ (event?.currentTarget ?? null));
  };
  return { rowEdited, rowGroupEvent: rowGroupEdits(() => shownDrawing()?.adv[`${key}_track_slots`], rowEdited) };
};

/**
 * A stack row as a hide reads and turns it off: its slot id (a normalized row's, always text) and its switch.
 * @typedef {{ id: string, enabled?: unknown }} SwitchedTrackRow
 */
/**
 * The texts of a question: its title and action, one whole sentence each, say
 * what happens to the track and to the rows that reach it.
 * @typedef {{ title: string, description?: string, action: string, keep: string }} TrackHideQuestionText
 */
/**
 * @typedef {object} TrackHide
 * @property {() => readonly SwitchedTrackRow[]} rows The draft stack's rows, read at the question and at the answer.
 * @property {'circular' | 'linear'} mode The stack's mode.
 * @property {ReadonlySet<string>} hiding The slot ids of the rows the change removes or turns off.
 * @property {ReadonlySet<string>} [alsoOff] The slot ids of rows that turn off with the rows that reach them.
 * @property {(rows: readonly number[], turnedOff: ReadonlySet<string>) => TrackHideQuestionText} question The texts,
 *   from the row numbers and the slot ids of the rows the choice turns off.
 * @property {boolean} [asksAlone] Whether it asks also when no row reaches them (default: it does not).
 * @property {string} label The History step of the chosen change.
 * @property {() => boolean} unchanged Whether the draft is still as asked when the answer comes, beyond the stack's rows.
 * @property {(turnOffReaching: () => void) => unknown} apply The change, with the turning off of the rows that
 *   reach it, which it runs inside its own transition.
 */
/** @param {number} index A row's index in its stack. */
const trackRowName = (index) => t('Track row {row}', { row: index + 1 });
/**
 * The numbers of the rows a sentence acts on, as one list ("3 and 5"), each
 * written by `numberText` as `{row}` is. Each
 * sentence is one key that names the rows itself ("Turn off Track rows {rows}"),
 * with a form per count, so that a language writes "Track row" in the case and
 * number (the Polish few form, say) that sentence needs.
 * @param {readonly number[]} numbers
 */
export const trackRowNumbers = (numbers) => listText(numbers.map((number) => numberText(number)));
/**
 * Whether a stack still holds what a question was asked about, the same rows
 * (or set ids) in the same order: an answer to a stack that changed meanwhile
 * does nothing.
 * @param {readonly unknown[]} asked The entries when the question was asked.
 * @param {readonly unknown[]} now The entries at the answer.
 */
const sameEntries = (asked, now) => now.length === asked.length && now.every((row, index) => row === asked[index]);

/**
 * The sentence of a question about `count` rows, listed as its items, that start at or extend to a track the change
 * removes or turns off: they turn off too (`askTrackHide`, and a File card's Replace that removes Depth files).
 * @param {number} count
 */
export const reachingRowsText = (count) => tn(count,
  'This row starts at or extends to a track that this change removes or turns off. It is turned off too, as it cannot be drawn without that track.',
  'These rows start at or extend to a track that this change removes or turns off. They are turned off too, as they cannot be drawn without that track.');

/**
 * PD-OI-104 scenario revisions 6 and 7: a change that removes or turns off
 * stack rows that other rows start at or extend to (`overlayRowsReaching`)
 * does not go ahead alone (a stack Generate refuses). It asks first: the
 * question names those rows as a refused Generate names a row ("Track row N",
 * with the row's slot id) and offers to make the change and turn them off as
 * one History step; Cancel changes nothing. Rows are found by slot id at the
 * answer, and the answer does nothing when the stack's rows, or the rows that
 * reach, are no longer those it asked about.
 * @param {{ askChoice: AskChoice, runUndoable: (label: string, fn: () => unknown) => unknown }} ports
 * @param {TrackHide} hide
 * @returns {Promise<unknown> | null} null when nothing asks: the caller makes the change itself.
 */
export const askTrackHide = ({ askChoice, runUndoable }, { rows, mode, hiding, alsoOff = new Set(), question, asksAlone = false, label, unchanged, apply }) => {
  const stack = [...rows()];
  const reaching = overlayRowsReaching(stack, mode, hiding);
  if (!asksAlone && reaching.length === 0) return null;
  const reachingIds = new Set(reaching.map((index) => stack[index].id));
  const ids = new Set([...reachingIds, ...alsoOff]);
  const asked = () => {
    const now = rows();
    const reachingNow = overlayRowsReaching(now, mode, hiding);
    return sameEntries(stack, now)
      && reachingNow.length === reachingIds.size && reachingNow.every((index) => reachingIds.has(now[index].id));
  };
  const own = question(stack.flatMap((row, index) => (ids.has(row.id) ? [index + 1] : [])), ids);
  const reach = reaching.length === 0 ? '' : reachingRowsText(reaching.length);
  return askChoice({
    title: own.title,
    description: joinSentences(...[own.description ?? '', reach].filter(Boolean)),
    items: reaching.map((index) => trackRowItem(index, stack[index].id)),
    actions: [{ id: 'hide', label: own.action, tone: 'primary' }],
    cancelLabel: own.keep
  }).then((choice) => (choice === 'hide' && asked() && unchanged()
    ? runUndoable(label, () => apply(() => rows().forEach((row) => { if (ids.has(row.id)) row.enabled = false; })))
    : false));
};

/**
 * What the composition root gives a stack edit that asks: `rows` is the shown drawing's stack, and `annotationSets`
 * the shown drawing's Region Annotation sets.
 * @template {SwitchedTrackRow} Row
 * @typedef {{ askChoice: AskChoice, runUndoable: (label: string, fn: () => unknown) => unknown,
 *   busy: () => unknown, rows: () => readonly Row[], mode: 'circular' | 'linear',
 *   annotationSets: () => readonly AnnotationSetRow[] }} AskingStackPorts
 */

/**
 * PD-OI-104 scenario revisions 6 and 7: the ports of the shown drawing's stacks through which a row's own switch, a
 * row's Remove, the removal of a Depth file or series, and the removal of a feature density track ask before they
 * take out of the shown stack a row that other rows start at or extend to (Add track: OV-3153). `askingStackPorts`
 * gives a stack's ports by its draft key; `askingRowSwitch` and `askingRowRemoval` wrap an editor's switch and Remove.
 * @param {{ askChoice: AskChoice, runUndoable: (label: string, fn: () => unknown) => unknown, busy: () => unknown,
 *   shownDrawing: () => DrawingState }} ports
 */
export const createAskingStackPorts = ({ askChoice, runUndoable, busy, shownDrawing }) => {
  /** @param {'circular_track_slots' | 'linear_track_slots'} slotsKey @returns {AskingStackPorts<SwitchedTrackRow>} */
  const askingStackPorts = (slotsKey) => ({
    askChoice, runUndoable, busy, annotationSets: () => shownDrawing().annotationSets,
    rows: () => /** @type {readonly SwitchedTrackRow[]} */ (shownDrawing().adv[slotsKey]),
    mode: slotsKey === 'circular_track_slots' ? 'circular' : 'linear'
  });
  return {
    askingStackPorts,
    /** @template {SwitchedTrackRow} Row @param {(slot: Row | null | undefined, enabled: unknown, turnOffReaching?: (() => void) | Event) => unknown} setEnabled @param {'circular_track_slots' | 'linear_track_slots'} slotsKey */
    askingRowSwitch: (setEnabled, slotsKey) => askingTrackRowSwitch(/** @type {AskingStackPorts<Row>} */ (askingStackPorts(slotsKey)), setEnabled),
    /** @param {(index: unknown, turnOffReaching?: (() => void) | Event) => unknown} removeRow @param {'circular_track_slots' | 'linear_track_slots'} slotsKey */
    askingRowRemoval: (removeRow, slotsKey) => askingTrackRowRemoval(askingStackPorts(slotsKey), removeRow)
  };
};

/**
 * A stack row's own switch that asks before it turns off a drawn row other
 * rows start at or extend to, and turns them off with it (`askTrackHide`).
 * The composition root wraps each stack editor's switch with it.
 * @template {SwitchedTrackRow} Row
 * @param {AskingStackPorts<Row>} ports
 * @param {(slot: Row | null | undefined, enabled: unknown, turnOffReaching?: (() => void) | Event) => unknown} setEnabled
 *   The editor's switch, run in its stack edit transition.
 * @returns {(slot: Row | null | undefined, enabled: unknown, event?: Event) => unknown}
 */
export const askingTrackRowSwitch = ({ askChoice, runUndoable, busy, rows, mode }, setEnabled) => (slot, enabled, event) => {
  const drawn = () => Boolean(slot) && slot?.enabled !== false && !busy() && rows().includes(/** @type {Row} */ (slot));
  const asked = !enabled && drawn() ? askTrackHide({ askChoice, runUndoable }, {
    rows,
    mode,
    hiding: new Set([String(slot?.id)]),
    question: (numbers) => {
      const number = rows().indexOf(/** @type {Row} */ (slot)) + 1;
      const all = [number, ...numbers];
      return {
        title: t('Turn off Track row {row}?', { row: number }),
        action: tn(all.length, 'Turn off Track row {rows}', 'Turn off Track rows {rows}', { rows: trackRowNumbers(all) }),
        keep: t('Cancel')
      };
    },
    label: msg('Turn off track rows'),
    unchanged: drawn,
    apply: (turnOffReaching) => setEnabled(slot, false, turnOffReaching)
  }) : null;
  if (!asked) return setEnabled(slot, enabled, event);
  // The checkbox shows the row on until the choice.
  const box = /** @type {{ checked?: boolean } | null} */ (event?.target ?? null);
  if (box) box.checked = true;
  return asked;
};

/**
 * A stack row's Remove that asks before it removes a row other rows start at
 * or extend to, and turns them off with the removal (`askTrackHide`). The
 * composition root wraps each stack editor's Remove with it.
 * @template {SwitchedTrackRow} Row
 * @param {AskingStackPorts<Row>} ports
 * @param {(index: unknown, turnOffReaching?: (() => void) | Event) => unknown} removeRow
 *   The editor's Remove, run in its stack edit transition.
 * @returns {(index: unknown, event?: Event) => unknown}
 */
export const askingTrackRowRemoval = ({ askChoice, runUndoable, busy, rows, mode }, removeRow) => (index, event) => {
  const row = rows()[Number(index)];
  const asked = row && !busy() ? askTrackHide({ askChoice, runUndoable }, {
    rows,
    mode,
    hiding: new Set([row.id]),
    question: (numbers) => {
      const texts = { row: Number(index) + 1, rows: trackRowNumbers(numbers) };
      return {
        title: tn(numbers.length, 'Remove Track row {row} and turn off Track row {rows}?', 'Remove Track row {row} and turn off Track rows {rows}?', texts),
        action: tn(numbers.length, 'Remove Track row {row} and turn off Track row {rows}', 'Remove Track row {row} and turn off Track rows {rows}', texts),
        keep: t('Cancel')
      };
    },
    label: msg('Remove track row'),
    unchanged: () => !busy(),
    apply: (turnOffReaching) => removeRow(rows().indexOf(row), turnOffReaching)
  }) : null;
  return asked ?? removeRow(index, event);
};

/** @param {number} index A row's index in its stack. @param {string} id Its slot id. */
export const trackRowItem = (index, id) => t('{row} ({id})', { row: trackRowName(index), id });
/**
 * A row as a question that names several drawings names it: `trackRowItem` in its drawing (D-39).
 * @param {string} drawing The drawing's name as its tab shows it.
 * @returns {(index: number, id: string) => string}
 */
export const trackRowInDrawingItem = (drawing) => (index, id) => t('{row} in {drawing}', { row: trackRowItem(index, id), drawing });

/** A stack row as Add track reads it: its slot id, switch, renderer and params. @typedef {{ id: string, enabled?: unknown, renderer?: unknown, params?: unknown }} AnnotationAddRow */
/** The action id of the choice that adds a row drawing the set of this id again. */
const AGAIN_PREFIX = 'again:';
/**
 * Add track with the Annotations renderer (OV-3153, Owner D-60 of 2026-11-10):
 * the new row draws the first annotation set no row of the stack names
 * (`annotationSetForNewRow`, by set id). When every set already has a row it
 * asks what the new row draws: one set again, or no set yet (the row then asks
 * for one). A row turned off names its set too (it draws it once turned on);
 * the question says it is off, and claims no second drawing of a set whose
 * every row is off. It describes only the rows of the current sets: a row
 * whose set was removed draws nothing. The choice adds the row as one History step; Cancel adds
 * nothing.
 * The answer does nothing when the stack's rows or the sets are no longer
 * those it asked about. The composition root wraps each stack editor's Add
 * track with it.
 * @template {SwitchedTrackRow & AnnotationAddRow} Row
 * @param {AskingStackPorts<Row>} ports
 * @param {(renderer: string, setId: string | null, event?: Event) => unknown} add The editor's Add track, run in its
 *   stack edit transition: a new Annotations row draws the set of `setId` ('' for none, null for the first set no row
 *   names); `event` names the control for the transition's own question.
 * @returns {(renderer: string, event?: Event) => unknown}
 */
export const askingAnnotationTrackAdd = ({ askChoice, runUndoable, busy, rows, annotationSets: sets }, add) => (renderer, event) => {
  const stack = [...rows()];
  const setIds = annotationSetIdsOf(sets());
  if (renderer !== 'annotations' || busy() || setIds.length === 0 || annotationSetForNewRow(stack, sets()) !== null) {
    return add(renderer, null, event);
  }
  /** @type {Set<string>} The sets a row that is on draws. */
  const drawnSets = new Set();
  const named = stack.flatMap((row, index) => {
    const setId = annotationRowSetId(row);
    if (!setIds.includes(setId)) return [];
    const texts = { row: trackRowItem(index, row.id), set: setId };
    if (row.enabled === false) return [t('{row} names {set} but is turned off.', texts)];
    drawnSets.add(setId);
    return [t('{row} draws {set}.', texts)];
  });
  return askChoice({
    title: t('Every annotation set already has a row'),
    description: joinSentences(...named, t('Choose what the new Annotations row draws.')),
    actions: [
      ...setIds.map((setId) => ({
        id: `${AGAIN_PREFIX}${setId}`, label: t('Draw {set} again', { set: setId }),
        detail: drawnSets.has(setId) ? t('A second row draws {set}; the figure shows it twice.', { set: setId }) : t('A second row draws {set}.', { set: setId }),
        icon: 'ph-copy'
      })),
      { id: 'unset', label: t('Add a row without a set'), detail: t('Choose the set later in the new row.'), icon: 'ph-plus' }
    ]
  }).then((choice) => {
    const asked = sameEntries(stack, rows()) && sameEntries(setIds, annotationSetIdsOf(sets()));
    const setId = choice === 'unset' ? '' : (choice.startsWith(AGAIN_PREFIX) ? choice.slice(AGAIN_PREFIX.length) : null);
    if (!asked || setId === null || (setId !== '' && !setIds.includes(setId))) return false;
    return runUndoable(msg('Add track'), () => add(renderer, setId));
  });
};

/**
 * @typedef {object} TrackSourceRemoval
 * @property {'depth-file' | 'depth-series' | 'linear-file' | 'comparison' | 'feature-density-track'} kind What goes: a
 *   Depth file, a whole Depth series, a Linear File with the Depth files it holds, a comparison source, or a feature
 *   density track with its rows.
 * @property {number} [series] The Depth series' index, of a `depth-series`.
 * @property {string} [track] The feature density track's id, of a `feature-density-track`.
 * @property {DepthSourceLoss} loss What it does to the stack (depth-track-state.js).
 * @property {() => readonly unknown[]} sources What the removal reads, compared by identity at the answer.
 * @property {string} label The History step of the chosen removal.
 * @property {(turnOffReaching: () => void) => unknown} apply The removal, with the turning off of the rows that reach what leaves.
 */
/**
 * The sentence of a question whose answer leaves Depth series with no file (`series`, each as the question names
 * it): Generate then asks for a file or the series' removal. A Depth source removal and a File card's Replace
 * (`createCircularSourceReplacementQuestion`) say it.
 * @param {readonly string[]} series
 * @returns {string}
 */
export const emptyDepthSeriesText = (series) => tn(series.length,
  'Depth series {series} stays empty, and Generate will ask for a file or its removal.',
  'Depth series {series} stay empty, and Generate will ask for a file or their removal.',
  { series: listText(series) });

/**
 * What a removal of Depth files (`loss`) does to the rows of `stack` beyond the rows that leave with their files, the
 * one reading of it: a Depth row left on with no file that another row reaches turns off (`alsoOff`), as does every
 * row that starts at or extends to a row that leaves or turns off (`reaching`, by place in `stack`); `emptySeries`
 * are the Depth series then left with no file while the drawing draws Depth, and `staying` names the Depth rows that
 * stay in the stack turned off and `reachingItems` the rows that reach, each as `nameRow` names it (`trackRowItem`;
 * `trackRowInDrawingItem` in a question that names several drawings). A Depth source removal
 * (`askTrackSourceRemoval`) and a File card's Replace that removes Depth files
 * (`createCircularSourceReplacementQuestion`) read it; `depthLossSentences` says it.
 * @param {readonly SwitchedTrackRow[]} stack @param {'circular' | 'linear'} mode @param {DepthSourceLoss} loss
 * @param {(index: number, id: string) => string} [nameRow]
 * @returns {{ alsoOff: Set<string>, reaching: number[], reachingItems: string[], turnedOff: Set<string>,
 *   emptySeries: readonly number[], staying: string[] }}
 */
export const depthLossOutcome = (stack, mode, loss, nameRow = trackRowItem) => {
  const alsoOff = new Set([...loss.stayingOn].filter((id) => overlayRowsReaching(stack, mode, new Set([id])).length > 0));
  const reaching = overlayRowsReaching(stack, mode, new Set([...loss.leaving, ...alsoOff]));
  const turnedOff = new Set([...reaching.map((index) => String(stack[index].id)), ...alsoOff]);
  return {
    alsoOff, reaching, turnedOff,
    reachingItems: reaching.map((index) => nameRow(index, stack[index].id)),
    emptySeries: loss.emptySeries(turnedOff),
    staying: stack.flatMap((row, index) => (alsoOff.has(String(row.id)) ? [nameRow(index, row.id)] : []))
  };
};
/**
 * The ordinal of a Depth series as the page shows it, its one owner: "#1,000" (numberText), or "#1,000 in Drawing 2"
 * in a question that names several drawings. The Depth panels' series headings (index.html, beside the series' name,
 * depth-tracks.js `depthSeriesName`), Remove Depth file (`askTrackSourceRemoval`) and a File card's Replace
 * (`createCircularSourceReplacementQuestion`) show it. Generate's refusal of a series with no file
 * (run-analysis.js) writes "#n" ungrouped on purpose: error-normalization.js reads that message as data and shows
 * it as "Depth series {series}", a translated sentence that groups the number.
 * @param {number} index The series' index. @param {string} [drawing] Its drawing's name as its tab shows it.
 * @returns {string}
 */
export const depthSeriesOrdinal = (index, drawing) => {
  const n = index + 1;
  return drawing === undefined ? `#${numberText(n)}` : t('#{n} in {drawing}', { n, drawing });
};
/**
 * The sentences of a question whose answer removes Depth files (`depthLossOutcome`): the Depth series it leaves with
 * no file (`emptySeries`, each as the question names it) and the Depth rows that stay turned off (`staying`).
 * @param {readonly string[]} emptySeries @param {readonly string[]} staying
 * @returns {string[]}
 */
export const depthLossSentences = (emptySeries, staying) => [
  emptySeries.length === 0 ? '' : emptyDepthSeriesText(emptySeries),
  staying.length === 0 ? '' : tn(staying.length,
    '{rows} has no Depth file left. It stays in the stack, turned off.',
    '{rows} have no Depth file left. They stay in the stack, turned off.',
    { rows: listText(staying) })
].filter(Boolean);

/**
 * The title and action of a removal's question.
 * @param {TrackSourceRemoval['kind']} kind @param {number} count How many rows it turns off.
 * @param {{ rows: string, series: number, id: string }} texts
 */
const trackSourceRemovalTexts = (kind, count, texts) => {
  if (kind === 'feature-density-track') {
    return {
      title: tn(count, 'Remove feature density track {id} and turn off Track row {rows}?', 'Remove feature density track {id} and turn off Track rows {rows}?', texts),
      action: tn(count, 'Remove feature density track {id} and turn off Track row {rows}', 'Remove feature density track {id} and turn off Track rows {rows}', texts)
    };
  }
  if (kind === 'depth-file') {
    return {
      title: tn(count, 'Remove the Depth file and turn off Track row {rows}?', 'Remove the Depth file and turn off Track rows {rows}?', texts),
      action: tn(count, 'Remove the Depth file and turn off Track row {rows}', 'Remove the Depth file and turn off Track rows {rows}', texts)
    };
  }
  if (kind === 'depth-series') {
    return {
      title: tn(count, 'Remove Depth series #{series} and turn off Track row {rows}?', 'Remove Depth series #{series} and turn off Track rows {rows}?', texts),
      action: tn(count, 'Remove Depth series #{series} and turn off Track row {rows}', 'Remove Depth series #{series} and turn off Track rows {rows}', texts)
    };
  }
  if (kind === 'linear-file') {
    return {
      title: tn(count, 'Remove the File and turn off Track row {rows}?', 'Remove the File and turn off Track rows {rows}?', texts),
      action: tn(count, 'Remove the File and turn off Track row {rows}', 'Remove the File and turn off Track rows {rows}', texts)
    };
  }
  return {
    title: tn(count, 'Remove the comparison source and turn off Track row {rows}?', 'Remove the comparison source and turn off Track rows {rows}?', texts),
    action: tn(count, 'Remove the comparison source and turn off Track row {rows}', 'Remove the comparison source and turn off Track rows {rows}', texts)
  };
};

/**
 * The removal of a source that asks when a row other rows start at or extend
 * to goes with it (`askTrackHide`). A Depth row that stays in the stack with no
 * file and that another row reaches turns off with those rows, so Generate
 * draws; one that no row reaches stays on, with its row issue. It writes
 * nothing before the answer, and the answer does nothing when the sources
 * changed meanwhile.
 * @template {SwitchedTrackRow} Row
 * @param {AskingStackPorts<Row>} ports
 * @param {TrackSourceRemoval} removal
 * @returns {Promise<unknown> | null} null when nothing asks: the caller removes it itself.
 */
export const askTrackSourceRemoval = ({ askChoice, runUndoable, busy, rows, mode }, { kind, series = 0, track = '', loss, sources, label, apply }) => {
  const asked = [...sources()];
  const { alsoOff, emptySeries, staying } = depthLossOutcome(rows(), mode, loss);
  return askTrackHide({ askChoice, runUndoable }, {
    rows,
    mode,
    hiding: new Set([...loss.leaving, ...alsoOff]),
    alsoOff,
    question: (numbers) => ({
      ...trackSourceRemovalTexts(kind, numbers.length, { rows: trackRowNumbers(numbers), series: series + 1, id: track }),
      description: joinSentences(...depthLossSentences(emptySeries.map((index) => depthSeriesOrdinal(index)), staying)),
      keep: t('Cancel')
    }),
    label,
    unchanged: () => {
      const now = sources();
      return !busy() && sameEntries(asked, now);
    },
    apply
  });
};
