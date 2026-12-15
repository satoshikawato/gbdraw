// @ts-check
import { collectHistoryFileIds } from './history-files.js';
import {
  recordSessionLifecycleEvent,
  recordStructuralMetric
} from './runtime-test-hooks.js';
import { diagnosticError } from '../utils/error-normalization.js';
/** @import { DrawingId } from './drawing-view.js' */
/** @import { ControlDescription } from '../utils/control-description.js' */

// tests/web/history-inputs.test.mjs loads this module with its own imports
// only, so it declares the key marker of utils/i18n.js itself.
/** @param {string} text @returns {string} */
const msg = (text) => text;

const DEFAULT_MAX_ACTIONS = 30;
const DEFAULT_MAX_BYTES = 200 * 1024 * 1024;
// The Session availability wording for an edit still being applied.
const HISTORY_EDIT_BUSY = Object.freeze({
  status: 'busy',
  reason: msg('Applying an edit. Retry after the edit finishes.')
});

/**
 * @template T
 * @param {T} value
 * @returns {{ value: T }}
 */
const makeBox = (value) => ({ value });
/**
 * @param {Record<string, unknown>} value
 * @param {string} key
 */
const hasOwn = (value, key) => Object.prototype.hasOwnProperty.call(value, key);
/**
 * @param {unknown} value
 * @returns {value is Record<string, unknown>}
 */
const isPlainObject = (value) => (
  Boolean(value) && typeof value === 'object' && !Array.isArray(value)
);
/**
 * @template T
 * @param {T | PromiseLike<T>} value
 * @returns {value is PromiseLike<T>}
 */
const isPromiseLike = (value) => (
  Boolean(value) && typeof (/** @type {{ then?: unknown }} */ (value)).then === 'function'
);

/**
 * A deep copy of plain data, with the same shape.
 * @template T
 * @param {T} value
 * @returns {T}
 */
const cloneIntentValue = (value) => {
  if (Array.isArray(value)) return /** @type {T} */ (value.map((entry) => cloneIntentValue(entry)));
  if (!isPlainObject(value)) return value;
  return /** @type {T} */ (Object.fromEntries(
    Object.entries(value).map(([key, entry]) => [key, cloneIntentValue(entry)])
  ));
};

/**
 * @param {unknown} left
 * @param {unknown} right
 */
const sameJsonValue = (left, right) => {
  if (Object.is(left, right)) return true;
  if (typeof left !== typeof right) return false;
  if (left === null || right === null) return false;
  if (typeof left !== 'object') return false;
  return JSON.stringify(left) === JSON.stringify(right);
};

/**
 * The changes from `before` to `after`, by path: into plain objects, each array as one value. History's steps and a
 * Generate's ring adoption (`adoptCircularRingResult`) record what they changed with it.
 * @param {unknown} before
 * @param {unknown} after
 * @param {string[]} [path]
 * @param {HistoryIntentChange[]} [changes]
 * @returns {HistoryIntentChange[]}
 */
export const buildIntentPatch = (before, after, path = [], changes = []) => {
  if (Object.is(before, after)) return changes;

  const beforeObject = isPlainObject(before);
  const afterObject = isPlainObject(after);
  if (beforeObject && afterObject) {
    const keys = new Set([...Object.keys(before), ...Object.keys(after)]);
    keys.forEach((key) => {
      const beforeHas = hasOwn(before, key);
      const afterHas = hasOwn(after, key);
      if (!beforeHas || !afterHas) {
        changes.push({
          path: [...path, key],
          before: beforeHas ? cloneIntentValue(before[key]) : undefined,
          after: afterHas ? cloneIntentValue(after[key]) : undefined,
          beforeHas,
          afterHas
        });
        return;
      }
      buildIntentPatch(before[key], after[key], [...path, key], changes);
    });
    return changes;
  }

  if (!sameJsonValue(before, after)) {
    changes.push({
      path,
      before: cloneIntentValue(before),
      after: cloneIntentValue(after),
      beforeHas: true,
      afterHas: true
    });
  }
  return changes;
};

/**
 * A copy of `source` with the values of `changes` as they were before them (`undo`) or after them (`redo`).
 * @param {HistoryIntent | null | undefined} source
 * @param {readonly HistoryIntentChange[]} changes
 * @param {'undo' | 'redo'} direction
 * @returns {HistoryIntent}
 */
export const applyIntentPatch = (source, changes, direction) => {
  /** @type {HistoryIntent} */
  const target = cloneIntentValue(source || {});
  const valueKey = direction === 'undo' ? 'before' : 'after';
  const presentKey = direction === 'undo' ? 'beforeHas' : 'afterHas';

  changes.forEach((change) => {
    const path = Array.isArray(change.path) ? change.path : [];
    if (path.length === 0) return;
    let owner = target;
    for (let index = 0; index < path.length - 1; index += 1) {
      const key = path[index];
      if (!isPlainObject(owner[key]) && !Array.isArray(owner[key])) owner[key] = {};
      owner = owner[key];
    }
    const key = path[path.length - 1];
    if (!change[presentKey]) {
      delete owner[key];
    } else {
      owner[key] = cloneIntentValue(change[valueKey]);
    }
  });

  return target;
};

/**
 * The value at `path` in an intent, and whether it is present.
 * @param {HistoryIntent | null} intent
 * @param {readonly string[]} path
 * @returns {{ has: boolean, value: unknown }}
 */
const intentValueAt = (intent, path) => {
  /** @type {unknown} */
  let at = intent;
  for (const key of path) {
    if (!isPlainObject(at) || !hasOwn(at, key)) return { has: false, value: undefined };
    at = /** @type {Record<string, unknown>} */ (at)[key];
  }
  return { has: true, value: at };
};

/**
 * The changes of a step that `intent` still holds as the step left them
 * (`direction` leaves that side): what an Undo or Redo restores of a step
 * whose values a later step elsewhere may have changed again (OIC-030).
 * `editedPartOf` gives the part of a value a later edit changes (the intent
 * owner's `editedPartOf` port).
 * @param {HistoryIntent | null} intent
 * @param {readonly HistoryIntentChange[]} changes
 * @param {'undo' | 'redo'} direction
 * @param {IntentEditedPart} [editedPartOf]
 */
const changesAsLeft = (intent, changes, direction, editedPartOf = (_path, value) => value) => {
  const leaving = direction === 'undo' ? 'after' : 'before';
  return changes.filter((change) => {
    const { has, value } = intentValueAt(intent, change.path);
    return has === change[`${leaving}Has`]
      && (!has || sameJsonValue(editedPartOf(change.path, value), editedPartOf(change.path, change[leaving])));
  });
};

// OV-3606: the values of each project part that its last Undo or Redo kept
// because a later step of its drawing had changed them, as that traversal read
// them. A value that a later step set back to the one on the other side of
// the part matches that side, so the comparison alone would restore it on the
// next traversal; while it still holds what was kept, it stays kept.
/** @type {WeakMap<object, Map<HistoryIntentChange, { has: boolean, value: unknown }>>} */
const keptPartValues = new WeakMap();
/**
 * The changes of a project part (`part`, its `changes`) that an Undo or Redo
 * restores in a drawing whose intent is `intent`: those `changesAsLeft` finds,
 * less those the part's last traversal kept and `intent` still holds as kept.
 * @param {{ changes?: readonly HistoryIntentChange[] }} part
 * @param {HistoryIntent | null} intent
 * @param {'undo' | 'redo'} direction
 * @param {IntentEditedPart} [editedPartOf]
 */
const projectPartChanges = (part, intent, direction, editedPartOf) => {
  const changes = part.changes || [];
  const kept = keptPartValues.get(part);
  const stillKept = (/** @type {HistoryIntentChange} */ change) => {
    const was = kept?.get(change);
    const now = intentValueAt(intent, change.path);
    return was !== undefined && was.has === now.has && sameJsonValue(was.value, now.value);
  };
  const restored = changesAsLeft(intent, changes, direction, editedPartOf).filter((change) => !stillKept(change));
  keptPartValues.set(part, new Map(changes.filter((change) => !restored.includes(change))
    .map((change) => [change, intentValueAt(intent, change.path)])));
  return restored;
};

/** @param {Record<string, unknown>} event */
const emitHistoryDiagnostic = (event) => {
  const callback = globalThis.__GBDRAW_TEST_HOOKS__?.onHistoryDiagnostic;
  if (typeof callback !== 'function') return;
  try {
    callback(event);
  } catch (_error) {
    // Test instrumentation is observational and must not own application behavior.
  }
};

/**
 * The artifact a generated-artifact handle names: its fingerprint and compact
 * signature. A held figure names the Result array it holds (`key`); another
 * handle without a fingerprint names only itself.
 * @param {{ identity?: { fingerprint?: string, compactSignature?: string }, key?: unknown }} handle
 * @returns {unknown}
 */
const artifactRetentionKey = (handle) => {
  const identity = handle?.identity;
  return identity?.fingerprint
    ? `${identity.fingerprint}\u0000${identity.compactSignature ?? ''}`
    : handle.key ?? handle;
};

/**
 * Whether two handles name the same generated artifact: the one comparison
 * (OV-2208), read from the key that also counts their bytes. A handle without
 * a fingerprint is never the same as another.
 * @param {{ identity?: { fingerprint?: string, compactSignature?: string } }} before
 * @param {{ identity?: { fingerprint?: string, compactSignature?: string } }} after
 * @returns {boolean}
 */
const sameGeneratedArtifact = (before, after) => (
  Boolean(before?.identity?.fingerprint) && artifactRetentionKey(before) === artifactRetentionKey(after)
);

/**
 * The bytes the handles retain, each artifact once (`artifactRetentionKey`) at
 * the most any of its handles retains (OV-112, OV-2210): the one count of
 * artifact bytes, for one History and for the shared budget.
 * @param {Iterable<HistoryArtifactHandle>} handles
 * @returns {number}
 */
const uniqueArtifactBytes = (handles) => {
  /** @type {Map<unknown, number>} */
  const bytesByKey = new Map();
  for (const handle of handles) {
    const key = artifactRetentionKey(handle);
    const bytes = Number(handle?.retainedBytes) || 0;
    if (!((bytesByKey.get(key) ?? -1) >= bytes)) bytesByKey.set(key, bytes);
  }
  let total = 0;
  bytesByKey.forEach((bytes) => { total += bytes; });
  return total;
};

/** @param {HistoryCheckpoint | null | undefined} checkpoint */
const checkpointSvgBytes = (checkpoint) => (
  Array.isArray(checkpoint?.results)
    ? checkpoint.results.reduce(
        (/** @type {number} */ total, /** @type {{ content?: unknown } | null | undefined} */ result) =>
          total + String(result?.content || '').length * 2,
        0
      )
    : 0
);

/**
 * What one History step captures about the intent: the intent, its signature, and the files it names.
 * @typedef {{ intent: HistoryIntent, signature: string, fileIds: Set<string> }} IntentRecord
 * @typedef {{ checkpoint: HistoryCheckpoint, signature: string, byteSize: number, fileIds: Set<string>, drawn?: boolean }} CheckpointRecord
 *   `drawn`: whether the figure is the one its state draws, so that restoring it needs no automatic rerender
 *   (D-24 (OV-731)): read from the drawing's figure as the side is captured (`figureDrawn`), and unset when no
 *   reader is registered.
 * @typedef {{ enabled: boolean, value: unknown }} ReplacementIntentCheckpoint
 *   The intent a replacement step also restores (`value` is the caller's own capture).
 * @typedef {ControlDescription} HistoryStepDetail
 *   What the History list shows of a step beside its label (PD-OI-112): the name of the control the
 *   step changed and the value it set, read when the step ended (`describeControl`). A step without
 *   `name` is shown by its label.
 * @typedef {{
 *   type: 'intent', label: string, changes: HistoryIntentChange[], byteSize: number, fileIds: Set<string>, sequence?: number,
 *   session?: IntentEntry, detail?: HistoryStepDetail, figureMark?: EndedStepFigureMark, figures?: HeldFigureSides
 * }} IntentEntry
 *   `figureMark` and `figures`: what an intent step knew of its drawing's figure, and the figures its sides hold
 *   (OV-2436; `createStepFigures`).
 * @typedef {{ serial: number, epoch: number, drawn: boolean | undefined }} StepFigureMark
 *   An intent step's number as it began (`intentStepSerial`), the count of figure replacements as it began, and
 *   whether its figure was then the one its state draws (`figureDrawn`).
 * @typedef {StepFigureMark & { ended: number }} EndedStepFigureMark
 *   The mark of a step that ended, with its number as it ended.
 * @typedef {{ before?: HeldFigure, after?: HeldFigure }} HeldFigureSides
 * @typedef {{ slot: object, key: object, committed: unknown, drawn: boolean | undefined, retainedBytes: number }} HeldFigure
 *   A figure an intent step side shows, by reference: the shown drawing's artifact (`slot`, the snapshot service's),
 *   the committed Session it was drawn from (compared by reference), whether it is the one its side's state draws
 *   (as a checkpoint side's `drawn`), and its bytes, which the shared budget counts once per `key` (the Result array
 *   it holds) with the generated artifacts (`uniqueArtifactBytes`).
 * @typedef {object} HeldFigurePort
 *   What History asks of the snapshot service for held figures (OV-2436).
 * @property {(role: 'replaced' | 'drawn') => Omit<HeldFigure, 'drawn'>} capture The shown drawing's figure now: the one a
 *   rerender replaces, or the one it drew, as its Legend is read (before an edit made while it ran is shown on it).
 * @property {(figure: HeldFigure) => boolean} usable Whether `figure` can show the shown drawing's state now: it is the
 *   shown drawing's, drawn from the committed Session now, and not the figure shown.
 * @property {(figure: HeldFigure, restoreIntent: () => Promise<unknown>) => Promise<void>} show Shows `figure`: the
 *   shown Result leaves, `restoreIntent` restores the step's intent, and the figure arrives with the displayed Result
 *   index kept (clamped to its Results) and shows the intent once.
 * @typedef {{
 *   type: 'checkpoint', label: string, before: CheckpointRecord, after: CheckpointRecord, byteSize: number,
 *   fileIds: Set<string>, sequence?: number, changes?: HistoryIntentChange[], session?: IntentEntry
 * }} CheckpointEntry
 *   `changes`: the intent values the step changed, kept by a part of a project step (`takeEntry`).
 * @typedef {{
 *   type: 'artifact-replacement',
 *   label: string,
 *   before: HistoryArtifactHandle,
 *   after: HistoryArtifactHandle,
 *   byteSize: number,
 *   fileIds: Set<string>,
 *   sequence?: number,
 *   session?: IntentEntry,
 *   intentCheckpoint?: {
 *     before: ReplacementIntentCheckpoint,
 *     after: ReplacementIntentCheckpoint,
 *     restore: HistoryStepBase['restoreIntentCheckpoint']
 *   }
 * }} ArtifactReplacementEntry
 * @typedef {{
 *   type: 'command', label: string, apply: () => unknown, revert: () => unknown, byteSize: number, fileIds: Set<string>,
 *   sequence?: number, session?: IntentEntry
 * }} CommandEntry
 * @typedef {IntentEntry | CheckpointEntry | ArtifactReplacementEntry | CommandEntry} HistoryEntry
 *   One Undo or Redo step. `sequence`: the order in which the router's steps ended (D-15-52).
 *   `session`: the Session-level values the step changed with this drawing's (D-15-53), restored with it.
 * @typedef {{ noop?: boolean, label?: string, apply: () => unknown, revert: () => unknown, estimateBytes?: () => number, metadata?: unknown }} UndoableCommand
 *   A reversible command; `apply` or `revert` returning `false` means it did not run.
 * @typedef {{
 *   capture(context: { phase: 'before' | 'after' }): unknown,
 *   restore(checkpoint: unknown): unknown
 * }} IntentCheckpointHooks
 *   The two intent checkpoint hooks a caller may also pass as `null`.
 * @typedef {{
 *   onCheckpointCapture?: ((event: { phase: string, diagnostics: Record<string, number> }) => void) | null,
 *   label?: string,
 *   source?: string,
 *   owner?: unknown,
 *   joinsOpenStep?: boolean,
 *   detail?: () => HistoryStepDetail | null,
 *   captureIntentCheckpoint?: IntentCheckpointHooks['capture'] | null,
 *   restoreIntentCheckpoint?: IntentCheckpointHooks['restore'] | null,
 *   compareIntentCheckpoints?(before: unknown, after: unknown): boolean,
 *   restoreAppliedArtifact?: (before: HistoryArtifactHandle) => unknown,
 *   drawn?: { change: boolean },
 *   takeEntry?: (entry: HistoryEntry | null) => void
 * }} HistoryStepBase
 *   What a step reads from its caller; a hook that is not a function is not called. The intent
 *   checkpoint is the caller's own value, so the three hooks take and return it opaque (they are
 *   declared as methods); a caller names its type on its own parameter. A checkpoint step also
 *   reads `drawn.change`: whether the step's own change shows as its state draws it, so that the
 *   after side is drawn when the figure is as the step ends (`CheckpointRecord`); without it, an
 *   after side is only known undrawn. `takeEntry`:
 *   the router's project step takes the step's entry (or `null`) in place of this History's Undo stack.
 *   `detail`: read as an intent step that the call opened ends, while it keeps the label it opened with.
 */
/**
 * @template [R=unknown]
 * @typedef {HistoryStepBase & { shouldCommit?: (result: R) => boolean }} HistoryStepOptions
 *   A step that runs `fn` commits only when `shouldCommit(result)` allows it.
 */

/**
 * @typedef {Record<string, any>} HistoryIntent
 *   The editable intent (config, files, ui, features, ...); the snapshot service builds and applies it.
 * @typedef {Record<string, any>} HistoryCheckpoint
 *   An artifact checkpoint: intent plus the generated Result domains.
 * @typedef {{ intent: HistoryIntent, signature: string }} SessionMark
 *   The router's record of the Session-level values as a step opened (D-15-53).
 * @typedef {{
 *   label: string,
 *   before: any,
 *   closed: boolean,
 *   committedAt?: number,
 *   actions?: { label: string, stepLabel?: string }[],
 *   source: string,
 *   owner?: any,
 *   deferAdapterCommit?: boolean,
 *   serial?: number,
 *   beforeSignature?: string,
 *   beforeFileIds?: Set<any>,
 *   beforeIntentCheckpoint?: any,
 *   beforeIntent?: HistoryIntent | null,
 *   takeEntry?: HistoryStepBase['takeEntry'],
 *   sessionMark?: SessionMark | null,
 *   describe?: (() => HistoryStepDetail | null) | null,
 *   figureMark?: StepFigureMark,
 *   figures?: HeldFigureSides
 * }} HistoryTransaction
 *   An open Undo transaction: an intent edit (`begin`), an artifact checkpoint, or an artifact replacement.
 *   `committedAt`: the intent generation at which a commit closed it. `actions`: the `runUndoable`
 *   calls that ran on it, each with the step name it started with. `serial`: an intent step's
 *   number, in the order the steps began (`intentStepSerial`). `sessionMark`: the router's Session
 *   values as the step opened (`stepOpened`). `describe`: the reader of the step's detail, until an
 *   action renames the step. `figureMark` and `figures`: as on its `IntentEntry`, which takes them.
 * @typedef {{ path: string[], before: any, after: any, beforeHas: boolean, afterHas: boolean }} HistoryIntentChange
 *   One changed leaf of an intent; `path[0]` is the domain.
 * @typedef {(path: readonly string[], value: unknown) => unknown} IntentEditedPart
 *   The part of the intent value at `path` that an edit changes.
 * @typedef {{
 *   retainedBytes: number,
 *   fileIds?: readonly string[],
 *   identity?: { fingerprint?: string, compactSignature?: string },
 *   [key: string]: any
 * }} HistoryArtifactHandle
 *   A generated-artifact capture; History reads only these fields. Handles with the same
 *   fingerprint and compact signature name one artifact, whose `retainedBytes` count once.
 * @typedef {{ status: string, reason: string }} HistoryBusy
 *   The Session availability that rejects an edit, Undo, or Redo.
 * @typedef {object} HistoryFileRetention
 *   The two functions of the History file store that History calls (R13).
 * @property {(fileIds: Set<string>) => number} estimateBytes
 *   Bytes of the retained files named by `fileIds`.
 * @property {(fileIds: Set<string>) => void} retainOnly
 *   Drops every stored file that `fileIds` does not name.
 *
 * @typedef {object} HistoryManagerOptions
 * @property {() => HistoryIntent | Promise<HistoryIntent>} buildIntent
 *   The snapshot service's capture of the current intent.
 * @property {(intent: HistoryIntent, context: { changes: HistoryIntentChange[], direction: 'undo' | 'redo', figure?: boolean }) => unknown} applyIntent
 *   The snapshot service's restore of an intent; History awaits it. `figure`: a held figure arrives after it and
 *   shows the intent (`HeldFigurePort.show`), so the restore shows nothing on the figure that leaves.
 * @property {() => HistoryCheckpoint | Promise<HistoryCheckpoint>} buildCheckpoint
 *   The snapshot service's capture of an artifact checkpoint.
 * @property {(checkpoint: HistoryCheckpoint, restored: { drawn: boolean | undefined }) => unknown} applyCheckpoint
 *   The snapshot service's restore of an artifact checkpoint; History awaits it. `restored.drawn`:
 *   whether its figure is the one its state draws; `false`: it is not, and History asks for its one
 *   redraw once it is restored (`figureRestored`, D-174); `undefined`: not known.
 * @property {(() => HistoryArtifactHandle | Promise<HistoryArtifactHandle>) | null} [captureGeneratedArtifactHandle]
 *   The snapshot service's capture of the generated artifact for a replacement step.
 * @property {((handle: HistoryArtifactHandle, options: { clearFailedGeneratePresentation: boolean }) => unknown) | null} [restoreGeneratedArtifactHandle]
 *   The snapshot service's restore of a captured handle; History awaits it.
 * @property {(value: unknown) => string} [signatureFor]
 *   The signature that detects a change; JSON by default.
 * @property {HistoryBudgetOptions['estimateFileBytes']} [estimateFileBytes]
 *   The file store's estimate of the bytes of the files that entries name (F-05); read only
 *   when no `budget` is given. Without it files count as zero bytes.
 * @property {HistoryBudgetOptions['retainOnlyFiles']} [retainOnlyFiles]
 *   The file store's release of the files no entry names; read only when no `budget` is given.
 *   Without it none is released.
 * @property {(() => Iterable<string>) | null} [collectCurrentFileIds]
 *   The ids of the files bound now, from the snapshot service.
 * @property {number} [maxActions] Undo entries kept.
 * @property {number} [maxBytes] Retained bytes allowed before the oldest entries drop; read
 *   only when no `budget` is given.
 * @property {HistoryBudget} [budget]
 *   The byte budget and file retention this manager shares with the other
 *   drawings' managers (`createHistoryRouter`); its own by default.
 * @property {(message: string) => void} [onHistoryLimit]
 *   Told when the byte limit dropped steps, with the sentence that says so
 *   (English, marked with `msg`); the step-count window (`maxActions`) drops
 *   its oldest step silently.
 * @property {<T>(value: T) => { value: T }} [makeRef]
 *   Creates a reactive box (Vue `ref` in the app); a plain box by default.
 * @property {(operation?: string) => HistoryBusy | null} [mutationAvailability]
 *   The Session lifecycle's busy answer (`'history'` words Undo and Redo, D-28).
 * @property {(step: { type: string, changes?: unknown }) => HistoryBusy | null} [stepAvailability]
 *   The composition root's busy answer for one Undo or Redo step. Undo, Redo,
 *   and their enabled state read it for the top step, so it must read reactive state.
 * @property {readonly string[] | null} [identityMapPath]
 *   The intent path of a map keyed by Result identity (the composition
 *   offsets); `heldIdentities` lists the keys History holds there (OV-110).
 * @property {IntentEditedPart} [editedPartOf]
 *   The part of an intent value that an edit changes, without what the drawn
 *   figure lays out; a project part restores a value whose edited part is
 *   still as its step left it (OV-1655). The whole value by default.
 * @property {() => SessionMark | null} [stepOpened]
 *   The router's Session values as a step opens here; the step carries them to its end.
 * @property {(entry: HistoryEntry | null, label: string, mark: SessionMark | null, detail: HistoryStepDetail | null) => IntentEntry | null} [stepEnded]
 *   The router hears each step that ends on this History's Undo stack, with
 *   its entry or `null` when it changed nothing here (D-15-51, R15-23), the
 *   Session values it opened with, and its detail; it answers the Session-level values
 *   the entry's step also changed (D-15-53).
 * @property {(part: IntentEntry, direction: 'undo' | 'redo') => unknown} [applySessionPart]
 *   Restores an entry's `session` part, where still as its step left it.
 * @property {() => boolean | undefined} [figureDrawn]
 *   The one reader of whether the drawing's figure is the one its state draws (D-24 (OV-731)): not while an
 *   automatic rerender asked for in the drawing is still owed, pending or refused (D-36); undefined when unknown.
 *   Each side of every checkpoint and Generate step reads it as History captures that side (D-174).
 * @property {(drawn: boolean | undefined) => void} [figureRestored]
 *   Told whether a checkpoint or Generate side an Undo or a Redo restores has the figure its state draws (`figureDrawn`
 *   as History captured it): a drawn one as its restore begins, so it owes no redraw but what that restore's own mount
 *   asks for (D-174, D-211); one not drawn once restored, to be drawn again (PD-OI-114); an unknown one never.
 * @property {CheckpointHold} [checkpointHold]
 *   Runs a checkpoint step, from its first write to the end of its commit and listener (OV-2678).
 * @property {HeldFigurePort | null} [heldFigures]
 *   The snapshot service's held figures; without it no step holds one.
 */
/**
 * The composition root's hold over the work a checkpoint step asks for while it runs (the automatic rerender): that
 * work starts once, after the step ends, from the state the step ended with, so the step's own request and its
 * listener's request draw one figure (OV-2678, as Reset Settings' hold does, OV-1076).
 * @typedef {<T>(run: () => T) => Promise<Awaited<T>>} CheckpointHold
 */

/**
 * What the shared budget reads from and drops in one History manager.
 * @typedef {object} HistoryBudgetMember
 * @property {() => number} entryBytes The bytes its entries retain, without the artifacts they name.
 * @property {() => HistoryArtifactHandle[]} retainedArtifacts The generated artifacts its entries name, the
 *   figures they hold included; the budget counts each artifact once across the members, as it counts each file once.
 * @property {() => Set<string>} retainedFileIds The files its current intent and entries name.
 * @property {() => boolean} dropOldestFigure Drops the figures of its oldest step that holds one; false when none.
 * @property {(kept: object | null) => 'undo' | 'redo' | null} dropOldestStep
 *   Drops its oldest Undo entry, or its Redo entries when no Undo entry is left,
 *   and says which; `null` when it holds none. It keeps `kept`, the step just
 *   recorded, undone, or redone (OV-1260).
 * @property {(message: string) => void} noteEvicted
 *   Tells that the byte limit dropped its steps, with the sentence that says so.
 *
 * The byte budget and file retention of every drawing's History (OV-112).
 * @typedef {object} HistoryBudget
 * @property {(member: HistoryBudgetMember) => void} join
 * @property {(member: HistoryBudgetMember) => void} leave
 *   The member's bytes and files no longer count (a History the router replaced
 *   or handed to the project step that holds it, R16-3).
 * @property {(kept?: object | null) => void} enforce
 *   Drops held figures, then steps, until the retained bytes fit, oldest first, from the members in
 *   `evictionOrder`, keeping `kept` (OV-1260); then releases the files no member names. A step without
 *   its figure still applies (it asks the rerender, as before), so figures drop first, and silently.
 * @property {() => void} releaseUnreferencedFiles
 */

/**
 * @typedef {object} HistoryBudgetOptions
 * @property {number} [maxBytes] Retained bytes allowed across the members.
 * @property {(members: readonly HistoryBudgetMember[]) => HistoryBudgetMember[]} [evictionOrder]
 *   The order in which the members lose steps; the order they joined by default.
 * @property {HistoryFileRetention['estimateBytes'] | null} [estimateFileBytes] The file store's estimate.
 * @property {HistoryFileRetention['retainOnly'] | null} [retainOnlyFiles] The file store's release.
 */
/**
 * @param {HistoryBudgetOptions} [options]
 * @returns {HistoryBudget}
 */
export const createHistoryBudget = ({
  maxBytes = DEFAULT_MAX_BYTES, estimateFileBytes = null, retainOnlyFiles = null, evictionOrder = (members) => [...members]
} = {}) => {
  /** @type {Set<HistoryBudgetMember>} */
  const members = new Set();
  const retainedFileIds = () => {
    /** @type {Set<string>} */
    const ids = new Set();
    members.forEach((member) => member.retainedFileIds().forEach((id) => ids.add(id)));
    return ids;
  };
  const overBudget = () => {
    let bytes = 0;
    members.forEach((member) => { bytes += member.entryBytes(); });
    bytes += uniqueArtifactBytes([...members].flatMap((member) => member.retainedArtifacts()));
    if (estimateFileBytes) bytes += estimateFileBytes(retainedFileIds());
    return bytes > maxBytes;
  };
  const releaseUnreferencedFiles = () => {
    if (retainOnlyFiles) retainOnlyFiles(retainedFileIds());
  };
  // OV-1260, OV-1365: every byte-limit drop is announced through the one
  // notice path, in English marked with `msg`: the notice translates it where
  // it shows it.
  /** @param {object | null} [kept] */
  const enforce = (kept = null) => {
    const order = evictionOrder([...members]);
    order.forEach((candidate) => {
      while (overBudget() && candidate.dropOldestFigure());
    });
    order.forEach((candidate) => {
      let undoDropped = false;
      let redoDropped = false;
      while (overBudget()) {
        const dropped = candidate.dropOldestStep(kept);
        if (!dropped) break;
        if (dropped === 'undo') undoDropped = true;
        else redoDropped = true;
      }
      const message = undoDropped && redoDropped ? msg('Older undo history and the redo history were discarded to stay within the history limit.')
        : undoDropped ? msg('Older undo history was discarded to stay within the history limit.')
          : redoDropped ? msg('Redo history was discarded to stay within the history limit.') : '';
      if (message) candidate.noteEvicted(message);
    });
    releaseUnreferencedFiles();
  };
  return {
    join: (member) => { members.add(member); },
    leave: (member) => { members.delete(member); },
    enforce,
    releaseUnreferencedFiles
  };
};

/**
 * A checkpoint side with `drawn` set when it is known (`CheckpointRecord`).
 * @param {CheckpointRecord} record @param {boolean | undefined} drawn @returns {CheckpointRecord}
 */
const withDrawn = (record, drawn) => {
  if (drawn !== undefined) record.drawn = drawn;
  return record;
};
/**
 * Whether a checkpoint step's after side is drawn, from its drawing's figure as the step ends (`drawn`): not while a
 * rerender is owed; drawn only when the caller says the step's own change shows as its state draws it; else unknown.
 * @param {boolean | undefined} drawn @param {HistoryStepBase} options @returns {boolean | undefined}
 */
const afterSideDrawn = (drawn, options) => {
  if (drawn === false) return false;
  return drawn === true && options.drawn ? options.drawn.change : undefined;
};

// D-174: whether each Generate side's figure was the one its state draws, read as History captured it (`figureDrawn`);
// the snapshot service's handles are frozen, so History keeps it beside them.
/** @type {WeakMap<HistoryArtifactHandle, boolean | undefined>} */
const artifactSideDrawn = new WeakMap();
/**
 * The checkpoint side whose state is shown and whose figure that state does not draw yet, which keeps a rerender's
 * figure (D-24, D-48): the before side of the step Redo takes (`next`) when an Undo or a project step's Undo shows it
 * (it is the current checkpoint), else the after side of the step Undo takes (`last`).
 * @param {HistoryEntry | null | undefined} last @param {HistoryEntry | null | undefined} next
 * @param {HistoryCheckpoint | null} current @returns {{ entry: CheckpointEntry, side: 'before' | 'after' } | null}
 */
const undrawnShownSide = (last, next, current) => {
  if (next?.type === 'checkpoint' && next.before.drawn === false && next.before.checkpoint === current) return { entry: next, side: 'before' };
  return last?.type === 'checkpoint' && last.after.drawn === false ? { entry: last, side: 'after' } : null;
};
/**
 * A checkpoint step's side replaced by a new record of it, with the step's bytes and files.
 * @param {CheckpointEntry} entry @param {'before' | 'after'} side @param {CheckpointRecord} record
 */
const replaceSide = (entry, side, record) => {
  entry[side] = record;
  entry.byteSize = entry.before.byteSize + entry.after.byteSize;
  entry.fileIds = new Set([...entry.before.fileIds, ...entry.after.fileIds]);
};
// PD-OI-090: of the shown drawing's next step (`own`, its sequence) and
// the project's, Undo takes the newer and Redo the older.
/** @param {'undo' | 'redo'} direction @param {number | null} own @param {ProjectEntry | undefined} project */
const projectGoesFirst = (direction, own, project) => project !== undefined && (
  own === null || !(direction === 'undo' ? own > project.sequence : own < project.sequence));
/**
 * The step whose side shows the drawing's state on one side of it (`direction`): the drawing's part of the nearest
 * project step that has one (`projects`, oldest first), when it comes before the drawing's own next step (`own`, its
 * sequence), else undefined (the own step). A project step without a part for the drawing (a Rename, a Session-only
 * change) left it as it was and is passed over; one with a part shows its state even under such a step (OV-2700). A
 * part keeps a redrawn figure as a drawing's own step does (`keepRedrawnResult`), and its project step counts its
 * bytes as they are now. Null (no step) while a project step the limits dropped (`droppedThrough`, the newest dropped
 * sequence) is newer than the own step and none kept has a part: it may have changed the drawing (D-212).
 * @param {readonly ProjectEntry[]} projects @param {'undo' | 'redo'} direction @param {number | null} own
 * @param {DrawingId} drawingId @param {number} droppedThrough @returns {HistoryEntry | null | undefined}
 */
const shownProjectPart = (projects, direction, own, drawingId, droppedThrough) => {
  const project = [...projects].reverse().find((entry) => entry.parts.some((part) => part.drawingId === drawingId));
  if (!project && direction === 'undo' && droppedThrough > (own ?? -1)) return null;
  return projectGoesFirst(direction, own, project) ? project?.parts.find((part) => part.drawingId === drawingId)?.entry : undefined;
};
/** @param {readonly ProjectPart[]} parts @param {IntentEntry | null} session */
const projectEntryBytes = (parts, session) => parts.reduce((bytes, { entry: part }) => bytes + part.byteSize, session?.byteSize ?? 0);

/**
 * Restores a checkpoint or Generate side (`restore`) and tells the figure's owner whether that side is drawn (D-211,
 * D-212): a drawn one as its restore begins, so a rerender its own mount asks for stays owed; an undrawn one once
 * restored, to be drawn again. A restore that fails gives back the redraw the drawing owed.
 * @param {Required<Pick<HistoryManagerOptions, 'figureDrawn' | 'figureRestored'>>} figure
 * @param {boolean | undefined} drawn @param {() => Promise<void>} restore
 */
const restoreReported = async ({ figureDrawn, figureRestored }, drawn, restore) => {
  const owed = drawn && figureDrawn() === false;
  if (drawn) figureRestored(true);
  try { await restore(); } catch (error) { if (owed) figureRestored(false); throw error; }
  if (drawn === false) figureRestored(false);
};
/**
 * The hold of a History whose composition root registered none: the step runs as it is.
 * @template T @param {() => T} run @returns {Promise<Awaited<T>>}
 */
const holdNothing = async (run) => await run();

/**
 * What the figures of one History's steps read of it.
 * @typedef {object} StepFigurePorts
 * @property {HeldFigurePort | null} port The snapshot service's held figures.
 * @property {() => HistoryTransaction | null} openTransaction
 * @property {{ readonly undo: readonly HistoryEntry[], readonly redo: readonly HistoryEntry[] }} stacks
 * @property {() => boolean} busy Whether History restores a step or captures an intent now.
 * @property {() => number} serial `intentStepSerial`.
 * @property {() => number} nextSerial Takes the next `intentStepSerial`.
 * @property {Required<Pick<HistoryManagerOptions, 'figureDrawn' | 'figureRestored'>>} figure
 * @property {() => void} enforce The byte budget's enforcement.
 */
/** @param {IntentEntry} entry @returns {HeldFigure[]} */
const heldFiguresOf = ({ figures }) => [figures?.before, figures?.after].filter((figure) => figure !== undefined);
/**
 * OV-2436, OV-2413: the figures History holds on the sides of a drawing's intent steps, by
 * reference, so that the Undo or Redo of a step whose rerender replaced the figure shows the figure Python drew for
 * that side at once. A label rerender's install (`adoptDrawnWrite`) holds them. The step that requested it (the
 * open step, or the last step, begun at or before the request and ended at or after it) holds the figure the
 * rerender replaced on `before` when no figure was replaced since the step began (the figure it began on), and the
 * figure it drew on `after` (the latest wins). A rerender no step requested holds its drawn figure on the current
 * boundary: `after` of the last step and `before` of the next Redo. A step begun after the request, or an Undo or
 * Redo since it, holds nothing; a step still open then leaves the figures to the steps before it, unless it adds
 * to another step's entry or is no intent step. When the last step holds no mark (it added to another step's entry,
 * or is no intent step), the boundary holds the figure only while a Redo step exists, which shows that no step
 * ended since the last Undo or Redo.
 * @param {StepFigurePorts} ports
 */
const createStepFigures = ({ port, openTransaction, stacks, busy, serial, nextSerial, figure, enforce }) => {
  // The figure replacements so far (a rerender's install, an Undo or Redo),
  // and the step number of the last Undo or Redo.
  let epoch = 0;
  let traversedAt = 0;
  /** @param {readonly HistoryEntry[]} stack */
  const top = (stack) => stack[stack.length - 1];
  /** @param {number} requestedAt @returns {{ requester: HistoryTransaction | IntentEntry | null, boundary: [IntentEntry, 'before' | 'after'][] } | null} */
  const sidesOf = (requestedAt) => {
    if (!port || busy() || requestedAt < traversedAt) return null;
    const open = openTransaction();
    if (open && (!open.figureMark || open.takeEntry)) return null;
    if (open?.figureMark && open.figureMark.serial <= requestedAt) return { requester: open, boundary: [] };
    // A step that opened after the request (a field's focus step) leaves the figures to the steps before it.
    const last = top(stacks.undo);
    const next = top(stacks.redo);
    const mark = last?.type === 'intent' ? last.figureMark : undefined;
    if (mark && requestedAt < mark.serial) return null;
    if (last?.type === 'intent' && mark && requestedAt <= mark.ended) return { requester: last, boundary: [] };
    if (!next && !mark) return null;
    /** @type {[IntentEntry, 'before' | 'after'][]} */
    const boundary = [];
    if (last?.type === 'intent') boundary.push([last, 'after']);
    if (next?.type === 'intent') boundary.push([next, 'before']);
    return { requester: null, boundary };
  };
  /** @param {'replaced' | 'drawn'} role @param {number} requestedAt */
  const hold = (role, requestedAt) => {
    const sides = sidesOf(requestedAt);
    if (!sides || !port) return;
    const { requester, boundary } = sides;
    const mark = requester?.figureMark;
    if (role === 'replaced') {
      if (requester && mark && mark.epoch === epoch && !requester.figures?.before) {
        requester.figures = { ...requester.figures, before: { ...port.capture('replaced'), drawn: mark.drawn } };
      }
      return;
    }
    const drawn = { ...port.capture('drawn'), drawn: true };
    if (requester) requester.figures = { ...requester.figures, after: drawn };
    boundary.forEach(([entry, side]) => { entry.figures = { ...entry.figures, [side]: drawn }; });
    enforce();
  };
  // The intent entries of Undo, oldest first, then of Redo, farthest first.
  const holders = () => [...stacks.undo, ...[...stacks.redo].reverse()]
    .filter((entry) => entry.type === 'intent' && entry.figures !== undefined);
  return {
    /** What a step that begins now knows of the figure. @param {number} stepSerial @returns {StepFigureMark} */
    mark: (stepSerial) => ({ serial: stepSerial, epoch, drawn: figure.figureDrawn() }),
    /** A step's entry takes the mark and figures of the transaction it ends. @param {IntentEntry} entry @param {Pick<HistoryTransaction, 'figureMark' | 'figures' | 'takeEntry'>} from */
    recordStep: (entry, { figureMark, figures, takeEntry }) => {
      if (!figureMark || takeEntry) return;
      entry.figureMark = { ...figureMark, ended: serial() };
      if (figures) entry.figures = figures;
    },
    /**
     * A rerender's write: `figure` names whether it replaces the shown figure (its install) or ends the drawn
     * figure's install (its Legend).
     * @param {() => void} write @param {number} requestedAt @param {'replaced' | 'drawn' | undefined} role
     */
    adopt: (write, requestedAt, role) => {
      if (role === 'replaced') {
        hold('replaced', requestedAt);
        epoch += 1;
      }
      write();
      if (role === 'drawn') hold('drawn', requestedAt);
    },
    // An Undo or Redo, or a router traversal, changes the state and may replace the figure.
    traversed: () => {
      traversedAt = nextSerial();
      epoch += 1;
    },
    /**
     * Restores an intent step's side (`restore`, told whether a held figure shows it): with its held figure when
     * the figure can show the state now (`usable`), inside `restoreReported` as a checkpoint side is. True when
     * the figure shown is the one Python draws of the state (a held figure drawn for it).
     * @param {IntentEntry} entry @param {'before' | 'after' | null} side @param {(figure: boolean) => Promise<void>} restore
     * @returns {Promise<boolean>}
     */
    apply: async (entry, side, restore) => {
      const held = side ? entry.figures?.[side] : undefined;
      if (!held || !port?.usable(held)) return restore(false).then(() => false);
      const shown = port;
      await restoreReported(figure, held.drawn, () => shown.show(held, () => restore(true)));
      return held.drawn === true;
    },
    dropOldestFigure: () => {
      const oldest = /** @type {IntentEntry | undefined} */ (holders()[0]);
      if (oldest) delete oldest.figures;
      return Boolean(oldest);
    }
  };
};

/** @param {HistoryManagerOptions} options */
export const createHistoryManager = ({
  buildIntent,
  applyIntent,
  buildCheckpoint,
  applyCheckpoint,
  captureGeneratedArtifactHandle = null,
  restoreGeneratedArtifactHandle = null,
  signatureFor = (value) => JSON.stringify(value),
  estimateFileBytes = null, retainOnlyFiles = null,
  collectCurrentFileIds = null,
  maxActions = DEFAULT_MAX_ACTIONS,
  maxBytes = DEFAULT_MAX_BYTES,
  budget = createHistoryBudget({ maxBytes, estimateFileBytes, retainOnlyFiles }),
  onHistoryLimit = () => {},
  makeRef = makeBox,
  mutationAvailability = () => null,
  stepAvailability = () => null,
  identityMapPath = null,
  editedPartOf = (_path, value) => value,
  stepOpened = () => null,
  stepEnded = () => null,
  applySessionPart = () => {},
  figureDrawn = () => undefined,
  figureRestored = () => {},
  checkpointHold = holdNothing,
  heldFigures = null
} = /** @type {HistoryManagerOptions} */ ({})) => {
  if (typeof buildIntent !== 'function') {
    throw new Error('createHistoryManager requires buildIntent.');
  }
  if (typeof applyIntent !== 'function') {
    throw new Error('createHistoryManager requires applyIntent.');
  }
  if (typeof buildCheckpoint !== 'function') {
    throw new Error('createHistoryManager requires buildCheckpoint.');
  }
  if (typeof applyCheckpoint !== 'function') {
    throw new Error('createHistoryManager requires applyCheckpoint.');
  }

  /** @type {HistoryEntry[]} */
  const undoStack = [];
  /** @type {HistoryEntry[]} */
  const redoStack = [];
  const revision = makeRef(0);
  // Transaction open/close notifies mutationPending() without a document revision.
  const transactionRevision = makeRef(0);
  const restoring = makeRef(false);
  // Undo and Redo calls from their request to their end, the settle of an
  // open intent before `restoring` included (E1: the mode switch waits for them).
  const traversals = makeRef(0);
  const capturing = makeRef(false);
  const diagnostics = {
    intentBuilds: 0,
    artifactCheckpointBuilds: 0,
    signatureComputations: 0,
    intentSignatureComputations: 0,
    artifactCheckpointSignatureComputations: 0,
    byteEstimateComputations: 0,
    historySvgBytes: 0,
    checkpointEstimatedBytes: 0,
    generatedArtifactFullCloneCount: 0,
    generatedArtifactFullSerializationCount: 0,
    manualCancelFullArtifactSnapshotBuildCount: 0,
    artifactHandleBeforeBuildCount: 0,
    artifactHandleAfterBuildCount: 0,
    artifactFingerprintComparisonCount: 0,
    artifactReplacementHistoryEntryCount: 0
  };
  /** @type {HistoryIntent | null} */
  let currentIntent = null;
  let currentIntentSignature = '';
  /** @type {HistoryCheckpoint | null} */
  let currentCheckpoint = null;
  let currentCheckpointSignature = '';
  /** @type {Set<string>} */
  let currentFileIds = new Set();
  // OV-463: advanced where the intent changes outside the intent steps: an
  // artifact replacement commits or ends without committing (the last
  // recorded intent is not refreshed) or a baseline replaces the stacks. An
  // action's later write is recorded from the last recorded intent only
  // within the generation of its step.
  let intentGeneration = 0;
  // OV-4484: the generation the last recorded intent was captured in. Once
  // the generation advances, the intent may have changed with no step (a
  // Generate adds the Legend rows of its Result, reorders the records), so a
  // checkpoint step reads its own before instead of the recorded intent.
  let currentIntentGeneration = 0;
  // D-40: the number of the last intent step begun; a redraw requested at
  // serial n is drawn for the steps up to n (`adoptDrawnWrite`). A step
  // reserves its number when `openStep` starts (some numbers stay unused).
  let intentStepSerial = 0;
  let totalEntryBytes = 0;
  /** @type {SettingsStepListener} */
  let settingsStepListener = () => {};
  /** @type {HistoryTransaction | null} */
  let activeTransaction = null;
  /** @type {HistoryTransaction | null} */
  let activeCheckpoint = null;
  /** @type {HistoryTransaction | null} */
  let activeReplacement = null;
  const stepFigures = createStepFigures({
    port: heldFigures,
    openTransaction: () => openTransaction(),
    stacks: { undo: undoStack, redo: redoStack },
    busy: () => restoring.value || capturing.value,
    serial: () => intentStepSerial,
    nextSerial: () => ++intentStepSerial,
    figure: { figureDrawn, figureRestored },
    enforce: () => budget.enforce(null)
  });

  const touch = () => {
    revision.value += 1;
  };
  const touchTransaction = () => {
    transactionRevision.value += 1;
  };
  const openTransaction = () => (
    activeTransaction && !activeTransaction.closed ? activeTransaction : null
  );
  const intentCommitOwnedByAction = () => Boolean(openTransaction()?.deferAdapterCommit);

  // OV-110: the keys under `identityMapPath` that the current intent, the open
  // step, and the intent steps of Undo and Redo hold.
  /** @param {readonly HistoryEntry[]} [projectParts] This drawing's parts of the router's project steps. */
  const heldIdentities = (projectParts = []) => {
    /** @type {Set<string>} */
    const ids = new Set();
    if (!identityMapPath) return ids;
    const mapPath = identityMapPath;
    /** @param {unknown} value @param {readonly (string | number)[]} rest */
    const addKeysBelow = (value, rest) => {
      const map = rest.reduce((/** @type {unknown} */ at, key) => (isPlainObject(at) ? /** @type {Record<string, unknown>} */ (at)[key] : undefined), value);
      if (isPlainObject(map)) Object.keys(/** @type {object} */ (map)).forEach((key) => ids.add(key));
    };
    addKeysBelow(currentIntent, mapPath);
    const open = openTransaction();
    if (open) addKeysBelow(open.before, mapPath);
    [...undoStack, ...redoStack, ...projectParts].forEach((entry) => {
      const changes = entry.type === 'intent' || entry.type === 'checkpoint' ? entry.changes : null;
      (changes || []).forEach(({ path, before, after }) => {
        const shared = Math.min(path.length, mapPath.length);
        if (!mapPath.slice(0, shared).every((key, index) => path[index] === key)) return;
        if (path.length > mapPath.length) {
          ids.add(String(path[mapPath.length]));
          return;
        }
        addKeysBelow(before, mapPath.slice(path.length));
        addKeysBelow(after, mapPath.slice(path.length));
      });
    });
    return ids;
  };

  // D-28 (PD-OI-082): an open artifact replacement or checkpoint, or an action
  // that still owns its intent commit, owns the current state. Undo, Redo, and
  // their buttons and shortcuts share this one reactive availability; Undo,
  // Redo, and their enabled state also read the top step's check
  // (`topStepAvailability`, OV-1339). The Session owner words a Generate or
  // diagram update in progress.
  const historyAvailability = () => {
    void transactionRevision.value;
    const busy = mutationAvailability();
    if (busy) return busy;
    if (!activeReplacement && !activeCheckpoint && !intentCommitOwnedByAction()) return null;
    return mutationAvailability('history') || HISTORY_EDIT_BUSY;
  };

  /**
   * @param {unknown} value
   * @param {string} scope
   */
  const computeSignature = (value, scope) => {
    diagnostics.signatureComputations += 1;
    if (scope === 'artifact-checkpoint') {
      diagnostics.artifactCheckpointSignatureComputations += 1;
    } else if (String(scope || '').startsWith('intent')) {
      diagnostics.intentSignatureComputations += 1;
    }
    const signature = signatureFor(value);
    emitHistoryDiagnostic({ type: 'signature', scope, bytes: String(signature || '').length * 2 });
    return signature;
  };

  /**
   * @param {string} signature
   * @param {string} scope
   */
  const estimateSignedBytes = (signature, scope) => {
    diagnostics.byteEstimateComputations += 1;
    const bytes = String(signature || '').length * 2;
    emitHistoryDiagnostic({ type: 'size', scope, bytes });
    return bytes;
  };

  /**
   * @param {HistoryStepBase | undefined} options
   * @param {string} phase
   */
  const notifyCheckpointCapture = (options, phase) => {
    const callback = options?.onCheckpointCapture;
    if (typeof callback !== 'function') return;
    try {
      callback({ phase, diagnostics: { ...diagnostics } });
    } catch (_error) {
      // Diagnostic observers cannot own History behavior.
    }
  };

  /** @param {HistoryIntent} intent */
  const collectIntentFileIds = (intent) => {
    const fileIds = collectHistoryFileIds(intent, new Set());
    if (typeof collectCurrentFileIds !== 'function') return fileIds;
    const currentIds = collectCurrentFileIds();
    if (currentIds && typeof currentIds[Symbol.iterator] === 'function') {
      for (const fileId of currentIds) fileIds.add(fileId);
    }
    return fileIds;
  };

  /**
   * @param {HistoryIntent} intent
   * @returns {IntentRecord}
   */
  const finishIntentCapture = (intent) => {
    const signature = computeSignature(intent, 'intent');
    emitHistoryDiagnostic({ type: 'capture', scope: 'intent' });
    return {
      intent,
      signature,
      fileIds: collectIntentFileIds(intent)
    };
  };

  // OV-922: a synchronous capture writes no reactive state; nothing else
  // runs while it does. `capturing` marks a capture only across its await,
  // so a tracked control renders the app for its step, not for each capture.
  /** @returns {IntentRecord | Promise<IntentRecord>} */
  const captureIntent = () => {
    diagnostics.intentBuilds += 1;
    const intent = buildIntent();
    if (!isPromiseLike(intent)) return finishIntentCapture(intent);
    capturing.value = true;
    return Promise.resolve(intent)
      .then(finishIntentCapture)
      .finally(() => {
        capturing.value = false;
      });
  };

  /**
   * @param {HistoryCheckpoint} checkpoint
   * @returns {CheckpointRecord}
   */
  const finishCheckpointCapture = (checkpoint) => {
    const signature = computeSignature(checkpoint, 'artifact-checkpoint');
    const svgBytes = checkpointSvgBytes(checkpoint);
    const byteSize = estimateSignedBytes(signature, 'artifact-checkpoint');
    diagnostics.historySvgBytes += svgBytes;
    diagnostics.checkpointEstimatedBytes += byteSize;
    emitHistoryDiagnostic({ type: 'capture', scope: 'artifact-checkpoint', svgBytes });
    return {
      checkpoint,
      signature,
      byteSize,
      fileIds: collectHistoryFileIds(checkpoint, new Set())
    };
  };

  const captureCheckpoint = () => {
    capturing.value = true;
    diagnostics.artifactCheckpointBuilds += 1;
    try {
      const checkpoint = buildCheckpoint();
      if (isPromiseLike(checkpoint)) {
        return Promise.resolve(checkpoint)
          .then(finishCheckpointCapture)
          .finally(() => {
            capturing.value = false;
          });
      }
      const record = finishCheckpointCapture(checkpoint);
      capturing.value = false;
      return record;
    } catch (error) {
      capturing.value = false;
      throw error;
    }
  };

  /** @param {{ intent: HistoryIntent | null, signature: string, fileIds?: Iterable<string> | null }} record */
  const setCurrentIntent = ({ intent, signature, fileIds }) => {
    currentIntent = intent;
    currentIntentSignature = signature;
    currentIntentGeneration = intentGeneration;
    currentFileIds = fileIds instanceof Set ? fileIds : new Set(fileIds || []);
  };

  /** @param {{ checkpoint: HistoryCheckpoint, signature: string }} record */
  const setCurrentCheckpoint = ({ checkpoint, signature }) => {
    currentCheckpoint = checkpoint;
    currentCheckpointSignature = signature;
  };

  const clearCurrentCheckpoint = () => {
    currentCheckpoint = null;
    currentCheckpointSignature = '';
  };

  /**
   * @param {HistoryEntry | null | undefined} entry
   * @returns {Set<string>}
   */
  const entryFileIds = (entry) => (
    entry?.fileIds instanceof Set ? entry.fileIds : new Set()
  );

  const collectRetainedFileIds = () => {
    const ids = new Set(currentFileIds);
    undoStack.forEach((entry) => entryFileIds(entry).forEach((id) => ids.add(id)));
    redoStack.forEach((entry) => entryFileIds(entry).forEach((id) => ids.add(id)));
    return ids;
  };

  const { releaseUnreferencedFiles } = budget;

  /**
   * The handles whose bytes an entry names in addition to its own `byteSize`.
   * @param {HistoryEntry | null | undefined} entry
   * @returns {HistoryArtifactHandle[]}
   */
  const entryArtifactHandles = (entry) => (
    entry?.type === 'artifact-replacement' ? [entry.before, entry.after] : entry?.type === 'intent' ? heldFiguresOf(entry) : []
  );

  // OV-112, OV-2210: adjacent artifact replacements name one artifact (entry
  // k's `after` is entry k+1's `before`), and a Duplicate's first entry names
  // its source's: the shared budget counts each artifact once while any live
  // entry of any drawing names it (`uniqueArtifactBytes`).
  const retainedArtifacts = () => [...undoStack, ...redoStack].flatMap(entryArtifactHandles);

  /** @param {HistoryEntry} entry */
  const addEntryBytes = (entry) => {
    totalEntryBytes += (Number(entry?.byteSize) || 0) + (entry.session?.byteSize ?? 0);
  };

  /** @param {HistoryEntry | undefined} entry */
  const removeEntryBytes = (entry) => {
    totalEntryBytes = Math.max(0, totalEntryBytes - (Number(entry?.byteSize) || 0) - (entry?.session?.byteSize ?? 0));
  };

  /** @param {HistoryEntry[]} stack */
  const clearStack = (stack) => {
    stack.forEach(removeEntryBytes);
    stack.splice(0, stack.length);
  };

  /** @param {HistoryEntry} entry */
  const pushUndoEntry = (entry) => {
    undoStack.push(entry);
    addEntryBytes(entry);
  };

  const clearRedo = () => clearStack(redoStack);

  // D-15-51, R15-23: a step's entry goes on this History's Undo stack, with
  // the Session-level values its step also changed (D-15-53), or to the
  // project step that took it (`takeEntry`, Reset all drawings). Either way a
  // new entry clears Redo.
  /**
   * @param {HistoryEntry | null} entry
   * @param {{ label: string, takeEntry?: HistoryStepBase['takeEntry'], sessionMark?: SessionMark | null, detail?: HistoryStepDetail | null }} step
   */
  const endStep = (entry, step) => {
    if (step.takeEntry) {
      step.takeEntry(entry);
    } else {
      const session = stepEnded(entry, step.label, step.sessionMark ?? null, step.detail ?? null);
      if (entry && session) entry.session = session;
    }
    if (!entry) return;
    if (!step.takeEntry) pushUndoEntry(entry);
    clearRedo();
  };

  // UJ-09: the History position of the last Save or Load. Work is unsaved
  // when an Undo or Redo step was added or traversed since then, when an
  // open control transaction already changed the intent it began with, or
  // when a value outside History changed (D-07 (b): the Rich Feature Popup
  // preference, which records no step).
  /** @param {HistoryEntry[]} stack */
  const topEntry = (stack) => stack[stack.length - 1] || null;
  /** @type {{ undo: HistoryEntry | null, redo: HistoryEntry | null }} */
  let savePoint = { undo: null, redo: null };
  let changedOutsideHistory = false;
  const markSavePoint = () => {
    savePoint = { undo: topEntry(undoStack), redo: topEntry(redoStack) };
    changedOutsideHistory = false;
  };
  // Records no step and leaves Redo and an open transaction as they are.
  const markChangeOutsideHistory = () => { changedOutsideHistory = true; };
  // Whether the open step changed the intent it began with: a text control begins on focus; focus alone changes nothing.
  const openStepChanged = async () => {
    const open = openTransaction();
    return open !== null && (await captureIntent()).signature !== open.beforeSignature;
  };
  const hasChangesSinceSavePoint = async () => {
    if (changedOutsideHistory) return true;
    if (topEntry(undoStack) !== savePoint.undo || topEntry(redoStack) !== savePoint.redo) return true;
    return openStepChanged();
  };

  // OV-1169: the newest step the limit or the budget dropped from Undo.
  let droppedThrough = -1;
  const dropOldestUndo = () => {
    const entry = undoStack.shift();
    droppedThrough = Math.max(droppedThrough, entry?.sequence ?? -1);
    removeEntryBytes(entry);
  };
  /** @type {HistoryBudgetMember} */
  const budgetMember = {
    entryBytes: () => totalEntryBytes,
    retainedArtifacts,
    retainedFileIds: collectRetainedFileIds,
    dropOldestFigure: stepFigures.dropOldestFigure,
    // OV-1260: the step just recorded, undone, or redone (`kept`) stays even
    // when it alone is over the byte limit; the oldest other steps drop first.
    dropOldestStep: (kept) => {
      if (undoStack.length > 0 && undoStack[0] !== kept) {
        dropOldestUndo();
        return 'undo';
      }
      const keptRedo = redoStack.filter((entry) => entry === kept);
      if (keptRedo.length === redoStack.length) return null;
      redoStack.filter((entry) => entry !== kept).forEach(removeEntryBytes);
      redoStack.splice(0, redoStack.length, ...keptRedo);
      return 'redo';
    },
    noteEvicted: onHistoryLimit
  };
  budget.join(budgetMember);

  // OV-1365: the step-count window drops silently, as an undo window does;
  // only drops caused by the byte limit are announced.
  /** @param {HistoryEntry | null} [kept] */
  const enforceLimits = (kept = null) => {
    while (undoStack.length > maxActions) dropOldestUndo();
    budget.enforce(kept);
  };

  const captureBaseline = async (_label = 'Baseline') => {
    if (restoring.value) return;
    const checkpointRecord = await captureCheckpoint();
    const intentRecord = await captureIntent();
    clearStack(undoStack);
    clearRedo();
    intentGeneration += 1;
    setCurrentCheckpoint(checkpointRecord);
    setCurrentIntent(intentRecord);
    enforceLimits();
    touch();
  };

  // R11: a transaction belongs to one owner (a control or a gesture). An
  // ownerless action, the same owner, or an action that owns the open commit
  // joins it; another owner first settles it.
  /**
   * @param {string} label
   * @param {HistoryStepBase} options
   * @param {boolean} ownedByAction `runUndoable` opens the step and commits it.
   * @returns {Promise<HistoryTransaction | null>}
   */
  const openStep = async (label, options, ownedByAction) => {
    if (mutationAvailability()) return null;
    if (restoring.value || capturing.value) return null;
    // D-40 (N-A of #1091): numbered as it begins, before any wait below, so a
    // rerender its own edit requests in this task counts it as the requester.
    // A step that joins the open one or opens none leaves an unused number.
    const serial = ++intentStepSerial;
    const open = openTransaction();
    if (open) {
      if (
        options.owner === undefined
        || open.owner === options.owner
        || open.deferAdapterCommit
      ) return open;
      await settlePendingIntent();
      const reopened = openTransaction();
      if (reopened) return reopened;
    }

    // OV-946: a synchronous capture opens the step in this turn, so a
    // control that begins meanwhile finds it and joins it; an asynchronous
    // one holds `capturing` until it ends.
    const capture = captureIntent();
    const before = isPromiseLike(capture) ? await capture : capture;
    if (mutationAvailability()) return null;
    emitHistoryDiagnostic({ type: 'begin', scope: 'intent', label });
    /** @type {HistoryTransaction} */
    const tx = {
      label,
      before: before.intent,
      beforeSignature: before.signature,
      beforeFileIds: before.fileIds,
      closed: false,
      source: options.source || '',
      owner: options.owner,
      deferAdapterCommit: ownedByAction,
      serial,
      takeEntry: options.takeEntry,
      sessionMark: stepOpened(),
      describe: options.detail ?? null,
      figureMark: stepFigures.mark(serial)
    };
    activeTransaction = tx;
    touchTransaction();
    return tx;
  };

  /**
   * @param {string} [label]
   * @param {HistoryStepBase} [options]
   */
  const begin = (label = 'Edit', options = {}) => openStep(label, options, false);

  /** @param {HistoryTransaction | null | undefined} transaction */
  const cancel = (transaction) => {
    if (!transaction) return;
    transaction.closed = true;
    if (activeTransaction === transaction) { activeTransaction = null; touchTransaction(); }
  };

  /** @param {string} [_label] @param {{ isCurrent?: () => boolean }} [options] */
  const initializeIntentBaseline = async (_label = 'Intent baseline', { isCurrent = () => true } = {}) => {
    if (restoring.value) return false;
    cancel(openTransaction());
    const intentRecord = await captureIntent();
    if (!isCurrent()) return false;
    clearStack(undoStack);
    clearRedo();
    intentGeneration += 1;
    markSavePoint();
    currentCheckpoint = null;
    currentCheckpointSignature = '';
    setCurrentIntent(intentRecord);
    enforceLimits();
    touch();
    return true;
  };

  /**
   * @param {Pick<HistoryTransaction, 'label' | 'before' | 'beforeSignature' | 'beforeFileIds'>} transaction
   * @param {IntentRecord} afterRecord
   * @param {{ label?: string }} [options]
   * @returns {IntentEntry | null}
   */
  const buildPatchEntry = (transaction, afterRecord, options = {}) => {
    if (afterRecord.signature === transaction.beforeSignature) return null;
    const changes = buildIntentPatch(transaction.before, afterRecord.intent);
    if (changes.length === 0) return null;
    const metadataSignature = JSON.stringify(changes);
    diagnostics.byteEstimateComputations += 1;
    emitHistoryDiagnostic({ type: 'size', scope: 'intent-entry', bytes: metadataSignature.length * 2 });
    const fileIds = new Set(transaction.beforeFileIds || []);
    afterRecord.fileIds.forEach((id) => fileIds.add(id));
    return {
      type: 'intent',
      label: transaction.label || options.label || 'Edit',
      changes,
      byteSize: metadataSignature.length * 2,
      fileIds
    };
  };

  /**
   * The bookkeeping of every intent step.
   * @param {Pick<HistoryTransaction, 'label' | 'before' | 'beforeSignature' | 'beforeFileIds' | 'takeEntry' | 'sessionMark' | 'describe' | 'figureMark' | 'figures'>} from
   *   The transaction, or the last recorded intent when an action records its remainder.
   * @param {Awaited<ReturnType<typeof captureIntent>>} afterRecord
   * @param {{ label?: string }} options
   */
  const recordIntentStep = (from, afterRecord, options) => {
    setCurrentIntent(afterRecord);

    const entry = buildPatchEntry(from, afterRecord, options);
    const label = entry?.label ?? from.label;
    const detail = from.describe?.() ?? null;
    if (entry && detail) entry.detail = detail;
    if (entry) stepFigures.recordStep(entry, from);
    endStep(entry, { label, takeEntry: from.takeEntry, sessionMark: from.sessionMark, detail });
    if (!entry) {
      emitHistoryDiagnostic({ type: 'commit', scope: 'intent', label: from.label, created: false });
      releaseUnreferencedFiles();
      touch();
      return false;
    }

    emitHistoryDiagnostic({
      type: 'commit',
      scope: 'intent',
      label: entry.label,
      created: true,
      changeCount: entry.changes.length,
      bytes: entry.byteSize
    });
    enforceLimits(entry);
    touch();
    settingsStepListener(entry.changes);
    return true;
  };

  /**
   * @param {HistoryTransaction | null} transaction
   * @param {{ label?: string }} [options]
   * @param {{ label: string, stepLabel?: string } | null} [action]
   *   The `runUndoable` action whose `fn` has ended: its own label, and the name of the step it commits.
   */
  const commitIntent = async (transaction, options = {}, action = null) => {
    if (!transaction) return false;
    // OV-460: a joined action, a drag end, or a settlement may commit an
    // action's transaction while its `fn` awaits. What `fn` wrote afterwards
    // is the action's remainder, recorded as a step of its own. A cancelled
    // transaction has none, an open checkpoint captures it, and a restore
    // owns the stacks while it runs. OV-463: nor is there one under an open
    // artifact replacement or in a later intent generation, where the last
    // recorded intent also lacks what the replacement or the baseline changed.
    const recordsRemainder = () => Boolean(
      action && transaction.committedAt === intentGeneration
      && !activeCheckpoint && !activeReplacement && !restoring.value
    );
    const settled = () => transaction.closed && !recordsRemainder();
    if (settled()) return false;
    const afterRecord = await captureIntent();
    // A concurrent settlement may have committed it during the capture.
    if (settled()) return false;
    const busy = mutationAvailability();
    if (busy) { cancel(transaction); return busy; }
    if (!transaction.closed) {
      transaction.closed = true;
      transaction.committedAt = intentGeneration;
      if (activeTransaction === transaction) { activeTransaction = null; touchTransaction(); }
      return recordIntentStep(
        action ? { ...transaction, label: action.stepLabel ?? transaction.label } : transaction,
        afterRecord,
        options
      );
    }
    if (!action || afterRecord.signature === currentIntentSignature) return false;
    const remainder = {
      label: action.label,
      before: currentIntent,
      beforeSignature: currentIntentSignature,
      beforeFileIds: currentFileIds
    };
    // A transaction opened meanwhile (a control the user is typing in)
    // continues from here, so its step does not repeat the remainder.
    const open = openTransaction();
    if (open) {
      open.before = afterRecord.intent;
      open.beforeSignature = afterRecord.signature;
      open.beforeFileIds = afterRecord.fileIds;
    }
    return recordIntentStep(remainder, afterRecord, options);
  };

  /**
   * @param {HistoryTransaction | null} transaction
   * @param {{ label?: string }} [options]
   */
  const commit = (transaction, options = {}) => commitIntent(transaction, options);

  // R11: the one path that commits the open intent before another owner, a
  // checkpoint, an artifact replacement, a command, Undo, or Redo takes the
  // state. The input adapter skips its own commit of a settled transaction.
  const settlePendingIntent = async () => {
    const pending = openTransaction();
    if (!pending) return;
    const previousDeferred = Boolean(pending.deferAdapterCommit);
    pending.deferAdapterCommit = true;
    try {
      await commit(pending);
    } catch (error) {
      if (!pending.closed) pending.deferAdapterCommit = previousDeferred;
      throw error;
    }
  };

  // The `runUndoable` calls whose `fn` is being called (not awaited) now.
  let actionCallDepth = 0;
  /** @param {() => unknown} fn */
  const callAction = (fn) => {
    actionCallDepth += 1;
    try { return fn(); } finally { actionCallDepth -= 1; }
  };

  /**
   * One undoable step around `fn`, committed when `fn` ends.
   * @param {string} label
   * @param {() => unknown} fn
   * @param {{ joinsOpenStep?: boolean, owner?: unknown, source?: string, label?: string, detail?: HistoryStepBase['detail'] }} [options]
   *   `joinsOpenStep`: the call is part of the action that runs on the open step. `detail`: of a step the call opens.
   */
  const runUndoable = async (label, fn, options = {}) => {
    const sessionBusy = mutationAvailability();
    if (sessionBusy) return sessionBusy;
    if (typeof fn !== 'function') return undefined;
    if (restoring.value || capturing.value || activeCheckpoint) return fn();

    const open = openTransaction();
    const tx = open || await openStep(label, options, true);
    if (tx) { tx.deferAdapterCommit = true; touchTransaction(); }
    // OV-460: an edit made while another action is still running on the open
    // step applies at once and is a step under its own name: it names the
    // step from here on. A call the running action makes itself keeps the
    // name: one made synchronously inside its `fn`, or one that says so
    // (`joinsOpenStep`). Each action commits under the name it started with.
    // OV-464: a call that joins belongs to the action that started on the
    // step with its label, and commits under the name that action started
    // with, whatever a later action has named the step since.
    if (open?.actions && !actionCallDepth && !options.joinsOpenStep) {
      open.label = label;
      // PD-OI-112: the step is the action's now, not the control's that opened it.
      open.describe = null;
    }
    const joined = options.joinsOpenStep ? open?.actions?.find((started) => started.label === label) : null;
    const action = { label, stepLabel: joined ? joined.stepLabel : tx?.label };

    try {
      const busy = mutationAvailability();
      if (busy) { cancel(tx); return busy; }
      // The step closes when an action on it ends, so the list is never cleared.
      if (tx) (tx.actions ??= []).push(action);
      const result = await callAction(fn);
      await commitIntent(tx, options, action);
      return result;
    } catch (error) {
      cancel(tx);
      throw error;
    }
  };

  /**
   * @param {string} [label]
   * @param {HistoryStepBase} [options]
   * @returns {HistoryTransaction | Promise<HistoryTransaction> | null}
   */
  const beginCheckpoint = (label = 'Artifact change', options = {}) => {
    if (restoring.value || capturing.value) return null;
    const captureBefore = () => {
      notifyCheckpointCapture(options, 'before-start');
      // Read as the capture starts; the snapshot service takes the figure at once.
      const drawn = figureDrawn();
      const before = captureCheckpoint();
      // A project step's part keeps the intent values it changes (D-15-51),
      // so it reads the intent as it begins, as does a step after a Generate.
      const intent = options.takeEntry || currentIntentGeneration !== intentGeneration ? captureIntent() : null;
      /**
       * @param {CheckpointRecord} record
       * @param {IntentRecord | null} intentRecord
       * @returns {HistoryTransaction}
       */
      const open = (record, intentRecord) => {
        if (intentRecord) setCurrentIntent(intentRecord);
        /** @type {HistoryTransaction} */
        const transaction = {
          label,
          before: withDrawn(record, drawn),
          // The settings a committed checkpoint changed name the live values it asks to apply.
          beforeIntent: currentIntent,
          closed: false,
          source: options.source || '',
          takeEntry: options.takeEntry,
          sessionMark: stepOpened()
        };
        if (currentCheckpoint !== null) setCurrentCheckpoint(transaction.before);
        emitHistoryDiagnostic({ type: 'begin', scope: 'artifact-checkpoint', label });
        notifyCheckpointCapture(options, 'before-end');
        return transaction;
      };
      return isPromiseLike(before) || isPromiseLike(intent)
        ? Promise.all([before, intent]).then(([record, intentRecord]) => open(record, intentRecord))
        : open(before, intent);
    };

    if (!openTransaction()) return captureBefore();
    return settlePendingIntent().then(captureBefore);
  };

  /**
   * @param {HistoryTransaction | null | undefined} transaction
   * @param {HistoryStepBase} [options]
   */
  const commitCheckpoint = async (transaction, options = {}) => {
    if (!transaction || transaction.closed) return false;
    notifyCheckpointCapture(options, 'after-start');
    const drawn = figureDrawn();
    const after = withDrawn(await captureCheckpoint(), afterSideDrawn(drawn, options));
    const intent = await captureIntent();
    transaction.closed = true;
    setCurrentCheckpoint(after);
    setCurrentIntent(intent);

    if (after.signature === transaction.before.signature) {
      endStep(null, transaction);
      emitHistoryDiagnostic({
        type: 'commit',
        scope: 'artifact-checkpoint',
        label: transaction.label,
        created: false
      });
      releaseUnreferencedFiles();
      touch();
      notifyCheckpointCapture(options, 'after-end');
      return false;
    }

    const fileIds = new Set(transaction.before.fileIds);
    after.fileIds.forEach((id) => fileIds.add(id));
    const changes = buildIntentPatch(transaction.beforeIntent ?? {}, intent.intent);
    /** @type {CheckpointEntry} */
    const entry = {
      type: 'checkpoint',
      label: transaction.label || options.label || 'Artifact change',
      before: transaction.before,
      after,
      byteSize: transaction.before.byteSize + after.byteSize,
      fileIds,
      // A project step's part restores these when its drawing is not shown.
      ...(transaction.takeEntry ? { changes } : {})
    };
    endStep(entry, transaction);
    emitHistoryDiagnostic({
      type: 'commit',
      scope: 'artifact-checkpoint',
      label: entry.label,
      created: true,
      bytes: entry.byteSize
    });
    enforceLimits(entry);
    touch();
    notifyCheckpointCapture(options, 'after-end');
    committing = entry;
    try { settingsStepListener(changes, undefined, options.drawn ? !options.drawn.change : false); } finally { committing = null; }
    return true;
  };

  /**
   * @template R
   * @param {string} label
   * @param {() => R} fn
   * @param {HistoryStepOptions<Awaited<R>>} [options]
   */
  const runUndoableCheckpoint = (label, fn, options = {}) => {
    const sessionBusy = mutationAvailability();
    if (sessionBusy) return sessionBusy;
    if (typeof fn !== 'function') return undefined;
    if (restoring.value || capturing.value || activeCheckpoint) return fn();
    /** @param {HistoryTransaction | null} tx */
    const execute = (tx) => checkpointHold(async () => {
      const busy = mutationAvailability();
      if (busy) { cancel(tx); return busy; }
      activeCheckpoint = tx;
      touchTransaction();
      try {
        const result = await fn();
        if (
          typeof options.shouldCommit === 'function'
          && !options.shouldCommit(result)
        ) {
          if (tx) tx.closed = true;
          intentGeneration += 1;
          releaseUnreferencedFiles();
          return result;
        }
        await commitCheckpoint(tx, options);
        return result;
      } catch (error) {
        if (tx) tx.closed = true;
        intentGeneration += 1;
        releaseUnreferencedFiles();
        throw error;
      } finally {
        activeCheckpoint = null;
        touchTransaction();
      }
    });
    const transaction = beginCheckpoint(label, options);
    return isPromiseLike(transaction)
      ? Promise.resolve(transaction).then(execute)
      : execute(transaction);
  };

  // D-24 (OV-731): a rerender drawn from the current state is shown (D-36). While no open step changed the state (a
  // focus step a closing dialog gives back, OV-2677; an action's open step may write the Result before its intent), the
  // shown side not yet drawn keeps its figure (`undrawnShownSide`, `shownProjectPart`): Undo or Redo shows it with no
  // Python run. A fit the listener of a step's commit asks (PD-OI-114 rev 2) marks that step, a project part included.
  /** @type {CheckpointEntry | null} The checkpoint step whose commit the listener is told of. */
  let committing = null;
  const markLastStepUndrawn = () => { if (committing && !openTransaction()) committing.after.drawn = false; };
  /** @param {(stack: 'undo' | 'redo') => HistoryEntry | null | undefined} [projectPart] null: no step shows the state. */
  const keepRedrawnResult = async (projectPart) => {
    /** @param {'undo' | 'redo'} stack */
    const stepAt = (stack) => { const part = projectPart?.(stack); return part === undefined ? topEntry(stack === 'undo' ? undoStack : redoStack) : part; };
    const shownSide = () => undrawnShownSide(stepAt('undo'), stepAt('redo'), currentCheckpoint);
    const kept = shownSide();
    const keeps = () => { const now = shownSide(); return Boolean(kept) && now?.entry === kept?.entry && now?.side === kept?.side
      && !activeCheckpoint && !intentCommitOwnedByAction() && !activeReplacement && !restoring.value && !capturing.value; };
    if (!kept || !keeps()) return false;
    const record = await captureCheckpoint();
    if (!keeps() || await openStepChanged() || !keeps()) return false;
    record.drawn = true;
    const { entry, side } = kept;
    const owned = undoStack.includes(entry) || redoStack.includes(entry);
    if (owned) removeEntryBytes(entry);
    replaceSide(entry, side, record);
    if (owned) addEntryBytes(entry);
    setCurrentCheckpoint(record);
    enforceLimits(entry);
    return true;
  };

  // OV-872: what a rerender writes as its figure is shown (the Results it
  // replaces, OV-873, and the Legend rows Python drew) is drawn state, not an
  // edit: an intent step that began after the rerender was requested takes it
  // into the state it began from, so no step records it, as when no step is
  // open. Its own changes stay in it. The step that requested the rerender
  // (begun at `requestedAt` or earlier) keeps the write as its own, so its
  // Undo restores the rows from before its edit (D-24 (OV-731), D-40). Both
  // ways rest on the serial a step takes as it begins (`openStep`): a step
  // begun after the request is numbered above it, and a step whose own edit
  // made the request is numbered at or below it, also when it first waits for
  // another owner's step to settle. A request no step made, read while a step
  // is open, counts that step as the requester, so the write stays in it (as
  // before D-40; no such request source exists now). The
  // intent is read on both sides of the write in the same task, so the
  // binder's timing does not change; a snapshot service that builds the
  // intent asynchronously keeps the write in the step.
  // Arrays are leaves (`buildIntentPatch`): a drawn array replaces the whole
  // array in the step's `before`, so a write the step made to the same array
  // before the rerender binds drops out of the step (no action does so now).
  // While an intent capture runs (`capturing`, as a step begins) the write
  // is not adopted and the step that begins may record it.
  /**
   * @param {() => void} write
   * @param {{ requestedAt: number, figure?: 'replaced' | 'drawn' }} request `intentStepSerial()` when the rerender
   *   was requested. `figure`: the write replaces the shown figure (the rerender's install), or ends the drawn
   *   figure's install (its Legend): History holds the figure before or after it (`createStepFigures`).
   */
  const adoptDrawnWrite = (write, { requestedAt, figure }) => stepFigures.adopt(() => adoptWrite(write, requestedAt), requestedAt, figure);
  /** @param {() => void} write @param {number} requestedAt */
  const adoptWrite = (write, requestedAt) => {
    const open = restoring.value || capturing.value ? null : openTransaction();
    if (!open || (open.serial ?? 0) <= requestedAt) { write(); return; }
    const before = buildIntent();
    write();
    if (isPromiseLike(before)) return;
    const after = buildIntent();
    diagnostics.intentBuilds += 2;
    if (isPromiseLike(after)) return;
    const changes = buildIntentPatch(before, after);
    if (changes.length === 0) return;
    open.before = applyIntentPatch(open.before, changes, 'redo');
    open.beforeSignature = computeSignature(open.before, 'intent');
  };

  /**
   * @param {HistoryArtifactHandle} handle
   * @param {'before' | 'after'} phase @param {boolean | undefined} drawn
   */
  const finishArtifactHandleCapture = (handle, phase, drawn) => {
    if (!handle || typeof handle !== 'object') {
      throw new Error('Generated artifact capture did not return a handle.');
    }
    const retainedBytes = Number(handle.retainedBytes);
    if (!Number.isFinite(retainedBytes) || retainedBytes < 0) {
      throw new Error('Generated artifact handle has an invalid retained-byte estimate.');
    }
    emitHistoryDiagnostic({
      type: 'capture',
      scope: 'artifact-replacement',
      phase,
      bytes: retainedBytes
    });
    artifactSideDrawn.set(handle, drawn);
    return handle;
  };

  /** @param {'before' | 'after'} phase */
  const captureArtifactHandle = (phase) => {
    if (typeof captureGeneratedArtifactHandle !== 'function') {
      throw new Error('Generated artifact replacement requires a capture owner.');
    }
    capturing.value = true;
    const drawn = figureDrawn();
    if (phase === 'before') diagnostics.artifactHandleBeforeBuildCount += 1;
    else diagnostics.artifactHandleAfterBuildCount += 1;
    try {
      const handle = captureGeneratedArtifactHandle();
      if (isPromiseLike(handle)) {
        return Promise.resolve(handle)
          .then((captured) => finishArtifactHandleCapture(captured, phase, drawn))
          .finally(() => {
            capturing.value = false;
          });
      }
      const captured = finishArtifactHandleCapture(handle, phase, drawn);
      capturing.value = false;
      return captured;
    } catch (error) {
      capturing.value = false;
      throw error;
    }
  };

  /**
   * @param {HistoryStepBase | undefined} options
   * @param {'before' | 'after'} phase
   * @returns {Promise<ReplacementIntentCheckpoint>}
   */
  const captureReplacementIntentCheckpoint = async (options, phase) => {
    if (typeof options?.captureIntentCheckpoint !== 'function') {
      return { enabled: false, value: undefined };
    }
    return {
      enabled: true,
      value: await options.captureIntentCheckpoint({ phase })
    };
  };

  /**
   * @param {ReplacementIntentCheckpoint | undefined} checkpoint
   * @param {HistoryStepBase['restoreIntentCheckpoint'] | null | undefined} restore
   */
  const restoreReplacementIntentCheckpoint = async (checkpoint, restore) => {
    if (!checkpoint?.enabled || typeof restore !== 'function') return;
    restoring.value = true;
    try {
      await restore(checkpoint.value);
    } finally {
      restoring.value = false;
    }
  };

  /**
   * @param {string} [label]
   * @param {HistoryStepBase} [options]
   * @returns {Promise<HistoryTransaction | null>}
   */
  const beginArtifactReplacement = async (label = 'Generate diagram', options = {}) => {
    if (restoring.value || capturing.value) return null;
    const capturesIntent = typeof options.captureIntentCheckpoint === 'function';
    const restoresIntent = typeof options.restoreIntentCheckpoint === 'function';
    if (capturesIntent !== restoresIntent) {
      throw new Error(
        'Artifact replacement intent checkpoints require capture and restore hooks.'
      );
    }
    await settlePendingIntent();
    notifyCheckpointCapture(options, 'before-start');
    recordSessionLifecycleEvent('history.before-capture-started');
    const before = await captureArtifactHandle('before');
    recordSessionLifecycleEvent('history.before-capture-completed');
    const beforeIntentCheckpoint = await captureReplacementIntentCheckpoint(
      options,
      'before'
    );
    notifyCheckpointCapture(options, 'before-end');
    emitHistoryDiagnostic({ type: 'begin', scope: 'artifact-replacement', label });
    return {
      label,
      before,
      beforeIntentCheckpoint,
      closed: false,
      source: options.source || ''
    };
  };

  /**
   * @param {HistoryArtifactHandle} before
   * @param {HistoryArtifactHandle} after
   */
  const sameArtifactHandles = (before, after) => {
    diagnostics.artifactFingerprintComparisonCount += 1;
    const same = sameGeneratedArtifact(before, after);
    emitHistoryDiagnostic({
      type: 'compare',
      scope: 'artifact-replacement',
      equal: same
    });
    return same;
  };

  /**
   * @param {HistoryArtifactHandle | undefined} handle
   * @returns {Set<string>}
   */
  const artifactHandleFileIds = (handle) => new Set(handle?.fileIds || []);

  /**
   * @param {HistoryTransaction | null | undefined} transaction
   * @param {HistoryStepBase} [options]
   */
  const commitAppliedArtifactReplacement = async (transaction, options = {}) => {
    if (!transaction || transaction.closed) return false;
    notifyCheckpointCapture(options, 'after-start');
    const after = await captureArtifactHandle('after');
    const afterIntentCheckpoint = await captureReplacementIntentCheckpoint(
      options,
      'after'
    );
    transaction.closed = true;
    intentGeneration += 1;
    currentFileIds = artifactHandleFileIds(after);
    clearCurrentCheckpoint();

    const intentChanged = transaction.beforeIntentCheckpoint.enabled
      && afterIntentCheckpoint.enabled
      && (typeof options.compareIntentCheckpoints === 'function'
        ? !options.compareIntentCheckpoints(
            transaction.beforeIntentCheckpoint.value,
            afterIntentCheckpoint.value
          )
        : !sameJsonValue(
            transaction.beforeIntentCheckpoint.value,
            afterIntentCheckpoint.value
          ));
    if (sameArtifactHandles(transaction.before, after) && !intentChanged) {
      emitHistoryDiagnostic({
        type: 'commit',
        scope: 'artifact-replacement',
        label: transaction.label,
        created: false
      });
      releaseUnreferencedFiles();
      touch();
      notifyCheckpointCapture(options, 'after-end');
      return false;
    }

    const fileIds = artifactHandleFileIds(transaction.before);
    artifactHandleFileIds(after).forEach((id) => fileIds.add(id));
    if (intentChanged) {
      collectHistoryFileIds(transaction.beforeIntentCheckpoint.value, fileIds);
      collectHistoryFileIds(afterIntentCheckpoint.value, fileIds);
    }
    const intentCheckpointBytes = intentChanged
      ? (JSON.stringify([
          transaction.beforeIntentCheckpoint.value,
          afterIntentCheckpoint.value
        ]) || '').length * 2
      : 0;
    const namedBytes = intentCheckpointBytes
      + (Number(transaction.before.retainedBytes) || 0)
      + (Number(after.retainedBytes) || 0);
    /** @type {ArtifactReplacementEntry} */
    const entry = {
      type: 'artifact-replacement',
      label: transaction.label || options.label || 'Generate diagram',
      before: transaction.before,
      after,
      // The entry's own bytes; `addEntryBytes` counts `before` and `after` once per artifact.
      byteSize: intentCheckpointBytes,
      fileIds,
      ...(intentChanged ? {
        intentCheckpoint: {
          before: transaction.beforeIntentCheckpoint,
          after: afterIntentCheckpoint,
          restore: options.restoreIntentCheckpoint
        }
      } : {})
    };
    diagnostics.byteEstimateComputations += 1;
    diagnostics.artifactReplacementHistoryEntryCount += 1;
    recordStructuralMetric('historyReplacementCount', 1);
    emitHistoryDiagnostic({
      type: 'size',
      scope: 'artifact-replacement',
      bytes: namedBytes
    });
    endStep(entry, transaction);
    enforceLimits(entry);
    touch();
    emitHistoryDiagnostic({
      type: 'commit',
      scope: 'artifact-replacement',
      label: entry.label,
      created: true,
      bytes: namedBytes
    });
    notifyCheckpointCapture(options, 'after-end');
    return true;
  };

  /**
   * @param {HistoryArtifactHandle} handle
   * @param {{ refreshIntent?: boolean }} [options]
   */
  const restoreArtifactHandle = async (handle, { refreshIntent = true } = {}) => {
    if (typeof restoreGeneratedArtifactHandle !== 'function') {
      throw new Error('Generated artifact replacement requires a restore owner.');
    }
    restoring.value = true;
    try {
      await restoreGeneratedArtifactHandle(handle, {
        clearFailedGeneratePresentation: true
      });
    } finally {
      restoring.value = false;
    }
    clearCurrentCheckpoint();
    if (refreshIntent) await refreshCurrentIntent();
  };

  /**
   * @template R
   * @param {string} label
   * @param {(before: HistoryArtifactHandle | null) => R | Promise<R>} fn
   * @param {HistoryStepOptions<Awaited<R>>} [options]
   */
  const runUndoableArtifactReplacement = async (label, fn, options = {}) => {
    const sessionBusy = mutationAvailability();
    if (sessionBusy) return sessionBusy;
    if (typeof fn !== 'function') return undefined;
    if (restoring.value || capturing.value) return fn(null);
    const transaction = await beginArtifactReplacement(label, options);
    const busy = mutationAvailability();
    if (busy) { cancel(transaction); return busy; }
    activeReplacement = transaction;
    touchTransaction();
    try {
      const result = await fn(transaction?.before || null);
      if (
        typeof options.shouldCommit === 'function'
        && !options.shouldCommit(result)
      ) {
        if (transaction) transaction.closed = true;
        intentGeneration += 1;
        releaseUnreferencedFiles();
        touch();
        return result;
      }
      recordSessionLifecycleEvent('history.finalization-started', { label });
      await commitAppliedArtifactReplacement(transaction, options);
      recordSessionLifecycleEvent('history.finalization-completed', { label });
      return result;
    } catch (error) {
      try {
        if (transaction) {
          transaction.closed = true;
          if (typeof options.restoreAppliedArtifact === 'function') {
            restoring.value = true;
            try {
              await options.restoreAppliedArtifact(transaction.before);
            } finally {
              restoring.value = false;
            }
            clearCurrentCheckpoint();
          } else {
            recordStructuralMetric('generatedArtifactRollbackCount', 1);
            await restoreArtifactHandle(transaction.before, { refreshIntent: false });
          }
          await restoreReplacementIntentCheckpoint(
            transaction.beforeIntentCheckpoint,
            options.restoreIntentCheckpoint
          );
          await refreshCurrentIntent();
        }
        releaseUnreferencedFiles();
      } catch (_) {
        if (error && typeof error === 'object') error.artifactRestoreFailed = true;
      }
      throw error;
    } finally {
      if (activeReplacement === transaction) { activeReplacement = null; touchTransaction(); }
    }
  };

  /**
   * @param {string | undefined} label
   * @param {UndoableCommand | null | undefined} command
   * @returns {CommandEntry | null}
   */
  const normalizeCommand = (label, command) => {
    if (!command || typeof command !== 'object' || command.noop) return null;
    if (typeof command.apply !== 'function') {
      throw new Error('Undoable command requires apply().');
    }
    if (typeof command.revert !== 'function') {
      throw new Error('Undoable command requires revert().');
    }
    diagnostics.byteEstimateComputations += 1;
    const byteSize = typeof command.estimateBytes === 'function'
      ? Number(command.estimateBytes()) || 0
      : JSON.stringify(command.metadata || {}).length * 2;
    emitHistoryDiagnostic({ type: 'size', scope: 'command', bytes: byteSize });
    return {
      type: 'command',
      label: command.label || label || 'Edit',
      apply: command.apply,
      revert: command.revert,
      byteSize,
      fileIds: collectHistoryFileIds(command.metadata || {}, new Set())
    };
  };

  /** @param {unknown} result */
  const commandSucceeded = (result) => result !== false;

  /**
   * @param {{ label?: string } | null | undefined} entry
   * @param {string} action
   */
  const warnCommandNotApplied = (entry, action) => {
    const label = entry?.label ? ` "${entry.label}"` : '';
    console.warn(`Undo/redo command${label} could not ${action}; history was left unchanged.`);
  };

  const refreshCurrentIntent = async () => {
    setCurrentIntent(await captureIntent());
  };

  /**
   * @param {string} label
   * @param {() => UndoableCommand | null | undefined | Promise<UndoableCommand | null | undefined>} buildCommand
   */
  const runUndoableCommand = async (label, buildCommand) => {
    const sessionBusy = mutationAvailability();
    if (sessionBusy) return sessionBusy;
    if (typeof buildCommand !== 'function') return false;
    if (!restoring.value && !capturing.value) await settlePendingIntent();
    const preparedCommand = await buildCommand();
    const busy = mutationAvailability();
    if (busy) return busy;
    const command = normalizeCommand(label, preparedCommand);
    if (!command) return false;

    if (restoring.value || capturing.value) {
      const applied = commandSucceeded(await command.apply());
      if (applied) touch();
      return applied;
    }

    const applied = commandSucceeded(await command.apply());
    if (!applied) {
      warnCommandNotApplied(command, 'apply');
      return false;
    }
    await refreshCurrentIntent();
    endStep(command, command);
    enforceLimits(command);
    touch();
    return true;
  };

  /**
   * @param {IntentEntry} entry
   * @param {'undo' | 'redo'} direction
   * @param {'before' | 'after' | null} [side] The side whose held figure may show it.
   */
  const applyIntentEntry = async (entry, direction, side = null) => {
    const nextIntent = applyIntentPatch(currentIntent || {}, entry.changes, direction);
    restoring.value = true;
    const drawn = await stepFigures.apply(entry, side, async (figure) => {
      await applyIntent(nextIntent, { changes: entry.changes, direction, ...(figure ? { figure } : {}) });
    }).finally(() => { restoring.value = false; });
    const signature = computeSignature(nextIntent, 'intent-restore');
    setCurrentIntent({
      intent: nextIntent,
      signature,
      fileIds: collectIntentFileIds(nextIntent)
    });
    // The restored live setting values return to the Result once applied (6.4).
    settingsStepListener(entry.changes, direction, false, drawn);
  };

  /** @param {CheckpointRecord} record */
  const applyCheckpointEntry = async (record) => {
    await restoreReported({ figureDrawn, figureRestored }, record.drawn, async () => {
      restoring.value = true;
      try {
        await applyCheckpoint(record.checkpoint, { drawn: record.drawn });
      } finally {
        restoring.value = false;
      }
      // A checkpoint's figure can predate the apply of its live values (the
      // Redo of Reset Settings); one already equal applies nothing.
      settingsStepListener(null);
    });
    setCurrentCheckpoint(record);
    await refreshCurrentIntent();
  };

  /**
   * @param {ArtifactReplacementEntry} entry
   * @param {'undo' | 'redo'} direction
   */
  const applyArtifactReplacementEntry = async (entry, direction) => {
    const handle = direction === 'undo' ? entry.before : entry.after;
    const intent = entry.intentCheckpoint;
    await restoreReported({ figureDrawn, figureRestored }, artifactSideDrawn.get(handle), async () => {
      await restoreArtifactHandle(handle, { refreshIntent: !intent });
      if (!intent) return;
      await restoreReplacementIntentCheckpoint(direction === 'undo' ? intent.before : intent.after, intent.restore);
      await refreshCurrentIntent();
    });
  };

  /**
   * @param {CommandEntry} entry
   * @param {'undo' | 'redo'} direction
   */
  const applyCommandWithFlag = async (entry, direction) => {
    restoring.value = true;
    try {
      const result = direction === 'undo' ? await entry.revert() : await entry.apply();
      return commandSucceeded(result);
    } finally {
      restoring.value = false;
    }
  };

  // D-15-53: the Session-level values the step changed with this drawing's.
  /** @param {HistoryEntry} entry @param {'undo' | 'redo'} direction */
  const restoreSessionPart = async (entry, direction) => {
    if (!entry.session) return;
    restoring.value = true;
    try {
      await applySessionPart(entry.session, direction);
    } finally {
      restoring.value = false;
    }
  };

  // SE-04: the focused control's open intent is settled first, so an Undo is
  // never recorded afterward as a new edit that clears Redo.
  const settleBeforeTraversal = async () => {
    const busy = historyAvailability();
    if (busy || restoring.value) return busy;
    await settlePendingIntent();
    return historyAvailability();
  };

  // OV-1339: the busy answer for the step an Undo (or Redo) takes next, the
  // top of its stack. The action and its enabled state read this one check.
  /** @param {HistoryEntry[]} stack */
  const topStepAvailability = (stack) => (
    stack.length > 0 ? stepAvailability(stack[stack.length - 1]) : null
  );

  /** @param {() => Promise<unknown>} step */
  const traverse = async (step) => {
    traversals.value += 1;
    try {
      return await step();
    } finally {
      traversals.value -= 1;
    }
  };

  /**
   * Undo or Redo of the top step of its stack, which then moves to the other stack. An intent step's side may show
   * with its held figure: Undo shows `before`, Redo `after`.
   * @param {'undo' | 'redo'} direction
   */
  const traverseTop = (direction) => traverse(async () => {
    const [from, to] = direction === 'undo' ? [undoStack, redoStack] : [redoStack, undoStack];
    const busy = await settleBeforeTraversal();
    if (busy) return busy;
    if (restoring.value || from.length === 0) return false;
    const stepBusy = topStepAvailability(from);
    if (stepBusy) return stepBusy;
    const entry = from[from.length - 1];
    stepFigures.traversed();
    if (entry.type === 'command') {
      if (!await applyCommandWithFlag(entry, direction)) {
        warnCommandNotApplied(entry, direction);
        return false;
      }
      await refreshCurrentIntent();
    } else if (entry.type === 'checkpoint') {
      await applyCheckpointEntry(direction === 'undo' ? entry.before : entry.after);
    } else if (entry.type === 'artifact-replacement') {
      await applyArtifactReplacementEntry(entry, direction);
    } else {
      await applyIntentEntry(entry, direction, direction === 'undo' ? 'before' : 'after');
    }
    await restoreSessionPart(entry, direction);
    from.pop();
    to.push(entry);
    enforceLimits(entry);
    touch();
    return true;
  });
  const undo = () => traverseTop('undo');
  const redo = () => traverseTop('redo');

  // D-15-51: this drawing's part of a project step (Reset all drawings). An
  // intent part restores only the values still as the step left them (a
  // later step of this drawing on the same path is kept, OIC-030); a value
  // a redraw only laid out anew is as left (`editedPartOf`, OV-1655). A
  // checkpoint part restores its checkpoint when `whole` (its drawing is
  // shown and kept every newer step, OV-1169), and otherwise the intent
  // values it changed; the Result shows them when the drawing is shown again
  // (departed signature).
  /**
   * @param {IntentEntry | CheckpointEntry} entry
   * @param {'undo' | 'redo'} direction
   * @param {boolean} whole
   */
  const applyProjectPart = (entry, direction, whole) => traverse(async () => {
    stepFigures.traversed();
    if (entry.type === 'checkpoint' && whole) {
      await applyCheckpointEntry(direction === 'undo' ? entry.before : entry.after);
    } else {
      await refreshCurrentIntent();
      const changes = projectPartChanges(entry, currentIntent, direction, editedPartOf);
      if (changes.length > 0) await applyIntentEntry({ ...entry, type: 'intent', changes }, direction);
    }
    touch();
  });
  // The router's own traversal steps (a project step, a Session-level value)
  // run while this History restores, so no edit they cause records a step.
  /** @param {() => unknown} fn */
  const restoreWith = (fn) => traverse(async () => {
    stepFigures.traversed();
    restoring.value = true;
    try { await fn(); } finally { restoring.value = false; }
    touch();
  });
  /** @param {'undo' | 'redo'} stack */
  const topSequence = (stack) => topEntry(stack === 'undo' ? undoStack : redoStack)?.sequence ?? null;
  // The entries of a stack, its top last.
  /** @param {'undo' | 'redo'} stack @returns {readonly HistoryEntry[]} */
  const stackEntries = (stack) => [...(stack === 'undo' ? undoStack : redoStack)];
  const dropRedo = () => {
    if (redoStack.length === 0) return;
    clearRedo();
    touch();
  };

  /** @param {HistoryEntry[]} stack */
  const canTraverse = (stack) => (
    stack.length > 0 && !restoring.value && !historyAvailability() && !topStepAvailability(stack)
  );
  const canUndo = () => canTraverse(undoStack);
  const canRedo = () => canTraverse(redoStack);

  /**
   * The one listener of the settings a History step records, a checkpoint
   * commits, or an Undo or Redo restores (`null`: any setting, a checkpoint
   * restore). The composition root registers it once both History and the
   * automatic rerender exist (R1 (c), PD-OI-102).
   * @param {SettingsStepListener} listener
   *   `direction`: set when the call restores an intent step, which way it went. `undrawn`: a checkpoint
   *   commit whose caller said its figure is not the one its state draws (the caller then asks for the automatic
   *   rerender itself); a restore tells `figureRestored`. `drawn`: an intent step's restore shows a figure History
   *   held, drawn by Python for its state, so no fit is owed.
   */
  const setSettingsStepListener = (listener) => { settingsStepListener = listener; };

  return {
    setSettingsStepListener,
    mutationPending: () => {
      void transactionRevision.value;
      return Boolean(restoring.value || capturing.value || intentCommitOwnedByAction());
    },
    begin,
    beginArtifactReplacement,
    beginCheckpoint,
    cancel,
    captureBaseline,
    canRedo,
    canUndo,
    commit,
    commitAppliedArtifactReplacement,
    commitCheckpoint,
    getCurrentCheckpoint: () => currentCheckpoint,
    getCurrentCheckpointSignature: () => currentCheckpointSignature,
    getCurrentIntent: () => currentIntent,
    getCurrentIntentSignature: () => currentIntentSignature,
    getDiagnostics: () => ({ ...diagnostics, retainedEntryBytes: totalEntryBytes + uniqueArtifactBytes(retainedArtifacts()) }),
    getRedoCount: () => redoStack.length,
    getUndoCount: () => undoStack.length,
    hasChangesSinceSavePoint,
    markChangeOutsideHistory,
    historyAvailability,
    keepRedrawnResult,
    markLastStepUndrawn,
    adoptDrawnWrite,
    intentStepSerial: () => intentStepSerial,
    traversalPending: () => traversals.value > 0,
    initializeIntentBaseline,
    markSavePoint,
    redo,
    applyProjectPart,
    restoreWith,
    topSequence,
    stackEntries,
    lostStepAfter: (/** @type {number} */ sequence) => droppedThrough > sequence,
    dropRedo,
    settleBeforeTraversal,
    // PD-OI-090: a drawing that is shown again takes the shared selections in
    // its intent that changed meanwhile as its current intent, so its Undo and
    // Redo restore only what its own steps changed.
    refreshCurrentIntent,
    restoring,
    capturing,
    revision,
    runUndoable,
    runUndoableArtifactReplacement,
    runUndoableCheckpoint,
    runUndoableCommand,
    // R11: the open step ends now, in this History (a drawing switch).
    settlePendingIntent,
    // The Session values the open step opened with, if a step is open.
    openStepMark: () => openTransaction()?.sessionMark ?? null,
    heldIdentities,
    undo
  };
};

/**
 * @typedef {{ drawingId: DrawingId, entry: IntentEntry | CheckpointEntry }} ProjectPart
 * @typedef {object} ProjectListStep
 *   An operation on the drawing list (R11): its owner (`app/drawing-list.js`)
 *   applies it with `apply`, takes it back with `undo`, and applies it again
 *   with `redo`, each in one call, the switch of the shown drawing included
 *   (R16-2). The router moves the Histories on `undo` and `redo`.
 * @property {() => void} [apply] The first application, which gives a new drawing its History; `redo` when absent.
 * @property {() => void} redo
 * @property {() => void} undo
 * @property {() => Iterable<string>} [fileIds] After `apply`: the files a drawing it takes out binds, which
 *   the step keeps stored until it is evicted (R11, R16-3).
 * @property {() => HistoryBusy | null} [busy] Why its Undo and Redo wait now (they switch the shown drawing: the
 *   drawing switch's wait for work outside History), or null.
 * @typedef {{ redo: () => void, undo: () => void, added: DrawingId[], removed: DrawingId[],
 *   busy?: () => HistoryBusy | null }} ProjectListPart
 *   A list step with the drawings it gave a History (`addMember`) and took one
 *   from (`removeMember`) when it was applied.
 * @typedef {{
 *   type: 'project', label: string, sequence: number, parts: ProjectPart[], session: IntentEntry | null,
 *   list: ProjectListPart | null, byteSize: number, fileIds: Set<string>, detail: HistoryStepDetail | null
 * }} ProjectEntry
 *   A step of the project stream: its part in each drawing it changed (Reset
 *   all drawings), the Session-level values it changed (R15-23), or an
 *   operation on the drawing list. The router keeps beside it the Histories
 *   of the drawings that are out of the list while the step is as it is.
 * @typedef {{ sequence: number, label: string, detail: HistoryStepDetail | null }} HistoryTimelineStep
 *   A step as the History list shows it: its identity (`sequence`), its label, and its detail.
 * @typedef {{ undo: HistoryTimelineStep[], redo: HistoryTimelineStep[], start: { label: string, trimmed: boolean } }} HistoryTimeline
 *   The shown drawing's steps and the project steps (PD-OI-112): `undo` in the order Undo takes
 *   them (the first is the current state), `redo` in the order Redo takes them, and the state
 *   before them all: the label of the last baseline, `trimmed` once the step limit or the byte
 *   budget dropped a step after it.
 * @typedef {object} SessionHistoryPorts
 *   The capture and restore of the Session-level values, which no drawing owns.
 * @property {() => HistoryIntent} buildIntent Synchronous: a step's end reads it.
 * @property {(intent: HistoryIntent, context: { changes: HistoryIntentChange[], direction: 'undo' | 'redo' }) => unknown} applyIntent
 * @typedef {HistoryBudgetOptions & {
 *   drawingIds: readonly DrawingId[],
 *   activeDrawingId: () => DrawingId,
 *   managerOptions: (drawingId: DrawingId) => HistoryManagerOptions,
 *   sessionHistory: SessionHistoryPorts,
 *   makeRef?: <T>(value: T) => { value: T },
 *   maxActions?: number,
 *   onHistoryLimit?: (message: string) => void
 * }} HistoryRouterOptions
 *   The drawings at start, each with its own History (the router's members
 *   change with `addMember`, `removeMember`, and `replaceMembers`; the
 *   factory makes the options of each member's History); the shown drawing, whose History
 *   Undo and Redo walk; the capture and restore of one drawing's History and
 *   of the Session-level values; and the budget every History shares.
 */

// The budget member of the project stream (D-15-52).
const PROJECT_STREAM = Symbol('project stream');

// PD-OI-090: each drawing has its own History. The router keeps the manager
// API and routes it to the shown drawing's manager; a step that a call opened
// closes in the manager that opened it, also after a drawing switch. A save
// point and the baselines cover every drawing; the settings-step listener
// hears the shown drawing's steps; a mutation or traversal pending in any
// drawing is pending. The managers share one byte budget and one file
// retention (`createHistoryBudget`).
//
// D-15-51, D-15-52, R15-23, D-15-53: the router also keeps the project
// stream. A step of it is a project operation (Reset all drawings: a part in
// each drawing) or a step that changed Session-level values alone (the
// Session title, the app settings, the LOSAT execution, the drafts). The
// router reads those values at the end of every step: a step that changed a
// drawing value is that drawing's step whole, and the Session-level values it
// changed are its entry's `session` part, restored with it where still as it
// left them. Undo takes the newer of the shown drawing's and the project's
// top steps, Redo the older. A new project step clears every Redo; a new
// drawing step clears its own and the project's. Eviction drops hidden
// drawings' steps first, then project steps, then the shown drawing's.
//
// R11, R16-3: the router owns which drawings have a History. `addMember`
// gives a new drawing an empty History; `removeMember` hands a drawing's
// History to the open project step that removes it, which holds it, its
// bytes, and its files until the step is evicted (a step that is not recorded
// gives it back); `replaceMembers` (a Load) clears the project stream and
// every History, then installs the new list.
/**
 * The composition root's port to whether a drawing's figure is the one its state draws (D-24 (OV-731), D-174).
 * @typedef {{ drawn: (drawingId: DrawingId) => boolean, restored: (drawingId: DrawingId, drawn: boolean | undefined) => void }} FigureDrawnPort
 *   `drawn`: the one reader (`figureDrawn`); `restored`: History restored a side whose figure was `drawn` (`figureRestored`).
 */
/**
 * The composition root's listener of the settings a step records, commits, or restores (`setSettingsStepListener`).
 * @typedef {(changes: readonly HistoryIntentChange[] | null, direction?: 'undo' | 'redo', undrawn?: boolean, drawn?: boolean) => void} SettingsStepListener
 */
/**
 * Connects the settings-step listener to one drawing's History: it hears that drawing's steps only while it is shown.
 * @param {{ setSettingsStepListener: (listener: SettingsStepListener) => void }} manager
 * @param {DrawingId} drawingId @param {() => DrawingId} activeDrawingId @param {SettingsStepListener | null} listener
 */
const listenToShownSteps = (manager, drawingId, activeDrawingId, listener) => {
  if (!listener) return;
  manager.setSettingsStepListener((changes, direction, undrawn, drawn) => {
    if (drawingId === activeDrawingId()) listener(changes, direction, undrawn, drawn);
  });
};

/**
 * Why a project step waits now, or null: a drawing list step waits while work outside History runs (its `busy`).
 * Undo and Redo, their enabled state and their titles read it of the step they would take (R11).
 * @param {ProjectEntry | null | undefined} project
 * @returns {HistoryBusy | null}
 */
const projectStepWait = (project) => project?.list?.busy?.() ?? null;
/**
 * The walk a pick in the History list takes to the state right after the step `target` (its sequence; `null`: the
 * state before every kept step), over the steps Undo and Redo take in order: its direction and its steps, or null
 * when no kept step has `target`.
 * @param {HistoryTimelineStep[]} undo
 * @param {HistoryTimelineStep[]} redo
 * @param {number | null} target
 * @returns {{ direction: 'undo' | 'redo', steps: HistoryTimelineStep[] } | null}
 */
const walkOf = (undo, redo, target) => {
  const back = target === null ? undo.length : undo.findIndex((step) => step.sequence === target);
  const forward = redo.findIndex((step) => step.sequence === target) + 1;
  if (back < 0 && forward === 0) return null;
  return back >= 0 ? { direction: 'undo', steps: undo.slice(0, back) } : { direction: 'redo', steps: redo.slice(0, forward) };
};
/**
 * Why a walk waits now: the wait of the first of its steps that is a project step and would wait
 * (`projectStepWait`), or null (also for no walk).
 * @param {{ direction: 'undo' | 'redo', steps: HistoryTimelineStep[] } | null} walk
 * @param {readonly ProjectEntry[]} projectUndo
 * @param {readonly ProjectEntry[]} projectRedo
 * @returns {HistoryBusy | null}
 */
const walkStepWait = (walk, projectUndo, projectRedo) => {
  const stack = walk?.direction === 'undo' ? projectUndo : projectRedo;
  for (const step of walk?.steps ?? []) {
    const wait = projectStepWait(stack.find((entry) => entry.sequence === step.sequence));
    if (wait) return wait;
  }
  return null;
};
/** @param {{ restoring: { readonly value: boolean }, historyAvailability: () => unknown }} manager */
const managerIdle = (manager) => !manager.restoring.value && !manager.historyAvailability();

// The files a project step keeps: those its held Histories name and those of
// its drawing parts. The shown drawing's part may join `parts` after the step
// is recorded, and a part's files may change, so they are read each time
// (OV-2761).
/** @param {readonly ProjectPart[]} parts @param {Iterable<string>} heldFileIds */
const projectStepFileIds = (parts, heldFileIds) => {
  const fileIds = new Set(heldFileIds);
  parts.forEach(({ entry }) => entry.fileIds.forEach((id) => fileIds.add(id)));
  return fileIds;
};

/**
 * @typedef {{ budgetMembers: readonly HistoryBudgetMember[] }} BudgetHolder
 * @typedef {{ histories: readonly BudgetHolder[], undo: readonly ProjectEntry[], redo: readonly ProjectEntry[] }} CapturedFiles
 */
/**
 * What `createLoadCaptures` returns: `hold` adds a capture and returns it, `release` lets it go and the budget lets go
 * of the files no member names any more (a second call does nothing), `withFileIds` adds the files of every held
 * capture to `ids` and returns it.
 * @template T
 * @typedef {{ hold: (captured: T) => T, release: (captured: T) => void, withFileIds: (ids: Set<string>) => Set<string> }} LoadCaptures
 */
/**
 * The members Loads captured for their rollbacks, each held until its Load ends (OV-3509): the files they name, those
 * of each captured History's budget members and of the project steps with the Histories the steps hold
 * (`heldBy`), stay stored.
 * @template {CapturedFiles} T
 * @param {WeakMap<ProjectEntry, readonly BudgetHolder[]>} heldBy
 * @param {Pick<HistoryBudget, 'releaseUnreferencedFiles'>} budget The router's budget, whose file retention runs
 *   when a capture is let go, so the previous project's files leave when the Load ends, not at the next step.
 * @returns {LoadCaptures<T>}
 */
const createLoadCaptures = (heldBy, budget) => {
  /** @type {Set<T>} */
  const captures = new Set();
  /** @param {Set<string>} ids @param {readonly BudgetHolder[]} held */
  const addHeld = (ids, held) => held.forEach(({ budgetMembers }) => budgetMembers.forEach((member) => member.retainedFileIds().forEach((id) => ids.add(id))));
  return {
    hold: (captured) => {
      captures.add(captured);
      return captured;
    },
    release: (captured) => {
      if (captures.delete(captured)) budget.releaseUnreferencedFiles();
    },
    withFileIds: (ids) => {
      for (const { histories, undo, redo } of captures) {
        addHeld(ids, histories);
        [...undo, ...redo].forEach((entry) => {
          entry.fileIds.forEach((id) => ids.add(id));
          addHeld(ids, heldBy.get(entry) ?? []);
        });
      }
      return ids;
    }
  };
};

/** @param {HistoryRouterOptions} options */
export const createHistoryRouter = ({
  drawingIds,
  activeDrawingId,
  managerOptions,
  sessionHistory,
  makeRef = makeBox,
  maxActions = DEFAULT_MAX_ACTIONS,
  onHistoryLimit = () => {},
  ...budgetOptions
}) => {
  /** @type {Map<HistoryBudgetMember, DrawingId | typeof PROJECT_STREAM>} The stream of each budget member. */
  const memberStreams = new Map();
  /** @param {HistoryBudgetMember} member */
  const evictionRank = (member) => {
    const stream = memberStreams.get(member);
    if (stream === PROJECT_STREAM) return 1;
    return stream === activeDrawingId() ? 2 : 0;
  };
  const budget = createHistoryBudget({
    ...budgetOptions,
    evictionOrder: (members) => [...members].sort((left, right) => evictionRank(left) - evictionRank(right))
  });
  /** @param {DrawingId | typeof PROJECT_STREAM} stream @param {HistoryBudgetMember} member */
  const joinBudget = (stream, member) => { memberStreams.set(member, stream); budget.join(member); };
  /** @param {DrawingId} drawingId @returns {HistoryBudgetMember[]} The members that left. */
  const leaveBudget = (drawingId) => [...memberStreams]
    .filter(([, stream]) => stream === drawingId)
    .map(([member]) => { memberStreams.delete(member); budget.leave(member); return member; });

  let sequence = 0;
  /** @type {ProjectEntry[]} */
  const projectUndo = [];
  /** @type {ProjectEntry[]} */
  const projectRedo = [];
  const projectRevision = makeRef(0);
  const touchProject = () => { projectRevision.value += 1; };
  /** @returns {SessionMark} */
  const sessionRecord = () => {
    const intent = cloneIntentValue(sessionHistory.buildIntent());
    return { intent, signature: JSON.stringify(intent) };
  };
  /** @param {SessionMark} record @param {HistoryIntentChange[]} changes @param {'undo' | 'redo'} [direction] */
  const patchedRecord = (record, changes, direction = 'redo') => {
    const intent = applyIntentPatch(record.intent, changes, direction);
    return { intent, signature: JSON.stringify(intent) };
  };
  /** @param {SessionMark} from @param {SessionMark} to */
  const recordChanges = (from, to) => (from.signature === to.signature ? [] : buildIntentPatch(from.intent, to.intent));
  // The Session-level values as the last step left them.
  let sessionCurrent = sessionRecord();

  // The newest project step the limit or the budget dropped from Undo, as a drawing's History keeps its own (OV-1169).
  let projectDroppedThrough = -1;
  const dropOldestProject = () => {
    projectDroppedThrough = Math.max(projectDroppedThrough, projectUndo.shift()?.sequence ?? -1);
  };
  /** @param {ProjectEntry} entry */
  const pushProject = (entry) => {
    projectUndo.push(entry);
    projectRedo.length = 0;
    every().forEach((manager) => manager.dropRedo());
    // The step-count window drops silently (OV-1365).
    while (projectUndo.length > maxActions) dropOldestProject();
    budget.enforce(entry);
    touchProject();
  };
  // The Session-level values a step changed. A step that changed a drawing value (`mark` null) takes every change
  // since the last step ended, so it keeps one made outside any step (D-15-53 2). A step that changed none takes only
  // the changes since it opened (`mark`); an earlier one stays for the next step.
  /** @param {string} label @param {SessionMark | null} [mark] @returns {IntentEntry | null} */
  const sessionStep = (label, mark = null) => {
    const after = sessionRecord();
    const changes = recordChanges(mark ?? sessionCurrent, after);
    sessionCurrent = mark ? patchedRecord(sessionCurrent, changes) : after;
    return changes.length > 0
      ? { type: 'intent', label, changes, byteSize: JSON.stringify(changes).length * 2, fileIds: new Set() }
      : null;
  };
  // The project step of a step's end: its parts, the Histories it removed,
  // and the Session-level values it changed; none when it has none of them.
  /**
   * @param {string} label @param {number} stamp @param {ProjectPart[]} parts @param {IntentEntry | null} session
   * @param {HistoryStepDetail | null} [detail]
   * @param {HeldHistory[]} [held] @param {ProjectListPart | null} [list]
   * @param {Iterable<string>} [heldFileIds] The files of the drawings a list step took out.
   */
  const recordProjectStep = (label, stamp, parts, session, detail = null, held = [], list = null, heldFileIds = []) => {
    if (!session && parts.length === 0 && held.length === 0 && !list) return;
    /** @type {ProjectEntry} */
    const entry = {
      type: 'project', label, sequence: stamp, parts, session, list, detail,
      get fileIds() { return projectStepFileIds(parts, heldFileIds); },
      get byteSize() { return projectEntryBytes(parts, session); }
    };
    if (held.length > 0) heldBy.set(entry, held);
    pushProject(entry);
  };
  /**
   * @param {HistoryEntry | null} entry @param {string} label @param {SessionMark | null} mark
   * @param {HistoryStepDetail | null} detail
   * @returns {IntentEntry | null}
   */
  const stepEnded = (entry, label, mark, detail) => {
    const stamp = ++sequence;
    const session = sessionStep(label, entry ? null : mark);
    if (!entry) {
      recordProjectStep(label, stamp, [], session, detail);
      return null;
    }
    entry.sequence = stamp;
    if (projectRedo.length > 0) { projectRedo.length = 0; touchProject(); }
    return session;
  };

  /**
   * A refusal of a membership call, through the diagnostic owner (R6).
   * @param {string} operation @param {'UNKNOWN_DRAWING' | 'DUPLICATE_DRAWING' | 'NO_PROJECT_STEP'} reason
   * @param {DrawingId} drawingId
   */
  const membershipError = (operation, reason, drawingId) => diagnosticError(
    'INPUT_INVALID', { field: 'drawing', reason, drawingId }, { stage: 'history-router', operation }
  );
  /** @param {DrawingId} drawingId A new History of the drawing, empty (R11). */
  const memberHistory = (drawingId) => createHistoryManager({
    ...managerOptions(drawingId),
    onHistoryLimit,
    stepOpened: sessionRecord,
    stepEnded,
    applySessionPart: (part, direction) => applySession(part, direction, { asLeft: true }),
    // Read at each capture, so the reader the composition root registers later reaches every member.
    figureDrawn: () => figurePort?.drawn(drawingId),
    figureRestored: (drawn) => figurePort?.restored(drawingId, drawn),
    checkpointHold: (run) => (checkpointHold ?? holdNothing)(run),
    budget: {
      ...budget,
      join: (member) => joinBudget(drawingId, member),
      // OV-1260 keeps the step the user just recorded, undid or redid in the
      // shown drawing; a hidden drawing's step drops in the order that follows
      // the shown drawing (A3 review Low 4).
      enforce: (kept) => budget.enforce(drawingId === activeDrawingId() ? kept : null)
    }
  });
  /**
   * @typedef {ReturnType<typeof memberHistory>} DrawingHistory One drawing's History.
   * @typedef {{ drawingId: DrawingId, history: DrawingHistory, budgetMembers: HistoryBudgetMember[] }} HeldHistory
   *   The History of a drawing that a project step removed (R16-3): no call
   *   reaches it, and the step that holds it counts its bytes and files.
   */
  /** @type {Map<DrawingId, DrawingHistory>} The History of each member drawing. */
  const managers = new Map();
  /** @type {WeakMap<ProjectEntry, HeldHistory[]>} The Histories each project step holds. */
  const heldBy = new WeakMap();
  /** @type {SettingsStepListener | null} */
  let settingsStepListener = null;
  /** @type {FigureDrawnPort | null} */
  let figurePort = null;
  /** @type {CheckpointHold | null} The composition root's hold over the rerender a checkpoint step asks for. */ let checkpointHold = null;
  /** @param {DrawingId} drawingId An empty History for a drawing that has none (R11). */
  const installMember = (drawingId) => {
    const manager = memberHistory(drawingId);
    listenToShownSteps(manager, drawingId, activeDrawingId, settingsStepListener);
    managers.set(drawingId, manager);
  };
  /** @param {readonly DrawingId[]} drawingIds @param {string} operation Refuses a repeated ID. */
  const requireDistinct = (drawingIds, operation) => {
    const repeated = drawingIds.find((drawingId, index) => drawingIds.indexOf(drawingId) !== index);
    if (repeated !== undefined) throw membershipError(operation, 'DUPLICATE_DRAWING', repeated);
  };
  requireDistinct(drawingIds, 'createHistoryRouter');
  drawingIds.forEach(installMember);
  /** @param {DrawingId} drawingId */
  const managerOf = (drawingId) => {
    const manager = managers.get(drawingId);
    if (!manager) throw membershipError('managerOf', 'UNKNOWN_DRAWING', drawingId);
    return manager;
  };
  const every = () => [...managers.values()];
  const others = () => [...managers].filter(([drawingId]) => drawingId !== activeDrawingId()).map(([, manager]) => manager);
  // The manager API the router routes; every member has the same.
  const template = managerOf(drawingIds[0]);
  const projectEntries = () => [...projectUndo, ...projectRedo];
  // The removals of each open project step (R16-3); a removal joins the newest.
  /** @type {HeldHistory[][]} */
  const openRemovals = [];
  const openParts = /** @type {ProjectPart[][]} */ ([]); // An open project step's parts keep their files (OV-2761).
  // The budget members of the held Histories: those the project steps hold and those an open project step removed.
  const heldHistories = () => [...projectEntries().flatMap((entry) => heldBy.get(entry) ?? []), ...openRemovals.flat()];
  const heldMembers = () => heldHistories()
    .flatMap(({ budgetMembers }) => budgetMembers);
  // The members a Load captured for its rollback, held until the Load ends (`releaseCapturedMembers`): the files
  // they name stay stored, so a rollback gives back drawings whose files are there (OV-3509).
  /** @type {LoadCaptures<CapturedMembers>} */
  const loadCaptures = createLoadCaptures(heldBy, budget);
  /** @param {HeldHistory} held Gives a held History back to the router. */
  const reinstate = ({ drawingId, history, budgetMembers }) => {
    managers.set(drawingId, history);
    budgetMembers.forEach((member) => joinBudget(drawingId, member));
  };
  /** @param {DrawingId} drawingId @returns {HeldHistory} A member's History, out of the router. */
  const takeOut = (drawingId) => {
    const history = managerOf(drawingId);
    managers.delete(drawingId);
    return { drawingId, history, budgetMembers: leaveBudget(drawingId) };
  };
  // A list step's Undo or Redo: the Histories it holds come back first (the
  // drawings it brings back), and those of the drawings it takes out leave
  // last, held by the step for the other direction (R16-3).
  /** @param {ProjectEntry} entry @param {ProjectListPart} list @param {'undo' | 'redo'} direction */
  const traverseList = (entry, list, direction) => {
    (heldBy.get(entry) ?? []).forEach(reinstate);
    heldBy.delete(entry);
    if (direction === 'undo') list.undo(); else list.redo();
    const held = (direction === 'undo' ? list.added : list.removed).map(takeOut);
    if (held.length > 0) heldBy.set(entry, held);
  };
  joinBudget(PROJECT_STREAM, {
    entryBytes: () => heldMembers().reduce(
      (bytes, member) => bytes + member.entryBytes(), projectEntries().reduce((bytes, entry) => bytes + entry.byteSize, 0)
    ),
    retainedArtifacts: () => heldMembers().flatMap((member) => member.retainedArtifacts()),
    dropOldestFigure: () => heldMembers().some((member) => member.dropOldestFigure()),
    retainedFileIds: () => loadCaptures.withFileIds(new Set([
      ...[...projectEntries(), ...openParts.flat().map(({ entry }) => entry)].flatMap((entry) => [...entry.fileIds]),
      ...heldMembers().flatMap((member) => [...member.retainedFileIds()])
    ])),
    dropOldestStep: (kept) => {
      if (projectUndo.length > 0 && projectUndo[0] !== kept) { dropOldestProject(); touchProject(); return 'undo'; }
      const keptRedo = projectRedo.filter((entry) => entry === kept);
      if (keptRedo.length === projectRedo.length) return null;
      projectRedo.splice(0, projectRedo.length, ...keptRedo);
      touchProject();
      return 'redo';
    },
    noteEvicted: onHistoryLimit
  });

  // A project step's Session-level values, or a drawing entry's (`asLeft`:
  // only where still as its step left them). A value changed outside any
  // step stays a change for the next step (D-15-53).
  /** @param {IntentEntry} entry @param {'undo' | 'redo'} direction @param {{ asLeft?: boolean }} [options] */
  const applySession = async (entry, direction, { asLeft = false } = {}) => {
    const live = sessionRecord().intent;
    const changes = asLeft ? changesAsLeft(live, entry.changes, direction) : entry.changes;
    if (changes.length === 0) return;
    await sessionHistory.applyIntent(applyIntentPatch(live, changes, direction), { changes, direction });
    sessionCurrent = patchedRecord(sessionCurrent, changes, direction);
  };
  // Every drawing settles its open step and none restores; the Session-level
  // values apply first (a drawing's queued palette restores under the
  // Instant Preview flag it was queued with, OV-1160), then the parts of the
  // drawings that are not shown, the shown drawing's last, while the shown
  // drawing's History restores (no edit they cause records a step).
  /** @param {ProjectEntry} entry @param {'undo' | 'redo'} direction */
  const traverseProject = async (entry, direction) => {
    for (const manager of every()) {
      const busy = await manager.settleBeforeTraversal();
      if (busy) return busy;
    }
    const [from, to] = direction === 'undo' ? [projectUndo, projectRedo] : [projectRedo, projectUndo];
    if (every().some((manager) => manager.restoring.value) || from[from.length - 1] !== entry) return false;
    const shownId = activeDrawingId();
    const shown = managerOf(shownId);
    if (entry.list) {
      if (entry.session) await applySession(entry.session, direction);
      traverseList(entry, entry.list, direction);
    } else await shown.restoreWith(async () => {
      if (entry.session) await applySession(entry.session, direction);
      for (const part of entry.parts) {
        if (part.drawingId !== shownId) await managerOf(part.drawingId).applyProjectPart(part.entry, direction, false);
      }
      const own = entry.parts.find((part) => part.drawingId === shownId);
      if (own) await shown.applyProjectPart(own.entry, direction, !shown.lostStepAfter(entry.sequence));
    });
    from.pop();
    to.push(entry);
    budget.enforce(entry);
    touchProject();
    return true;
  };
  // OV-1339: an Undo or Redo is pending from its call, before the shown
  // drawing settles its open step, so the drawing switch waits for it.
  const projectTraversals = makeRef(0);
  // PD-OI-112: while a pick in the History list walks, Undo, Redo, and the
  // list's rows wait for it: one availability (R11).
  const walks = makeRef(0);
  /** @param {'undo' | 'redo'} direction */
  const traverse = async (direction) => {
    projectTraversals.value += 1;
    try {
      return await traverseShown(direction);
    } finally {
      projectTraversals.value -= 1;
    }
  };
  /**
   * @param {'undo' | 'redo'} direction
   * @param {number | null} [expected] the sequence of the step to take: another step next is not taken.
   */
  const traverseShown = async (direction, expected = null) => {
    const shown = managerOf(activeDrawingId());
    const busy = await shown.settleBeforeTraversal();
    if (busy) return busy;
    const project = nextProjectStep(direction);
    if (expected !== null && (project?.sequence ?? shown.topSequence(direction)) !== expected) return false;
    if (!project) return direction === 'undo' ? shown.undo() : shown.redo();
    return projectStepWait(project) ?? traverseProject(project, direction);
  };
  /** @param {'undo' | 'redo'} direction The project step that Undo or Redo takes next, if any. */
  const nextProjectStep = (direction) => {
    const stack = direction === 'undo' ? projectUndo : projectRedo;
    const project = stack[stack.length - 1];
    return projectGoesFirst(direction, managerOf(activeDrawingId()).topSequence(direction), project) ? project : null;
  };
  /** @param {HistoryEntry | ProjectEntry} entry @returns {HistoryTimelineStep} */
  const timelineStep = (entry) => ({
    sequence: entry.sequence ?? -1,
    label: entry.label,
    detail: entry.type === 'intent' || entry.type === 'project' ? entry.detail ?? null : null
  });
  // The steps Undo (or Redo) takes, in the order it takes them.
  /** @param {'undo' | 'redo'} direction */
  const stepsInOrder = (direction) => {
    const own = [...managerOf(activeDrawingId()).stackEntries(direction)].reverse();
    const project = [...(direction === 'undo' ? projectUndo : projectRedo)].reverse();
    /** @type {HistoryTimelineStep[]} */
    const steps = [];
    while (own.length > 0 || project.length > 0) {
      const [entry] = projectGoesFirst(direction, own[0]?.sequence ?? null, project[0]) ? project.splice(0, 1) : own.splice(0, 1);
      steps.push(timelineStep(entry));
    }
    return steps;
  };
  /** @param {number | null} target */
  const walkTo = (target) => walkOf(stepsInOrder('undo'), stepsInOrder('redo'), target);
  /** Why the walk to `target` waits now, or null. @param {number | null} target */
  const walkWait = (target) => walkStepWait(walkTo(target), projectUndo, projectRedo);
  const shownIdle = () => managerIdle(managerOf(activeDrawingId()));
  /** @param {string} drawingId */
  const projectPartsOf = (drawingId) => projectEntries()
    .flatMap((entry) => entry.parts.filter((part) => part.drawingId === drawingId).map((part) => part.entry));
  /**
   * @typedef {{ undo: ProjectEntry | null, redo: ProjectEntry | null }} ProjectSavePoint
   * @typedef {Readonly<{ histories: readonly HeldHistory[], undo: readonly ProjectEntry[], redo: readonly ProjectEntry[],
   *   savePoint: ProjectSavePoint, session: SessionMark }>} CapturedMembers
   *   Every member's History with its budget members, and the project stream
   *   with its save point and Session-level values (`captureMembers`).
   */
  /** @type {ProjectSavePoint} */
  let projectSavePoint = { undo: null, redo: null };
  // The state before every kept step: the label of the last baseline and the sequence it was set at.
  let baseline = { label: '', sequence };
  /** @param {string} label */
  const resetProjectStream = (label) => {
    projectUndo.length = 0;
    projectRedo.length = 0;
    sessionCurrent = sessionRecord();
    projectSavePoint = { undo: null, redo: null };
    baseline = { label, sequence };
    touchProject();
  };

  const own = {
    managerOf,
    revision: { get value() { return projectRevision.value + managerOf(activeDrawingId()).revision.value; } },
    undo: () => (walks.value > 0 ? Promise.resolve(false) : traverse('undo')),
    redo: () => (walks.value > 0 ? Promise.resolve(false) : traverse('redo')),
    canUndo: () => walks.value === 0 && !projectStepWait(nextProjectStep('undo'))
      && (managerOf(activeDrawingId()).canUndo() || (projectUndo.length > 0 && shownIdle())),
    canRedo: () => walks.value === 0 && !projectStepWait(nextProjectStep('redo'))
      && (managerOf(activeDrawingId()).canRedo() || (projectRedo.length > 0 && shownIdle())),
    /** Why the step Undo or Redo would take waits now, or null. @param {'undo' | 'redo'} direction */
    stepWait: (direction) => projectStepWait(nextProjectStep(direction)),
    walkWait,
    getUndoCount: () => managerOf(activeDrawingId()).getUndoCount() + projectUndo.length,
    getRedoCount: () => managerOf(activeDrawingId()).getRedoCount() + projectRedo.length,
    // A drawing that is not shown has no artifact installed, so its baseline
    // is its intent only.
    captureBaseline: async (/** @type {string} */ label = 'Baseline') => {
      await managerOf(activeDrawingId()).captureBaseline(label);
      for (const manager of others()) await manager.initializeIntentBaseline(label);
      resetProjectStream(label);
    },
    initializeIntentBaseline: async (
      /** @type {string} */ label = 'Intent baseline',
      /** @type {{ isCurrent?: () => boolean }} */ options = {}
    ) => {
      for (const manager of every()) {
        if (!await manager.initializeIntentBaseline(label, options)) return false;
      }
      resetProjectStream(label);
      return true;
    },
    /** @returns {HistoryTimeline} */
    timeline: () => ({
      undo: stepsInOrder('undo'),
      redo: stepsInOrder('redo'),
      start: {
        label: baseline.label,
        trimmed: managerOf(activeDrawingId()).lostStepAfter(baseline.sequence) || projectDroppedThrough > baseline.sequence
      }
    }),
    // PD-OI-112: a pick in the History list walks Undo or Redo one step at a
    // time to the state right after the step `target` (its sequence; `null`:
    // the state before every kept step). Each step is the one planned after
    // the open step settled: a step recorded meanwhile stops the walk, as does
    // a step not taken (with its own warning). The walk is one traversal, so a
    // drawing switch waits for all of it. A walk with a step that would wait
    // takes none and returns the wait (`walkWait`), so no walk stops half way.
    travelTo: async (/** @type {number | null} */ target) => {
      if (walks.value > 0) return false;
      projectTraversals.value += 1;
      walks.value += 1;
      try {
        const busy = await managerOf(activeDrawingId()).settleBeforeTraversal();
        if (busy) return busy;
        const walk = walkTo(target);
        const wait = walkStepWait(walk, projectUndo, projectRedo);
        if (!walk || wait) return wait ?? false;
        for (const step of walk.steps) {
          const result = await traverseShown(walk.direction, step.sequence);
          if (result !== true) return result;
        }
        return true;
      } finally {
        walks.value -= 1;
        projectTraversals.value -= 1;
      }
    },
    // D-15-51: an action that changes every drawing (Reset all drawings) is
    // one project step. `fn` runs in this task as the shown drawing's
    // checkpoint, as a caller of the action expects; each other drawing
    // captured its state first and records what `fn` changed in it. Their
    // entries are the step's parts, with the Session-level values it changed.
    // `shouldCommit` answers, from the result, whether the step is recorded.
    /**
     * @template R
     * @param {string} label
     * @param {() => R | Promise<R>} fn
     * @param {{ shouldCommit?: (result: unknown) => boolean }} [options]
     */
    runProjectStep: (label, fn, { shouldCommit = () => true } = {}) => {
      const shownId = activeDrawingId();
      /** @type {HeldHistory[]} */
      const removed = [];
      openRemovals.push(removed);
      const isRemoved = (/** @type {DrawingId} */ drawingId) => removed.some((held) => held.drawingId === drawingId);
      // The shown drawing's part may come after the step is recorded: the
      // entry keeps this list. A removed drawing has no part.
      /** @type {ProjectPart[]} */
      const parts = [];
      openParts.push(parts);
      /** @param {DrawingId} drawingId @returns {(entry: HistoryEntry | null) => void} */
      const take = (drawingId) => (entry) => {
        if ((entry?.type === 'intent' || entry?.type === 'checkpoint') && !isRemoved(drawingId)) parts.push({ drawingId, entry });
      };
      const hidden = [...managers].filter(([drawingId]) => drawingId !== shownId);
      const opening = hidden.map(([drawingId, manager]) => manager.begin(label, { source: 'project', takeEntry: take(drawingId) }));
      // A removed drawing's open step ends without an entry; its History is
      // the step's whole record of it.
      /** @param {boolean} applied */
      const settle = async (applied) => {
        const steps = await Promise.all(opening);
        for (const [index, [drawingId, manager]] of hidden.entries()) {
          if (applied && !isRemoved(drawingId)) await manager.commit(steps[index]); else manager.cancel(steps[index]);
        }
        openRemovals.splice(openRemovals.indexOf(removed), 1);
        openParts.splice(openParts.indexOf(parts), 1);
        if (!applied) { removed.forEach(reinstate); return; }
        recordProjectStep(label, ++sequence, parts, sessionStep(label), null, removed);
      };
      /** @type {ReturnType<DrawingHistory['runUndoableCheckpoint']>} */
      let result;
      try {
        result = managerOf(shownId).runUndoableCheckpoint(label, fn, { takeEntry: take(shownId), shouldCommit });
      } catch (error) {
        void settle(false);
        throw error;
      }
      if (!isPromiseLike(result)) {
        void settle(shouldCommit(result));
        return result;
      }
      return Promise.resolve(result).then(
        async (value) => { await settle(shouldCommit(value)); return value; },
        async (error) => { await settle(false); throw error; }
      );
    },
    // R11, R16-2: an operation on the drawing list (New, Rename, Move, and
    // Delete) is one project step. `step.apply` applies it now; a drawing it
    // gives a History (`addMember`) or takes one from (`removeMember`) is the
    // step's, so its Undo and Redo move those Histories with the drawings.
    /** @param {string} label @param {ProjectListStep} step */
    runListStep: (label, step) => {
      const before = new Set(managers.keys());
      /** @type {HeldHistory[]} */
      const removed = [];
      openRemovals.push(removed);
      try {
        (step.apply ?? step.redo)();
      } catch (error) {
        [...managers.keys()].filter((drawingId) => !before.has(drawingId)).forEach(takeOut);
        removed.forEach(reinstate);
        throw error;
      } finally {
        openRemovals.splice(openRemovals.indexOf(removed), 1);
      }
      const added = [...managers.keys()].filter((drawingId) => !before.has(drawingId));
      recordProjectStep(label, ++sequence, [], sessionStep(label), null, removed, {
        redo: step.redo, undo: step.undo, added, removed: removed.map((held) => held.drawingId), busy: step.busy
      }, step.fileIds?.() ?? []);
    },
    markSavePoint: () => {
      every().forEach((manager) => manager.markSavePoint());
      projectSavePoint = { undo: projectUndo[projectUndo.length - 1] ?? null, redo: projectRedo[projectRedo.length - 1] ?? null };
    },
    // D-15-53: a drawing switch resets Session-level transient values (the
    // feature panel tab) without a step. Only what `reset` changes becomes
    // recorded, as the last step left it and as an open step opened with it;
    // an open step's own edits stay its changes.
    adoptSessionReset: (/** @type {() => void} */ reset) => {
      const before = sessionRecord();
      reset();
      const changes = recordChanges(before, sessionRecord());
      if (changes.length === 0) return;
      sessionCurrent = patchedRecord(sessionCurrent, changes);
      every().forEach((manager) => {
        const mark = manager.openStepMark();
        if (mark) Object.assign(mark, patchedRecord(mark, changes));
      });
    },
    // OV-110: the Result identities any drawing's History holds, a History a
    // project step holds included (R16-3).
    heldIdentities: () => {
      /** @type {Set<string>} */
      const ids = new Set();
      managers.forEach((manager, drawingId) => manager.heldIdentities(projectPartsOf(drawingId)).forEach((id) => ids.add(id)));
      heldHistories().forEach(({ drawingId, history }) => (
        history.heldIdentities(projectPartsOf(drawingId)).forEach((id) => ids.add(id))));
      return ids;
    },
    // D-15-53: a Session-level value changed outside any step is no change
    // until a step takes it; one an open step changed since it opened is (as
    // a manager counts its own values).
    hasChangesSinceSavePoint: async () => {
      if ((projectUndo[projectUndo.length - 1] ?? null) !== projectSavePoint.undo) return true;
      if ((projectRedo[projectRedo.length - 1] ?? null) !== projectSavePoint.redo) return true;
      const marks = every().flatMap((manager) => manager.openStepMark() ?? []);
      if (marks.length > 0) {
        const { signature } = sessionRecord();
        if (marks.some((mark) => mark.signature !== signature)) return true;
      }
      for (const manager of every()) if (await manager.hasChangesSinceSavePoint()) return true;
      return false;
    },
    /** @param {Parameters<DrawingHistory['setSettingsStepListener']>[0]} listener */
    setSettingsStepListener: (listener) => {
      settingsStepListener = listener;
      managers.forEach((manager, drawingId) => listenToShownSteps(manager, drawingId, activeDrawingId, listener));
    },
    setFigurePort: (/** @type {FigureDrawnPort} */ port) => { figurePort = port; },
    setCheckpointHold: (/** @type {CheckpointHold} */ hold) => { checkpointHold = hold; },
    keepRedrawnResult: () => managerOf(activeDrawingId()).keepRedrawnResult((stack) => shownProjectPart(
      stack === 'undo' ? projectUndo : projectRedo, stack, managerOf(activeDrawingId()).topSequence(stack), activeDrawingId(),
      projectDroppedThrough)),
    /** @param {DrawingId} drawingId A new drawing: its History starts empty (R11). */
    addMember: (drawingId) => {
      if (managers.has(drawingId)) throw membershipError('addMember', 'DUPLICATE_DRAWING', drawingId);
      installMember(drawingId);
    },
    // R16-3: a drawing's History leaves the router for the open project step
    // that removes it, which holds it until the step is evicted.
    /** @param {DrawingId} drawingId */
    removeMember: (drawingId) => {
      managerOf(drawingId); // An unknown drawing is refused first.
      const step = openRemovals[openRemovals.length - 1];
      if (!step) throw membershipError('removeMember', 'NO_PROJECT_STEP', drawingId);
      step.push(takeOut(drawingId));
    },
    // A Load: the project stream and every History are cleared, and each
    // drawing of the new list starts with an empty History.
    /** @param {readonly DrawingId[]} drawingIds */
    replaceMembers: (drawingIds) => {
      requireDistinct(drawingIds, 'replaceMembers');
      [...managers.keys()].forEach(leaveBudget);
      managers.clear();
      drawingIds.forEach(installMember);
      // The Load's own baseline (`initializeIntentBaseline`) names the state next.
      resetProjectStream(baseline.label);
    },
    // OV-1769: the members and the project stream as a Load found them, which
    // its rollback gives back after `replaceMembers` (`restoreMembers`).
    /** @returns {CapturedMembers} */
    captureMembers: () => loadCaptures.hold(Object.freeze({
      histories: Object.freeze([...managers].map(([drawingId, history]) => Object.freeze({
        drawingId, history,
        budgetMembers: [...memberStreams].filter(([, stream]) => stream === drawingId).map(([member]) => member)
      }))),
      undo: Object.freeze([...projectUndo]),
      redo: Object.freeze([...projectRedo]),
      savePoint: projectSavePoint,
      session: sessionCurrent
    })),
    // The Load that captured the members ended, rolled back or not: they no longer keep their files (the next budget
    // check lets go of those no member names).
    releaseCapturedMembers: loadCaptures.release,
    /** @param {CapturedMembers} members */
    restoreMembers: (members) => {
      [...managers.keys()].forEach(leaveBudget);
      managers.clear();
      members.histories.forEach(reinstate);
      projectUndo.splice(0, projectUndo.length, ...members.undo);
      projectRedo.splice(0, projectRedo.length, ...members.redo);
      projectSavePoint = members.savePoint;
      sessionCurrent = members.session;
      touchProject();
    },
    mutationPending: () => every().some((manager) => manager.mutationPending()),
    traversalPending: () => projectTraversals.value > 0 || every().some((manager) => manager.traversalPending())
  };

  /** @type {WeakMap<object, DrawingHistory>} The manager that opened each step. */
  const openedBy = new WeakMap();
  /** @param {DrawingHistory} manager @param {string} key */
  const memberOf = (manager, key) => /** @type {(...args: unknown[]) => unknown} */ (
    /** @type {Record<string, unknown>} */ (/** @type {unknown} */ (manager))[key]);
  /** @param {string} key */
  const activeMember = (key) => (
    /** @type {Record<string, unknown>} */ (/** @type {unknown} */ (managerOf(activeDrawingId()))))[key];
  const OPENERS = new Set(['begin', 'beginCheckpoint', 'beginArtifactReplacement']);
  const CLOSERS = new Set(['commit', 'cancel', 'commitCheckpoint', 'commitAppliedArtifactReplacement']);
  /** @type {Record<string, unknown>} */
  const routed = {};
  Object.entries(template).forEach(([key, value]) => {
    if (Object.hasOwn(own, key)) return;
    if (OPENERS.has(key)) {
      routed[key] = (/** @type {unknown[]} */ ...args) => {
        const manager = managerOf(activeDrawingId());
        const opened = memberOf(manager, key)(...args);
        /** @param {unknown} step */
        const note = (step) => { if (step && typeof step === 'object') openedBy.set(step, manager); };
        if (isPromiseLike(opened)) opened.then(note, () => {}); else note(opened);
        return opened;
      };
    } else if (CLOSERS.has(key)) {
      routed[key] = (/** @type {unknown} */ step, /** @type {unknown[]} */ ...rest) => {
        const opener = step && typeof step === 'object' ? openedBy.get(step) : undefined;
        return memberOf(opener ?? managerOf(activeDrawingId()), key)(step, ...rest);
      };
    } else if (typeof value === 'function') {
      routed[key] = (/** @type {unknown[]} */ ...args) => (
        /** @type {(...args: unknown[]) => unknown} */ (activeMember(key)))(...args);
    } else {
      Object.defineProperty(routed, key, { enumerable: true, get: () => activeMember(key) });
    }
  });
  return Object.assign(/** @type {Omit<DrawingHistory, keyof typeof own>} */ (/** @type {unknown} */ (routed)), own);
};
