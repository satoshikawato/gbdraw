// @ts-check
// Load of a Session 27-44 (DESIGN §4.3): Python moves it to a Session 51 in
// one Worker call (`legacy_session_to_drawings_json`,
// gbdraw/web_support/legacy_session.py); the Web has no converter of its own.
// Load of a Session 46-50 whose Linear request holds a LOSATP search, or that
// a CLI wrote: Python gives the request the results of the LOSAT rows the file
// saved, as it does in a Session 27-44's move (OV-3545), and names each file
// the Session stores no name for, by the file the command read
// (`saved_protein_results_json`).
// This module holds the port the composition root sets, which runs the
// operation each step names, and reads the replies.
import { diagnosticError } from '../utils/error-normalization.js';
import { readSentLoadRepair } from '../utils/load-repairs.js';
import { SLICE_LEGEND_ROW_LISTS } from './session-drawings-upgrade.js';

/** @import { LoadRepair } from '../utils/load-repairs.js' */
/** @import { SessionEnvelope } from '../contracts/session.generated.js' */
/** @import { LegendRuleRowRekey } from './session-drawings-upgrade.js' */

/**
 * Python's reply: the Session 51, the stored Results a Session 51 cannot
 * hold (Sessions 27-39), by drawing ID, where the file held the Result set
 * each drawing took (`resultSetSources`, by drawing ID: the file's one set is
 * at its top level, `''`), the Load repairs of the draft migrations, and how
 * many `hash=` annotation targets moved to their source feature, which the
 * notice after Load names, and the moves of the rule rows' Legend edits to
 * the ids of their rules, each naming its mode slice (`ruleRowRekeys`,
 * OV-4380): the stored Results still key those rows by caption, and Load
 * moves them with these (`LegacySessionDrawings`,
 * gbdraw/web_support/legacy_session.py). The document is read by Load's
 * band-51 reader, as a file's would be.
 * @typedef {object} LegacySessionUpgrade
 * @property {Record<string, unknown>} document
 * @property {ReadonlyMap<string, readonly unknown[]>} storedResults
 * @property {ReadonlyMap<string, ''>} resultSetSources
 * @property {readonly LoadRepair[]} warnings
 * @property {number} movedAnnotationTargets
 * @property {readonly (LegendRuleRowRekey & { slice: string })[]} ruleRowRekeys
 */

/**
 * The row lists of a Session 27-44's Legend (`editorState.legend`) that the
 * mode split moves into a slice (`SLICE_LEGEND_ROW_LISTS`), those the file
 * holds, as it holds them (`FileLegendRowLists`, gbdraw/session_io.py).
 * Load's read keeps no color of a row of Python's and gives an editor row its
 * Legend color; Python's move of the rule rows reads each shown row's fill as
 * the file stored it, as the CLI's read of the file does, and nothing else
 * reads these (OV-4762).
 * @typedef {{ entries?: unknown, deletedEntries?: unknown }} FileLegendRowLists
 */
/**
 * What Load sends Python: the file's document as its readers read it, the
 * schema of the request the file stored (the reader sends it read), or null
 * for the document's own, and the row lists of the file's Legend.
 * @typedef {{ document: unknown, storedRequestSchema: number | null, legendRowLists: FileLegendRowLists }}
 *   LegacySessionUpgradeRequest
 */
/** What Load sends Python for a Session 46-50: the file's document as the file holds it. @typedef {{ document: SessionEnvelope }} SavedProteinResultsRequest */
/**
 * The Worker port of Load's Python steps for an older Session: it runs the
 * helper operation it is given with that operation's request.
 * @typedef {{
 *   (operation: 'upgradeLegacySession', request: LegacySessionUpgradeRequest): Promise<unknown>,
 *   (operation: 'storeSavedProteinResults', request: SavedProteinResultsRequest): Promise<unknown>
 * }} LegacySessionUpgrader
 */

/** @type {LegacySessionUpgrader | null} */
let legacySessionUpgrader = null;
/** @param {LegacySessionUpgrader | null} upgrader */
export const setLegacySessionUpgrader = (upgrader) => {
  legacySessionUpgrader = typeof upgrader === 'function' ? upgrader : null;
};

const LEGACY_SESSION_UPGRADE = /** @type {const} */ ({ stage: 'helper', operation: 'upgradeLegacySession' });

/** @param {unknown} value @returns {value is Record<string, unknown>} */
const isRecord = (value) => Boolean(value) && typeof value === 'object' && !Array.isArray(value);
// A rule row moves to the rules that draw it now, at least one (`legend_rule_row_rekeys`).
/** @param {unknown} value @returns {value is LegendRuleRowRekey & { slice: string }} */
const isRuleRowRekey = (value) => isRecord(value) && typeof value.fromKey === 'string' && typeof value.name === 'string'
  && typeof value.kept === 'boolean' && typeof value.slice === 'string'
  && Array.isArray(value.toKeys) && value.toKeys.length > 0 && value.toKeys.every((key) => typeof key === 'string');

/** @param {unknown} file The file's document (`readSessionDocument`). @returns {FileLegendRowLists} */
const fileLegendRowLists = (file) => {
  const editorState = isRecord(file) ? file.editorState : null;
  const legend = isRecord(editorState) ? editorState.legend : null;
  return isRecord(legend)
    ? Object.fromEntries(SLICE_LEGEND_ROW_LISTS.filter((store) => Object.hasOwn(legend, store)).map((store) => [store, legend[store]]))
    : {};
};

/**
 * The Session 51 of a Session 27-44, from Python, once. A Worker failure
 * throws its own diagnostic; a reply of another shape throws RESULT_INVALID
 * of this operation; without the port, HELPER_PROTOCOL.
 * @param {unknown} document The file's document as Load's readers read it.
 * @param {unknown} file The file's document as `readSessionDocument` read it, before any reader: Python's move of
 *   the rule rows reads its Legend row lists (`FileLegendRowLists`).
 * @param {{ storedRequestSchema?: unknown, upgrade?: LegacySessionUpgrader | null }} [options]
 *   `storedRequestSchema`: the schema of the request the file stored (OV-2052).
 * @returns {Promise<LegacySessionUpgrade>}
 */
export const upgradeLegacySession = async (document, file, { storedRequestSchema = null, upgrade = legacySessionUpgrader } = {}) => {
  if (!upgrade) throw diagnosticError('HELPER_PROTOCOL', {}, LEGACY_SESSION_UPGRADE);
  const response = await upgrade(LEGACY_SESSION_UPGRADE.operation, {
    document,
    storedRequestSchema: Number.isSafeInteger(storedRequestSchema) ? Number(storedRequestSchema) : null,
    legendRowLists: fileLegendRowLists(file)
  });
  const reply = isRecord(response) ? response.result : null;
  const invalid = () => diagnosticError('RESULT_INVALID', {}, LEGACY_SESSION_UPGRADE);
  if (!isRecord(reply) || !isRecord(reply.document) || !isRecord(reply.storedResults)
    || !isRecord(reply.resultSetSources) || !Array.isArray(reply.warnings)
    || !Number.isSafeInteger(reply.movedAnnotationTargets) || Number(reply.movedAnnotationTargets) < 0
    || !Array.isArray(reply.ruleRowRekeys) || !reply.ruleRowRekeys.every(isRuleRowRekey)) {
    throw invalid();
  }
  /** @type {Map<string, readonly unknown[]>} */
  const storedResults = new Map();
  for (const [drawingId, results] of Object.entries(reply.storedResults)) {
    if (!Array.isArray(results)) throw invalid();
    storedResults.set(drawingId, results);
  }
  /** @type {Map<string, ''>} */
  const resultSetSources = new Map();
  for (const [drawingId, at] of Object.entries(reply.resultSetSources)) {
    if (at !== '') throw invalid();
    resultSetSources.set(drawingId, at);
  }
  const warnings = reply.warnings.map(readSentLoadRepair);
  if (warnings.some((warning) => warning === null)) throw invalid();
  return {
    document: reply.document,
    storedResults,
    resultSetSources,
    warnings: /** @type {LoadRepair[]} */ (warnings),
    movedAnnotationTargets: Number(reply.movedAnnotationTargets),
    ruleRowRekeys: reply.ruleRowRekeys
  };
};

/**
 * Python's reply for a Session 46-50 (`SavedProteinResultRequests`,
 * gbdraw/web_support/legacy_session.py): each committed request that took the
 * results of the file's saved LOSAT rows, by drawing ID (a Session 46-50
 * names a drawing by its mode), and the resources they add (the result
 * tables), by ID, each with its bytes in base64 as a JSON Session holds them,
 * and the name each file of the Session is shown by where it stores none, by
 * resource ID (Python's `loaded_resource_display_names`).
 * @typedef {object} SavedProteinResultRequests
 * @property {Readonly<Record<string, Record<string, unknown>>>} requests
 * @property {Readonly<Record<string, Record<string, unknown>>>} resources
 * @property {Readonly<Record<string, string>>} resourceOriginalNames
 */

const SAVED_PROTEIN_RESULTS = /** @type {const} */ ({ stage: 'helper', operation: 'storeSavedProteinResults' });
/** Codes of a failed exchange with the Worker, which stop the Load. */
const PROTOCOL_FAILURES = new Set(['RESULT_INVALID', 'HELPER_PROTOCOL']);

/**
 * Python refused the file (its reader is stricter than the Web's): an error
 * of this operation that is neither a protocol failure nor a Cancel.
 * @param {unknown} error
 */
const refusedByPython = (error) => isRecord(error) && error.operation === SAVED_PROTEIN_RESULTS.operation
  && !PROTOCOL_FAILURES.has(String(error.code)) && error.canceled !== true;

/**
 * What Load of a Session 46-50 reads from Python, once: the requests that take
 * the results of its saved LOSAT rows (OV-3545), which Load replaces in their
 * drawings, and the names of the files it stores no name for, which Load
 * stores (`withShownResourceNames`). null when Python refuses the file: Load
 * then reads it as before, with its search and the names the Web gives.
 * Another Worker failure throws its own diagnostic; a reply of another shape,
 * one that adds a resource the file holds, or one that names a resource the
 * file does not hold, throws RESULT_INVALID of this operation; without the
 * port, HELPER_PROTOCOL.
 * @param {SessionEnvelope} document The file's document as the file holds it.
 * @param {{ upgrade?: LegacySessionUpgrader | null }} [options]
 * @returns {Promise<SavedProteinResultRequests | null>}
 */
export const readSavedProteinResults = async (document, { upgrade = legacySessionUpgrader } = {}) => {
  if (!upgrade) throw diagnosticError('HELPER_PROTOCOL', {}, SAVED_PROTEIN_RESULTS);
  /** @type {unknown} */
  let response;
  try {
    response = await upgrade(SAVED_PROTEIN_RESULTS.operation, { document });
  } catch (error) {
    if (refusedByPython(error)) return null;
    throw error;
  }
  const reply = isRecord(response) ? response.result : null;
  const held = isRecord(document.resources) ? document.resources : {};
  if (!isRecord(reply) || !isRecord(reply.requests) || !isRecord(reply.resources)
    || !Object.values(reply.requests).every(isRecord)
    || !Object.entries(reply.resources).every(([id, resource]) => isRecord(resource) && !Object.hasOwn(held, id))
    || !isRecord(reply.resourceOriginalNames)
    || !Object.entries(reply.resourceOriginalNames).every(([id, name]) => typeof name === 'string' && Object.hasOwn(held, id))) {
    throw diagnosticError('RESULT_INVALID', {}, SAVED_PROTEIN_RESULTS);
  }
  return /** @type {SavedProteinResultRequests} */ (reply);
};

/**
 * `document` storing `names` (`SavedProteinResultRequests.resourceOriginalNames`) in
 * `webFiles.resourceOriginalNames`: a name the file stores wins. The same document when `names` is empty.
 * @template {SessionEnvelope} T
 * @param {T} document The file's document as the file holds it.
 * @param {Readonly<Record<string, string>>} names
 * @returns {T}
 */
export const withShownResourceNames = (document, names) => {
  if (Object.keys(names).length === 0) return document;
  const webFiles = isRecord(document.webFiles) ? document.webFiles : {};
  const stored = isRecord(webFiles.resourceOriginalNames) ? webFiles.resourceOriginalNames : {};
  return { ...document, webFiles: { ...webFiles, resourceOriginalNames: { ...names, ...stored } } };
};
