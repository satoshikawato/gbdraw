import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { readFileSync } from 'node:fs';
import test from 'node:test';
import { normalizeCircularGeometryShortcuts } from '../../gbdraw/web/js/services/circular-track-slot-model.js';
import { COMPOSITION_FAILURE_CODE, diagnosticError, liveEditFailure, normalizeCaughtError, normalizeUserFacingError, operationErrorTitle, OUT_OF_MEMORY_CODE } from '../../gbdraw/web/js/utils/error-normalization.js';
import { deserializeWorkerError, normalizeGenerationResponse } from '../../gbdraw/web/js/services/diagram-generation.js';
import { MODE_PROFILE_DATA } from '../../gbdraw/web/js/mode-profiles.generated.js';
import { COMPOSITION_METADATA_ATTRIBUTE, COMPOSITION_SCHEMA_ATTRIBUTE, CompositionMetadataError, parseCompositionMetadata } from '../../gbdraw/web/js/app/legend-layout/composition-actions.js';
import { INPUT_NAME_CHARACTERS } from '../../gbdraw/web/js/contracts/schema.generated.js';
globalThis.self = {};
const { serializeError, callJsonHelper, resolveGenerationCleanupOutcome } = await import('../../gbdraw/web/js/workers/diagram-generation-worker.js');

const sentinel = 'PRIVATE_SENTINEL_'.repeat(5000);
const roundtrip = (source) => normalizeUserFacingError(deserializeWorkerError(structuredClone(serializeError(source))));
const source = { code: 'REGEX_SYNTAX', operation: 'evaluateRules', stage: 'rule-validation',
  context: { position: 1, positionUnit: 'python-character', reason: 'UNTERMINATED_SET',
    row: 2, field: 'pattern', pattern: sentinel, sequence: sentinel, path: sentinel },
  cause: new Error(sentinel), message: sentinel, name: sentinel, stdout: sentinel, stderr: sentinel,
  traceback: sentinel, stack: sentinel, notes: [sentinel],
  details: [{ label: sentinel, text: sentinel }],
  secondary: [{ code: 'CLEANUP_FAILED', stage: 'cleanup', message: sentinel }] };
const normalized = normalizeUserFacingError(source);
assert.deepEqual(roundtrip(source), normalized);
assert.deepEqual(normalizeUserFacingError(normalized), normalized);
// People count characters from one; the context keeps Python's zero-based index.
assert.match(normalized.summary, /^Not a valid regular expression\..* At character 2\.$/);
assert.equal(normalized.context.position, 1);
// A file chosen in Load Session that is not JSON says so, without "Field: schema".
const notSession = normalizeUserFacingError({ code: 'INPUT_INVALID', stage: 'parse', context: { field: 'schema', reason: 'JSON_FORMAT' } },
  { operation: 'session-load' });
assert.equal(notSession.summary, 'This file is not a gbdraw Session: it is not valid JSON.');
// OV-4893: a JSON Session whose gzip data ends early or is damaged, or that the page does not read, says so in an
// input file's sentence, and one whose bytes are not UTF-8 text in its own, with the actions of the reason (choose
// another file) or of the other refusals of a file that is not a Session (a damaged container).
const containerDamaged = normalizeUserFacingError({ code: 'INPUT_INVALID', stage: 'read', context: { field: 'schema', reason: 'CONTAINER_DAMAGED' } },
  { operation: 'session-load' });
for (const [reason, summary, actions] of [
  ['GZIP_DAMAGED', 'The gzip file ends early or is damaged: it may be an incomplete download. Download it again and choose the new file.', ['select-input']],
  ['GZIP_MEMBERS', 'Decompress the gzip file and choose the plain file: the browser could not read it. This happens, for example, with several gzip files joined into one.', ['select-input']],
  ['SESSION_NOT_UTF8', 'This file is not a gbdraw Session: it is not UTF-8 text.', containerDamaged.actions]
]) {
  const refused = normalizeUserFacingError({ code: 'INPUT_INVALID', stage: 'read', context: { field: 'schema', reason } },
    { operation: 'session-load' });
  assert.equal(refused.summary, summary);
  assert.deepEqual(refused.actions, actions);
}
// Every other Session reason keeps its known correction.
const obsoleteSlots = normalizeUserFacingError({ code: 'INPUT_INVALID', stage: 'request-validation', context: { field: 'schema', reason: 'TRACK_SCHEMA' } },
  { operation: 'session-load' });
assert.match(obsoleteSlots.summary, /Recreate Custom Track Slots with the current schema\./);
assert.equal(operationErrorTitle('session-load'), 'Session not loaded');
// OV-1253: a Session version this app does not read is named with the versions
// it reads, in the CLI's words (gbdraw/session_io.py `validate_session`); the
// Session reader names those versions in the context.
const versionRefusal = (context) => normalizeUserFacingError({ code: 'INPUT_INVALID', stage: 'request-validation',
  context: { field: 'schema', ...context } }, { operation: 'session-load' }).summary;
assert.match(versionRefusal({ reason: 'SESSION_TOO_NEW', sessionVersion: 49, latestSessionVersion: 48 }),
  /Session version 49 is newer than this gbdraw supports \(48\)\./);
assert.match(versionRefusal({ reason: 'SESSION_VERSION_UNSUPPORTED', sessionVersion: 34, readSessionVersions: ['27–33', '39–42', '44', '46–48'] }),
  /Unsupported session version: 34\. This gbdraw reads Session versions 27–33, 39–42, 44, and 46–48\./);
// The Diagnostics detail lists the versions as the English summary does, with its "and".
assert.match(normalizeUserFacingError({ code: 'INPUT_INVALID', stage: 'request-validation', context: { field: 'schema',
  reason: 'SESSION_VERSION_UNSUPPORTED', sessionVersion: 34, readSessionVersions: ['27–33', '39–42', '44'] } },
{ operation: 'session-load' }).details[0].text, /\nreadSessionVersions: 27–33, 39–42, and 44$/);
assert.doesNotMatch(versionRefusal({ reason: 'SESSION_TOO_NEW', sessionVersion: 99, latestSessionVersion: 48 }), /Check the required fields/);
// A context word list that is not a version list is dropped, not shown.
assert.doesNotMatch(versionRefusal({ reason: 'SESSION_VERSION_UNSUPPORTED', sessionVersion: 34, readSessionVersions: ['<b>27</b>'] }), /<b>/);
// Receipt session.file-container: the settings and results over the browser's cap,
// on Save and on Load, and browser storage too short for the inputs, on Load and on
// Save with and without an estimate: the receipt's texts, exactly, and no Retry (it
// would fail the same way). The same code on a JSON Session's Load keeps its own text.
const sessionLimit = (context, operation) => normalizeUserFacingError(diagnosticError('SESSION_SIZE_LIMIT', context,
  { stage: operation === 'session-save' ? 'write' : 'read', operation }), { operation });
const saveTooLarge = sessionLimit({ sessionBytes: 600 * 1024 * 1024, sessionByteLimit: 512 * 1024 * 1024 }, 'session-save');
assert.equal(saveTooLarge.stage, 'write');
assert.equal(saveTooLarge.summary, 'The Session was not saved: its settings and results are 600.0 MB, and the browser loads at most 512 MB. '
  + 'Draw a smaller region, or turn off tracks or labels you do not need, then save again.');
assert.deepEqual(saveTooLarge.actions, ['select-input']);
assert.equal(sessionLimit({ sessionBytes: 600 * 1024 * 1024, sessionByteLimit: 512 * 1024 * 1024 }, 'session-load').summary,
  'The Session was not loaded: its settings and results are 600.0 MB, and the browser loads at most 512 MB. '
  + 'The gbdraw command line can draw this Session.');
assert.equal(sessionLimit({ storageNeedBytes: 3 * 1024 * 1024 * 1024, storageFreeBytes: 1536 * 1024 * 1024 }, 'session-load').summary,
  'The Session was not loaded: its inputs need 3,072.0 MB of browser storage and 1,536.0 MB is free. '
  + 'Free up disk space, then load it again. The gbdraw command line can draw this Session.');
const saveStorage = sessionLimit({ storageNeedBytes: 700 * 1024 * 1024, storageFreeBytes: 100 * 1024 * 1024,
  largestInputs: ['depth-a.tsv', 'depth\u0007b.tsv', 'x'.repeat(400), 'fourth.tsv'] }, 'session-save');
// Each name is cut at the bound Python's Generate refusal uses (INPUT_NAME_CHARACTERS, 200).
assert.match(saveStorage.summary, /^The Session was not saved: it needs up to 700\.0 MB of browser storage and 100\.0 MB is free\. Largest inputs: depth-a\.tsv, depth b\.tsv, x{200}\. Free up disk space, or close private windows, then save again\.$/);
assert.match(sessionLimit({ storageNeedBytes: 1, largestInputs: [`${'n'.repeat(116)}.tsv`] }, 'session-save').summary,
  new RegExp(`Largest inputs: ${'n'.repeat(116)}\\.tsv\\.`), 'a 120-character name shows in full');
assert.deepEqual(saveStorage.actions, ['select-input']);
// Round 3 (review A, L1): every context list reads in the Diagnostics as the summary writes it, "and" or none, and one
// place decides which (`contextList`), not a key test in the detail.
assert.match(saveStorage.summary, /Largest inputs: depth-a\.tsv, depth b\.tsv, x{200}\./);
assert.match(saveStorage.details[0].text, new RegExp(`\nlargestInputs: depth-a\\.tsv, depth b\\.tsv, x{200}(\n|$)`));
assert.doesNotMatch(readFileSync(new URL('../../gbdraw/web/js/utils/error-normalization.js', import.meta.url), 'utf8'),
  /key === 'readSessionVersions'/, 'the detail decides a list\'s "and" where the summary does');
assert.equal(sessionLimit({ storageNeedBytes: 700 * 1024 * 1024, largestInputs: ['genome.gbk'] }, 'session-save').summary,
  'The Session was not saved: the browser has no room for it (up to 700.0 MB). Largest inputs: genome.gbk. '
  + 'Free up disk space, or close private windows, then save again.');
// What is free is dropped without what is needed.
assert.equal(sessionLimit({ storageFreeBytes: 1 }, 'session-save').context.storageFreeBytes, undefined);
assert.match(normalizeUserFacingError(diagnosticError('SESSION_SIZE_LIMIT', {}, { stage: 'read' }), { operation: 'session-load' }).summary,
  /^The Session exceeds the browser size limit\. Use a smaller Session file\.$/);
// A gzip input over the expanded cap (gbdraw/io/input_text.py, services/file-content-cache.js) names the file and
// the cap, and says to give the plain file; Retry would fail the same way. Python, which cannot name the file the
// browser picked, sends the cap alone.
const gzipTooLarge = normalizeUserFacingError(diagnosticError('INPUT_UNREADABLE',
  { reason: 'GZIP_EXPANDED_SIZE', inputName: 'big\u0007genome.gbff.gz', limit: 512 }, { stage: 'read' }));
assert.equal(gzipTooLarge.summary, 'An input could not be read. Replace or reselect it. File: big genome.gbff.gz. '
  + 'gbdraw reads gzip files that expand to at most 512 MiB. Decompress the gzip file and choose the plain file.');
assert.deepEqual(gzipTooLarge.actions, ['select-input']);
// The page names as many characters of the file as Python's Generate refusal does: one bound, generated (OV-2911).
const longName = `${'n'.repeat(INPUT_NAME_CHARACTERS + 20)}.gz`;
assert.equal(normalizeUserFacingError(diagnosticError('INPUT_UNREADABLE',
  { reason: 'GZIP_EXPANDED_SIZE', inputName: longName, limit: 512 }, { stage: 'read' })).context.inputName,
'n'.repeat(INPUT_NAME_CHARACTERS));
assert.equal(normalizeUserFacingError({ code: 'INPUT_UNREADABLE', stage: 'render', context: { reason: 'GZIP_EXPANDED_SIZE', limit: 512 } }).summary,
  'An input could not be read. Replace or reselect it. gbdraw reads gzip files that expand to at most 512 MiB. '
  + 'Decompress the gzip file and choose the plain file.');
// A gzip input cut off or damaged (OV-4890), refused alike by the page's gzip reader and Python's: the file, then what
// to do; Replace, since Retry would read the same bytes.
const gzipDamaged = normalizeUserFacingError(diagnosticError('INPUT_UNREADABLE',
  { reason: 'GZIP_DAMAGED', inputName: 'GCF_000146045.2_R64_genomic.gbff.gz' }, { stage: 'read' }));
assert.equal(gzipDamaged.summary, 'An input could not be read. Replace or reselect it. File: GCF_000146045.2_R64_genomic.gbff.gz. '
  + 'The gzip file ends early or is damaged: it may be an incomplete download. Download it again and choose the new file.');
assert.deepEqual(gzipDamaged.actions, ['select-input']);
// A gzip file a page reader with no Python twin does not read (OV-4936): bytes after its first gzip member, which the
// browser's decoder does not read. The text claims no damage.
const gzipMembers = normalizeUserFacingError(diagnosticError('INPUT_UNREADABLE',
  { reason: 'GZIP_MEMBERS', inputName: 'queries.fasta.gz' }, { stage: 'read' }));
assert.equal(gzipMembers.summary, 'An input could not be read. Replace or reselect it. File: queries.fasta.gz. '
  + 'Decompress the gzip file and choose the plain file: the browser could not read it. This happens, for example, with several gzip files joined into one.');
assert.deepEqual(gzipMembers.actions, ['select-input']);
// PD-OI-118 in docs/internal/OPTION_INTEGRITY_PRODUCT_CONTRACT.md: a drawn diagram whose reply the page cannot
// receive shows the approved text alone and offers Save Session only; Retry would fail the same way. Every other
// RESULT_INVALID keeps its text and Retry. A live edit shows the same text and no Retry of the edit.
const replyTooLargeText = 'The diagram was drawn, but it is too large for this browser page to receive. '
  + 'Draw a smaller region, or turn off tracks or labels you do not need, or draw it with the gbdraw command line '
  + '(Save Session, then `gbdraw circular --session` or `gbdraw linear --session`).';
const replyTooLarge = normalizeUserFacingError({ code: 'RESULT_INVALID', operation: 'generate', stage: 'result-admission',
  context: { reason: 'REPLY_TOO_LARGE' } });
assert.equal(replyTooLarge.summary, replyTooLargeText);
assert.deepEqual(replyTooLarge.actions, ['save-session']);
assert.equal(liveEditFailure(replyTooLarge).note,
  `Live edit failed: direct edits already applied are kept; geometry may still need updating. ${replyTooLargeText} `
  + 'Change the edit, or change the settings and use Generate.');
for (const context of [{}, { reason: 'DRAWING_MISMATCH' }]) {
  const invalid = normalizeUserFacingError({ code: 'RESULT_INVALID', operation: 'generate', stage: 'result-admission', context });
  assert.equal(invalid.summary, 'The generated result could not be accepted. Retry the operation.');
  assert.deepEqual(invalid.actions, ['retry', 'save-session']);
}
// The LOSATP-mode reason is true with and without an Upload pair: a Selected
// plan whose pairs all run LOSAT raises it too.
const selectedPairs = normalizeUserFacingError({ code: 'COMPARISON_INPUT', stage: 'request-validation',
  context: { reason: 'SELECTED_PAIRS_NEED_PAIRWISE' } });
assert.match(selectedPairs.summary, / Similarity groups and Collinear blocks compare every adjacent pair with LOSAT, so they do not run on pairs set one by one in Selected pairs\. Choose Run LOSAT for all adjacent pairs, or choose Pairwise matches\.$/);
assert.doesNotMatch(selectedPairs.summary, /does not run LOSAT/);
// A PNG export never names the SVG embedding opt-out, which does not change PNG.
const pngFont = normalizeUserFacingError({ code: 'INPUT_INVALID', stage: 'helper', context: { reason: 'FONT_RASTER' } });
assert.match(pngFont.summary, /Choose another font/);
// A Linear row whose set record gaps or window marks need its whole width (OV-3456, OV-3572): the Web says why,
// not only the exception's class, and offers only what the Web can do (Record Layout moves records, not windows).
const rowWidth = normalizeUserFacingError({ code: 'INPUT_INVALID', stage: 'render', context: { reason: 'ROW_WIDTH' } });
assert.match(rowWidth.summary, /record gaps of one Linear row, with the marks between its windows, need more width than the figure has\. Type a smaller Record gap, such as 0, move some records to another row in Record Layout/);
// The Web cannot tell whether the Auto gap would fit the row, so it never offers the blank (Auto) (OV-3633).
assert.doesNotMatch(rowWidth.summary, /blank|Auto/);
assert.doesNotMatch(rowWidth.summary, /Move some windows/);
assert.doesNotMatch(rowWidth.summary, /Python exception/);
// With the Auto gap only the window marks can take the row (OV-3572): the Web names them, and never asks the user
// to lower or clear a Record gap they left blank.
const rowMarks = normalizeUserFacingError({ code: 'INPUT_INVALID', stage: 'render', context: { reason: 'ROW_WINDOW_MARKS' } });
assert.match(rowMarks.summary, /The marks between the windows of one Linear row need more width than the figure has\. Move some records to another row in Record Layout, or draw fewer windows in that row/);
assert.doesNotMatch(rowMarks.summary, /Record gap|blank/);
// With the Auto gap and marks that do not fill the row (OV-3631): the Auto gaps are the cause, so the Web asks for a
// small typed Record gap, names 0, which always fits then, and never offers the blank (Auto) that was just refused.
const rowAutoGaps = normalizeUserFacingError({ code: 'INPUT_INVALID', stage: 'render', context: { reason: 'ROW_AUTO_GAPS' } });
assert.match(rowAutoGaps.summary, /The Auto record gaps of one Linear row, with the marks between its windows, need more width than the figure has\. Type a small Record gap, such as 0, move some records to another row in Record Layout, or draw fewer windows in that row\./);
assert.doesNotMatch(rowAutoGaps.summary, /blank|Lower Record gap/);
assert.doesNotMatch(pngFont.summary, /Embed font/);
assert.equal(normalized.context.row, 2);
assert.deepEqual(normalized.actions, ['edit-pattern', 'retry']);
assert.doesNotMatch(JSON.stringify(normalized), /PRIVATE_SENTINEL/);
assert.doesNotMatch(JSON.stringify(serializeError(source)), /PRIVATE_SENTINEL/);
assert.doesNotMatch(JSON.stringify(deserializeWorkerError(source)), /PRIVATE_SENTINEL/);
assert(normalized.summary.length <= 1000);
assert(normalized.details.length <= 8);
assert(normalized.details.every(({ text }) => text.length <= 4000));
for (const value of [sentinel, new Error(sentinel), { name: 'PythonError', message: `Traceback\nValueError: ${sentinel}` },
  { ...source, code: sentinel, context: { field: sentinel, row: -1, position: 1.5, reason: sentinel } }]) {
  const result = roundtrip(value);
  assert.equal(result.code, 'UNKNOWN');
  assert.doesNotMatch(JSON.stringify(result), /PRIVATE_SENTINEL|Traceback|ValueError/);
}
const unknown = normalizeUserFacingError({ code: 'UNKNOWN' });
assert.equal(unknown.stage, 'unknown');
assert.equal(unknown.context.position, undefined);
assert.equal(normalizeUserFacingError({ code: 'REGEX_SYNTAX', context: { position: 2 } }).context.position, undefined);
assert.deepEqual(normalizeUserFacingError({ ...source, context: { field: 'pattern', row: '2', position: Infinity,
  positionUnit: 'utf16', reason: 'bogus' } }).context, { field: 'pattern' });
assert(normalizeUserFacingError(source, { summaryLimit: 8 }).summary.length <= 8);
assert(normalizeUserFacingError(source, { detailLimit: 8 }).details[0].text.length <= 8);
assert(normalizeUserFacingError(source, { summaryLimit: 5000, detailLimit: 9000 }).summary.length <= 1000);

// Diagnostic numeric boundaries must survive transport exactly, while larger,
// fractional, nonfinite and nonnumeric values are omitted rather than clamped.
for (const key of ['position', 'row', 'column', 'inputOrdinal', 'recordIndex', 'seriesIndex', 'slotIndex', 'slotWidthPx', 'recordCount', 'columnCount', 'codepoint', 'innerPx', 'outerPx', 'keptInsidePx']) {
  const maximum = key === 'codepoint' ? 0x10ffff : 10000000;
  const bounded = value => roundtrip({ ...source, context: { [key]: value, positionUnit: 'python-character' } });
  for (const value of [0, maximum]) assert.equal(bounded(value).context[key], value, key);
  for (const value of [-1, maximum + 1, 0.5, Infinity, NaN, String(maximum)]) {
    assert.equal(bounded(value).context[key], undefined, key);
  }
}
const manyCleanup = roundtrip({ ...source, secondary: Array.from({ length: 20 }, () => ({
  code: 'CLEANUP_FAILED', stage: 'cleanup', message: sentinel
})) });
assert.equal(manyCleanup.code, 'REGEX_SYNTAX');
assert.deepEqual(manyCleanup.secondary, Array.from({ length: 2 }, () => ({ code: 'CLEANUP_FAILED', stage: 'cleanup' })));
assert.doesNotMatch(JSON.stringify(manyCleanup), /PRIVATE_SENTINEL/);

// Real Python producers and exact embedded adapters, through Worker serializer/client.
const invoke = (payload) => JSON.parse(execFileSync(process.env.PYTHON || 'python',
  ['tests/web/helpers/structured-error-oracle.py'], { input: JSON.stringify(payload), encoding: 'utf8' }));
const pattern = '😀[';
const renderError = invoke({ render: true, pattern }).error;
assert.equal(renderError.code, 'REGEX_SYNTAX');
assert.equal(renderError.context.position, 1);
assert.equal(renderError.operation, 'generate');
assert.deepEqual(roundtrip(renderError).context, renderError.context);
assert.deepEqual(normalizeGenerationResponse({ error: roundtrip(renderError) }).results.error.context, renderError.context);
for (const kind of ['color', 'label']) {
  // The rule match over a committed request of one record, without or with a CDS the rule reads (E6).
  for (const withFeature of [false, true]) {
    const rule = kind === 'color' ? { feat: 'CDS', qual: 'product', val: pattern }
      : { recordId: '*', featureType: 'CDS', qualifier: 'product', valueRegex: pattern, line: 1 };
    const args = [JSON.stringify([rule]), kind, kind === 'label' ? '[]' : 'null', 'null'];
    let destroys = 0;
    const proxy = (helperName, ...arguments_) => {
      assert.equal(helperName, 'evaluate_catalog_rules_json');
      return JSON.stringify(invoke({ catalogRules: { withFeature, args: arguments_ } }));
    };
    proxy.destroy = () => { destroys += 1; throw new Error(sentinel); };
    assert.throws(() => callJsonHelper({ globals: { get: (name) => {
      assert.equal(name, 'call_web_json_helper'); return proxy;
    } } }, 'evaluate_catalog_rules_json', args), (error) => {
      const model = roundtrip(error);
      assert.equal(model.code, 'REGEX_SYNTAX');
      assert.equal(model.stage, 'rule-validation');
      assert.equal(model.operation, 'evaluateCatalogRules');
      assert.equal(model.context.position, 1);
      if (kind === 'label') assert.equal(model.context.row, 1);
      assert.deepEqual(model.secondary, [{ code: 'CLEANUP_FAILED', stage: 'cleanup' }]);
      assert.doesNotMatch(JSON.stringify(model), /PRIVATE_SENTINEL|😀|unrelated/);
      return true;
    });
    assert.equal(destroys, 1);
  }
}
const cleanupOnlyProxy = () => '{}';
cleanupOnlyProxy.destroy = () => { throw new Error(sentinel); };
assert.throws(() => callJsonHelper({ globals: { get: () => cleanupOnlyProxy } }, 'evaluate_catalog_rules_json', []),
  (error) => error.code === 'CLEANUP_FAILED' && error.stage === 'cleanup');
const primary = { ...source, secondary: [] };
assert.equal(resolveGenerationCleanupOutcome({ result: { error: primary }, destroyError: new Error(sentinel) }).error, primary);
assert.equal(roundtrip(primary).code, 'REGEX_SYNTAX');
assert.deepEqual(roundtrip(primary).secondary, [{ code: 'CLEANUP_FAILED', stage: 'cleanup' }]);

// Existing native validators feed finite corrections; changing a validator's
// failure template must be detected rather than silently becoming UNKNOWN.
const options = await import('../../gbdraw/web/js/services/current-option-values.js');
for (const [validator, input, field, reason] of [
  ['requireCurrentProteinBlastpMaxHits', 0, 'protein_blastp_max_hits', 'POSITIVE_INTEGER'],
  ['requireCurrentProteinBlastpCandidateLimit', -1, 'protein_blastp_candidate_limit', 'POSITIVE_OR_AUTO'],
  ['requireCurrentCollinearMinAnchors', 0, 'collinear_min_anchors', 'POSITIVE_INTEGER'],
  ['requireCurrentCollinearMaxUnitGap', -1, 'collinear_max_unit_gap', 'NONNEGATIVE_INTEGER'],
  ['requireCurrentCollinearMaxDiagonalDrift', -1, 'collinear_max_diagonal_drift', 'NONNEGATIVE_INTEGER'],
  ['requireCurrentCollinearMaxConflicts', -1, 'collinear_max_conflicts', 'NONNEGATIVE_INTEGER'],
  ['requireCurrentCollinearMaxParalogLinks', 0, 'collinear_max_paralog_links_per_orthogroup', 'POSITIVE_INTEGER'],
  ['requireCurrentCollinearInferOrthogroups', 'PRIVATE_VALUE', 'collinear_infer_orthogroups', 'BOOLEAN'],
  ['requireCurrentCircularMultiRecordSizeMode', 'PRIVATE_VALUE', 'circular_multi_record_size_mode', 'CIRCULAR_MULTI_RECORD_SIZE_MODE'],
  ['requireCurrentLinearTrackLayout', 'PRIVATE_VALUE', 'linear_track_layout', 'LINEAR_TRACK_LAYOUT'],
  ['requireCurrentLinearLabelPlacement', 'PRIVATE_VALUE', 'linear_label_placement', 'LINEAR_LABEL_PLACEMENT'],
  ['requireCurrentProteinBlastpMode', 'PRIVATE_VALUE', 'protein_blastp_mode', 'PROTEIN_BLASTP_MODE'],
  ['requireCurrentCollinearSearchScope', 'PRIVATE_VALUE', 'collinear_search_scope', 'COLLINEAR_SEARCH_SCOPE'],
  ['requireCurrentCollinearUnitMode', 'PRIVATE_VALUE', 'collinear_unit_mode', 'COLLINEAR_UNIT_MODE'],
  ['requireCurrentCollinearAnchorMode', 'PRIVATE_VALUE', 'collinear_anchor_mode', 'COLLINEAR_ANCHOR_MODE'],
  ['requireCurrentCollinearMergeOrientation', 'PRIVATE_VALUE', 'collinear_merge_orientation', 'COLLINEAR_MERGE_ORIENTATION'],
  ['requireCurrentCollinearColorMode', 'PRIVATE_VALUE', 'collinear_color_mode', 'COLLINEAR_COLOR_MODE'],
  ['requireCurrentOrthogroupMembershipMode', 'PRIVATE_VALUE', 'orthogroup_membership_mode', 'ORTHOGROUP_MEMBERSHIP_MODE']
]) assert.throws(() => options[validator](input), (error) => {
  const model = roundtrip(error);
  assert.equal(model.code, 'INPUT_INVALID', validator);
  assert.deepEqual(model.context, { field, reason }, validator);
  assert.equal(model.stage, 'request-validation');
  assert.doesNotMatch(JSON.stringify(model), /PRIVATE_/);
  assert.match(model.summary, /Use|Choose/);
  return true;
});
const { validateAnnotationRecordTargets } = await import('../../gbdraw/web/js/app/annotations/validation.js');
const annotationError = validateAnnotationRecordTargets([{ id: 'PRIVATE_SET', annotations: [{ id: 'PRIVATE_ID',
  target: { kind: 'coordinateSpan', start: 0, end: 1 } }] }], { records: [] });
const annotationModel = roundtrip(diagnosticError(annotationError.code, annotationError.context));
assert.equal(annotationModel.code, 'ANNOTATION_TARGET');
assert.equal(annotationModel.context.reason, 'POSITIVE_INTEGER');
assert.doesNotMatch(JSON.stringify(annotationModel), /PRIVATE_/);
const { runDiagramHelperOperation } = await import('../../gbdraw/web/js/services/diagram-generation.js');
await assert.rejects(runDiagramHelperOperation('PRIVATE_OPERATION'), error =>
  error.code === 'HELPER_PROTOCOL' && error.stage === 'request-validation' && !JSON.stringify(error).includes('PRIVATE_'));
await assert.rejects(runDiagramHelperOperation('checkExportLimit', []), error =>
  error.code === 'HELPER_PROTOCOL' && error.operation === 'checkExportLimit');

assert.equal(serializeError(null, { operation: 'generate', stage: 'render' }).code, 'UNKNOWN');
// Keep independent Python and JS finite domains aligned without importing the
// privileged Worker protocol into the public wording owner.
// X-01 vocabulary parity: every code, reason and context key a Python producer
// or the Python adapter emits is defined by the JS wording owner.
const pythonContract = JSON.parse(execFileSync(process.env.PYTHON || 'python', ['-c', `
import json
from gbdraw.web_support import error_adapter as a
exact = list(a._EXACT.values())
print(json.dumps(dict(
    operations=sorted(a.OPERATIONS), stages=sorted(a.STAGES), fields=sorted(a.FIELDS),
    codes=sorted(a.DIAGNOSTIC_CODES | {code for code, _ in exact} | {row[1] for row in a._TEMPLATES} | {a.MEMORY_REFUSAL_CODE}),
    memoryRefusal=a.MEMORY_REFUSAL_CODE,
    reasons=sorted(a.DIAGNOSTIC_REASONS | {ctx["reason"] for _, ctx in exact if "reason" in ctx}
        | {row[2] for row in a._TEMPLATES} | set(a._CONSTRAINTS.values())),
    contextKeys=sorted(a._DIAGNOSTIC_INTEGER_KEYS | {"configPath"}),
    exceptionTypes=sorted(a.EXCEPTION_TYPE_NAMES))))
`], { encoding: 'utf8' }));
for (const code of pythonContract.codes) assert.equal(roundtrip({ code }).code, code, code);
// The code on which services/diagram-generation.js replaces the engine is Python's memory refusal (OV-3027).
assert.equal(OUT_OF_MEMORY_CODE, pythonContract.memoryRefusal);
for (const reason of pythonContract.reasons) {
  const model = roundtrip({ code: 'INPUT_INVALID', context: { reason } });
  assert.equal(model.context.reason, reason, reason);
  assert.notEqual(model.summary, normalizeUserFacingError({ code: 'INPUT_INVALID' }).summary, reason);
}
for (const key of pythonContract.contextKeys) {
  const value = key === 'configPath' ? 'objects.scale.interval' : 3;
  assert.equal(roundtrip({ code: 'INPUT_INVALID', context: { [key]: value } }).context[key], value, key);
}
const { DIAGRAM_HELPER_OPERATION_NAMES } = await import('../../gbdraw/web/js/services/diagram-worker-protocol.js');
assert.deepEqual(pythonContract.operations, ['unknown', 'generate', 'align', 'feature-extraction', 'export-svg', 'export-png', 'export-pdf', ...DIAGRAM_HELPER_OPERATION_NAMES].sort());
for (const operation of pythonContract.operations) assert.equal(roundtrip({ code: 'UNKNOWN', operation }).operation, operation);
for (const stage of pythonContract.stages) assert.equal(roundtrip({ code: 'UNKNOWN', stage }).stage, stage);
for (const field of pythonContract.fields) assert.equal(roundtrip({ code: 'INPUT_INVALID', context: { field } }).context.field, field);
for (const exceptionType of pythonContract.exceptionTypes) {
  assert.equal(roundtrip({ code: 'RENDER_FAILED', context: { exceptionType } }).context.exceptionType, exceptionType, exceptionType);
}
for (const exceptionType of ['PRIVATE_Error', 'valueerror', 7]) {
  assert.equal(roundtrip({ code: 'RENDER_FAILED', context: { exceptionType } }).context.exceptionType, undefined);
}

const { validateCustomTrackPlan, assertValidCustomTrackPlan, CustomTrackPlanValidationError } =
  await import('../../gbdraw/web/js/services/track-slot-validation.js');
const trackPlan = validateCustomTrackPlan({ mode: 'linear', axisIndex: 0, annotationSetIds: [], slots: [
  { id: 'PRIVATE_FEATURES', renderer: 'features', enabled: true, side: 'overlay', params: {} },
  { id: 'PRIVATE_ANNOTATION', renderer: 'annotations', enabled: true, side: 'overlay',
    params: { set_id: 'PRIVATE_SET', anchor_slot: 'PRIVATE_FEATURES', layer: 'foreground' } }
] });
assert.throws(() => assertValidCustomTrackPlan(trackPlan), error => {
  const model = roundtrip(error);
  assert.equal(model.code, 'TRACK_INVALID');
  assert.deepEqual(model.context, { reason: 'ANNOTATION_SET', field: 'set_id', slotIndex: 1 });
  assert.match(model.summary, /Select an existing annotation set/);
  assert.doesNotMatch(JSON.stringify(model), /PRIVATE_/);
  return true;
});
assert.equal(roundtrip(new CustomTrackPlanValidationError([{ code: 'new-unmapped-issue', message: 'PRIVATE_MSG' }])).code, 'VALIDATION_UNCLASSIFIED');
// The binding check of Session import and Generate names the row of a same-slot
// Extend to, as the editor's row issue does (R6).
const { validateTrackSlotBindingInvariants } = await import('../../gbdraw/web/js/services/track-slot-validation.js');
assert.throws(() => validateTrackSlotBindingInvariants([
  { id: 'PRIVATE_FEATURES', renderer: 'features', enabled: true, side: 'overlay', z: 0, params: {} },
  { id: 'PRIVATE_SPAN', renderer: 'annotations', enabled: true, side: 'overlay', z: -1,
    params: { set_id: 'PRIVATE_SET', anchor_slot: 'PRIVATE_FEATURES', to_slot: 'PRIVATE_FEATURES', layer: 'underlay' } }
], { modeLabel: 'Linear', layoutKind: 'linear', supportedRenderers: ['features', 'annotations'],
  supportedSides: ['above', 'below', 'overlay'], anchorlessRenderers: ['spacer'] }), error => {
  const model = roundtrip(error);
  assert.equal(model.code, 'TRACK_INVALID');
  assert.deepEqual(model.context, { reason: 'OVERLAY_SPAN', field: 'to_slot', slotIndex: 1 });
  assert.match(model.summary, /Track row 2/);
  assert.doesNotMatch(JSON.stringify(model), /PRIVATE_/);
  return true;
});
// Extend to (to_slot): each row issue is a classified TRACK_INVALID that names
// the field and a correction; the slot IDs stay out of the model.
for (const [toSlot, extra, reason, field] of [
  ['PRIVATE_MISSING', {}, 'OVERLAY_SPAN', 'to_slot'],
  ['PRIVATE_FEATURES', {}, 'OVERLAY_SPAN', 'to_slot'],
  ['PRIVATE_NOTES', {}, 'OVERLAY_SPAN', 'to_slot'],
  ['PRIVATE_GC', { side: 'below' }, 'OVERLAY_SIDE', 'side']
]) {
  const spanPlan = validateCustomTrackPlan({ mode: 'linear', axisIndex: 0, annotationSetIds: ['PRIVATE_SET'], slots: [
    { id: 'PRIVATE_FEATURES', renderer: 'features', enabled: true, side: 'overlay', z: 0, params: {} },
    { id: 'PRIVATE_GC', renderer: 'dinucleotide_content', enabled: true, side: 'below', z: 0, params: {} },
    { id: 'PRIVATE_NOTES', renderer: 'annotations', enabled: true, side: 'below', z: 1, params: { set_id: 'PRIVATE_SET' } },
    { id: 'PRIVATE_SPAN', renderer: 'annotations', enabled: true, side: 'overlay', z: -1, ...extra,
      params: { set_id: 'PRIVATE_SET', ...(extra.side ? {} : { anchor_slot: 'PRIVATE_FEATURES' }), to_slot: toSlot, layer: 'underlay' } }
  ] });
  assert.throws(() => assertValidCustomTrackPlan(spanPlan), error => {
    const model = roundtrip(error);
    assert.equal(model.code, 'TRACK_INVALID', toSlot);
    assert.deepEqual(model.context, { reason, field, slotIndex: 3 }, toSlot);
    assert.doesNotMatch(JSON.stringify(model), /PRIVATE_/);
    return true;
  });
}

const glyphModel = roundtrip(new Error('PDF fonts do not contain U+4E00. Use SVG to retain this text.'));
assert.equal(glyphModel.code, 'PDF_GLYPH');
assert.equal(glyphModel.stage, 'font-validation');
assert.deepEqual(glyphModel.context, { codepoint: 0x4e00 });
assert.match(glyphModel.summary, /Use SVG to retain this text/);
assert.deepEqual(glyphModel.actions, ['use-svg']);
assert.equal(roundtrip(new Error('The selected PNG DPI is invalid.')).code, 'PNG_DPI');

const alignCause=normalizeUserFacingError(source,{operation:'align',stage:'render'});
assert.equal(alignCause.code,'REGEX_SYNTAX');
assert.equal(alignCause.stage,'rule-validation');
assert.equal(alignCause.operation,'align');
assert.deepEqual(alignCause.context,normalized.context);
assert.deepEqual(alignCause.secondary,normalized.secondary);
assert.deepEqual(normalizeUserFacingError(alignCause),alignCause);
assert.equal((alignCause.summary.match(/Not a valid regular expression/g)||[]).length,1);

// Native boundary diagnostics retain corrections while discarding private IDs.
for (const [message, code, context] of [
  ['The saved comparison is missing a required resource.', 'COMPARISON_INPUT', { field: 'comparison', reason: 'REQUIRED' }],
  ['Canonical renderRequest records are required.', 'INPUT_INVALID', { field: 'schema', reason: 'RECORDS_REQUIRED' }],
  ['Custom Track Slots use an obsolete schema. Recreate the slots with schema version 2.', 'INPUT_INVALID', { field: 'schema', reason: 'TRACK_SCHEMA' }],
  ['Session contains unclassified top-level field(s): PRIVATE_FIELD', 'INPUT_INVALID', { field: 'schema', reason: 'SESSION_FIELDS' }]
]) {
  const model = roundtrip(new Error(message));
  assert.equal(model.code, code);
  assert.deepEqual(model.context, context);
  assert.equal(model.stage, 'request-validation');
  assert.doesNotMatch(JSON.stringify(model), /PRIVATE_/);
}
// OV-1097: no surface refuses an End past the record end any more (Python draws to
// the record end), so the text that refusal had is not classified.
assert.equal(roundtrip(new Error('Circular region End (60000) exceeds the selected record length (50466).')).code, 'UNKNOWN');
// E4f m1 (E-OD36): Load reads the Web file bindings and resource descriptors
// with rows (OV-895), so no code throws these texts any more; none is classified.
for (const message of ['Unsupported Web file binding schema.', 'Web binding schema 2 requires c_gb.',
  // OV-4641: a schema 2 inventory of a Session whose writers wrote schema 1 is dropped with a row too.
  'Web binding schema 2 requires session version 41, 42, 44, or 46 and later.',
  'A Web file binding requires a canonical resourceId.', 'Unknown Web binding inventory field.',
  'Session resource PRIVATE_RESOURCE has an invalid declared byte size.',
  'Session resource PRIVATE_RESOURCE has an unsupported encoded payload.']) {
  assert.equal(roundtrip(new Error(message)).code, 'UNKNOWN', message);
}
// No code gives these texts any more, so none is classified: Inherit's missing resource is
// COMPARISON_CHOICE_REQUIRED (03674707b), and the Imported comparison state classifies only a Linear
// drawing's comparisons (OV-3713).
for (const message of ['The preserved comparison is missing a required resource.',
  'The saved Circular comparison is missing a required resource.']) {
  assert.equal(roundtrip(new Error(message)).code, 'UNKNOWN', message);
}

// Use actual track validators so producer wording and the public projection
// cannot drift; every physical field keeps its own bound and unit guidance.
for (const [mode, field, reason] of [
  ['linear', 'height', 'PIXEL_POSITIVE'], ['linear', 'spacing', 'PIXEL_NONNEGATIVE'],
  ['circular', 'inner_gap_px', 'PIXEL_NONNEGATIVE'], ['circular', 'outer_gap_px', 'PIXEL_NONNEGATIVE'],
  ['circular', 'radius', 'POSITIVE_SCALAR'], ['circular', 'width', 'POSITIVE_SCALAR']
]) {
  const plan = validateCustomTrackPlan({ mode, axisIndex: 0, annotationSetIds: [], slots: [{
    id: 'PRIVATE_SLOT', renderer: 'features', enabled: true, side: 'overlay', params: {}, [field]: '-1px'
  }] });
  assert.throws(() => assertValidCustomTrackPlan(plan), error => {
    const model = roundtrip(error);
    assert.equal(model.code, 'TRACK_INVALID');
    assert.deepEqual(model.context, { field, reason, slotIndex: 0 });
    assert.doesNotMatch(JSON.stringify(model), /PRIVATE_/);
    assert.match(model.summary, /px/);
    return true;
  });
}

const arrows = await import('../../gbdraw/web/js/utils/feature-rendering.js');
for (const [validator, field, reason] of [
  ['normalizeArrowHeadLengthRatio', 'arrow_head_length_ratio', 'POSITIVE_OR_AUTO'],
  ['normalizeArrowShaftWidthRatio', 'arrow_shaft_width_ratio', 'POSITIVE_UNIT_INTERVAL']
]) assert.throws(() => arrows[validator](0), error => {
  const model = roundtrip(error);
  assert.equal(model.code, 'INPUT_INVALID');
  assert.deepEqual(model.context, { field, reason });
  assert.match(model.summary, /Arrow/);
  return true;
});

const busy = roundtrip(new Error('A diagram generation request is already running.'));
assert.equal(busy.code, 'GENERATION_BUSY');
assert.equal(busy.stage, 'render');
assert.match(busy.summary, /Wait for it to finish/);
assert.deepEqual(busy.actions, ['retry', 'save-session']);

assert.equal(roundtrip(Object.assign(new Error('This browser does not support Session import Workers.'),
  { code: 'SESSION_IMPORT_UNAVAILABLE', stage: 'transport' })).code, 'SESSION_IMPORT_UNAVAILABLE');

// X-01 (PD-OI-046, R6): a user-facing validation producer yields a recognized
// diagnostic, not the UNKNOWN or unclassified fallback.
test('Circular geometry shortcut rejection is a recognized diagnostic (X-01)', () => {
  assert.throws(() => normalizeCircularGeometryShortcuts({ featureWidth: 0 }), (error) => {
    const model = normalizeUserFacingError(error, { operation: 'generate', stage: 'request-validation' });
    assert.equal(model.code, 'INPUT_INVALID');
    assert.deepEqual(model.context, { field: 'feature_width_circular', reason: 'POSITIVE_OR_AUTO' });
    assert.match(model.summary, /Field: Feature Track Width\. Use Auto or a finite value greater than zero\./);
    return true;
  });
});

// N-12: an error whose guidance is to Generate again offers that action, and a
// failed Save never offers Save Session again.
test('the operation error panel offers Generate and no Save after a failed Save (N-12)', () => {
  const exportInput = normalizeUserFacingError({ code: 'EXPORT_INPUT' }, { operation: 'export-png' });
  assert.ok(exportInput.actions.includes('generate'));
  const indexHtml = readFileSync(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  // E1: an error about the other mode's Result runs Generate in that mode. The panel offers Generate for every error
  // whose action is Generate, unless it already offers Retry Generate (a failed Generate that may succeed again).
  const generateShown = new Function('errorDisplay', `return ${
    indexHtml.match(/<button v-if="([^"]+)" type="button" @click="generateFromError"/)[1]};`);
  assert.equal(generateShown(exportInput), true);
  // OV-3541: a redraw (Reset record positions, Align, a record rotation) of a Session whose LOSATP search has no saved
  // results stops with operation generate; its one action is the Generate it asks for.
  const searchFirst = normalizeUserFacingError(diagnosticError('COMPARISON_REQUIRES_GENERATE'), { operation: 'generate' });
  assert.deepEqual([searchFirst.operation, searchFirst.actions], ['generate', ['generate']]);
  assert.equal(generateShown(searchFirst), true);
  const retried = normalizeUserFacingError({ code: 'OUT_OF_MEMORY' }, { operation: 'generate' });
  assert.equal(generateShown(retried), false);
  assert.equal(generateShown({ ...retried, actions: [...retried.actions, 'generate'] }), false);
  const hiddenMode = normalizeUserFacingError(diagnosticError(
    'SESSION_SAVE_REQUIRES_GENERATE', { diagramMode: 'linear' }, { operation: 'session-save', stage: 'result-admission' }
  ));
  assert.equal(hiddenMode.context.diagramMode, 'linear');
  assert.match(hiddenMode.summary, / Diagram: Linear\.$/);
  assert.deepEqual(hiddenMode.actions, ['generate']);
  const saveFailure = normalizeUserFacingError(new Error('PRIVATE'), { operation: 'session-save' });
  assert.equal(saveFailure.code, 'UNKNOWN');
  assert.equal(saveFailure.operation, 'session-save');
  // The normalizer leaves Save Session out of a failed Save's actions (R6), so the panel shows the button by its
  // actions alone; a model normalized again (`errorDisplay`) keeps that.
  assert.deepEqual(saveFailure.actions, ['retry', 'reload']);
  assert.deepEqual(normalizeUserFacingError(saveFailure).actions, ['retry', 'reload']);
  assert.match(indexHtml, /<button v-if="errorDisplay\.actions\.includes\('save-session'\) \|\| generationFailureRecovery === 'restore-failed'"/);
  const saveInit = normalizeUserFacingError({ code: 'WORKER_INIT', operation: 'listSequenceRecords' }, { operation: 'session-save' });
  assert.deepEqual(saveInit.actions, ['retry', 'reload']);
  assert.doesNotMatch(saveInit.summary, /Save a Session/);
  assert.deepEqual(normalizeUserFacingError({ code: 'WORKER_INIT' }, { operation: 'generate' }).actions, ['save-session', 'reload', 'retry']);
  // No failure of a Save tells the user to save a Session: each code whose own sentence says so has a Save sentence
  // that names what failed and offers only Retry and Reload.
  for (const code of ['WORKER_INIT', 'CLEANUP_FAILED', 'UNKNOWN']) {
    const failed = normalizeUserFacingError({ code }, { operation: 'session-save' });
    assert.equal(failed.code, code);
    assert.match(failed.summary, /the Session was not saved/i, code);
    assert.doesNotMatch(failed.summary, /save a Session/i, code);
    assert.deepEqual(failed.actions, ['retry', 'reload'], code);
  }
  // The reproducibility-files download writes the replay Session with Save's writer but is not a Save: it keeps each
  // code's own sentence, and, as a Session write, offers no Save Session and gives a size refusal Save's sentences.
  for (const [code, summary, actions] of [
    ['WORKER_INIT', 'The diagram runtime could not start. Save a Session and reload before retrying.', ['reload', 'retry']],
    ['CLEANUP_FAILED', 'Temporary resource cleanup failed. Save a Session and reload before retrying.', ['reload', 'retry']],
    ['UNKNOWN', 'The operation failed without recognized diagnostic information. Retry; if it continues, save a Session for investigation.', ['retry']]
  ]) {
    const failed = normalizeUserFacingError({ code }, { operation: 'reproducibility-files', stage: 'write' });
    assert.deepEqual([failed.operation, failed.summary, failed.actions], ['reproducibility-files', summary, actions], code);
  }
  const replayTooLarge = sessionLimit({ sessionBytes: 600 * 1024 * 1024, sessionByteLimit: 512 * 1024 * 1024 }, 'reproducibility-files');
  assert.deepEqual([replayTooLarge.summary, replayTooLarge.actions], [saveTooLarge.summary, saveTooLarge.actions]);
});

// #941 residual: every action of an operation error panel is the same small
// button (`btn btn-secondary btn-sm`), so a new action cannot miss the style.
test('every operation error panel action is a small secondary button', () => {
  const indexHtml = readFileSync(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  const panels = indexHtml.match(/<operation-error[\s\S]*?<\/operation-error>/g) || [];
  const buttons = panels.flatMap((panel) => panel.match(/<button\b[^>]*>[^<]*/g) || []);
  assert.ok(buttons.length >= 15, `operation error actions found: ${buttons.length}`);
  const unstyled = buttons.filter((button) => {
    const classes = new Set((button.match(/\sclass="([^"]*)"/)?.[1] || '').split(/\s+/));
    return !['btn', 'btn-secondary', 'btn-sm'].every((name) => classes.has(name));
  }).map((button) => button.replace(/^[^>]*>/, '').trim());
  assert.deepEqual(unstyled, []);
});

// R6: locators the producer keeps are shown in the summary, wording only here.
test('the label fit counts are Python\'s sentence; the wording owner holds no counts words of its own', () => {
  const source = readFileSync(new URL('../../gbdraw/web/js/utils/error-normalization.js', import.meta.url), 'utf8');
  assert.doesNotMatch(source, /Overlapping label pairs|Crossing leader pairs|overlapPairs|crossingPairs/);
  const model = roundtrip({ code: 'LABEL_LAYOUT', context: { labelFitCounts: 'Overlapping label pairs: 2. Crossing leader pairs: 0.' } });
  assert.match(model.summary, / Overlapping label pairs: 2\. Crossing leader pairs: 0\.$/);
  // A value that is not one line of printable text is dropped.
  assert.equal(roundtrip({ code: 'LABEL_LAYOUT', context: { labelFitCounts: 'a\nb' } }).context.labelFitCounts, undefined);
  assert.equal(roundtrip({ code: 'LABEL_LAYOUT', context: { labelFitCounts: 'x'.repeat(81) } }).context.labelFitCounts, undefined);
});

test('the room labels not placed need is a positive finite number per side, or dropped (OV-2179)', () => {
  const context = roundtrip({ code: 'LABEL_LAYOUT', context: { reason: 'LABEL_CAPACITY', labelCapacityOuter: 2.5, labelCapacityInner: 1.8 } }).context;
  assert.deepEqual([context.labelCapacityOuter, context.labelCapacityInner], [2.5, 1.8]);
  for (const room of ['2.5', 0, -1, Number.NaN, Number.POSITIVE_INFINITY, 1e7, null, true]) {
    assert.equal(roundtrip({ code: 'LABEL_LAYOUT', context: { labelCapacityOuter: room } }).context.labelCapacityOuter, undefined, String(room));
  }
});

test('summary shows Sequence, Line, Track row, Depth series, band and setting locators', () => {
  for (const [source, pattern] of [
    [diagnosticError('INPUT_REQUIRED', { inputOrdinal: 2 }), /^Supply GenBank input or matching GFF3 and FASTA inputs\. Sequence 2\.$/],
    [diagnosticError('COMPARISON_INPUT', { inputOrdinal: 1, reason: 'REQUIRED' }), / Comparison sequence 1\. Supply the required value\.$/],
    [diagnosticError('DECORATION_CONTINUITY', { inputOrdinal: 3, field: 'scale', reason: 'DECORATION_TARGET' }), / Result 3\. Field: Show Coordinate Scale\./],
    [diagnosticError('TABLE_INVALID', { row: 3, field: 'color', reason: 'COLOR' }), /^The table is invalid\. Line 3\. Field: Color\. Use none/],
    [{ code: 'COMPARISON_INPUT', context: { reason: 'NONNEGATIVE_INTEGER', row: 4, column: 7 } }, / Line 4\. Column 7\. Use an integer of zero or greater\.$/],
    [{ code: 'TRACK_LAYOUT', context: { reason: 'CANNOT_FIT', slotIndex: 1, innerPx: 181, outerPx: 209 } },
      /^A circular track does not fit\. Track row 2\. Move the track.*the other side of the Axis\. Available band: 181–209 px\.$/],
    [{ code: 'DEPTH_INVALID', context: { reason: 'DEPTH_VALUES', seriesIndex: 0 } }, / Depth series 1\. Use integer positions/],
    // Python's sentence of the counts, shown as sent (one wording owner, LP-D60).
    [{ code: 'LABEL_LAYOUT', context: { labelFitCounts: 'Overlapping label pairs: 20. Crossing leader pairs: 21.' } },
      // Every label kind and both modes (SCOPE-ALL-LABELS), not only Circular outer labels (OV-723).
      /^Labels do not fit\. Generate again to choose a fix, or change the label settings\. Overlapping label pairs: 20\. Crossing leader pairs: 21\.$/],
    // CAPACITY-STOP: no fix to choose, so the guidance names the ways to make room; the room each side needs is
    // Python's value in the Web's words (OV-2179).
    [{ code: 'LABEL_LAYOUT', context: { reason: 'LABEL_CAPACITY', labelCapacityOuter: 2.5 } },
      /^Labels do not fit\. Label fewer features, use a smaller Label Font Size, or draw a Linear map\. Outer labels need about 2\.5 times the room around the map\.$/],
    [{ code: 'INPUT_INVALID', context: { reason: 'INTEGER', configPath: 'objects.scale.interval' } }, / Setting: objects\.scale\.interval\. Use an integer\.$/],
    // A refused figure size names its control in its own sentence (Figure width, Figure height), so the internal
    // path is not repeated as a Setting line; with Python's lengths and without them.
    [{ code: 'INPUT_INVALID', context: { reason: 'FIGURE_TOO_NARROW', configPath: 'canvas.figure_width', requested: '85 mm', minimum: '120.5 mm', primaryItem: 'records', primary: '60 mm', legend: '50.5 mm', padding: '10 mm', legendRemedy: true } },
      /^An input value is invalid\. The figure cannot be 85 mm wide: the parts that do not shrink need 120\.5 mm \(records 60 mm, legend 50\.5 mm, padding 10 mm\)\. Set Figure width to at least 120\.5 mm, place the Legend at the top or bottom, or leave it empty \(Auto\)\.$/],
    [{ code: 'INPUT_INVALID', context: { reason: 'FIGURE_TOO_SHORT', configPath: 'canvas.figure_height' } },
      /^An input value is invalid\. The figure cannot be this short\. Set a larger Figure height, or leave it empty \(Auto\)\.$/]
  ]) assert.match(roundtrip(source).summary, pattern);
  // A refused size keeps only lengths as Python's message writes them, with the check the label fit estimate uses.
  const lengths = roundtrip({ code: 'INPUT_INVALID', context: { reason: 'FIGURE_TOO_NARROW', requested: '85 mm', minimum: '12', legend: '5mm', padding: '3.5 cm', title: '1 in', primary: '9 px <b>' } }).context;
  assert.deepEqual([lengths.requested, lengths.minimum, lengths.legend, lengths.padding, lengths.title, lengths.primary],
    ['85 mm', undefined, undefined, '3.5 cm', '1 in', undefined]);
  // Only the units Python lists (gbdraw/core/figure_length.py, generated into the mode profiles).
  const requested = (length) => roundtrip({ code: 'INPUT_INVALID', context: { reason: 'FIGURE_TOO_NARROW', requested: length } }).context.requested;
  for (const unit of MODE_PROFILE_DATA.figureLength.units) assert.equal(requested(`85 ${unit}`), `85 ${unit}`, unit);
  for (const length of ['5 pt', '240.3 ft']) assert.equal(requested(length), undefined, length);
  for (const configPath of ['PRIVATE VALUE', 'a', 'Objects.scale', `objects.${'x'.repeat(80)}`, 7]) {
    assert.equal(roundtrip({ code: 'INPUT_INVALID', context: { configPath } }).context.configPath, undefined);
  }
});

// X-01: the producer contract message is a fixed identifier, never a document value.
test('a falsy caught value normalizes to the unknown failure, not to no error (OV-70)', () => {
  assert.equal(normalizeUserFacingError(undefined), null);
  for (const value of [undefined, null, 0, '', false]) {
    const model = normalizeCaughtError(value, { stage: 'request-validation' });
    assert.deepEqual([model.code, model.stage], ['UNKNOWN', 'request-validation']);
    assert.match(model.summary, /failed without recognized diagnostic information/);
  }
  const thrown = diagnosticError('REGION_INVALID', { inputOrdinal: 1, reason: 'SELECT_RECORD_FOR_REGION' });
  assert.deepEqual(normalizeCaughtError(thrown, { stage: 'request-validation' }), normalizeUserFacingError(thrown, { stage: 'request-validation' }));
});

test('diagnosticError carries a fixed message, stage, operation and bounded context', () => {
  const error = diagnosticError('REGION_INVALID', { inputOrdinal: 1, reason: 'SELECT_RECORD_FOR_REGION' });
  assert.equal(error.message, 'REGION_INVALID/SELECT_RECORD_FOR_REGION');
  assert.equal(error.stage, 'request-validation');
  assert.equal(Object.hasOwn(error, 'operation'), false);
  const save = diagnosticError('SESSION_SAVE_REQUIRES_GENERATE', {}, { operation: 'session-save', stage: 'result-admission' });
  const model = normalizeUserFacingError(save);
  assert.deepEqual([model.code, model.operation, model.stage, model.actions], ['SESSION_SAVE_REQUIRES_GENERATE', 'session-save', 'result-admission', ['generate']]);
  assert.match(model.summary, /Generate once, then Save Session\./);
  // Literal codes only: no producer interpolates a document value into the code.
  // Pass-through forms re-raise a code another producer already chose.
  const passThrough = new Set(['issue.code', 'annotationError.code', 'model.code', 'code']);
  const files = execFileSync('git', ['grep', '-l', 'diagnosticError(', '--', 'gbdraw/web/js'], { encoding: 'utf8' })
    .split('\n').filter(Boolean);
  let literal = 0;
  for (const file of files) {
    const text = readFileSync(file, 'utf8');
    for (const match of text.matchAll(/diagnosticError\(\s*([^,)]*)/g)) {
      if (/^'[A-Z][A-Z0-9_]*'$/.test(match[1])) { literal += 1; continue; }
      assert.ok(passThrough.has(match[1].trim()), `${file}: diagnosticError(${match[1]}`);
    }
  }
  assert.ok(literal >= 20, literal);
});

test('a Circular placement limited by the center reservation names that cause', () => {
  for (const [reason, pattern] of [
    ['CANNOT_FIT', /Move the track, reduce widths/],
    ['CENTER_RESERVED', /The Center Reserved Radius limits the inside tracks\. Set a smaller Center Reserved Radius or place tracks outside\./]
  ]) {
    const layout = roundtrip({ code: 'TRACK_LAYOUT', operation: 'generate', stage: 'render', context: { reason } });
    assert.equal(layout.code, 'TRACK_LAYOUT');
    assert.equal(layout.context.reason, reason);
    assert.match(layout.summary, /^A circular track does not fit\./);
    assert.match(layout.summary, pattern);
    assert.deepEqual(layout.actions, ['edit-track', 'retry']);
  }
  // DF-D02: the definition text alone no longer limits the inside tracks, so Python sends no such reason.
  assert.equal(roundtrip({ code: 'TRACK_LAYOUT', operation: 'generate', stage: 'render', context: { reason: 'DEFINITION_RESERVED' } })
    .context.reason, undefined);
});

// OV-1274, OV-1276: Python names the room kept below the band, the rows with an
// off control it is kept for, and the failed row when it has one (radial_layout.py
// `_InsideFitError`); the summary names them and offers their controls.
test('a Circular placement names the room the GC rows keep inside it and their remedy', () => {
  const layout = (context) => roundtrip({ code: 'TRACK_LAYOUT', operation: 'generate', stage: 'render', context });
  // OV-1274 review item 6: each remedy is one whole sentence, after the sentence that introduces them.
  const gcRemedies = 'To make room, do one of the following\\. Select Hide GC Content, or reduce GC Content Width \\(with Custom Track Slots'
    + ' on, the row width\\)\\. Select Hide GC Skew, or reduce GC Skew Width \\(with Custom Track Slots on, the row width\\)\\.';
  const both = layout({ reason: 'CENTER_RESERVED', innerPx: 190, outerPx: 386, keptInsidePx: 67, keptInsideTracks: 'gc_content,gc_skew' });
  assert.equal(both.context.keptInsideTracks, 'gc_content,gc_skew');
  assert.match(both.summary, new RegExp('^A circular track does not fit\\. The Center Reserved Radius limits the inside tracks\\. .* Available band: 190–386 px\\. '
    + 'Room kept toward the center for the inside tracks \\(among them GC content and GC skew\\): 67 px\\. '
    + `${gcRemedies}$`));
  // Review N-1: the Depth row that shares the room (tests/test_circular_definition_fit.py, lambda + Depth) is not
  // a named row, so the sentence does not give all of the room to the GC rows.
  const depth = layout({ reason: 'CENTER_RESERVED', innerPx: 213, outerPx: 386, keptInsidePx: 91, keptInsideTracks: 'gc_content,gc_skew' });
  assert.match(depth.summary, / Room kept toward the center for the inside tracks \(among them GC content and GC skew\): 91 px\. To make room, /);
  const skew = layout({ reason: 'CANNOT_FIT', innerPx: 156, outerPx: 386, keptInsidePx: 34, keptInsideTracks: 'gc_skew' });
  assert.match(skew.summary, / Available band: 156–386 px\. Room kept toward the center for the inside tracks \(among them GC skew\): 34 px\. To make room, do one of the following\. Select Hide GC Skew, or reduce GC Skew Width \(with Custom Track Slots on, the row width\)\.$/);
  // Room kept for other rows is a fact, without a remedy.
  assert.match(layout({ reason: 'CANNOT_FIT', innerPx: 156, outerPx: 386, keptInsidePx: 34 }).summary,
    / Available band: 156–386 px\. Room kept toward the center for the inside tracks: 34 px\.$/);
  // OV-1276: scale ticks that do not fit beside the center reservation offer the scale's control.
  const ticks = layout({ reason: 'CENTER_RESERVED', innerPx: 123, outerPx: 386, slotTrack: 'ticks' });
  assert.equal(ticks.context.slotTrack, 'ticks');
  assert.match(ticks.summary, / Available band: 123–386 px\. To make room, do the following\. Clear Show Coordinate Scale \(with Custom Track Slots on, remove the Ticks row\)\.$/);
  // OV-2314: a row whose own (typed) width is wider than the band is the failed row, with its width
  // (tests/test_circular_radial_layout.py, HmmtDNA with a GC content row of w=8).
  const wide = layout({ reason: 'CANNOT_FIT', slotIndex: 2, slotWidthPx: 3120, innerPx: 0, outerPx: 386, slotTrack: 'gc_content' });
  assert.match(wide.summary, /^A circular track does not fit\. Track row 3\. Track width: 3,120 px\. Move the track.* Available band: 0–386 px\. To make room, do one of the following\. Select Hide GC Content, or reduce GC Content Width \(with Custom Track Slots on, the row width\)\.$/);
  // Unknown or repeated names are dropped; nothing is left of a list without a known name.
  assert.equal(layout({ reason: 'CANNOT_FIT', keptInsideTracks: 'gc_skew,PRIVATE,gc_skew' }).context.keptInsideTracks, 'gc_skew');
  for (const keptInsideTracks of ['PRIVATE', '', ['gc_content'], 7]) {
    assert.equal(layout({ reason: 'CANNOT_FIT', keptInsideTracks }).context.keptInsideTracks, undefined);
  }
  for (const slotTrack of ['PRIVATE', 'depth', '', ['ticks'], 7, 'constructor']) {
    assert.equal(layout({ reason: 'CANNOT_FIT', slotTrack }).context.slotTrack, undefined);
  }
});

// OV-09 (R6): Python reports the request row of an unsupported Feature placement
// lane; the Web adds that feature's caption and the summary names it.
test('an unsupported Feature placement lane names the feature and the ways out', () => {
  for (const [reason, pattern] of [['SPLIT_LANES', /or use split feature lanes \(Track Preset Middle\)\.$/],
    ['OVERLAY_LANES', /or use Track Layout Features on axis with Separate Strands off\.$/]]) {
    const engine = roundtrip({ code: 'FEATURE_PLACEMENT', operation: 'generate', stage: 'render', context: { reason, placementIndex: 4 } });
    assert.deepEqual([engine.code, engine.context], ['FEATURE_PLACEMENT', { reason, placementIndex: 4 }]);
    const named = normalizeUserFacingError({ ...engine, context: { ...engine.context, featureCaption: ' NADH\ndehydrogenase ' } });
    assert.match(named.summary, /^A Feature placement uses a lane that the current feature track does not have\. Feature: NADH dehydrogenase\. Set that feature's Feature placement to Auto or Main, /);
    assert.match(named.summary, pattern);
    assert.deepEqual(normalizeUserFacingError(named), named);
    assert.deepEqual(named.actions, ['edit-track', 'retry']);
  }
  const long = normalizeUserFacingError({ code: 'FEATURE_PLACEMENT', context: { featureCaption: 'x'.repeat(200) } });
  assert.equal(long.context.featureCaption.length, 80);
  assert.equal(normalizeUserFacingError({ code: 'FEATURE_PLACEMENT', context: { featureCaption: 7 } }).context.featureCaption, undefined);
});

// OV-1262: an explicit-lane conflict of the annotation table under "Error on
// overflow" (gbdraw/annotations/layout.py) names its cause and the ways out,
// not the engine failure with a ValidationError class.
test('an annotation lane conflict names the table lane and the Overflow behavior choices (OV-1262)', () => {
  const model = roundtrip({ code: 'TRACK_INVALID', operation: 'generate', stage: 'render', context: { reason: 'ANNOTATION_LANE_CONFLICT' } });
  assert.deepEqual([model.code, model.stage, model.context], ['TRACK_INVALID', 'render', { reason: 'ANNOTATION_LANE_CONFLICT' }]);
  assert.match(model.summary, /^The track settings are invalid\. Two region annotations overlap in the same lane of the annotation table, /);
  assert.match(model.summary, /Overflow behavior to Compress or Clip in Custom Track Slots \(Use custom stack\)\.$/);
  assert.deepEqual(model.actions, ['edit-track', 'retry']);
});

// OV-2801: two Circular Features rows leave an underlay without one row to lie
// under; the words say where the underlay types are set and the two ways out.
test('an underlay without one Features row says where its types are set and the ways out (OV-2801)', () => {
  const model = roundtrip({ code: 'TRACK_INVALID', operation: 'generate', stage: 'render', context: { reason: 'UNDERLAY_FEATURE_SLOTS' } });
  assert.deepEqual([model.code, model.context], ['TRACK_INVALID', { reason: 'UNDERLAY_FEATURE_SLOTS' }]);
  assert.equal(model.summary, 'The track settings are invalid. Feature types drawn as Underlay (repeat_region by default) need '
    + 'exactly one enabled Features row. Keep one Features row enabled, or set those types to Arrow or Rectangle in Feature Types.');
  assert.deepEqual(model.actions, ['edit-track', 'retry']);
});

// B9 (P07: offer only working actions): an unclassified failure inside the
// engine's render or result stage repeats for the same inputs. It is reported as
// a render failure naming the Python exception class, with Save Session and no
// Retry, instead of the input-validation text.
test('an unclassified engine failure is a render failure with its exception class and no Retry (B9)', () => {
  const validation = normalizeUserFacingError({ code: 'VALIDATION_UNCLASSIFIED' }).summary;
  const cases = [['ValidationError', 'render'], ['ParseError', 'render'], ['ValueError', 'render'],
    ['IndexError', 'render'], ['ZeroDivisionError', 'render'], ['KeyError', 'result-admission'], ['MemoryError', 'render']];
  const models = invoke({ raise: cases }).map(({ error }) => roundtrip(error));
  const memory = models.pop();
  for (const [index, model] of models.entries()) {
    const [exceptionType, stage] = cases[index];
    assert.deepEqual([model.code, model.operation, model.stage], ['RENDER_FAILED', 'generate', stage], exceptionType);
    assert.deepEqual(model.context, { exceptionType });
    assert.notEqual(model.summary, validation);
    assert.doesNotMatch(model.summary, /Input validation failed/);
    assert.match(model.summary, new RegExp(`^The diagram engine failed while drawing this diagram\\. .* Python exception: ${exceptionType}\\.$`));
    assert.match(model.details[0].text, new RegExp(`\\nexceptionType: ${exceptionType}$`));
    assert.equal(model.actions.includes('retry'), false, exceptionType);
    assert.deepEqual(model.actions, ['save-session']);
    assert.doesNotMatch(JSON.stringify(model), /PRIVATE_/);
  }
  // Memory depends on what the page's engine holds, not on the inputs alone: it is the memory refusal, and the
  // page replaces that engine, so Retry runs on a new one (OV-3027, PD-OI-125).
  assert.deepEqual([memory.code, memory.actions], ['OUT_OF_MEMORY', ['retry', 'save-session']]);
});

// PD-OI-125 (OV-3027): the engine ran out of memory while it wrote the SVG of a large figure, and the writer raised
// ExportError from the MemoryError. By the exception class in its cause, never its text, it is the memory refusal:
// the words say that the engine ran out of memory and was replaced, and what to do if it happens again, not that
// the same inputs fail the same way. The page replaces the engine (services/diagram-generation.js), so the panel
// offers Retry Generate and Save Session.
test('a MemoryError under the SVG writer is the memory refusal, not a render failure (OV-3027)', () => {
  const model = roundtrip(invoke({ svgWriteMemoryError: true }).error);
  assert.deepEqual([model.code, model.operation, model.stage, model.context], ['OUT_OF_MEMORY', 'generate', 'render', {}]);
  assert.equal(model.summary, 'The diagram engine ran out of memory and was replaced with a new one. Generate again. '
    + 'If it runs out of memory again, draw a smaller region, turn off tracks or labels you do not need, or draw it '
    + 'with the gbdraw command line (Save Session, then `gbdraw circular --session` or `gbdraw linear --session`).');
  assert.doesNotMatch(model.summary, /fails the same way|Python exception|reload/);
  assert.deepEqual(model.actions, ['retry', 'save-session']);
  // A live edit that ran out of memory offers Retry: the next request runs on the new engine.
  assert.deepEqual(liveEditFailure(model).actions, ['retry', 'generate']);
});

// B10: two user-fixable engine failures carry a producer diagnostic through the
// real render wrapper, so they are input errors with a working action, not a
// RENDER_FAILED that offers only Save Session.
test('a display start beyond the record and an unparsable GenBank file are input errors (B10)', () => {
  const [display, genbank] = [invoke({ displayStart: 99999 }).error, invoke({ genbankText: 'LOCUS       PRIVATE_BROKEN\n     CDS  PRIVATE\n' }).error]
    .map((error) => roundtrip(error));
  assert.deepEqual([display.code, display.operation, display.stage], ['INPUT_INVALID', 'generate', 'render']);
  assert.deepEqual(display.context, { field: 'start', reason: 'DISPLAY_START_BOUNDS' });
  assert.match(display.summary, /Use a display start between 1 and the record length\./);
  assert.deepEqual(display.actions, ['edit-input', 'retry']);
  assert.deepEqual([genbank.code, genbank.operation, genbank.stage], ['INPUT_UNREADABLE', 'generate', 'render']);
  // OV-1258: the reason says the file is cut off or damaged.
  assert.deepEqual(genbank.context, { reason: 'GENBANK_PARSE' });
  assert.deepEqual(genbank.actions, ['select-input', 'retry']);
  for (const model of [display, genbank]) {
    assert.doesNotMatch(JSON.stringify(model), /PRIVATE_|RENDER_FAILED/);
  }
});

// OV-130 (R6): a preserved setting of the other diagram mode fails Generate and
// Save Session. Python names the first setting path and the mode it belongs to,
// so the summary names both and the two ways out, instead of the unclassified
// input-validation text. Retry repeats the same request, so it is not offered.
test('a preserved setting of the other diagram mode names the setting and the ways out (OV-130)', () => {
  const ways = (mode) => ` It applies only to ${mode} diagrams. Reset it under Preserved session settings, or switch to ${mode}.`;
  const generate = roundtrip(invoke({ configOverrides: { 'objects.blast_match.curve_tension': 0.3 } }).error);
  assert.deepEqual([generate.code, generate.operation, generate.stage], ['MODE_SETTING', 'generate', 'request-validation']);
  assert.deepEqual(generate.context, { reason: 'LINEAR_SETTING', configPath: 'objects.blast_match.curve_tension' });
  assert.equal(generate.summary, 'A preserved session setting does not apply to this diagram mode.'
    + ` Setting: objects.blast_match.curve_tension.${ways('Linear')}`);
  assert.deepEqual(generate.actions, ['edit-input']);
  // Save Session validates the preserved settings through the helper channel.
  const save = roundtrip(invoke({ helper: 'validate_web_config_overrides_json', args: ['linear', 'null',
    JSON.stringify({ 'objects.ticks.tick_width': 4, 'canvas.circular.radius': 1.2 }), '[]', 'draft'] }).error);
  assert.deepEqual([save.code, save.operation, save.stage], ['MODE_SETTING', 'validateConfigOverrides', 'helper']);
  assert.deepEqual(save.context, { reason: 'CIRCULAR_SETTING', configPath: 'canvas.circular.radius' });
  assert.equal(save.summary, `A preserved session setting does not apply to this diagram mode. Setting: canvas.circular.radius.${ways('Circular')}`);
  for (const model of [generate, save]) assert.doesNotMatch(model.summary, /Input validation failed/);
});

// R7: the Web sends a fixed identity scale as typed and Python judges it. Each shared
// Circular vector it refuses (tests/fixtures/option_domain_vectors.json) reaches the
// user as an input error naming the setting and the reason, from the real producer.
test('Python refuses a Circular identity scale with the setting and the reason', () => {
  const vectors = JSON.parse(readFileSync(new URL('../fixtures/option_domain_vectors.json', import.meta.url), 'utf8'));
  const refused = vectors.invalid.filter((vector) => vector.id.startsWith('identity-scale-') && vector.modes.includes('circular'));
  assert.deepEqual(refused.map((vector) => vector.reason).sort(), ['INCREASING', 'PERCENT']);
  const reasonText = { INCREASING: 'Use a minimum below the maximum.', PERCENT: 'Use a finite value between 0 and 100.' };
  for (const vector of refused) {
    const model = roundtrip(invoke({ configOverrides: vector.request.configOverrides }).error);
    assert.deepEqual([model.code, model.operation, model.stage], ['INPUT_INVALID', 'generate', 'request-validation'], vector.id);
    assert.deepEqual(model.context, { reason: vector.reason, configPath: vector.configPath }, vector.id);
    assert.equal(model.summary, `An input value is invalid. Setting: ${vector.configPath}. ${reasonText[vector.reason]}`, vector.id);
    assert.deepEqual(model.actions, ['edit-input', 'retry'], vector.id);
  }
});

// B11 (R6: an offered action must be one that can work): a live edit rerenders
// the committed Session with the current editor tables, so repeating the edit
// sends the same request. The note above the Result comes from the failure's
// normalized model and offers Retry only for a failure that changes no input.
// The note is shown as the model's `note`, or (D-17, translated error text) through
// the display helper from the parts the note is composed of; in English the parts
// render to the same note.
test('a live edit failure note offers Retry only when the same request can succeed (B11)', async () => {
  const html = readFileSync(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  const note = html.match(/<p v-if="labelReflowProcessing \|\| labelReflowLastError"[^>]*>([^<]*)<\/p>/)[1];
  assert.doesNotMatch(note, /Retry the live edit/, 'the failure note is not fixed text');
  assert.match(note, /: (?:labelReflowLastError\.note|errorText\(labelReflowLastError\.noteParts\)) \}\}/);
  const { liveEditFailure, renderErrorText } = await import('../../gbdraw/web/js/utils/error-normalization.js');
  // The English the note shows: its parts rendered without translation, which equals `note`.
  const shown = (model) => {
    if (!model.noteParts) return model.note;
    assert.equal(typeof renderErrorText, 'function', 'a note with parts has the parts renderer');
    const text = renderErrorText(model.noteParts);
    assert.equal(text, model.note, model.code);
    return text;
  };
  assert.equal(liveEditFailure(null), null);
  const prefix = /^Live edit failed: direct edits already applied are kept; geometry may still need updating\. /;
  const repeating = [
    roundtrip({ code: 'RENDER_FAILED', operation: 'generate', stage: 'render', context: { exceptionType: 'ValidationError' } }),
    roundtrip({ code: 'INPUT_INVALID', operation: 'generate', stage: 'render', context: { field: 'start', reason: 'DISPLAY_START_BOUNDS' } }),
    roundtrip({ code: 'TRACK_LAYOUT', operation: 'generate', stage: 'render', context: { reason: 'CANNOT_FIT' } }),
    normalizeUserFacingError({ code: 'DECORATION_CONTINUITY', stage: 'result-admission', context: { field: 'title' } })
  ];
  for (const error of repeating) {
    const model = liveEditFailure(error);
    assert.deepEqual([model.code, model.actions], [error.code, ['generate']], error.code);
    assert.match(shown(model), prefix);
    assert.ok(shown(model).includes(error.summary), error.code);
    assert.doesNotMatch(shown(model), /Retry the live edit/, error.code);
    assert.match(shown(model), / Change the edit, or change the settings and use Generate\.$/);
  }
  const transient = [
    normalizeUserFacingError(new Error('PRIVATE_ worker transport failure'), { operation: 'generate', stage: 'render' }),
    normalizeUserFacingError({ code: 'WORKER_INIT', stage: 'initialization' }),
    normalizeUserFacingError({ code: 'GENERATION_BUSY' })
  ];
  for (const error of transient) {
    const model = liveEditFailure(error);
    assert.deepEqual([model.code, model.actions], [error.code, ['retry', 'generate']], error.code);
    assert.match(shown(model), prefix);
    assert.match(shown(model), new RegExp(` Retry the live edit or use Generate\\.$`));
    assert.doesNotMatch(JSON.stringify(model), /PRIVATE_/);
  }
  assert.equal(transient[0].code, 'UNKNOWN');
  const generate = liveEditFailure(normalizeUserFacingError(diagnosticError('LIVE_EDIT_REQUIRES_GENERATE')));
  assert.deepEqual(generate.actions, ['generate']);
  assert.equal(shown(generate), 'Live edit failed: direct edits already applied are kept; geometry may still need updating. Generate the diagram to update its label placement.');
});

// OV-05..OV-07, OV-13 (R6): a Label visibility On that the diagram does not
// draw (an underlay feature, Embedded Only, a duplicate feature) names the
// feature and the popup choice that ends it, instead of UNKNOWN. Two labels
// bound to one feature repeat for the same inputs, so they are a render
// failure that names the feature and offers Save Session.
test('a forced label that the diagram does not draw names the feature (OV-06)', async () => {
  const { requireUniqueEditableLabelBindings } = await import('../../gbdraw/web/js/app/feature-editor/label-actions.js');
  const { liveEditFailure } = await import('../../gbdraw/web/js/utils/error-normalization.js');
  const label = (featureId) => ({ getAttribute: (name) => (name === 'data-label-feature-id' ? featureId : null) });
  const features = [
    { svg_id: 'f59dc64fc', type: 'repeat_region', start: 1000, end: 1600, note: 'PRIVATE_NOTE' },
    { svg_id: 'f1aff4c2b__instance_5_ef2d127de37b942b', type: 'CDS', start: 3000, end: 3600, product: 'PRIVATE_PRODUCT' }
  ];
  const failure = (labels, required, options = {}) => {
    try {
      requireUniqueEditableLabelBindings(labels, required, { features, ...options });
    } catch (error) {
      return roundtrip(error);
    }
    return null;
  };
  const missing = failure([label('f9b3094c1')], ['f59dc64fc']);
  assert.deepEqual([missing.code, missing.operation, missing.stage, missing.actions],
    ['LABEL_NOT_DRAWN', 'generate', 'render', ['edit-input']]);
  assert.deepEqual(missing.context, { reason: 'FORCED_LABEL', featureId: 'f59dc64fc',
    featureType: 'repeat_region', featureStart: 1001, featureEnd: 1600 });
  assert.equal(missing.summary, 'Label visibility is On for a feature, but this diagram does not draw its label.'
    + ' Feature: repeat_region 1001..1600, ID f59dc64fc.'
    + " Open the feature's popup and set Label visibility to Default, or change the setting that prevents its label.");
  assert.match(missing.details[0].text, /\nfeatureId: f59dc64fc\n/);
  const live = liveEditFailure(missing);
  assert.deepEqual(live.actions, ['generate']);
  assert.ok(live.note.includes(missing.summary));

  const several = failure([], ['f1aff4c2b__instance_5_ef2d127de37b942b', 'f59dc64fc']);
  assert.equal(several.code, 'LABEL_NOT_DRAWN');
  assert.match(several.summary, / Feature: CDS 3001\.\.3600, ID f1aff4c2b__instance_5_ef2d127de37b942b\. Features affected: 2\. Open/);
  assert.equal(failure([], ['f59dc64fc'], { allowMissing: true }), null);
  assert.equal(failure([label('f59dc64fc')], ['f59dc64fc']), null);

  const unknownFeature = failure([], ['f0000dead']);
  assert.deepEqual(unknownFeature.context, { reason: 'FORCED_LABEL', featureId: 'f0000dead' });
  assert.match(unknownFeature.summary, / Feature: ID f0000dead\. Open/);

  for (const allowMissing of [false, true]) {
    const ambiguous = failure([label('f59dc64fc'), label('f59dc64fc')], ['f59dc64fc'], { allowMissing });
    assert.deepEqual([ambiguous.code, ambiguous.stage, ambiguous.actions], ['RENDER_FAILED', 'render', ['save-session']]);
    assert.deepEqual(ambiguous.context, { featureId: 'f59dc64fc', featureType: 'repeat_region',
      featureStart: 1001, featureEnd: 1600 });
    assert.match(ambiguous.summary, / Feature: repeat_region 1001\.\.1600, ID f59dc64fc\.$/);
  }
  for (const model of [missing, several, live]) assert.doesNotMatch(JSON.stringify(model), /PRIVATE_/);

  // The feature locator is bounded like every other context value.
  assert.deepEqual(roundtrip({ code: 'LABEL_NOT_DRAWN', context: {
    featureId: 'PRIVATE VALUE', featureType: `CDS${'x'.repeat(80)}`, featureStart: 0, featureEnd: 1.5, featureCount: -1
  } }).context, {});
  assert.deepEqual(roundtrip({ code: 'LABEL_NOT_DRAWN', context: { featureType: "5'UTR", featureStart: 1, featureEnd: 20000000 } }).context,
    { featureType: "5'UTR", featureStart: 1, featureEnd: 20000000 });
});

const producerSummary = (code, context = {}) => normalizeUserFacingError({ code, stage: 'helper', context }).summary;

test('a region wholly beyond the record keeps the region correction (CI-01)', () => {
  assert.equal(producerSummary('REGION_INVALID', { field: 'region', reason: 'RECORD_BOUNDS' }),
    'The region is invalid. Field: Region. Keep the region within the record length.');
});

test('a BLAST table error names its locator and correction, not the sequence-file sentence (CI-04)', () => {
  assert.equal(producerSummary('COMPARISON_INPUT', { reason: 'FINITE', row: 2, column: 11 }),
    'The comparison input is invalid. Line 2. Column 11. Use a finite number.');
  assert.match(producerSummary('COMPARISON_INPUT', { reason: 'RECORD_ID', column: 1 }),
    /^The comparison input is invalid\. Column 1\. A table row names another displayed record in this column\. Swap the query and subject columns/);
  // A producer that names no reason keeps the comparison-source guidance.
  assert.equal(producerSummary('COMPARISON_INPUT'),
    'The comparison input is invalid. Supply a comparison sequence file (FASTA, GenBank, or DDBJ) or BLAST outfmt 6/7 as required.');
});

test('a comparison error names its record pair as the comparison panel does (CI-04)', () => {
  assert.equal(producerSummary('COMPARISON_INPUT', { reason: 'FINITE', row: 2, column: 11, queryCard: 0, subjectCard: 1 }),
    'The comparison input is invalid. Pair: #1 to #2. Line 2. Column 11. Use a finite number.');
  // The locator is bounded like the other indexes and needs both endpoints.
  assert.doesNotMatch(producerSummary('COMPARISON_INPUT', { reason: 'FINITE', queryCard: 0 }), /Pair/);
  assert.doesNotMatch(producerSummary('COMPARISON_INPUT', { reason: 'FINITE', queryCard: -1, subjectCard: 1.5 }), /Pair/);
});

test('a comparison error names each record by its card, and a window by its number (OV-4225, OV-4172)', () => {
  // Cards a, b, c with a off: the producer's card places, as the badges number them.
  assert.match(producerSummary('COMPARISON_INPUT', { reason: 'BLAST_TSV_REQUIRED', queryRecordIndex: 0, subjectRecordIndex: 1,
    queryCard: 1, subjectCard: 2 }), /Pair: #2 to #3\./);
  // Request indexes are units of the run: the run's units name their cards. Card a draws windows 1 and 2 (units 0
  // and 1), card b is unit 2 and card c unit 3.
  const unitSides = (unit) => [{ card: 0, window: 1 }, { card: 0, window: 2 }, { card: 1, window: null },
    { card: 2, window: null }][unit] ?? null;
  const mapped = (context) => normalizeUserFacingError({ code: 'COMPARISON_INPUT', stage: 'helper', context }, { unitSides });
  const between = mapped({ reason: 'RECORD_ID', column: 1, queryRecordIndex: 2, subjectRecordIndex: 3 });
  assert.match(between.summary, /Pair: #2 to #3\./);
  assert.deepEqual([between.context.queryRecordIndex, between.context.queryCard, between.context.subjectCard], [2, 1, 2]);
  assert.match(mapped({ reason: 'RECORD_ID', column: 1, queryRecordIndex: 1, subjectRecordIndex: 2 }).summary,
    /Pair: #1 window 2 to #2\./);
  // The producer's own card places win over the mapping.
  assert.match(mapped({ reason: 'FINITE', queryRecordIndex: 2, subjectRecordIndex: 3, queryCard: 4, subjectCard: 5 }).summary,
    /Pair: #5 to #6\./);
  // A unit the run does not have, and request indexes with no units to read them (D-57): no pair, never a number
  // from another list.
  assert.doesNotMatch(mapped({ reason: 'FINITE', queryRecordIndex: 3, subjectRecordIndex: 4 }).summary, /Pair/);
  assert.doesNotMatch(producerSummary('COMPARISON_INPUT', { reason: 'FINITE', queryRecordIndex: 0, subjectRecordIndex: 1 }), /Pair/);
  const translated = normalizeUserFacingError({ code: 'COMPARISON_INPUT', context: { queryCard: 0, subjectCard: 2, queryWindow: 1 } });
  assert.ok(translated.summaryParts.some((part) => part.text === 'Pair: #{query} to #{subject}.'
    && typeof part.params?.query === 'object' && part.params.query.text === '{n} window {window}'));
});

test('an Upload pair without its BLAST TSV names the missing file (CI-06)', () => {
  assert.match(producerSummary('COMPARISON_INPUT', { reason: 'BLAST_TSV_REQUIRED' }), /Choose a BLAST TSV for this pair/);
  assert.match(producerSummary('COMPARISON_INPUT', { reason: 'PAIR_TOPOLOGY' }), /adjacent rows/);
});

test('an outfmt 7 Fields line that cannot be read names the line (CI-07d)', () => {
  assert.match(producerSummary('COMPARISON_INPUT', { reason: 'OUTFMT7_FIELDS', row: 2 }), /^The comparison input is invalid\. Line 2\. List all 12 standard/);
});

test('a GenBank slot file without records says what it looks like (UJ-07)', () => {
  assert.equal(producerSummary('NO_RECORDS', { reason: 'FASTA_IN_GENBANK' }),
    'No records were found. Choose input containing records. This file looks like FASTA. Choose FASTA (or GFF3 + FASTA when it has a GFF3 file) as the input type, or use a GenBank/DDBJ flat file.');
  assert.match(producerSummary('NO_RECORDS', { reason: 'EMPTY_FILE' }), / The file is empty\.$/);
  assert.match(producerSummary('NO_RECORDS', { reason: 'NOT_GENBANK' }), / The file is not a GenBank\/DDBJ flat file: it has no record header line\.$/);
});

test('a FASTA-only refusal names the record and the letter Python found (PD-OI-068 rev 2)', () => {
  assert.equal(producerSummary('INPUT_INVALID', { reason: 'NOT_NUCLEOTIDE', recordName: 'LvMJNV_ORF1', codepoint: 0x4c }),
    'An input value is invalid. Record: LvMJNV_ORF1. This FASTA file holds a sequence that is not nucleotide, such as a protein; '
    + 'gbdraw draws nucleotide records. Use a FASTA file of DNA or RNA sequences (IUPAC codes A C G T U R Y S W K M B D H V N). '
    + 'First letter that is not a nucleotide code: "L".');
  assert.match(producerSummary('INPUT_INVALID', { reason: 'NOT_NUCLEOTIDE', recordName: 'r', codepoint: 9 }), /code: U\+0009\.$/);
  assert.equal(producerSummary('INPUT_INVALID', { reason: 'EMPTY_SEQUENCE', recordName: 'r 2' }),
    'An input value is invalid. Record: r 2. A record of this FASTA file has no sequence. Give each FASTA record its sequence.');
  // Python decides whether an ID can be shown (error_adapter.py); when it cannot, it sends the record's position.
  assert.equal(producerSummary('INPUT_INVALID', { reason: 'NOT_NUCLEOTIDE', recordPosition: 2, codepoint: 0x4c }),
    'An input value is invalid. Record #2. This FASTA file holds a sequence that is not nucleotide, such as a protein; '
    + 'gbdraw draws nucleotide records. Use a FASTA file of DNA or RNA sequences (IUPAC codes A C G T U R Y S W K M B D H V N). '
    + 'First letter that is not a nucleotide code: "L".');
});

// TK-06: a Depth series with no file in any record names the series and offers
// both recoveries, whether the request builder or the Generate check finds it.
test('a Depth series without a file says to attach a TSV or remove the series (TK-06)', () => {
  const expected = 'The depth input or settings are invalid. Depth series 2. Attach a file to this numeric series, or remove the series.';
  assert.equal(producerSummary('DEPTH_INVALID', { reason: 'DEPTH_SERIES_SOURCE', seriesIndex: 1 }), expected);
  for (const message of [
    'Depth series #2 (logical track index 1) has no TSV source in any record.',
    'Depth series #2 (logical track index 1) has no TSV source in any record. Add a TSV or remove the series.'
  ]) {
    const model = roundtrip(new Error(message));
    assert.deepEqual([model.code, model.context], ['DEPTH_INVALID', { reason: 'DEPTH_SERIES_SOURCE', seriesIndex: 1 }]);
    assert.equal(model.summary, expected);
  }
  // Generate writes the ordinal as data ("#1000", run-analysis.js), and the summary groups it as every shown number.
  const thousandth = roundtrip(new Error('Depth series #1000 (logical track index 999) has no TSV source in any record. Add a TSV or remove the series.'));
  assert.deepEqual([thousandth.code, thousandth.context], ['DEPTH_INVALID', { reason: 'DEPTH_SERIES_SOURCE', seriesIndex: 999 }]);
  assert.match(thousandth.summary, / Depth series 1,000\. /);
});

test('a drawing with every record OFF names the fix (record selection)', () => {
  const model = normalizeUserFacingError(diagnosticError('RECORD_SELECTION', { reason: 'NONE_DRAWN' }));
  assert.equal(model.code, 'RECORD_SELECTION');
  assert.match(model.summary, /Turn on at least one record to draw\./);
});

// OV-644: a rule commit that would draw a Legend row whose key another listed
// row of another color already holds is refused with wording the user can act
// on, without the row key, and without a Retry that fails the same way.
test('a refused rule commit names what to change and offers no Retry (OV-644)', () => {
  const refused = normalizeUserFacingError(diagnosticError('LEGEND_ROW_CONFLICT', {}, { stage: 'rule-validation', operation: 'evaluateRules' }));
  assert.deepEqual([refused.code, refused.operation, refused.stage, refused.actions],
    ['LEGEND_ROW_CONFLICT', 'evaluateRules', 'rule-validation', ['edit-input']]);
  assert.equal(refused.summary, 'A color rule would draw a Legend item that already exists in another color.'
    + ' Change the rule\'s Legend name or color, or rename that Legend item.');
  // OV-1206: the rule owner gave up on a Specific rules import whose inputs kept changing.
  const gaveUp = normalizeUserFacingError(diagnosticError('RULE_INPUTS_CHANGED', {}, { stage: 'rule-validation', operation: 'evaluateRules' }));
  assert.deepEqual([gaveUp.code, gaveUp.operation, gaveUp.stage, gaveUp.actions],
    ['RULE_INPUTS_CHANGED', 'evaluateRules', 'rule-validation', ['retry']]);
  assert.equal(gaveUp.summary, 'The Specific rules file was not applied: colors, color rules, the Legend, or the'
    + ' diagram\'s inputs changed while it was applied. Retry the table import.');
});

// A rejected file never loads, so the advice names another file; it belongs to
// a load only, and "schema" is not a field anyone can find on the screen.
test('the Session load advice follows a load reason, and no message names the schema field', () => {
  const advice = 'Load a Session file that this version of gbdraw supports.';
  const summary = (reason, operation) => normalizeUserFacingError(
    { code: 'INPUT_INVALID', stage: 'request-validation', context: { field: 'schema', reason } }, { operation }).summary;
  for (const reason of ['SESSION_TOO_NEW', 'SESSION_VERSION_UNSUPPORTED', 'SESSION_TOO_OLD', 'SESSION_FORMAT', 'SESSION_FIELDS']) {
    assert.ok(summary(reason, 'session-load').includes(advice), reason);
  }
  assert.ok(summary('FIELDS', 'session-load').includes(advice));
  for (const [reason, operation] of [['TRACK_SCHEMA', 'session-load'], ['TRACK_SCHEMA', 'generate'], ['FIELDS', 'generate'], ['RECORDS_REQUIRED', 'generate']]) {
    assert.ok(!summary(reason, operation).includes(advice), `${reason} ${operation}`);
  }
  for (const reason of ['SESSION_TOO_NEW', 'TRACK_SCHEMA', 'FIELDS']) {
    for (const operation of ['session-load', 'generate']) assert.doesNotMatch(summary(reason, operation), /Field:/);
  }
});

// A setting the user types or chooses is named as its control is, on each channel that reaches the message.
test('a field a user can type or choose is named by its control label', () => {
  const labels = (source) => normalizeUserFacingError(source).summary.match(/Field: (.*?)\. /)?.[1];
  for (const [message, label] of [
    ['Protein BLASTP Pairwise max hits must be a positive integer.', 'Pairwise display max hits'],
    ['Protein BLASTP max hits per protein for groups must be a positive integer.', 'Max hits per protein for groups'],
    ['Collinear minimum anchors must be a positive integer.', 'Min block genes'],
    ['Collinear maximum unit gap must be a non-negative integer.', 'Max unit gap'],
    ['Collinear maximum diagonal drift must be a non-negative integer.', 'Diagonal drift'],
    ['Collinear maximum conflicts in merge gap must be a non-negative integer.', 'Merge conflicts'],
    ['Collinear maximum paralog links per orthogroup must be a positive integer.', 'Paralog links per group'],
    ['Protein BLASTP Max target seqs must be a positive integer or None.', 'LOSATP Max target seqs'],
    ['Collinear orthogroup inference must be a boolean.', 'Build similarity groups with within-record searches'],
    ['Circular multi-record size mode must be one of: auto, linear, equal.', 'Record Size Mode'],
    ['Linear track layout must be one of: above, middle, below.', 'Track Layout'],
    ['Linear label placement must be one of: auto, above_feature.', 'Label Placement'],
    ['Protein BLASTP mode must be one of: pairwise, orthogroup, collinear.', 'LOSATP mode']
  ]) assert.equal(labels(new Error(message)), label, message);
  for (const [field, label] of [
    ['collinear_merge_orientation', 'Merge orientation'], ['collinear_unit_mode', 'Unit mode'], ['collinear_anchor_mode', 'Anchor mode'],
    ['collinear_search_scope', 'Search between'], ['collinear_color_mode', 'Color mode'], ['overflow', 'Overflow behavior'],
    ['layer', 'Annotations'], ['set_id', 'Annotation set'], ['anchor_slot', 'Enabled drawable anchor'], ['to_slot', 'Extend to'],
    ['renderer', 'Renderer'], ['side', 'Track placement'], ['spacing', 'Spacing'], ['depth_min', 'Depth Min'], ['depth_max', 'Depth Max'],
    ['min_depth', 'Depth Min'], ['max_depth', 'Depth Max'], ['conservation_ring_gap', 'Ring Gap'],
    ['multi_record_min_radius_ratio', 'Min Radius Ratio'], ['multi_record_column_gap_ratio', 'Column Gap Ratio'],
    ['multi_record_row_gap_ratio', 'Row Gap Ratio'], ['losatp_match_extent', 'Match extent']
  ]) assert.equal(labels({ code: 'INPUT_INVALID', stage: 'request-validation', context: { field, reason: 'FINITE' } }), label, field);
});

// Review r1 M3, L1, L2, L4: a series setting's refusal names its field and its series, a negative value under the
// log scale names Log Scale, and a BED row speaks of BED.
test('a numeric series refusal names the series setting, Log Scale and BED rows', () => {
  for (const [field, label] of [['min_value', 'Min'], ['max_value', 'Max'], ['negativeColor', 'Negative color'], ['baseline', 'Baseline'],
    ['format', 'Format'], ['agg', 'Window value'], ['style', 'Style'], ['unit', 'Unit']]) {
    assert.match(producerSummary('INPUT_INVALID', { field, reason: 'FINITE', seriesIndex: 0 }), new RegExp(`Depth series 1\\. Field: ${label}\\. Use a finite number\\.$`), field);
  }
  assert.equal(producerSummary('INPUT_INVALID', { field: 'min_value', reason: 'ORDER', seriesIndex: 1 }),
    'An input value is invalid. Depth series 2. Field: Min. The start or minimum must not exceed the end or maximum.');
  assert.match(producerSummary('INPUT_INVALID', { field: 'format', reason: 'CHOICE', seriesIndex: 0 }), /Field: Format\. Choose one of the values this setting's menu offers\.$/);
  assert.match(producerSummary('DEPTH_INVALID', { reason: 'LOG_SCALE_NEGATIVE', seriesIndex: 0 }), /Depth series 1\. Log Scale draws only values of 0 or more\. Turn off Log Scale/);
  assert.match(producerSummary('INPUT_INVALID', { field: 'min_value', reason: 'LOG_SCALE_NEGATIVE', seriesIndex: 0 }), /Field: Min\. Log Scale draws only values/);
  const bed = producerSummary('DEPTH_INVALID', { reason: 'BED_INTERVAL', seriesIndex: 0 });
  assert.match(bed, /A BED row is a reference, a 0-based start of 0 or more and an end greater than its start/);
  assert.doesNotMatch(bed, /bedGraph|samtools/);
});

// OV-4755: a diagram whose composition metadata is not JSON (app/legend-layout/composition-actions.js) is a Result
// that cannot be read, never a Session file that is not JSON: Load names the saved Result, and an operation in the
// page keeps the sentence of a Result it cannot accept.
/**
 * The error that the real composition reader throws for a root SVG with these composition attributes.
 * @param {string | null} schema
 * @param {string | null} raw
 * @param {boolean} [root]
 * @returns {CompositionMetadataError}
 */
const compositionFailure = (schema, raw, root = true) => {
  const attributes = { [COMPOSITION_SCHEMA_ATTRIBUTE]: schema, [COMPOSITION_METADATA_ATTRIBUTE]: raw };
  const svg = root ? { getAttribute: (/** @type {string} */ name) => (Object.hasOwn(attributes, name) ? attributes[name] : null) } : null;
  try {
    parseCompositionMetadata(/** @type {Element} */ (/** @type {unknown} */ (svg)));
  } catch (error) {
    if (error instanceof CompositionMetadataError) return error;
    throw error;
  }
  throw new Error('The composition reader accepted a broken composition.');
};

test('OV-4755: malformed composition metadata is a Result error, not a Session file error', () => {
  const thrown = compositionFailure('1', '{"legendSide":');
  assert.match(thrown.message, /^The SVG composition metadata is not valid JSON:/);
  const load = normalizeUserFacingError(thrown, { operation: 'session-load' });
  assert.deepEqual([load.code, load.stage, load.context], ['RESULT_INVALID', 'result-admission', {}]);
  assert.equal(load.summary, 'The Session was not loaded: a Result saved in it could not be read. Choose another Session file, or Generate the diagram again from its input files.');
  assert.deepEqual(load.actions, ['select-input']);
  assert.doesNotMatch(load.summary, /not a gbdraw Session|valid JSON/);
  const live = normalizeUserFacingError(thrown, { operation: 'generate' });
  assert.deepEqual([live.code, live.summary], ['RESULT_INVALID', 'The generated result could not be accepted. Retry the operation.']);
});

// OV-4756: every failure of the composition reader is a Result that cannot be read, chosen by the error's code: the
// reasons other than malformed JSON were "The operation failed without recognized diagnostic information".
test('OV-4756: every composition failure is a Result that cannot be read, by its code', () => {
  const failures = {
    'not JSON': compositionFailure('1', '{"legendSide":'),
    'not an object': compositionFailure('1', '[1]'),
    'unsupported schema': compositionFailure('9', '{}'),
    'invalid field': compositionFailure('1', '{"legendSide":"nowhere"}'),
    'incomplete': compositionFailure('1', null),
    'missing': compositionFailure(null, null),
    'no root SVG': compositionFailure(null, null, false)
  };
  const { invalidMetadata, missingMetadata, invalidSvg } = COMPOSITION_FAILURE_CODE;
  assert.deepEqual(Object.values(failures).map((error) => error.code), [invalidMetadata, invalidMetadata, invalidMetadata, invalidMetadata,
    invalidMetadata, missingMetadata, invalidSvg]);
  for (const [kind, error] of Object.entries(failures)) {
    const load = normalizeUserFacingError(error, { operation: 'session-load' });
    assert.deepEqual([kind, load.code, load.stage, load.context, load.actions], [kind, 'RESULT_INVALID', 'result-admission', {}, ['select-input']]);
    assert.equal(load.summary, 'The Session was not loaded: a Result saved in it could not be read. Choose another Session file, or Generate the diagram again from its input files.');
    const live = normalizeUserFacingError(error, { operation: 'generate' });
    assert.deepEqual([kind, live.code, live.stage, live.summary], [kind, 'RESULT_INVALID', 'result-admission', 'The generated result could not be accepted. Retry the operation.']);
  }
  // The code decides, not the text: the same sentence with no composition code is not read as a composition failure.
  const bare = normalizeUserFacingError(new Error(failures['not JSON'].message), { operation: 'session-load' });
  assert.notEqual(bare.code, 'RESULT_INVALID');
});
