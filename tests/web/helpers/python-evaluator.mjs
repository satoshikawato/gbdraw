// One Python process per test file evaluates every snippet the file sends.
// Starting `python` and importing gbdraw costs about a second, so a process
// per evaluation made the Web JavaScript tests spend minutes on start-up.
import { spawn } from 'node:child_process';
import { fileURLToPath } from 'node:url';
import { makeTempDirSync } from './temp-dir.cjs';
import { joinedLegendRow, synthesizedRuleTable } from '../../../gbdraw/web/js/app/rule-matching.js';
import { stableFeatureOverrideKey } from '../../../gbdraw/web/js/services/feature-catalog.js';
import { normalizeFeatureSelectorMetadata } from '../../../gbdraw/web/js/services/feature-selector.js';
import { getFeatureColorRuleHash, getRenderedFeatureHash } from '../../../gbdraw/web/js/services/feature-utils.js';

const REPO_ROOT = fileURLToPath(new URL('../../../', import.meta.url));
const STDERR_TAIL_BYTES = 16 * 1024;

// Reads one JSON request per line, runs its `code` with `payload` bound, and
// writes `{result}` (the snippet's `result` variable) or `{error}` (the
// traceback) as one JSON line. Snippets print to stderr, never into the replies.
const SERVER = `
import json, sys, traceback
replies = sys.stdout
sys.stdout = sys.stderr
for line in sys.stdin:
    request = json.loads(line)
    scope = {'payload': request['payload']}
    try:
        exec(request['code'], scope)
        reply = {'result': scope.get('result')}
    except BaseException:
        reply = {'error': traceback.format_exc()}
    replies.write(json.dumps(reply) + '\\n')
    replies.flush()
`;

let server = null;
let queue = Promise.resolve();

const setHeld = (child, held) => {
  for (const handle of [child, child.stdin, child.stdout, child.stderr]) {
    if (held) handle.ref();
    else handle.unref();
  }
};

const startServer = () => {
  // Python's tempfile writes under TMPDIR: a folder of this process, removed when it exits.
  const child = spawn(process.env.PYTHON || 'python', ['-c', SERVER], {
    cwd: REPO_ROOT,
    env: { ...process.env, TMPDIR: makeTempDirSync('gbdraw-python-evaluator-') },
    stdio: ['pipe', 'pipe', 'pipe']
  });
  const current = { child, buffer: '', stderr: '', pending: null };
  child.stdout.setEncoding('utf8');
  child.stderr.setEncoding('utf8');
  child.stdout.on('data', (chunk) => {
    current.buffer += chunk;
    const end = current.buffer.indexOf('\n');
    if (end === -1 || !current.pending) return;
    const line = current.buffer.slice(0, end);
    current.buffer = current.buffer.slice(end + 1);
    const { resolve } = current.pending;
    current.pending = null;
    resolve(JSON.parse(line));
  });
  child.stderr.on('data', (chunk) => {
    current.stderr = (current.stderr + chunk).slice(-STDERR_TAIL_BYTES);
  });
  const fail = (error) => {
    if (server === current) server = null;
    if (current.pending) {
      const { reject } = current.pending;
      current.pending = null;
      reject(new Error(`Python evaluator stopped: ${error}\n${current.stderr}`));
    }
  };
  child.on('error', (error) => fail(error.message));
  child.on('exit', (code, signal) => fail(`exit ${code ?? signal}`));
  child.stdin.on('error', (error) => fail(error.message));
  process.on('exit', () => child.kill());
  setHeld(child, false);
  return current;
};

const send = (code, payload) => {
  server ??= startServer();
  const current = server;
  return new Promise((resolve, reject) => {
    current.pending = { resolve, reject };
    setHeld(current.child, true);
    current.child.stdin.write(`${JSON.stringify({ code, payload })}\n`);
  }).finally(() => setHeld(current.child, false));
};

/**
 * Runs `code` in the shared Python process with `payload` bound and resolves
 * with the JSON value the code assigns to `result`. One request runs at a time;
 * a Python exception rejects with its traceback.
 * @param {string} code
 * @param {unknown} [payload]
 * @returns {Promise<unknown>}
 */
export const evaluatePython = (code, payload = null) => {
  const reply = queue.then(() => send(code, payload));
  queue = reply.catch(() => {});
  return reply.then((response) => {
    if (response.error !== undefined) throw new Error(`Python evaluation failed:\n${response.error}`);
    return response.result;
  });
};

/**
 * A rule preparation's `committedRequest` port: its own request, the same object every time (matches are kept per
 * request, so two preparations never share one). `evaluate` never reads it (`catalogRulesOver` answers over the
 * test's features).
 * @returns {() => { renderRequest: any, resources: any }}
 */
export const ownCommittedRequest = () => {
  const request = { renderRequest: {}, resources: {} };
  return () => request;
};

// A feature of a catalog before schema 5 has no drawn selector values. Where its rendered ID carries its source hash,
// its record was drawn with the source's coordinates and the source values are the drawn ones; otherwise (a cropped,
// reverse-complemented, or rotated record) the drawn values are unknown to the catalog.
/** @param {any} feature */
const drawnSelectorUnknown = (feature) => !feature?.drawnSelector
  && Object.prototype.hasOwnProperty.call(feature || {}, 'drawnSelector')
  && getRenderedFeatureHash(feature) !== String(feature?.selector?.hash || '');

/**
 * The rule row a test's catalog feature stands for (the fixture dict of tests/utils/rule_rows.py): its type, record,
 * qualifiers and selector, with the drawn values where the catalog has them. The page sends Python no rows (it names
 * them by identity); a test that has no committed request builds the rows Python would read from its features.
 * @param {any} feature
 * @param {string} [label]
 */
export const fixtureRuleRow = (feature, label = '') => {
  const metadata = normalizeFeatureSelectorMetadata(feature);
  const qualifiers = Object.fromEntries(Object.entries(feature.selector?.qualifiers || feature.qualifiers || metadata.qualifiers)
    .map(([key, values]) => [key, (Array.isArray(values) ? values : [values]).filter((value) => value != null).map(String)]));
  const drawn = feature?.drawnSelector;
  const text = (/** @type {unknown} */ value) => (typeof value === 'string' && value ? value : null);
  const identity = { record_key: text(feature.record_key), feature_id: text(feature.biological_feature_id) };
  const hash = getFeatureColorRuleHash(feature);
  const selector = drawn
    ? { hash: hash || null, ...identity, location: drawn.location, record_location: drawn.recordLocation }
    : drawnSelectorUnknown(feature)
      ? { hash: hash || null, ...identity, location: null, record_location: null }
      : { hash: hash || metadata.stableFeatureId, ...identity, location: metadata.location,
          record_location: metadata.recordLocation || `${metadata.record}:${metadata.position}` };
  return { type: metadata.featureType, record: metadata.record, qualifiers, selector, label };
};

/**
 * The rows of the test's features by identity, each identity once: a feature without both identity fields has no
 * row (it matches nothing).
 * @param {readonly object[]} features
 */
const identityRows = (features) => {
  const seen = new Set();
  return features.flatMap((feature) => {
    const row = /** @type {any} */ (feature);
    const recordKey = row.record_key ?? row.recordKey;
    const biologicalFeatureId = row.biological_feature_id ?? row.biologicalFeatureId;
    const identity = stableFeatureOverrideKey(row);
    if (!recordKey || !biologicalFeatureId || seen.has(identity)) return [];
    seen.add(identity);
    return [{ recordKey, biologicalFeatureId, row: fixtureRuleRow(row) }];
  });
};

/**
 * The Worker's `evaluateCatalogRules` over the test's features, for a rule preparation's `evaluate`: Python's
 * `match_rule_rows` (catalog_sequences.py, the owner the Worker's helper calls) over the rows of `getFeatures()`.
 * `options` and the request of the payload are not read. With `webErrors`, a Python error rejects with the error
 * model the Worker sends the page (`serialize_web_error`, operation `evaluateCatalogRules`), as the helper does.
 * @param {() => readonly object[]} getFeatures
 * @param {{ webErrors?: boolean }} [options]
 * @returns {(payload: { kind: string, rules: readonly unknown[], labels?: readonly unknown[] }, options?: unknown) => Promise<import('../../../gbdraw/web/js/contracts/rule-synthesis.generated.js').CatalogRuleMatches>}
 */
export const catalogRulesOver = (getFeatures, { webErrors = false } = {}) => async ({ kind, rules, labels }) => {
  const reply = /** @type {{ result?: string, error?: unknown }} */ (await evaluatePython(`
import json
from gbdraw.web_support.error_adapter import private_web_execution, serialize_web_error
from tests.utils.rule_rows import match_identity_rows_json
if payload['webErrors']:
    try:
        with private_web_execution():
            result = {'result': match_identity_rows_json(json.dumps(payload))}
    except Exception as error:
        result = {'error': serialize_web_error(error, operation='evaluateCatalogRules', stage='rule-validation')}
else:
    result = {'result': match_identity_rows_json(json.dumps(payload))}
`, { rows: identityRows(getFeatures()), kind, rules, labels: labels ?? null, webErrors }));
  if (reply.error !== undefined) throw reply.error;
  return JSON.parse(/** @type {string} */ (reply.result));
};

/**
 * The Worker's `evaluateCatalogRules` for a Result without its request (`canonicalRequest` null), for a rule
 * preparation's `evaluate`: `evaluate_catalog_rules_json` over the stored rows the page sends (none: the rules are
 * only checked), nothing staged.
 * @param {{ rules: readonly unknown[], kind: string, labels?: readonly unknown[], storedRows?: readonly unknown[] }} payload
 * @returns {Promise<import('../../../gbdraw/web/js/contracts/rule-synthesis.generated.js').CatalogRuleMatches>}
 */
export const storedRowRulesOver = async ({ rules, kind, labels, storedRows }) => JSON.parse(await evaluatePython(`
import json, tempfile
from gbdraw.web_support.catalog_sequences import evaluate_catalog_rules_json
result = evaluate_catalog_rules_json('null', '{}', tempfile.mkdtemp(), *payload)
`, [JSON.stringify(rules), kind, kind === 'label' ? JSON.stringify(labels ?? []) : 'null', JSON.stringify(storedRows ?? null)]));

/**
 * The Worker's `synthesizeColorRules` over the test's features (OV-244), for a rule preparation's `synthesize`:
 * Python's `synthesize_rule_rows` over the rows of `getFeatures()`, with the edit by identity.
 * @param {() => readonly object[]} getFeatures
 * @returns {(payload: { edit: unknown }) => Promise<import('../../../gbdraw/web/js/contracts/rule-synthesis.generated.js').SynthesizedColorRules>}
 */
export const synthesisOver = (getFeatures) => async ({ edit }) => JSON.parse(await evaluatePython(`
import json
from tests.utils.rule_rows import synthesize_identity_rows_json
result = synthesize_identity_rows_json(json.dumps(payload))
`, { rows: identityRows(getFeatures()), edit }));

/**
 * The Worker's typed override check, for `setUnmanagedConfigOverrideValidator`.
 * @param {{ mode: string, config: unknown, configOverrides: unknown, managedPaths: unknown, source: string }} payload
 */
export const validateWebConfigOverrides = async (payload) => JSON.parse(await evaluatePython(`
import json
from gbdraw.web_support.config_overrides import validate_web_config_overrides_json
result = validate_web_config_overrides_json(payload['mode'], json.dumps(payload['config']),
    json.dumps(payload['configOverrides']), json.dumps(payload['managedPaths']), payload['source'])
`, payload));

/**
 * Python's split of a flat Web draft into Session 46 mode slices. Without `paletteColors`, override colors merge into
 * the draft palette's colors, as the Gallery publication bridge (tools/publish_gallery_session.mjs) splits.
 * @param {unknown} input the flat draft
 * @param {{ committedMode: unknown, modeProfiles?: unknown, depthSources?: unknown, paletteColors?: unknown }} context
 * @returns {Promise<import('../../../gbdraw/web/js/services/gallery-session-publication.js').PublicationSplitDraft>}
 */
export const pythonDraftSplit = async (input, context) => JSON.parse(await evaluatePython(`
import json
from gbdraw.session_io import mode_split_palette_colors, split_draft_into_modes
context = payload['context']
result = json.dumps(split_draft_into_modes(
    payload['input'],
    committed_mode=context['committedMode'],
    mode_profiles=context.get('modeProfiles'),
    depth_sources=context.get('depthSources'),
    palette_colors=context['paletteColors'] if 'paletteColors' in context else mode_split_palette_colors(payload['input'].get('config')),
))
`, { input, context }));

/**
 * The rule owner's `groupColorRules` (app/feature-editor/rule-actions.js) over
 * `preparation`, for a test that stands in for the rule owner; `rowRules` reads
 * the rules a Legend row draws by its key, as `getLegendRowRules` does. It
 * returns the next table without the Legend order the rule owner's build
 * answers with (the test's rule owner reads a table).
 * @param {{ synthesizeGroup: Function }} preparation
 * @param {(feature: any) => string[]} [labelsOf]
 * @param {(key: string) => readonly unknown[]} [rowRules]
 */
export const groupColorRulesOver = (preparation, labelsOf = () => [], rowRules = () => []) => (features, color, caption, scope, joins = null) => async (current) => {
  const joined = joins === null ? null : joinedLegendRow(rowRules(joins), current, []);
  const { table } = await preparation.synthesizeGroup({ scope, features, labels: features.map(labelsOf), color, caption, joins: joined, drawn: [] }, current);
  return synthesizedRuleTable(table, current);
};

// Load's Python steps of an older Session (DESIGN 4.3): the Worker port as
// the composition root sets it, with Python's step of each operation
// evaluated here (a Session 27-44's move, a Session 46-50's saved LOSATP rows,
// OV-3545); a helper error is thrown as the Worker client throws it. `calls`
// collects each document sent; `operations` the operation of each call;
// `requests` each request sent, as it was sent.
export const pythonLegacySessionUpgrader = (calls = [], operations = [], requests = []) => async (operation, request) => {
  const { document, storedRequestSchema, legendRowLists } = request;
  calls.push(document);
  operations.push(operation);
  requests.push(request);
  const reply = JSON.parse(await evaluatePython(operation === 'storeSavedProteinResults' ? `
import json
from gbdraw.web_support.legacy_session import saved_protein_results_json
result = saved_protein_results_json(json.dumps(json.loads(payload)["document"]))
` : `
import json
from gbdraw.web_support.legacy_session import legacy_session_to_drawings_json
request = json.loads(payload)
result = legacy_session_to_drawings_json(
    json.dumps(request["document"]), json.dumps(request["storedRequestSchema"]), json.dumps(request["legendRowLists"])
)
`, JSON.stringify({ document, storedRequestSchema: storedRequestSchema ?? null, legendRowLists: legendRowLists ?? null })));
  if (reply.error) throw reply.error;
  return { result: reply };
};

/**
 * The rule owner's `reviseColorRules` (app/feature-editor/rule-actions.js) over
 * `preparation`, for a test that stands in for the rule owner.
 * @param {{ synthesizeGroup: Function }} preparation
 * @param {(key: string) => readonly unknown[]} rowRules
 */
export const reviseColorRulesOver = (preparation, rowRules) => (rows, patch, joins, keepsColors = false) => async (current, revise) => {
  const next = current.map((rule) => (rows.includes(rule) ? revise(rule, keepsColors ? { cap: patch.cap } : patch) : rule));
  const joined = joins === null ? null : joinedLegendRow(rowRules(joins), current, rows);
  if (!joined || !joined.rows.some((index) => index < joined.at)) return next;
  const { table } = await preparation.synthesizeGroup({
    scope: 'group', features: [], labels: [], color: patch.color, caption: patch.cap, joins: joined, drawn: []
  }, next);
  return synthesizedRuleTable(table, next);
};
