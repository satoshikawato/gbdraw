// One Python process per test file evaluates every snippet the file sends.
// Starting `python` and importing gbdraw costs about a second, so a process
// per evaluation made the Web JavaScript tests spend minutes on start-up.
import { spawn } from 'node:child_process';
import { fileURLToPath } from 'node:url';
import { makeTempDirSync } from './temp-dir.cjs';
import { joinedLegendRow, ruleFeaturePayload, synthesizedRuleTable } from '../../../gbdraw/web/js/app/rule-matching.js';
import { stableFeatureOverrideKey } from '../../../gbdraw/web/js/services/feature-catalog.js';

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

/** @param {{ features: unknown, rules: unknown, kind: string }} payload */
export const evaluatePythonRules = async (payload) => JSON.parse(await evaluatePython(`
import json
from gbdraw.web_support.rule_matching import evaluate_rules_json
result = evaluate_rules_json(json.dumps(payload['features']), json.dumps(payload['rules']), payload['kind'])
`, payload));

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

/**
 * The Worker's `evaluateCatalogRules` over the test's features, for a rule preparation's `evaluate`: Python's
 * `evaluate_rules_json` matches the rules over the payloads of `getFeatures()`, and its positional reply is
 * turned into `CatalogRuleMatches` (by record key and biological feature ID). A feature without both identity
 * fields has no row: it matches nothing. `options` and the request of the payload are not read.
 * @param {() => readonly object[]} getFeatures
 * @param {typeof evaluatePythonRules} [evaluateRows] Python's positional evaluation (a test that classifies its errors passes its own)
 * @returns {(payload: { kind: string, rules: readonly unknown[] }, options?: unknown) => Promise<import('../../../gbdraw/web/js/contracts/rule-synthesis.generated.js').CatalogRuleMatches>}
 */
export const catalogRulesOver = (getFeatures, evaluateRows = evaluatePythonRules) => async ({ kind, rules }) => {
  const seen = new Set();
  const rows = getFeatures().filter((feature) => {
    const record = /** @type {any} */ (feature).record_key ?? /** @type {any} */ (feature).recordKey;
    const id = /** @type {any} */ (feature).biological_feature_id ?? /** @type {any} */ (feature).biologicalFeatureId;
    if (!record || !id) return false;
    const identity = stableFeatureOverrideKey(/** @type {any} */ (feature));
    if (seen.has(identity)) return false;
    seen.add(identity);
    return true;
  });
  const reply = await evaluateRows({ kind, rules, features: rows.map((feature) => ruleFeaturePayload(/** @type {any} */ (feature))) });
  /** @type {Map<string, { recordKey: string, matches: string[][], priorities: number[][], winners: string[][] }>} */
  const records = new Map();
  const recordOf = (/** @type {any} */ feature) => {
    const recordKey = feature.record_key ?? feature.recordKey;
    if (!records.has(recordKey)) {
      records.set(recordKey, {
        recordKey,
        matches: rules.map(() => []),
        priorities: kind === 'color' ? rules.map(() => []) : [],
        winners: kind === 'visibility' ? [] : rules.map(() => [])
      });
    }
    return /** @type {NonNullable<ReturnType<typeof records.get>>} */ (records.get(recordKey));
  };
  rows.forEach((feature, index) => {
    const row = /** @type {any} */ (feature);
    const id = row.biological_feature_id ?? row.biologicalFeatureId;
    const record = recordOf(row);
    reply.matches[index].forEach((rule, at) => {
      record.matches[rule].push(id);
      if (kind === 'color') record.priorities[rule].push(reply.priorities[index][at]);
    });
    if (kind !== 'visibility' && reply.winners[index] >= 0) record.winners[reply.winners[index]].push(id);
  });
  records.forEach((record) => {
    record.matches.forEach((ids, rule) => {
      const order = ids.map((_, at) => at).sort((a, b) => (ids[a] < ids[b] ? -1 : ids[a] > ids[b] ? 1 : 0));
      record.matches[rule] = order.map((at) => ids[at]);
      if (kind === 'color') record.priorities[rule] = order.map((at) => record.priorities[rule][at]);
    });
    record.winners = record.winners.map((ids) => [...ids].sort());
  });
  return { records: [...records.values()] };
};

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
 * The Worker's `synthesizeColorRules` helper (OV-244), for a rule preparation's `synthesize`.
 * @param {unknown} request
 */
export const synthesizePythonColorRules = async (request) => JSON.parse(await evaluatePython(`
import json
from gbdraw.web_support.rule_matching import synthesize_color_rules_json
result = synthesize_color_rules_json(json.dumps(payload))
`, request));

/**
 * The Worker's `synthesisQualifiers` helper (D5), for a rule preparation's `synthesisQualifiers`.
 * @param {unknown} request
 */
export const synthesisPythonQualifiers = async (request) => JSON.parse(await evaluatePython(`
import json
from gbdraw.web_support.rule_matching import synthesis_qualifiers_json
result = synthesis_qualifiers_json(json.dumps(payload))
`, request));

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
// collects each document sent; `operations` the operation of each call.
export const pythonLegacySessionUpgrader = (calls = [], operations = []) => async (operation, { document, storedRequestSchema }) => {
  calls.push(document);
  operations.push(operation);
  const reply = JSON.parse(await evaluatePython(operation === 'storeSavedProteinResults' ? `
import json
from gbdraw.web_support.legacy_session import saved_protein_results_json
result = saved_protein_results_json(json.dumps(json.loads(payload)["document"]))
` : `
import json
from gbdraw.web_support.legacy_session import legacy_session_to_drawings_json
request = json.loads(payload)
result = legacy_session_to_drawings_json(json.dumps(request["document"]), json.dumps(request["storedRequestSchema"]))
`, JSON.stringify({ document, storedRequestSchema: storedRequestSchema ?? null })));
  if (reply.error) throw reply.error;
  return { result: reply };
};

/**
 * The rule owner's `reviseColorRules` (app/feature-editor/rule-actions.js) over
 * `preparation`, for a test that stands in for the rule owner.
 * @param {{ synthesizeGroup: Function }} preparation
 * @param {(key: string) => readonly unknown[]} rowRules
 */
export const reviseColorRulesOver = (preparation, rowRules) => (rows, patch, joins) => async (current, revise) => {
  const next = current.map((rule) => (rows.includes(rule) ? revise(rule, patch) : rule));
  const joined = joins === null ? null : joinedLegendRow(rowRules(joins), current, rows);
  if (!joined || !joined.rows.some((index) => index < joined.at)) return next;
  const { table } = await preparation.synthesizeGroup({
    scope: 'group', features: [], labels: [], color: patch.color, caption: patch.cap, joins: joined, drawn: []
  }, next);
  return synthesizedRuleTable(table, next);
};
