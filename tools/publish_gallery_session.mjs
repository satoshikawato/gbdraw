#!/usr/bin/env node

import { spawn } from 'node:child_process';
import { webcrypto } from 'node:crypto';
import { appendFile, readFile, writeFile } from 'node:fs/promises';
import { resolve as resolvePath } from 'node:path';
import { fileURLToPath } from 'node:url';
import { gunzipSync } from 'node:zlib';
import { LOSAT_SEARCH_FLAGS } from '../gbdraw/web/js/contracts/schema.generated.js';
import { resolveLinearComparisonPlan } from '../gbdraw/web/js/services/linear-comparisons.js';
import { LOSAT_WASM_BUILD } from '../gbdraw/web/js/services/losat-build.generated.js';
import { webLosatRuntimeRecord } from '../gbdraw/web/js/services/losat-cache.js';
import { runLosatPairDirect } from '../gbdraw/web/js/services/losat-runtime.js';
import {
  createGallerySessionPublication, galleryPublicationDocument, galleryPublicationView
} from '../gbdraw/web/js/services/gallery-session-publication.js';
import {
  assertCanonicalRenderRequestsEquivalent,
  buildCanonicalRenderRequest,
  buildCanonicalRequestState,
  readPublishedRenderRequest,
  projectCanonicalSessionRequest
} from '../gbdraw/web/js/services/session-request.js';
import { normalizePaletteDefinitions } from '../gbdraw/web/js/utils/color-utils.js';
import { installSvgDom } from './svg-dom.mjs';

if (!globalThis.crypto) globalThis.crypto = webcrypto;
// The rebuild reads Python's Legend rows from the Session's Results' SVG, as Generate reads them in the browser
// (`pythonRowsOfResults` in services/legend-draft-rows.js): Node has no DOMParser of its own.
installSvgDom();

const REPO_ROOT = fileURLToPath(new URL('..', import.meta.url));
// The publication's draft split is Python's `split_draft_into_modes`
// (gbdraw/session_io.py). The bridge reads and writes Session files
// (`.gbdraw`) through `tools/refresh_gallery_sessions.py`, which calls it: it
// edits a Session as one JSON payload whose resources hold their bytes as
// base64 (`_read_session_file`), and writes it back unchecked
// (`_write_staged_session`); the refresh checks each file where it reads it as
// a Session. It names its own interpreter in PYTHON.
const SPLIT_DRAFT = `
import json, sys
from gbdraw.session_io import mode_split_palette_colors, split_draft_into_modes
payload = json.load(sys.stdin)
context = payload['context']
json.dump(split_draft_into_modes(
    payload['draft'],
    committed_mode=context['committedMode'],
    palette_colors=mode_split_palette_colors(payload['draft'].get('config')),
), sys.stdout)
`;
const READ_SESSION = `
import json, sys
from pathlib import Path
from tools.refresh_gallery_sessions import _read_session_file
sys.stdout.buffer.write(json.dumps(_read_session_file(Path(sys.argv[1])), ensure_ascii=False).encode('utf-8'))
`;
// One Gallery Session text (OV-3370): Python writes every Session file the bridge writes.
const WRITE_SESSION = `
import json, sys
from pathlib import Path
from tools.refresh_gallery_sessions import _write_staged_session
_write_staged_session(Path(sys.argv[1]), json.load(sys.stdin))
`;

/**
 * Run Python `source` with `args` and `input` on its standard input.
 * @param {string} task what the code does, for the error
 * @param {string} source
 * @param {string[]} args
 * @param {string} input
 * @returns {Promise<string>} its standard output
 */
const runPython = (task, source, args, input) => new Promise((resolve, reject) => {
  const child = spawn(process.env.PYTHON || 'python', ['-c', source, ...args], {
    cwd: REPO_ROOT,
    stdio: ['pipe', 'pipe', 'pipe']
  });
  let stdout = '';
  let stderr = '';
  child.stdout.setEncoding('utf8').on('data', (chunk) => { stdout += chunk; });
  child.stderr.setEncoding('utf8').on('data', (chunk) => { stderr += chunk; });
  child.on('error', reject);
  // A Python that exits before it reads its input (EPIPE) is reported by `close` with its stderr.
  child.stdin.on('error', () => {});
  child.on('close', (code) => {
    if (code === 0) resolve(stdout);
    else reject(new Error(`Python's ${task} failed (exit ${code}):\n${stderr}`));
  });
  child.stdin.end(input);
});

// Python's plan of the drawn units, as the diagram Worker's `planLinearUnits` gives it.
const PLAN_LINEAR_UNITS = `
import json, sys
from gbdraw.web_support.linear_units import plan_linear_units_json
payload = json.load(sys.stdin)
print(plan_linear_units_json(json.dumps(payload['records']), json.dumps(payload['pairs'])))
`;
/** @param {{ records: unknown[], pairs: unknown[] }} payload */
const pythonLinearUnitPlan = async (payload) => ({
  result: JSON.parse(await runPython('unit plan', PLAN_LINEAR_UNITS, [], JSON.stringify(payload)))
});

/** @type {import('../gbdraw/web/js/services/gallery-session-publication.js').PublicationDraftSplit} */
const pythonDraftSplit = async (draft, context) => JSON.parse(
  await runPython('draft split', SPLIT_DRAFT, [], JSON.stringify({ draft, context }))
);

// The app's palettes, as app/palettes.js loads them: the rebuild keys the rule rows of a Legend edit in their type
// colors, as Generate does.
const PALETTE_DEFINITIONS = normalizePaletteDefinitions(JSON.parse(
  await readFile(resolvePath(REPO_ROOT, 'gbdraw/web/gallery/palettes/palettes.json'), 'utf8')
).palettes);

const {
  finalizeGallerySessionPublication,
  prepareGallerySessionForPublication,
  validateGalleryPublicationReadiness
} = createGallerySessionPublication({
  assertRequestsEquivalent: assertCanonicalRenderRequestsEquivalent,
  buildRequest: buildCanonicalRenderRequest,
  buildRequestState: buildCanonicalRequestState,
  readRequest: readPublishedRenderRequest,
  projectRequest: projectCanonicalSessionRequest,
  resolveComparisonPlan: resolveLinearComparisonPlan,
  planLinearUnits: pythonLinearUnitPlan,
  splitDraft: pythonDraftSplit,
  paletteDefinitions: PALETTE_DEFINITIONS
});

// A Session file as the publication reads it: the one-drawing view of the
// drawing it shows, and that drawing's ID and name (Session 51).
const readSession = async (path) => galleryPublicationView(
  JSON.parse(await runPython('Session read', READ_SESSION, [resolvePath(path)], ''))
);

const writeSession = async (path, session) => {
  await runPython('Session write', WRITE_SESSION, [resolvePath(path)], JSON.stringify(session));
};

const safeReport = (session, equivalence) => ({
  version: session.version,
  requestSchema: session.renderRequest?.schema,
  mode: session.renderRequest?.mode,
  grouping: session.renderRequest?.grouping,
  recordCount: session.renderRequest?.records?.length || 0,
  committedDigest: equivalence?.expected?.digest || null,
  rebuiltDigest: equivalence?.actual?.digest || null,
  resourceBindings: equivalence?.expected?.resourceBindings || []
});

const writeReport = async (path, report) => {
  if (!path) return;
  await writeFile(path, `${JSON.stringify(report, null, 2)}\n`, 'utf8');
};

/**
 * A raw LOSAT result to search again with the LOSAT the Web app ships: its search, as the Session stores it, and the
 * files that hold its query and subject FASTA.
 * @typedef {{ program: string, outfmt: string, args: string[], query: string, subject: string }} LosatSearchJob
 */

/**
 * Whether the shipped LOSAT made a stored result: its runtime record holds every field of the record the Web app
 * writes beside a search now (`webLosatRuntimeRecord`).
 * @param {{ program: string, runtime?: unknown }} entry
 */
const madeByShippedLosat = (entry) => {
  const runtime = entry.runtime;
  if (typeof runtime !== 'object' || runtime === null) return false;
  return Object.entries(webLosatRuntimeRecord(entry.program)).every(
    ([field, value]) => /** @type {Record<string, unknown>} */ (runtime)[field] === value
  );
};

// The LOSAT results a Session stores that the refresh searches again: every one the shipped LOSAT did not make, a
// result with no runtime record included (a LOSAT update; Generate itself still reuses some, `isReusableLosatEntry`).
const staleLosatResults = async (entriesPath, outputPath) => {
  /** @type {{ program: string, runtime?: unknown }[]} */
  const entries = JSON.parse(await readFile(entriesPath, 'utf8'));
  await writeFile(outputPath, JSON.stringify(entries.map((entry) => !madeByShippedLosat(entry))), 'utf8');
};

// The serial LOSAT Wasm the Web app ships, compiled as its LOSAT worker compiles it, with the WASI shim it runs under.
const shippedLosat = async () => {
  const web = new URL('../gbdraw/web/', import.meta.url);
  const wasiShim = await import(new URL('vendor/browser_wasi_shim/dist/index.js', web).href);
  const wasmModule = await WebAssembly.compile(gunzipSync(await readFile(new URL(`wasm/losat/${LOSAT_WASM_BUILD.files['losat.wasm'].stored}`, web))));
  return { wasiShim, wasmModule };
};

// Search each job with the shipped LOSAT, and record that runtime as Generate records it beside the rows.
const searchWithShippedLosat = async (jobsPath, outputPath) => {
  const { wasiShim, wasmModule } = await shippedLosat();
  /** @type {LosatSearchJob[]} */
  const jobs = JSON.parse(await readFile(jobsPath, 'utf8'));
  const results = [];
  for (const job of jobs) {
    const [queryFasta, subjectFasta] = await Promise.all([readFile(job.query, 'utf8'), readFile(job.subject, 'utf8')]);
    const text = await runLosatPairDirect({
      program: job.program, queryFasta, subjectFasta, outfmt: job.outfmt, extraArgs: job.args, wasiShim, wasmModule
    });
    results.push({ text, runtime: webLosatRuntimeRecord(job.program) });
  }
  await writeFile(outputPath, JSON.stringify(results), 'utf8');
};

/**
 * The shipped LOSAT as a LOSAT command line, the executable Python's protein planner runs in the refresh's replay
 * (it plans, batches and splits the searches). It answers `--version`, `<program> -help` (the search options Generate
 * passes LOSAT, from the generated contract) and `<program> -query Q -subject S -outfmt F [option value]...
 * [-num_threads N]` (serial: the thread count is not passed on), whose rows it prints; each search appends to
 * `runtimeLogPath` the program and the runtime record Generate writes beside its rows.
 * @param {string} runtimeLogPath
 * @param {string[]} argv
 */
const shippedLosatCommandLine = async (runtimeLogPath, argv) => {
  // Standard output holds the rows only; the shim's log lines go to standard error.
  console.log = console.error;
  if (argv.length === 1 && argv[0] === '--version') {
    process.stdout.write(`losat ${LOSAT_WASM_BUILD.version}\n`);
    return;
  }
  const [program, ...words] = argv;
  if (words.length === 1 && words[0] === '-help') {
    process.stdout.write(Object.values(LOSAT_SEARCH_FLAGS).map((flag) => `  ${flag}\n`).join(''));
    return;
  }
  /** @type {Record<string, string>} */
  const named = {};
  /** @type {string[]} */
  const extraArgs = [];
  for (let index = 0; index < words.length; index += 1) {
    if (['-query', '-subject', '-outfmt', '-num_threads'].includes(words[index]) && index + 1 < words.length) {
      named[words[index]] = words[index + 1];
      index += 1;
    } else {
      extraArgs.push(words[index]);
    }
  }
  if (!program || !named['-query'] || !named['-subject'] || !named['-outfmt']) {
    throw new Error('Usage: publish_gallery_session.mjs shipped-losat LOG PROGRAM -query Q -subject S -outfmt F [ARGS]');
  }
  const { wasiShim, wasmModule } = await shippedLosat();
  const [queryFasta, subjectFasta] = await Promise.all([readFile(named['-query'], 'utf8'), readFile(named['-subject'], 'utf8')]);
  const text = await runLosatPairDirect({
    program, queryFasta, subjectFasta, outfmt: named['-outfmt'], extraArgs, wasiShim, wasmModule
  });
  process.stdout.write(text);
  await appendFile(runtimeLogPath, `${JSON.stringify({ program, runtime: webLosatRuntimeRecord(program) })}\n`, 'utf8');
};

const main = async () => {
  const [command, ...args] = process.argv.slice(2);
  if (command === 'stale-losat' || command === 'search-losat') {
    const [inputPath, outputPath] = args;
    if (!inputPath || !outputPath) throw new Error(`Usage: publish_gallery_session.mjs ${command} INPUT OUTPUT`);
    await (command === 'stale-losat' ? staleLosatResults : searchWithShippedLosat)(inputPath, outputPath);
    return;
  }
  if (command === 'shipped-losat') {
    const [runtimeLogPath, ...argv] = args;
    if (!runtimeLogPath) throw new Error('Usage: publish_gallery_session.mjs shipped-losat LOG ARGS...');
    await shippedLosatCommandLine(runtimeLogPath, argv);
    return;
  }
  if (command === 'prepare') {
    const [inputPath, outputPath, reportPath] = args;
    if (!inputPath || !outputPath) {
      throw new Error('Usage: publish_gallery_session.mjs prepare INPUT OUTPUT [REPORT]');
    }
    const input = await readSession(inputPath);
    const result = await prepareGallerySessionForPublication(input.view);
    await writeSession(outputPath, galleryPublicationDocument(result.session, input.drawing));
    await writeReport(reportPath, safeReport(result.session, result.equivalence));
    return;
  }
  if (command === 'finalize') {
    const [preparedPath, replayedPath, outputPath, reportPath] = args;
    if (!preparedPath || !replayedPath || !outputPath) {
      throw new Error(
        'Usage: publish_gallery_session.mjs finalize PREPARED REPLAYED OUTPUT [REPORT]'
      );
    }
    const prepared = await readSession(preparedPath);
    const result = await finalizeGallerySessionPublication({
      prepared: prepared.view,
      replayed: (await readSession(replayedPath)).view
    });
    await writeSession(outputPath, galleryPublicationDocument(result.session, prepared.drawing));
    await writeReport(reportPath, safeReport(result.session, result.equivalence));
    return;
  }
  if (command === 'verify') {
    const [inputPath, reportPath] = args;
    if (!inputPath) {
      throw new Error('Usage: publish_gallery_session.mjs verify INPUT [REPORT]');
    }
    const session = (await readSession(inputPath)).view;
    const result = await validateGalleryPublicationReadiness(session);
    await writeReport(reportPath, safeReport(session, result.equivalence));
    return;
  }
  throw new Error('Expected command: prepare, finalize, verify, stale-losat, search-losat, or shipped-losat.');
};

main().catch((error) => {
  console.error(error?.message || error);
  process.exitCode = 1;
});
