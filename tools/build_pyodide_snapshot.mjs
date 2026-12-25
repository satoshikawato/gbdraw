// Builds the diagram Worker's Pyodide snapshot (snapshot.bin, state.json and
// fs.bin) in Node, from the prepared browser wheel, for a test server
// (docs/internal/SELECTIVE_CI.md, "Pyodide snapshot"). The runtime it captures
// is the Worker's cold boot: the same package recipe (installRuntimePackages)
// on the dependency wheels config.js lists and the gbdraw wheel, then the
// end the Worker's boot has (finishSnapshotBoot: the Worker helpers and a
// garbage collection, then the capture). Its key is the Worker's
// (pyodideSnapshotKeyOf): from the gbdraw wheel's sidecar, which
// tools/prepare_browser_wheel.py writes, the engine and the helper source it
// runs (PYTHON_HELPERS). The build fails when an install fails, the capture
// fails or an installed distribution misses a requirement. Run
// tools/prepare_browser_wheel.py first.
//
// Usage: node tools/build_pyodide_snapshot.mjs <output directory>
import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';

const root = resolve(fileURLToPath(new URL('..', import.meta.url)));
const web = join(root, 'gbdraw/web');
/** @param {string} path */
const importWeb = (path) => import(pathToFileURL(join(web, path)).href);

/**
 * The key of a snapshot built here: the Worker's derivation on the sidecar at
 * `sidecarPath`, the file the Worker fetches, and the helper source both run.
 * @param {string} sidecarPath
 * @returns {Promise<string>}
 */
export const buildPyodideSnapshotKey = async (sidecarPath) => {
  const { pyodideSnapshotKeyOf } = await importWeb('js/workers/pyodide-snapshot.js');
  const { PYTHON_HELPERS } = await importWeb('js/app/python-helpers.js');
  return pyodideSnapshotKeyOf({ sidecar: new Uint8Array(readFileSync(sidecarPath)), helpers: PYTHON_HELPERS, where: sidecarPath });
};

/**
 * The snapshot of a runtime whose packages are installed: the Worker's end of
 * the boot (finishSnapshotBoot), then the check that every requirement of
 * every installed distribution is installed, so a dependency the recipe
 * misses fails the build, not a later Generate. The check runs after the
 * capture (it reads installed metadata only), so the snapshot holds what the
 * Worker keeps and none of the modules the check imports.
 * @param {import('../gbdraw/web/js/workers/pyodide-snapshot.js').PyodideRuntime & {
 *   runPythonAsync: (source: string) => Promise<unknown>,
 *   runPython: (source: string, options: { globals: unknown }) => unknown,
 *   toPy: (value: Record<string, never>) => unknown
 * }} pyodide
 * @param {string} key
 * @param {string} helpers The helper source `key` is made from.
 * @returns {Promise<import('../gbdraw/web/js/workers/pyodide-snapshot.js').PyodideSnapshotParts>}
 */
export const captureBuilderSnapshot = async (pyodide, key, helpers) => {
  const { finishSnapshotBoot, pyodideSnapshotFailureDetail } = await importWeb('js/workers/pyodide-snapshot.js');
  const { snapshot, error } = await finishSnapshotBoot(pyodide, key, helpers, (/** @type {string} */ source) => pyodide.runPythonAsync(source));
  if (snapshot === null) {
    const detail = pyodideSnapshotFailureDetail(error) ?? String(error instanceof Error ? error.message : error);
    throw new Error(`The Pyodide snapshot capture failed: ${detail}`, { cause: error });
  }
  const missing = JSON.parse(String(pyodide.runPython(`
import importlib.metadata as md, json
from micropip._vendored.packaging.src.packaging.requirements import Requirement
from micropip._vendored.packaging.src.packaging.utils import canonicalize_name
installed = {canonicalize_name(d.metadata['Name']) for d in md.distributions()}
json.dumps(sorted({f"{d.metadata['Name']} requires {r}" for d in md.distributions() for r in (d.requires or [])
  if (q := Requirement(r)) and (not q.marker or q.marker.evaluate({'extra': ''}))
  and canonicalize_name(q.name) not in installed}))
`, { globals: pyodide.toPy({}) })));
  if (missing.length) throw new Error(`The snapshot runtime misses dependencies: ${missing.join('; ')}`);
  return snapshot;
};

const main = async () => {
  if (process.argv.length !== 3) throw new Error('Usage: node tools/build_pyodide_snapshot.mjs <output directory>');
  // With WebAssembly JSPI, Pyodide adds a function table entry at startup, so a
  // snapshot made without it does not restore in Chromium, which has it.
  if (typeof (/** @type {Record<string, unknown>} */ (WebAssembly)).Suspending !== 'function') {
    throw new Error(`Node ${process.version} has no WebAssembly JSPI (WebAssembly.Suspending); `
      + 'Chromium cannot restore a snapshot made without it. Use the Node version in .node-version.');
  }
  const outDir = resolve(process.argv[2]);
  const started = performance.now();
  const {
    GBDRAW_WHEEL_NAME, PYODIDE_INDEX_URL, PYODIDE_LOCAL_WHEELS, RUNTIME_INPUTS_SIDECAR_SUFFIX
  } = await importWeb('js/config.js');
  const { PYTHON_HELPERS } = await importWeb('js/app/python-helpers.js');
  const { PYODIDE_SNAPSHOT_FILES, installRuntimePackages } = await importWeb('js/workers/pyodide-snapshot.js');
  const indexURL = `${join(web, PYODIDE_INDEX_URL)}/`;
  const { loadPyodide } = await import(pathToFileURL(join(indexURL, 'pyodide.mjs')).href);
  /** @param {string} source */
  const wheelFile = (source) => ({ source, bytes: new Uint8Array(readFileSync(source)) });
  const wheels = {
    localWheels: PYODIDE_LOCAL_WHEELS.map((/** @type {string} */ path) => wheelFile(join(web, path))),
    gbdrawWheel: wheelFile(join(web, GBDRAW_WHEEL_NAME))
  };

  const pyodide = await loadPyodide({ indexURL, _makeSnapshot: true });
  await installRuntimePackages(pyodide, { wheels });
  const key = await buildPyodideSnapshotKey(join(web, `${GBDRAW_WHEEL_NAME}${RUNTIME_INPUTS_SIDECAR_SUFFIX}`));
  const { memory, state, files } = await captureBuilderSnapshot(pyodide, key, PYTHON_HELPERS);
  mkdirSync(outDir, { recursive: true });
  writeFileSync(join(outDir, PYODIDE_SNAPSHOT_FILES.memory), memory);
  writeFileSync(join(outDir, PYODIDE_SNAPSHOT_FILES.state), JSON.stringify(state));
  writeFileSync(join(outDir, PYODIDE_SNAPSHOT_FILES.files), files);
  console.log(`Pyodide snapshot in ${outDir}: ${memory.length} + ${files.length} bytes, `
    + `${state.libs.length} side modules, ${state.unknownHiwire.length} unnamed JS references, `
    + `${((performance.now() - started) / 1000).toFixed(1)} s`);
};

// Run as a command, not when a test imports buildPyodideSnapshotKey.
if (process.argv[1] && pathToFileURL(resolve(process.argv[1])).href === import.meta.url) {
  main().then(
    () => process.exit(0),
    (error) => {
      console.error(error?.stack || error);
      process.exit(1);
    }
  );
}
