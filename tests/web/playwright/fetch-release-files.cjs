// @ts-check
// Playwright's globalSetup for every configuration: put the files that
// tests/test_data.json and the Gallery manifest keep in GitHub Releases at
// their paths (`python3 tools/test_data.py fetch --require`) before any spec
// reads them. A checkout gains new Release files after a rebase or a Gallery
// regeneration, and plain `npx playwright test` has no other step that places
// them. In CI a missing file fails the run at once with the paths the fetch
// printed; locally the run goes on with a warning, so a spec that does not
// read those files still runs offline.
const { spawnSync } = require('node:child_process');
const { resolve } = require('node:path');

const REPOSITORY_ROOT = resolve(__dirname, '..', '..', '..');
const FETCH_ARGS = Object.freeze(['tools/test_data.py', 'fetch', '--require']);

/**
 * @typedef {object} FetchRunResult
 * @property {number | null} status The exit status; null when the command did not run.
 * @property {Error} [error] Why the command did not run.
 */

/**
 * @typedef {object} FetchReleaseFilesOptions
 * @property {NodeJS.ProcessEnv} [env] Read for `CI`, as the Playwright configurations read it.
 * @property {(command: string, args: readonly string[], options: { cwd: string, stdio: 'inherit' }) => FetchRunResult} [run]
 * @property {(message: string) => void} [warn]
 */

/**
 * Fetch the Release files; throw in CI when the fetch fails, warn otherwise.
 * @param {FetchReleaseFilesOptions} [options]
 */
function fetchReleaseFiles({ env = process.env, run = spawnSync, warn = console.warn } = {}) {
  const result = run('python3', FETCH_ARGS, { cwd: REPOSITORY_ROOT, stdio: 'inherit' });
  if (result.status === 0) return;
  const outcome = result.error ? `could not run (${result.error.message})` : `exited with status ${result.status}`;
  const message = `python3 ${FETCH_ARGS.join(' ')} ${outcome}; the files it lists above are not in place.`;
  if (env.CI) throw new Error(message);
  warn(`${message} Specs that read them fail; run the command with network access.`);
}

module.exports = () => fetchReleaseFiles();
module.exports.fetchReleaseFiles = fetchReleaseFiles;
