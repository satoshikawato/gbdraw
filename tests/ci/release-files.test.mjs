import assert from 'node:assert/strict';
import { readdirSync, readFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import { dirname, resolve } from 'node:path';
import test from 'node:test';
import { fileURLToPath } from 'node:url';
import { classifyPath } from '../../tools/ci-impact-policy.mjs';

// Files kept in GitHub Releases (tools/test_data.py): the Playwright setup that places them
// before any spec reads them, and the workflow that prunes the Gallery Release.
const REPOSITORY_ROOT = resolve(dirname(fileURLToPath(import.meta.url)), '../..');
const require = createRequire(import.meta.url);
const SETUP = resolve(REPOSITORY_ROOT, 'tests/web/playwright/fetch-release-files.cjs');
const FETCH = ['tools/test_data.py', 'fetch', '--require'];

test('every Playwright configuration fetches the files kept in Releases through one global setup', () => {
  const configs = [
    'playwright.config.js',
    ...readdirSync(resolve(REPOSITORY_ROOT, 'tests/web/playwright'))
      .filter((name) => name.endsWith('.config.js')).sort().map((name) => `tests/web/playwright/${name}`),
    'tools/audit/playwright.audit.config.cjs'
  ];
  assert.ok(configs.length >= 8, configs.join(' '));
  for (const config of configs) {
    assert.equal(require(resolve(REPOSITORY_ROOT, config)).globalSetup, SETUP, config);
  }
});

test('the global setup fails a CI run when the fetch fails and only warns locally', async () => {
  const setup = require(SETUP);
  const { fetchReleaseFiles } = setup;
  assert.equal(typeof setup, 'function');
  const calls = [];
  const exit = (status, error) => (command, args, options) => {
    calls.push({ command, args: [...args], cwd: options.cwd });
    return error ? { status: null, error } : { status };
  };
  const warnings = [];
  const warn = (message) => warnings.push(message);

  fetchReleaseFiles({ env: { CI: 'true' }, run: exit(0), warn });
  fetchReleaseFiles({ env: {}, run: exit(0), warn });
  assert.deepEqual(calls, [
    { command: 'python3', args: FETCH, cwd: REPOSITORY_ROOT },
    { command: 'python3', args: FETCH, cwd: REPOSITORY_ROOT }
  ]);
  assert.deepEqual(warnings, []);

  assert.throws(() => fetchReleaseFiles({ env: { CI: 'true' }, run: exit(1), warn }),
    /python3 tools\/test_data\.py fetch --require exited with status 1/);
  assert.throws(() => fetchReleaseFiles({ env: { CI: '1' }, run: exit(null, new Error('spawn python3 ENOENT')), warn }),
    /could not run \(spawn python3 ENOENT\)/);
  assert.deepEqual(warnings, []);

  fetchReleaseFiles({ env: {}, run: exit(1), warn });
  fetchReleaseFiles({ env: {}, run: exit(null, new Error('spawn python3 ENOENT')), warn });
  assert.equal(warnings.length, 2);
  assert.match(warnings[0], /exited with status 1/);
  assert.match(warnings[1], /could not run/);
});

test('the gallery-assets workflow prunes the Gallery Release from a clone of every branch and tag', () => {
  const workflow = readFileSync(resolve(REPOSITORY_ROOT, '.github/workflows/gallery-assets.yml'), 'utf8');
  assert.equal(classifyPath('.github/workflows/gallery-assets.yml').impact, 'ci-only');
  // Every dev push, daily (the schedule runs once the file reaches the default branch), and by hand.
  assert.match(workflow, /\non:\n {2}push:\n {4}branches: \["dev"\]\n {2}schedule:\n {4}- cron: "[0-9*/ ,-]+"\n {2}workflow_dispatch:\n\n/);
  // Deleting Release assets needs contents: write and nothing else.
  assert.match(workflow, /\npermissions:\n {2}contents: write\n\n/);
  assert.equal((workflow.match(/permissions:/g) || []).length, 1);
  // A prune never stops halfway: a newer run waits for the running one.
  assert.match(workflow, /\nconcurrency:\n {2}group: gallery-assets\n {2}cancel-in-progress: false\n/);
  // The Gallery manifests of every branch head and tag, with blobs fetched only when read.
  assert.match(workflow, /uses: actions\/checkout@[0-9a-f]{40} # v\d+\.\d+\.\d+\n {8}with:\n {10}fetch-depth: 0\n {10}filter: blob:none\n {10}persist-credentials: false\n/);
  assert.match(workflow, /\n {8}env:\n {10}GH_TOKEN: \$\{\{ github\.token \}\}\n {8}run: python tools\/test_data\.py prune --apply\n/);
  assert.match(workflow, /\n {4}runs-on: ubuntu-\d+\.\d+\n {4}timeout-minutes: \d+\n/);
});
