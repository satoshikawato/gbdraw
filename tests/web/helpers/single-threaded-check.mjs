// A check that an object is no longer held runs in a Node process of its own
// whose engine runs no background task (`--single-threaded`, with
// `--expose-gc`). In a default process the optimizing compiler compiles on
// background threads, and a compile job keeps handles to the objects it
// compiles against until the job finishes there, so whether a collection frees
// an object then depends on how busy the CPU is. In a single-threaded process
// the compiler and the collector run on the main thread and finish before the
// turn ends: after one turn of the event loop and one full collection, only a
// live JavaScript reference holds an object.
import { spawnSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';

const CHECK_VARIABLE = 'GBDRAW_SINGLE_THREADED_CHECK';

/**
 * Whether this process is the single-threaded process that runs check `name`.
 * @param {string} name
 */
export const isSingleThreadedCheck = (name) => process.env[CHECK_VARIABLE] === name;

/**
 * Runs test file `fileUrl` again in a single-threaded process that runs check
 * `name` (`isSingleThreadedCheck(name)` is true there), with the Node
 * arguments `args` before the file, and returns its exit status and output.
 * @param {string} fileUrl `import.meta.url` of the test file.
 * @param {string} name
 * @param {string[]} [args]
 * @returns {{ status: number | null, output: string }}
 */
export const runSingleThreadedCheck = (fileUrl, name, args = []) => {
  // Not a file of the parent's `node --test` run: the process reports its own result.
  const { NODE_TEST_CONTEXT: _parentRun, ...env } = process.env;
  const child = spawnSync(process.execPath, ['--single-threaded', '--expose-gc', ...args, fileURLToPath(fileUrl)], {
    cwd: process.cwd(),
    encoding: 'utf8',
    env: { ...env, [CHECK_VARIABLE]: name }
  });
  return { status: child.status, output: `${child.stdout}${child.stderr}${child.error ? String(child.error) : ''}` };
};
