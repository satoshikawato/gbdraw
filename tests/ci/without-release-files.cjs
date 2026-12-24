// Preloaded (`node --require`) into `playwright test --list`: every file that
// tools/test_data.py keeps in a GitHub Release, and each folder that holds only
// such files, reads as absent, as in the CI impact job's checkout, which lists
// the specs without fetching them. A spec that reads one at module load then
// fails here too, on a machine where the fetch has placed it; specs read them
// when a test runs, after the global setup.
const fs = require('node:fs');
const { syncBuiltinESMExports } = require('node:module');
const { spawnSync } = require('node:child_process');
const { resolve, sep } = require('node:path');
const { fileURLToPath } = require('node:url');

const REPOSITORY_ROOT = resolve(__dirname, '..', '..');
const listed = spawnSync('python3', ['-I', 'tools/test_data.py', 'paths'], { cwd: REPOSITORY_ROOT, encoding: 'utf8' });
const paths = listed.status === 0 ? listed.stdout.split('\n').filter(Boolean) : [];
if (paths.length === 0) {
  const cause = listed.error ? listed.error.message : listed.stderr;
  throw new Error(`python3 -I tools/test_data.py paths listed nothing (status ${listed.status}): ${cause}`);
}
// `paths` ends a folder's line with "/".
const files = new Set(paths.filter((path) => !path.endsWith('/')).map((path) => resolve(REPOSITORY_ROOT, path)));
const folders = paths.filter((path) => path.endsWith('/')).map((path) => resolve(REPOSITORY_ROOT, path));

const isHidden = (file) => {
  if (typeof file !== 'string' && !(file instanceof URL)) return false;
  const path = resolve(file instanceof URL ? fileURLToPath(file) : file);
  return files.has(path) || folders.some((folder) => path === folder || path.startsWith(folder + sep));
};
const absent = (file) => Object.assign(
  new Error(`ENOENT: no such file or directory: '${file}' (kept in a Release; the listing runs without it)`),
  { code: 'ENOENT', errno: -2, path: String(file) }
);
// A call on a hidden path throws ENOENT from its caller's line, or returns what `whenHidden`
// makes of that error.
const guard = (original, whenHidden = (error) => { throw error; }) => {
  const guarded = (file, ...rest) => {
    if (!isHidden(file)) return original(file, ...rest);
    const error = absent(file);
    Error.captureStackTrace(error, guarded);
    return whenHidden(error);
  };
  return guarded;
};

for (const name of [
  'readFileSync', 'openSync', 'statSync', 'lstatSync', 'accessSync', 'readdirSync', 'opendirSync', 'createReadStream'
]) {
  fs[name] = guard(fs[name]);
}
fs.existsSync = guard(fs.existsSync, () => false);
for (const name of ['readFile', 'open', 'stat', 'lstat', 'access', 'readdir', 'opendir']) {
  fs.promises[name] = guard(fs.promises[name], (error) => Promise.reject(error));
}
syncBuiltinESMExports();
