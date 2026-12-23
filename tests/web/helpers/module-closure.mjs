// Tests that run Web modules from a temporary copy of `gbdraw/web/js` list the
// modules they copy. This helper copies the rest of an entry's static import
// closure, so a new import of a copied module does not break those tests.
import { access, mkdir, readFile, writeFile } from 'node:fs/promises';
import { dirname, join, posix } from 'node:path';

const WEB_JS = join(process.cwd(), 'gbdraw', 'web', 'js');
const STATIC_IMPORT = /^(?:import|export)\s[^;]*?from\s*['"](\.[^'"]+)['"]|^import\s*['"](\.[^'"]+)['"]/gm;

const exists = (path) => access(path).then(() => true, () => false);

/**
 * Copy into `tempRoot` (laid out as `gbdraw/web/js`) each module that `entries`
 * import statically and the test has not written; files already there, such as
 * the test's stubs, stay and are not followed.
 * @param {string} tempRoot
 * @param {string[]} entries paths relative to `gbdraw/web/js`
 */
export async function copyImportClosure(tempRoot, entries) {
  const seen = new Set();
  const pending = [...entries];
  while (pending.length) {
    const path = /** @type {string} */ (pending.shift());
    if (seen.has(path)) continue;
    seen.add(path);
    const target = join(tempRoot, path);
    const isEntry = entries.includes(path);
    if (!isEntry && await exists(target)) continue;
    const source = await readFile(join(WEB_JS, path), 'utf8');
    if (!isEntry || !await exists(target)) {
      await mkdir(dirname(target), { recursive: true });
      await writeFile(target, source, 'utf8');
    }
    for (const match of source.matchAll(STATIC_IMPORT)) {
      pending.push(posix.normalize(posix.join(posix.dirname(path), match[1] || match[2])));
    }
  }
}
