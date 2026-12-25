// The files of one drop on an Add files zone (services/dropped-files.js, Owner
// F3=B, 2026-12-24): a dropped folder adds its own files of the chosen input
// type, top level only, in natural name order as a file manager shows them
// (ties by code point); its subfolders and its files of another kind are
// skipped and counted for the zone's one notice line; dotfiles are skipped
// silently. A loose dropped file keeps today's rule: it is added whatever its
// name, and a wrong kind fails its own card. The drop keeps its items' order,
// a folder's files at the folder's place. The browser hands the walker
// FileSystemEntry objects (`webkitGetAsEntry()`), or a plain File where it has
// none; the fakes below stand in for both.
// tests/web/linear-add-files.playwright.spec.js drops a fake folder on the
// zone in the browser.
import assert from 'node:assert/strict';
import test from 'node:test';

const { filesOfDrop } = await import('../../gbdraw/web/js/services/dropped-files.js');

const genbankName = (name) => /\.(gb|gbk|gbff|genbank|ddbj|embl|emb)(\.gz)?$/i.test(name);

/** A FileSystemFileEntry whose `file()` hands over a File of its name. */
const fileEntry = (name) => ({
  isFile: true,
  isDirectory: false,
  name,
  file: (resolve) => resolve(new File([`content of ${name}`], name, { type: 'text/plain' }))
});

/**
 * A FileSystemDirectoryEntry whose reader hands its children over in the
 * batches given, then an empty batch, as Chromium does past 100 entries.
 * `reads` counts the calls; `opened` says whether a reader was made at all.
 */
const folderEntry = (name, batches) => {
  const folder = {
    isFile: false,
    isDirectory: true,
    name,
    reads: 0,
    opened: false,
    createReader() {
      folder.opened = true;
      let next = 0;
      return {
        readEntries(resolve) {
          folder.reads += 1;
          const batch = next < batches.length ? batches[next] : [];
          next += 1;
          setTimeout(() => resolve(batch), 0);
        }
      };
    }
  };
  return folder;
};

const names = (result) => result.files.map((file) => file.name);

test('a dropped folder adds its files of the kind in natural name order, read in every batch', async () => {
  const folder = folderEntry('strains', [
    [fileEntry('strain10.gbk'), fileEntry('Strain2.gbk')],
    [fileEntry('strain1.gbk'), fileEntry('strain2.gbk')]
  ]);
  const result = await filesOfDrop([folder], genbankName);
  // Natural order (2 before 10), case only breaks a tie, by code point.
  assert.deepEqual(names(result), ['strain1.gbk', 'Strain2.gbk', 'strain2.gbk', 'strain10.gbk']);
  assert.equal(result.skipped, 0);
  // readEntries repeats until it hands over an empty batch.
  assert.equal(folder.reads, 3);
  assert.ok(result.files.every((file) => file instanceof File));
});

test('subfolders and files of another kind are skipped and counted; dotfiles are skipped silently', async () => {
  const inner = folderEntry('more', [[fileEntry('inner.gbk')]]);
  const folder = folderEntry('mixed', [[
    fileEntry('b.gbk'), fileEntry('.DS_Store'), fileEntry('notes.txt'), inner,
    fileEntry('reads.fasta'), fileEntry('a.gbff.gz'), fileEntry('._a.gbk')
  ]]);
  const result = await filesOfDrop([folder], genbankName);
  assert.deepEqual(names(result), ['a.gbff.gz', 'b.gbk']);
  // notes.txt, reads.fasta and the subfolder; not .DS_Store or ._a.gbk.
  assert.equal(result.skipped, 3);
  // Top level only: the subfolder is never opened.
  assert.equal(inner.opened, false);
});

test('a mixed drop keeps the items in drop order, a folder\'s files at its place; loose files are not filtered', async () => {
  const folder = folderEntry('pair', [[fileEntry('y.gbk'), fileEntry('x.gbk')]]);
  const plain = new File(['plain'], 'plain.gb', { type: 'text/plain' });
  const result = await filesOfDrop([fileEntry('z-first.fasta'), folder, plain, fileEntry('last.gbk')], genbankName);
  assert.deepEqual(names(result), ['z-first.fasta', 'x.gbk', 'y.gbk', 'plain.gb', 'last.gbk']);
  assert.equal(result.files[3], plain);
  assert.equal(result.skipped, 0);
});

test('a folder with nothing of the kind adds no file and counts what it skipped', async () => {
  const folder = folderEntry('empty-ish', [[fileEntry('readme.md'), fileEntry('.hidden'), folderEntry('sub', [])]]);
  const result = await filesOfDrop([folder], genbankName);
  assert.deepEqual(result.files, []);
  assert.equal(result.skipped, 2);
});
