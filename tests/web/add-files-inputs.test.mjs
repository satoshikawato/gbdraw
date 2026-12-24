// What an Add files zone reads, for both modes (Owner F3=B, 2026-12-24): the
// one table of the file names each slot reads (`SLOT_FILE_NAMES` in
// services/input-types.js), which also tells a GFF3 file from its FASTA in one
// pick; the slots and file kinds of an input type; the slot a Session file
// fills (`sessionSlotOf`, services/drawing/inputs.js); and the items of one
// drop as the browser hands them over (`droppedItems`, services/dropped-files.js)
// with what a dropped folder adds or skips (`filesOfDrop`). The walker's order
// and filter rules are in tests/web/dropped-files.test.mjs.
import assert from 'node:assert/strict';
import test from 'node:test';

const {
  SLOT_FILE_NAMES, inputTypeFileNames, inputTypeSlots, matchesFileNames, pickedFileCards
} = await import('../../gbdraw/web/js/services/input-types.js');
const { slotFileKind, sessionSlotOf, slotFileKinds } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
const { droppedItems, filesOfDrop } = await import('../../gbdraw/web/js/services/dropped-files.js');

const file = (name) => new File([`content of ${name}`], name, { type: 'text/plain' });
const fileEntry = (name, readable = true) => ({
  isFile: true,
  isDirectory: false,
  name,
  file: (resolve, reject) => (readable ? resolve(file(name)) : reject(new Error('NotReadableError')))
});
const folderEntry = (name, children, readable = true) => ({
  isFile: false,
  isDirectory: true,
  name,
  createReader: () => {
    let done = false;
    return {
      readEntries: (resolve, reject) => {
        if (!readable) return reject(new Error('NotFoundError'));
        const batch = done ? [] : children;
        done = true;
        return resolve(batch);
      }
    };
  }
});

test('each input type reads its slots, and its zone the file names of those slots, from one table', () => {
  assert.deepEqual(inputTypeSlots('gb'), ['gb']);
  assert.deepEqual(inputTypeSlots('gff'), ['gff', 'fasta']);
  assert.deepEqual(inputTypeSlots('fasta'), ['fasta']);
  assert.deepEqual(inputTypeSlots('anything else'), ['gb']);
  assert.deepEqual(inputTypeFileNames('gff'), [...SLOT_FILE_NAMES.gff, ...SLOT_FILE_NAMES.fasta]);
  assert.deepEqual(inputTypeFileNames('fasta'), SLOT_FILE_NAMES.fasta);
  // A protein FASTA is no genome FASTA (D-08).
  assert.ok(!inputTypeFileNames('gff').includes('.faa'));
  assert.ok(Object.isFrozen(SLOT_FILE_NAMES) && Object.values(SLOT_FILE_NAMES).every(Object.isFrozen));
  // The Session files a zone offers are of the kinds its slots bind.
  assert.deepEqual(slotFileKinds(inputTypeSlots('gff')), [slotFileKind('gff'), slotFileKind('fasta')]);
});

test('a file name matches by its end, also before .gz, in any letter case', () => {
  assert.ok(matchesFileNames('NC_000913.GBK', SLOT_FILE_NAMES.gb));
  assert.ok(matchesFileNames('genome.gbff.gz', SLOT_FILE_NAMES.gb));
  assert.ok(matchesFileNames('A.GFF3.GZ', SLOT_FILE_NAMES.gff));
  assert.ok(!matchesFileNames('genome.gbk.txt', SLOT_FILE_NAMES.gb));
  assert.ok(!matchesFileNames('proteins.faa', SLOT_FILE_NAMES.fasta));
  assert.ok(!matchesFileNames('archive.gz', SLOT_FILE_NAMES.gb));
});

test('one pick tells a GFF3 file from its FASTA by the table, with .gz and any letter case', () => {
  const cards = pickedFileCards('gff', [file('Chr1.FNA'), file('CHR1.GFF3.gz'), file('chr2.Gff')]);
  assert.deepEqual(cards.map((slots) => Object.fromEntries(Object.entries(slots).map(([slot, entry]) => [slot, entry.name]))),
    [{ fasta: 'Chr1.FNA', gff: 'CHR1.GFF3.gz' }, { gff: 'chr2.Gff' }]);
});

test('a file from disk fills no Session slot', () => {
  const bindings = { inputFiles: { fileOf: () => null }, drawingList: () => [] };
  assert.equal(sessionSlotOf(bindings, inputTypeSlots('gff'))(file('a.gff3')), null);
});

test('a drop\'s items are the entries the browser gives, else its Files, and say whether a folder is among them', () => {
  const folder = folderEntry('strains', []);
  const scripted = file('scripted.gb');
  // A loose file is its File, read as a pick reads it, also where its entry could not be read (D-22); its entry only
  // where the browser gives no File.
  const loose = file('loose.gb');
  const entryOnly = fileEntry('entry-only.gb');
  const dropped = droppedItems({
    items: [
      { kind: 'file', webkitGetAsEntry: () => folder, getAsFile: () => null },
      { kind: 'file', webkitGetAsEntry: () => null, getAsFile: () => scripted },
      { kind: 'string', webkitGetAsEntry: () => null, getAsFile: () => null },
      { kind: 'file', getAsFile: () => file('no-entry-api.gb') },
      { kind: 'file', webkitGetAsEntry: () => fileEntry('loose.gb', false), getAsFile: () => loose },
      { kind: 'file', webkitGetAsEntry: () => entryOnly, getAsFile: () => null }
    ],
    files: []
  });
  assert.equal(dropped.items.length, 5);
  assert.equal(dropped.items[0], folder);
  assert.equal(dropped.items[1], scripted);
  assert.equal(dropped.items[2].name, 'no-entry-api.gb');
  assert.equal(dropped.items[3], loose);
  assert.equal(dropped.items[4], entryOnly);
  assert.equal(dropped.holdsFolder, true);
  const plain = [file('a.gb'), file('b.gb')];
  for (const transfer of [{ items: [], files: plain }, { items: null, files: plain }]) {
    const loose = droppedItems(transfer);
    assert.deepEqual(loose.items, plain);
    assert.equal(loose.holdsFolder, false);
  }
  assert.deepEqual(droppedItems({}), { items: [], holdsFolder: false });
});

test('a dropped folder with none of the kind is counted empty; unread folders and files are counted apart', async () => {
  const genbank = (name) => matchesFileNames(name, SLOT_FILE_NAMES.gb);
  const result = await filesOfDrop([
    folderEntry('dotfiles', [fileEntry('.DS_Store')]),
    folderEntry('other-kind', [fileEntry('notes.txt')]),
    folderEntry('gone', [fileEntry('a.gb')], false),
    folderEntry('one-left', [fileEntry('broken.gb', false), fileEntry('fine.gb')]),
    folderEntry('all-broken', [fileEntry('broken2.gb', false)]),
    fileEntry('loose-broken.gb', false),
    fileEntry('loose.txt')
  ], genbank);
  assert.deepEqual(result.files.map((entry) => entry.name), ['fine.gb', 'loose.txt']);
  // Skipped: notes.txt, a file of another kind; not .DS_Store (D-04).
  assert.equal(result.skipped, 1);
  // Not read: broken.gb and broken2.gb in their folders, and the loose entry the browser gave no File for (D-22).
  assert.equal(result.unreadFiles, 3);
  // Empty: the folders that hold none of the zone's files; all-broken holds one, which could not be read.
  assert.equal(result.emptyFolders, 2);
  assert.equal(result.unreadFolders, 1);
});
