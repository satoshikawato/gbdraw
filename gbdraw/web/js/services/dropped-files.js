// @ts-check
// The files of one drop on an Add files zone (Owner F3=B, 2026-12-24): the
// drop's items read while its handler runs, and the files they hold. A loose
// dropped file is added whatever its name (a wrong kind is its card's read
// error). A dropped folder adds its own files of the zone's kind, top level
// only, in natural name order as a file manager shows them; its subfolders and
// its files of another kind are skipped and counted for the zone's one notice
// line, and names starting with `.` (`.DS_Store`) are skipped silently; a
// folder file that cannot be read is counted apart (D-22). The items keep the
// drop's order, a folder's files at the folder's place. Vue-free; the uploader
// in components.js calls it.

/**
 * One item of a drop: a dropped folder's entry (`DataTransferItem.webkitGetAsEntry()`), a dropped file's File, or
 * the entry of a dropped file where the browser gives no File.
 * @typedef {FileSystemEntry | File} DroppedItem
 */
/**
 * What a drop adds.
 * @typedef {object} DroppedFiles
 * @property {File[]} files The files to add, in drop order.
 * @property {number} skipped The subfolders and files of another kind in the dropped folders; not the names starting
 *   with `.`.
 * @property {number} unreadFiles The files of the zone's kind in the dropped folders, and the dropped files given only
 *   by their entry, that could not be read (D-22).
 * @property {number} emptyFolders The dropped folders that were read and hold none of the zone's files.
 * @property {number} unreadFolders The dropped folders whose list could not be read; they add no file.
 */
/**
 * The part of a drop's `DataTransfer` the walker reads.
 * @typedef {{ readonly items?: ArrayLike<DataTransferItem> | null, readonly files?: ArrayLike<File> | null }} DropTransfer
 */

// The order a file manager shows a folder in: numbers by value (`file2` before `file10`), letter case and accents
// only break ties. A fixed locale, so one folder adds in one order whatever the UI language.
const NAME_ORDER = new Intl.Collator('en', { numeric: true, sensitivity: 'base' });
/** @param {string} a @param {string} b Natural name order, ties by code point. */
const compareNames = (a, b) => NAME_ORDER.compare(a, b) || (a < b ? -1 : a > b ? 1 : 0);

/** @param {DroppedItem} item @returns {item is FileSystemDirectoryEntry} */
const isFolderEntry = (item) => !(item instanceof File) && item.isDirectory;

/**
 * The items of one drop, read while its handler runs (the browser empties the
 * list after it returns): each dropped folder's entry, and each dropped file's
 * File, as a pick gives it, so a file that cannot be read shows as its File's
 * read error (D-22); a file's entry only where the browser gives no File; the
 * drop's `files` where it lists no items. `holdsFolder` says whether a folder
 * is among them; without one the drop's `files` are its files, as read so far.
 * @param {DropTransfer} transfer
 * @returns {{ items: DroppedItem[], holdsFolder: boolean }}
 */
export const droppedItems = (transfer) => {
  /** @type {DroppedItem[]} */
  const items = [];
  if (transfer.items && transfer.items.length > 0) {
    for (const item of Array.from(transfer.items)) {
      if (item.kind !== 'file') continue;
      const entry = typeof item.webkitGetAsEntry === 'function' ? item.webkitGetAsEntry() : null;
      const dropped = entry?.isDirectory ? entry : (item.getAsFile() ?? entry);
      if (dropped) items.push(dropped);
    }
  } else items.push(...Array.from(transfer.files ?? []));
  return { items, holdsFolder: items.some(isFolderEntry) };
};

/** @param {FileSystemFileEntry} entry @returns {Promise<File | null>} its File, or null when it cannot be read */
const fileOfEntry = (entry) => new Promise((resolve) => { entry.file(resolve, () => resolve(null)); });

/**
 * Every entry of a folder's top level: `readEntries` hands them over in
 * batches (100 in Chromium) until an empty one.
 * @param {FileSystemDirectoryEntry} folder
 * @returns {Promise<FileSystemEntry[]>}
 */
const folderEntries = async (folder) => {
  const reader = folder.createReader();
  /** @type {FileSystemEntry[]} */
  const entries = [];
  for (;;) {
    /** @type {FileSystemEntry[]} */
    const batch = await new Promise((resolve, reject) => { reader.readEntries(resolve, reject); });
    if (batch.length === 0) return entries;
    entries.push(...batch);
  }
};

/**
 * The files a drop adds, with what it skipped (`DroppedFiles`).
 * @param {readonly DroppedItem[]} dropped The drop's items in drop order (`droppedItems`).
 * @param {(name: string) => boolean} accepts Whether a file of a dropped folder is of the zone's kind
 *   (`matchesFileNames` over `inputTypeFileNames` in services/input-types.js).
 * @returns {Promise<DroppedFiles>}
 */
export const filesOfDrop = async (dropped, accepts) => {
  /** @type {DroppedFiles} */
  const result = { files: [], skipped: 0, unreadFiles: 0, emptyFolders: 0, unreadFolders: 0 };
  for (const item of dropped) {
    if (item instanceof File) {
      result.files.push(item);
    } else if (isFolderEntry(item)) {
      /** @type {FileSystemEntry[]} */
      let entries;
      try {
        entries = await folderEntries(item);
      } catch {
        result.unreadFolders += 1;
        continue;
      }
      const shown = entries.filter((entry) => !entry.name.startsWith('.'));
      const kept = shown.filter((entry) => entry.isFile && accepts(entry.name))
        .sort((a, b) => compareNames(a.name, b.name));
      result.skipped += shown.length - kept.length;
      if (kept.length === 0) result.emptyFolders += 1;
      const files = await Promise.all(kept.map((entry) => fileOfEntry(/** @type {FileSystemFileEntry} */ (entry))));
      const read = files.filter((file) => file !== null);
      result.unreadFiles += files.length - read.length;
      result.files.push(...read);
    } else {
      const file = await fileOfEntry(/** @type {FileSystemFileEntry} */ (item));
      if (file) result.files.push(file);
      else result.unreadFiles += 1;
    }
  }
  return result;
};
