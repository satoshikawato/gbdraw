// Blank Linear Files the way a user makes them: one Add files pick of `count`
// GenBank files (one `Add File` History step; when the list is only the blank
// File 1, the new Files take its place), then "Empty this slot" on each new
// File, through the File removal dialog's own writer
// (`applyLinearSourceRemoval('clear', uid)`). A spec that needs an empty File
// card besides the start state's File 1 uses it.
const addBlankLinearFiles = (page, count) => page.evaluate(async (count) => {
  const app = window.__GBDRAW_APP__;
  const before = new Set(app.linearSourceGroups.map((source) => source.uid));
  const record = (id) => `LOCUS       ${id} 40 bp DNA\nACCESSION   ${id}\nORIGIN\n        1 ${'a'.repeat(40)}\n//\n`;
  await app.addLinearSourceFiles(Array.from({ length: count }, (_, index) => new File(
    [record(`BLANK${index + 1}`)], `blank-${index + 1}.gbk`, { type: 'text/plain', lastModified: 1 }
  )));
  await app.refreshLinearRecordSelectors();
  const added = app.linearSourceGroups.filter((source) => !before.has(source.uid)).map((source) => source.uid);
  if (added.length !== count) throw new Error(`expected ${count} new Linear Files, got ${added.length}`);
  for (const uid of added) {
    if (await app.applyLinearSourceRemoval('clear', uid) === false) throw new Error(`Empty this slot refused File ${uid}`);
  }
}, count);

// The Linear Add files zone's file input (below the Linear File list): one
// `setInputFiles([...])` on it is one pick of those files, one `Add File` History step.
const linearFileAdd = (page) => page.locator('[data-linear-file-add] input[type=file]');

module.exports = { addBlankLinearFiles, linearFileAdd };
