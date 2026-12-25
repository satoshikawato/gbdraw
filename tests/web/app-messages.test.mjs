import assert from 'node:assert/strict';
import { readFile, readdir } from 'node:fs/promises';
import { join, relative } from 'node:path';
import { pathToFileURL } from 'node:url';
import { test } from 'node:test';

const repoRoot = process.cwd();
const webJsRoot = join(repoRoot, 'gbdraw', 'web', 'js');

const listModules = async (dir) => (await Promise.all(
  (await readdir(dir, { withFileTypes: true })).map((entry) => {
    const path = join(dir, entry.name);
    if (entry.isDirectory()) return listModules(path);
    return entry.name.endsWith('.js') ? [path] : [];
  })
)).flat();

// A call of the browser's own dialog, or any use of it through `window.` or
// `globalThis.` (`confirmFn = globalThis.confirm` calls it later); method
// calls such as `dialog.confirm(` and names such as `askConfirm(` do not count.
const NATIVE_DIALOG_CALL = /(?<![\w$.])(?:(?:window|globalThis|self)\.(?:alert|confirm)\b|(?:alert|confirm)\s*\()/;

test('the Web app asks and reports in its own dialog and notice, never alert() or confirm()', async () => {
  const offenders = [];
  for (const path of await listModules(webJsRoot)) {
    const lines = (await readFile(path, 'utf8')).split('\n');
    lines.forEach((line, index) => {
      const code = line.replace(/\/\/.*$/, '').replace(/^\s*\*.*$/, '');
      if (NATIVE_DIALOG_CALL.test(code)) offenders.push(`${relative(repoRoot, path)}:${index + 1}: ${line.trim()}`);
    });
  }
  assert.deepEqual(offenders, []);
  // The pattern finds the indirect use that the base code had.
  for (const code of ['alert("x")', 'window.confirm("x")', 'const confirmFn = globalThis.confirm;', 'self.alert']) {
    assert.equal(NATIVE_DIALOG_CALL.test(code), true, code);
  }
  for (const code of ['dialog.confirm(x)', 'askConfirm(x)', 'confirmLargeDownload(x)', 'window.confirmed']) {
    assert.equal(NATIVE_DIALOG_CALL.test(code), false, code);
  }
});

const { createChoicePrompt, createNoticeBanner } = await import(pathToFileURL(join(webJsRoot, 'app', 'app-messages.js')));
const reactive = (value) => value;
const { SOURCE_LOCALE, setUiLocale, t, tn, tx } = await import(pathToFileURL(join(webJsRoot, 'utils', 'i18n.js')));

test('the choice prompt resolves to the chosen action, and a new question cancels the open one', async () => {
  const { prompt, ask, resolve } = createChoicePrompt({ reactive });
  const first = ask({ title: 'Reset all settings?', actions: [{ id: 'reset', label: 'Reset all settings', tone: 'danger' }], cancelLabel: 'Keep settings' });
  assert.equal(prompt.show, true);
  assert.equal(prompt.cancelLabel, 'Keep settings');
  const firstId = prompt.id;
  const second = ask({ title: 'Add this color rule?', actions: [{ id: 'add', label: 'Add rule' }] });
  assert.equal(await first, 'cancel');
  // OV-4503: each question has its own id, which keys the dialog, so the new one mounts as a newly opened dialog.
  assert.notEqual(prompt.id, firstId);
  assert.deepEqual(prompt.actions, [{ tone: 'secondary', id: 'add', label: 'Add rule' }]);
  assert.equal(prompt.cancelLabel, 'Cancel');
  resolve('add');
  assert.equal(await second, 'add');
  assert.equal(prompt.show, false);
});

// OV-3761: a dotted path in a listed item (a Load repair's place in the file) may break after each `.` and `[`, so a
// long path does not widen the dialog past a phone screen; the rest of the item gets no `<wbr>`: it breaks between
// words, and inside a word only when the word is wider than its line (`long-word-wrap`).
test('the choice prompt breaks a listed item only inside the paths the question names', async () => {
  const { prompt, ask, itemParts } = createChoicePrompt({ reactive });
  const path = 'drawings[0].renderRequest.layout.multiRecordPositions[0]';
  const item = `Saved diagram: the settings (${path}) of sample.gb could not be read.`;
  ask({ title: 'Load this file?', items: [item], breakPaths: [path, 'missing.path'], actions: [{ id: 'load', label: 'Load' }] });
  assert.deepEqual(itemParts(prompt.items[0]), [
    'Saved diagram: the settings (drawings[', '0].', 'renderRequest.', 'layout.', 'multiRecordPositions[', '0]) of sample.gb could not be read.'
  ]);
  assert.equal(itemParts(prompt.items[0]).join(''), item);
  ask({ title: 'Other', items: [item], actions: [{ id: 'ok', label: 'OK' }] });
  assert.deepEqual(itemParts(prompt.items[0]), [item]);
  const html = await readFile(join(repoRoot, 'gbdraw', 'web', 'index.html'), 'utf8');
  const body = html.slice(html.indexOf('<choice-dialog v-if="choicePrompt.show"'));
  assert.match(body.slice(0, body.indexOf('</choice-dialog>')),
    /<li v-for="\(item, index\) in choicePrompt\.items" :key="index"><template v-for="\(part, at\) in choicePromptItemParts\(item\)" :key="at"><wbr v-if="at">\{\{ part \}\}<\/template><\/li>/);
  // A name with no `.` or `[` (a file name, a drawing name) breaks anywhere only when it is wider than its line, in
  // the title and in every text under it, through the class long-word-wrap (css/tailwind.input.css);
  // tests/web/ui-language.playwright.spec.js checks this at a phone width.
  assert.match(body, /<h2 id="choice-prompt-title"[^>]* class="[^"]*\blong-word-wrap\b[^"]*">\{\{ choicePrompt\.title \}\}<\/h2>/);
  assert.match(body, /<div id="choice-prompt-description" class="[^"]*\blong-word-wrap\b[^"]*">/);
});

// OV-4501: a Load repair's places are under a closed Details disclosure; every other question has none.
test('the choice prompt shows the Details lines a question gives, and none for the next question', async () => {
  const { prompt, ask, itemParts } = createChoicePrompt({ reactive });
  const path = 'modes.linear.ui.canvasPadding';
  ask({ title: 'Load this file?', items: ['Canvas padding: one line.'], details: [`${path} = "wide"`],
    breakPaths: [path], actions: [{ id: 'load', label: 'Load' }] });
  assert.deepEqual(prompt.details, [`${path} = "wide"`]);
  assert.equal(Object.hasOwn(prompt, 'detailsLabel'), false);
  assert.deepEqual(itemParts(prompt.details[0]), ['modes.', 'linear.', 'ui.', 'canvasPadding = "wide"']);
  ask({ title: 'Other', actions: [{ id: 'ok', label: 'OK' }] });
  assert.deepEqual(prompt.details, []);
  const html = await readFile(join(repoRoot, 'gbdraw', 'web', 'index.html'), 'utf8');
  const body = html.slice(html.indexOf('<choice-dialog v-if="choicePrompt.show"'));
  const dialog = body.slice(0, body.indexOf('</choice-dialog>'));
  // The Details lines are a Load repair's places: the summary says so in one text, written here.
  assert.match(dialog, /<details v-if="choicePrompt\.details\.length"[^>]*>\s*<summary[^>]*>\{\{ t\('Details \(places in the file, for a bug report\)'\) \}\}<\/summary>/);
  assert.match(dialog, /<li v-for="\(item, index\) in choicePrompt\.details" :key="index"><template v-for="\(part, at\) in choicePromptItemParts\(item\)" :key="at"><wbr v-if="at">\{\{ part \}\}<\/template><\/li>/);
});

// OV-3153: options that carry a detail line show as a list above Cancel, and
// focus starts on Cancel there, so that Enter adds nothing; the button row of
// every other question keeps the first-button focus.
test('the choice prompt list of options starts its focus on Cancel; its button row does not', async () => {
  const html = await readFile(join(repoRoot, 'gbdraw', 'web', 'index.html'), 'utf8');
  const prompt = html.slice(html.indexOf('<choice-dialog v-if="choicePrompt.show"'));
  const body = prompt.slice(0, prompt.indexOf('</choice-dialog>'));
  const list = body.slice(body.indexOf('data-choice-prompt-options'), body.indexOf('<div v-else'));
  const row = body.slice(body.indexOf('<div v-else'));
  assert.match(list, /<button[^>]*data-dialog-initial-focus[^>]*resolveChoicePrompt\('cancel'\)/);
  assert.equal((list.match(/data-dialog-initial-focus/g) || []).length, 1);
  assert.doesNotMatch(row, /data-dialog-initial-focus/);
});

test('the notice banner shows warnings as a list and is cleared by dismiss', () => {
  const { notice, show, dismiss } = createNoticeBanner({ reactive });
  show({ text: () => 'Session loaded: a.gbdraw-session.json', items: [() => '', () => 'One warning'] });
  const { text, items, tone, announcement, link } = notice;
  assert.deepEqual({ text, items, tone, announcement, link }, {
    text: 'Session loaded: a.gbdraw-session.json', items: ['One warning'], tone: 'warning',
    announcement: 'Session loaded: a.gbdraw-session.json One warning', link: null
  });
  show({ text: () => 'Session saved: a.gbdraw-session.json.' });
  assert.equal(notice.tone, 'info');
  assert.deepEqual(notice.items, []);
  dismiss();
  assert.equal(notice.text, '');
  assert.equal(notice.announcement, '');
});

// D-06: the handle a notice returns ends that notice and leaves a later one.
test('a notice handle dismisses only the notice it showed', () => {
  const { notice, show } = createNoticeBanner({ reactive });
  const loaded = show({ text: () => 'Loaded 3 rows. Applied to 2 labels.' });
  const later = show({ text: () => 'Label table saved.' });
  loaded.dismiss();
  assert.equal(notice.text, 'Label table saved.');
  later.dismiss();
  assert.equal(notice.text, '');
  assert.equal(notice.announcement, '');
});

// #1383 (PD-OI-108): the tutorial link of a loaded example joins the shown
// notice, is spoken with it, and goes when the notice is replaced or dismissed;
// with no notice shown there is nothing to join.
test('a notice link joins the shown notice and goes with it', () => {
  const { notice, show, dismiss, addLink } = createNoticeBanner({ reactive });
  const link = { text: () => 'This diagram has a step-by-step tutorial.', label: () => 'Open the tutorial', href: 'https://gbdraw.app/gallery/a#Tutorial' };
  addLink(link);
  assert.equal(notice.link, null);
  show({ text: () => 'Session loaded: a.gbdraw-session.json' });
  addLink(link);
  assert.deepEqual(notice.link, { text: 'This diagram has a step-by-step tutorial.', label: 'Open the tutorial', href: link.href });
  assert.equal(notice.announcement, 'Session loaded: a.gbdraw-session.json This diagram has a step-by-step tutorial.');
  show({ text: () => 'Session saved: a.gbdraw-session.json.' });
  assert.equal(notice.link, null);
  show({ text: () => 'Session loaded: a.gbdraw-session.json' });
  addLink(link);
  dismiss();
  assert.equal(notice.link, null);
});

// A live region speaks only a change of its text, so a notice that repeats
// the shown one changes the announced text and keeps the visible one.
test('a repeated notice is announced again', () => {
  const { notice, show } = createNoticeBanner({ reactive });
  const spoken = [];
  for (let count = 0; count < 3; count += 1) {
    show({ text: () => 'Label table saved.' });
    spoken.push(notice.announcement);
  }
  assert.equal(notice.text, 'Label table saved.');
  assert.deepEqual(spoken.map((entry) => entry.trim()), Array(3).fill('Label table saved.'));
  assert.notEqual(spoken[0], spoken[1]);
  assert.notEqual(spoken[1], spoken[2]);
});

// OV-2796: a notice keeps how to word its text, its warnings and its link, and
// words them where it shows, so a UI language change rewords a shown notice.
// The status region spoke the notice when it was shown, and does not again.
test('a shown notice rewords its text, items and link after a UI language change', async () => {
  const { notice, show, addLink } = createNoticeBanner({ reactive });
  show({
    text: () => t('Session loaded: {file}.', { file: 'a.gbdraw' }),
    items: [() => tn(2, 'Loaded {count} row.', 'Loaded {count} rows.')]
  });
  addLink({
    text: () => t('This diagram has a step-by-step tutorial.'),
    label: () => tx('English-only Gallery tutorial', 'Open the tutorial'),
    href: 'https://gbdraw.app/gallery/a#Tutorial'
  });
  const spoken = notice.announcement;
  assert.equal(spoken, 'Session loaded: a.gbdraw. Loaded 2 rows. This diagram has a step-by-step tutorial.');
  await setUiLocale('ja', async () => ({ default: {
    'Session loaded: {file}.': '読み込み：{file}',
    'Loaded {count} rows.': '{count} 行',
    'This diagram has a step-by-step tutorial.': 'チュートリアルがあります。',
    'English-only Gallery tutorial\u0004Open the tutorial': '開く'
  } }));
  try {
    assert.equal(notice.text, '読み込み：a.gbdraw');
    assert.deepEqual(notice.items, ['2 行']);
    assert.deepEqual(notice.link, { text: 'チュートリアルがあります。', label: '開く', href: 'https://gbdraw.app/gallery/a#Tutorial' });
    assert.equal(notice.tone, 'warning');
    assert.equal(notice.announcement, spoken);
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
  assert.equal(notice.text, 'Session loaded: a.gbdraw.');
});

test('the choice prompt asks for text with a field: OK resolves to the text, Cancel and a later question to null', async () => {
  const { prompt, ask, askText, submitField, resolve } = createChoicePrompt({ reactive });
  const renamed = askText({ title: 'Rename Session', label: 'Session title', value: 'HmmtDNA', actionLabel: 'Rename' });
  assert.equal(prompt.show, true);
  assert.equal(prompt.title, 'Rename Session');
  assert.deepEqual(prompt.field, { label: 'Session title', value: 'HmmtDNA' });
  assert.deepEqual(prompt.actions, [{ tone: 'primary', id: 'ok', label: 'Rename' }]);
  prompt.field.value = 'Renamed';
  // Enter that ends an IME composition does not answer; a plain Enter chooses the action.
  let prevented = 0;
  const key = (extra) => ({ key: 'Enter', keyCode: 13, isComposing: false, preventDefault: () => { prevented += 1; }, ...extra });
  submitField(key({ isComposing: true }));
  submitField(key({ keyCode: 229 }));
  assert.equal(prompt.show, true);
  submitField(key());
  assert.equal(prevented, 1);
  assert.equal(await renamed, 'Renamed');

  const canceled = askText({ title: 'Save Session', label: 'Session title', actionLabel: 'Save' });
  assert.equal(prompt.field.value, '');
  resolve('cancel');
  assert.equal(await canceled, null);

  const replaced = askText({ title: 'Save Session', label: 'Session title', actionLabel: 'Save' });
  const confirm = ask({ title: 'Reset all settings?', actions: [{ id: 'reset', label: 'Reset all settings' }] });
  assert.equal(await replaced, null);
  // A choice question shows no field.
  assert.equal(prompt.field, null);
  submitField(key());
  assert.equal(prompt.show, true);
  resolve('reset');
  assert.equal(await confirm, 'reset');
});
