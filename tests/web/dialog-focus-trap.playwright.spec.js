// OV-4502: Tab and Shift+Tab stay inside a modal dialog and stop at every
// control it draws, not only at its buttons. A text question (Rename Session)
// let Shift+Tab from its field leave the dialog for the page behind it, and
// Tab from its last button wrapped to Cancel, never to the field.
const { test, expect } = require('@playwright/test');
const { openApp } = require('./helpers/app-lifecycle.cjs');

// The element that has focus, named by its data-stop attribute, its accessible name, or its tag, and whether it is
// inside the open dialog.
const focused = (page) => page.evaluate(() => {
  const active = document.activeElement;
  const dialog = active?.closest('[role="dialog"]');
  return {
    inDialog: Boolean(dialog),
    name: active?.getAttribute('data-stop') || active?.getAttribute('aria-label') || active?.textContent?.trim() || active?.tagName
  };
});

test('Tab and Shift+Tab in Rename Session reach the title field and never leave the dialog', async ({ page }) => {
  test.setTimeout(180_000);
  await openApp(page);
  await page.evaluate(() => { void window.__GBDRAW_APP__.editSessionTitle(); });
  const dialog = page.getByRole('dialog', { name: 'Rename Session' });
  await expect(dialog).toBeVisible();
  const field = dialog.getByRole('textbox', { name: 'Session title' });
  await expect(field).toBeFocused();
  const buttons = dialog.locator('button:enabled');
  const stops = await buttons.count();
  // Shift+Tab from the field wraps to the last button.
  await page.keyboard.press('Shift+Tab');
  await expect(buttons.last()).toBeFocused();
  // Tab from the last button wraps to the field.
  await page.keyboard.press('Tab');
  await expect(field).toBeFocused();
  // A whole round each way passes every stop inside the dialog and ends on the field.
  for (const key of ['Tab', 'Shift+Tab']) {
    for (let step = 0; step < stops + 1; step += 1) {
      await page.keyboard.press(key);
      expect((await focused(page)).inDialog, `${key} ${step + 1} stays inside`).toBe(true);
    }
    await expect(field, `${key}: a round ends on the field`).toBeFocused();
  }
  await page.keyboard.press('Escape');
  await expect(dialog).toHaveCount(0);
});

// The trap on a dialog with every kind of stop: a heading that takes focus but
// is no stop, a radio group with a checked radio (one stop), a text field, a
// closed details (its summary is a stop, the button inside it is not drawn), a
// hidden button, a hidden input and a visibility:hidden button (no stops), a
// box that scrolls with no control in it (a stop, as the browser makes it), the
// last button, and a radio group with none checked (Tab enters it at its first
// radio, Shift+Tab at its last). Since OV-4697 the trap moves every Tab, so
// each of these is visited by the trap, not only the two ends.
test('the dialog focus trap stops at every drawn control, a radio group once, and wraps at both ends', async ({ page }) => {
  test.setTimeout(180_000);
  await openApp(page);
  await page.evaluate(() => {
    const overlay = document.createElement('div');
    overlay.setAttribute('data-trap-fixture', '');
    overlay.innerHTML = `
      <div role="dialog" aria-modal="true" aria-label="Trap fixture" tabindex="-1">
        <h2 tabindex="-1" data-stop="heading">Trap fixture</h2>
        <input type="radio" name="fixture-start" data-stop="start-a">
        <input type="radio" name="fixture-start" data-stop="start-b" checked>
        <input type="text" data-stop="field">
        <details><summary data-stop="summary">Details</summary><button type="button" data-stop="inside-closed">Copy</button></details>
        <button type="button" style="display: none" data-stop="hidden-button">Hidden</button>
        <input type="hidden" data-stop="hidden-input">
        <button type="button" disabled data-stop="disabled">Disabled</button>
        <button type="button" tabindex="-1" data-stop="out-of-order">Out of order</button>
        <button type="button" style="visibility: hidden" data-stop="invisible">Invisible</button>
        <div style="overflow-y: auto; height: 2em" data-stop="scroller">Line 1<br>Line 2<br>Line 3<br>Line 4</div>
        <button type="button" data-stop="last">Last</button>
        <input type="radio" name="fixture-end" data-stop="end-a">
        <input type="radio" name="fixture-end" data-stop="end-b">
      </div>`;
    overlay.addEventListener('keydown', (event) => {
      if (event.key === 'Tab') window.__GBDRAW_APP__.trapDialogFocus(event);
    });
    document.body.append(overlay);
    overlay.querySelector('[data-stop="start-b"]').focus();
  });
  const press = async (key) => {
    await page.keyboard.press(key);
    const state = await focused(page);
    expect(state.inDialog, `${key} stays inside (on ${state.name})`).toBe(true);
    return state.name;
  };
  const forward = [];
  for (let step = 0; step < 6; step += 1) forward.push(await press('Tab'));
  expect(forward).toEqual(['field', 'summary', 'scroller', 'last', 'end-a', 'start-b']);
  const backward = [];
  for (let step = 0; step < 6; step += 1) backward.push(await press('Shift+Tab'));
  expect(backward).toEqual(['end-b', 'last', 'scroller', 'summary', 'field', 'start-b']);
  // From the heading, which is no stop, Shift+Tab wraps to the last stop and Tab goes to the first.
  await page.locator('[data-stop="heading"]').focus();
  expect(await press('Shift+Tab')).toBe('end-b');
  await page.locator('[data-stop="heading"]').focus();
  expect(await press('Tab')).toBe('start-b');
  // From the dialog panel itself the same.
  await page.locator('[data-trap-fixture] [role="dialog"]').focus();
  expect(await press('Shift+Tab')).toBe('end-b');
  // With no stop left (a busy dialog disables its controls) Tab keeps focus on the panel. As a busy choice dialog
  // does (ChoiceDialog), the panel takes the focus before the controls are disabled: a focused control that is
  // disabled loses the focus to the page at the browser's next update, and the Tab would then start outside the trap.
  await page.evaluate(() => {
    document.querySelector('[data-trap-fixture] [role="dialog"]').focus();
    for (const control of document.querySelectorAll('[data-trap-fixture] input, [data-trap-fixture] button')) control.disabled = true;
    document.querySelector('[data-trap-fixture] details').remove();
    document.querySelector('[data-trap-fixture] [data-stop="scroller"]').remove();
  });
  await page.keyboard.press('Tab');
  expect(await page.evaluate(() => document.activeElement?.getAttribute('role'))).toBe('dialog');
});
