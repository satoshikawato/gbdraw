// OV-4139: a Legend dialog (Color or Stroke Change Scope, Legend Name Scope or Conflict, Reset Fill Color) stays open
// when its choice fails with an error a retry can fix. The dialog shows that failure itself, as the compact operation
// error under its choices; the Rule error banner behind the dialog's overlay is not where the user looks. It shows only
// an error that arrived while the dialog was open, not an older one the dialog opened over.
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import test from 'node:test';
import { loadPageVue } from './helpers/vue-runtime.mjs';

const Vue = loadPageVue();
globalThis.window = { Vue, setTimeout, clearTimeout, innerWidth: 1440 };
const { ChoiceDialog, OperationError } = await import('../../gbdraw/web/js/components.js');
const html = await readFile(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');

/** The dialog's setup, opened while `error` is the error shown. */
const open = (error) => {
  const props = Vue.reactive({ labelledby: 'title', describedby: null, busy: false, busyStatus: null, wide: false, error });
  const scope = Vue.effectScope();
  const dialog = scope.run(() => ChoiceDialog.setup(props));
  return { props, dialog, stop: () => scope.stop() };
};

test('a choice dialog shows the error its choice failed with, not one it opened over', () => {
  const older = { code: 'UNKNOWN', operation: 'generate' };
  const { props, dialog, stop } = open(older);
  try {
    assert.equal(dialog.choiceError.value, null, 'the error shown before the dialog opened is not the dialog\'s');
    const failure = { code: 'UNKNOWN', operation: 'evaluateRules' };
    props.busy = true;
    props.error = failure;
    assert.equal(dialog.choiceError.value, null, 'while a choice applies, the dialog says so instead');
    props.busy = false;
    assert.equal(Vue.toRaw(dialog.choiceError.value), failure);
    props.error = null;
    assert.equal(dialog.choiceError.value, null);
  } finally {
    stop();
  }
  // A dialog opened with no error shows the first failure.
  const fresh = open(null);
  try {
    const failure = { code: 'UNKNOWN' };
    fresh.props.error = failure;
    assert.equal(Vue.toRaw(fresh.dialog.choiceError.value), failure);
  } finally {
    fresh.stop();
  }
});

test('the choice dialog template shows the failure as the compact operation error, outside the disabled controls', () => {
  assert.equal(ChoiceDialog.components?.OperationError, OperationError);
  const start = html.indexOf('id="choice-dialog-template"');
  const template = html.slice(start, html.indexOf('</script>', start));
  const fieldsetEnd = template.indexOf('</fieldset>');
  const error = template.indexOf('<operation-error v-if="choiceError" compact :error="choiceError"');
  assert.ok(fieldsetEnd > 0 && error > fieldsetEnd, 'the error follows the controls, so Details and Copy stay enabled');
});

test('each Legend dialog that stays open after a failed choice gives the dialog the error shown', () => {
  for (const dialog of ['featureStyleScopeDialog', 'legendRenameDialog', 'resetColorDialog']) {
    const tag = html.match(new RegExp(`<choice-dialog v-if="${dialog}\\.show"[^>]*>`, 's'))?.[0] || '';
    assert.match(tag, /:busy="dialogChoicePending"/, dialog);
    assert.match(tag, /:error="errorLog"/, dialog);
  }
});
