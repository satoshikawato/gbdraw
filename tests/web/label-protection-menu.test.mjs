// The Label Protection menu offers the protections Python offers for the shown mode
// (LABEL_STYLE_CHOICES.protection, generated), in that order, and its help names Auto only
// where Auto is offered: no hand-written mode check decides either.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import test from 'node:test';
import { installFakeSvgDom } from './fake-svg-dom.mjs';

globalThis.window = {
  Vue: {
    ref: (value) => ({ value }), shallowRef: (value) => ({ value }), reactive: (value) => value,
    isRef: (value) => Boolean(value && typeof value === 'object' && 'value' in value),
    computed: (getter) => ({ get value() { return getter(); } }), nextTick: async () => {},
    watch: () => () => {}, onMounted: () => {}, onUnmounted: () => {}, provide: () => {}
  },
  DOMPurify: { sanitize: (value) => value }
};
globalThis.document = { createElement: () => ({ click: () => {} }), querySelector: () => null };
installFakeSvgDom();

const { LABEL_STYLE_CHOICES } = await import('../../gbdraw/web/js/mode-profiles.js');
const { LABEL_PROTECTION_WORDS } = await import('../../gbdraw/web/js/app/app-setup.js');

const html = readFileSync(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
const field = html.slice(html.indexOf("{{ t('Label Protection') }}"), html.indexOf('</select>', html.indexOf("{{ t('Label Protection') }}")));

test('the Label Protection menu lists the generated protections of the shown mode, each with its word', () => {
  const offered = new Set(Object.values(LABEL_STYLE_CHOICES.protection).flat());
  assert.deepEqual(Object.keys(LABEL_PROTECTION_WORDS).sort(), [...offered].sort());
  assert.equal(LABEL_STYLE_CHOICES.protection.linear.includes('auto'), false);
  assert.match(field, /<option v-for="choice in labelProtectionChoices\[mode\]" :key="choice" :value="choice">\{\{ tm\(labelProtectionWords\[choice\]\) \}\}<\/option>/);
  assert.doesNotMatch(field, /<option value=/);
});

test('the Label Protection help names Auto only where the shown mode offers it', () => {
  assert.match(field, /:text="labelProtectionChoices\[mode\]\.includes\('auto'\) \? t\('Auto draws /);
  assert.doesNotMatch(field, /mode === '/);
});
