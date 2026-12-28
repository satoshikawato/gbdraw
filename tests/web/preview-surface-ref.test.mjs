// OV-3738: the preview surface ref (`svgContainer`) never says "no surface" while a Result is shown. A new
// Result remounts the surface (its key names the Result); Vue gives the old element null and the new element
// in one patch. The surface's writer (`previewSurfaceWriter` in state.js, bound by index.html as the surface's
// function ref) keeps the old element until the new one is written, so a reader that runs in between (the
// Legend row colors, read by the root render) never derives from an empty surface. With no Result shown the
// ref is null, which clears the preview runtime (watchers.js). Built over the page's Vue and the surface
// element of index.html, compiled as the page compiles it.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import test from 'node:test';
import { loadPageVue } from './helpers/vue-runtime.mjs';

const Vue = loadPageVue();
globalThis.window = { Vue, setTimeout, clearTimeout };
const stateModule = await import('../../gbdraw/web/js/state.js');

const indexHtml = readFileSync(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
const surfaceTemplate = indexHtml.match(/<div v-if="svgContent"[^>]*class="gbdraw-preview-surface[^>]*>\s*<\/div>/)?.[0];

const element = (tag) => ({ tag, attributes: {}, children: [], parent: null, text: '', markup: null });
const nodeOps = {
  createElement: (tag) => element(tag),
  createText: (text) => ({ ...element('#text'), text }),
  createComment: (text) => ({ ...element('#comment'), text }),
  setText: (node, text) => { node.text = text; },
  setElementText: (node, text) => { node.children = [{ ...element('#text'), text, parent: node }]; },
  insert: (child, parent, anchor) => {
    child.parent = parent;
    const at = anchor ? parent.children.indexOf(anchor) : -1;
    if (at < 0) parent.children.push(child); else parent.children.splice(at, 0, child);
  },
  remove: (child) => { if (child.parent) child.parent.children.splice(child.parent.children.indexOf(child), 1); },
  parentNode: (node) => node.parent,
  nextSibling: (node) => (node.parent ? node.parent.children[node.parent.children.indexOf(node) + 1] ?? null : null),
  patchProp: (node, key, previous, next) => {
    if (next === null || next === undefined || next === false) delete node.attributes[key];
    else node.attributes[key] = String(next);
  }
};

/** Mounts the page's preview surface over a shown Result whose text and identity the test sets. */
const mountSurface = () => {
  const { ref, shallowRef, watch, createRenderer } = Vue;
  const svgContent = ref(/** @type {string | null} */ ('<svg>A</svg>'));
  const svgResultIdentity = ref('result-a');
  const svgContainer = shallowRef(null);
  /** Every value the ref took, in order, and the values the root render read while a Result was shown. */
  const written = [];
  const readWhileShown = [];
  watch(svgContainer, (value) => written.push(value), { flush: 'sync' });
  const writer = stateModule.previewSurfaceWriter;
  const app = createRenderer(nodeOps).createApp({
    template: `<main>${surfaceTemplate}<span>{{ readSurface() }}</span></main>`,
    setup: () => ({
      svgContent, svgResultIdentity, svgContainer, mode: ref('circular'), selectedResultIndex: ref(0),
      bindPreviewSurface: writer ? writer(svgContent, svgContainer) : undefined,
      readSurface: () => {
        const surface = svgContainer.value;
        if (svgContent.value) readWhileShown.push(surface);
        return '';
      }
    })
  });
  app.directive('preview-markup', {
    beforeMount: (node, { value }) => { node.markup = value; },
    beforeUpdate: (node, { value }) => { node.markup = value; }
  });
  app.directive('preview-transform', {});
  const root = element('div');
  app.mount(root);
  return { svgContent, svgResultIdentity, svgContainer, written, readWhileShown, unmount: () => app.unmount() };
};

test('the page binds the preview surface through its writer', () => {
  assert.ok(surfaceTemplate, 'index.html has the preview surface');
  assert.match(surfaceTemplate, /:ref="bindPreviewSurface"/);
  assert.equal(typeof stateModule.previewSurfaceWriter, 'function');
});

test('a new Result remounts the surface without exposing null; clearing the Result writes null', async () => {
  const surface = mountSurface();
  await Vue.nextTick();
  const first = surface.svgContainer.value;
  assert.ok(first, 'the shown Result has a surface');
  assert.equal(first.markup, '<svg>A</svg>');

  surface.written.length = 0;
  surface.readWhileShown.length = 0;
  surface.svgContent.value = '<svg>B</svg>';
  surface.svgResultIdentity.value = 'result-b';
  await Vue.nextTick();
  const second = surface.svgContainer.value;
  assert.ok(second && second !== first, 'the new Result has a new surface');
  assert.equal(second.markup, '<svg>B</svg>');
  assert.deepEqual(surface.written, [second], 'the ref goes from the old surface to the new one');
  assert.ok(surface.readWhileShown.length > 0, 'the root render read the surface');
  assert.ok(surface.readWhileShown.every((value) => value !== null), 'no read saw no surface while a Result was shown');

  surface.written.length = 0;
  surface.svgContent.value = null;
  await Vue.nextTick();
  assert.equal(surface.svgContainer.value, null, 'no Result shown: no surface');
  assert.deepEqual(surface.written, [null]);

  surface.svgContent.value = '<svg>C</svg>';
  surface.svgResultIdentity.value = 'result-c';
  await Vue.nextTick();
  assert.equal(surface.svgContainer.value?.markup, '<svg>C</svg>');
  surface.unmount();
});
