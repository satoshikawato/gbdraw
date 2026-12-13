// @ts-check
// Typed reactivity over the page's vendored Vue (index.html loads it as the
// global `window.Vue`, which web-globals.d.ts leaves untyped). The state
// module and the drawing slices (services/drawing/) build their members here,
// so a member's type is written once, where it is created. Vue is read at each
// call: a unit test sets its own `window.Vue` before it creates a member, and
// without a page (a unit test's fixture) a member is a plain value.

const vue = () => globalThis.window?.Vue;

/**
 * A writable Vue ref.
 * @template T
 * @typedef {{ value: T }} Ref
 */
/**
 * A value whose members, and their members, are read-only to the type
 * checker. Functions stay callable; a set or a map is its read-only view;
 * an `unknown` value stays `unknown` (a reader narrows it before it reads).
 * Only the type is read-only: no Vue `readonly` proxy is made, because the
 * production build drops a write to one without a warning.
 * @template T
 * @typedef {unknown extends T ? T
 *   : T extends string | number | boolean | bigint | symbol | null | undefined ? T
 *   : T extends (...args: never[]) => unknown ? T
 *   : T extends ReadonlySet<infer V> ? ReadonlySet<DeepReadonly<V>>
 *   : T extends ReadonlyMap<infer K, infer V> ? ReadonlyMap<K, DeepReadonly<V>>
 *   : { readonly [K in keyof T]: DeepReadonly<T[K]> }} DeepReadonly
 */
/**
 * A ref whose value its readers may not change.
 * @template T
 * @typedef {{ readonly value: DeepReadonly<T> }} ReadonlyRef
 */

/**
 * @template T
 * @param {T} value
 * @returns {Ref<T>}
 */
export const ref = (value) => vue()?.ref?.(value) ?? { value };

/**
 * A ref whose readers react to a new value only (Vue `shallowRef`): the
 * value is not made reactive, so a held object keeps its own refs.
 * @template T
 * @param {T} value
 * @returns {Ref<T>}
 */
export const shallowRef = (value) => vue()?.shallowRef?.(value) ?? { value };

/**
 * A reactive object over `value` (Vue `reactive`).
 * @template {object} T
 * @param {T} value
 * @returns {T}
 */
export const reactive = (value) => vue()?.reactive?.(value) ?? value;

/**
 * Calls `callback` with the getter's value each time it changes (Vue `watch`; `flush` as Vue's). Without a
 * page nothing is reactive: an `immediate` callback runs once.
 * @template T
 * @param {() => T} getter
 * @param {(value: T) => void} callback
 * @param {{ immediate?: boolean, flush?: 'pre' | 'post' | 'sync' }} [options]
 * @returns {() => void} Stops it.
 */
export const watch = (getter, callback, options = {}) => {
  const vueWatch = vue()?.watch;
  if (vueWatch) return vueWatch(getter, callback, options);
  if (options.immediate) callback(getter());
  return () => {};
};

/**
 * @template T
 * @param {(previous: T | undefined) => T} getter Vue passes the value it returned last (undefined the first time).
 * @returns {{ readonly value: T }}
 */
export const computed = (getter) => vue()?.computed?.(getter) ?? { get value() { return getter(undefined); } };

/**
 * Resolves after Vue's next flush, when the DOM shows the state written before it (Vue `nextTick`); without a
 * page, after the current microtasks.
 * @returns {Promise<void>}
 */
export const nextTick = () => vue()?.nextTick?.() ?? Promise.resolve();
