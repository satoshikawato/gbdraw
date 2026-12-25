// Event dispatch of the tests' fake diagram Workers, as the DOM dispatches an event: to the listeners registered when
// the dispatch starts, skipping each one that an earlier listener removed during it (D-90). A copy of the set would
// still call a removed listener, and the live set would call one added during the dispatch; a browser does neither.

/**
 * @template E
 * @param {Set<(event: E) => void> | undefined} listeners
 * @param {E} event
 */
export const dispatchWorkerEvent = (listeners, event) => {
  if (!listeners) return;
  for (const listener of [...listeners]) {
    if (listeners.has(listener)) listener(event);
  }
};
