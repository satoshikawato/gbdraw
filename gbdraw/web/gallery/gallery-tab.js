// @ts-check
// Runs before a Gallery page's content is drawn, so the page never shows a state
// it then leaves. It is the one reader of the tab in the address: <html data-tab>
// names the open section of an example's page, and gallery.css shows that one.
// Without this attribute (no JavaScript) the page shows every section and no control.

/** The sections of an example's page, by id. @typedef {'Preview' | 'Tutorial' | 'Command' | 'Files'} GallerySection */

{
  const root = document.documentElement;
  /** @type {ReadonlyArray<GallerySection>} */
  const sections = ['Preview', 'Tutorial', 'Command', 'Files'];

  const openSectionOfAddress = () => {
    const hash = window.location.hash.slice(1).toLowerCase();
    root.dataset.tab = sections.find((section) => section.toLowerCase() === hash) ?? 'Preview';
  };

  openSectionOfAddress();
  window.addEventListener('hashchange', openSectionOfAddress);
  // gallery.js filters the list by the tags in the address and removes this.
  root.toggleAttribute('data-filtering', new URLSearchParams(window.location.search).has('tags'));
}
