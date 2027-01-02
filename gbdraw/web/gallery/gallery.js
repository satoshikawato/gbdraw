// @ts-check
// The behavior of the Gallery's pages, `/gallery/` and `/gallery/<id>`. Their text
// is in the HTML that tools/hosted_pages/gallery.py writes; nothing here renders it.
import { copyTextToClipboard } from '../js/utils/clipboard.js';

/** @typedef {{ link: HTMLAnchorElement, row: HTMLLIElement, tags: ReadonlySet<string> }} ExampleCard */

const TAGS_PARAMETER = 'tags';
/** The address of the index or of an example's page; files and the palettes have another form. */
const GALLERY_PAGE = /^\/gallery\/[^/.]*$/;

/**
 * The page's element for a selector; the HTML always holds it.
 * @template {Element} T
 * @param {string} selector
 * @param {new () => T} type
 * @param {ParentNode} [parent]
 * @returns {T}
 */
const find = (selector, type, parent = document) => {
  const element = parent.querySelector(selector);
  if (!(element instanceof type)) throw new Error(`The Gallery page has no ${selector}.`);
  return element;
};

/** @param {Element} element */
const text = (element) => element.textContent ?? '';

const root = document.documentElement;
/** The open section of an example's page, which gallery-tab.js read from the address. */
const openSection = () => root.dataset.tab ?? 'Preview';
const openTabHash = () => (openSection() === 'Preview' ? '' : openSection());

// The example list and its tag filter. The address holds the chosen tags.

/** @type {ExampleCard[]} */
const cards = Array.from(document.querySelectorAll('#sample-list > li'), (row) => {
  if (!(row instanceof HTMLLIElement)) throw new Error('An example is not a list item.');
  return {
    link: find('a.sample-card', HTMLAnchorElement, row),
    row,
    tags: new Set(Array.from(row.querySelectorAll('.tag'), text))
  };
});
const tagButtons = Array.from(document.querySelectorAll('button.tag'));
const count = find('#sample-count', HTMLElement);
const countOfAll = text(count);
const allTags = new Set(cards.flatMap((card) => [...card.tags]));

/** @returns {string[]} */
const chosenTags = () =>
  new URLSearchParams(window.location.search).getAll(TAGS_PARAMETER).filter((tag) => allTags.has(tag));

/**
 * @param {URL} address
 * @param {readonly string[]} tags
 */
const setTags = (address, tags) => {
  address.searchParams.delete(TAGS_PARAMETER);
  tags.forEach((tag) => address.searchParams.append(TAGS_PARAMETER, tag));
};

/** Take the chosen tags to every Gallery page, and the open tab to the other examples. */
const updateLinks = () => {
  const tags = chosenTags();
  document.querySelectorAll('a').forEach((link) => {
    const address = new URL(link.href);
    if (address.origin !== window.location.origin || !GALLERY_PAGE.test(address.pathname)) return;
    setTags(address, tags);
    link.href = address.href;
  });
  cards.forEach(({ link }) => {
    link.hash = openTabHash();
  });
};

const applyTagFilter = () => {
  const tags = chosenTags();
  let shown = 0;
  cards.forEach((card) => {
    card.row.hidden = !tags.every((tag) => card.tags.has(tag));
    if (!card.row.hidden) shown += 1;
  });
  tagButtons.forEach((button) => button.setAttribute('aria-pressed', String(tags.includes(text(button)))));
  count.textContent = tags.length ? `${shown} of ${countOfAll}` : countOfAll;
  find('#clear-tag-filters', HTMLButtonElement).hidden = tags.length === 0;
  find('#no-tag-matches', HTMLElement).hidden = shown > 0;
  updateLinks();
  root.removeAttribute('data-filtering');
};

// What the next example's page shows of the list, kept for that one page load.

/**
 * The side list's own scroll, or, where the list moves with the page, the tag filter's place on
 * the screen.
 * @typedef {{ listScroll: number } | { filterTop: number }} ListPlace
 */
const LIST_PLACE = 'gbdraw-gallery-list-place';
const listPanel = () => find('.sample-panel', HTMLElement);
const filterTop = () => find('#tag-filter-list', HTMLElement).getBoundingClientRect().top;

/** @param {ListPlace} place */
const keepListPlace = (place) => {
  try {
    window.sessionStorage.setItem(LIST_PLACE, JSON.stringify(place));
  } catch {
    // A browser that keeps no storage opens the next page's list at its top.
  }
};

/** The list opens at its top, as when the Gallery was one page, unless the last page kept its place. */
const showListPlace = () => {
  let stored = null;
  try {
    stored = window.sessionStorage.getItem(LIST_PLACE);
    window.sessionStorage.removeItem(LIST_PLACE);
  } catch {
    return;
  }
  if (stored === null) return;
  /** @type {ListPlace} */
  const place = JSON.parse(stored);
  if ('listScroll' in place) {
    listPanel().scrollTop = place.listScroll;
    return;
  }
  // The browser scrolls to the address's section (gallery.css keeps the page at its top) in the
  // first frame; a scroll of the page after it ends that.
  window.requestAnimationFrame(() => window.requestAnimationFrame(() => {
    window.scrollBy(0, filterTop() - place.filterTop);
  }));
};

/** @param {readonly string[]} tags */
const chooseTags = (tags) => {
  const address = new URL(window.location.href);
  setTags(address, tags);
  window.history.replaceState(null, '', address);
  applyTagFilter();
  // A filter that hides the open example opens the first one it shows, at the same tab. Where the
  // list moves with the page (one column, not the side column), that page shows the filter where it is.
  const opened = cards.find(({ link }) => link.getAttribute('aria-current') === 'page');
  const first = cards.find(({ row }) => !row.hidden);
  if (!opened?.row.hidden || !first) return;
  if (window.getComputedStyle(listPanel()).position !== 'sticky') keepListPlace({ filterTop: filterTop() });
  window.location.replace(first.link.href);
};

tagButtons.forEach((button) => {
  button.removeAttribute('disabled');
  button.addEventListener('click', () => {
    const tag = text(button);
    const tags = chosenTags();
    chooseTags(tags.includes(tag) ? tags.filter((chosen) => chosen !== tag) : [...tags, tag]);
  });
});
find('#clear-tag-filters', HTMLButtonElement).addEventListener('click', () => chooseTags([]));

/** `/gallery/#<id>` was an example's address before each example had a page. */
const openExampleOfHash = () => {
  const id = window.location.hash.slice(1);
  const card = cards.find(({ link }) => link.pathname === `/gallery/${id}`);
  if (!card) return;
  const address = new URL(card.link.href);
  address.hash = '';
  window.location.replace(address);
};

// An example's page.

/**
 * Copy on click; the button says for a moment how it went.
 * @param {HTMLButtonElement} button
 * @param {() => string} value
 */
const copyOnClick = (button, value) => {
  const label = text(button);
  let timer = 0;
  button.addEventListener('click', async () => {
    window.clearTimeout(timer);
    try {
      await copyTextToClipboard(value());
      button.textContent = 'Copied';
    } catch {
      button.textContent = 'Copy failed';
    }
    timer = window.setTimeout(() => {
      button.textContent = label;
    }, 1600);
  });
};

const setUpTabs = () => {
  const tabs = Array.from(document.querySelectorAll('[role="tab"]'), (tab) => {
    if (!(tab instanceof HTMLButtonElement)) throw new Error('A tab is not a button.');
    return tab;
  });
  /** @param {HTMLButtonElement} tab */
  const sectionOf = (tab) => tab.getAttribute('aria-controls') ?? '';

  const markOpenTab = () => {
    tabs.forEach((tab) => {
      const open = sectionOf(tab) === openSection();
      tab.setAttribute('aria-selected', String(open));
      tab.tabIndex = open ? 0 : -1;
    });
    updateLinks();
  };
  /** @param {HTMLButtonElement} tab */
  const openTab = (tab) => {
    root.dataset.tab = sectionOf(tab);
    const address = new URL(window.location.href);
    address.hash = openTabHash();
    window.history.replaceState(null, '', address);
    markOpenTab();
  };

  tabs.forEach((tab, index) => {
    find(`#${sectionOf(tab)}`, HTMLElement).setAttribute('role', 'tabpanel');
    tab.addEventListener('click', () => openTab(tab));
    tab.addEventListener('keydown', (event) => {
      const next = new Map([
        ['ArrowLeft', (index - 1 + tabs.length) % tabs.length],
        ['ArrowRight', (index + 1) % tabs.length],
        ['Home', 0],
        ['End', tabs.length - 1]
      ]).get(event.key);
      if (next === undefined) return;
      event.preventDefault();
      tabs[next].focus();
      openTab(tabs[next]);
    });
  });
  window.addEventListener('hashchange', markOpenTab);
  markOpenTab();
};

const frame = () => find('#demo-frame', HTMLIFrameElement);
const frameLoading = () => find('#frame-loading', HTMLElement);

/**
 * Load the open example's figure, again too. The frame's page is replaced, so a reload adds no
 * step to the history; a new `src` would add one in Chromium and WebKit.
 */
const loadFigure = () => {
  const view = frame().contentWindow;
  if (!view) throw new Error('The figure frame has no window.');
  frameLoading().hidden = false;
  view.location.replace(find('#open-link', HTMLAnchorElement).href);
};

const setUpFigure = () => {
  frame().addEventListener('load', () => {
    frameLoading().hidden = true;
  });
  loadFigure();
};

const setUpTutorialImages = () => {
  const dialog = document.createElement('dialog');
  dialog.className = 'tutorial-lightbox';
  dialog.setAttribute('aria-label', 'Full-size tutorial image');
  dialog.tabIndex = -1;
  const fullSize = document.createElement('img');
  fullSize.className = 'tutorial-lightbox__image';
  dialog.append(fullSize);
  document.body.append(dialog);
  // The image fills the dialog, so this is a click on the image or beside it.
  dialog.addEventListener('click', () => dialog.close());
  dialog.addEventListener('close', () => {
    fullSize.removeAttribute('src');
    fullSize.alt = '';
  });

  document.querySelectorAll('.tutorial-media').forEach((figure) => {
    // Without the script the image is a link to its file; with it, a button that Enter and Space press.
    const link = find('a', HTMLAnchorElement, figure);
    const image = find('img', HTMLImageElement, figure);
    const button = document.createElement('button');
    button.type = 'button';
    button.className = link.className;
    button.setAttribute('aria-label', link.getAttribute('aria-label') ?? '');
    button.append(image);
    link.replaceWith(button);
    button.addEventListener('click', () => {
      fullSize.src = link.href;
      fullSize.alt = image.alt;
      dialog.showModal();
      dialog.focus();
    });
    const showFailure = () => {
      const message = document.createElement('p');
      message.className = 'panel-status panel-status--error';
      message.textContent = `Media unavailable: ${link.pathname}`;
      figure.replaceChildren(message);
    };
    // The image is in the HTML, so it may have failed before this script ran.
    if (image.complete && image.naturalWidth === 0) showFailure();
    else image.addEventListener('error', showFailure);
  });
};

/**
 * A choice of another example in the side list keeps the list's scroll for its page. The open
 * example's card opens no page: as when the Gallery was one page, it loads the figure again.
 */
const setUpCardChoice = () => {
  const panel = listPanel();
  cards.forEach(({ link }) => {
    link.addEventListener('click', (event) => {
      if (event.ctrlKey || event.metaKey || event.shiftKey || event.altKey) return;
      if (link.getAttribute('aria-current') !== 'page') {
        keepListPlace({ listScroll: panel.scrollTop });
        return;
      }
      event.preventDefault();
      loadFigure();
    });
  });
};

applyTagFilter();
openExampleOfHash();
window.addEventListener('hashchange', openExampleOfHash);
if (document.querySelector('.viewer-panel')) {
  setUpTabs();
  setUpFigure();
  setUpTutorialImages();
  copyOnClick(find('#copy-link', HTMLButtonElement), () => {
    const address = new URL(window.location.href);
    setTags(address, []);
    return address.href;
  });
  copyOnClick(find('#copy-command', HTMLButtonElement), () => text(find('#command-block code', HTMLElement)));
  showListPlace();
  setUpCardChoice();
}
