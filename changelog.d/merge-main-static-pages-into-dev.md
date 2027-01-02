- Added: on gbdraw.app, every Gallery example now has a page of its own at
  `https://gbdraw.app/gallery/<id>` with its text, commands, file links, and a
  preview image that shows without JavaScript; `https://gbdraw.app/gallery/` is
  an index of the examples. Choosing another example opens its page, Back
  returns to the previous one, and the tag filter stays in the address. The
  documentation is now on gbdraw.app under `/docs/`, and the site includes
  `robots.txt`, a sitemap, `llms.txt` (a summary for AI agents), and a page for
  unknown addresses. These went live on gbdraw.app on 2027-01-02, before this
  release.
- Fixed: in the Gallery, no example showed its figure in Firefox; the page
  stayed at "Loading selected SVG...". Figures now show in Firefox (tried with
  Firefox 159).
- Fixed: in the Gallery, each click on the open example's card added a step to
  the browser history, so Back needed one extra press per click to leave the
  page (seen with Chromium, the browser engine of Chrome and Edge, and with
  WebKit, the engine of Safari; Safari itself was not tried, and Firefox did
  not do this). Clicking the open example's card no longer adds a history
  step.
