- Fixed: in the Web app, a chosen file that can no longer be read while
  Generate reads it (it changed on disk, or the site's data was cleared) is
  reported as unreadable under its own name, with the advice to choose it
  again, instead of as a drawing that failed.
- Fixed: in the Web app, when the site's data is cleared while the page is
  open, the next Generate sends the chosen files again instead of failing
  until each file is chosen again.
- Fixed: in the Web app, the temporary copy of an input file is deleted once
  no drawing or editor uses the file any more, instead of staying until the
  next Generate.
